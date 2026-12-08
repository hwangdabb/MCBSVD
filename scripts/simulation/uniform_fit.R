# Fit the uniform-target experiment; save results/simulation/uniform/prior_only.RData.
# Run from the repository root. Settings are defined below.
# uniform_report.R produces Figure S1 and Table S1; this script also writes diagnostics.

rm(list = ls())
source("scripts/paths.R")
library(Rcpp); library(RcppArmadillo)

out_dir <- PATHS$uniform
source("mcbsvd/mcbsvd_utils.R")
sourceCpp("mcbsvd/mcbsvd.cpp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(PATHS$diag_uniform, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Setting
# ------------------------------------------------------------
n <- 300; p <- 100; K0 <- 3; tau <- 1     # one configuration of the estimation experiment
target_pi <- 0.5
K_set <- c(1, 3, 8)                          # 8 is the estimation experiment truncation level
n_dir <- 100                              # directions per factor matrix

niter <- 60000; nburn <- 30000; nthin <- 10; nprint <- 10000
warmup_iter <- 300; adapt_iter <- 10000

hyper <- list(u_eps = 0.1, v_eps = 0.1, lambda = 1, d_jump = 0.5,
              pr_nu0 = 0.7, nu_jump = 0.2,
              a_jump = 0.7, b_jump = 0.5, phi_jump = 1,
              beta0_jump = 0.05, beta_jump = 0.1)

# every block other than the factor columns is frozen by a zero proposal
# scale, which adapt_scale leaves untouched
freeze <- c("d_jump", "nu_jump", "a_jump", "b_jump", "phi_jump", "beta0_jump", "beta_jump")
hyper[freeze] <- 0

nsamp <- (niter - nburn) %/% nthin
cat(sprintf("%s\nprior-only check: n = %d, p = %d, K in {%s}, %d directions\n", strrep("=", 66), n, p, paste(K_set, collapse = ", "), n_dir))
cat(sprintf("%d draws per chain\n%s\n", nsamp, strrep("=", 66)))

# ------------------------------------------------------------
# A Haar draw on the centered Stiefel manifold: the Q factor of a Gaussian
# matrix with 1_m adjoined, with the column carrying 1_m dropped
# ------------------------------------------------------------
haar <- function(m, K) {
  A <- cbind(rep(1, m), matrix(rnorm(m * K), m, K))
  qr_A <- qr(A)
  Q <- qr.Q(qr_A)
  signs <- ifelse(diag(qr.R(qr_A)) < 0, -1, 1)
  Q <- sweep(Q, 2, signs, "*")
  Q[, 2:(K + 1), drop = FALSE]
}

# ------------------------------------------------------------
# Projections along fixed directions in 1_m^perp
#   D  : supremum gap of each column against its Beta reference
#   m2 : second moment of each projection, scaled to be one under uniformity
#   Dq : supremum gap of the squared norm of the K projections
# ------------------------------------------------------------
test_frame <- function(X, m, K, n_dir, seed = 1){
  set.seed(seed)
  S <- dim(X)[1]; h <- m - 1
  sh <- (h - 1) / 2
  sq <- c(K / 2, (h - K) / 2)
  ks <- function(F0){
    S <- length(F0); i <- seq_len(S)
    max(pmax(i/S - F0, F0 - (i-1)/S))
  }

  D <- ess <- m2 <- matrix(NA_real_, n_dir, K)
  m2_mcse <- matrix(NA_real_, n_dir, K)
  Dq <- q_ess <- numeric(n_dir)
  t1 <- qq <- matrix(NA_real_, S, n_dir)

  for(j in seq_len(n_dir)){
    w  <- rnorm(m); w <- w - mean(w); w <- w / sqrt(sum(w^2))
    Tm <- vapply(seq_len(K), function(k) as.numeric(X[, , k] %*% w), numeric(S))    # S x K

    for(k in seq_len(K)){
      t <- Tm[, k]
      D[j, k]   <- ks(pbeta(sort((t + 1) / 2), sh, sh))
      ess[j, k] <- ess_1d(t)

      scaled_sq <- h * t^2
      m2[j, k] <- mean(scaled_sq)

      ess_sq <- if (sd(scaled_sq) > 0) { as.numeric(posterior::ess_basic(as.matrix(scaled_sq))) } else { NA_real_ }

      m2_mcse[j, k] <- if (is.finite(ess_sq) && ess_sq > 0) { sd(scaled_sq) / sqrt(ess_sq) } else { NA_real_ }
    }
    qv <- rowSums(Tm^2)
    Dq[j]    <- ks(pbeta(sort(qv), sq[1], sq[2]))
    q_ess[j] <- ess_1d(qv)
    t1[, j]  <- Tm[, 1]; qq[, j] <- qv
  }

  # Heuristic benchmark obtained by replacing the iid sample size
  # in the asymptotic 5% KS critical value with the projection ESS.
  # This is not a calibrated critical value for the MCMC empirical CDF.
  list(D = D, m2 = m2, ess = ess, m2_mcse = m2_mcse, Dq = Dq, q_ess = q_ess, t1 = t1, q = qq,
       shape = sh, shape_q = sq, h = h, K = K,
       ref = 1.36 / sqrt(ess), ref_q = 1.36 / sqrt(q_ess))
}

# ------------------------------------------------------------
# One run per K
# ------------------------------------------------------------
set.seed(1)
sim <- generate_zinb_data(n, p, K0, target_pi, tau = tau)
cov <- make_covariates(sim$Y)
res <- vector("list", length(K_set)); names(res) <- paste0("K", K_set)

for(ii in seq_along(K_set)){
  K <- K_set[ii]

  prior <- list(pr_nu_gamma = 1/K, pr_nu_kappa = K^1.1, pr_d_c = sqrt(sqrt(n*p)/2),
              pr_beta0_s2 = 1, pr_beta_s2 = 1, pr_a_s2 = 2, pr_b_s2 = 2,
              pr_phi_mu = 0, pr_phi_s2 = 0.25)
  cat(sprintf("\n--- K = %d ---\n", K))

  set.seed(100 + ii)
  U0 <- haar(n, K); V0 <- haar(p, K)
  d_fix <- rep(1, K)

  fit <- MCBSVD(
    Y = sim$Y, U = U0, V = V0, D = diag(d_fix, K, K), d_tilde = d_fix,
    K = K, niter = niter, nburn = nburn, nthin = nthin, nprint = nprint,
    warmup_iter = warmup_iter, adapt_iter = adapt_iter, seed = as.integer(ii),
    u_eps = hyper$u_eps, v_eps = hyper$v_eps, lambda = hyper$lambda,
    d_jump = hyper$d_jump,
    pr_nu0 = hyper$pr_nu0, pr_nu_gamma = prior$pr_nu_gamma,
    pr_nu_kappa = prior$pr_nu_kappa, nu_jump = hyper$nu_jump,
    pr_d_c = prior$pr_d_c,
    beta0  = sim$beta0,  pr_beta0_s2 = prior$pr_beta0_s2,
    beta0_jump = hyper$beta0_jump,
    beta_r = sim$beta_r, beta_r_jump = hyper$beta_jump, x_row = cov$x_row,
    beta_c = sim$beta_c, beta_c_jump = hyper$beta_jump, x_col = cov$x_col,
    pr_beta_s2 = prior$pr_beta_s2,
    a_vec = sim$a0, pr_a_s2 = prior$pr_a_s2, a_jump = hyper$a_jump,
    b_vec = sim$b0, pr_b_s2 = prior$pr_b_s2, b_jump = hyper$b_jump,
    phi_vec = sim$phi0, pr_phi_mu = prior$pr_phi_mu,
    pr_phi_s2 = prior$pr_phi_s2, phi_jump = hyper$phi_jump,
    adapt = TRUE, target_acc_uv = 0.574, target_acc_rw = 0.234,
    adapt_batch = 50, precondition = TRUE, fix_rank = TRUE, prior_only = TRUE)

  # a mis-passed argument would leave a block constant but wrong, so the
  # frozen blocks are compared with the values supplied, not merely with
  # themselves
  frozen <- c(a   = max(abs(sweep(fit$draws$a,   2, sim$a0))),
              b   = max(abs(sweep(fit$draws$b,   2, sim$b0))),
              phi = max(abs(sweep(fit$draws$phi, 2, sim$phi0))),
              d   = max(abs(sweep(fit$draws$D,   2, d_fix))),
              b0  = max(abs(fit$draws$beta0 - sim$beta0)),
              Z   = max(abs(fit$draws$Z - 1)))

  res[[ii]] <- list(
    K = K,
    U = test_frame(fit$draws$U, n, K, n_dir, seed = 11),
    V = test_frame(fit$draws$V, p, K, n_dir, seed = 22),
    acc = c(U = median(fit$acc_rate$U), V = median(fit$acc_rate$V)),
    eps = c(U = median(fit$scale$u_eps), V = median(fit$scale$v_eps)),
    frozen = max(frozen),
    viol = c(U = max(fit$constraint$U), V = max(fit$constraint$V)),
    runtime = fit$setting$runtime_sec)
  rm(fit); gc(verbose = FALSE)
}

# ------------------------------------------------------------
# Uniform-target validation summary statistics
# ------------------------------------------------------------
cat(sprintf("\n%s\nFOR THE PAPER\n%s\n", strrep("=", 66), strrep("=", 66)))
cat(sprintf("setting : n = %d, p = %d, %d directions per factor matrix\n", n, p, n_dir))
cat(sprintf("chain   : %d iterations, %d discarded, thinned by %d, %d draws\n", niter, nburn, nthin, nsamp))
cat("KS distances are compared descriptively with 1.36/sqrt(ESS).\n")
cat("These ESS-adjusted benchmarks are not calibrated MCMC test thresholds.\n")

for(rr in res){
  cat(sprintf("\n%s K = %d %s\n", strrep("-", 22), rr$K, strrep("-", 22)))
  for(z in list(list(o = rr$U, lab = "U"), list(o = rr$V, lab = "V"))){
    o <- z$o
    cat(sprintf("%s, frame of %d columns in a subspace of dimension %d\n", z$lab, o$K, o$h))
    cat(sprintf("  column marginal, supremum gap : median %.4f, reference %.4f, ratio %.2f\n", median(o$D), median(o$ref), median(o$D / o$ref)))
    cat(sprintf("  second moment, expected 1     : median %.4f, largest deviation %.4f\n", median(o$m2), max(abs(o$m2 - 1))))
    cat(sprintf( "    estimated MCSE of the scaled second moment: median %.4f\n", median(o$m2_mcse, na.rm = TRUE) ))
    cat(sprintf("  squared norm of the %d projections, supremum gap : median %.4f\n", o$K, median(o$Dq)))
    cat(sprintf("    reference %.4f, ratio %.2f\n", median(o$ref_q), median(o$Dq / o$ref_q)))
    cat(sprintf("  ESS : median %.0f of %d draws\n", median(o$ess), nsamp))
  }
  cat(sprintf("acceptance %.3f / %.3f (target 0.574) | step %.4f / %.4f\n", rr$acc["U"], rr$acc["V"], rr$eps["U"], rr$eps["V"]))
  cat(sprintf("frozen blocks %.3g | constraint U %.2e V %.2e | %.0f s\n", rr$frozen, rr$viol["U"], rr$viol["V"], rr$runtime))
  if(rr$frozen > 1e-10)
    cat("  WARNING: a block that should be held fixed moved\n")
}

# Autocorrelation affects the Monte Carlo uncertainty of second moments;
# it does not by itself imply downward bias under stationarity.
cat("\nscaled second moment and effective sample size by K\n")
for(rr in res)
  cat(sprintf("  K = %d : U %.4f at ESS %.0f | V %.4f at ESS %.0f\n",
              rr$K, median(rr$U$m2), median(rr$U$ess),
              median(rr$V$m2), median(rr$V$ess)))

# ------------------------------------------------------------
# Uniform-target figure at the estimation experiment truncation level
#
#   Left and centre, the squared norm of the projections onto all K columns,
#   for each factor matrix, against the Beta reference implied by uniformity.
#   This is the only statistic that sees the joint law of the columns, which
#   is what the reduction to the null space of the remaining columns is
#   responsible for. Right, the second moment of every projection of every
#   column, scaled to be one under uniformity, which is what a misplaced
#   scale in the tangent Gaussian or in the determinant would disturb.
#
#   Written twice, with and without panel titles. The untitled version is the
#   one for the manuscript, where the caption carries the description.
# ------------------------------------------------------------
K_main <- max(K_set)
rr <- res[[paste0("K", K_main)]]

draw_main <- function(titled){
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, if(titled) 2.5 else 1.2, 1), mgp = c(2.4, 0.7, 0))
  ttl <- function(s) if(titled) s else ""

  for(z in list(list(o = rr$U, lab = "U"), list(o = rr$V, lab = "V"))){
    o  <- z$o
    xr <- range(apply(o$q, 2, quantile, c(0.001, 0.999)))
    plot(NA, xlim = xr, ylim = c(0, 1), ylab = "CDF",
         xlab = bquote(group("||", .(as.name(z$lab))^T * w, "||")^2),
         main = ttl(sprintf("%s, projection of w onto the column space", z$lab)))
    for(j in seq_len(ncol(o$q)))
      lines(ecdf(o$q[, j]), col = "gray70", do.points = FALSE)
    curve(pbeta(x, o$shape_q[1], o$shape_q[2]), add = TRUE, col = 2, lwd = 2)
  }

  yl <- range(c(rr$U$m2, rr$V$m2, 1))
  plot(as.numeric(rr$U$m2), pch = 16, cex = 0.6, col = "gray20", ylim = yl,
       xlab = "direction and column", ylab = "scaled second moment", main = ttl("second moment"))
  points(as.numeric(rr$V$m2), pch = 4, cex = 0.6, lwd = 1.1, col = "gray55")
  abline(h = 1, col = 2, lwd = 2)
  legend("topright", c("U", "V"), pch = c(16, 4), col = c("gray20", "gray55"), bty = "n", cex = 0.95)
}

for(titled in c(TRUE, FALSE)){
  f <- sprintf("prior_only_main%s", if(titled) "_titled" else "")
  pdf(file.path(PATHS$diag_uniform, paste0(f, ".pdf")), width = 12, height = if(titled) 4.2 else 3.8)
  draw_main(titled); dev.off()
  png(file.path(PATHS$diag_uniform, paste0(f, ".png")), width = 12, height = if(titled) 4.2 else 3.8, units = "in", res = 300)
  draw_main(titled); dev.off()
}

# ------------------------------------------------------------
# Additional diagnostic figure for each K
#   Top row, the first column projected onto the fixed directions, against
#   the Beta reference implied by uniformity. Bottom row at K > 1, the
#   squared norm of the projections onto all K columns, which with one
#   column would only repeat the top row.
#   The second moment of every projection, for both factor matrices, closes
#   each figure.
# ------------------------------------------------------------
cdf_panel <- function(X, shape, xlab, main){
  xr <- range(apply(X, 2, quantile, c(0.001, 0.999)))
  plot(NA, xlim = xr, ylim = c(0, 1), xlab = xlab, ylab = "CDF", main = main, cex.main = 0.95)
  for(j in seq_len(ncol(X))) lines(ecdf(X[, j]), col = "gray70", do.points = FALSE)
  curve(pbeta(x, shape[1], shape[2]), add = TRUE, col = 2, lwd = 2)
}

m2_panel <- function(rr, main){
  yl <- range(c(rr$U$m2, rr$V$m2, 1))
  plot(as.numeric(rr$U$m2), pch = 16, cex = 0.6, col = "gray20", ylim = yl,
       xlab = "direction and column", ylab = "scaled second moment",
       main = main, cex.main = 0.95)
  points(as.numeric(rr$V$m2), pch = 4, cex = 0.6, lwd = 1.1, col = "gray55")
  abline(h = 1, col = 2, lwd = 2)
  legend("topright", c("U", "V"), pch = c(16, 4), col = c("gray20", "gray55"), bty = "n", cex = 0.9)
}

for(rr in res){
  one <- rr$K == 1
  pdf(file.path(PATHS$diag_uniform, sprintf("prior_only_K%d.pdf", rr$K)), width = 12, height = if(one) 4.2 else 8)
  par(mfrow = if(one) c(1, 3) else c(2, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.4, 0.7, 0))

  for(z in list(list(o = rr$U, lab = "U", sym = "u"),
                list(o = rr$V, lab = "V", sym = "v"))){
    o <- z$o
    cdf_panel((o$t1 + 1) / 2, c(o$shape, o$shape),
              bquote((1 + .(as.name(z$sym))[1]^T * w) / 2),
              sprintf("%s, first column, %d directions", z$lab, ncol(o$t1)))
  }
  m2_panel(rr, "second moment")

  if(!one) for(z in list(list(o = rr$U, lab = "U"), list(o = rr$V, lab = "V"))){
    o <- z$o
    cdf_panel(o$q, o$shape_q,
              bquote(group("||", .(as.name(z$lab))^T * w, "||")^2),
              sprintf("%s, squared norm of the %d projections", z$lab, o$K))
  }
  if(!one) plot.new()

  dev.off()
}

save(res, n, p, K0, tau, K_set, target_pi, n_dir, niter, nburn, nthin, nsamp,
     warmup_iter, adapt_iter, hyper, freeze,
     file = file.path(out_dir, "prior_only.RData"))
cat(sprintf("\nsaved to %s\n", out_dir))