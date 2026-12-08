# Fit the grid-validation experiment; save results/simulation/grid/grid_check.RData.
# Run from the repository root. Settings are defined below.
# grid_report.R produces Main Figure 1; this script also writes diagnostic plots.

rm(list = ls())
source("scripts/paths.R")
library(Rcpp); library(RcppArmadillo)

out_dir  <- PATHS$grid
source("mcbsvd/mcbsvd_utils.R")
sourceCpp("mcbsvd/mcbsvd.cpp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(PATHS$diag_grid, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Setting
# ------------------------------------------------------------
n <- 4; p <- 200; K <- 1; target_pi <- 0.5
n_rep  <- 100                          # the pooled discrepancies are the
n_ct   <- 120; n_ph <- 240             # headline number, so keep this large
b_ct   <- 5;   b_ph <- 8               # cells for the standardized summary
n_cell <- b_ct * b_ph
n_bin  <- 40                           # display bins for the figure

# The sampler settings are those of the performance experiments: the same
# priors, run length, initial proposal scales, adaptation schedule and targets,
# and the same preconditioner. The blocks other than u_1 and W are frozen by a
# zero proposal scale, which adapt_scale leaves untouched, so that u_1 is
# sampled from its conditional posterior given the generating values.
niter <- 60000; nburn <- 30000; nthin <- 10; nprint <- 10000
warmup_iter <- 300; adapt_iter <- 10000

hyper <- list(u_eps = 0.1, v_eps = 0.1, lambda = 1, d_jump = 0.5,
              pr_nu0 = 0.7, nu_jump = 0.2,
              a_jump = 0.7, b_jump = 0.5, phi_jump = 1,
              beta0_jump = 0.05, beta_jump = 0.1)

prior <- list(pr_nu_gamma = 1/K, pr_nu_kappa = K^1.1, pr_d_c = sqrt(sqrt(n*p)/2),
              pr_beta0_s2 = 1, pr_beta_s2 = 1, pr_a_s2 = 2, pr_b_s2 = 2,
              pr_phi_mu = 0, pr_phi_s2 = 0.25)

freeze <- c("v_eps", "d_jump", "nu_jump", "a_jump", "b_jump", "phi_jump", "beta0_jump", "beta_jump")
hyper[freeze] <- 0

nsamp <- (niter - nburn) %/% nthin
cat(sprintf("%s\ngrid check: n = %d, p = %d, K = %d, pi = %.2f, %d datasets\n", strrep("=", 66), n, p, K, target_pi, n_rep))
cat(sprintf("grid %d x %d equal-area points, %d cells, %d draws per chain\n", n_ct, n_ph, n_cell, nsamp))
cat(sprintf("%s\n", strrep("=", 66)))

# ------------------------------------------------------------
# Geometry: an orthonormal basis of 1_n^perp and an equal-area grid on the
# sphere it carries, uniform in cos(theta) so no weighting is needed
# ------------------------------------------------------------
B <- qr.Q(qr(cbind(rep(1, n), diag(n))))[, -1, drop = FALSE]
stopifnot(ncol(B) == n - 1, max(abs(colSums(B))) < 1e-10, max(abs(crossprod(B) - diag(n - 1))) < 1e-10)

mid <- function(x) (x[-1] + x[-length(x)]) / 2
g <- expand.grid(
  ct = mid(seq(-1, 1, length.out = n_ct + 1)),
  ph = mid(seq(0, 2 * pi, length.out = n_ph + 1))
)
st  <- sqrt(pmax(1 - g$ct^2, 0))
Zg  <- cbind(g$ct, st * cos(g$ph), st * sin(g$ph))
Ug  <- B %*% t(Zg)
stopifnot(max(abs(colSums(Ug))) < 1e-10, max(abs(sqrt(colSums(Ug^2)) - 1)) < 1e-10)

phi_of  <- function(Z) atan2(Z[, 3], Z[, 2]) %% (2 * pi)
cell_of <- function(Z) (pmin(floor((pmin(pmax(Z[, 1], -1), 1) + 1) / 2 * b_ct) + 1, b_ct) - 1) * b_ph + pmin(floor(phi_of(Z) / (2 * pi) * b_ph) + 1, b_ph)
Agg <- outer(cell_of(Zg), seq_len(n_cell), "==") * 1   # grid points to cells

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
loglik_u <- function(u, d1, v1, a, b, phi, pi_val, Y){
  mu  <- exp(outer(d1 * u, v1) + outer(a, b, "+"))
  lnb <- dnbinom(Y, mu = mu, size = matrix(phi, nrow(Y), ncol(Y)), log = TRUE)
  sum(ifelse(Y > 0, log1p(-pi_val) + lnb, log(pi_val + (1 - pi_val) * exp(lnb))))
}

# ESS of a binary series; rank normalization is meaningless for two values
ess_ind <- function(x) if(sd(x) < 1e-12) NA_real_ else posterior::ess_basic(as.matrix(x))

mi <- function(x, d = 4) sprintf("%.*f (%.*f, %.*f)", d, median(x, na.rm = TRUE), d, min(x, na.rm = TRUE), d, max(x, na.rm = TRUE))

# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------
tv_ok <- tv_ref <- gap_z <- ent <- rep(NA_real_, n_rep)
tv_all <- rep(NA_real_, n_rep)
acc <- eps_fit <- viol <- rep(NA_real_, n_rep)
n_used <- n_seen <- rep(NA_integer_, n_rep)
ess_z  <- matrix(NA_real_, n_rep, 3)
obs_p  <- ex_p <- matrix(NA_real_, n_rep, n_cell)
frozen <- matrix(NA_real_, n_rep, 6, dimnames = list(NULL, c("a", "b", "phi", "d", "beta0", "V")))
failed <- rep(FALSE, n_rep)
z_all  <- z_full <- vector("list", n_rep)
mass_used <- rep(NA_real_, n_rep)
keep   <- NULL

t_start <- proc.time()[3]

# ------------------------------------------------------------
# Replicates
# ------------------------------------------------------------
for(r in seq_len(n_rep)){
  
  set.seed(5000 + r)
  u_true <- as.numeric(B %*% rnorm(n - 1)); u_true <- u_true / sqrt(sum(u_true^2))
  v_true <- rnorm(p)
  v_true <- v_true - mean(v_true)
  v_true <- v_true / sqrt(sum(v_true^2))
  d_true <- runif(1, 2, 4)
  a_true <- rnorm(n, 0, 0.5); b_true <- rnorm(p, 0, 0.5)
  phi_true <- rlnorm(n, prior$pr_phi_mu, sqrt(prior$pr_phi_s2))
  beta0 <- qlogis(target_pi)
  
  mu <- exp(outer(d_true * u_true, v_true) + outer(a_true, b_true, "+"))
  Y  <- matrix(rnbinom(n * p, mu = mu, size = rep(phi_true, p)), n, p) * (1 - matrix(rbinom(n * p, 1, target_pi), n, p))
  
  # exact conditional posterior on the grid; the prior is uniform and the
  # grid is equal-area, so the weights are the normalized likelihood
  ll <- apply(Ug, 2, loglik_u, d1 = d_true, v1 = v_true, a = a_true, b = b_true, phi = phi_true, pi_val = target_pi, Y = Y)
  w  <- exp(ll - max(ll)); w <- w / sum(w)
  ex_p[r, ] <- as.numeric(w %*% Agg)
  
  # the chain starts away from the truth, so a biased kernel is not masked
  # by an initial value already at the mode
  u_init <- as.numeric(B %*% rnorm(n - 1)); u_init <- u_init / sqrt(sum(u_init^2))
  
  fit <- tryCatch(
    MCBSVD(Y = Y, U = matrix(u_init, n, 1), V = matrix(v_true, p, 1),
           D = matrix(d_true, 1, 1), d_tilde = d_true,
           K = K, niter = niter, nburn = nburn, nthin = nthin, nprint = nprint,
           warmup_iter = warmup_iter, adapt_iter = adapt_iter,
           seed = as.integer(1000 + r),
           u_eps = hyper$u_eps, v_eps = hyper$v_eps, lambda = hyper$lambda,
           d_jump = hyper$d_jump,
           pr_nu0 = hyper$pr_nu0, pr_nu_gamma = prior$pr_nu_gamma,
           pr_nu_kappa = prior$pr_nu_kappa, nu_jump = hyper$nu_jump,
           pr_d_c = prior$pr_d_c,
           beta0 = beta0, pr_beta0_s2 = prior$pr_beta0_s2,
           beta0_jump = hyper$beta0_jump,
           beta_r = 0, beta_r_jump = hyper$beta_jump, x_row = rep(0, n),
           beta_c = 0, beta_c_jump = hyper$beta_jump, x_col = rep(0, p),
           pr_beta_s2 = prior$pr_beta_s2,
           a_vec = a_true, pr_a_s2 = prior$pr_a_s2, a_jump = hyper$a_jump,
           b_vec = b_true, pr_b_s2 = prior$pr_b_s2, b_jump = hyper$b_jump,
           phi_vec = phi_true, pr_phi_mu = prior$pr_phi_mu,
           pr_phi_s2 = prior$pr_phi_s2, phi_jump = hyper$phi_jump,
           adapt = TRUE, target_acc_uv = 0.574, target_acc_rw = 0.234,
           adapt_batch = 50, precondition = TRUE, fix_rank = TRUE,
           prior_only = FALSE),
    error = function(e) e)
  
  if(inherits(fit, "error")){
    failed[r] <- TRUE
    cat(sprintf("rep %3d / %d | skipped: %s\n", r, n_rep, conditionMessage(fit)))
    next
  }
  
  # a mis-passed argument would leave a block constant but wrong, so the
  # frozen blocks are compared with the truth, not merely with themselves
  frozen[r, ] <- c(max(abs(sweep(fit$draws$a,   2, a_true))),
                   max(abs(sweep(fit$draws$b,   2, b_true))),
                   max(abs(sweep(fit$draws$phi, 2, phi_true))),
                   max(abs(fit$draws$D[, 1] - d_true)),
                   max(abs(fit$draws$beta0 - beta0)),
                   max(abs(sweep(fit$draws$V[, , 1], 2, v_true))))
  
  Us <- fit$draws$U[, , 1]; Zs <- Us %*% B; 
  S <- nrow(Us)   # nsamp
  viol[r] <- max(fit$constraint$U)
  cid <- cell_of(Zs)
  obs_p[r, ] <- tabulate(cid, nbins = n_cell) / S
  tv_all[r] <- 0.5 * sum(abs(obs_p[r, ] - ex_p[r, ]))
  n_seen[r]  <- length(unique(cid))
  
  # Monte Carlo error of each cell frequency, from the effective sample size
  # of its indicator series; cells too rarely visited are dropped rather than
  # judged. The same quantities give the TV a correct sampler would leave, so
  # the two are computed over the same cells.
  ec <- sapply(seq_len(n_cell), function(cc) ess_ind(as.numeric(cid == cc)))
  ok <- is.finite(ec) & ec * ex_p[r, ] > 5
  if(any(ok)){
    tv_ok[r]  <- 0.5 * sum(abs(obs_p[r, ok] - ex_p[r, ok]))
    tv_ref[r] <- 0.5 * sum(sqrt(2 / pi) * sqrt(ex_p[r, ok] * (1 - ex_p[r, ok]) / ec[ok]))
    z_all[[r]] <- (obs_p[r, ok] - ex_p[r, ok]) / sqrt(ex_p[r, ok] * (1 - ex_p[r, ok]) / ec[ok])
    ka <- is.finite(ec) & ex_p[r, ] > 0
    z_full[[r]] <- (obs_p[r, ka] - ex_p[r, ka]) / sqrt(ex_p[r, ka] * (1 - ex_p[r, ka]) / ec[ka])
    mass_used[r] <- sum(ex_p[r, ok]); n_used[r] <- sum(ok)
  }
  
  # posterior means, the most direct check for bias, in MCSE units
  m_mc <- colMeans(Zs); m_gr <- as.numeric(t(Zg) %*% w)
  ess_z[r, ] <- apply(Zs, 2, ess_1d)
  gap_z[r] <- max(abs(m_mc - m_gr) / (apply(Zs, 2, sd) / sqrt(ess_z[r, ])))

  ent[r] <- -sum(ex_p[r, ] * log(pmax(ex_p[r, ], 1e-300))) / log(n_cell)
  acc[r] <- fit$acc_rate$U[1]; eps_fit[r] <- fit$scale$u_eps[1]

  # Select the dataset with the most concentrated reference probabilities,
  # measured by normalized entropy on the comparison partition.
  if(is.null(keep) || ent[r] < keep$ent)
    keep <- list(Zs = Zs, w = w, cid = cid, m_gr = m_gr, ess = ess_z[r, ], ent = ent[r], rep = r)

  cat(sprintf("rep %3d / %d | TV %.4f (ref %.4f) | mean gap %.2f | ESS %.0f\n",
              r, n_rep, tv_ok[r], tv_ref[r], gap_z[r], median(ess_z[r, ])))
}

t_total <- proc.time()[3] - t_start
ok_rep  <- !failed
zp <- unlist(z_all); zf <- unlist(z_full)

# ------------------------------------------------------------
# Grid-validation summary statistics
# ------------------------------------------------------------
cat(sprintf("\n%s\nFOR THE PAPER\n%s\n", strrep("=", 66), strrep("=", 66)))
cat(sprintf("setting  : n = %d, p = %d, K = %d, dropout %.1f, %d of %d datasets\n",
            n, p, K, target_pi, sum(ok_rep), n_rep))
cat(sprintf("chain    : %d iterations, %d discarded, thinned by %d, %d draws\n",
            niter, nburn, nthin, nsamp))
cat(sprintf("grid     : %d x %d equal-area points, summarized over %d cells\n",
            n_ct, n_ph, n_cell))
cat(sprintf("target   : relative entropy of the cell probabilities %.3f, so the\n",
            median(ent, na.rm = TRUE)))

cat(sprintf("\nFull-partition TV: median %.4f, range %.4f to %.4f\n",
            median(tv_all, na.rm = TRUE), min(tv_all, na.rm = TRUE), max(tv_all, na.rm = TRUE)))

cat(sprintf("\nRestricted half-L1 discrepancy: median %.4f, range %.4f to %.4f\n",
            median(tv_ok, na.rm = TRUE), min(tv_ok, na.rm = TRUE), max(tv_ok, na.rm = TRUE)))
cat(sprintf("Normal-approximation benchmark for the restricted discrepancy : median %.4f\n",
            median(tv_ref, na.rm = TRUE)))
cat(sprintf("  ratio to that reference : median %.2f, max %.2f\n",
            median(tv_ok / tv_ref, na.rm = TRUE), max(tv_ok / tv_ref, na.rm = TRUE)))

cat(sprintf("\nstandardized cell discrepancies (%d values over %d datasets)\n",
            length(zp), sum(ok_rep)))
cat(sprintf("  mean %.3f, sd %.3f, |z| > 2 in %.1f%% (nominal 4.6%%)\n",
            mean(zp), sd(zp), 100 * mean(abs(zp) > 2)))
cat(sprintf("  every visited cell : n = %d, mean %.3f, sd %.3f, |z| > 2 in %.1f%%\n",
            length(zf), mean(zf), sd(zf), 100 * mean(abs(zf) > 2)))
cat(sprintf("  the cells used carry %.4f of the posterior mass (median)\n",
            median(mass_used, na.rm = TRUE)))

cat(sprintf("\nposterior mean gap : %s in MCSE units\n", mi(gap_z, 2)))
cat(sprintf("cells visited      : %d of %d (median), used for z : %d\n",
            as.integer(median(n_seen, na.rm = TRUE)), n_cell,
            as.integer(median(n_used, na.rm = TRUE))))

cat(sprintf("\nacceptance rate    : %s   (target 0.574)\n", mi(acc, 3)))
cat(sprintf("adapted step size  : %s   (initial %.2f)\n", mi(eps_fit, 3), 0.1))
cat(sprintf("ESS, coordinates   : %s of %d draws\n", mi(as.numeric(ess_z), 0), nsamp))
cat(sprintf("constraint violation : max %.3g\n", max(viol, na.rm = TRUE)))
cat(sprintf("frozen blocks      : largest deviation from truth %.3g\n",
            max(frozen, na.rm = TRUE)))
if(max(frozen, na.rm = TRUE) > 1e-10)
  cat("  WARNING: a block that should be held fixed is not at its true value\n")
cat(sprintf("runtime            : %.1f min, %.1f s per dataset\n",
            t_total / 60, t_total / n_rep))

# ------------------------------------------------------------
# Grid-validation figure (redrawn as Main Figure 1 by grid_report.R)
#
#   Read left to right: the exact posterior on the equal-area grid, the draws
#   binned identically and on the same colour scale, and the cell frequencies
#   less the exact cell probabilities standardized by the Monte Carlo standard
#   error implied by the effective sample size of each cell indicator. The
#   colour scale is fixed by the exact posterior; the draws carry Monte Carlo
#   noise above that range and are clipped rather than allowed to stretch the
#   scale and flatten the first panel.
#
#   Written twice, with and without panel titles, and in both formats. The
#   untitled version is the one for the manuscript, where the caption carries
#   the description.
# ------------------------------------------------------------
brk_c <- seq(-1, 1, length.out = n_bin + 1)
brk_p <- seq(0, 2 * pi, length.out = n_bin + 1)
bin_g <- list(cut(phi_of(Zg), brk_p, include.lowest = TRUE), cut(Zg[, 1], brk_c, include.lowest = TRUE))

Wg <- tapply(keep$w, bin_g, sum); Wg[is.na(Wg)] <- 0
Hm <- table(cut(phi_of(keep$Zs), brk_p, include.lowest = TRUE), cut(keep$Zs[, 1], brk_c, include.lowest = TRUE))
Hm <- matrix(as.numeric(Hm), n_bin, n_bin) / sum(Hm)
zl <- c(0, max(Wg))

cat(sprintf("\nfigure: dataset %d, normalized entropy %.3f | display bins %d x %d\n", keep$rep, keep$ent, n_bin, n_bin))
cat(sprintf("  exact max %.5f, draws max %.5f, clipped in %d of %d bins\n", max(Wg), max(Hm), sum(Hm > zl[2]), n_bin^2))

draw_main <- function(titled){
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, if(titled) 2.5 else 1.5, 1))
  ttl <- function(s) if(titled) s else ""

  for(z in list(list(m = Wg, lab = "grid-based reference posterior"),
                list(m = pmin(Hm, zl[2]), lab = "posterior draws")))
    image(mid(brk_p), mid(brk_c), z$m, zlim = zl, main = ttl(z$lab), xlab = expression(varphi), ylab = expression(cos ~ theta))

  qqnorm(zp, pch = 16, cex = 0.3, main = ttl("standardized bin discrepancies"), xlab = "normal quantile", ylab = "observed")
  abline(a = 0, b = 1, col = 2, lwd = 2)
}

for(titled in c(TRUE, FALSE)){
  f <- sprintf("grid_check_main%s", if(titled) "_titled" else "")
  pdf(file.path(PATHS$diag_grid, paste0(f, ".pdf")), width = 12, height = if(titled) 4.2 else 3.8)
  draw_main(titled); dev.off()
  png(file.path(PATHS$diag_grid, paste0(f, ".png")), width = 12, height = if(titled) 4.2 else 3.8, units = "in", res = 300)
  draw_main(titled); dev.off()
}

# ------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------
pdf(file.path(PATHS$diag_grid, "grid_check_diag.pdf"), width = 9, height = 7)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))

plot(ex_p[keep$rep, ], obs_p[keep$rep, ], pch = 16, cex = 0.8,
     xlab = "grid probability", ylab = "MCMC frequency",
     main = sprintf("cell probabilities, dataset %d", keep$rep))
abline(0, 1, col = 2)

plot(keep$Zs[, 1], type = "l", xlab = "draw", ylab = "",
     main = sprintf("z[1], ESS %.0f", keep$ess[1]))
abline(h = keep$m_gr[1], col = 2, lwd = 2)

hist(tv_ok[ok_rep] / tv_ref[ok_rep], breaks = 20, col = "gray80", border = "white",
     xlab = "Restricted discrepancy / benchmark", main = "TV against its reference")
abline(v = 1, col = 2, lwd = 2, lty = 2)

# a nearly uniform target would pass any comparison, so the agreement is
# plotted against how far the target is from uniform
plot(ent, tv_ok / tv_ref, pch = 16, cex = 0.8, xlab = "normalized entropy",
     ylab = "TV / reference", main = "agreement against power")
abline(h = 1, col = 2, lwd = 2, lty = 2)
dev.off()

save(tv_all, tv_ok, tv_ref, z_all, zp, z_full, zf, gap_z, ent, acc, eps_fit, viol,
     ess_z, obs_p, ex_p, n_used, n_seen, mass_used, failed, frozen, keep,
     t_total, n, p, K, target_pi, n_rep, n_ct, n_ph, b_ct, b_ph,
     n_cell, n_bin, niter, nburn, nthin, nsamp, warmup_iter, adapt_iter,
     hyper, prior, freeze, B, Zg, file = file.path(out_dir, "grid_check.RData"))
cat(sprintf("\nsaved to %s\n", out_dir))