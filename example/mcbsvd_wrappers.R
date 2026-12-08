# Wrappers around the MC-BSVD sampler used by the example in README.md:
# fit_mcbsvd() runs one chain with the settings of the simulation study,
# print_mcbsvd() prints posterior summaries, plot_mcbsvd() draws diagnostics.
# Source from the repository root.

suppressPackageStartupMessages({ library(Rcpp); library(RcppArmadillo) })
source("mcbsvd/mcbsvd_utils.R")
source("mcbsvd/mcbsvd_plot.R")
sourceCpp("mcbsvd/mcbsvd.cpp")

# Y: count matrix (rows are the units with dispersions phi_i, e.g. genes).
# K: number of candidate dimensions.
fit_mcbsvd <- function(Y, K, niter = 30000, nburn = 10000, nthin = 10,
                       warmup_iter = 300, adapt_iter = 8000, nprint = 5000, seed = 1L){
  n <- nrow(Y); p <- ncol(Y)
  cov  <- make_covariates(Y)
  init <- get_init_values(Y, K = K, chain_id = seed)
  fit <- MCBSVD(
    Y = Y, U = init$U, V = init$V, D = init$D, d_tilde = init$d_tilde,
    K = K, niter = niter, nburn = nburn, nthin = nthin, nprint = nprint,
    warmup_iter = warmup_iter, adapt_iter = adapt_iter, seed = as.integer(seed),
    u_eps = 0.1, v_eps = 0.1, lambda = 1, d_jump = 0.5,
    pr_nu0 = 0.7, pr_nu_gamma = 1/K, pr_nu_kappa = K^1.1, nu_jump = 0.2,
    pr_d_c = sqrt(sqrt(n*p)/2),
    beta0  = init$beta0,  pr_beta0_s2 = 1, beta0_jump = 0.05,
    beta_r = init$beta_r, beta_r_jump = 0.1, x_row = cov$x_row,
    beta_c = init$beta_c, beta_c_jump = 0.1, x_col = cov$x_col,
    pr_beta_s2 = 1,
    a_vec = init$a, pr_a_s2 = 2, a_jump = 0.7,
    b_vec = init$b, pr_b_s2 = 2, b_jump = 0.5,
    phi_vec = init$phi, pr_phi_mu = 0, pr_phi_s2 = 0.25, phi_jump = 1,
    adapt = TRUE, target_acc_uv = 0.574, target_acc_rw = 0.234,
    adapt_batch = 50, precondition = TRUE, fix_rank = FALSE, prior_only = FALSE
  )
  list(fit = fit, pp = post_process(fit))
}

# Posterior inclusion probability and singular value of every dimension, and the
# dropout coefficients, with 95% intervals and bulk effective sample sizes.
print_mcbsvd <- function(obj, digits = 3){
  fit <- obj$fit; pp <- obj$pp
  row <- function(x) c(mean = mean(x), sd = sd(x),
                       quantile(x, c(0.025, 0.975), type = 8, names = FALSE),
                       ess = if(sd(x) > 0) ess_1d(x) else NA)
  tab <- rbind(
    t(sapply(seq_len(ncol(pp$D)), function(k) row(pp$D[, k]))),
    t(sapply(c("beta0", "beta_r", "beta_c"), function(nm) row(fit$draws[[nm]]))))
  colnames(tab) <- c("mean", "sd", "2.5%", "97.5%", "ess")
  rownames(tab) <- c(sprintf("d[%d]", seq_len(ncol(pp$D))), "beta0", "beta_r", "beta_c")
  tab <- cbind(pip = c(pp$sel, rep(NA, 3)), tab)

  cat(sprintf("%d draws, %.0f s on %d thread(s)\n", nrow(pp$D),
              fit$setting$runtime_sec, fit$setting$n_threads))
  cat(sprintf("selected dimensions (pip > 0.5): %d\n\n", pp$K_hat))
  print(round(tab, digits), na.print = "")
  invisible(tab)
}

# Traces of the log posterior, the selected rank and the selected singular
# values, and the posterior inclusion probabilities. With `truth` (a list from
# generate_zinb_data) the true values are drawn in red.
plot_mcbsvd <- function(obj, truth = NULL, file = NULL, n_d = 3){
  fit <- obj$fit; pp <- obj$pp; K <- ncol(pp$D)
  if(!is.null(file)){ png(file, width = 1800, height = 1000, res = 150); on.exit(dev.off()) }
  op <- par(mfrow = c(2, 3), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0)); on.exit(par(op), add = TRUE)

  trace_plain(fit$draws$logpost, "log posterior")
  trace_plain(rowSums(pp$Z), "selected rank per draw", ylim = c(0, K))
  if(!is.null(truth)) abline(h = length(truth$d0), col = "red", lwd = 1.5)
  barplot(pp$sel, names.arg = seq_len(K), ylim = c(0, 1), col = "grey70",
          main = "posterior inclusion probability", cex.main = 0.85)
  abline(h = 0.5, lty = 3)

  mt  <- match_truth(pp, truth)
  act <- which(pp$sel > 0.5)
  for(k in act[seq_len(min(n_d, length(act)))])
    trace_panel(pp$D[, k], sprintf("d[%d]", k),
                if(is.null(truth) || is.na(mt$truth[k])) NULL else truth$d0[mt$truth[k]], digits = 1)
  invisible(NULL)
}

# Singular vectors: for each of the first n_d selected dimensions, the trace of
# the entry in row `row` of U and of V;
# the constraint violation of every draw (|u_k'u_k - 1|, |u_k'u_l| and |1'u_k|,
# maximum over k and l); and the geodesic distance between consecutive draws
# of the first selected column of U. Draws are aligned by post_process; signs
# follow the truth.
plot_factors_mcbsvd <- function(obj, truth = NULL, file = NULL, n_d = 3, row = 1){
  fit <- obj$fit; pp <- obj$pp
  if(!is.null(file)){ png(file, width = 1800, height = 1500, res = 150); on.exit(dev.off()) }
  op <- par(mfrow = c(3, 3), mar = c(2.5, 3, 2, 1), mgp = c(1.6, 0.5, 0)); on.exit(par(op), add = TRUE)

  mt   <- match_truth(pp, truth)
  dims <- which(pp$sel > 0.5)[seq_len(min(n_d, pp$K_hat))]
  for(nm in c("U", "V")){
    A  <- pp[[nm]]
    A0 <- if(is.null(truth)) NULL else truth[[paste0(nm, "0")]]
    for(k in dims){
      trace_panel(A[, row, k] * mt$sgn[k], sprintf("%s[%d,%d]", nm, row, k),
                  if(is.null(A0) || is.na(mt$truth[k])) NULL else A0[row, mt$truth[k]])
    }
    for(q in seq_len(n_d - length(dims))) plot.new()
  }

  cols <- c("black", "steelblue", "orange")
  for(nm in c("U", "V")){
    v <- pmax(fit$constraint[[nm]], 1e-17)
    matplot(v, type = "l", lty = 1, col = cols, log = "y", ylim = c(1e-17, 1e-11),
            xlab = "", ylab = "", main = sprintf("%s constraint violation", nm), cex.main = 0.85)
    legend("topright", fit$constraint$columns, col = cols, lty = 1, bty = "n", cex = 0.8)
  }
  X <- pp$U[, , dims[1]]; S <- nrow(X)
  ang <- acos(pmax(pmin(rowSums(X[-1, ] * X[-S, ]), 1), -1))
  trace_plain(ang, sprintf("U[,%d] geodesic step (median %.3f rad)", dims[1], median(ang)))
  invisible(NULL)
}
