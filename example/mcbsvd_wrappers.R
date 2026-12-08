# Wrappers around the MC-BSVD sampler used by the example in README.md:
# fit_mcbsvd() runs one chain with the settings of the simulation study,
# print_mcbsvd() prints posterior summaries, and plot_mcbsvd() and
# plot_factors_mcbsvd() draw diagnostics.
# Source from the repository root.

suppressPackageStartupMessages({ library(Rcpp); library(RcppArmadillo) })
source("mcbsvd/mcbsvd_utils.R")
source("mcbsvd/mcbsvd_plot.R")
sourceCpp("mcbsvd/mcbsvd.cpp")

# Y: count matrix (rows are the units with dispersions phi_i, e.g. genes).
# K: number of candidate dimensions.
fit_mcbsvd <- function(Y, K, niter = 60000, nburn = 30000, nthin = 10,
                       warmup_iter = 300, adapt_iter = 10000, nprint = 10000, seed = 1L){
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

# Posterior summaries with 95% intervals and bulk effective sample sizes: the
# inclusion probability and singular value of every dimension, entry `row` of
# each selected column of U and V, entry `row` of a, b and phi, and the dropout
# coefficients. Then the median effective sample size over all entries of each
# vector parameter, and the acceptance rates. With `truth` (a list from
# generate_zinb_data) the true values are added, with the signs of U and V
# matched to the posterior.
print_mcbsvd <- function(obj, truth = NULL, row = 1, digits = 3){
  fit <- obj$fit; pp <- obj$pp; K <- ncol(pp$D)
  act <- which(pp$sel > 0.5)
  ess <- function(x) if(sd(x) > 0) ess_1d(x) else NA
  summ <- function(x) c(mean = mean(x), sd = sd(x),
                        quantile(x, c(0.025, 0.975), type = 8, names = FALSE), ess = ess(x))

  rows <- c(
    setNames(lapply(seq_len(K), function(k) pp$D[, k]), sprintf("d[%d]", seq_len(K))),
    setNames(lapply(act, function(k) pp$U[, row, k]), sprintf("U[%d,%d]", row, act)),
    setNames(lapply(act, function(k) pp$V[, row, k]), sprintf("V[%d,%d]", row, act)),
    setNames(lapply(c("a", "b", "phi"), function(nm) fit$draws[[nm]][, row]),
             sprintf("%s[%d]", c("a", "b", "phi"), row)),
    lapply(c(beta0 = "beta0", beta_r = "beta_r", beta_c = "beta_c"), function(nm) fit$draws[[nm]]))
  tab <- t(sapply(rows, summ))
  colnames(tab) <- c("mean", "sd", "2.5%", "97.5%", "ess")
  tab <- cbind(pip = c(pp$sel, rep(NA, nrow(tab) - K)), tab)
  if(!is.null(truth)){
    mt <- match_truth(pp, truth)
    tv <- function(A0, k) if(is.na(mt$truth[k])) NA else A0[row, mt$truth[k]] * mt$sgn[k]
    true <- c(ifelse(is.na(mt$truth), 0, truth$d0[mt$truth]),
              sapply(act, function(k) tv(truth$U0, k)),
              sapply(act, function(k) tv(truth$V0, k)),
              truth$a0[row], truth$b0[row], truth$phi0[row],
              truth$beta0, truth$beta_r, truth$beta_c)
    tab <- cbind(tab[, 1, drop = FALSE], true = true, tab[, -1])
  }

  med_ess <- function(X) median(apply(X, 2, ess), na.rm = TRUE)
  slot <- pp$ord[act]                       # sampler slots of the selected dimensions
  acc  <- fit$acc_rate

  cat(sprintf("%d draws, %.0f s on %d thread(s)\n", nrow(pp$D),
              fit$setting$runtime_sec, fit$setting$n_threads))
  cat(sprintf("selected dimensions (pip > 0.5): %d\n\n", pp$K_hat))
  print(round(tab, digits), na.print = "")
  cat(sprintf("\nmedian ess over entries: U %.0f, V %.0f (selected columns), a %.0f, b %.0f, phi %.0f\n",
              med_ess(matrix(pp$U[, , act], nrow(pp$U))), med_ess(matrix(pp$V[, , act], nrow(pp$V))),
              med_ess(fit$draws$a), med_ess(fit$draws$b), med_ess(fit$draws$phi)))
  cat(sprintf("acceptance: U %.2f, V %.2f (target 0.574); d %.2f, a %.2f, b %.2f, phi %.2f (target 0.234)\n",
              mean(acc$U[slot]), mean(acc$V[slot]), mean(acc$d_tilde[slot]),
              mean(acc$a), mean(acc$b), mean(acc$phi)))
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

# Singular vectors, U in the left column and V in the right: the trace of the
# entry in row `row` of each of the first n_d selected columns; the constraint
# violation of every draw (|u_k'u_k - 1|, |u_k'u_l| and |1'u_k|, maximum over
# k and l); and the geodesic distance between consecutive draws of the first
# selected column. Draws are aligned by post_process; signs follow the truth.
plot_factors_mcbsvd <- function(obj, truth = NULL, file = NULL, n_d = 2, row = 1){
  fit <- obj$fit; pp <- obj$pp
  dims <- which(pp$sel > 0.5)[seq_len(min(n_d, pp$K_hat))]
  nr   <- length(dims) + 2
  if(!is.null(file)){ png(file, width = 1600, height = 450 * nr, res = 150); on.exit(dev.off()) }
  op <- par(mfrow = c(nr, 2), mar = c(2.5, 3, 2, 1), mgp = c(1.6, 0.5, 0)); on.exit(par(op), add = TRUE)

  mt <- match_truth(pp, truth)
  for(k in dims) for(nm in c("U", "V")){
    A0 <- if(is.null(truth)) NULL else truth[[paste0(nm, "0")]]
    trace_panel(pp[[nm]][, row, k] * mt$sgn[k], sprintf("%s[%d,%d]", nm, row, k),
                if(is.null(A0) || is.na(mt$truth[k])) NULL else A0[row, mt$truth[k]])
  }

  cols <- c("black", "steelblue", "orange")
  for(nm in c("U", "V")){
    v <- pmax(fit$constraint[[nm]], 1e-17)
    matplot(v, type = "l", lty = 1, col = cols, log = "y", ylim = c(1e-17, 1e-11),
            xlab = "", ylab = "", main = sprintf("%s constraint violation", nm), cex.main = 0.85)
    legend("topright", fit$constraint$columns, col = cols, lty = 1, bty = "n", cex = 0.8)
  }
  for(nm in c("U", "V")){
    X <- pp[[nm]][, , dims[1]]; S <- nrow(X)
    ang <- acos(pmax(pmin(rowSums(X[-1, ] * X[-S, ]), 1), -1))
    trace_plain(ang, sprintf("%s[,%d] geodesic step (median %.3f rad)", nm, dims[1], median(ang)))
  }
  invisible(NULL)
}
