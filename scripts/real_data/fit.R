# Fit or load MC-BSVD on data/realdata_input.RData.
# Run from the repository root. Arguments: mode nchain K workers threads.
# The first chain is the reported run (mcbsvd_run.RData); further chains, if
# requested, are saved as mcbsvd_run_chain<index>.RData. Estimates for every
# chain are collected in mcbsvd_fit.RData. All files go to results/real_data/.

rm(list = ls())
source("scripts/paths.R")
work_dir <- normalizePath(".", mustWork = TRUE)
main_dir <- PATHS$core
setwd(work_dir)

suppressPackageStartupMessages({ library(Rcpp); library(RcppArmadillo); library(parallel) })
source(file.path(main_dir, "mcbsvd_utils.R"))
source("scripts/real_data/common.R")   # REPORTED_RUN, run_file()
sourceCpp(file.path(main_dir, "mcbsvd.cpp"))
sourceCpp(file.path(main_dir, "mcbsvd_post.cpp"))

# ------------------------------------------------------------
# Setting
# ------------------------------------------------------------
args    <- commandArgs(trailingOnly = TRUE)
mode    <- if(length(args) >= 1) args[1] else "full"
nchain  <- if(length(args) >= 2) as.integer(args[2]) else 1
K       <- if(length(args) >= 3) as.integer(args[3]) else 100
n_par   <- if(length(args) >= 4) as.integer(args[4]) else min(nchain, parallel::detectCores() %/% 2)
omp_per <- if(length(args) >= 5) as.integer(args[5]) else max(1, parallel::detectCores() %/% max(n_par, 1))
stopifnot(mode %in% c("pilot", "full"), nchain >= 1, K >= 2, n_par >= 1, omp_per >= 1)

# Takes effect in forked workers only. With a single worker the OpenMP runtime
# keeps the thread count it read at start-up, so set OMP_NUM_THREADS before R.
Sys.setenv(OMP_NUM_THREADS = as.character(omp_per),
           OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")

# ------------------------------------------------------------
# Setting
# ------------------------------------------------------------
if(mode == "pilot"){
  niter <- 6000;  nburn <- 3000;  nthin <- 2;  nprint <- 1000
  warmup_iter <- 300; adapt_iter <- 2000
} else {
  niter <- 100000; nburn <- 50000; nthin <- 25; nprint <- 5000
  warmup_iter <- 500; adapt_iter <- 25000
}
stopifnot(warmup_iter <= nburn, adapt_iter <= nburn, niter > nburn)

ncol_block <- 5      # posterior_summaries, allocates S x n x block doubles
rhat_block <- 25     # rhat_summary.
n_ess      <- 5000   # entries of M kept per chain; the same set in every chain

hyper <- list(u_eps = 0.1, v_eps = 0.1, lambda = 10, d_jump = 1,
              pr_nu0 = 0.7, nu_jump = 0.2,
              a_jump = 0.7, b_jump = 0.5, phi_jump = 1,
              beta0_jump = 0.05, beta_jump = 0.1)

chain_dir <- PATHS$real
res_dir   <- PATHS$real
log_dir   <- PATHS$log_real
for(d in c(chain_dir, res_dir, log_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

con <- file(file.path(log_dir, "fit.log"), open = "wt"); sink(con, split = TRUE)
line <- function(ch = "-") cat(strrep(ch, 70), "\n")
rule <- function(txt){ line("="); cat(txt, "\n"); line("=") }
fmt  <- function(x, w = 8, d = 2) paste(sprintf(sprintf("%%%d.%df", w, d), x), collapse = "")

# ------------------------------------------------------------
# Input
# ------------------------------------------------------------
load(file.path(PATHS$data, "realdata_input.RData"))   # Y, cell_type, x_row, x_col, ...
n <- nrow(Y); p <- ncol(Y)
gene_names <- rownames(Y); cell_names <- colnames(Y)
stopifnot(length(x_row) == n, length(x_col) == p, length(cell_type) == p)

# The covariates use the library size over all observed genes, not over the
# selected ones, so they differ from make_covariates(Y). The two should still
# agree closely: check that the difference is a change of scale, not a bug.
cov_chk <- make_covariates(Y)
cat(sprintf("x_row cor with the HVG-based definition %.4f | x_col cor %.4f\n",
            cor(cov_chk$x_row, x_row), cor(cov_chk$x_col, x_col)))

# Same prior scaling as the simulations: kappa = K^1.1 and slab mean c = sqrt(sqrt(n*p)/2).
prior <- list(pr_nu_gamma = 1/K, pr_nu_kappa = K^1.1, pr_d_c = sqrt(sqrt(n*p)/2),
              pr_beta0_s2 = 1, pr_beta_s2 = 1, pr_a_s2 = 5, pr_b_s2 = 5,
              pr_phi_mu = 0, pr_phi_s2 = 0.25)
nsamp <- (niter - nburn) %/% nthin

rule(sprintf("fit.R [%s] | %s", mode, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Y: %d genes x %d cells | zero rate %.4f | library size median %.0f\n", n, p, mean(Y == 0), median(colSums(Y))))
cat(sprintf("annotated types: %d | %s\n", nlevels(cell_type), paste(sprintf("%s %d", levels(cell_type), table(cell_type)), collapse = ", ")))
cat(sprintf("K = %d | nchain = %d | draws per chain = %d\n", K, nchain, nsamp))
cat(sprintf("niter %d, nburn %d, nthin %d | warmup %d, adapt %d\n", niter, nburn, nthin, warmup_iter, adapt_iter))
cat(sprintf("slab mean c = %.1f | blocks: ncol %d / rhat %d\n", prior$pr_d_c, ncol_block, rhat_block))
cat(sprintf("parallel: %d workers x %d OpenMP threads, of %d cores\n", n_par, omp_per, parallel::detectCores()))
line("=")

# ------------------------------------------------------------
# Posterior summaries of M without a truth.
#   posterior_summaries wants one, so zeros are passed; that leaves M_hat,
#   M_lo, M_hi, M_ess and AB_hat correct and makes rel_M, cp_M, rel_AB and
#   cp_AB meaningless, so those four are dropped rather than left to be
#   picked up by mistake. The seed fixes the entry set, so chain c and
#   chain c' return the same entries and the across-chain R-hat lines up.
# ------------------------------------------------------------
summarize_real <- function(pp, fit, ncol_block = 5, n_ess = 5000, seed = 1){
  out <- posterior_summaries(
    U_cube = aperm(pp$U, c(2, 3, 1)), V_cube = aperm(pp$V, c(2, 3, 1)),
    D_mat  = pp$D, a_mat  = fit$draws$a, b_mat = fit$draws$b,
    M0 = matrix(0, dim(pp$U)[2], dim(pp$V)[2]),
    a0     = rep(0, dim(pp$U)[2]), b0 = rep(0, dim(pp$V)[2]),
    level  = 0.95, ncol_block = ncol_block, n_ess = n_ess, seed = seed)
  out[c("rel_M", "cp_M", "rel_AB", "cp_AB")] <- NULL
  out
}

# ------------------------------------------------------------
# Stored settings guard against reusing a completed run with different settings.
# run_chain() loads an existing completed run; it does not resume partial MCMC.
# The number of chains is not part of the settings, so chains can be added later.
# ------------------------------------------------------------
sig_now <- list(mode = mode, K = K, dim_Y = dim(Y),
                niter = niter, nburn = nburn, nthin = nthin,
                warmup_iter = warmup_iter, adapt_iter = adapt_iter,
                hyper = hyper, prior = prior)
f_sig <- file.path(chain_dir, "settings.rds")
if(file.exists(f_sig)){
  sig_old <- readRDS(f_sig)
  if(!identical(sig_old, sig_now)){
    d <- names(which(!mapply(identical, sig_old[names(sig_now)], sig_now)))
    stop(sprintf(paste("The results directory holds a run with different settings (%s differ).",
                       "Clear %s, or start a new folder."),
                 paste(d, collapse = ", "), chain_dir))
  }
} else saveRDS(sig_now, f_sig)

# ============================================================
# Part 1. Sampling
# ============================================================
rule("Part 1. Sampling")

# Run index r: get_init_values() calls set.seed(42 * r) and MCBSVD() uses seed = r.
# The first chain is the reported run (r = 5); further chains use r = 6, 7, ...
chain_ids <- REPORTED_RUN + seq_len(nchain) - 1L
inits <- lapply(chain_ids, function(cid) get_init_values(Y, K = K, chain_id = cid))
names(inits) <- as.character(chain_ids)
cat("initial singular values, by chain\n")
cat(sprintf("  slot        %s\n", paste(sprintf("%8d", seq_len(K)), collapse = "")))
for(ch in seq_len(nchain)) cat(sprintf("  init d [%d]  %s\n", ch, fmt(inits[[ch]]$d_tilde)))
cat(sprintf("\ninit beta0 by chain : %s\n",  paste(sprintf("%.3f", vapply(inits, `[[`, numeric(1), "beta0")), collapse = " ")))
cat(sprintf("init phi, median    : %s\n\n", paste(sprintf("%.2f", vapply(inits, function(i) median(i$phi), numeric(1))), collapse = " ")))

# Each worker writes its own file and returns nothing. Passing the fitted
# object back through the fork would mean serializing several hundred MB per
# chain, and the parent reads them one at a time below in any case.
run_chain <- function(cid){
  f_out <- run_file(cid)
  if(file.exists(f_out)) return(sprintf("chain %d already present, skipped", cid))

  f_log <- file.path(log_dir, sprintf("progress_chain%d.log", cid))
  lg <- file(f_log, open = "wt"); sink(lg, type = "output"); sink(lg, type = "message")
  on.exit({ sink(type = "message"); sink(type = "output"); close(lg) }, add = TRUE)

  t0   <- proc.time()[3]
  init <- inits[[as.character(cid)]]
  fit <- MCBSVD(
    Y = Y, U = init$U, V = init$V, D = init$D, d_tilde = init$d_tilde,
    K = K, niter = niter, nburn = nburn, nthin = nthin, nprint = nprint,
    warmup_iter = warmup_iter, adapt_iter = adapt_iter, seed = as.integer(cid),
    u_eps = hyper$u_eps, v_eps = hyper$v_eps, lambda = hyper$lambda,
    d_jump = hyper$d_jump,
    pr_nu0 = hyper$pr_nu0, pr_nu_gamma = prior$pr_nu_gamma,
    pr_nu_kappa = prior$pr_nu_kappa, nu_jump = hyper$nu_jump,
    pr_d_c = prior$pr_d_c,
    beta0  = init$beta0,  pr_beta0_s2 = prior$pr_beta0_s2, beta0_jump = hyper$beta0_jump,
    beta_r = init$beta_r, beta_r_jump = hyper$beta_jump, x_row = x_row,
    beta_c = init$beta_c, beta_c_jump = hyper$beta_jump, x_col = x_col,
    pr_beta_s2 = prior$pr_beta_s2,
    a_vec = init$a, pr_a_s2 = prior$pr_a_s2, a_jump = hyper$a_jump,
    b_vec = init$b, pr_b_s2 = prior$pr_b_s2, b_jump = hyper$b_jump,
    phi_vec = init$phi, pr_phi_mu = prior$pr_phi_mu, pr_phi_s2 = prior$pr_phi_s2,
    phi_jump = hyper$phi_jump,
    adapt = TRUE, target_acc_uv = 0.574, target_acc_rw = 0.234,
    adapt_batch = 50, precondition = TRUE, fix_rank = FALSE, prior_only = FALSE)

  # A backup of the draws before post-processing: an error there would
  # otherwise lose the whole sampling run. Removed once the run file is
  # written; if it is still there, post-process it by hand.
  f_fit <- file.path(chain_dir, sprintf("mcbsvd_checkpoint_chain%d.RData", cid))
  save(fit, file = f_fit)

  # post-processing runs in the worker as well, so that it is parallel too
  pp <- post_process(fit)
  mm <- summarize_real(pp, fit, seed = 1)
  es <- ess_summary(pp, fit, mm)

  # Compact estimates for summarize.R, without the U and V draws.
  # Retain pointwise type-8 credible intervals for the factor diagnostic plots.
  qq <- function(A, pr) apply(A, c(2, 3), quantile, probs = pr, type = 8, names = FALSE)

  est <- list(
    chain = cid,
    U_hat = pp$U_hat, V_hat = pp$V_hat, d_hat = pp$d_hat,
    U_lo = qq(pp$U, 0.025), U_hi = qq(pp$U, 0.975),
    V_lo = qq(pp$V, 0.025), V_hi = qq(pp$V, 0.975),
    sel = pp$sel, ord = pp$ord, K_hat = pp$K_hat,
    D = pp$D, Z = pp$Z, d_tilde = pp$d_tilde,          # nsamp x K, small
    logpost = as.numeric(fit$draws$logpost),
    beta0 = as.numeric(fit$draws$beta0),
    beta_r = as.numeric(fit$draws$beta_r),
    beta_c = as.numeric(fit$draws$beta_c),
    M_hat = mm$M_hat, M_lo = mm$M_lo, M_hi = mm$M_hi,
    AB_hat = mm$AB_hat, W_prob = fit$W_prob,
    ess = es, ess_idx = mm$ess_idx,
    acc_rate = fit$acc_rate, n_attempt = fit$n_attempt, scale = fit$scale,
    trace = fit$trace, setting = fit$setting,
    viol_U = max(fit$constraint$U), viol_V = max(fit$constraint$V),
    a_mean = colMeans(fit$draws$a), b_mean = colMeans(fit$draws$b),
    phi_mean = colMeans(fit$draws$phi),
    elapsed = proc.time()[3] - t0)

  save(fit, pp, mm, est, file = f_out)
  unlink(f_fit)
  sprintf("chain %d done in %.1f min, K_hat %d, %d threads", cid, est$elapsed / 60, pp$K_hat, fit$setting$n_threads)
}

t_start <- proc.time()[3]; t_started <- Sys.time()
cat(sprintf("launching %d chains, %d at a time; follow one with\n", nchain, n_par))
cat(sprintf("  tail -f %s\n\n", file.path(log_dir, sprintf("progress_chain%d.log", chain_ids[1]))))

# The log connection is released while the workers exist. A forked child
# inherits the parent's open connections, and closing them as it exits leaves
# the parent sinking into a connection that is no longer there, which ends the
# session without a message. The children write their own progress files.
sink()
msg <- if(n_par > 1){
  mclapply(chain_ids, run_chain, mc.cores = n_par, mc.preschedule = FALSE)
} else {
  lapply(chain_ids, run_chain)
}
sink(con, split = TRUE)

for(m in msg) cat(" ", if(inherits(m, "try-error")) paste("FAILED:", m) else m, "\n")
bad <- vapply(msg, function(m) inherits(m, "try-error") || is.null(m), logical(1))
if(any(bad)) stop(sprintf("chains failed: %s", paste(which(bad), collapse = ", ")))
cat(sprintf("\nsampling wall clock %.1f min\n", (proc.time()[3] - t_start) / 60))

# ============================================================
# Part 2. Convergence diagnostics
# ============================================================
rule("Part 2. Convergence")

# Collect compact estimates for summarize.R.
ests <- lapply(chain_ids, function(c){
  e <- new.env(); load(run_file(c), envir = e); e$est
})

cat("K_hat by chain:", paste(vapply(ests, `[[`, numeric(1), "K_hat"), collapse = ", "), "\n")
cat("max log posterior by chain:",paste(sprintf("%.1f", vapply(ests, function(e) max(e$logpost), numeric(1))), collapse = ", "), "\n\n")

cat("selection probability, by chain\n")
for(c in seq_len(nchain)) cat(sprintf("  chain %d  %s\n", c, fmt(ests[[c]]$sel, 8, 3)))
cat("\nposterior d, by chain\n")
for(c in seq_len(nchain)) cat(sprintf("  chain %d  %s\n", c, fmt(ests[[c]]$d_hat)))

# R-hat needs the draws of every chain at once. They are loaded here and
# released immediately afterwards.
rh <- NULL
if(nchain > 1){
  cat("\nloading draws for R-hat\n")
  fits <- lapply(chain_ids, function(c){
    e <- new.env(); load(run_file(c), envir = e); e$fit
  })
  rh <- rhat_summary(fits, block = rhat_block)
  rm(fits); gc(verbose = FALSE)

  rall <- unlist(rh$rhat); rall <- rall[is.finite(rall)]
  cat("\n")
  cat(sprintf("R-hat M      max %.3f | median %.3f | frac > 1.1 %.3f | frac > 1.05 %.3f | frac > 1.01 %.3f\n",
              max(rh$rhat$M, na.rm = TRUE), median(rh$rhat$M, na.rm = TRUE),
              mean(rh$rhat$M > 1.1, na.rm = TRUE), mean(rh$rhat$M > 1.05, na.rm = TRUE), mean(rh$rhat$M > 1.01, na.rm = TRUE)))
  for(nm in c("a", "b", "phi", "d"))
    cat(sprintf("R-hat %-7s max %.3f | median %.3f\n", nm,
                max(rh$rhat[[nm]], na.rm = TRUE), median(rh$rhat[[nm]], na.rm = TRUE)))
  cat(sprintf("R-hat beta   %.3f / %.3f / %.3f | logpost %.3f\n",
              rh$rhat$beta0, rh$rhat$beta_r, rh$rhat$beta_c, rh$rhat$logpost))
  cat(sprintf("R-hat max over every block: %.3f\n", max(rall)))
  cat(sprintf("ESS pooled   M median %.0f | a %.0f | b %.0f | phi %.0f | logpost %.0f\n",
              median(rh$ess$M, na.rm = TRUE), median(rh$ess$a), median(rh$ess$b),
              median(rh$ess$phi), rh$ess$logpost))
} else cat("\nsingle chain: R-hat across chains not available\n")

cat("\neffective sample size within each chain, median\n")
ess_tab <- t(vapply(ests, function(e) e$ess[, "median"], numeric(nrow(ests[[1]]$ess))))
rownames(ess_tab) <- paste("chain", chain_ids); print(round(ess_tab, 1))

cat("\nacceptance rates, active dimensions\n")
acc_tab <- t(vapply(ests, function(e){
  act <- which(e$sel > 0.5); if(!length(act)) act <- 1
  s   <- e$ord[act]
  c(U = median(e$acc_rate$U[s], na.rm = TRUE), V = median(e$acc_rate$V[s], na.rm = TRUE),
    d = median(e$acc_rate$d_tilde[s], na.rm = TRUE), nu = median(e$acc_rate$nu, na.rm = TRUE),
    a = median(e$acc_rate$a), b = median(e$acc_rate$b), phi = median(e$acc_rate$phi),
    b0 = e$acc_rate$beta0, br = e$acc_rate$beta_r, bc = e$acc_rate$beta_c)
}, numeric(10)))
rownames(acc_tab) <- paste("chain", chain_ids); print(round(acc_tab, 3))

cat("\nadapted proposal scales, median over dimensions\n")
sc_tab <- t(vapply(ests, function(e)
  c(u_eps = median(e$scale$u_eps), v_eps = median(e$scale$v_eps),
    d_jump = median(e$scale$d_jump), nu_jump = median(e$scale$nu_jump),
    b0 = e$scale$beta0_jump, br = e$scale$beta_r_jump, bc = e$scale$beta_c_jump,
    a = e$scale$a_jump, b = e$scale$b_jump, phi = e$scale$phi_jump), numeric(10)))
rownames(sc_tab) <- paste("chain", chain_ids); print(round(sc_tab, 4))

cat("\nconstraint violation, Z flips, runtime\n")
for(c in seq_len(nchain))
  cat(sprintf("  chain %d  U %.1e  V %.1e | flips post-burn-in %d | %.1f min | %d threads\n",
              c, ests[[c]]$viol_U, ests[[c]]$viol_V, sum(ests[[c]]$n_attempt$flip_post),
              ests[[c]]$elapsed / 60, ests[[c]]$setting$n_threads))

cat("\ndropout coefficients, posterior mean by chain\n")
beta_tab <- t(vapply(ests, function(e) c(beta0 = mean(e$beta0), beta_r = mean(e$beta_r),
                                         beta_c = mean(e$beta_c)), numeric(3)))
rownames(beta_tab) <- paste("chain", chain_ids); print(round(beta_tab, 3))

# Pr(w = 1 | y = 0), the posterior probability that an observed zero is
# structural. No truth to score it against, so what is reported is its
# distribution and how far the chains agree on it entry by entry.
zi <- which(Y == 0)
Wp <- vapply(ests, function(e) e$W_prob[zi], numeric(length(zi)))
cat(sprintf("\nPr(w = 1 | y = 0) over the %d observed zeros\n", length(zi)))
for(c in seq_len(nchain))
  cat(sprintf("  chain %d  mean %.4f  quartiles %s\n", c, mean(Wp[, c]),
              paste(sprintf("%.3f", quantile(Wp[, c], c(.25, .5, .75))), collapse = " ")))
if(nchain > 1)
  cat(sprintf("  correlation between chains: min %.4f, median %.4f\n",
              min(cor(Wp)[upper.tri(diag(nchain))]), median(cor(Wp)[upper.tri(diag(nchain))])))

# ============================================================
# Part 3. Save
# ============================================================
t_total <- proc.time()[3] - t_start
sess <- sessionInfo()
run_info <- list(started = t_started, finished = Sys.time(), mode = mode,
                 host = Sys.info()[["nodename"]], n_par = n_par, omp_per = omp_per,
                 threads = vapply(ests, function(e) e$setting$n_threads, numeric(1)),
                 elapsed_min = vapply(ests, function(e) e$elapsed / 60, numeric(1)))

save(ests, rh, ess_tab, acc_tab, sc_tab, beta_tab,
     Y, cell_type, x_row, x_col, gene_names, cell_names, hvg_genes,
     K, nchain, niter, nburn, nthin, nsamp, warmup_iter, adapt_iter,
     hyper, prior, ncol_block, rhat_block, n_ess, mode,
     run_info, sess, t_total,
     file = file.path(res_dir, "mcbsvd_fit.RData"))

line("=")
cat(sprintf("total %.1f min | chains in %s\n", t_total / 60, chain_dir))
cat(sprintf("saved %s\n", file.path(res_dir, "mcbsvd_fit.RData")))
cat("next: Rscript --vanilla scripts/real_data/summarize.R\n")
line("=")
sink(); close(con)
