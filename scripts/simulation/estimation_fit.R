# Fit MC-BSVD estimation experiments; save blocks in results/simulation/estimation/.
# Run from the repository root. Arguments: n p target_pi ndat nchain n_plot first_dat.
# Then run estimation_combine.R and estimation_report.R; see README.md for the study settings.

rm(list = ls())
source("scripts/paths.R")

library(Rcpp); library(RcppArmadillo)
source("mcbsvd/mcbsvd_utils.R")
source("mcbsvd/mcbsvd_plot.R")
sourceCpp("mcbsvd/mcbsvd.cpp")
sourceCpp("mcbsvd/mcbsvd_post.cpp")

# ------------------------------------------------------------
# Setting
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n         <- if(length(args) >= 1) as.integer(args[1]) else 100
p         <- if(length(args) >= 2) as.integer(args[2]) else 50
target_pi <- if(length(args) >= 3) as.numeric(args[3]) else 0.5
ndat      <- if(length(args) >= 4) as.integer(args[4]) else 1
nchain    <- if(length(args) >= 5) as.integer(args[5]) else 1
n_plot    <- if(length(args) >= 6) as.integer(args[6]) else 1
d0        <- if(length(args) >= 7) as.integer(args[7]) else 1L
dats      <- d0:(d0 + ndat - 1L)

K0 <- 3; K <- 8; tau <- 1
niter <- 60000; nburn <- 30000; nthin <- 10; nprint <- 10000
warmup_iter <- 300; adapt_iter <- 10000

# Post-processing block sizes. Both allocate S x n x block doubles, so they
# are the memory bottleneck at large n: keep them small rather than fast.
ncol_block  <- 5     # posterior_summaries
rhat_block  <- 5     # rhat_summary
n_ess       <- 5000  # entries of M whose draws are returned for the ESS

res_dir  <- PATHS$estimation
tag      <- sprintf("n%d_p%d_pi%.1f_d%03d", n, p, target_pi, d0)
plot_dir <- file.path(PATHS$diag_estimation, sprintf("n%d_p%d_pi%.1f", n, p, target_pi))
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

hyper <- list(u_eps = 0.1, v_eps = 0.1, lambda = 1, d_jump = 0.5,
              pr_nu0 = 0.7, nu_jump = 0.2,
              a_jump = 0.7, b_jump = 0.5, phi_jump = 1,
              beta0_jump = 0.05, beta_jump = 0.1)

prior <- list(pr_nu_gamma = 1/K, pr_nu_kappa = K^1.1, pr_d_c = sqrt(sqrt(n*p)/2),
              pr_beta0_s2 = 1, pr_beta_s2 = 1, pr_a_s2 = 2, pr_b_s2 = 2,
              pr_phi_mu = 0, pr_phi_s2 = 0.25)

nsamp <- (niter - nburn) %/% nthin

line <- function(ch = "-") cat(strrep(ch, 66), "\n")
fmt  <- function(x, w = 8, d = 2) paste(sprintf(sprintf("%%%d.%df", w, d), x), collapse = "")

line("=")
cat(sprintf("n = %d, p = %d, target_pi = %.1f, K0 = %d, K = %d\n", n, p, target_pi, K0, K))
cat(sprintf("ndat = %d, nchain = %d, draws per chain = %d\n", ndat, nchain, nsamp))
cat(sprintf("niter %d, nburn %d, nthin %d | warmup %d, adapt %d\n",
            niter, nburn, nthin, warmup_iter, adapt_iter))
cat(sprintf("slab mean c = %.1f, blocks: ncol %d / rhat %d\n",
            prior$pr_d_c, ncol_block, rhat_block))
line("=")

# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------
res <- data.frame(
  dat = dats,
  zero_total = NA_real_, zero_struct = NA_real_,
  K_hat = NA_integer_, correct = NA,
  rel_M = NA_real_, rel_D = NA_real_, rel_a = NA_real_, rel_b = NA_real_,
  rel_ab = NA_real_, rel_phi = NA_real_,
  cp_M = NA_real_, cp_a = NA_real_, cp_b = NA_real_, cp_ab = NA_real_, cp_phi = NA_real_,
  cp_b0 = NA_real_, cp_br = NA_real_, cp_bc = NA_real_,
  beta0 = NA_real_, beta_r = NA_real_, beta_c = NA_real_,
  auc_model = NA_real_, auc_oracle = NA_real_, auc_ratio = NA_real_,
  brier_model = NA_real_, brier_oracle = NA_real_,
  w_prob_mean = NA_real_, w_true_mean = NA_real_,
  ess_M = NA_real_, ess_D = NA_real_, ess_dt = NA_real_,
  ess_a = NA_real_, ess_b = NA_real_, ess_phi = NA_real_,
  ess_beta0 = NA_real_, ess_logpost = NA_real_, ess_M_per_sec = NA_real_,
  acc_U = NA_real_, acc_V = NA_real_, acc_d = NA_real_, acc_nu = NA_real_,
  acc_a = NA_real_, acc_b = NA_real_, acc_phi = NA_real_,
  acc_b0 = NA_real_, acc_br = NA_real_, acc_bc = NA_real_,
  flip_post = NA_real_,
  viol_U = NA_real_, viol_V = NA_real_,
  rhat_M_max = NA_real_, rhat_M_med = NA_real_, rhat_M_frac = NA_real_,
  rhat_logpost = NA_real_, rhat_Ksum = NA_real_, rhat_max_all = NA_real_,
  runtime = NA_real_, n_threads = NA_real_
)

sel_mat <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("Z", seq_len(K))))
d_mat   <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("d", seq_len(K))))
d_init  <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("d", seq_len(K))))
d_true  <- matrix(NA_real_, ndat, K0, dimnames = list(NULL, paste0("d0_", seq_len(K0))))
Khat_ch <- matrix(NA_integer_, ndat, nchain)

truth_list <- ess_list <- scale_list <- vector("list", ndat)
rhat_list  <- match_list <- attempt_list <- vector("list", ndat)

# ------------------------------------------------------------
# Loop over datasets
# ------------------------------------------------------------
t_start <- proc.time()[3]
t_started <- Sys.time()

for(row in seq_len(ndat)){

  dat <- dats[row]
  line("="); cat(sprintf("dataset %d (%d / %d in this block)\n", dat, row, ndat)); line("=")

  set.seed(1000 + dat)
  sim <- generate_zinb_data(n, p, K0, target_pi, tau = tau)
  cov <- make_covariates(sim$Y)

  # initial values, one set per chain; get_init_values seeds on chain_id
  ids   <- (dat - 1) * nchain + seq_len(nchain)
  inits <- lapply(ids, function(cid) get_init_values(sim$Y, K = K, chain_id = cid))

  #-----------------------------------------------------------
  # Truth and initialization, before anything is fitted
  #-----------------------------------------------------------
  cat(sprintf("zeros: total %.3f, structural %.3f\n", sim$total_zero_prop, sim$struct_zero_prop))
  cat(sprintf("beta:  b0 %.3f  br %.1f  bc %.1f\n", sim$beta0, sim$beta_r, sim$beta_c))
  cat("\nsingular values\n")
  cat(sprintf("  slot        %s\n", paste(sprintf("%8d", seq_len(K)), collapse = "")))
  cat(sprintf("  true d0     %s\n", fmt(c(sim$d0, rep(0, K - K0)))))
  for(ch in seq_len(nchain))
    cat(sprintf("  init d [%d]  %s\n", ch, fmt(inits[[ch]]$d_tilde)))

  cat("\ninitialization against the truth (chain 1)\n")
  i1 <- inits[[1]]
  cat(sprintf("  cor(a_init, a0) %.3f | cor(b_init, b0) %.3f | cor(log phi_init, log phi0) %.3f\n",
              cor(i1$a, sim$a0), cor(i1$b, sim$b0), cor(log(i1$phi), log(sim$phi0))))
  cat(sprintf("  |diag(U_init' U0)| %s\n", fmt(abs(diag(crossprod(i1$U[, 1:K0], sim$U0))), 8, 3)))
  cat(sprintf("  |diag(V_init' V0)| %s\n", fmt(abs(diag(crossprod(i1$V[, 1:K0], sim$V0))), 8, 3)))
  cat(sprintf("  beta0_init %.3f (true %.3f)\n\n", i1$beta0, sim$beta0))

  #-----------------------------------------------------------
  # Fit every chain
  #-----------------------------------------------------------
  fits <- vector("list", nchain)
  for(ch in seq_len(nchain)){
    cat(sprintf("--- chain %d / %d ---\n", ch, nchain))
    init <- inits[[ch]]
    fits[[ch]] <- MCBSVD(
      Y = sim$Y, U = init$U, V = init$V, D = init$D, d_tilde = init$d_tilde,
      K = K, niter = niter, nburn = nburn, nthin = nthin, nprint = nprint,
      warmup_iter = warmup_iter, adapt_iter = adapt_iter, seed = as.integer(ids[ch]),
      u_eps = hyper$u_eps, v_eps = hyper$v_eps, lambda = hyper$lambda,
      d_jump = hyper$d_jump,
      pr_nu0 = hyper$pr_nu0, pr_nu_gamma = prior$pr_nu_gamma,
      pr_nu_kappa = prior$pr_nu_kappa, nu_jump = hyper$nu_jump,
      pr_d_c = prior$pr_d_c,
      beta0  = init$beta0,  pr_beta0_s2 = prior$pr_beta0_s2, beta0_jump = hyper$beta0_jump,
      beta_r = init$beta_r, beta_r_jump = hyper$beta_jump, x_row = cov$x_row,
      beta_c = init$beta_c, beta_c_jump = hyper$beta_jump, x_col = cov$x_col,
      pr_beta_s2 = prior$pr_beta_s2,
      a_vec = init$a, pr_a_s2 = prior$pr_a_s2, a_jump = hyper$a_jump,
      b_vec = init$b, pr_b_s2 = prior$pr_b_s2, b_jump = hyper$b_jump,
      phi_vec = init$phi, pr_phi_mu = prior$pr_phi_mu, pr_phi_s2 = prior$pr_phi_s2,
      phi_jump = hyper$phi_jump,
      adapt = TRUE, target_acc_uv = 0.574, target_acc_rw = 0.234,
      adapt_batch = 50, precondition = TRUE, fix_rank = FALSE, prior_only = FALSE
    )
    Khat_ch[row, ch] <- sum(colMeans(fits[[ch]]$draws$Z) > 0.5)
  }

  fit <- fits[[1]]
  pp  <- post_process(fit)
  mm  <- summarize_post(pp, fit, sim, ncol_block = ncol_block, n_ess = n_ess)
  ev  <- evaluate_fit(fit, pp, sim, cov, mm)
  es  <- ess_summary(pp, fit, mm)
  mt  <- match_truth(pp, sim)

  #-----------------------------------------------------------
  # Convergence across chains
  #-----------------------------------------------------------
  rh <- NULL
  if(nchain > 1){
    cat("\nR-hat across chains\n")
    rh <- rhat_summary(fits, block = rhat_block)
    rall <- unlist(rh$rhat)
    cat(sprintf("  M       max %.3f  median %.3f  frac > 1.01 %.3f\n",
                max(rh$rhat$M, na.rm = TRUE), median(rh$rhat$M, na.rm = TRUE),
                mean(rh$rhat$M > 1.01, na.rm = TRUE)))
    for(nm in c("a", "b", "phi", "d"))
      cat(sprintf("  %-7s max %.3f\n", nm, max(rh$rhat[[nm]], na.rm = TRUE)))
    cat(sprintf("  beta    %.3f / %.3f / %.3f   K_sum %.3f   logpost %.3f\n",
                rh$rhat$beta0, rh$rhat$beta_r, rh$rhat$beta_c,
                rh$rhat$K_sum, rh$rhat$logpost))
    cat(sprintf("  K_hat per chain: %s\n", paste(rh$K_hat, collapse = ", ")))

    res$rhat_M_max[row]   <- max(rh$rhat$M, na.rm = TRUE)
    res$rhat_M_med[row]   <- median(rh$rhat$M, na.rm = TRUE)
    res$rhat_M_frac[row]  <- mean(rh$rhat$M > 1.01, na.rm = TRUE)
    res$rhat_logpost[row] <- rh$rhat$logpost
    res$rhat_Ksum[row]    <- rh$rhat$K_sum
    res$rhat_max_all[row] <- max(rall[is.finite(rall)])
  }

  #-----------------------------------------------------------
  # Record
  #-----------------------------------------------------------
  z <- sim$Y == 0
  res$zero_total[row]  <- sim$total_zero_prop
  res$zero_struct[row] <- sim$struct_zero_prop
  res$K_hat[row] <- ev$K_hat; res$correct[row] <- ev$correct

  for(nm in c("rel_M", "rel_D", "rel_a", "rel_b", "rel_ab", "rel_phi",
              "cp_M", "cp_a", "cp_b", "cp_ab", "cp_phi",
              "auc_model", "auc_oracle", "auc_ratio", "brier_model", "brier_oracle"))
    res[[nm]][row] <- ev[[nm]]

  res$cp_b0[row] <- ev$cp_beta["beta0"]
  res$cp_br[row] <- ev$cp_beta["beta_r"]
  res$cp_bc[row] <- ev$cp_beta["beta_c"]
  res$beta0[row]  <- ev$beta["beta0"]
  res$beta_r[row] <- ev$beta["beta_r"]
  res$beta_c[row] <- ev$beta["beta_c"]

  res$w_prob_mean[row] <- mean(fit$W_prob[z])
  res$w_true_mean[row] <- mean(sim$W0[z])

  for(nm in c("M", "D", "d_tilde", "a", "b", "phi", "beta0", "logpost")){
    key <- c(M = "ess_M", D = "ess_D", d_tilde = "ess_dt", a = "ess_a", b = "ess_b",
             phi = "ess_phi", beta0 = "ess_beta0", logpost = "ess_logpost")[[nm]]
    res[[key]][row] <- es[nm, "median"]
  }
  res$ess_M_per_sec[row] <- es["M", "per_sec"]

  act <- which(pp$sel > 0.5); if(!length(act)) act <- 1
  slot <- pp$ord[act]                       # back to the sampler's slot index
  res$acc_U[row]  <- median(fit$acc_rate$U[slot],       na.rm = TRUE)
  res$acc_V[row]  <- median(fit$acc_rate$V[slot],       na.rm = TRUE)
  res$acc_d[row]  <- median(fit$acc_rate$d_tilde[slot], na.rm = TRUE)
  res$acc_nu[row] <- median(fit$acc_rate$nu,            na.rm = TRUE)
  res$acc_a[row]  <- median(fit$acc_rate$a)
  res$acc_b[row]  <- median(fit$acc_rate$b)
  res$acc_phi[row]<- median(fit$acc_rate$phi)
  res$acc_b0[row] <- fit$acc_rate$beta0
  res$acc_br[row] <- fit$acc_rate$beta_r
  res$acc_bc[row] <- fit$acc_rate$beta_c
  res$flip_post[row] <- sum(fit$n_attempt$flip_post)

  res$viol_U[row] <- max(fit$constraint$U)
  res$viol_V[row] <- max(fit$constraint$V)
  res$runtime[row] <- fit$setting$runtime_sec
  res$n_threads[row] <- fit$setting$n_threads

  sel_mat[row, ] <- pp$sel
  d_mat[row, ]   <- pp$d_hat
  d_init[row, ]  <- inits[[1]]$d_tilde
  d_true[row, ]  <- sim$d0
  ess_list[[row]]    <- es
  scale_list[[row]]  <- fit$scale
  attempt_list[[row]]<- fit$n_attempt
  match_list[[row]]  <- mt
  rhat_list[row] <- list(if(is.null(rh)) NULL else rh$rhat)
  truth_list[[row]]  <- list(d0 = sim$d0, a0 = sim$a0, b0 = sim$b0, phi0 = sim$phi0,
                             beta0 = sim$beta0, beta_r = sim$beta_r, beta_c = sim$beta_c,
                             seed = 1000 + dat, chain_ids = ids)

  #-----------------------------------------------------------
  # Per-dataset report
  #-----------------------------------------------------------
  cat("\n"); line()
  cat(sprintf("K_hat %d (true %d) | rel_M %.4f | cp_M %.3f | %.0fs\n",
              ev$K_hat, K0, ev$rel_M, ev$cp_M, fit$setting$runtime_sec))
  cat(sprintf("posterior d %s\n", fmt(pp$d_hat)))
  cat(sprintf("selection   %s\n", fmt(pp$sel, 8, 3)))
  cat(sprintf("slot -> true component: %s | sign: %s\n",
              paste(ifelse(is.na(mt$truth), ".", mt$truth), collapse = " "),
              paste(mt$sgn, collapse = " ")))
  cat(sprintf("W_prob mean %.4f (true %.4f) | AUC %.3f vs oracle %.3f (ratio %.3f)\n",
              mean(fit$W_prob[z]), mean(sim$W0[z]), ev$auc_model, ev$auc_oracle, ev$auc_ratio))
  cat(sprintf("acceptance U %.3f V %.3f d %.3f nu %.3f | a %.3f b %.3f phi %.3f | b0 %.3f br %.3f bc %.3f\n",
              res$acc_U[row], res$acc_V[row], res$acc_d[row], res$acc_nu[row],
              res$acc_a[row], res$acc_b[row], res$acc_phi[row],
              res$acc_b0[row], res$acc_br[row], res$acc_bc[row]))
  cat(sprintf("final scales u_eps %.4f v_eps %.4f d_jump %.4f | b0 %.4f br %.4f bc %.4f | a %.3f b %.3f phi %.3f\n",
              median(fit$scale$u_eps), median(fit$scale$v_eps), median(fit$scale$d_jump),
              fit$scale$beta0_jump, fit$scale$beta_r_jump, fit$scale$beta_c_jump,
              fit$scale$a_jump, fit$scale$b_jump, fit$scale$phi_jump))
  cat(sprintf("Z flips post-burn-in %d | constraint U %.1e V %.1e\n",
              sum(fit$n_attempt$flip_post), res$viol_U[row], res$viol_V[row]))
  cat("\neffective sample size\n"); print(round(es, 1))
  line()

  #-----------------------------------------------------------
  # Diagnostic PDFs; single-chain plots use chain 1
  #-----------------------------------------------------------
  if(n_plot > 0 && dat %% n_plot == 0){
    save_diagnostics(fit, pp, mm, sim, dir = plot_dir, tag = sprintf("dat%d", dat),
                     n_M = 200, factor_rows = 20, vector_idx = 1:20,
                     sphere_thin = max(1, nsamp %/% 1000))
    
    # multi-chain overlays; rh carries the R-hat and ESS for every entry of M
    if(nchain > 1)
      save_chain_diagnostics(fits, rh, mm, sim, dir = plot_dir,
                             tag = sprintf("dat%d", dat), n_M = 20, n_vec = 20)
  }

  t_total <- proc.time()[3] - t_start
  f_out <- file.path(res_dir, sprintf("%s.RData", tag))
  save(n, p, target_pi, K0, K, tau, ndat, nchain, niter, nburn, nthin, nsamp,
     warmup_iter, adapt_iter, hyper, prior, ncol_block, rhat_block, n_ess,
     res, sel_mat, d_mat, d_init, d_true, Khat_ch,
     truth_list, ess_list, scale_list, attempt_list, match_list, rhat_list,
     t_total, file = f_out)
  rm(fits, fit, pp, mm, rh); gc(verbose = FALSE)
}

t_total <- proc.time()[3] - t_start

# ------------------------------------------------------------
# Summary over datasets
# ------------------------------------------------------------
med_iqr <- function(x){
  x <- x[is.finite(x)]
  if(!length(x)) return("     -")
  sprintf("%.4f (%.4f, %.4f)", median(x), quantile(x, .25), quantile(x, .75))
}

cat(sprintf("\n")); line("="); cat(sprintf("SUMMARY  %s\n", tag)); line("=")
cat(sprintf("zeros: total %.3f, structural %.3f\n",
            mean(res$zero_total), mean(res$zero_struct)))
cat(sprintf("runtime %.1f min total, %.1f s per chain\n", t_total / 60, mean(res$runtime)))

line(); cat("Rank selection\n"); line()
print(table(factor(res$K_hat, levels = 0:K)))
cat(sprintf("correct (K_hat = %d): %.1f%% (%d / %d)\n",
            K0, 100 * mean(res$correct), sum(res$correct), ndat))
cat(sprintf("K_hat per chain, all datasets: %s\n", paste(as.vector(t(Khat_ch)), collapse = ", ")))
cat("\nselection probability\n"); print(round(colMeans(sel_mat), 3))
cat("posterior d\n");  print(round(colMeans(d_mat), 1))
cat("initial d\n");    print(round(colMeans(d_init), 1))
cat("true d\n");       print(round(colMeans(d_true), 1))

line(); cat("Estimation, median (IQR)\n"); line()
for(nm in c("rel_M", "rel_D", "rel_a", "rel_b", "rel_ab", "rel_phi"))
  cat(sprintf("%-8s %s\n", nm, med_iqr(res[[nm]])))

line(); cat("Coverage of 95% credible intervals, median (IQR)\n"); line()
for(nm in c("cp_M", "cp_a", "cp_b", "cp_ab", "cp_phi"))
  cat(sprintf("%-8s %s\n", nm, med_iqr(res[[nm]])))
cat(sprintf("beta covered: b0 %.2f  br %.2f  bc %.2f  (of %d datasets)\n",
            mean(res$cp_b0), mean(res$cp_br), mean(res$cp_bc), ndat))

line(); cat("Dropout component\n"); line()
cat(sprintf("beta0  %.3f (true %.3f)\n", mean(res$beta0), mean(sapply(truth_list, `[[`, "beta0"))))
cat(sprintf("beta_r %.3f (true %.1f)\n", mean(res$beta_r), truth_list[[1]]$beta_r))
cat(sprintf("beta_c %.3f (true %.1f)\n", mean(res$beta_c), truth_list[[1]]$beta_c))
cat(sprintf("Pr(w = 1 | y = 0): posterior %.4f, true %.4f\n",
            mean(res$w_prob_mean), mean(res$w_true_mean)))
cat(sprintf("AUC    model %s\n", med_iqr(res$auc_model)))
cat(sprintf("       oracle %s\n", med_iqr(res$auc_oracle)))
cat(sprintf("       ratio  %s\n", med_iqr(res$auc_ratio)))
cat(sprintf("Brier  model %s\n", med_iqr(res$brier_model)))
cat(sprintf("       oracle %s\n", med_iqr(res$brier_oracle)))

line(); cat("Sampler\n"); line()
cat(sprintf("acceptance  U %.3f | V %.3f | d %.3f | nu %.3f\n",
            median(res$acc_U), median(res$acc_V), median(res$acc_d), median(res$acc_nu)))
cat(sprintf("            a %.3f | b %.3f | phi %.3f | b0 %.3f | br %.3f | bc %.3f\n",
            median(res$acc_a), median(res$acc_b), median(res$acc_phi),
            median(res$acc_b0), median(res$acc_br), median(res$acc_bc)))
cat(sprintf("ESS median  M %.0f | D %.0f | d_tilde %.0f | a %.0f | b %.0f | phi %.0f | b0 %.0f | logpost %.0f\n",
            median(res$ess_M), median(res$ess_D), median(res$ess_dt), median(res$ess_a),
            median(res$ess_b), median(res$ess_phi), median(res$ess_beta0), median(res$ess_logpost)))
cat(sprintf("ESS per sec M %.2f | Z flips post-burn-in %.0f\n",
            median(res$ess_M_per_sec), median(res$flip_post)))
cat(sprintf("constraint violation  U %.2e | V %.2e\n", max(res$viol_U), max(res$viol_V)))

if(nchain > 1){
  line(); cat("Convergence\n"); line()
  cat(sprintf("R-hat M     max %.3f | median %.3f | frac > 1.01 %.3f\n",
              max(res$rhat_M_max), median(res$rhat_M_med), median(res$rhat_M_frac)))
  cat(sprintf("R-hat       logpost %.3f | K_sum %.3f | max over all blocks %.3f\n",
              median(res$rhat_logpost), median(res$rhat_Ksum), max(res$rhat_max_all)))
}

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
sess <- sessionInfo()
run_info <- list(started = t_started, finished = Sys.time(),
                 host = Sys.info()[["nodename"]],
                 slurm_task = Sys.getenv("SLURM_ARRAY_TASK_ID"),
                 omp = Sys.getenv("OMP_NUM_THREADS"))

f_out <- file.path(res_dir, sprintf("%s.RData", tag))
save(n, p, target_pi, K0, K, tau, ndat, nchain, niter, nburn, nthin, nsamp,
     warmup_iter, adapt_iter, hyper, prior, ncol_block, rhat_block, n_ess,
     res, sel_mat, d_mat, d_init, d_true, Khat_ch,
     truth_list, ess_list, scale_list, attempt_list, match_list, rhat_list,
     t_total, sess, run_info, file = f_out)
cat(sprintf("\nsaved to %s\nplots in %s\n", f_out, plot_dir))
