# Fit independent MC-BSVD chains; save results in results/simulation/multichain/.
# Run from the repository root. Arguments: n p target_pi ndat nchain n_plot first_dat.
# multichain_report.R produces Table S2; see README.md for the study settings.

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
ndat      <- if(length(args) >= 4) as.integer(args[4]) else 5L
nchain    <- if(length(args) >= 5) as.integer(args[5]) else 4L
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

res_dir  <- PATHS$multichain
tag      <- sprintf("n%d_p%d_pi%.1f_d%03d", n, p, target_pi, d0)
plot_dir <- file.path(PATHS$diag_multichain, sprintf("n%d_p%d_pi%.1f", n, p, target_pi))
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
  rhat_M_max = NA_real_, rhat_M_med = NA_real_, rhat_M_frac = NA_real_, rhat_M_n_na = NA_integer_,
  rhat_logpost = NA_real_, rhat_Ksum = NA_real_, rhat_max_all = NA_real_,
  ess_bulk_M_med = NA_real_, ess_bulk_M_min = NA_real_, ess_bulk_Ksum = NA_real_, ess_bulk_logpost = NA_real_,
  runtime = NA_real_, runtime_all_chains = NA_real_, n_threads = NA_real_
)

sel_mat <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("Z", seq_len(K))))
d_mat   <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("d", seq_len(K))))
d_init  <- matrix(NA_real_, ndat, K,  dimnames = list(NULL, paste0("d", seq_len(K))))
d_true  <- matrix(NA_real_, ndat, K0, dimnames = list(NULL, paste0("d0_", seq_len(K0))))
Khat_ch <- matrix(NA_integer_, ndat, nchain)

truth_list <- ess_list <- scale_list <- vector("list", ndat)
rhat_list  <- match_list <- attempt_list <- vector("list", ndat)

multi_list <- vector("list", ndat)

# Remove NA/NaN, but retain Inf so failed diagnostics remain visible.
diag_stat <- function(x, fun){
  x <- as.numeric(x)
  x <- x[!is.na(x)]
  if(!length(x)) return(NA_real_)
  fun(x)
}

make_diag_table <- function(rh){
  do.call(rbind, lapply(names(rh$rhat), function(nm){
    r <- rh$rhat[[nm]]
    e <- rh$ess[[nm]]

    data.frame(
      parameter = nm,
      Rhat_median = diag_stat(r, median),
      Rhat_max = diag_stat(r, max),
      frac_gt_1.01 = diag_stat(r, function(x) mean(x > 1.01)),
      frac_gt_1.05 = diag_stat(r, function(x) mean(x > 1.05)),
      frac_gt_1.10 = diag_stat(r, function(x) mean(x > 1.1)),
      Rhat_NA = sum(is.na(r)),
      Rhat_Inf = sum(is.infinite(r)),
      bulkESS_median = diag_stat(e, median),
      bulkESS_min = diag_stat(e, min)
    )
  }))
}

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
  sel_ch <- matrix(NA_real_, nrow = nchain, ncol = K)
  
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

    pp_ch <- post_process(fits[[ch]])
    Khat_ch[row, ch] <- pp_ch$K_hat
    sel_ch[ch, ] <- pp_ch$sel
    if(ch == 1L) pp <- pp_ch
    rm(pp_ch)
  }

  fit <- fits[[1]]
  mm  <- summarize_post(pp, fit, sim, ncol_block = ncol_block, n_ess = n_ess)
  ev  <- evaluate_fit(fit, pp, sim, cov, mm)
  es  <- ess_summary(pp, fit, mm)
  mt  <- match_truth(pp, sim)

  #-----------------------------------------------------------
  # Convergence across chains
  #-----------------------------------------------------------
  rh <- NULL
  diag_table <- NULL

  if(nchain > 1){
    rh <- rhat_summary(fits, block = rhat_block)

    # Preserve the raw-slot definition, but report aligned rank estimates.
    rh$K_hat_raw <- rh$K_hat
    rh$K_hat <- as.integer(Khat_ch[row, ])

    diag_table <- make_diag_table(rh)

    cat("\nMulti-chain convergence diagnostics\n")
    print(diag_table, row.names = FALSE, digits = 4)

    cat(sprintf("\nK_hat by chain, after post_process: %s\n", paste(rh$K_hat, collapse = ", ")))

    cat(
      "NA diagnostics are unavailable, not evidence of convergence.\n",
      "Constant quantities, including K_sum, can produce NA diagnostics.\n",
      sep = ""
    )

    rM <- rh$rhat$M

    res$rhat_M_max[row]  <- diag_stat(rM, max)
    res$rhat_M_med[row]  <- diag_stat(rM, median)
    res$rhat_M_frac[row] <- diag_stat(rM, function(x) mean(x > 1.01))
    res$rhat_M_n_na[row] <- sum(is.na(rM))

    res$rhat_logpost[row] <- rh$rhat$logpost
    res$rhat_Ksum[row]    <- rh$rhat$K_sum
    res$rhat_max_all[row] <- diag_stat(unlist(rh$rhat), max)

    res$ess_bulk_M_med[row]   <- diag_stat(rh$ess$M, median)
    res$ess_bulk_M_min[row]   <- diag_stat(rh$ess$M, min)
    res$ess_bulk_Ksum[row]    <- rh$ess$K_sum
    res$ess_bulk_logpost[row] <- rh$ess$logpost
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

  # Compact traces retained for later diagnostic figures.
  traces <- lapply(fits, function(f){
    list(
      K_sum = rowSums(f$draws$Z),
      logpost = as.numeric(f$draws$logpost),
      beta0 = as.numeric(f$draws$beta0),
      beta_r = as.numeric(f$draws$beta_r),
      beta_c = as.numeric(f$draws$beta_c),
      d_sorted = t(apply(f$draws$D, 1, sort, decreasing = TRUE))
    )
  })

  chain_seconds <- vapply(
    fits,
    function(f) as.numeric(f$setting$runtime_sec),
    numeric(1)
  )

  chain_summary <- data.frame(
    chain = seq_len(nchain),
    chain_id = ids,
    K_hat = as.integer(Khat_ch[row, ]),
    K_mean = vapply(traces, function(z) mean(z$K_sum), numeric(1)),
    K_min = vapply(traces, function(z) min(z$K_sum), numeric(1)),
    K_max = vapply(traces, function(z) max(z$K_sum), numeric(1)),
    K_changes = vapply(
      traces,
      function(z) as.numeric(sum(diff(z$K_sum) != 0)),
      numeric(1)
    ),
    runtime_sec = chain_seconds
  )

  cat("\nRank and sampling time by chain\n")
  print(chain_summary, row.names = FALSE, digits = 4)
  cat("K_changes counts changes between retained draws.\n")

  res$runtime_all_chains[row] <- sum(chain_seconds)

  multi_list[[row]] <- list(
    dat = dat,
    chain_ids = ids,
    diagnostics = diag_table,
    ess_bulk = if(is.null(rh)) NULL else rh$ess,
    K_hat_raw = if(is.null(rh)) NULL else rh$K_hat_raw,
    selection_by_chain = sel_ch,
    chain_summary = chain_summary,
    traces = traces
  )

  rm(traces, chain_summary, chain_seconds)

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
  # Diagnostic PDFs
  #-----------------------------------------------------------
  if(n_plot > 0 && dat %% n_plot == 0){
    # multi-chain overlays; rh carries the R-hat and ESS for every entry of M
    if(nchain > 1)
      save_chain_diagnostics(fits, rh, mm, sim, dir = plot_dir,
                             tag = sprintf("dat%d", dat), n_M = 1000, n_vec = max(n, p))
  }

  t_total <- proc.time()[3] - t_start
  f_out <- file.path(res_dir, sprintf("%s.RData", tag))
  save(n, p, target_pi, K0, K, tau, ndat, nchain, niter, nburn, nthin, nsamp,
     warmup_iter, adapt_iter, hyper, prior, ncol_block, rhat_block, n_ess,
     res, sel_mat, d_mat, d_init, d_true, Khat_ch,
     truth_list, ess_list, scale_list, attempt_list, match_list, rhat_list, multi_list,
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
cat(sprintf("Total elapsed, including post-processing: %.1f min\n", t_total / 60))

cat(sprintf("Mean sampling time: %.1f min per dataset across all chains; %.1f min per chain\n",
  mean(res$runtime_all_chains) / 60, mean(res$runtime_all_chains) / (60 * nchain)
))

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
  line()
  cat("Multi-chain convergence: one row per dataset\n")
  line()

  report_cols <- c(
    "dat",
    "rhat_M_med", "rhat_M_max", "rhat_M_frac", "rhat_M_n_na",
    "rhat_Ksum", "rhat_logpost", "rhat_max_all",
    "ess_bulk_M_med", "ess_bulk_M_min",
    "ess_bulk_Ksum", "ess_bulk_logpost"
  )

  print(res[, report_cols], row.names = FALSE, digits = 4)

  cat(
    "\nrhat_M_frac: fraction of non-NA M R-hats above 1.01.\n",
    "Original ess_* fields describe chain 1; ess_bulk_* fields use all chains.\n",
    sep = ""
  )

  cat("\nDetailed diagnostics by dataset and parameter block\n")

  all_diag <- do.call(rbind, lapply(seq_len(ndat), function(i){
    data.frame(
      dat = res$dat[i],
      multi_list[[i]]$diagnostics,
      row.names = NULL
    )
  }))

  print(all_diag, row.names = FALSE, digits = 4)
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
     truth_list, ess_list, scale_list, attempt_list, match_list, rhat_list, multi_list,
     t_total, sess, run_info, file = f_out)
cat(sprintf("\nsaved to %s\nplots in %s\n", f_out, plot_dir))
