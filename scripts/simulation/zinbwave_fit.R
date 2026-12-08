# Fit ZINB-WaVE at ranks 2:8 on the datasets used by estimation_fit.R.
# Run estimation_combine.R first so the matching MC-BSVD blocks are available.
# Run from the repository root. Arguments: n p target_pi first_dat ndat [output_directory].
# Default output: results/simulation/zinbwave/.

source("scripts/paths.R")
root <- PATHS$root
suppressPackageStartupMessages({ library(zinbwave); library(mvtnorm) })
source(file.path(root, "scripts/simulation/zinbwave_generate_data.R"))
source(file.path(root, "scripts/simulation/zinbwave_report.R"))

# ------------------------------------------------------------
# Experiment settings
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n         <- if(length(args) >= 1) as.integer(args[1]) else 300
p         <- if(length(args) >= 2) as.integer(args[2]) else 100
target_pi <- if(length(args) >= 3) as.numeric(args[3]) else 0.5
d0        <- if(length(args) >= 4) as.integer(args[4]) else 1L
ndat      <- if(length(args) >= 5) as.integer(args[5]) else 1L
res_dir   <- if(length(args) >= 6) args[6] else PATHS$zinbwave
K0 <- 3; K <- 8; tau <- 1

dats <- d0:(d0 + ndat - 1L)
tag <- sprintf("n%d_p%d_pi%.1f_d%03d", n, p, target_pi, d0)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
f_out <- file.path(res_dir, paste0(tag, ".csv"))
res <- NULL

# ------------------------------------------------------------
# Saved MC-BSVD truth, indexed by dataset number
# ------------------------------------------------------------
files <- Sys.glob(sprintf(file.path(PATHS$estimation, "blocks/n%d_p%d_pi%.1f_d*.RData"),
                          n, p, target_pi))
stopifnot(length(files) > 0)
truth <- list(); old_res <- NULL
d_mc <- sel_mc <- NULL
for (f in files) {
  old <- new.env()
  load(f, envir = old)
  stopifnot(old$n == n, old$p == p, old$target_pi == target_pi,
            old$K0 == K0, old$tau == tau)
  truth <- c(truth, setNames(old$truth_list, old$res$dat))
  old_res <- rbind(old_res, old$res[, c("dat", "zero_total", "zero_struct",
                                       "beta0", "beta_r", "beta_c", "auc_model", "auc_oracle",
                                       "brier_model", "brier_oracle",
                                       "K_hat", "runtime", "rel_M", "rel_D", "rel_a", "rel_b",
                                       "rel_ab", "rel_phi", "cp_M", "w_prob_mean", "w_true_mean")])
  d_mc <- rbind(d_mc, old$d_mat)
  sel_mc <- rbind(sel_mc, old$sel_mat)
}
stopifnot(!anyDuplicated(old_res$dat), all(dats %in% old_res$dat))

# ------------------------------------------------------------
# Regenerate data, check against MC-BSVD truth, then fit ranks 2:8
# ------------------------------------------------------------
for (dat in dats) {
  set.seed(1000 + dat)
  sim <- generate_zinb_data(n, p, K0, target_pi, tau = tau)

  ref <- truth[[as.character(dat)]]
  j <- match(dat, old_res$dat)
  check <- sapply(c("d0", "a0", "b0", "phi0", "beta0", "beta_r", "beta_c"),
                  function(nm) identical(sim[[nm]], ref[[nm]]))
  check <- c(check, seed = identical(1000 + dat, ref$seed),
             zero_total = identical(sim$total_zero_prop, old_res$zero_total[j]),
             zero_struct = identical(sim$struct_zero_prop, old_res$zero_struct[j]))
  if (!all(check))
    stop(sprintf("dataset %d: simul3 mismatch in %s", dat,
                 paste(names(check)[!check], collapse = ", ")))

  # MCBSVD: plug in the saved posterior mean beta, using observed-Y covariates.
  cov <- make_covariates(sim$Y)
  pi_mc <- plogis(old_res$beta0[j] + outer(old_res$beta_r[j] * cov$x_row,
                                         old_res$beta_c[j] * cov$x_col, "+"))
  rel_pi_mc <- sum((pi_mc - sim$pi_mat)^2) / max(sum(sim$pi_mat^2), 1e-12)
  zero_idx <- which(sim$Y == 0)
  gene_idx <- ((zero_idx - 1L) %% n) + 1L
  w_true <- sim$W0[zero_idx]
  report_before_fit(dat, sim, ref, old_res[j, ], check, K0, target_pi,
                    d_mc[j, ], sel_mc[j, ], rel_pi_mc)

  for (k in 2:K) {
    fit_seed <- as.integer(100000 + 10 * dat + k)
    set.seed(fit_seed)
    cat(sprintf("\n--- ZINB-WaVE fitting rank %d | true rank %d | MC selected rank %d | seed %d ---\n",
                k, K0, old_res$K_hat[j], fit_seed))
    flush.console()
    warnings <- character(); error <- ""; elapsed <- proc.time()[3]

    metrics <- tryCatch(withCallingHandlers({
      # Gene-wise dispersion; other model/optimizer settings remain at defaults.
      fit <- zinbFit(sim$Y, K = k, commondispersion = FALSE,
                     BPPARAM = BiocParallel::SerialParam())
      # loglik expects samples x genes; this is the observed-data likelihood.
      ll <- zinbwave::loglik(fit, t(sim$Y))
      fit_penalty <- zinbwave::penalty(fit)
      Mraw <- t(getW(fit) %*% getAlpha_mu(fit))
      denom_M <- max(sum(sim$M0^2), 1e-12)
      rel_M_raw <- sum((Mraw - sim$M0)^2) / denom_M
      # Center the interaction to match the MC-BSVD target M0, excluding additive effects.
      Mhat <- sweep(sweep(Mraw, 1, rowMeans(Mraw)), 2, colMeans(Mraw)) + mean(Mraw)
      rel_M <- sum((Mhat - sim$M0)^2) / denom_M
      rel_M_removed <- sum((Mraw - Mhat)^2) / denom_M
      # Orthogonal decomposition: M0 is already doubly centered.
      stopifnot(abs(rel_M_raw - rel_M - rel_M_removed) < 1e-8)
      pi_hat <- t(getPi(fit))
      rel_pi <- sum((pi_hat - sim$pi_mat)^2) / max(sum(sim$pi_mat^2), 1e-12)

      # Same AUC target as MC-BSVD: Pr(structural zero | observed zero).
      # getTheta is the NB size, corresponding to phi in MCBSVD.
      mu_hat <- t(getMu(fit))
      log_nb0 <- dnbinom(0, mu = mu_hat[zero_idx],
                        size = getTheta(fit)[gene_idx], log = TRUE)
      q_zero <- plogis(t(getLogitPi(fit))[zero_idx] - log_nb0)
      brier <- mean((q_zero - w_true)^2)  # observed zeros only, as in MC-BSVD
      auc <- if (length(unique(w_true)) == 2)
        as.numeric(pROC::auc(pROC::roc(w_true, q_zero, levels = c(0, 1),
                                      direction = "<", quiet = TRUE))) else NA_real_
      c(rel_M = rel_M, rel_M_raw = rel_M_raw, rel_M_removed = rel_M_removed,
        rel_pi = rel_pi, auc_model = auc, brier_model = brier,
        loglik = ll, penalty = fit_penalty, penalized_loglik = ll - fit_penalty)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) {
      error <<- conditionMessage(e)
      c(rel_M = NA_real_, rel_M_raw = NA_real_, rel_M_removed = NA_real_,
        rel_pi = NA_real_, auc_model = NA_real_, brier_model = NA_real_,
        loglik = NA_real_, penalty = NA_real_, penalized_loglik = NA_real_)
    })
    
    seconds <- unname(proc.time()[3] - elapsed)
    status <- if (all(is.finite(metrics[c("rel_M", "rel_pi", "loglik", "penalty", "penalized_loglik")]))) "ok" else "error"
    row <- data.frame(n = n, p = p, target_pi = target_pi, dat = dat, rank = k,
                      dispersion = "genewise",
                      data_seed = 1000 + dat, fit_seed = fit_seed,
                      rel_M = unname(metrics["rel_M"]), rel_pi = unname(metrics["rel_pi"]),
                      rel_M_raw = unname(metrics["rel_M_raw"]),
                      rel_M_removed = unname(metrics["rel_M_removed"]),
                      mcbsvd_rel_pi_plugin = rel_pi_mc,
                      auc_model = unname(metrics["auc_model"]),
                      mcbsvd_auc_model = old_res$auc_model[j], auc_oracle = old_res$auc_oracle[j],
                      brier_model = unname(metrics["brier_model"]),
                      mcbsvd_brier_model = old_res$brier_model[j], brier_oracle = old_res$brier_oracle[j],
                      loglik = unname(metrics["loglik"]), penalty = unname(metrics["penalty"]),
                      penalized_loglik = unname(metrics["penalized_loglik"]),
                      seconds = seconds, status = status,
                      warnings = paste(unique(warnings), collapse = " | "), error = error)
    res <- rbind(res, row)
    write.csv(res, f_out, row.names = FALSE)
    if (length(warnings))
      cat(sprintf("dat=%03d K=%d WARNING: %s\n", dat, k,
                  paste(unique(warnings), collapse = " | ")), file = stderr())
    if (nzchar(error))
      cat(sprintf("dat=%03d K=%d ERROR: %s\n", dat, k, error), file = stderr())
    cat(sprintf("pi=%.1f dat=%03d K=%d RE_M(centered)=%.6f RE_M(raw)=%.6f RE_pi=%.4f (MC %.4f) AUC=%.3f (MC %.3f) %.1fs %s warnings=%d\n",
                target_pi, dat, k, metrics["rel_M"], metrics["rel_M_raw"], metrics["rel_pi"], rel_pi_mc,
                metrics["auc_model"], old_res$auc_model[j], seconds, status, length(warnings)))
    cat(sprintf("  Brier (observed zeros): ZINB %.6f | MC %.6f | oracle %.6f\n",
                metrics["brier_model"], old_res$brier_model[j], old_res$brier_oracle[j]))
    cat(sprintf("  loglik %.6f | penalty %.6f | penalized loglik %.6f\n",
                metrics["loglik"], metrics["penalty"], metrics["penalized_loglik"]))
    if (status == "ok")
      cat(sprintf("  centering: RE reduction %.10g | removed row/column component energy %.10g\n",
                  metrics["rel_M_raw"] - metrics["rel_M"], metrics["rel_M_removed"]))
    if (status == "ok") report_zinb_fit(fit, Mhat, pi_hat, q_zero, sim, k)
    if (length(warnings)) cat("  WARNING: ", paste(unique(warnings), collapse = " | "), "\n", sep = "")
    if (nzchar(error)) cat("  ERROR: ", error, "\n", sep = "")
    flush.console()
  }
  report_comparison(res[res$dat == dat, ], old_res[j, ], K0, rel_pi_mc, f_out)
}
if (any(res$status != "ok")) quit(status = 1)
