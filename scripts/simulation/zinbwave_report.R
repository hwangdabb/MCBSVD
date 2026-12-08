# Table S5 and paired summaries from saved MC-BSVD blocks and ZINB-WaVE CSV files.
# Run from the repository root: Rscript --vanilla scripts/simulation/zinbwave_report.R
# Sourcing only defines functions; call run_zinbwave_report() afterwards to generate the report.
# Writes Table S5 to output/tables/ and comparison CSV files to results/simulation/zinbwave/ by default.

report_values <- function(x) {
  if (length(x) <= 8) return(paste(sprintf("%.4f", x), collapse = " "))
  sprintf("first 5: %s | mean %.4f, range [%.4f, %.4f]",
          paste(sprintf("%.4f", head(x, 5)), collapse = " "), mean(x), min(x), max(x))
}

report_before_fit <- function(dat, sim, ref, mc, check, K0, target_pi, d_mc, sel_mc, rel_pi_mc) {
  cat("\n", strrep("=", 90), "\n", sep = "")
  cat(sprintf("DATASET %d | n=%d p=%d target_pi=%.1f | seed=%d | true rank=%d\n",
              dat, nrow(sim$Y), ncol(sim$Y), target_pi, ref$seed, K0))
  cat(strrep("=", 90), "\n")
  cat("\nTRUTH: saved simul3 vs regenerated data (shared by both methods)\n")
  for (nm in c("d0", "a0", "b0", "phi0", "beta0", "beta_r", "beta_c")) {
    cat(sprintf("%-7s saved: %s\n", nm, report_values(ref[[nm]])))
    cat(sprintf("        new:   %s | exact match: %s\n", report_values(sim[[nm]]), check[nm]))
  }
  cat(sprintf("zero_total  saved %.6f | new %.6f\n", mc$zero_total, sim$total_zero_prop))
  cat(sprintf("zero_struct saved %.6f | new %.6f\n", mc$zero_struct, sim$struct_zero_prop))
  cat(sprintf("All %d truth/seed/zero checks passed.\n", length(check)))

  cat("\nMCBSVD: existing fit\n")
  cat(sprintf("selected rank %d (true %d) | correct: %s | runtime %.1fs\n",
              mc$K_hat, K0, mc$K_hat == K0, mc$runtime))
  cat("posterior mean D (aligned slots): ", report_values(d_mc), "\n", sep = "")
  cat("posterior inclusion probability:  ", report_values(sel_mc), "\n", sep = "")
  cat(sprintf("posterior mean beta: b0 %.4f | br %.4f | bc %.4f\n", mc$beta0, mc$beta_r, mc$beta_c))
  cat(sprintf("RE: M %.6f | pi (plug-in) %.6f | D %.6f\n", mc$rel_M, rel_pi_mc, mc$rel_D))
  cat(sprintf("RE: a %.6f | b %.6f | a+b %.6f | phi %.6f\n", mc$rel_a, mc$rel_b, mc$rel_ab, mc$rel_phi))
  cat(sprintf("CP_M %.4f | AUC %.6f | oracle AUC %.6f\n", mc$cp_M, mc$auc_model, mc$auc_oracle))
  cat(sprintf("Brier (observed zeros) %.6f | oracle Brier %.6f\n", mc$brier_model, mc$brier_oracle))
  cat(sprintf("mean Pr(structural | zero) %.4f | observed structural fraction among zeros %.4f\n",
              mc$w_prob_mean, mc$w_true_mean))
  cat("\nZINB-WaVE: gene-wise dispersion (commondispersion=FALSE); other settings at defaults.\n")
  cat("MC pi RE uses plug-in beta means.\n")
  flush.console()
}

report_zinb_fit <- function(fit, Mhat, pi_hat, q_zero, sim, k) {
  cat("  singular values of centered Mhat: ",
      report_values(svd(Mhat, nu = 0, nv = 0)$d[seq_len(k)]), "\n", sep = "")
  cat("  true singular values:            ", report_values(sim$d0), "\n", sep = "")
  cat(sprintf("  pi: true mean %.4f, range [%.4f, %.4f] | estimated mean %.4f, range [%.4f, %.4f]\n",
              mean(sim$pi_mat), min(sim$pi_mat), max(sim$pi_mat), mean(pi_hat), min(pi_hat), max(pi_hat)))
  theta <- zinbwave::getTheta(fit)
  cat(sprintf("  NB size: true mean %.4f, range [%.4f, %.4f] | estimated mean %.4f, range [%.4f, %.4f]\n",
              mean(sim$phi0), min(sim$phi0), max(sim$phi0), mean(theta), min(theta), max(theta)))
  cat(sprintf("  mean Pr(structural | zero) %.4f | observed structural fraction among zeros %.4f\n",
              mean(q_zero), mean(sim$W0[sim$Y == 0])))
}

report_comparison <- function(x, mc, K0, rel_pi_mc, f_out) {
  cat("\n", strrep("-", 90), "\n", sep = "")
  cat(sprintf("DATASET %d COMPARISON | true rank=%d | lower RE/Brier, higher AUC is better\n", mc$dat, K0))
  tab <- data.frame(method = c("MCBSVD (selected)", rep("ZINB-WaVE (fixed)", nrow(x))),
                    rank = c(mc$K_hat, x$rank), RE_M_centered = c(mc$rel_M, x$rel_M),
                    RE_M_raw = c(mc$rel_M, x$rel_M_raw),
                    RE_pi = c(rel_pi_mc, x$rel_pi), AUC = c(mc$auc_model, x$auc_model),
                    Brier = c(mc$brier_model, x$brier_model),
                    seconds = c(mc$runtime, x$seconds), status = c("saved", x$status),
                    warning_flag = c(NA, nzchar(x$warnings)))
  print(tab, row.names = FALSE, digits = 5)
  cat("\nZINB-WaVE likelihood by rank (higher loglik / penalized loglik is better):\n")
  print(x[c("rank", "loglik", "penalty", "penalized_loglik", "status")],
        row.names = FALSE, digits = 7)
  cat(sprintf("Oracle AUC: %.6f | MCBSVD pi: plug-in | MCBSVD AUC: saved posterior W_prob\n", mc$auc_oracle))
  cat(sprintf("Oracle Brier: %.6f | both Brier scores evaluate structural-zero probabilities on observed zeros.\n", mc$brier_oracle))
  cat("Saved: ", f_out, "\n", sep = "")
  flush.console()
}

# Summarize the saved results across datasets and fitted ranks.
run_zinbwave_report <- function() {
  source("scripts/paths.R")
  root <- PATHS$root
  args <- commandArgs(TRUE)
  out <- if (length(args)) args[1] else PATHS$zinbwave
  mc_dir <- file.path(PATHS$estimation, "blocks")
  ranks <- 2:8
  true_rank <- 3L
  expected <- 100L

  # 1. Read block CSVs: one row per dataset/rank fit.
  files <- list.files(out, "^n[0-9]+_p[0-9]+_pi[0-9.]+_d[0-9]+\\.csv$", full.names = TRUE)
  if (!length(files)) stop("No fit CSVs found")
  res <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE,
                             colClasses = c(warnings = "character", error = "character")))
  res <- res[order(res$n, res$p, res$target_pi, res$dat, res$rank), ]
  stopifnot(!anyDuplicated(res[c("n", "p", "target_pi", "dat", "rank")]),
            all(res$dat %in% 1:expected), all(res$rank %in% ranks),
            all(res$dispersion == "genewise"))

  # Keep dimension pairs together, not all combinations of n and p.
  configs <- merge(data.frame(n = c(300, 500, 700, 1000), p = c(100, 200, 300, 500)),
                   data.frame(target_pi = c(.3, .4, .5, .6, .7)), by = NULL)
  configs <- configs[order(configs$n, configs$target_pi), ]
  stopifnot(all(paste(res$n, res$p, res$target_pi) %in%
                paste(configs$n, configs$p, configs$target_pi)))

  # CSVs contain numeric statistics; console tables show median (Q1, Q3).
  metrics <- c("rel_M", "rel_M_raw", "rel_pi", "auc_model", "brier_model",
               "loglik", "penalty", "penalized_loglik", "seconds")
  stopifnot(all(c(metrics, "mcbsvd_rel_pi_plugin") %in% names(res)))
  summarize_metrics <- function(x) {
    ans <- data.frame(datasets = nrow(x))
    for (nm in metrics) {
      z <- x[[nm]]
      z <- z[is.finite(z)]
      ans[[paste0("n_", nm)]] <- length(z)
      values <- if (length(z)) c(median(z), quantile(z, .25), quantile(z, .75), mean(z)) else rep(NA_real_, 4)
      for (j in seq_along(values))
        ans[[paste0(c("median_", "q25_", "q75_", "mean_")[j], nm)]] <- unname(values[j])
    }
    ans
  }
  median_iqr <- function(x, nm) {
    ifelse(x[[paste0("n_", nm)]] == 0, "NA",
           sprintf("%.4f (%.4f, %.4f)", x[[paste0("median_", nm)]],
                   x[[paste0("q25_", nm)]], x[[paste0("q75_", nm)]]))
  }

  status_rows <- rank_rows <- selection_rows <- list()

  # 2. Compare each configuration on the same datasets across all seven ranks.
  for (i in seq_len(nrow(configs))) {
    g <- configs[i, ]
    x <- res[res$n == g$n & res$p == g$p & abs(res$target_pi - g$target_pi) < 1e-8, ]
    good <- x$status == "ok" & is.finite(x$rel_M) & is.finite(x$loglik) &
            is.finite(x$penalized_loglik)
    common <- Reduce(intersect, lapply(ranks, function(k) x$dat[good & x$rank == k]))
    status_rows[[i]] <- cbind(g, expected_datasets = expected,
      attempted_datasets = length(unique(x$dat)), paired_datasets = length(common),
      expected_fits = expected * length(ranks), recorded_fits = nrow(x),
      successful_fits = sum(good), failed_fits = sum(!good),
      pending_fits = expected * length(ranks) - nrow(x),
      warned_fits = sum(!is.na(x$warnings) & nzchar(x$warnings)))

    # MCBSVD M RE and selected rank are in the original RData, not the ZINB CSVs.
    mc_files <- Sys.glob(file.path(mc_dir, sprintf("n%d_p%d_pi%.1f_d*.RData", g$n, g$p, g$target_pi)))
    if (!length(mc_files)) stop("Missing MCBSVD files for n=", g$n, ", pi=", g$target_pi)
    mc <- do.call(rbind, lapply(mc_files, function(f) {
      e <- new.env(); load(f, envir = e)
      stopifnot(e$n == g$n, e$p == g$p, abs(e$target_pi - g$target_pi) < 1e-8,
                e$K0 == true_rank)
      e$res[c("dat", "K_hat", "rel_M", "auc_model", "brier_model", "runtime")]
    }))
    mc <- mc[order(mc$dat), ]
    stopifnot(nrow(mc) == expected, !anyDuplicated(mc$dat), all(mc$dat == 1:expected),
              all(mc$K_hat %in% 0:8))
    names(mc)[names(mc) == "K_hat"] <- "rank"
    names(mc)[names(mc) == "runtime"] <- "seconds"
    for (nm in setdiff(metrics, names(mc))) mc[[nm]] <- NA_real_
    # zinbwave_fit.R computed this pi RE by plugging in saved posterior mean beta.
    pi_mc <- unique(x[c("dat", "mcbsvd_rel_pi_plugin")])
    stopifnot(!anyDuplicated(pi_mc$dat))
    mc$rel_pi <- pi_mc$mcbsvd_rel_pi_plugin[match(mc$dat, pi_mc$dat)]
    mc_common <- mc[mc$dat %in% common, ]

    rank_rows[[length(rank_rows) + 1L]] <- cbind(g, method = "MCBSVD", cohort = "all100",
      rank = NA_integer_, summarize_metrics(mc))
    rank_rows[[length(rank_rows) + 1L]] <- cbind(g, method = "MCBSVD", cohort = "paired",
      rank = NA_integer_, summarize_metrics(mc_common))
    for (k in ranks) {
      z <- x[x$dat %in% common & x$rank == k, ]
      rank_rows[[length(rank_rows) + 1L]] <- cbind(g, method = "ZINB", cohort = "paired",
        rank = k, summarize_metrics(z))
    }

    # 3. Choose one rank per dataset before computing accuracy/performance.
    # Oracle M RE uses truth: a simulation reference, not a practical selector.
    chosen <- list(MCBSVD_all100 = mc, MCBSVD_paired = mc_common)
    criteria <- c(ZINB_max_loglik = "loglik", ZINB_max_penalized_loglik = "penalized_loglik",
                  ZINB_oracle_min_M_RE = "rel_M")
    for (method in names(criteria)) {
      nm <- criteria[[method]]
      z <- x[x$dat %in% common, ]
      # Exact ties choose the smaller rank.
      score <- if (nm == "rel_M") z[[nm]] else -z[[nm]]
      z <- z[order(z$dat, score, z$rank), ]
      chosen[[method]] <- z[!duplicated(z$dat), ]
    }
    for (method in names(chosen)) {
      z <- chosen[[method]]
      if (nrow(z))
        selection_rows[[length(selection_rows) + 1L]] <- data.frame(
          g[rep(1L, nrow(z)), ], method = method, z[c("dat", "rank", metrics)], row.names = NULL)
    }
  }

  status <- do.call(rbind, status_rows)
  rank_summary <- do.call(rbind, rank_rows)
  selected <- do.call(rbind, selection_rows)

  # Empty paired groups have NA percentages, not zero.
  selection_summary <- list()
  methods <- c("MCBSVD_all100", "MCBSVD_paired", "ZINB_max_loglik",
               "ZINB_max_penalized_loglik", "ZINB_oracle_min_M_RE")
  for (i in seq_len(nrow(configs))) for (method in methods) {
    g <- configs[i, ]
    z <- selected[selected$n == g$n & selected$p == g$p &
                  abs(selected$target_pi - g$target_pi) < 1e-8 & selected$method == method, ]
    row <- cbind(g, method = method, summarize_metrics(z))
    row$correct_count <- sum(z$rank == true_rank)
    row$correct_pct <- if (nrow(z)) 100 * mean(z$rank == true_rank) else NA_real_
    row$under_pct <- if (nrow(z)) 100 * mean(z$rank < true_rank) else NA_real_
    row$over_pct <- if (nrow(z)) 100 * mean(z$rank > true_rank) else NA_real_
    for (k in 0:8) {
      row[[paste0("count_K", k)]] <- sum(z$rank == k)
      row[[paste0("pct_K", k)]] <- if (nrow(z)) 100 * mean(z$rank == k) else NA_real_
    }
    selection_summary[[length(selection_summary) + 1L]] <- row
  }
  selection_summary <- do.call(rbind, selection_summary)

  # 4. Save summaries only; source n*_p*_pi*_d*.csv files are never overwritten.
  write.csv(res, file.path(out, "rank_re_all.csv"), row.names = FALSE)
  write.csv(status, file.path(out, "fit_status_summary.csv"), row.names = FALSE)
  write.csv(rank_summary, file.path(out, "rank_re_summary.csv"), row.names = FALSE)
  write.csv(selected, file.path(out, "rank_selection_by_dataset.csv"), row.names = FALSE)
  write.csv(selection_summary, file.path(out, "rank_selection_summary.csv"), row.names = FALSE)

  cat("All100 = original MCBSVD 100 datasets; paired = ZINB succeeded at every K=2:8.\n")
  cat("Performance: median (Q1, Q3); rank percentages use the displayed dataset count.\n")
  cat("MC pi RE is plug-in; AUC/Brier evaluate structural zeros among observed zeros.\n")
  cat("Oracle min M RE uses truth. Warnings are retained; failure is not rank zero.\n")
  print(status, row.names = FALSE)
  for (i in seq_len(nrow(configs))) {
    g <- configs[i, ]
    cat(sprintf("\n--- n=%d p=%d pi=%.1f | true rank=%d ---\n", g$n, g$p, g$target_pi, true_rank))
    z <- rank_summary[rank_summary$n == g$n & abs(rank_summary$target_pi - g$target_pi) < 1e-8, ]
    tab <- z[c("method", "cohort", "rank", "datasets")]
    for (nm in c("rel_M", "rel_pi", "auc_model", "brier_model")) tab[[nm]] <- median_iqr(z, nm)
    print(tab, row.names = FALSE)
    cat("Likelihood by fixed rank (larger is better):\n")
    print(z[z$method == "ZINB", c("rank", "datasets", "median_loglik", "median_penalty",
                                  "median_penalized_loglik")], row.names = FALSE)
    cat("Rank selection (%), and M RE after selection:\n")
    z <- selection_summary[selection_summary$n == g$n & abs(selection_summary$target_pi - g$target_pi) < 1e-8, ]
    tab <- z[c("method", "datasets", "correct_pct", "under_pct", "over_pct")]
    tab$rel_M <- median_iqr(z, "rel_M")
    print(tab, row.names = FALSE, digits = 5)
  }
  # Values reported in the main text.
  paired <- rank_summary[rank_summary$cohort == "paired", ]
  best_k <- mc_wins <- logical(nrow(configs))
  for (i in seq_len(nrow(configs))) {
    g <- configs[i, ]
    z <- paired[paired$n == g$n & paired$p == g$p & abs(paired$target_pi - g$target_pi) < 1e-8, ]
    zb <- z[z$method == "ZINB", ]
    best_k[i] <- zb$rank[which.min(zb$median_rel_M)] == true_rank
    mc_wins[i] <- z$median_rel_M[z$method == "MCBSVD"] < min(zb$median_rel_M)
  }
  cat(sprintf("\nPaired datasets: %d of %d (%d without all seven ZINB-WaVE fits)\n",
              sum(status$paired_datasets), expected * nrow(configs),
              expected * nrow(configs) - sum(status$paired_datasets)))
  cat(sprintf("ZINB-WaVE median RE(M) lowest at K = %d: %d of %d configurations\n",
              true_rank, sum(best_k), nrow(configs)))
  cat(sprintf("MC-BSVD median RE(M) below ZINB-WaVE at every rank: %d of %d configurations\n",
              sum(mc_wins), nrow(configs)))

  # Table S5. Both methods use the paired datasets; ZINB-WaVE uses K = 3.
  rows <- "% (n,p) & target pi & N & MC-BSVD RE & ZINB-WaVE RE & MC-BSVD Brier & ZINB-WaVE Brier"
  for (i in seq_len(nrow(configs))) {
    g <- configs[i, ]
    z <- rank_summary[rank_summary$n == g$n & rank_summary$p == g$p &
                      abs(rank_summary$target_pi - g$target_pi) < 1e-8 & rank_summary$cohort == "paired", ]
    mc <- z[z$method == "MCBSVD", ]
    zb <- z[z$method == "ZINB" & !is.na(z$rank) & z$rank == 3, ]
    stopifnot(nrow(mc) == 1L, nrow(zb) == 1L, mc$datasets == zb$datasets)
    label <- if (i == 1L || g$n != configs$n[i - 1L]) sprintf("$(%d,%d)$", g$n, g$p) else ""
    rows <- c(rows, sprintf("%s & %.1f & %d & %.4f & %.4f & %.4f & %.4f \\\\",
                            label, g$target_pi, mc$datasets, mc$median_rel_pi, zb$median_rel_pi,
                            mc$median_brier_model, zb$median_brier_model))
    if (i < nrow(configs) && g$n != configs$n[i + 1L]) rows <- c(rows, "\\midrule")
  }
  writeLines(rows, file.path(PATHS$tables, "tab_supp_S5_structural_zeros.tex"))
  cat("\nSummary CSVs saved in: ", out, "\n", sep = "")
}

if (sys.nframe() == 0L) run_zinbwave_report()
