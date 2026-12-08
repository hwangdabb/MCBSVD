# Table S2: rank-normalized split R-hat from results/simulation/multichain/.
# Run from the repository root. Optional arguments: input_directory output_directory.
# The default output directory is output/tables/.

source("scripts/paths.R")
data_dir <- PATHS$multichain
out_dir <- PATHS$table_multichain

# Optional arguments: input directory and output directory.
args <- commandArgs(trailingOnly = TRUE)
if(length(args) >= 1) data_dir <- args[1]
if(length(args) >= 2) out_dir <- args[2]

files <- list.files(data_dir, pattern = "^n[0-9]+_p[0-9]+_pi.*[.]RData$",
                    full.names = TRUE)
stopifnot(length(files) > 0)

# Exclude NA/NaN, but keep Inf: an infinite R-hat must not disappear.
stat <- function(x, fun){
  x <- x[!is.na(x)]
  if(!length(x)) return(NA_real_)
  fun(x)
}
med <- function(x) stat(x, median)
lo  <- function(x) stat(x, min)
hi  <- function(x) stat(x, max)
pct <- function(x, cutoff) stat(x, function(z) 100 * mean(z > cutoff))

rhat_rows <- dataset_rows <- list()
for(f in files){
  e <- new.env()
  load(f, envir = e)
  stopifnot(e$nchain > 1, length(e$rhat_list) == nrow(e$res))
  
  for(i in seq_len(nrow(e$res))){
    id <- data.frame(n = e$n, p = e$p, pi = e$target_pi, dat = e$res$dat[i])
    rh <- e$rhat_list[[i]]
    stopifnot(length(rh$M) == e$n * e$p)
    
    # Each row summarizes all elements of one parameter block in one dataset.
    for(nm in names(rh)){
      x <- as.numeric(rh[[nm]])
      rhat_rows[[length(rhat_rows) + 1L]] <- data.frame(
        id, parameter = nm, elements = length(x),
        n_NA = sum(is.na(x)), n_Inf = sum(is.infinite(x)),
        Rhat_median = med(x),
        Rhat_p95 = stat(x, function(z) unname(quantile(z, .95, type = 1))),
        Rhat_max = hi(x),
        pct_gt_1.01 = pct(x, 1.01),
        pct_gt_1.05 = pct(x, 1.05),
        pct_gt_1.10 = pct(x, 1.10)
      )
    }
    
    # These ESS fields use all chains. Original ess_M etc. use chain 1 only.
    cols <- c("ess_bulk_M_med", "ess_bulk_M_min",
              "ess_bulk_Ksum", "ess_bulk_logpost")
    ranks <- as.integer(e$Khat_ch[i, ])
    stopifnot(all(cols %in% names(e$res)), length(ranks) == e$nchain)
    dataset_rows[[length(dataset_rows) + 1L]] <- data.frame(
      id, nchain = e$nchain, niter = e$niter, nburn = e$nburn,
      nthin = e$nthin, draws_per_chain = e$nsamp,
      Khat_by_chain = paste(ranks, collapse = "/"),
      Khat_disagree = if(anyNA(ranks)) NA else length(unique(ranks)) > 1,
      Rhat_Ksum = as.numeric(rh$K_sum),
      Rhat_logpost = as.numeric(rh$logpost),
      e$res[i, cols, drop = FALSE]
    )
  }
  rm(e)
}

rhat_by_dataset <- do.call(rbind, rhat_rows)
datasets <- do.call(rbind, dataset_rows)
datasets <- datasets[order(datasets$n, datasets$p, datasets$pi, datasets$dat), ]
stopifnot(!anyDuplicated(datasets[, c("n", "p", "pi", "dat")]))

# Summarize datasets equally within each configuration and parameter block.
groups <- split(rhat_by_dataset,
                interaction(rhat_by_dataset$n, rhat_by_dataset$p,
                            rhat_by_dataset$pi, rhat_by_dataset$parameter,
                            drop = TRUE))
rhat_summary <- do.call(rbind, lapply(groups, function(d){
  data.frame(
    d[1, c("n", "p", "pi", "parameter")], datasets = nrow(d),
    median_Rhat_median = med(d$Rhat_median),
    median_Rhat_p95 = med(d$Rhat_p95), worst_Rhat = hi(d$Rhat_max),
    mean_pct_gt_1.01 = stat(d$pct_gt_1.01, mean),
    mean_pct_gt_1.05 = stat(d$pct_gt_1.05, mean),
    mean_pct_gt_1.10 = stat(d$pct_gt_1.10, mean),
    n_dataset_gt_1.01 = sum(d$Rhat_max > 1.01, na.rm = TRUE),
    n_NA = sum(d$n_NA), n_Inf = sum(d$n_Inf)
  )
}))
parameter_order <- c("M", "a", "b", "phi", "d", "beta0", "beta_r",
                     "beta_c", "K_sum", "logpost")
rhat_summary <- rhat_summary[order(rhat_summary$n, rhat_summary$p,
                                   rhat_summary$pi, match(rhat_summary$parameter, parameter_order)), ]

groups <- split(datasets, interaction(datasets$n, datasets$p, datasets$pi, drop = TRUE))
ess_rank_summary <- do.call(rbind, lapply(groups, function(d){
  data.frame(
    d[1, c("n", "p", "pi")], datasets = nrow(d),
    Khat_disagree_datasets = sum(d$Khat_disagree, na.rm = TRUE),
    Khat_unavailable_datasets = sum(is.na(d$Khat_disagree)),
    median_Rhat_Ksum = med(d$Rhat_Ksum), worst_Rhat_Ksum = hi(d$Rhat_Ksum),
    median_Rhat_logpost = med(d$Rhat_logpost),
    median_bulkESS_M = med(d$ess_bulk_M_med),
    worst_bulkESS_M = lo(d$ess_bulk_M_min),
    median_bulkESS_Ksum = med(d$ess_bulk_Ksum),
    worst_bulkESS_Ksum = lo(d$ess_bulk_Ksum),
    median_bulkESS_logpost = med(d$ess_bulk_logpost),
    worst_bulkESS_logpost = lo(d$ess_bulk_logpost)
  )
}))
ess_rank_summary <- ess_rank_summary[order(ess_rank_summary$n,
                                           ess_rank_summary$p, ess_rank_summary$pi), ]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Table S2. Median of the within-dataset medians, with the overall maximum.
parameters <- c("M", "a", "b", "phi", "d", "beta0", "beta_r", "beta_c", "logpost")
labels <- c("$\\mathbf{M}$", "$\\mathbf{a}$", "$\\mathbf{b}$", "$\\boldsymbol{\\phi}$",
            "Ordered singular values", "$\\beta_0$", "$\\beta_r$", "$\\beta_c$", "Log posterior")
sizes <- sort(unique(rhat_summary$n))
rows <- "% Quantity & (300,100) & (500,200) & (700,300) & (1000,500)"
for (i in seq_along(parameters)) {
  d <- rhat_summary[rhat_summary$parameter == parameters[i], ]
  d <- d[match(sizes, d$n), ]
  stopifnot(nrow(d) == 4L, !anyNA(d$n), all(d$pi == 0.5))
  cells <- sprintf("%.3f (%.3f)", d$median_Rhat_median, d$worst_Rhat)
  rows <- c(rows, paste0(labels[i], " & ", paste(cells, collapse = " & "), " \\\\"))
}
writeLines(rows, file.path(out_dir, "tab_supp_S2_multichain.tex"))

report <- capture.output({
  cat("MULTI-CHAIN SIMULATION REPORT\n", "Data: ", data_dir, "\n", sep = "")
  cat("Files:", length(files), "| Datasets:", nrow(datasets), "\n\n")
  print(unique(datasets[, c("n", "p", "pi", "nchain", "niter", "nburn",
                            "nthin", "draws_per_chain")]), row.names = FALSE)
  cat("\nR-HAT BY CONFIGURATION AND PARAMETER\n")
  print(rhat_summary, row.names = FALSE, digits = 4)
  cat("\nBULK ESS AND RANK AGREEMENT\n")
  print(ess_rank_summary, row.names = FALSE, digits = 4)
  cat("\nDATASET DETAILS\n")
  print(datasets, row.names = FALSE, digits = 4)
  cat("\nNotes:\n",
      "R-hat summaries use every saved element, not a random sample.\n",
      "Within-dataset medians/p95s are summarized by their median across datasets.\n",
      "Percentages exclude NA/NaN and include Inf; missing counts are reported separately.\n",
      "Unavailable diagnostics are not passes. Constant quantities can yield NA.\n",
      "ESS columns are stored multi-chain bulk ESS, not chain-1 ESS or tail ESS.\n",
      "Khat agreement alone does not establish convergence of K_sum.\n",
      "U/V coordinates are not compared directly because of sign/permutation ambiguity.\n",
      "All diagnostics describe the recorded runs; they do not prove convergence.\n", sep = "")
})
cat(paste(report, collapse = "\n"), "\n")
cat("\nReports saved to:", normalizePath(out_dir), "\n")
