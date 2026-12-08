# Combine new estimation blocks in results/simulation/estimation/ by configuration.
# Move the source blocks into its blocks/ subfolder after combining.
# Run from the repository root. Supplied results are already combined.

rm(list=ls())
source("scripts/paths.R")
res_dir <- PATHS$estimation
blk_dir <- file.path(res_dir, "blocks")
dir.create(blk_dir, showWarnings = FALSE)

fs  <- list.files(res_dir, pattern = "^n\\d+_p\\d+_pi[0-9.]+_d\\d+\\.RData$", full.names = TRUE)
key <- sub("_d\\d+\\.RData$", "", basename(fs))
print(table(key))

merge_cfg <- function(fs){
  es <- lapply(fs, function(f){ e <- new.env(); load(f, envir = e); e })
  es <- es[order(sapply(es, function(e) min(e$res$dat)))]
  e1 <- es[[1]]
  e1$res <- do.call(rbind, lapply(es, `[[`, "res"))
  for(nm in c("sel_mat", "d_mat", "d_init", "d_true", "Khat_ch"))
    e1[[nm]] <- do.call(rbind, lapply(es, `[[`, nm))
  for(nm in c("truth_list", "ess_list", "scale_list", "attempt_list", "match_list", "rhat_list"))
    e1[[nm]] <- do.call(c, lapply(es, `[[`, nm))
  e1$ndat   <- nrow(e1$res)
  e1$t_total <- sum(sapply(es, `[[`, "t_total"))
  e1
}

for(k in unique(key)){
  e <- merge_cfg(fs[key == k])
  save(list = ls(e), envir = e, file = file.path(res_dir, paste0(k, ".RData")))
}
file.rename(fs, file.path(blk_dir, basename(fs)))   # Retain the source blocks.
