# Figure S1 and Table S1 from results/simulation/uniform/prior_only.RData.
# Run from the repository root; outputs go to output/figures/ and output/tables/.

source("scripts/paths.R")
load(file.path(PATHS$uniform, "prior_only.RData"))
out_dir <- PATHS$figures

cat(sprintf("\n%s\nFOR THE PAPER\n%s\n", strrep("=", 66), strrep("=", 66)))
cat(sprintf("setting : n = %d, p = %d, %d directions per factor matrix\n", n, p, n_dir))
cat(sprintf("chain   : %d iterations, %d discarded, thinned by %d, %d draws\n", niter, nburn, nthin, nsamp))
cat("KS distances are compared descriptively with 1.36/sqrt(ESS).\n")
cat("These ESS-adjusted benchmarks are not calibrated MCMC test thresholds.\n")

for(rr in res){
  cat(sprintf("\n%s K = %d %s\n", strrep("-", 22), rr$K, strrep("-", 22)))
  for(z in list(list(o = rr$U, lab = "U"), list(o = rr$V, lab = "V"))){
    o <- z$o
    cat(sprintf("%s, frame of %d columns in a subspace of dimension %d\n", z$lab, o$K, o$h))
    cat(sprintf("  column marginal, supremum gap : median %.4f, reference %.4f, ratio %.2f\n", median(o$D), median(o$ref), median(o$D / o$ref)))
    cat(sprintf("  second moment, expected 1     : median %.4f, largest deviation %.4f\n", median(o$m2), max(abs(o$m2 - 1))))
    cat(sprintf( "    estimated MCSE of the scaled second moment: median %.4f\n", median(o$m2_mcse, na.rm = TRUE) ))
    cat(sprintf("  squared norm of the %d projections, supremum gap : median %.4f\n", o$K, median(o$Dq)))
    cat(sprintf("    reference %.4f, ratio %.2f\n", median(o$ref_q), median(o$Dq / o$ref_q)))
    cat(sprintf("  ESS : median %.0f of %d draws\n", median(o$ess), nsamp))
  }
  cat(sprintf("acceptance %.3f / %.3f (target 0.574) | step %.4f / %.4f\n", rr$acc["U"], rr$acc["V"], rr$eps["U"], rr$eps["V"]))
  cat(sprintf("frozen blocks %.3g | constraint U %.2e V %.2e | %.0f s\n", rr$frozen, rr$viol["U"], rr$viol["V"], rr$runtime))
  if(rr$frozen > 1e-10)
    cat("  WARNING: a block that should be held fixed moved\n")
}

# Autocorrelation affects the Monte Carlo uncertainty of second moments;
# it does not by itself imply downward bias under stationarity.
cat("\nscaled second moment and effective sample size by K\n")
for(rr in res)
  cat(sprintf("  K = %d : U %.4f at ESS %.0f | V %.4f at ESS %.0f\n",
              rr$K, median(rr$U$m2), median(rr$U$ess),
              median(rr$V$m2), median(rr$V$ess)))

# Supplementary Figure S1: squared projections and scaled second moments.
K_main <- max(K_set)
rr <- res[[paste0("K", K_main)]]

draw_main <- function(titled){
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, if(titled) 2.5 else 1.2, 1), mgp = c(2.4, 0.7, 0))
  ttl <- function(s) if(titled) s else ""

  for(z in list(list(o = rr$U, lab = "U"), list(o = rr$V, lab = "V"))){
    o  <- z$o
    xr <- range(apply(o$q, 2, quantile, c(0.001, 0.999)))
    plot(NA, xlim = xr, ylim = c(0, 1), ylab = "CDF",
         xlab = bquote(group("||", .(as.name(z$lab))^T * w, "||")^2),
         main = ttl(sprintf("%s, projection of w onto the column space", z$lab)))
    for(j in seq_len(ncol(o$q)))
      lines(ecdf(o$q[, j]), col = "gray70", do.points = FALSE)
    curve(pbeta(x, o$shape_q[1], o$shape_q[2]), add = TRUE, col = 2, lwd = 2)
  }

  yl <- range(c(rr$U$m2, rr$V$m2, 1))
  plot(as.numeric(rr$U$m2), pch = 16, cex = 0.6, col = "gray20", ylim = yl,
       xlab = "direction and column", ylab = "scaled second moment", main = ttl("second moment"))
  points(as.numeric(rr$V$m2), pch = 4, cex = 0.6, lwd = 1.1, col = "gray55")
  abline(h = 1, col = 2, lwd = 2)
  legend("topright", c("U", "V"), pch = c(16, 4), col = c("gray20", "gray55"), bty = "n", cex = 0.95)
}

png(file.path(out_dir, "fig_supp_sim_prior_only.png"), width = 12, height = 4.2, units = "in", res = 300)
draw_main(TRUE); dev.off()

# Table S1. Medians over the directions, and over the columns for column-level summaries.
rows <- "% K & Factor & Subspace KS & Column KS & Scaled second moment & ESS"
for (rr in res) for (factor in c("U", "V")) {
  o <- rr[[factor]]
  rows <- c(rows, sprintf("%d & $\\mathbf{%s}$ & %.4f & %.4f & %.4f & %.0f \\\\",
                          rr$K, factor, median(o$Dq), median(o$D), median(o$m2), median(o$ess)))
}
writeLines(rows, file.path(PATHS$tables, "tab_supp_S1_uniform.tex"))
