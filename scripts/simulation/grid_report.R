# Main Figure 1 from results/simulation/grid/grid_check.RData.
# Run from the repository root; the figure is written to output/figures/.

source("scripts/paths.R")
load(file.path(PATHS$grid, "grid_check.RData"))
mid    <- function(x) (x[-1] + x[-length(x)]) / 2
phi_of <- function(Z) atan2(Z[, 3], Z[, 2]) %% (2 * pi)

brk_c <- seq(-1, 1, length.out = n_bin + 1)
brk_p <- seq(0, 2 * pi, length.out = n_bin + 1)
bin_g <- list(cut(phi_of(Zg), brk_p, include.lowest = TRUE), cut(Zg[, 1], brk_c, include.lowest = TRUE))
Wg <- tapply(keep$w, bin_g, sum); Wg[is.na(Wg)] <- 0
Hm <- table(cut(phi_of(keep$Zs), brk_p, include.lowest = TRUE), cut(keep$Zs[, 1], brk_c, include.lowest = TRUE))
Hm <- matrix(as.numeric(Hm), n_bin, n_bin) / sum(Hm)
zl <- c(0, max(Wg))

tag <- function(t) mtext(t, side = 3, line = 0.4, adj = 0, at = grconvertX(0.02, "nfc", "user"), font = 2, cex = 1.2)
draw_main <- function(){
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2, 1))
  image(mid(brk_p), mid(brk_c), Wg, zlim = zl, xlab = expression(varphi), ylab = expression(cos ~ theta)); tag("A")
  image(mid(brk_p), mid(brk_c), pmin(Hm, zl[2]), zlim = zl, xlab = expression(varphi), ylab = expression(cos ~ theta)); tag("B")
  qqnorm(zp, pch = 16, cex = 0.3, main = "", xlab = "normal quantile", ylab = "observed"); tag("C")
  abline(a = 0, b = 1, col = 2, lwd = 2)
}
png(file.path(PATHS$figures, "fig_main_sim_gridcheck.png"), width = 12, height = 4, units = "in", res = 300); draw_main(); dev.off()

# Values reported in the text.
cat(sprintf("TV distance on the 5 x 8 partition: median %.4f, range %.4f to %.4f (%d datasets)\n",
            median(tv_all), min(tv_all), max(tv_all), sum(is.finite(tv_all))))
cat(sprintf("Reference mass in the bins used for z: median %.2f%%\n", 100 * median(mass_used, na.rm = TRUE)))
cat(sprintf("Maximum constraint violation: %.3g\n", max(viol, na.rm = TRUE)))
cat(sprintf("ESS of the coordinates of z: median %.0f\n", median(as.numeric(ess_z), na.rm = TRUE)))
cat(sprintf("Figure 1B: %d of %d bins exceed the upper color limit\n", sum(Hm > zl[2]), n_bin^2))
