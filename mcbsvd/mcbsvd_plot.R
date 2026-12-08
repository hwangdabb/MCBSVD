# MC-BSVD trace plots and posterior diagnostics.
# Sourced by fitting/summary scripts; aligned draws come from post_process().

trace_panel <- function(x, label, truth = NULL, level = 0.95, digits = 3){
  x <- as.numeric(x)
  if(!length(x) || all(!is.finite(x))){ plot.new(); text(0.5, 0.5, paste(label, "unavailable")); return(invisible()) }
  a_lo <- (1 - level) / 2
  ci   <- quantile(x, c(a_lo, 1 - a_lo), type = 8, names = FALSE, na.rm = TRUE)
  m    <- mean(x, na.rm = TRUE)
  
  ttl <- if(is.null(truth) || !is.finite(truth))
    sprintf("%s  post %.*f", label, digits, m)
  else
    sprintf("%s  true %.*f  post %.*f", label, digits, truth, digits, m)
  
  plot(x, type = "l", main = ttl, cex.main = 0.85, xlab = "", ylab = "")
  abline(h = ci, col = "steelblue", lty = 2)
  abline(h = m,  col = "steelblue")
  if(!is.null(truth) && is.finite(truth)) abline(h = truth, col = "red", lwd = 1.5)
}

trace_plain <- function(x, main, ...){
  plot(as.numeric(x), type = "l", main = main, cex.main = 0.85,  xlab = "", ylab = "", ...)
}

# Match each posterior component to a true component and fix the joint sign.
match_truth <- function(pp, sim){
  K  <- dim(pp$U)[3]
  out <- list(truth = rep(NA_integer_, K), sgn = rep(1, K))
  if(is.null(sim)) return(out)
  
  act <- which(pp$sel > 0.5)
  K0 <- ncol(sim$U0)
  if(!length(act)) return(out)
  
  U_bar <- apply(pp$U[, , act, drop = FALSE], c(2,3), mean)
  V_bar <- apply(pp$V[, , act, drop = FALSE], c(2,3), mean)
  
  # C[l, q] : true component l against the q-th selected slot
  C <- abs(t(sim$U0) %*% U_bar + t(sim$V0) %*% V_bar)
  
  # solve_LSAP requires nrow <= ncol, so assign from whichever side is smaller.
  # K_hat < K0 is possible when a true dimension is not selected.
  if(K0 <= length(act)){
    pairs <- cbind(l = seq_len(K0), q = as.integer(clue::solve_LSAP(C, maximum = TRUE)))
  } else {
    pairs <- cbind(l = as.integer(clue::solve_LSAP(t(C), maximum = TRUE)), q = seq_along(act))
  }
  
  for(r in seq_len(nrow(pairs))){
    l <- pairs[r, "l"]; q <- pairs[r, "q"]; k <- act[q]
    out$truth[k] <- l
    sg <- sum(U_bar[, q] * sim$U0[, l]) + sum(V_bar[, q] * sim$V0[, l])
    out$sgn[k]   <- if(sg == 0) 1 else sign(sg)
  }
  out
}

# Lay out a sequence of panels across as many pages as needed.
# `draw` is a function of the panel index.
paged <- function(n_panel, draw, nr = 5, nc = 2){
  per  <- nr * nc
  op <- par(mfrow = c(nr, nc), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0)); on.exit(par(op))
  for(q in seq_len(n_panel)) draw(q)
  # fill the last page so that panels are not stretched
  rem <- (per - n_panel %% per) %% per
  for(q in seq_len(rem)) plot.new()
}

# ------------------------------------------------------------
# Scalar blocks: log posterior, selected rank, dropout coefficients
# ------------------------------------------------------------
plot_scalar <- function(fit, pp, sim = NULL){
  op <- par(mfrow = c(3, 2), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0)); on.exit(par(op))
  
  trace_plain(fit$draws$logpost, "log posterior")
  trace_plain(rowSums(pp$Z), "selected rank per draw", ylim = c(0, ncol(pp$Z)))
  for(nm in c("beta0", "beta_r", "beta_c"))
    trace_panel(fit$draws[[nm]], nm, if(is.null(sim)) NULL else sim[[nm]])
  plot.new()
}

# ------------------------------------------------------------
# Singular values, inclusion indicators and running inclusion frequencies,
# for every dimension
# ------------------------------------------------------------
plot_rank <- function(pp, sim = NULL){
  K  <- ncol(pp$D)
  
  op <- par(mfrow = c(3, 3), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0)); on.exit(par(op))
  
  mt <- match_truth(pp, sim)
  for(k in seq_len(K)){
    trace_panel(pp$D[, k], sprintf("d[%d]", k),
                if (is.null(mt) || is.na(mt$truth[k])) NULL else sim$d0[mt$truth[k]],
                digits = 1) 
    trace_plain(pp$Z[, k], sprintf("Z[%d]  sel %.3f", k, pp$sel[k]), ylim = c(-0.1, 1.1))
    abline(h = 0.5, col = "gray50", lty = 3)
    
    z <- pp$Z[, k]
    plot(cumsum(z) / seq_along(z), type = "l", ylim = c(0, 1), xlab = "", ylab = "",
         main = sprintf("run. sel[%d]  flips %d", k, sum(diff(z) != 0)))
    abline(h = 0.5, col = "gray50", lty = 3)
  }
}

# ------------------------------------------------------------
# Entries of M returned by summarize_post
# ------------------------------------------------------------
plot_M <- function(mm, sim = NULL, n_show = 200, nr = 5, nc = 2, seed = 1){
  n_avail <- ncol(mm$M_ess)
  n_show  <- min(n_show, n_avail)
  n_row   <- mm$n
  set.seed(seed)
  pick <- sort(sample.int(n_avail, n_show))
  paged(n_show, function(q){
    e   <- pick[q]
    lin <- mm$ess_idx[e]
    i <- ((lin - 1) %% n_row) + 1
    j <- ((lin - 1) %/% n_row) + 1
    trace_panel(mm$M_ess[, e], sprintf("M[%d,%d]", i, j),
                if(is.null(sim)) NULL else sim$M0[i, j])
  }, nr, nc)
}

# ------------------------------------------------------------
# Factor columns, laid out as the matrix itself: one column of panels per
# latent dimension, `nr` rows of the factor matrix per page. Reading down
# a page follows the rows of U (or V), reading across follows the columns.
# ------------------------------------------------------------
plot_factor <- function(pp, sim = NULL, which = c("U", "V"), dims = NULL, rows = NULL, nr = 10){
  which <- match.arg(which)
  A     <- if(which == "U") pp$U else pp$V
  A0    <- if(is.null(sim)) NULL else if(which == "U") sim$U0 else sim$V0
  
  K  <- dim(A)[3]; m <- dim(A)[2]
  dims <- if(is.null(dims)) seq_len(max(pp$K_hat, 1)) else intersect(dims, seq_len(K))
  rows <- if(is.null(rows)) seq_len(m) else intersect(rows, seq_len(m))
  nd   <- length(dims)
  
  op <- par(mfrow = c(nr, nd), mar = c(2, 2.5, 1.8, 0.6), mgp = c(1.4, 0.4, 0)); on.exit(par(op))
  
  mt <- match_truth(pp, sim)
  for(start in seq(1, length(rows), by = nr)){
    blk <- rows[start:min(start + nr - 1, length(rows))]
    for(i in blk) for(k in dims){
      trace_panel(A[, i, k] * mt$sgn[k],
                  sprintf("%s[%d,%d]", which, i, k),
                  if (is.null(sim) || is.na(mt$truth[k])) NULL else A0[i, mt$truth[k]])
    }
    # pad the last page so that panels keep their size
    rem <- (nr - length(blk)) * nd
    for(q in seq_len(rem)) plot.new()
  }
}

# ------------------------------------------------------------
# Additive effects and dispersions, every index
# ------------------------------------------------------------
plot_vector <- function(fit, sim = NULL, which = c("a", "b", "phi"), idx = NULL, nr = 5, nc = 2){
  spec <- c(a = "a0", b = "b0", phi = "phi0")
  for(nm in which){
    X  <- fit$draws[[nm]]
    ii <- if(is.null(idx)) seq_len(ncol(X)) else intersect(idx, seq_len(ncol(X)))
    tv <- if(is.null(sim)) NULL else sim[[spec[[nm]]]]
    paged(length(ii), function(q){
      i <- ii[q]
      trace_panel(X[, i], sprintf("%s[%d]", nm, i), if(is.null(tv)) NULL else tv[i])
    }, nr, nc)
  }
}

# ------------------------------------------------------------
# Constraint violation and adapted proposal scales
# ------------------------------------------------------------
plot_sampler <- function(fit){
  op <- par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(3, 2), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0))
  for(nm in c("U", "V")) for(j in 1:3){
    v <- fit$constraint[[nm]][, j]
    trace_plain(v, sprintf("%s %s  max %.1e", nm, fit$constraint$columns[j], max(v)))
  }
  
  par(mfrow = c(2, 2))
  for(nm in c("u_eps", "v_eps", "d_jump")){
    tr <- fit$trace[[nm]]
    if(!is.null(tr) && nrow(tr) > 1 && isTRUE(all(tr > 0)))
      matplot(tr, type = "l", lty = 1, log = "y", main = nm, xlab = "batch", ylab = "", cex.main = 0.85)
    else { plot.new(); text(0.5, 0.5, paste(nm, "not adapted")) }
  }
  plot.new()
}

# ------------------------------------------------------------
# Sphere diagnostics, every dimension.
#   step angle: geodesic distance between consecutive draws on C_k,
#     which does not depend on the basis
#   tangent PCA: draws mapped to the tangent space at their extrinsic
#     mean by the logarithmic map, then projected to two dimensions
# ------------------------------------------------------------
log_map_sphere <- function(u, u0, eps = 1e-8){
  ip <- max(min(sum(u * u0), 1), -1)
  th <- acos(ip)
  if(th < eps) return(rep(0, length(u)))
  (th / sin(th)) * (u - ip * u0)
}

plot_sphere <- function(pp, which = c("U", "V"), dims = NULL, thin = 1, nr = 3){
  which <- match.arg(which)
  A  <- if(which == "U") pp$U else pp$V
  K  <- dim(A)[3]
  dims <- if(is.null(dims)) seq_len(max(pp$K_hat, 1)) else intersect(dims, seq_len(K))
  ii <- seq(1, dim(A)[1], by = thin)
  
  op <- par(mfrow = c(nr, 2), mar = c(2.5, 2.5, 2, 1),
            mgp = c(1.5, 0.5, 0)); on.exit(par(op))
  
  for(k in dims){
    X <- matrix(A[ii, , k], nrow = length(ii))
    S <- nrow(X)
    
    ip  <- pmax(pmin(rowSums(X[-1, , drop = FALSE] * X[-S, , drop = FALSE]), 1), -1)
    ang <- acos(ip)
    trace_plain(ang, sprintf("%s dim %d  step angle, median %.3f",
                             which, k, median(ang)))
    
    u0 <- colMeans(X); nrm <- sqrt(sum(u0^2))
    if(nrm < 1e-10){
      plot.new(); text(0.5, 0.5, "degenerate mean"); next
    }
    u0 <- u0 / nrm
    Z  <- t(apply(X, 1, log_map_sphere, u0 = u0))
    pc <- tryCatch(prcomp(Z, center = TRUE, scale. = FALSE), error = function(e) NULL)
    if(is.null(pc)){
      plot.new(); text(0.5, 0.5, "tangent PCA failed")
    } else {
      ev <- pc$sdev^2
      plot(pc$x[, 1], pc$x[, 2], type = "l", col = "gray50",
           xlab = "PC1", ylab = "PC2", cex.main = 0.85,
           main = sprintf("%s dim %d  tangent PCA, PC1+2 %.0f%%",
                          which, k, 100 * sum(ev[1:2]) / sum(ev)))
      points(pc$x[1, 1], pc$x[1, 2], pch = 16, col = "red")
      points(pc$x[S, 1], pc$x[S, 2], pch = 16, col = "blue")
    }
  }
  # pad so that U and V occupy the same number of pages
  rem <- (nr - length(dims) %% nr) %% nr
  for(q in seq_len(2 * rem)) plot.new()
}

# ------------------------------------------------------------
# Write each parameter block to its own PDF.
#   dir   : output directory, created if absent
#   tag   : prefix for the file names, e.g. "n300_p100_pi0.5"
#   Every index is drawn unless the corresponding argument restricts it.
# ------------------------------------------------------------
save_diagnostics <- function(fit, pp, mm, sim = NULL, dir = ".", tag = "",
                             width = 8, height = 10,
                             n_M = NULL, factor_rows = NULL, factor_nr = 10,
                             vector_idx = NULL, sphere_thin = 1,
                             blocks = c("scalar", "rank", "M", "U", "V", "vector", "sampler", "sphere")){
  if(!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  pre <- if(nzchar(tag)) paste0(tag, "_") else ""
  
  written <- character(0)
  wrap <- function(nm, expr){
    f <- file.path(dir, sprintf("%s%s.pdf", pre, nm))
    pdf(f, width = width, height = height)
    on.exit(dev.off(), add = TRUE)
    force(expr)
    written <<- c(written, f)
  }
  
  rows_arg <- if(is.null(factor_rows)) NULL else seq_len(factor_rows)
  
  if("scalar"  %in% blocks) wrap("scalar",  plot_scalar(fit, pp, sim))
  if("rank"    %in% blocks) wrap("rank",    plot_rank(pp, sim))
  if("M"       %in% blocks) wrap("M", plot_M(mm, sim, n_show = if(is.null(n_M)) ncol(mm$M_ess) else n_M))
  if("U"       %in% blocks) wrap("U", plot_factor(pp, sim, "U", rows = rows_arg, nr = factor_nr))
  if("V"       %in% blocks) wrap("V", plot_factor(pp, sim, "V", rows = rows_arg, nr = factor_nr))
  if("vector"  %in% blocks){ 
    for(nm in c("a", "b", "phi")) wrap(nm, plot_vector(fit, sim, which = nm, idx = vector_idx))
  }
  if("sampler" %in% blocks) wrap("sampler", plot_sampler(fit))
  if("sphere"  %in% blocks) wrap("sphere", {
    plot_sphere(pp, "U", thin = sphere_thin)
    plot_sphere(pp, "V", thin = sphere_thin)
  })
  
  cat(sprintf("wrote %d files to %s\n", length(written), dir))
  invisible(written)
}


# ============================================================
# MC-BSVD: multi-chain overlay diagnostics
#   Chains are drawn on one panel in different colours, with the
#   rank-normalized split R-hat in the title.
#
#   Only quantities identified without alignment are plotted: entries of M,
#   the spectrum sorted within each draw, the additive effects, the
#   dispersions, the dropout coefficients, sum_k Z_k, and the log posterior.
#   This is the same set rhat_summary uses, so the numbers here and in the
#   R-hat table agree by construction. The columns of U and V and the
#   slot-indexed Z_k are omitted: a separate chain need not place the same
#   factor in the same slot, and post_process aligns each chain to its own
#   reference, which does not make chains comparable to each other.
# ============================================================

chain_cols <- function(nc){
  base <- c("#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f")
  if(nc <= length(base)) base[seq_len(nc)] else grDevices::hcl.colors(nc, "Dark 3")
}

# ------------------------------------------------------------
# One overlaid panel.  X : nsamp x nchain, one column per chain.
# ------------------------------------------------------------
trace_multi <- function(X, label, truth = NULL, digits = 3, legend = FALSE){
  X <- as.matrix(X)
  if(!nrow(X) || all(!is.finite(X))){
    plot.new(); text(0.5, 0.5, paste(label, "unavailable")); return(invisible())
  }
  nc <- ncol(X); col <- chain_cols(nc)
  rh <- tryCatch(posterior::rhat(X), error = function(e) NA_real_)
  m  <- mean(X, na.rm = TRUE)
  
  ttl <- if(is.null(truth) || !is.finite(truth))
    sprintf("%s  Rhat %.3f  post %.*f", label, rh, digits, m)
  else
    sprintf("%s  true %.*f  Rhat %.3f  post %.*f", label, digits, truth, rh, digits, m)
  
  matplot(X, type = "l", lty = 1, lwd = 0.6, col = col, main = ttl, cex.main = 0.8, xlab = "", ylab = "")
  if(!is.null(truth) && is.finite(truth)) abline(h = truth, col = "red", lwd = 1.5)
  if(legend) legend("topright", paste("chain", seq_len(nc)), col = col, lty = 1, bty = "n", cex = 0.6)
}

# nsamp x nchain matrix from an accessor applied to each fit
chain_mat <- function(fits, acc){
  ns <- length(fits[[1]]$draws$logpost)
  vapply(fits, function(f) as.numeric(acc(f)), numeric(ns))
}

# One entry of M for every draw, without reconstructing the matrix:
# M[i,j]^(s) = sum_k D[s,k] U[s,i,k] V[s,j,k], which is O(S K) per entry.
m_entry <- function(f, i, j){
  ns <- nrow(f$draws$D)
  K <- ncol(f$draws$D)
  rowSums(f$draws$D * matrix(f$draws$U[, i, ], ns, K) * matrix(f$draws$V[, j, ], ns, K))
}

rhat_of <- function(X) tryCatch(posterior::rhat(as.matrix(X)),     error = function(e) NA_real_)
ess_of  <- function(X) tryCatch(posterior::ess_bulk(as.matrix(X)), error = function(e) NA_real_)

# ------------------------------------------------------------
# Scalar blocks. The log posterior gets both a trace and a per-chain
# density: chains that have settled on different modes separate in the
# density even when the traces look similar.
# ------------------------------------------------------------
plot_chains_scalar <- function(fits, sim = NULL){
  op <- par(mfrow = c(3, 2), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0)); on.exit(par(op))
  nc  <- length(fits); col <- chain_cols(nc)
  
  lp <- chain_mat(fits, function(f) f$draws$logpost)
  trace_multi(lp, "log posterior", legend = TRUE, digits = 1)
  
  dens <- lapply(seq_len(nc), function(c) density(lp[, c]))
  plot(range(sapply(dens, function(d) range(d$x))),
       c(0, max(sapply(dens, function(d) max(d$y)))), type = "n",
       main = "log posterior, by chain", cex.main = 0.8, xlab = "", ylab = "")
  for(c in seq_len(nc)) lines(dens[[c]], col = col[c], lwd = 1.2)
  
  trace_multi(chain_mat(fits, function(f) rowSums(f$draws$Z)), "selected rank", digits = 2)
  for(nm in c("beta0", "beta_r", "beta_c"))
    trace_multi(chain_mat(fits, function(f) f$draws[[nm]]), nm, if(is.null(sim)) NULL else sim[[nm]])
}

# ------------------------------------------------------------
# Spectrum, sorted within each draw so that it does not depend on the slot
# ------------------------------------------------------------
plot_chains_d <- function(fits, sim = NULL, nr = 3, nc = 3){
  K  <- ncol(fits[[1]]$draws$D)
  Ds <- lapply(fits, function(f){
    D <- f$draws$D
    if(K == 1) D else t(apply(D, 1, sort, decreasing = TRUE))
  })
  ns <- nrow(Ds[[1]])
  d0 <- if(is.null(sim)) NULL else c(sort(sim$d0, decreasing = TRUE),
                                     rep(0, max(0, K - length(sim$d0))))
  paged(K, function(k)
    trace_multi(vapply(Ds, function(m) m[, k], numeric(ns)), sprintf("d(%d), sorted", k),
                if(is.null(d0)) NULL else d0[k], digits = 1), nr, nc)
}

# ------------------------------------------------------------
# Entries of M.
#   n_scan entries are scanned for their R-hat; the first page summarizes
#   that scan, and the panels that follow show the n_show entries selected
#   by `select`. "worst" is the useful default for a convergence check:
#   a random sample is dominated by entries that mix easily.
# ------------------------------------------------------------
plot_chains_M <- function(fits, sim = NULL, n_show = 20, nr = 5, nc = 2, seed = 1){
  n <- dim(fits[[1]]$draws$U)[2]; p <- dim(fits[[1]]$draws$V)[2]
  set.seed(seed)
  lin <- sort(sample.int(n * p, min(n_show, n * p)))
  ii  <- ((lin - 1) %%  n) + 1
  jj  <- ((lin - 1) %/% n) + 1
  ns  <- nrow(fits[[1]]$draws$D)
  paged(length(lin), function(q)
    trace_multi(vapply(fits, function(f) m_entry(f, ii[q], jj[q]), numeric(ns)),
                sprintf("M[%d,%d]", ii[q], jj[q]), if(is.null(sim)) NULL else sim$M0[ii[q], jj[q]]),
    nr, nc)
}

# ------------------------------------------------------------
# Additive effects and dispersions
# ------------------------------------------------------------
plot_chains_vector <- function(fits, sim = NULL, which = c("a", "b", "phi"),
                               idx = NULL, n_show = 20, nr = 5, nc = 2, seed = 1){
  spec <- c(a = "a0", b = "b0", phi = "phi0")
  for(nm in which){
    m  <- ncol(fits[[1]]$draws[[nm]])   # number of parameter index
    ii <- if(is.null(idx)) seq_len(m) else intersect(idx, seq_len(m))
    if(length(ii) > n_show){ set.seed(seed); ii <- sort(sample(ii, n_show)) }
    tv <- if(is.null(sim)) NULL else sim[[spec[[nm]]]]
    paged(length(ii), function(q){
      i <- ii[q]
      trace_multi(chain_mat(fits, function(f) f$draws[[nm]][, i]),
                  sprintf("%s[%d]", nm, i),
                  if(is.null(tv)) NULL else tv[i])
    }, nr, nc)
  }
}

# ============================================================
# Distributions over every element
#   The blocks above have one index each running over genes (i), cells (j),
#   or entries (i,j), so per-element panels run to hundreds of pages. What
#   is worth looking at instead is how the per-element diagnostics are
#   distributed, which is what this block draws.
# ============================================================

hist_panel <- function(x, main, ref = NULL, ref_col = "orange", xlab = "", log_x = FALSE){
  x <- x[is.finite(x)]
  if(!length(x)){ plot.new(); text(0.5, 0.5, paste(main, "unavailable")); return(invisible()) }
  ttl <- sprintf("%s\nmin %.3g   median %.3g   max %.3g", main, min(x), median(x), max(x))
  if(log_x && min(x) > 0){
    hist(log10(x), breaks = 40, col = "grey85", border = "white",
         main = ttl, cex.main = 0.75, xlab = paste0("log10 ", xlab), ylab = "")
    if(!is.null(ref)) abline(v = log10(ref), col = ref_col, lty = 2)
  } else {
    hist(x, breaks = 40, col = "grey85", border = "white",
         main = ttl, cex.main = 0.75, xlab = xlab, ylab = "")
    if(!is.null(ref)) abline(v = ref, col = ref_col, lty = 2)
  }
}

# posterior means against the truth, as two histograms on one axis
hist_overlay <- function(x, y = NULL, main, labs = c("posterior mean", "truth")){
  x <- x[is.finite(x)]
  if(!length(x)){ plot.new(); text(0.5, 0.5, paste(main, "unavailable")); return(invisible()) }
  y   <- if(is.null(y)) NULL else y[is.finite(y)]
  rng <- range(c(x, y)); pad <- max(diff(rng), .Machine$double.eps) * 1e-6
  br  <- seq(rng[1] - pad, rng[2] + pad, length.out = 41)
  hx  <- hist(x, breaks = br, plot = FALSE)
  hy  <- if(is.null(y)) NULL else hist(y, breaks = br, plot = FALSE)
  ym  <- max(hx$density, if(is.null(hy)) 0 else hy$density)
  ttl <- if(is.null(y)) main
  else sprintf("%s\ncor %.3f", main, suppressWarnings(cor(x, y)))
  plot(range(br), c(0, ym), type = "n", main = ttl, cex.main = 0.75, xlab = "", ylab = "")
  plot(hx, freq = FALSE, col = adjustcolor("#1f77b4", 0.55), border = NA, add = TRUE)
  if(!is.null(hy)) plot(hy, freq = FALSE, col = adjustcolor("#d62728", 0.45), border = NA, add = TRUE)
  legend("topright", labs[seq_len(1 + !is.null(y))], bty = "n", cex = 0.6,
         fill = adjustcolor(c("#1f77b4", "#d62728"), 0.55)[seq_len(1 + !is.null(y))])
}

# ------------------------------------------------------------
# One page per block: R-hat, ESS, and posterior mean against the truth,
# each over every element of that block.
#   rh : output of rhat_summary(fits). When supplied its M R-hat and ESS
#        are used, which cover all n*p entries; otherwise M is summarized
#        from a scan of n_scan random entries.
#   mm : output of summarize_post, used for the posterior mean of M.
# ------------------------------------------------------------
plot_chains_hist <- function(fits, rh = NULL, mm = NULL, sim = NULL,
                             n_scan = 2000, seed = 1){
  ns <- nrow(fits[[1]]$draws$D)
  n  <- dim(fits[[1]]$draws$U)[2]; p <- dim(fits[[1]]$draws$V)[2]
  
  #--- M, indexed by (i, j) -----------------------------------
  if(!is.null(rh) && !is.null(rh$rhat$M)){
    M_rh  <- as.numeric(rh$rhat$M); M_es <- as.numeric(rh$ess$M)
    M_mu  <- if(is.null(mm)) NULL else as.numeric(mm$M_hat)
    M_tr  <- if(is.null(sim)) NULL else as.numeric(sim$M0)
    M_lab <- sprintf("M, all %d entries (i,j)", n * p)
  } else {
    set.seed(seed)
    lin <- sort(sample.int(n * p, min(n_scan, n * p)))
    ii  <- ((lin - 1) %%  n) + 1; jj <- ((lin - 1) %/% n) + 1
    Xs  <- lapply(seq_along(lin), function(q)
      vapply(fits, function(f) m_entry(f, ii[q], jj[q]), numeric(ns)))
    M_rh  <- vapply(Xs, rhat_of, numeric(1))
    M_es  <- vapply(Xs, ess_of,  numeric(1))
    M_mu  <- vapply(Xs, mean,    numeric(1))
    M_tr  <- if(is.null(sim)) NULL else sim$M0[lin]
    M_lab <- sprintf("M, %d sampled entries (i,j)", length(lin))
  }
  
  #--- a, phi over i and b over j -----------------------------
  vec_stat <- function(nm){
    m  <- ncol(fits[[1]]$draws[[nm]])
    Xs <- lapply(seq_len(m), function(i) chain_mat(fits, function(f) f$draws[[nm]][, i]))
    list(rhat = vapply(Xs, rhat_of, numeric(1)),
         ess  = vapply(Xs, ess_of,  numeric(1)),
         mean = vapply(Xs, mean,    numeric(1)))
  }
  A <- vec_stat("a"); B <- vec_stat("b"); P <- vec_stat("phi")
  
  blocks <- list(
    list(lab = M_lab,                                   rh = M_rh, es = M_es, mu = M_mu, tr = M_tr),
    list(lab = sprintf("a, all %d genes (i)", n),        rh = A$rhat, es = A$ess, mu = A$mean,
         tr = if(is.null(sim)) NULL else sim$a0),
    list(lab = sprintf("phi, all %d genes (i)", n),      rh = P$rhat, es = P$ess, mu = P$mean,
         tr = if(is.null(sim)) NULL else sim$phi0),
    list(lab = sprintf("b, all %d cells (j)", p),        rh = B$rhat, es = B$ess, mu = B$mean,
         tr = if(is.null(sim)) NULL else sim$b0)
  )
  
  op <- par(mfrow = c(4, 3), mar = c(3.2, 3, 3, 1), mgp = c(1.8, 0.5, 0)); on.exit(par(op))
  for(bl in blocks){
    hist_panel(bl$rh, paste(bl$lab, "\nR-hat"), ref = c(1.01, 1.05), xlab = "R-hat")
    hist_panel(bl$es, paste(bl$lab, "\nESS"),   ref = 100, ref_col = "red",
               xlab = "ESS", log_x = TRUE)
    if(is.null(bl$mu)) plot.new()
    else hist_overlay(bl$mu, bl$tr, paste(bl$lab, "\nposterior mean"))
  }
  invisible(NULL)
}

# ------------------------------------------------------------
# Write the blocks to PDFs, one file each
# ------------------------------------------------------------
save_chain_diagnostics <- function(fits, rh = NULL, mm = NULL, sim = NULL,
                                   dir = ".", tag = "", width = 8, height = 10,
                                   n_M = 20, n_vec = 20, n_scan = 2000,
                                   blocks = c("scalar", "d", "M", "vector", "hist")){
  if(!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  pre <- if(nzchar(tag)) paste0(tag, "_") else ""
  written <- character(0)
  wrap <- function(nm, expr, w = width, h = height){
    f <- file.path(dir, sprintf("%schain_%s.pdf", pre, nm))
    pdf(f, width = w, height = h); on.exit(dev.off(), add = TRUE)
    force(expr); written <<- c(written, f)
  }
  
  if("scalar" %in% blocks) wrap("scalar", plot_chains_scalar(fits, sim))
  if("d"      %in% blocks) wrap("d",      plot_chains_d(fits, sim))
  if("M"      %in% blocks) wrap("M",      plot_chains_M(fits, sim, n_show = n_M))
  if("vector" %in% blocks)
    for(nm in c("a", "b", "phi"))
      wrap(nm, plot_chains_vector(fits, sim, which = nm, n_show = n_vec))
  if("hist"   %in% blocks)
    wrap("hist", plot_chains_hist(fits, rh, mm, sim, n_scan = n_scan), w = 11, h = 13)
  
  cat(sprintf("wrote %d files to %s\n", length(written), dir))
  invisible(written)
}