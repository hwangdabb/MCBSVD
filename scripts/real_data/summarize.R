# Build mcbsvd_summary.RData from the saved fit and draws in results/real_data/.
# Run from the repository root. Optional argument: diag adds sampler diagnostics.
# Exploratory plots go to results/diagnostics/real_data/; figures.R writes the manuscript figures.
# reproduce.R uses the supplied summary and does not rerun this script.

rm(list = ls())
source("scripts/paths.R")
work_dir <- normalizePath(".", mustWork = TRUE)
main_dir <- PATHS$core
setwd(work_dir)

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(clue); library(plotly) })
source("scripts/real_data/common.R")            # paths, palettes, load_run()
source(file.path(main_dir, "mcbsvd_utils.R"))
source(file.path(main_dir, "mcbsvd_plot.R"))

args    <- commandArgs(trailingOnly = TRUE)
do_diag <- length(args) >= 1 && args[1] == "diag"

chain_dir <- PATHS$real
res_dir   <- PATHS$real
fig_dir   <- PATHS$diag_real
plot_dir  <- file.path(PATHS$diag_real, "sampler")
log_dir   <- PATHS$log_real
for(d in c(fig_dir, plot_dir, log_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

f_in <- file.path(res_dir, "mcbsvd_fit.RData")
if(!file.exists(f_in)) stop("run scripts/real_data/fit.R first")
load(f_in)          # ests, rh, ess_tab, acc_tab, sc_tab, beta_tab, Y, cell_type, K, nchain, mode, ...
# ests[[c]]$chain is the run index; the reported run is REPORTED_RUN (common.R).

con <- file(file.path(log_dir, "summarize.log"), open = "wt"); sink(con, split = TRUE)
line <- function(ch = "-") cat(strrep(ch, 70), "\n")
rule <- function(txt){ line("="); cat(txt, "\n"); line("=") }
fmt  <- function(x, w = 8, d = 2) paste(sprintf(sprintf("%%%d.%df", w, d), x), collapse = "")

n <- nrow(Y); p <- ncol(Y)
rule(sprintf("summarize.R [%s] | %s", mode, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("%d chains, K = %d, %d draws each | %d genes x %d cells\n",
            nchain, K, nsamp, n, p))

# ============================================================
# Part 1. Rank across chains
# ============================================================
rule("Part 1. Rank")

sel_mat  <- t(vapply(ests, `[[`, numeric(K), "sel"))       # before alignment
Khat_ch  <- vapply(ests, `[[`, numeric(1), "K_hat")
lp_max   <- vapply(ests, function(e) max(e$logpost),  numeric(1))
lp_mean  <- vapply(ests, function(e) mean(e$logpost), numeric(1))

# sum_k Z_k is invariant to any relabelling of the slots, so it is the one
# summary of the rank that can be compared across chains without aligning
# anything first.
Ksum <- lapply(ests, function(e) rowSums(e$Z))
Ktab <- t(vapply(Ksum, function(x) tabulate(factor(x, levels = 0:K), nbins = K + 1), numeric(K + 1)))
colnames(Ktab) <- 0:K; rownames(Ktab) <- paste("chain", seq_len(nchain))

cat("K_hat by chain (sum of Z_k > 0.5):", paste(Khat_ch, collapse = ", "), "\n")
cat(sprintf("agreement: %s\n\n",
            if(length(unique(Khat_ch)) == 1) sprintf("all chains give K_hat = %d", Khat_ch[1])
            else sprintf("chains disagree, %d distinct values", length(unique(Khat_ch)))))

cat("posterior of sum_k Z_k, counts by chain\n"); print(Ktab)
cat(sprintf("\nposterior mean of sum_k Z_k: %s\n",
            paste(sprintf("%.2f", vapply(Ksum, mean, numeric(1))), collapse = "  ")))
cat(sprintf("posterior mode              : %s\n",
            paste(vapply(Ksum, function(x) as.integer(names(which.max(table(x)))), numeric(1)),
                  collapse = "  ")))

cat("\nselection probability, by chain (slots as each chain ordered them)\n")
for(c in seq_len(nchain)) cat(sprintf("  chain %d  %s\n", c, fmt(sel_mat[c, ], 8, 3)))

cat("\nlog posterior: max / mean by chain\n")
for(c in seq_len(nchain))
  cat(sprintf("  chain %d  max %.1f  mean %.1f\n", c, lp_max[c], lp_mean[c]))

if(all(Khat_ch == K))
  cat("\nWARNING: every chain selects all K dimensions. The truncation level is\n",
      "         binding; refit with a larger K before reading anything off the rank.\n")

# ============================================================
# Part 2. Alignment onto the reference chain
# ============================================================
rule("Part 2. Alignment")

ref_ch <- which(vapply(ests, `[[`, numeric(1), "chain") == REPORTED_RUN)
stopifnot(length(ref_ch) == 1L)
lp_sd  <- vapply(ests, function(e) sd(e$logpost), numeric(1))
cat(sprintf("reference chain: %d, the reported run (mean log posterior %.1f)\n", ref_ch, lp_mean[ref_ch]))
cat(sprintf("  by max log posterior the choice would be chain %d\n", which.max(lp_max)))
cat(sprintf("  chains span %.0f in mean log posterior, against a within-chain SD of %.0f to %.0f\n\n",
            diff(range(lp_mean)), min(lp_sd), max(lp_sd)))

# Signed permutation carrying one chain's point estimates onto the reference,
# matched on U and V together as in Supplementary Material, Alignment of Posterior Draws. post_process ordered the
# slots within each chain; this is what makes two chains comparable.
match_to_ref <- function(e, refU, refV){
  C    <- abs(crossprod(refU, e$U_hat) + crossprod(refV, e$V_hat))
  perm <- as.integer(solve_LSAP(C, maximum = TRUE))
  sgn  <- sign(diag(crossprod(refU, e$U_hat[, perm, drop = FALSE]) +
                      crossprod(refV, e$V_hat[, perm, drop = FALSE])))
  sgn[sgn == 0] <- 1
  list(perm = perm, sgn = sgn)
}

apply_to_hat <- function(e, pm){
  S <- diag(pm$sgn, K, K)
  e$U_hat <- e$U_hat[, pm$perm, drop = FALSE] %*% S
  e$V_hat <- e$V_hat[, pm$perm, drop = FALSE] %*% S
  # A credible interval does not simply scale by the sign: negating swaps the
  # two ends, so the columns with s_k = -1 have their bounds exchanged as well.
  flip <- function(lo, hi){
    lo <- lo[, pm$perm, drop = FALSE]; hi <- hi[, pm$perm, drop = FALSE]
    neg <- pm$sgn < 0
    out_lo <- lo; out_hi <- hi
    out_lo[, neg] <- -hi[, neg, drop = FALSE]
    out_hi[, neg] <- -lo[, neg, drop = FALSE]
    list(lo = out_lo, hi = out_hi)
  }
  fu <- flip(e$U_lo, e$U_hi); e$U_lo <- fu$lo; e$U_hi <- fu$hi
  fv <- flip(e$V_lo, e$V_hi); e$V_lo <- fv$lo; e$V_hi <- fv$hi
  e$d_hat <- e$d_hat[pm$perm]; e$sel <- e$sel[pm$perm]; e$ord <- e$ord[pm$perm]
  e$D <- e$D[, pm$perm, drop = FALSE]; e$Z <- e$Z[, pm$perm, drop = FALSE]
  e
}

refU <- ests[[ref_ch]]$U_hat; refV <- ests[[ref_ch]]$V_hat
perms <- lapply(ests, match_to_ref, refU = refU, refV = refV)
ests  <- lapply(seq_len(nchain), function(c) apply_to_hat(ests[[c]], perms[[c]]))

# negating a column exchanges the two ends of its interval; this catches a
# failure of that step rather than of the sampler
stopifnot(all(vapply(ests, function(e)
  all(e$U_lo <= e$U_hi) && all(e$V_lo <= e$V_hi), logical(1))))

cat("signed permutation onto the reference\n")
for(c in seq_len(nchain))
  cat(sprintf("  chain %d  perm %s  sign %s%s\n", c,
              paste(perms[[c]]$perm, collapse = " "),
              paste(sprintf("%+d", perms[[c]]$sgn), collapse = " "),
              if(all(perms[[c]]$perm == seq_len(K))) "   [identity]" else ""))

sel_al <- t(vapply(ests, `[[`, numeric(K), "sel"))
d_al   <- t(vapply(ests, `[[`, numeric(K), "d_hat"))
sel_pool <- colMeans(sel_al)
K_hat    <- sum(sel_al[ref_ch, ] > 0.5)   # the reported run; equals the pooled value for one chain
sel_dims <- which(sel_al[ref_ch, ] > 0.5); if(!length(sel_dims)) sel_dims <- 1L
pdim <- if(length(sel_dims) >= 2) sel_dims[1:2] else c(sel_dims[1], setdiff(seq_len(K), sel_dims)[1])

cat("\nselection probability after alignment, by chain\n")
for(c in seq_len(nchain))
  cat(sprintf("  chain %d  %s%s\n", c, fmt(sel_al[c, ], 8, 3),
              if(c == ref_ch) "   [reference]" else ""))
cat(sprintf("  pooled   %s\n", fmt(sel_pool, 8, 3)))
cat(sprintf("  post. d  %s\n", fmt(colMeans(d_al))))

# The pooled mean can cross 0.5 on a dimension no single chain selects, so the
# three definitions are reported together rather than one of them alone.
split_dim <- which(apply(sel_al, 2, function(z) any(z > 0.5) && any(z <= 0.5)))
if(length(split_dim))
  cat(sprintf("  chains disagree on dimension(s) %s\n", paste(split_dim, collapse = " ")))
K_hat_maj  <- sum(colMeans(sel_al > 0.5) > 0.5)
K_hat_mode <- as.integer(names(which.max(table(unlist(Ksum)))))
cat(sprintf("\nK_hat %d | pooled over chains %d | majority of chains %d | posterior mode of sum_k Z_k %d\n",
            K_hat, sum(sel_pool > 0.5), K_hat_maj, K_hat_mode))
cat(sprintf("dimensions carried forward: %s\n", paste(sel_dims, collapse = " ")))

# How far the chains agree on the factors themselves. solve_LSAP returns the
# best available matching, so the unselected dimensions are the reference
# point: agreement there is what the matching achieves on noise.
agree <- do.call(rbind, lapply(seq_len(nchain), function(c)
  data.frame(chain = c, dim = seq_len(K),
             U = abs(colSums(ests[[c]]$U_hat * refU)),
             V = abs(colSums(ests[[c]]$V_hat * refV)),
             selected = seq_len(K) %in% sel_dims)))

cat("\nagreement with the reference, absolute inner product of point estimates\n")
cat(sprintf("  %-11s %s\n", "dim",      paste(sprintf("%7d", seq_len(K)), collapse = "")))
cat(sprintf("  %-11s %s\n", "selected", paste(sprintf("%7s", ifelse(seq_len(K) %in% sel_dims, "yes", "no")), collapse = "")))
for(c in setdiff(seq_len(nchain), ref_ch)){
  a <- agree[agree$chain == c, ]
  cat(sprintf("  chain %d   U %s\n", c, fmt(a$U, 7, 3)))
  cat(sprintf("            V %s\n",     fmt(a$V, 7, 3)))
}
oth <- agree$chain != ref_ch
if(nchain > 1L){
cat(sprintf("\n  selected     U median %.3f, min %.3f | V median %.3f, min %.3f\n",
            median(agree$U[oth & agree$selected]), min(agree$U[oth & agree$selected]),
            median(agree$V[oth & agree$selected]), min(agree$V[oth & agree$selected])))
if(any(!agree$selected))
  cat(sprintf("  unselected   U median %.3f            | V median %.3f\n",
              median(agree$U[oth & !agree$selected]), median(agree$V[oth & !agree$selected])))

}

# The estimates the paper reports come from the reference chain. Averaging
# point estimates over chains is only defensible once they agree, so the
# pooled version is computed for comparison rather than used by default.
Uh <- ests[[ref_ch]]$U_hat; Vh <- ests[[ref_ch]]$V_hat; d_hat <- ests[[ref_ch]]$d_hat

# ------------------------------------------------------------
# Reported coordinates. M = U D V' says nothing about which side the scale
# belongs to, so putting all of D on the cells is an arbitrary choice and
# so is putting it on the genes. The symmetric split, M = (U D^1/2)(V
# D^1/2)', is the one convention that treats the two alike, and it is what
# every figure and every downstream script uses. Uh and Vh keep the raw
# semi-orthogonal columns for anything that needs them.
# ------------------------------------------------------------
sq  <- sqrt(pmax(d_hat, 0))
Uhs <- Uh %*% diag(sq, length(sq), length(sq))
Vhs <- Vh %*% diag(sq, length(sq), length(sq))
dimnames(Uhs) <- dimnames(Uh); dimnames(Vhs) <- dimnames(Vh)
Uh_pool <- polar_factor(Reduce(`+`, lapply(ests, `[[`, "U_hat")) / nchain)
Vh_pool <- polar_factor(Reduce(`+`, lapply(ests, `[[`, "V_hat")) / nchain)
cat(sprintf("\nreference against pooled: U %s | V %s\n",
            fmt(abs(colSums(Uh * Uh_pool))[sel_dims], 7, 3),
            fmt(abs(colSums(Vh * Vh_pool))[sel_dims], 7, 3)))

# ============================================================
# Part 3. Figures
# ============================================================
rule("Part 3. Figures")

thm <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.key.size = unit(0.4, "cm"))
ct_pal <- celltype_pal(cell_type)
gene_lab <- if(!is.null(gene_names)) gene_names else paste0("g", seq_len(n))

# --- marker gene -----------------------------------------------------------
# Read the marker list saved by preprocess.R, which combines PanglaoDB and
# the two Baron et al. (2016) stellate lists and removes markers shared by types.
# The figures and Table S6 use this same list.
mi <- new.env()
load(file.path(PATHS$data, "realdata_input.RData"), envir = mi)
mk <- mi$meta$mk
if(is.null(mk)) stop("data/realdata_input.RData carries no meta$mk; rerun scripts/real_data/preprocess.R")
rm(mi)

# The chains were fitted on the Y saved beside that list, so the two should
# already agree. Intersecting rather than assuming it catches a marker list
# rebuilt on a different gene set.
gone <- setdiff(mk$gene, gene_lab)
if(length(gone))
  cat(sprintf("\nWARNING: %d marker(s) absent from the fitted genes, dropped: %s\n",
              length(gone), paste(gone, collapse = " ")))
mk <- mk[mk$gene %in% gene_lab, , drop = FALSE]
mk$ct <- factor(as.character(mk$ct), levels = levels(cell_type))
rownames(mk) <- NULL

cat(sprintf("\nmarker genes, from 02: %d among the %d fitted genes | %s\n", nrow(mk), n,
            paste(sprintf("%s %d", names(table(mk$source)), table(mk$source)), collapse = ", ")))
for(ct in levels(cell_type))
  cat(sprintf("  %-19s %2d  %s\n", ct, sum(mk$ct == ct),
              paste(mk$gene[mk$ct == ct], collapse = " ")))

# --- rank ------------------------------------------------------------------
sel_df <- data.frame(dim = rep(seq_len(K), nchain), sel = as.vector(t(sel_al)),
                     chain = rep(sprintf("chain %d", seq_len(nchain)), each = K))
p_sel <- ggplot(sel_df, aes(factor(dim), sel, colour = chain, fill = chain)) +
  geom_point(size = 2, shape = 21, position = position_dodge(width = 0.6)) +
  geom_hline(yintercept = 0.5, linetype = 3) + ylim(0, 1) +
  labs(title = "Selection probability", x = "dimension", y = expression(bar(Z)[k])) + thm

d_df <- data.frame(dim = rep(seq_len(K), nchain), d = as.vector(t(d_al)),
                   chain = rep(sprintf("chain %d", seq_len(nchain)), each = K))
p_d <- ggplot(d_df, aes(factor(dim), d, colour = chain, fill = chain)) +
  geom_point(size = 2, shape = 21, position = position_dodge(width = 0.6)) +
  labs(title = "Posterior mean of the singular values", x = "dimension", y = expression(hat(d)[k])) + thm

Kdf <- do.call(rbind, lapply(seq_len(nchain), function(c) data.frame(K = Ksum[[c]], chain = sprintf("chain %d", c))))
p_K <- ggplot(Kdf, aes(factor(K), colour = chain, fill = chain)) + geom_bar(position = "dodge") +
  labs(title = expression(paste("Posterior of ", sum(Z[k]))), x = NULL, y = "draws") + thm

p_rank <- (p_sel + theme(legend.position = "none")) | (p_d   + theme(legend.position = "none")) | p_K
ggsave(file.path(fig_dir, "fig_rank.png"), p_rank, width = 15, height = 4.4, dpi = 300)

# --- cells and genes by chain, one file -------------------------------------
# The two panels share one scale, so a marker gene and the cells of its type
# are given the same colour and the legend is drawn once.
emb_df <- do.call(rbind, lapply(seq_len(nchain), function(c)
  data.frame(x = ests[[c]]$V_hat[, pdim[1]], y = ests[[c]]$V_hat[, pdim[2]],
             type = cell_type,
             chain = sprintf("chain %d%s", c, if(c == ref_ch) " (ref)" else ""))))

gene_df <- do.call(rbind, lapply(seq_len(nchain), function(c)
  data.frame(gene = gene_lab,
             x = ests[[c]]$U_hat[, pdim[1]], y = ests[[c]]$U_hat[, pdim[2]],
             chain = sprintf("chain %d%s", c, if(c == ref_ch) " (ref)" else ""),
             stringsAsFactors = FALSE)))
gene_df$type <- mk$ct[match(gene_df$gene, mk$gene)]

p_emb_ch <- ggplot(emb_df, aes(x, y, colour = type)) +
  geom_point(size = 0.5, alpha = 0.7) +
  facet_wrap(~ chain, nrow = 1) +
  scale_colour_manual(values = ct_pal, name = NULL, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = "cells",
       x = bquote(hat(v)[.(pdim[1])]), y = bquote(hat(v)[.(pdim[2])])) + thm + theme(legend.position = "none")

p_gene_ch <- ggplot(mapping = aes(x, y)) +
  geom_point(data = subset(gene_df, is.na(type)), size = 0.4, alpha = 0.4, colour = "grey75") +
  geom_point(data = subset(gene_df, !is.na(type)), aes(colour = type), size = 1.2) +
  facet_wrap(~ chain, nrow = 1) +
  scale_colour_manual(values = ct_pal, name = NULL, drop = FALSE, na.translate = FALSE) +
  labs(title = "genes",
       x = bquote(hat(u)[.(pdim[1])]), y = bquote(hat(u)[.(pdim[2])])) + thm

ggsave(file.path(fig_dir, "fig_by_chain.png"),
       (p_emb_ch / p_gene_ch) + plot_layout(guides = "collect") +
         plot_annotation(theme = theme(plot.title = element_text(size = 12, face = "bold"))),
       width = 3.2 * nchain + 2.2, height = 7.4, dpi = 300, limitsize = FALSE)

# --- the reference chain, the estimate the paper reports --------------------
# dim is made a factor with the dimensions in their own order; pasted as a
# character it sorts lexicographically and puts dimension 10 next to 1.
Vlong <- do.call(rbind, lapply(sel_dims, function(k) data.frame(value = Vhs[, k], dim = k, cell_type = cell_type)))
Vlong$dim <- factor(paste("dimension", Vlong$dim), levels = paste("dimension", sel_dims))

# two columns read well for a handful of dimensions; at K_hat in the forties
# they stack past ggsave's 50-inch limit, so the grid widens with K_hat
vio_nc <- if(length(sel_dims) > 8) 5 else 2
p_vio <- ggplot(Vlong, aes(cell_type, value, fill = cell_type)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.size = 0.25, fill = "white", alpha = 0.8) +
  scale_fill_manual(values = ct_pal, guide = "none") +
  facet_wrap(~ dim, ncol = vio_nc, scales = "free_y") +
  labs(x = NULL, y = expression(hat(v)[jk] * sqrt(hat(d)[k]))) + thm +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7))
ggsave(file.path(fig_dir, "fig_V_violin.png"), p_vio,
       width = 5.5 * vio_nc, height = 2.6 * ceiling(length(sel_dims) / vio_nc) + 1,
       dpi = 300, limitsize = FALSE)

# Log the ten genes with the largest absolute loading in each selected dimension.
cat("\ntop genes by absolute loading, reference chain\n")
for(k in sel_dims){
  o <- order(abs(Uhs[, k]), decreasing = TRUE)[1:10]
  cat(sprintf("  dim %d: %s\n", k,
              paste(sprintf("%s(%+.2f)", gene_lab[o], Uhs[o, k]), collapse = " ")))
}

# --- diagnostic projections with pointwise credible intervals --------------
# Show two pairs of dimensions for both cell and gene coordinates.
S_  <- diag(sq, length(sq), length(sq))
Ulo <- ests[[ref_ch]]$U_lo %*% S_; Uhi <- ests[[ref_ch]]$U_hi %*% S_
Vlo <- ests[[ref_ch]]$V_lo %*% S_; Vhi <- ests[[ref_ch]]$V_hi %*% S_

# pairs of dimensions drawn side by side. "disjoint" spends the two panels on
# four dimensions; "shared" keeps the leading dimension on both x axes, which
# reads better when d_1 dominates.
pair_mode <- "disjoint"
pick_pairs <- function(dims, mode){
  if(length(dims) < 3) return(list(dims[1:2]))
  if(mode == "shared") list(dims[c(1, 2)], dims[c(1, 3)])
  else if(length(dims) >= 4) list(dims[c(1, 2)], dims[c(3, 4)])
  else list(dims[c(1, 2)], dims[c(1, 3)])
}
prs <- pick_pairs(sel_dims, pair_mode)
cat(sprintf("\nmain figures show dimensions %s\n",
            paste(vapply(prs, function(q) sprintf("(%d, %d)", q[1], q[2]), character(1)), collapse = " and ")))

# uncertainty of a cell, over the plane it is drawn in
ci_w    <- sqrt(rowSums((Vhi[, sel_dims, drop = FALSE] - Vlo[, sel_dims, drop = FALSE])^2))

# ---------------------------------------------------------------------------
# Diagnostic projections: cells
# ---------------------------------------------------------------------------
set.seed(42)

cell_panel <- function(k12){
  d <- data.frame(x = Vhs[, k12[1]], y = Vhs[, k12[2]],
                  xlo = Vlo[, k12[1]], xhi = Vhi[, k12[1]],
                  ylo = Vlo[, k12[2]], yhi = Vhi[, k12[2]], ct = cell_type)
  ggplot(d, aes(x, y, colour = ct)) +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0, alpha = 0.25, linewidth = 0.3) +
    geom_errorbar(aes(xmin = xlo, xmax = xhi), width = 0, alpha = 0.25, linewidth = 0.3,
                  orientation = "y") +
    geom_point(size = 1.0, alpha = 0.85) +
    scale_colour_manual(values = ct_pal, name = "cell type", drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
    labs(x = bquote(hat(v)[.(k12[1])] * sqrt(hat(d))),
         y = bquote(hat(v)[.(k12[2])] * sqrt(hat(d)))) + thm
}

# Posterior uncertainty against how much data a type carries. A method that
# returns a point estimate has nothing to put on this panel.
pA3 <- ggplot(data.frame(lib = colSums(Y), w = ci_w, ct = cell_type),
              aes(lib, w, colour = ct)) +
  geom_point(size = 0.6, alpha = 0.5) +
  scale_colour_manual(values = ct_pal, guide = "none", drop = FALSE) +
  scale_x_log10() +
  labs(x = "library size (log scale)", y = "width of the 95% interval") + thm

ggsave(file.path(fig_dir, "fig_cell_embedding.png"),
       (cell_panel(prs[[1]]) | cell_panel(prs[[length(prs)]]) | pA3) +
         plot_layout(guides = "collect", widths = c(1, 1, 0.9)),
       width = 15, height = 4.8, dpi = 300)

# ---------------------------------------------------------------------------
# Diagnostic cell projections over up to ten selected dimensions.
# Use consecutive pairs, with one panel per pair and a shared legend.
# ---------------------------------------------------------------------------
pair_seq <- split(sel_dims[seq_len(min(10, length(sel_dims)))],
                  ceiling(seq_len(min(10, length(sel_dims))) / 2))
pair_seq <- Filter(function(q) length(q) == 2, pair_seq)   # drop a trailing odd one

if(length(pair_seq)){
  cat(sprintf("\ncell embedding grid: %s\n",
              paste(vapply(pair_seq, function(q) sprintf("(%d, %d)", q[1], q[2]), character(1)),
                    collapse = " ")))
  
  p_grid <- Reduce(`|`, lapply(pair_seq, cell_panel)) +
    plot_layout(guides = "collect", nrow = 1)
  
  ggsave(file.path(fig_dir, "fig_cell_embedding_grid.png"), p_grid,
         width = 3.4 * length(pair_seq) + 1.4, height = 4.2, dpi = 300, limitsize = FALSE)
}

cat("\nwidth of the 95% interval for a cell, by type\n")
print(round(rbind(cells = as.integer(table(cell_type)),
                  median_width = as.numeric(tapply(ci_w, cell_type, median))), 3))
cat(sprintf("correlation of the interval width with log library size: %.3f\n", cor(log(colSums(Y)), ci_w)))

# ---------------------------------------------------------------------------
# Diagnostic projections: genes and known markers
# ---------------------------------------------------------------------------
gene_panel <- function(k12){
  d <- data.frame(gene = gene_lab, x = Uhs[, k12[1]], y = Uhs[, k12[2]],
                  xlo = Ulo[, k12[1]], xhi = Uhi[, k12[1]],
                  ylo = Ulo[, k12[2]], yhi = Uhi[, k12[2]], stringsAsFactors = FALSE)
  dm <- merge(d, mk, by = "gene")
  ggplot() +
    geom_point(data = d[!(d$gene %in% mk$gene), ], aes(x, y),
               colour = "grey78", size = 0.5, alpha = 0.5) +
    geom_errorbar(data = dm, aes(x = x, ymin = ylo, ymax = yhi, colour = ct),
                  width = 0, alpha = 0.4, linewidth = 0.35) +
    geom_errorbar(data = dm, aes(y = y, xmin = xlo, xmax = xhi, colour = ct),
                  width = 0, alpha = 0.4, linewidth = 0.35, orientation = "y") +
    geom_point(data = dm, aes(x, y, colour = ct), size = 1) +
    ggrepel::geom_text_repel(data = dm, aes(x, y, label = gene, colour = ct),
                             size = 2.4, max.overlaps = 40, segment.size = 0.22,
                             show.legend = FALSE, force = 1.8) +
    scale_colour_manual(values = ct_pal, name = "marker for", drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 1.2, alpha = 0.8))) +
    labs(x = bquote(hat(u)[.(k12[1])] * sqrt(hat(d))),
         y = bquote(hat(u)[.(k12[2])] * sqrt(hat(d)))) + thm
}

# width of a gene's interval, against how often the gene is observed
gci  <- sqrt(rowSums((Uhi[, sel_dims, drop = FALSE] - Ulo[, sel_dims, drop = FALSE])^2))
gdf2 <- data.frame(zero = rowMeans(Y == 0), w = gci, marker = mk$ct[match(gene_lab, mk$gene)])
pB3 <- ggplot(gdf2, aes(zero, w)) +
  geom_point(data = subset(gdf2, is.na(marker)), size = 0.5, alpha = 0.4, colour = "grey75") +
  geom_point(data = subset(gdf2, !is.na(marker)), aes(colour = marker), size = 1) +
  scale_colour_manual(values = ct_pal, guide = "none", drop = FALSE) +
  labs(x = "zero proportion of the gene", y = "width of the 95% interval") + thm

ggsave(file.path(fig_dir, "fig_gene_embedding.png"), (gene_panel(prs[[1]]) | gene_panel(prs[[length(prs)]]) | pB3) +
         plot_layout(guides = "collect", widths = c(1, 1, 0.9)),
       width = 15, height = 4.8, dpi = 300)

# ---------------------------------------------------------------------------
# Marker loadings over every selected dimension, as its own figure: the two
# planes above show four dimensions at most, and K_hat need not be four.
# ---------------------------------------------------------------------------
mk_ord <- mk$gene[order(mk$ct)]
heat <- do.call(rbind, lapply(sel_dims, function(k)
  data.frame(gene = factor(mk_ord, levels = rev(mk_ord)),
             dim = factor(sprintf("%d", k), levels = sprintf("%d", sel_dims)),
             loading = Uhs[match(mk_ord, gene_lab), k])))
# a single large cell would leave the rest of the panel white
lim <- unname(quantile(abs(heat$loading), 0.98))

pH1 <- ggplot(data.frame(gene = factor(mk_ord, levels = rev(mk_ord)),
                         ct = mk$ct[match(mk_ord, mk$gene)]),
              aes(1, gene, fill = ct)) +
  geom_tile() + scale_fill_manual(values = ct_pal, guide = "none", drop = FALSE) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) + theme_void(base_size = 9)
pH2 <- ggplot(heat, aes(dim, gene, fill = loading)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_gradientn(colours = c("#2166AC", "#92C5DE", "white", "#F4A582", "#D6604D"),
                       limits = c(-lim, lim), oob = scales::squish, name = "loading",
                       guide = guide_colorbar(barwidth = 0.55, barheight = 6)) +
  labs(x = "dimension", y = NULL) + thm +
  theme(axis.text.y = element_text(size = 7), panel.grid = element_blank())

ggsave(file.path(fig_dir, "fig_marker_heatmap.png"), pH1 + pH2 + plot_layout(widths = c(0.05, 1)),
       width = max(5, 0.4 * length(sel_dims) + 3.5), height = max(5, 0.16 * nrow(mk) + 1.5), dpi = 300)

# ---------------------------------------------------------------------------
# fig_biplot   cells and genes on one set of axes. With the symmetric scaling
#   M_ij = <u_i sqrt(d), v_j sqrt(d)> exactly, so a marker for type T, which
#   has M_ij > 0 on the cells of type T, has to point along them. The
#   alignment is forced by the model; the figure is a check that the axes are
#   interpretable, not evidence that this method beats another. Read angles
#   and distance from the origin, not distance between points.
#
#   The two panels share axes so a gene and a cell can be compared by
#   position. Overlaying them in one panel hides both clouds, and a single
#   gene far from the origin sets the scale for everything else, so genes
#   whose radius is far outside the bulk are left out and named. Which genes
#   those are is a property of the fit, so it is decided here rather than
#   hardcoded.
# ---------------------------------------------------------------------------
Um <- Uhs; rownames(Um) <- gene_lab

rad_g <- sqrt(rowSums(Um[, pdim, drop = FALSE]^2))
rad_c <- sqrt(rowSums(Vhs[, pdim, drop = FALSE]^2))
fac   <- unname(quantile(rad_c, 0.99) / quantile(rad_g, 0.99))
off   <- names(which(rad_g * fac > 2 * max(rad_c)))
keep2 <- setdiff(gene_lab, off)
cat(sprintf("\nbiplot: genes scaled by %.2f | %d off frame (radius over twice the largest cell): %s\n",
            fac, length(off), if(length(off)) paste(off, collapse = ", ") else "none"))

dg <- data.frame(gene = keep2, x = Um[keep2, pdim[1]] * fac, y = Um[keep2, pdim[2]] * fac,
                 stringsAsFactors = FALSE)
dm <- merge(dg, mk, by = "gene")
dv <- data.frame(x = Vhs[, pdim[1]], y = Vhs[, pdim[2]], type = cell_type)
dv <- dv[order(table(cell_type)[as.character(dv$type)], decreasing = TRUE), ]

xl <- range(c(dv$x, dg$x)); yl <- range(c(dv$y, dg$y))
ax <- list(coord_cartesian(xlim = xl, ylim = yl),
           geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3),
           geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3))

bp1 <- ggplot(dv, aes(x, y, colour = type)) + ax +
  geom_point(size = 0.85, alpha = 0.75) +
  scale_colour_manual(values = ct_pal, name = "cell type /\nmarker for", drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
  labs(x = bquote(hat(v)[.(pdim[1])] * sqrt(hat(d)[.(pdim[1])])),
       y = bquote(hat(v)[.(pdim[2])] * sqrt(hat(d)[.(pdim[2])]))) + thm

bp2 <- ggplot() + ax +
  geom_point(data = dg, aes(x, y), size = 0.8, colour = "grey72", shape = 16) +
  geom_segment(data = dm, aes(x = 0, y = 0, xend = x, yend = y, colour = ct),
               linewidth = 0.3, alpha = 0.9, show.legend = FALSE,
               arrow = arrow(length = unit(5, "pt"), type = "closed")) +
  geom_point(data = dm, aes(x, y, colour = ct), shape = 16, size = 1.2, show.legend = FALSE) +
  ggrepel::geom_text_repel(data = dm, aes(x, y, label = gene, colour = ct),
                           size = 2.3, max.overlaps = 40, segment.size = 0.2, show.legend = FALSE) +
  scale_colour_manual(values = ct_pal, drop = FALSE) +
  labs(x = bquote(hat(u)[.(pdim[1])] * sqrt(hat(d)[.(pdim[1])])), y = NULL) + thm

bp <- (bp1 | bp2) + plot_layout(guides = "collect")

ggsave(file.path(fig_dir, "fig_cell_gene_biplot.png"), bp, width = 13.5, height = 6.2, dpi = 300)

# ---------------------------------------------------------------------------
# The dropout component. The data are UMI counts, where the need for zero
# inflation has been contested (Svensson, 2020), so what matters is not that
# the component exists but how much of the zero mass it takes and what it
# responds to.
# ---------------------------------------------------------------------------
Wp <- ests[[ref_ch]]$W_prob
zi <- Y == 0
q  <- Wp[zi]

cat("\ndropout component, reference chain\n")
cat(sprintf("  observed zeros %s | mean Pr(w = 1 | y = 0) %.3f | median %.3f\n",
            format(sum(zi), big.mark = ","), mean(q), median(q)))
cat(sprintf("  share of zeros with probability above 0.5: %.4f | above 0.9: %.5f\n",
            mean(q > 0.5), mean(q > 0.9)))
cat(sprintf("  expected structural zeros %s, %.1f%% of all entries\n",
            format(round(sum(q)), big.mark = ","), 100 * sum(q) / length(Y)))

# (1) how the zero mass splits. A zero is either one the negative binomial
#     component produces on its own or one the dropout component claims; the
#     posterior mean of q_ij splits the observed zeros between the two.
p_w <- ggplot(data.frame(q = q), aes(q)) +
  geom_histogram(bins = 60, fill = "grey70", colour = "white") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = expression(paste("Pr(", w[ij] == 1, " | ", y[ij] == 0, ", ", bold(Y), ")")),
       y = "observed zeros") + thm

# the two covariates, one panel each, aggregated over the axis, they do not index
g_df <- data.frame(x = x_row, q = rowSums(Wp * zi) / pmax(rowSums(zi), 1), zero = rowMeans(zi))
c_df <- data.frame(x = x_col, q = colSums(Wp * zi) / pmax(colSums(zi), 1), zero = colMeans(zi), type = cell_type)

p_gr <- ggplot(g_df, aes(x, q, colour = zero)) +
  geom_point(size = 0.8, alpha = 0.8) +
  scale_colour_viridis_c(name = "zero\nproportion") +
  labs(x = expression(x[i]^r), y = "mean dropout probability, by gene") + thm
p_cl <- ggplot(c_df, aes(x, q, colour = type)) +
  geom_point(size = 0.8, alpha = 0.8) +
  scale_colour_manual(values = ct_pal, guide = "none", drop = FALSE) +
  labs(x = expression(x[j]^c), y = "mean dropout probability, by cell") + thm

ggsave(file.path(fig_dir, "fig_dropout.png"), (p_w | p_cl | p_gr), width = 15, height = 4.8, dpi = 300)

cat(sprintf("  correlation of the gene-level mean with x^r %.3f | cell-level with x^c %.3f\n",
            cor(g_df$x, g_df$q), cor(c_df$x, c_df$q)))
Mh  <- ests[[ref_ch]]$M_hat
eta <- sweep(sweep(Mh, 1, ests[[ref_ch]]$a_mean, "+"), 2, ests[[ref_ch]]$b_mean, "+")
set.seed(7)
cat(sprintf("  fitted log mu at the zeros: median %.2f, 99.9th %.2f, max %.2f\n",
            median(eta[zi]), quantile(eta[zi], 0.999), max(eta[zi])))
cat("\n  mean dropout probability by cell type\n")
print(round(tapply(c_df$q, cell_type, mean), 4))

# --- the convergence figure -------------------------------------------------
# Inspect signal-entry R-hat and log-posterior traces when multiple runs are supplied.
# Signal entries can be compared without aligning factor columns.
if(nchain > 1L){
rM   <- as.numeric(rh$rhat$M); rM <- rM[is.finite(rM)]
frac <- vapply(c(1.01, 1.05, 1.1), function(t) mean(rM < t), numeric(1))
p_rhat <- ggplot(data.frame(r = rM), aes(r)) +
  geom_histogram(bins = 120, fill = "grey72", colour = NA) +
  geom_vline(xintercept = c(1.01, 1.05, 1.1), linetype = 2) +
  scale_x_continuous(limits = c(1, quantile(rM, 0.999))) +
  labs(x = expression(hat(R)), y = NULL) + thm

cat(sprintf("\nR-hat over the entries of M: median %.3f, max %.3f | below 1.01 %.3f, 1.05 %.3f, 1.10 %.3f\n",
            median(rM), max(rM), frac[1], frac[2], frac[3]))

lp  <- vapply(ests, function(e) e$logpost, numeric(length(ests[[1]]$logpost)))
lpd <- data.frame(it = rep(seq_len(nrow(lp)), ncol(lp)), lp = as.vector(lp), chain = factor(rep(seq_len(ncol(lp)), each = nrow(lp))))
pal_ch <- setNames(chain_cols(ncol(lp)), levels(lpd$chain))

p_lp <- ggplot(lpd, aes(it, lp, colour = chain)) +
  geom_line(linewidth = 0.25, alpha = 0.85) +
  scale_colour_manual(values = pal_ch, name = "chain") +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.2))) +
  labs(x = "draw", y = NULL) + thm

p_den <- ggplot(lpd, aes(lp, colour = chain)) +
  geom_density(linewidth = 0.5) +
  scale_colour_manual(values = pal_ch, name = "chain") +
  labs(x = "log posterior", y = NULL) + thm + theme(legend.position = "none")
 
ggsave(file.path(fig_dir, "fig_convergence.png"), (p_rhat | p_lp | p_den) + plot_layout(guides = "collect", widths = c(1, 1.2, 1)), 
       width = 15, height = 4.8, dpi = 300)
}

# --- sampler diagnostics, if asked for -------------------------------------
# The overlay plots already draw every chain on one panel, so the per-chain
# PDFs of save_diagnostics add nothing here and are skipped. Only the fitted
# objects are loaded; pp is not needed, and mm only for the reference chain.
if(do_diag){
  cat("\nwriting sampler diagnostics; loading the draws\n")
  fits <- lapply(ests, function(es){
    e <- new.env(); load(run_file(es$chain), envir = e); e$fit })
  mm_ref <- local({
    e <- new.env(); load(run_file(REPORTED_RUN), envir = e); e$mm })
  
  save_chain_diagnostics(fits, rh, mm_ref, sim = NULL, dir = plot_dir, tag = "all",
                         n_M = 1000, n_vec = 100, nr = 10, nc = 4,
                         width = 14, height = 18)
  rm(fits, mm_ref); gc(verbose = FALSE)
}

pdf(file.path(plot_dir, "chain_beta.pdf"), width = 15, height = 4.8)
op <- par(mfrow = c(1, 3), mar = c(2.5, 2.5, 2, 1), mgp = c(1.5, 0.5, 0))
for(nm in c("beta0", "beta_r", "beta_c"))
  trace_multi(vapply(ests, `[[`, numeric(nsamp), nm), nm)
par(op); dev.off()

# --- optional comparisons across supplied runs -----------------------------
# Row norms of M and maximum absolute U loadings are invariant to signed
# permutations. Cross-run comparisons are uninformative with a single run.
rn_ch <- vapply(ests, function(e) sqrt(rowSums(e$M_hat^2)), numeric(n))
um_ch <- vapply(ests, function(e) apply(abs(e$U_hat), 1, max), numeric(n))
rownames(rn_ch) <- rownames(um_ch) <- gene_lab
spread <- apply(rn_ch, 1, function(z) diff(range(z)) / mean(z))
top_sp <- names(sort(spread, decreasing = TRUE))[1:10]

cat("\ngenes the chains disagree on most, by the row norm of M\n")
cat(sprintf("%-10s %s  spread   zero\n", "gene",
            paste(sprintf("%8s", paste0("ch", seq_len(nchain))), collapse = "")))
for(gg in top_sp)
  cat(sprintf("%-10s %s %6.0f%% %6.3f\n", gg, paste(sprintf("%8.0f", rn_ch[gg, ]), collapse = ""),
              100 * spread[gg], mean(Y[gg, ] == 0)))
cat(sprintf("median gene %.1f%% | largest |u| anywhere %.3f, against 1/sqrt(n) = %.3f\n",
            100 * median(spread), max(um_ch), 1 / sqrt(n)))

dsp <- data.frame(gene = rep(top_sp, nchain), chain = rep(seq_len(nchain), each = length(top_sp)),
                  val = as.vector(rn_ch[top_sp, ]))
dsp$gene <- factor(dsp$gene, levels = rev(top_sp))
m1 <- ggplot(dsp, aes(factor(chain), gene, fill = val)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f", val)), size = 2.9,
            colour = ifelse(dsp$val > 0.6 * max(dsp$val), "white", "grey15")) +
  scale_fill_viridis_c(option = "rocket", direction = -1, name = " ") +
  labs(x = "chain", y = NULL) + thm

dsp2 <- data.frame(gene = rep(top_sp[1:5], nchain), chain = rep(seq_len(nchain), each = 5),
                   val = as.vector(um_ch[top_sp[1:5], ]))
dsp2$gene <- factor(dsp2$gene, levels = top_sp[1:5])
m2 <- ggplot(dsp2, aes(factor(chain), val, colour = gene, group = gene)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
  scale_colour_brewer(palette = "Dark2", name = NULL) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "chain", y = "max |loading|") + thm +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
        legend.key.height = unit(11, "pt"))
ggsave(file.path(fig_dir, "fig_modes.png"), m1 | m2, width = 13, height = 5.2, dpi = 300)

# --- the posterior version of the marker check ------------------------------
lv     <- levels(cell_type)
cosine <- function(a, B) as.numeric(B %*% a) / (sqrt(sum(a^2)) * sqrt(rowSums(B^2)))
cen    <- t(vapply(lv, function(t) colMeans(Vhs[cell_type == t, , drop = FALSE]),
                   numeric(ncol(Vhs))))

mk$cos_own  <- vapply(seq_len(nrow(mk)), function(i)
  cosine(Um[mk$gene[i], ], cen)[match(mk$ct[i], lv)], numeric(1))
mk$rank_own <- vapply(seq_len(nrow(mk)), function(i)
  rank(-cosine(Um[mk$gene[i], ], cen))[match(mk$ct[i], lv)], numeric(1))
cat(sprintf("\nmarker alignment: own-type cosine mean %+.2f | own type first for %d of %d\n",
            mean(mk$cos_own), sum(mk$rank_own == 1), nrow(mk)))

# The same check inside every draw. Cosines between u and a centroid of v are
# invariant to the signed permutation, so no alignment is needed.
g <- new.env()
load(run_file(REPORTED_RUN), envir = g)
Ud <- g$pp$U; Vd <- g$pp$V; Dd <- g$pp$D
use <- seq(1, dim(Ud)[1], by = 10)
idx <- match(mk$gene, gene_lab); own <- match(mk$ct, lv)
hit <- numeric(nrow(mk))
for(s in use){
  S  <- diag(sqrt(pmax(Dd[s, ], 0)), ncol(Vhs), ncol(Vhs))
  Us <- Ud[s, idx, , drop = FALSE][1, , ] %*% S
  Vs <- Vd[s, , ] %*% S
  ce <- t(vapply(lv, function(t) colMeans(Vs[cell_type == t, , drop = FALSE]),
                 numeric(ncol(Vhs))))
  for(i in seq_len(nrow(mk))) hit[i] <- hit[i] + (which.max(cosine(Us[i, ], ce)) == own[i])
}
mk$p_first <- hit / length(use)
rm(g, Ud, Vd, Dd); gc(verbose = FALSE)
cat(sprintf("  own type first in every one of %d draws for %d of %d markers\n",
            length(use), sum(mk$p_first == 1), nrow(mk)))
write.csv(mk, file.path(res_dir, "marker_alignment.csv"), row.names = FALSE)

# --- the figure -------------------------------------------------------------
# A copy, because turning gene into a factor would break the merges below.
mkal <- mk
mkal$gene <- factor(mkal$gene, levels = mkal$gene[order(mkal$ct, mkal$p_first)])
p_mkal <- ggplot(mkal, aes(p_first, gene, colour = ct)) +
  geom_segment(aes(x = 0, xend = p_first, yend = gene), linewidth = 0.4, alpha = 0.6) +
  geom_point(size = 2) +
  scale_colour_manual(values = ct_pal, name = "marker for", drop = FALSE) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "posterior probability that the annotated type is the closest", y = NULL) + thm +
  theme(axis.text.y = element_text(size = 7))
ggsave(file.path(fig_dir, "fig_marker_alignment.png"), p_mkal,
       width = 7, height = max(4, 0.16 * nrow(mk) + 1.2), dpi = 300)

# cosine of every marker with every type centroid, not just its own
cos_all <- t(vapply(mk$gene, function(g) cosine(Um[g, ], cen), numeric(length(lv))))
colnames(cos_all) <- lv

cdf <- data.frame(
  gene = rep(mk$gene, times = length(lv)),
  own  = rep(as.character(mk$ct), times = length(lv)),
  type = rep(lv, each = nrow(mk)),
  cos  = as.vector(cos_all))
cdf$match <- ifelse(cdf$own == cdf$type, "annotated type", "other types")

p_cos <- ggplot(cdf, aes(match, cos)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_violin(scale = "width", colour = NA, fill = "grey80", alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(data = subset(cdf, match == "annotated type"),
              aes(colour = own), width = 0.12, size = 1.3, alpha = 0.85) +
  scale_colour_manual(values = ct_pal, name = "marker for", drop = FALSE) +
  labs(x = NULL, y = "cosine with the type centroid") + thm 

cat(sprintf("cosine with the annotated type: mean %+.2f | with other types: mean %+.2f\n",
            mean(cdf$cos[cdf$match == "annotated type"]),
            mean(cdf$cos[cdf$match == "other types"])))

ggsave(file.path(fig_dir, "fig_biplot_cos.png"),
       (bp1 | bp2 | (p_cos + theme(legend.position = "none"))) + plot_layout(guides = "collect", widths = c(1, 1, 0.55)),
       width = 15, height = 5.6, dpi = 300)

# ---------------------------------------------------------------------------
# An interactive view of the first three dimensions, for inspection only. The
# file is not part of the paper; a static projection cannot be rotated, and
# whether the types separate in three dimensions is easier to see this way.
# ---------------------------------------------------------------------------
if(requireNamespace("plotly", quietly = TRUE) && length(sel_dims) >= 3){
  k3 <- sel_dims[1:3]
  d3 <- data.frame(x = Vhs[, k3[1]], y = Vhs[, k3[2]], z = Vhs[, k3[3]],
                   type = cell_type, cell = cell_names)
  fig3 <- plotly::plot_ly(d3, x = ~x, y = ~y, z = ~z, color = ~type,
                          colors = ct_pal[levels(cell_type)],
                          text = ~paste(cell, type), hoverinfo = "text",
                          type = "scatter3d", mode = "markers",
                          marker = list(size = 2, opacity = 0.7))
  fig3 <- plotly::layout(fig3, scene = list(
    xaxis = list(title = sprintf("v%d", k3[1])),
    yaxis = list(title = sprintf("v%d", k3[2])),
    zaxis = list(title = sprintf("v%d", k3[3]))))
  # Save HTML with a companion dependency folder, without requiring pandoc.
  # A failure in this optional view does not interrupt the remaining summaries.
  ok <- try(htmlwidgets::saveWidget(fig3, file.path(fig_dir, "cell_embedding_3d.html"),
                                    selfcontained = FALSE), silent = TRUE)
  if(inherits(ok, "try-error"))
    cat(sprintf("\n3d view skipped: %s", conditionMessage(attr(ok, "condition"))))
  else
    cat(sprintf("\nwrote %s (dimensions %s)\n",
                file.path(fig_dir, "cell_embedding_3d.html"),
                paste(k3, collapse = ", ")))
}

# ============================================================
# Part 4. Save
# ============================================================
# Fixed embedding and posterior summaries.
d_ref      <- d_hat                       # singular values of the reference chain
chain_info <- lapply(ests, function(e)    # Sampler cost, excluding the
  list(runtime = e$setting$runtime_sec,   # cost of forming the embedding
       K_hat = e$K_hat, threads = e$setting$n_threads))
V_embed <- Vhs[, sel_dims, drop = FALSE]   # V D^1/2, the reported coordinates
V_ortho <- Vh[,  sel_dims, drop = FALSE]   # the raw semi-orthogonal columns
U_embed <- Uhs[, sel_dims, drop = FALSE]
V_full  <- Vh
U_full  <- Uh
M_hat   <- ests[[ref_ch]]$M_hat
W_prob  <- ests[[ref_ch]]$W_prob

save(Y, cell_type, x_row, x_col, gene_names, cell_names, hvg_genes,
     K, K_hat, K_hat_maj, K_hat_mode, Khat_ch, nchain, nsamp, mode,
     ref_ch, perms, sel_al, d_al, sel_pool, sel_dims, pdim, prs, agree, Ktab, Ksum,
     Uh, Vh, d_hat, Uh_pool, Vh_pool, Ulo, Uhi, Vlo, Vhi, ci_w, mk,
     U_full, V_full, V_embed, V_ortho, U_embed, M_hat, W_prob, d_ref, chain_info,
     lp_max, lp_mean, ess_tab, acc_tab, sc_tab, beta_tab, rh,
     file = file.path(res_dir, "mcbsvd_summary.RData"))

line("=")
cat(sprintf("K_hat = %d | reference chain %d | figures in %s\n", K_hat, ref_ch, fig_dir))
cat(sprintf("saved %s\n", file.path(res_dir, "mcbsvd_summary.RData")))
cat("next: Rscript --vanilla scripts/real_data/figures.R\n")
line("=")
sink(); close(con)
