# Main Figures 3-4, Figure S5, and Table S6 from the reported real-data run.
# Reads the processed input, mcbsvd_summary.RData, and main_*.rds caches.
# Missing caches are recomputed from mcbsvd_run.RData (posterior draws).
# Run from the repository root; outputs go to output/figures/ and output/tables/.

rm(list = ls())
source("scripts/paths.R")
setwd(normalizePath(".", mustWork = TRUE))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("scripts/real_data/common.R")

load(file.path(PATHS$data, "realdata_input.RData"))                     # Y, cell_type, meta
types <- levels(cell_type); K <- length(types); n <- length(cell_type)
type_col <- celltype_pal(cell_type)
mk <- meta$mk[order(match(meta$mk$ct, types)), ]                     # markers, grouped by type
G  <- nrow(mk); own <- match(as.character(mk$ct), types)

# Table S6. Preserve the assembled marker order within each designated type.
marker_rows <- "% Cell type & Count & Marker genes"
for (ct in sort(unique(as.character(mk$ct)))) {
  genes <- mk$gene[as.character(mk$ct) == ct]
  label <- gsub("_", " ", ct)
  substr(label, 1, 1) <- toupper(substr(label, 1, 1))
  marker_rows <- c(marker_rows, sprintf("%s & %d & %s \\\\", label, length(genes), paste(genes, collapse = ", ")))
}
writeLines(marker_rows, file.path(PATHS$tables, "tab_supp_S6_markers.tex"))

ER_UP <- c("HERPUD1", "HSPA5", "DDIT3"); ER_DN <- c("UCN3", "MAFA")   # ER-stress axis of beta cells (Baron Fig. 6)

draws <- NULL                                                         # reported run, read once and only if needed
get_draws <- function(){
  if(is.null(draws)){ e <- new.env(); load(file.path(PATHS$real, "mcbsvd_run.RData"), envir = e); draws <<- e$fit$draws }
  draws
}
cached <- function(name, compute){
  f <- file.path(PATHS$real, paste0(name, ".rds"))
  if(!file.exists(f)) saveRDS(compute(), f)
  readRDS(f)
}

# ============================================================
# Main Figure 3. Marker signal and posterior support
# ============================================================
# type-average signal of each marker, every draw: S x G x K
avg <- cached("main_marker_avg", function(){
  d <- get_draws(); W <- sapply(types, function(t) (cell_type == t) / sum(cell_type == t))   # cells x types
  gi <- match(mk$gene, rownames(Y)); a <- array(NA_real_, c(nrow(d$D), G, K))
  for(s in seq_len(nrow(d$D))) a[s, , ] <- sweep(d$U[s, gi, ], 2, d$D[s, ], "*") %*% crossprod(d$V[s, , ], W)
  a })
S <- dim(avg)[1]

# Delta = own type minus the highest other type
delta <- rival <- matrix(NA, S, G)
for(g in seq_len(G)){
  oth <- avg[, g, -own[g]]; w <- max.col(oth, "first")
  delta[, g] <- avg[, g, own[g]] - oth[cbind(seq_len(S), w)]
  rival[, g] <- seq_len(K)[-own[g]][w]
}
ci  <- apply(delta, 2, quantile, c(0.025, 0.975))
res <- data.frame(gene = mk$gene, p = colMeans(delta > 0), med = apply(delta, 2, median),
                  cat = factor(ifelse(ci[1, ] > 0, "> 0", ifelse(ci[2, ] < 0, "< 0", "≈ 0")), c("> 0", "≈ 0", "< 0")),
                  rival = types[apply(rival, 2, function(r) as.integer(names(which.max(table(r)))))])
cat(sprintf("%d draws | 95%% CI of Delta: ", S)); print(table(res$cat))
avg_mean <- apply(avg, c(2, 3), mean)                                 # G x K posterior means
cat(sprintf("designated type has the highest posterior mean signal: %d of %d markers\n",
            sum(max.col(avg_mean, "first") == own), G))
cat(sprintf("intervals below zero: %d endothelial of %d\n",
            sum(res$cat == "< 0" & mk$ct == "endothelial"), sum(res$cat == "< 0")))
g_ctgf <- which(mk$gene == "CTGF")
cat(sprintf("CTGF: Pr(Delta > 0) %.3f | median %.2f, 95%% interval [%.2f, %.2f] | rival %s\n",
            res$p[g_ctgf], res$med[g_ctgf], ci[1, g_ctgf], ci[2, g_ctgf], res$rival[g_ctgf]))
type_name <- function(x) gsub("_", " ", x)                          # "activated_stellate" -> "activated stellate"
txt <- theme(legend.title = element_text(size = 17), legend.text = element_text(size = 15),
             legend.justification = c(0, 0.5), legend.box.spacing = unit(0.4, "cm"))

# posterior mean signal M_gj of every marker and cell: G x n
Mc <- cached("main_marker_cell", function(){
  d <- get_draws(); gi <- match(mk$gene, rownames(Y)); acc <- 0
  for(s in seq_len(nrow(d$D))) acc <- acc + sweep(d$U[s, gi, ], 2, d$D[s, ], "*") %*% t(d$V[s, , ])
  `dimnames<-`(acc / nrow(d$D), list(mk$gene, NULL)) })
lim_c <- unname(quantile(abs(Mc), 0.99))                             # colour limit

# rows: cells grouped by type, within a type ordered by the mean signal of that type's markers
ord  <- unlist(lapply(seq_len(K), function(k){ j <- which(cell_type == types[k]); j[order(-colMeans(Mc[own == k, j, drop = FALSE]))] }))
yy   <- rev(seq_len(n)); ytop <- n + 0.5                               # first type at the top
tl   <- do.call(rbind, tapply(yy, cell_type[ord], function(z) c(min(z) - 0.5, max(z) + 0.5))[types])   # row block of each type
gb   <- do.call(rbind, lapply(seq_len(K), function(k) range(which(own == k)) + c(-0.5, 0.5)))       # column block of each type
lo <- 0.01 * G; bl <- 0.022 * ytop; ri <- 0.006 * ytop; bw <- 0.9      # bracket offsets (columns, rows) and width
xl <- c(0.5 - 1.2 * lo, G + 0.5)                                       # left edge just past the brackets

heat <- ggplot(data.frame(x = rep(seq_len(G), each = n), y = rep(yy, G), v = as.vector(t(Mc[, ord]))), aes(x, y, fill = v)) +
  geom_raster() +
  annotate("segment", x = gb[, 1] + 0.25, xend = gb[, 2] - 0.25, y = ytop + bl, yend = ytop + bl, linewidth = bw) +   # marker groups, on top
  annotate("segment", x = c(gb[, 1] + 0.25, gb[, 2] - 0.25), xend = c(gb[, 1] + 0.25, gb[, 2] - 0.25),
           y = ytop + bl, yend = ytop + 0.15 * bl, linewidth = bw) +
  annotate("segment", x = 0.5 - lo, xend = 0.5 - lo, y = tl[, 1] + ri, yend = tl[, 2] - ri, linewidth = bw) +       # cell types, on the left
  annotate("segment", x = 0.5 - lo, xend = 0.5 - 0.15 * lo, y = c(tl[, 1] + ri, tl[, 2] - ri),
           yend = c(tl[, 1] + ri, tl[, 2] - ri), linewidth = bw) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f7f7f5", high = "#c0392b", limits = c(-lim_c, lim_c), oob = scales::squish,
                       name = "Signal", guide = guide_colourbar(barheight = unit(5.5, "cm"), barwidth = unit(0.7, "cm"))) +
  scale_y_continuous(breaks = rowMeans(tl), labels = type_name(types)) +
  coord_cartesian(xlim = xl, ylim = c(0.5, ytop), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) + theme_void(15) +
  theme(axis.text.y = element_text(size = 18, hjust = 1, margin = margin(r = 6)), plot.margin = margin(20, 0, 8, 0)) + txt

trk <- ggplot(data.frame(gene = factor(mk$gene, mk$gene), p = res$p), aes(gene, p)) +
  geom_col(width = 0.8, fill = "grey45") +
  annotate("rect", xmin = 0.5, xmax = G + 0.5, ymin = 0, ymax = 1, fill = NA, colour = "grey20", linewidth = 0.4) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = xl, ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = expression(Pr(Delta[g] > 0 ~ "|" ~ bold(Y)))) + thm_bw(15) +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8.5),
        axis.text.y = element_text(size = 13), axis.title.y = element_text(size = 18), plot.margin = margin(4, 0, 0, 0)) + txt

save_trim <- function(name, top){                                     # save, then trim the white border
  f <- file.path(PATHS$figures, name)
  ggsave(f, top / free(trk, type = "label", side = "l") + plot_layout(heights = c(1, 0.3)),
         width = 0.115 * G + 3.6, height = 11, dpi = 300, bg = "white")
  im <- png::readPNG(f); ink <- im[, , 1] < 0.99 | im[, , 2] < 0.99 | im[, , 3] < 0.99
  r <- range(which(rowSums(ink) > 0)) + c(-15, 15); k <- range(which(colSums(ink) > 0)) + c(-15, 15)
  png::writePNG(im[max(1, r[1]):min(nrow(ink), r[2]), max(1, k[1]):min(ncol(ink), k[2]), ], f, dpi = 300)
}
save_trim("fig_main_real_marker_signal.png", heat)

# ============================================================
# Main Figure 4. Co-clustering of cells and the small beta cluster
# ============================================================
cc <- cached("main_cocluster", function(){
  d <- get_draws(); S <- nrow(d$D); KNN <- 20
  louvain <- function(E, seed){
    nn <- RANN::nn2(E, k = KNN)$nn.idx
    A  <- Matrix::sparseMatrix(i = rep(seq_len(n), KNN), j = as.vector(nn), x = 1, dims = c(n, n))
    J  <- Matrix::tcrossprod(A); J@x <- J@x / (2 * KNN - J@x)        # Jaccard of shared neighbours
    J@x[J@x < 1/15] <- 0; Matrix::diag(J) <- 0; J <- Matrix::drop0(J)
    g  <- igraph::graph_from_adjacency_matrix(J, mode = "undirected", weighted = TRUE, diag = FALSE)
    set.seed(seed); as.integer(igraph::membership(igraph::cluster_louvain(g, resolution = 1)))
  }
  parts <- matrix(0L, S, n); P <- matrix(0, n, n)
  for(s in seq_len(S)){
    E  <- sweep(d$V[s, , ], 2, sqrt(d$D[s, ]), "*")[, d$D[s, ] > 0, drop = FALSE]
    cl <- louvain(E, 1000 + s); parts[s, ] <- cl
    Z  <- outer(cl, seq_len(max(cl)), "==") * 1; P <- P + tcrossprod(Z)
  }
  P <- P / S
  best <- parts[which.min(apply(parts, 1, function(cl) sum((outer(cl, cl, "==") - P)^2))), ]   # Dahl (2006)
  list(parts = parts, P = P, best = best) })
P <- cc$P; best <- cc$best

# ER score of every cell, every draw: S x n
er_draws <- cached("main_ersignal", function(){
  d <- get_draws(); gi <- match(c(ER_UP, ER_DN), rownames(Y)); sc <- matrix(NA_real_, nrow(d$D), n)
  for(s in seq_len(nrow(d$D))){ M5 <- sweep(d$U[s, gi, ], 2, d$D[s, ], "*") %*% t(d$V[s, , ])
                                sc[s, ] <- colMeans(M5[1:3, ]) - colMeans(M5[4:5, ]) }
  sc })
rm(draws); invisible(gc())

# per-cell summaries
mate <- outer(best, best, "=="); diag(mate) <- FALSE
unc  <- 1 - rowSums(P * mate) / pmax(rowSums(mate), 1)                # B
er   <- which(sapply(split(cell_type == "beta", best), mean) > 0.9 & tabulate(best) < 200)   # the small beta-only cluster
bt   <- which(cell_type == "beta"); erc <- which(best %in% er); in_er <- seq_len(n) %in% erc
p_er <- (rowSums(P[, erc]) - in_er) / (length(erc) - in_er)          # mean P with the boxed cells, self excluded
score <- colMeans(er_draws); score_lo <- apply(er_draws, 2, quantile, 0.025)   # C
cat(sprintf("boxed cells: %d (all beta: %s) | mean P within %.3f | with the other beta %.3f\n",
            length(erc), all(cell_type[erc] == "beta"), mean(p_er[erc]), mean(p_er[setdiff(bt, erc)])))
cat(sprintf("ER score median: boxed %.2f | other beta %.2f | 95%% interval above 0: boxed %d / %d, other beta %d / %d\n",
            median(score[erc]), median(score[setdiff(bt, erc)]), sum(score_lo[erc] > 0), length(erc),
            sum(score_lo[setdiff(bt, erc)] > 0), length(bt) - length(erc)))

# ---- A: P of every pair of cells ----------------------------------------------------------
psm_cols <- c("white", "#edf8b1", "#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8", "#253494")
sub <- factor(ifelse(in_er, "boxed", as.character(cell_type)), levels = append(types, "boxed", match("beta", types)))
ord <- unlist(lapply(levels(sub), function(t){ j <- which(sub == t); j[hclust(as.dist(1 - P[j, j]), "average")$order] }))
nb  <- n; Pa <- P[ord, ord]
edge <- function(f){ hi <- cumsum(table(f)[levels(f)]) + 0.5
                     data.frame(lo = c(0.5, head(hi, -1)), hi = hi, t = levels(f)) }
e <- edge(cell_type); bx <- edge(sub)[levels(sub) == "boxed", ]; w <- 0.035 * nb; g <- 0.005 * nb
pA <- ggplot(data.frame(x = rep(seq_len(nb), nb), y = rep(seq_len(nb), each = nb), v = as.vector(Pa)), aes(x, y, fill = v)) +
  geom_raster() +
  annotate("rect", xmin = -w, xmax = -g, ymin = e$lo, ymax = e$hi, fill = type_col[e$t], colour = "white") +   # left strip
  annotate("rect", xmin = e$lo, xmax = e$hi, ymin = -w, ymax = -g, fill = type_col[e$t], colour = "white") +   # top strip
  geom_vline(xintercept = head(e$hi, -1), colour = "grey60", linewidth = 0.2) +
  geom_hline(yintercept = head(e$hi, -1), colour = "grey60", linewidth = 0.2) +
  annotate("rect", xmin = bx$lo, xmax = bx$hi, ymin = bx$lo, ymax = bx$hi, fill = NA, colour = "#d7301f", linewidth = 1.1) +
  scale_fill_gradientn(colours = psm_cols, limits = c(0, 1), breaks = seq(0, 1, 0.25), name = "P") +
  scale_y_reverse() + coord_fixed(xlim = c(-w, nb + 0.5), ylim = c(nb + 0.5, -w), expand = FALSE, clip = "off") +
  theme_void(14) + theme(plot.margin = margin(5, 5, 5, 5))     # type names: in the key below

# ---- B: UMAP coloured by cell uncertainty -----------------------------------------------
smr <- new.env(); load(file.path(PATHS$real, "mcbsvd_summary.RData"), envir = smr)
set.seed(42); uxy <- uwot::umap(smr$V_embed, n_neighbors = 15, min_dist = 0.3, verbose = FALSE)
lab <- rbind(data.frame(do.call(rbind, lapply(split(as.data.frame(uxy), cell_type), function(z) apply(z, 2, median))),
                        lab = gsub("_", " ", types)),
             data.frame(V1 = median(uxy[erc, 1]), V2 = median(uxy[erc, 2]), lab = "ER-stress beta"))
zoom <- apply(uxy[bt, ], 2, quantile, c(0.01, 0.99)) + c(-0.5, 0.5)    # window of C: the beta cloud
pB <- ggplot(data.frame(x = uxy[, 1], y = uxy[, 2], v = unc)[order(unc), ], aes(x, y, colour = v)) + geom_point(size = 0.9) +
  annotate("rect", xmin = zoom[1, 1], xmax = zoom[2, 1], ymin = zoom[1, 2], ymax = zoom[2, 2], fill = NA, colour = "grey30", linetype = 2) +
  ggrepel::geom_label_repel(data = lab, aes(V1, V2, label = lab), inherit.aes = FALSE, size = 5, label.size = 0,
                            fill = scales::alpha("white", 0.8), seed = 1, min.segment.length = 0.2) +
  scale_colour_gradientn(colours = c("grey85", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"), values = c(0, 0.1, 0.35, 0.7, 1),
                         limits = c(0, 0.5), oob = scales::squish, breaks = c(0, 0.25, 0.5), labels = c("0", "0.25", "≥ 0.5"),
                         name = "Uncertainty") +
  labs(x = "UMAP 1", y = "UMAP 2") + thm_bw(14) + theme(panel.grid = element_blank())

# ---- C: beta cells coloured by the ER score, triangles = boxed cells ----------------------------
c_df <- data.frame(x = uxy[bt, 1], y = uxy[bt, 2], v = score[bt],
                   g = factor(ifelse(in_er[bt], "boxed in A", "other beta"), levels = c("other beta", "boxed in A")))
s_lim <- unname(quantile(abs(score[bt]), 0.99))
pC <- ggplot(c_df[order(c_df$g, abs(c_df$v)), ], aes(x, y, fill = v, shape = g)) +
  geom_point(size = 2.3, colour = "grey45", stroke = 0.25) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f7f7f5", high = "#c0392b", midpoint = 0, limits = c(-s_lim, s_lim),
                       oob = scales::squish, name = "ER score") +
  scale_shape_manual(values = c(21, 24), name = NULL,
                     guide = guide_legend(position = "inside", override.aes = list(size = 4.5, fill = "grey70"),
                                          theme = theme(legend.text = element_text(size = 15)))) +
  coord_cartesian(xlim = zoom[, 1], ylim = zoom[, 2]) + labs(x = "UMAP 1", y = "UMAP 2") + thm_bw(14) +
  theme(panel.grid = element_blank(), legend.position.inside = c(0.02, 0.98), legend.justification.inside = c(0, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.85), colour = NA))

# ---- layout: legends on the right, UMAP panels as short rectangles -------------------------
vbar <- guide_colourbar(barheight = unit(5.5, "cm"), barwidth = unit(0.5, "cm"), title.position = "top")
right <- theme(legend.position = "right", legend.title = element_text(size = 13))
wide  <- theme(aspect.ratio = 0.6)
# A: P key on the right; a cell-type key (circles, three per row) placed right under the heatmap. A is square,
# so in a tall column it would float with the key at the bottom of the column: the heatmap and its key are
# stacked at fixed heights and centred with spacers instead.
key_plot <- ggplot(data.frame(x = 1, y = 1, t = factor(types, types)), aes(x, y, colour = t)) + geom_point() +
  scale_colour_manual(values = type_col, labels = type_name, name = "Cell type",
                      guide = guide_legend(nrow = 3, byrow = TRUE, title.position = "top", override.aes = list(size = 6))) +
  theme_void(14) + theme(legend.position = "bottom", legend.title = element_text(size = 16), legend.text = element_text(size = 15),
                         legend.key.spacing.x = unit(0.4, "cm"))
type_key <- wrap_elements(full = cowplot::get_plot_component(key_plot, "guide-box-bottom"))
tag <- function(p, t) p + labs(tag = t) + theme(plot.tag = element_text(size = 18, face = "bold"))
colA <- plot_spacer() / (tag(pA, "A") + guides(fill = vbar) + right) / type_key / plot_spacer() +
  plot_layout(heights = unit(c(1, 6.4, 1.6, 1), c("null", "in", "in", "null")))
fig2 <- (colA | ((tag(pB, "B") + guides(colour = vbar) + right + wide) / (tag(pC, "C") + guides(fill = vbar) + right + wide))) +
  plot_layout(widths = c(0.95, 1))                                # B, C are fixed-ratio: the width is set so they fill their column
ggsave(file.path(PATHS$figures, "fig_main_real_coclustering.png"), fig2, width = 16, height = 10, dpi = 300)

# ---- Figure S5. Cell/gene biplots and UMAP of the MC-BSVD embedding ---------
#   left: cells V D^1/2, right: genes U D^1/2 (grey points) with every marker as an arrow in the colour of
#   its type and names on the first five markers of each type in the marker list (preprocessing order; three for
#   gamma), the genes of Main Figure 3 and Table S6. Genes are
#   rescaled to the cells' 99th-percentile radius; genes beyond twice the largest cell radius are left out.
k12 <- smr$pdim
sq  <- sqrt(pmax(smr$d_ref, 0))
Uhs <- sweep(smr$Uh, 2, sq, "*"); Vhs <- sweep(smr$Vh, 2, sq, "*")
rad_g <- sqrt(rowSums(Uhs[, k12]^2)); rad_c <- sqrt(rowSums(Vhs[, k12]^2))
fac <- unname(quantile(rad_c, 0.99) / quantile(rad_g, 0.99))
keep <- rad_g * fac <= 2 * max(rad_c)
cat(sprintf("\nbiplot: genes scaled by %.2f | left out: %s\n", fac, if(any(!keep)) paste(rownames(Y)[!keep], collapse = ", ") else "none"))
bi_genes <- data.frame(gene = rownames(Y), x = Uhs[, k12[1]] * fac, y = Uhs[, k12[2]] * fac)[keep, ]
bi_mk    <- merge(bi_genes, data.frame(gene = mk$gene, ct = mk$ct, rank = ave(seq_len(G), mk$ct, FUN = seq_along)), by = "gene")
bi_lab   <- subset(bi_mk, rank <= 5)                                  # as Main Figure 3 and Table S6
bi_lab$col <- rgb(t(col2rgb(type_col[as.character(bi_lab$ct)])) * 0.6, maxColorValue = 255)   # darker type colours for legible names
bi_cells <- rare_last(data.frame(x = Vhs[, k12[1]], y = Vhs[, k12[2]], type = cell_type))
axes_bi <- list(coord_cartesian(xlim = range(bi_cells$x, bi_genes$x), ylim = range(bi_cells$y, bi_genes$y)),
                geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3),
                geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3),
                scale_colour_manual(values = type_col, labels = type_name, name = "Cell type", drop = FALSE), thm_bw(14))
p_cells <- ggplot(bi_cells, aes(x, y, colour = type)) + axes_bi + geom_point(size = 0.8, alpha = 0.75) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 4, alpha = 1))) +
  labs(x = bquote(hat(v)[.(k12[1])] * sqrt(hat(d)[.(k12[1])])), y = bquote(hat(v)[.(k12[2])] * sqrt(hat(d)[.(k12[2])])))
p_genes <- ggplot() + axes_bi +
  geom_point(data = bi_genes, aes(x, y), size = 0.8, colour = "grey72") +
  geom_segment(data = bi_mk, aes(x = 0, y = 0, xend = x, yend = y, colour = ct), linewidth = 0.3, alpha = 0.9,
               arrow = arrow(length = unit(5, "pt"), type = "closed"), show.legend = FALSE) +
  ggrepel::geom_text_repel(data = bi_lab, aes(x, y, label = gene), colour = bi_lab$col, size = 3.6, fontface = "bold",
                           max.overlaps = Inf, segment.size = 0.25, bg.color = "white", bg.r = 0.15,
                           box.padding = 0.4, show.legend = FALSE) +
  labs(x = bquote(hat(u)[.(k12[1])] * sqrt(hat(d)[.(k12[1])])), y = bquote(hat(u)[.(k12[2])] * sqrt(hat(d)[.(k12[2])])))
fig4 <- (p_cells | p_genes) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = 15), legend.text = element_text(size = 14),
        legend.key.size = unit(0.6, "cm"))

# Right panel: UMAP of the MC-BSVD embedding (Main Figure 4B), with the same type colours.
p_umap <- ggplot(rare_last(data.frame(x = uxy[, 1], y = uxy[, 2], type = cell_type)), aes(x, y, colour = type)) +
  geom_point(size = 0.8, alpha = 0.75) + axes_bi[[4]] + axes_bi[[5]] + p_cells$guides +   # same legend as p_cells (collected once)
  labs(x = "UMAP 1", y = "UMAP 2") + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
fig4u <- (p_cells | p_genes | p_umap) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = 20), legend.text = element_text(size = 19),
        legend.key.size = unit(0.8, "cm"))
ggsave(file.path(PATHS$figures, "fig_supp_real_biplot_umap.png"), fig4u, width = 19, height = 6.8, dpi = 300)
