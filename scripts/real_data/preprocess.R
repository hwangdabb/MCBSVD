# Prepare Baron human-pancreas counts and marker annotations from data/.
# Run from the repository root; writes data/realdata_input.RData.
# plot_preprocessing.R redraws Figure S4 from the saved preprocessing statistics.

rm(list = ls())
source("scripts/paths.R")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
  library(ggplot2); library(patchwork)
})

setwd(normalizePath(".", mustWork = TRUE))
source("scripts/real_data/common.R")
raw_dir <- PATHS$data
db_dir  <- PATHS$data   # PanglaoDB
dir.create(PATHS$data, showWarnings = FALSE)
fig_dir <- PATHS$diag_real; dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(PATHS$log_real, recursive = TRUE, showWarnings = FALSE)

con <- file(file.path(PATHS$log_real, "preprocess.log"), open = "wt"); sink(con, split = TRUE)
rule <- function(t){ cat(strrep("=", 70), "\n", t, "\n", strrep("=", 70), "\n", sep = "") }
rule(sprintf("preprocess.R | %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------
min_cell <- 50      # cell types with fewer cells than this are dropped
max_zero <- 0.95     # genes above this zero rate, on the analysed cells, go

# n_hvg is not a setting: it is the elbow of the standardized-variance curve,
# found in step 4 and reported there.
cat(sprintf("min cells per type %d | max zero rate %.2f | HVG count from the elbow in step 4\n\n", min_cell, max_zero))
thm <- thm_bw(10)

# ------------------------------------------------------------
# Raw counts
# ------------------------------------------------------------
tmp        <- fread(file.path(raw_dir, "GSM2230757_human1_umifm_counts.csv.gz"))
cell_types <- tmp$assigned_cluster
count_raw  <- as.matrix(tmp[, -(1:3)])

stopifnot(length(cell_types) == nrow(count_raw))
stopifnot(identical(rownames(count_raw), names(cell_types)))

# 32 of the 1937 barcodes repeat in the file. They are distinct cells, so they are kept and made unique: 
# Seurat refuses repeated dimnames, and leaving them would silently merge cells later.
bc <- tmp$barcode
if(anyDuplicated(bc)){
  cat(sprintf("barcodes: %d, %d duplicated, made unique\n", length(bc), sum(duplicated(bc))))
  bc <- make.unique(bc)
}
rownames(count_raw) <- bc
rm(tmp); gc(verbose = FALSE)
cat(sprintf("raw: %d cells x %d genes\n\n", nrow(count_raw), ncol(count_raw)))

# ------------------------------------------------------------
# Step 1. Drop cell types with fewer than 50 cells
# ------------------------------------------------------------
rule("Step 1. Cell types")
ct_tab     <- sort(table(cell_types), decreasing = TRUE)
rare_types <- names(ct_tab)[ct_tab < min_cell]
keep_cell  <- !(cell_types %in% rare_types)
count_use  <- count_raw[keep_cell, , drop = FALSE]
ct_use     <- droplevels(factor(cell_types[keep_cell]))
cat(sprintf("cells %d -> %d | %d types dropped below %d cells: %s\n",
            nrow(count_raw), nrow(count_use), length(rare_types), min_cell,
            paste(sprintf("%s %d", rare_types, ct_tab[rare_types]), collapse = ", ")))

ct_df <- data.frame(type = names(ct_tab), n = as.integer(ct_tab), kept = !(names(ct_tab) %in% rare_types))
ct_df$type <- factor(ct_df$type, levels = rev(ct_df$type))

p1 <- ggplot(ct_df, aes(type, n, fill = kept)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = min_cell, linetype = 2, colour = "grey35") +
  geom_text(aes(label = n), hjust = -0.25, size = 3.1) +
  scale_fill_manual(values = c(`TRUE` = "#2E9BF0", `FALSE` = "grey72"),
                    labels = c(`TRUE` = "analysed", `FALSE` = "dropped"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  coord_flip() +
  labs(title = "Step 1  which cells",
       subtitle = sprintf("%d of %d cells kept, in %d of %d annotated types | dashed line at the %d-cell floor",
                          nrow(count_use), nrow(count_raw), sum(ct_df$kept), nrow(ct_df), min_cell),
       x = NULL, y = "cells") + thm
save_two("fig_prep_1_cells", p1, 7.5, 4)

# ------------------------------------------------------------
# Step 2. Genes with nothing in them
# ------------------------------------------------------------
rule("Step 2. Genes never observed")
n_gene_raw <- ncol(count_use)
count_use  <- count_use[, colSums(count_use) > 0, drop = FALSE]
cat(sprintf("genes %d -> %d, dropping those with no count in any analysed cell\n", n_gene_raw, ncol(count_use)))

# ------------------------------------------------------------
# Step 3. The sparsity filter
# ------------------------------------------------------------
rule("Step 3. Sparsity filter")
zero_rate <- colMeans(count_use == 0)
n_pos     <- colSums(count_use > 0)
gmax      <- apply(count_use, 2, max)
pass      <- zero_rate <= max_zero
count_flt <- count_use[, pass, drop = FALSE]
cat(sprintf("zero rate over %d cells: median %.4f\n", nrow(count_use), median(zero_rate)))
cat(sprintf("genes %d -> %d after the filter (%.1f%% removed)\n", ncol(count_use), sum(pass), 100 * mean(!pass)))
cat(sprintf("smallest number of cells a surviving gene is seen in: %d\n", min(n_pos[pass])))

fdf <- data.frame(zero = zero_rate, pos = n_pos, mx = gmax, keep = pass)
fdf <- fdf[order(fdf$keep, decreasing = TRUE), ]     # removed genes drawn on top
pal_keep <- c(`TRUE` = "grey70", `FALSE` = "#E63946")
lab_keep <- c(`TRUE` = sprintf("kept (%d)", sum(pass)), `FALSE` = sprintf("removed (%d)", sum(!pass)))

g1 <- ggplot(fdf, aes(zero, fill = keep)) +
  geom_histogram(bins = 80) +
  geom_vline(xintercept = max_zero, linetype = 2, colour = "grey20") +
  scale_fill_manual(values = pal_keep, labels = lab_keep, guide = "none") +
  labs(title = "Zero rate by gene",
       subtitle = sprintf("share of the %d cells with no count | cut at %.2f", nrow(count_use), max_zero),
       x = "zero rate", y = "genes") + thm

g2 <- ggplot(fdf, aes(pos, mx, colour = keep)) +
  geom_point(size = 0.35, alpha = 0.55) +
  geom_vline(xintercept = (1 - max_zero) * nrow(count_use), linetype = 2, colour = "grey20") +
  scale_colour_manual(values = pal_keep, labels = lab_keep, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "Detection versus maximum count",
       subtitle = "a removed gene can still carry a large count, in very few cells",
       x = "cells the gene is detected in (log)", y = "largest count (log)") + thm

p3 <- (g1 | g2) + plot_layout(guides = "collect") +
  plot_annotation(title = "Step 3  which genes", subtitle = sprintf("%d of %d genes kept; the filter uses the analysed cells only, so the zero rate is the one those cells see",
                                                                    sum(pass), ncol(count_use)),
                  theme = theme(plot.title = element_text(size = 12, face = "bold")))
save_two("fig_prep_3_filter", p3, 12, 4.3)


# ------------------------------------------------------------
# Step 4. Variable features
#   VST is run twice: once on everything, so the figure can show what the
#   filter removed, and once on the survivors, which is the selection used.
# ------------------------------------------------------------
rule("Step 4. Variable features")
vst <- function(cnt){
  s <- CreateSeuratObject(counts = as.sparse(t(cnt)))
  s <- NormalizeData(s, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  s <- FindVariableFeatures(s, selection.method = "vst", nfeatures = ncol(cnt), verbose = FALSE)
  HVFInfo(s)
}

# elbow of a decreasing curve: the point farthest from the chord joining its ends
elbow_chord <- function(y, k_max = length(y)){
  y <- y[seq_len(min(k_max, length(y)))]
  m <- length(y); x <- seq_len(m)
  dst <- abs((y[m] - y[1]) * x - (m - 1) * y + m * y[1] - y[m]) /
    sqrt((y[m] - y[1])^2 + (m - 1)^2)
  which.max(dst)
}

hvg_all  <- vst(count_use)
hvg_info <- vst(count_flt)
hvg_info <- hvg_info[order(hvg_info$variance.standardized, decreasing = TRUE), ]
hvg_info$rank <- seq_len(nrow(hvg_info))

sv_flt <- hvg_info$variance.standardized          # already sorted decreasing
n_hvg  <- elbow_chord(sv_flt)
cut_sv <- sv_flt[n_hvg]
hvg_genes <- rownames(hvg_info)[seq_len(n_hvg)]
cat(sprintf("HVG by elbow: %d of %d | std. variance at the cut %.3f | genes with std. variance > 1: %d\n",
            n_hvg, length(sv_flt), cut_sv, sum(sv_flt > 1)))

# how many of the top n_hvg on the unfiltered set would step 3 have removed
top_all <- rownames(hvg_all)[order(hvg_all$variance.standardized, decreasing = TRUE)][seq_len(n_hvg)]
cat(sprintf("of the top %d by VST on the unfiltered set: %d fail step 3, %d survive but drop out of the top %d\n",
            n_hvg,
            sum(!(top_all %in% colnames(count_flt))),
            sum( (top_all %in% colnames(count_flt)) & !(top_all %in% hvg_genes)),
            n_hvg))

sv_all <- sort(hvg_all$variance.standardized,  decreasing = TRUE)
sv_flt <- hvg_info$variance.standardized
dd <- rbind(data.frame(rank = seq_along(sv_all), sv = sv_all,
                       set = sprintf("before step 3 (%s)", format(length(sv_all), big.mark = ","))),
            data.frame(rank = seq_along(sv_flt), sv = sv_flt,
                       set = sprintf("after step 3 (%s)",  format(length(sv_flt), big.mark = ","))))
dd$set <- factor(dd$set, levels = unique(dd$set))

p4_base <- ggplot(subset(dd, rank <= 5969), aes(rank, sv, colour = set)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = n_hvg, linetype = 2, colour = "grey30") +
  annotate("point", x = n_hvg, y = cut_sv, size = 2.2) +
  scale_colour_manual(values = c("grey68", "#2E9BF0"), name = NULL) +
  labs(x = "gene rank", y = "standardized variance") +
  thm + theme(legend.position = c(0.78, 0.82), legend.justification = c(0, 0),
              legend.background = element_rect(fill = alpha("white", 0.85), colour = NA))

p4_ann <- annotate("text", x = n_hvg * 1.1, y = cut_sv * 2.2, hjust = 0, size = 3.2,
                   label = sprintf("cut at %d\nstd. variance %.2f", n_hvg, cut_sv))

ggsave(file.path(fig_dir, "fig_prep_4_hvg_title.png"),
       p4_base + p4_ann + labs(title = "Step 4  which of the survivors", subtitle = "Seurat VST standardized variance, not raw variance: in counts the variance\nfollows the mean, so a raw ranking would just return the highly expressed genes"),
       width = 8.5, height = 5.2, dpi = 300)
ggsave(file.path(fig_dir, "fig_prep_4_hvg.png"), p4_base, width = 8.5, height = 5, dpi = 300)

# ------------------------------------------------------------
# The analysis matrix
# ------------------------------------------------------------
rule("Analysis matrix")
Y <- t(count_flt[, hvg_genes, drop = FALSE])      # genes x cells
cell_type <- ct_use
n <- nrow(Y); p <- ncol(Y)

lib      <- pmax(rowSums(count_use), 1)          # Total count per cell.
lib_hvg  <- pmax(colSums(Y), 1)                  # Variable-gene counts for reporting.
x_row <- as.numeric(scale(log(rowMeans(sweep(Y, 2, lib, "/")) + 1e-8)))
x_col <- as.numeric(scale(log(lib)))
g_zero <- rowMeans(Y == 0); c_zero <- colMeans(Y == 0)

cat(sprintf("Y: %d genes x %d cells | zero rate %.4f\n", n, p, mean(Y == 0)))
cat(sprintf("  per gene zero rate: min %.3f, median %.3f, max %.3f | detected in at least %d cells\n",
            min(g_zero), median(g_zero), max(g_zero), min(rowSums(Y > 0))))
cat(sprintf("  per cell zero rate: min %.3f, median %.3f, max %.3f\n",
            min(c_zero), median(c_zero), max(c_zero)))
cat(sprintf("  library size median %.0f | largest count %d\n", median(lib), max(Y)))
cat(sprintf("  x_row vs gene zero rate %.3f | x_col vs cell zero rate %.3f\n",
            cor(x_row, g_zero), cor(x_col, c_zero)))
cat("\ncell types\n"); print(table(cell_type))

d1 <- ggplot(data.frame(z = g_zero), aes(z)) + geom_histogram(bins = 60, fill = "grey65") +
  labs(title = "Zero proportion by gene", x = "proportion of cells with no count", y = "genes") + thm
d2 <- ggplot(data.frame(z = c_zero), aes(z)) + geom_histogram(bins = 60, fill = "grey65") +
  labs(title = "Zero proportion by cell", x = "proportion of genes with no count", y = "cells") + thm
d3 <- ggplot(data.frame(l = lib), aes(l)) + geom_histogram(bins = 60, fill = "grey65") + scale_x_log10() +
  labs(title = "Library size", x = "total count over all observed genes (log scale)", y = "cells") + thm
d4 <- ggplot(data.frame(y = as.vector(Y[Y > 0])), aes(y)) + geom_histogram(bins = 60, fill = "grey65") + scale_x_log10() +
  labs(title = "Non-zero counts", x = "count (log scale)", y = "entries") + thm

p5 <- (d1 | d2) / (d3 | d4)
ggsave(file.path(fig_dir, "fig_prep_5_input_title.png"),
       p5 + plot_annotation(title = sprintf("The analysis matrix: %d genes x %d cells, %.1f%% zero", n, p, 100*mean(Y == 0)),
                            theme = theme(plot.title = element_text(size = 12, face = "bold"))),
       width = 11, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "fig_prep_5_input.png"), p5, width = 11, height = 7, dpi = 300)

# ------------------------------------------------------------
# Marker genes for the analysed types.
#   Seven types are taken from PanglaoDB. The two stellate populations are
#   not listed there under these names, so their markers are taken from
#   Baron et al. (2016) and named as such in the Supplementary Material.
#   A gene claimed by more than one of the analysed types cannot say which
#   type a dimension picks out, so it is dropped rather than assigned.
# ------------------------------------------------------------
rule("Marker genes")

marker_db <- read.delim(file.path(db_dir, "PanglaoDB_markers_27_Mar_2020.tsv"))
db_types  <- c(acinar = "Acinar cells", beta = "Beta cells", delta = "Delta cells",
               ductal = "Ductal cells", alpha = "Alpha cells",
               gamma = "Gamma (PP) cells", endothelial = "Endothelial cells")

hit <- marker_db[marker_db$official.gene.symbol %in% hvg_genes &
                   marker_db$cell.type %in% db_types,
                 c("official.gene.symbol", "cell.type")]
mk_raw <- data.frame(gene   = as.character(hit$official.gene.symbol),
                     ct     = names(db_types)[match(hit$cell.type, db_types)],
                     source = "PanglaoDB", stringsAsFactors = FALSE)

stellate <- list(
  activated_stellate = c("COL1A1", "COL1A2", "COL3A1", "TIMP3", "TIMP1", "CTHRC1", "BGN"),
  quiescent_stellate = c("RGS5", "C11orf96", "CSRP2", "IL24", "ADIRF",
                         "NDUFA4L2", "GPX3", "IGFBP4", "ESAM"))
st_df <- do.call(rbind, lapply(names(stellate), function(ct){
  g <- intersect(stellate[[ct]], hvg_genes)
  if(!length(g)) NULL else data.frame(gene = g, ct = ct, source = "Baron", stringsAsFactors = FALSE) }))

mk_raw <- rbind(mk_raw, st_df)

# ambiguity is judged after the two sources are pooled, so a stellate marker
# that PanglaoDB also lists for another analysed type is dropped as well
n_type <- tapply(mk_raw$ct, mk_raw$gene, function(z) length(unique(z)))
ambig  <- names(n_type[n_type > 1])
mk_raw <- mk_raw[!(mk_raw$gene %in% ambig), ]
mk_raw <- mk_raw[!duplicated(mk_raw$gene), ]
mk_raw$ct <- factor(mk_raw$ct, levels = levels(cell_type))
markers   <- split(mk_raw$gene, mk_raw$ct)

cat(sprintf("markers among the %d selected genes: %d, of which %d from PanglaoDB and %d from Baron\n",
            n_hvg, nrow(mk_raw), sum(mk_raw$source == "PanglaoDB"), sum(mk_raw$source == "Baron")))
cat(sprintf("dropped, claimed by more than one analysed type: %d%s\n", length(ambig),
            if(length(ambig)) sprintf(" (%s)", paste(ambig, collapse = " ")) else ""))
for(ct in levels(cell_type))
  cat(sprintf("  %-19s %2d  %s\n", ct, length(markers[[ct]]),
              paste(markers[[ct]], collapse = " ")))

# ------------------------------------------------------------
# Pre-analysis check: what do the usual rank criteria see?
#
#   The procedure is Horn's parallel analysis throughout: take the singular
#   values, permute each gene's entries across cells to get a null that keeps
#   every gene's marginal distribution, and count the components above the
#   null's 95th percentile. The permutation is the robust part -- it cannot
#   get the overall scale wrong -- so it is kept, and only the matrix fed to
#   it changes.
#
#   Three matrices, because the choice is not innocent.
#
#   scaled     log-normalize, then scale every gene to unit variance. What
#              the field reports. Scaling gives a gene seen in a tenth of
#              the cells the same weight as one seen everywhere, while the
#              negative binomial likelihood weights it by its mean, so this
#              is the matrix furthest from the one the model decomposes.
#   deviance   Poisson deviance residuals of the independence model
#              mu_ij = (row total)(col total)/total, which is MC-BSVD with
#              the low-rank term removed (Townes et al., 2019).
#   pearson    the same null, standardized by a negative binomial variance
#              with theta estimated per gene by moments.
#
#   In the two residual matrices mu already carries the library size, so the
#   residuals hold no cell-level effect and the permutation null is clean.
#   In the scaled matrix that effect is only partly removed, and whatever
#   survives is counted as signal.
# ------------------------------------------------------------
rule("Dimension, standard criteria")

# --- Horn's parallel analysis, on whatever matrix it is handed -------------
pa_dim <- function(M, nperm = 100, seed = 1){
  M  <- M[complete.cases(M), , drop = FALSE]
  m  <- min(dim(M))
  sv <- svd(M, nu = 0, nv = 0)$d[seq_len(m)]
  set.seed(seed)
  pm  <- replicate(nperm, svd(t(apply(M, 1, sample)), nu = 0, nv = 0)$d[seq_len(m)])
  ref <- apply(pm, 1, quantile, 0.95)
  x   <- seq_len(m)
  dst <- abs((sv[m]-sv[1])*x - (m-1)*sv + m*sv[1] - sv[m]) / sqrt((sv[m]-sv[1])^2 + (m-1)^2)
  list(sv = sv, ref = ref, ev = sv^2, m = m,
       k = sum(sv > ref), elbow = which.max(dst))
}

# --- the three matrices ----------------------------------------------------
so <- CreateSeuratObject(counts = as.sparse(Y))
so <- NormalizeData(so)
Ylog <- as.matrix(GetAssayData(so, layer = "data"))   # log-normalized counts, genes x cells
so <- ScaleData(so, features = rownames(so))
A  <- as.matrix(GetAssayData(so, layer = "scale.data"))

mu0  <- outer(rowSums(Y), colSums(Y)) / sum(Y)
clip <- sqrt(p)          # p = number of cells, as in Lause et al.
trim <- function(M){ M[M > clip] <- clip; M[M < -clip] <- -clip; M }

# Poisson deviance residuals; y log(y/mu) is taken as 0 where y = 0
dev   <- 2 * (ifelse(Y > 0, Y * log(pmax(Y, 1) / mu0), 0) - (Y - mu0))
A_dev <- trim(sign(Y - mu0) * sqrt(pmax(dev, 0)))

# Pearson residuals at a fixed theta. Estimating theta per gene from the same
# data hands the null the very structure the criterion is meant to count: the
# independence model has no cell type in it, so between-type variation comes
# back as overdispersion (the moment estimate had a median theta of 0.4). The
# permutation null keeps each gene's marginal, so a misspecified theta is
# absorbed on both sides and only the tails need controlling.
A_pear <- trim((Y - mu0) / sqrt(mu0 + mu0^2 / 100))
A_p10  <- trim((Y - mu0) / sqrt(mu0 + mu0^2 / 10))

mats <- list(scaled = A, deviance = A_dev, pearson100 = A_pear, pearson10 = A_p10)
pa   <- lapply(mats, pa_dim)

# --- report ----------------------------------------------------------------
cat("parallel analysis on the same cells, three matrices\n\n")
cat(sprintf("  %-9s %8s %8s %10s %s\n", "matrix", "PA", "elbow", "entry SD", "leading singular values"))
for(nm in names(pa))
  cat(sprintf("  %-9s %8d %8d %10.2f  %s\n", nm, pa[[nm]]$k, pa[[nm]]$elbow,
              sd(mats[[nm]], na.rm = TRUE),
              paste(sprintf("%.0f", pa[[nm]]$sv[1:8]), collapse = " ")))

# Scaled-matrix summaries saved for downstream fitting and diagnostics.
sv <- pa$scaled$sv; ev <- pa$scaled$ev; ref <- pa$scaled$ref
k_pa <- pa$scaled$k; k_elbow <- pa$scaled$elbow
cum  <- cumsum(ev) / sum(ev)
cat(sprintf("cumulative variance 50/70/80%% (scaled): %d/%d/%d\n",
            which(cum >= .5)[1], which(cum >= .7)[1], which(cum >= .8)[1]))

# --- figure ----------------------------------------------------------------
pa_panel <- function(nm){
  o  <- pa[[nm]]; kk <- seq_len(min(60, o$m))
  ggplot(data.frame(k = kk, sv = o$sv[kk], ref = o$ref[kk]), aes(k, sv)) +
    geom_line(aes(y = ref), colour = "#21C05A", linetype = 2) +
    geom_line(colour = "grey30") + geom_point(size = 0.8, colour = "grey30") +
    geom_vline(xintercept = o$elbow, colour = "#E63946", linetype = 2) +
    geom_vline(xintercept = o$k,     colour = "#21C05A", linetype = 2) +
    labs(title = nm,
         subtitle = sprintf("parallel analysis %d | elbow %d", o$k, o$elbow),
         x = "component", y = NULL) + thm
}
p6 <- Reduce(`|`, lapply(names(pa), pa_panel))
save_two("fig_prep_6_dimension", p6, 4.6 * length(pa), 4.6)

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
meta <- list(source = "GSM2230757, Baron et al. (2016), human pancreas donor 1",
             built = Sys.time(), n_hvg = n_hvg, min_cell = min_cell, max_zero = max_zero,
             n_cells_raw = nrow(count_raw), n_cells = p,
             n_genes_raw = ncol(count_raw), n_genes_after_filter = ncol(count_flt),
             rare_types = rare_types, cell_types = levels(cell_type),
             zero_rate = mean(Y == 0), hvg_cut_sv = cut_sv, k_parallel = k_pa,
             markers = markers, mk = mk_raw,
             dim_Y = dim(Y), sessionInfo = utils::sessionInfo())

save(Y, Ylog, cell_type, x_row, x_col, hvg_genes, hvg_info, hvg_all,
     zero_rate, n_pos, pass, ev, ref, k_pa, k_elbow, meta, file = file.path(PATHS$data, "realdata_input.RData"))

cat(sprintf("\nsaved data/realdata_input.RData | %d x %d | zero rate %.4f\n", n, p, mean(Y == 0)))
cat(sprintf("figures in %s\n", fig_dir))
sink(); close(con)
