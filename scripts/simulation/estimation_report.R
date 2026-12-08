# Figures S2-S3 and Tables S3-S4 from combined results/simulation/estimation/ files.
# Run from the repository root; outputs go to output/figures/ and output/tables/.

rm(list = ls())
source("scripts/paths.R")

file_dir <- PATHS$estimation
res_dir <- PATHS$figures
tex_dir <- PATHS$table_estimation
dir.create(tex_dir, showWarnings = FALSE)

# configurations the design calls for; NULL skips the completeness check
expected <- data.frame(n  = rep(c(300, 500, 700, 1000), each = 5),
                       p  = rep(c(100, 200, 300,  500), each = 5),
                       pi = rep(c(0.3, 0.4, 0.5, 0.6, 0.7), times = 4))

med <- function(x){ x <- x[is.finite(x)]; if(!length(x)) NA_real_ else median(x) }
mn  <- function(x){ x <- x[is.finite(x)]; if(!length(x)) NA_real_ else mean(x)   }
mx  <- function(x){ x <- x[is.finite(x)]; if(!length(x)) NA_real_ else max(x)    }
pad <- function(x, K) c(x, rep(0, K - length(x)))   # true d is zero past K0

sc_names <- c("u_eps", "v_eps", "d_jump", "nu_jump", "a_jump", "b_jump",
              "phi_jump", "beta0_jump", "beta_r_jump", "beta_c_jump")

line  <- function(ch = "-") cat(strrep(ch, 72), "\n")
head2 <- function(txt){ cat("\n"); line(); cat(txt, "\n"); line() }

# ============================================================
# 1. Read
# ============================================================
files <- list.files(file_dir, pattern = "^n\\d+_p\\d+_pi[0-9.]+\\.RData$", full.names = TRUE)
if(!length(files)) stop("no result files in ", res_dir)

read_run <- function(f){
  e <- new.env(); load(f, envir = e)      # Mhat_list is left behind in e
  K <- e$K
  
  r <- e$res
  r$ok   <- is.finite(r$rel_M) & !is.na(r$K_hat)   # a killed job leaves NA rows
  r$n    <- e$n; r$p <- e$p; r$pi <- e$target_pi
  r$size <- sprintf("(%d,%d)", e$n, e$p)
  r$key  <- sprintf("(%d,%d) pi=%.1f", e$n, e$p, e$target_pi)
  
  r$ms_per_iter <- 1000 * r$runtime / e$niter
  r$ess_M_run   <- r$ess_M / r$runtime             # denominator includes burn-in
  
  # slots the sampler never committed to, and true components recovered
  r$n_border <- rowSums(e$sel_mat > 0.1 & e$sel_mat < 0.9, na.rm = TRUE)
  r$n_match  <- vapply(e$match_list, function(m)
    if(is.null(m$truth)) NA_integer_ else length(unique(stats::na.omit(m$truth))),
    integer(1))
  
  sc <- t(vapply(e$scale_list, function(s)
    if(is.null(s)) setNames(rep(NA_real_, length(sc_names)), sc_names)
    else vapply(s[sc_names], med, numeric(1)),
    setNames(numeric(length(sc_names)), sc_names)))
  
  list(meta = data.frame(
    key = r$key[1], size = r$size[1], n = e$n, p = e$p, pi = e$target_pi,
    K0 = e$K0, K = K, ndat = e$ndat, nchain = e$nchain,
    niter = e$niter, nburn = e$nburn, nthin = e$nthin, nsamp = e$nsamp,
    c_slab = e$prior$pr_d_c, lambda = e$hyper$lambda, n_ess = e$n_ess,
    threads = med(r$n_threads), file = basename(f), stringsAsFactors = FALSE),
    res = r, sel = e$sel_mat, d = e$d_mat, d_init = e$d_init,
    d0 = t(apply(e$d_true, 1, pad, K = K)), Khat_ch = e$Khat_ch, scale = sc)
}

runs <- lapply(files, read_run)
runs <- runs[order(sapply(runs, function(r) r$meta$n),
                   sapply(runs, function(r) r$meta$pi))]

meta <- do.call(rbind, lapply(runs, `[[`, "meta"))
all  <- do.call(rbind, lapply(runs, `[[`, "res"))
all$key  <- factor(all$key,  levels = meta$key)
all$size <- factor(all$size, levels = unique(meta$size))
K0 <- meta$K0[1]; K <- meta$K[1]

# per-configuration averages of the K-vectors
by_cfg <- function(what)
  t(sapply(runs, function(r) colMeans(r[[what]][r$res$ok, , drop = FALSE], na.rm = TRUE)))
sel_cfg <- by_cfg("sel"); d_cfg <- by_cfg("d")
d0_cfg  <- by_cfg("d0");  di_cfg <- by_cfg("d_init")
dimnames(sel_cfg) <- dimnames(d_cfg) <- dimnames(d0_cfg) <- dimnames(di_cfg) <-
  list(meta$key, paste0("k", seq_len(K)))

# one row per configuration
summ <- function(nm, f = med) sapply(runs, function(r) f(r$res[[nm]][r$res$ok]))

cfg <- data.frame(meta[, c("key", "size", "n", "p", "pi", "ndat", "nchain")],
                  n_ok = sapply(runs, function(r) sum(r$res$ok)),
                  stringsAsFactors = FALSE)

for(nm in c("n_match", "rel_M", "rel_D", "rel_a", "rel_b", "rel_ab", "rel_phi",
            "cp_M", "cp_a", "cp_b", "cp_ab", "cp_phi",
            "auc_model", "auc_oracle", "auc_ratio", "brier_model", "brier_oracle",
            "acc_U", "acc_V", "acc_d", "acc_nu", "acc_a", "acc_b", "acc_phi",
            "ess_M", "ess_D", "ess_dt", "ess_a", "ess_b", "ess_phi", "ess_logpost",
            "ess_M_run", "ms_per_iter", "runtime", "flip_post"))
  cfg[[nm]] <- summ(nm)

for(nm in c("zero_total", "zero_struct", "correct", "K_hat",
            "cp_b0", "cp_br", "cp_bc", "beta0", "beta_r", "beta_c"))
  cfg[[nm]] <- summ(nm, mn)

for(nm in c("viol_U", "viol_V", "n_border")) cfg[[nm]] <- summ(nm, mx)

scale_cfg <- t(sapply(runs, function(r) apply(r$scale[r$res$ok, , drop = FALSE], 2, med)))
rownames(scale_cfg) <- meta$key

A     <- all[all$ok, , drop = FALSE]    # completed datasets, one row each
sizes <- levels(all$size)
first <- !duplicated(cfg$n)             # one row per matrix size

# ============================================================
# 2. Check report
# ============================================================
flag <- function(cond, msg, detail = NULL){
  if(!any(cond, na.rm = TRUE)) return(invisible())
  cat(sprintf("  ! %s\n", msg))
  if(!is.null(detail)) cat(paste0("      ", detail[which(cond)], "\n"))
}

line("="); cat("INVENTORY\n"); line("=")
print(data.frame(cfg[, c("n", "p", "pi", "n_ok", "ndat", "nchain")],
                 c_slab = round(meta$c_slab, 1), threads = meta$threads,
                 min_per_dataset = round(cfg$runtime / 60, 1)), row.names = FALSE)

if(!is.null(expected)){
  want <- paste(expected$n, expected$p, expected$pi)
  have <- paste(cfg$n, cfg$p, cfg$pi)
  if(any(!want %in% have))
    cat(sprintf("\n  missing: %s\n", paste(want[!want %in% have], collapse = " | ")))
}

cat("\n"); line("="); cat("CHECKS\n"); line("=")
flag(cfg$n_ok < cfg$ndat, "incomplete configurations",
     sprintf("%s : %d of %d datasets", cfg$key, cfg$n_ok, cfg$ndat))
flag(cfg$viol_U > 1e-8 | cfg$viol_V > 1e-8, "constraint violation above 1e-8",
     sprintf("%s : U %.1e V %.1e", cfg$key, cfg$viol_U, cfg$viol_V))
flag(cfg$acc_U < 0.45 | cfg$acc_U > 0.70 | cfg$acc_V < 0.45 | cfg$acc_V > 0.70,
     "manifold acceptance away from 0.574",
     sprintf("%s : U %.3f V %.3f", cfg$key, cfg$acc_U, cfg$acc_V))
flag(cfg$acc_a < 0.15 | cfg$acc_a > 0.60 | cfg$acc_b < 0.15 | cfg$acc_b > 0.60 |
       cfg$acc_phi < 0.15 | cfg$acc_phi > 0.60, "scalar acceptance outside [0.15, 0.60]",
     sprintf("%s : a %.3f b %.3f phi %.3f", cfg$key, cfg$acc_a, cfg$acc_b, cfg$acc_phi))
flag(cfg$ess_M < 100, "median ESS(M) below 100", sprintf("%s : %.0f", cfg$key, cfg$ess_M))
flag(cfg$n_border > 0, "some dataset has a selection probability in (0.1, 0.9)",
     sprintf("%s : up to %.0f slots", cfg$key, cfg$n_border))
if(length(unique(meta$threads)) > 1)
  cat(sprintf("  ! thread count varies (%s): ms/iter and ESS/sec are not comparable\n",
              paste(sort(unique(meta$threads)), collapse = ", ")))
stopifnot(max(abs(meta$c_slab - sqrt(sqrt(meta$n * meta$p) / 2))) < 1e-6)

cat("\nselection probability, mean over datasets\n"); print(round(sel_cfg, 3))
cat("\nposterior d\n");          print(round(d_cfg, 1))
cat("\ntrue d0\n");              print(round(d0_cfg, 1))
cat("\ninitial d\n");            print(round(di_cfg, 1))
cat("\nfinal adapted scales\n"); print(round(scale_cfg, 4))

# ============================================================
# 3. LaTeX table bodies
# ============================================================
mi <- function(x, d = 4){
  x <- x[is.finite(x)]
  if(!length(x)) return("---")
  sprintf("%.*f (%.*f, %.*f)", d, median(x), d, quantile(x, .25), d, quantile(x, .75))
}
md <- function(x, d = 4){                     # Format columns reporting only the median.
  x <- x[is.finite(x)]                        # Omit non-finite values.
  if(!length(x)) "---" else sprintf("%.*f", d, median(x))
}
dat_of <- function(i) A[as.character(A$key) == cfg$key[i], , drop = FALSE]

emit <- function(out, file){
  writeLines(out, file.path(tex_dir, file))
  cat(sprintf("\n%%%% %s\n", file)); writeLines(out)
}

# one row per configuration; the first row of each size block carries the label
tex_rows <- function(cells, file){
  size <- sprintf("$%s$", cfg$size)
  out  <- character(0)
  for(i in seq_len(nrow(cfg))){
    lab <- if(i > 1 && size[i] == size[i - 1]) "" else size[i]
    out <- c(out, sprintf("%s & %.1f & %s \\\\", lab, cfg$pi[i],
                          paste(cells(dat_of(i)), collapse = " & ")))
    if(i < nrow(cfg) && size[i + 1] != size[i]) out <- c(out, "\\midrule")
  }
  emit(out, file)
}

tex_rows(function(d) c(mi(d$rel_M), mi(d$cp_M),
                       sprintf("%.0f\\%%", 100 * mean(d$correct))), "tab_supp_S3_estimation.tex")
tex_rows(function(d) c(md(d$rel_a), md(d$rel_b), md(d$rel_ab), md(d$rel_phi),
                       md(d$cp_a), md(d$cp_b), md(d$cp_ab), md(d$cp_phi)), "tab_supp_S4_additive.tex")

# Console summary of rank counts, pooled over dropout levels for each matrix size.
tab_rank <- table(K_hat = A$K_hat, size = A$size)
# ============================================================
# 4. Numbers the text refers to
# ============================================================
head2("4.1 design")
cat(sprintf("  %d datasets per configuration, %d configurations, single-threaded\n",
            max(cfg$ndat), nrow(cfg)))
cat(sprintf("  %d iterations, %d burn-in, thin %d, %d draws retained\n",
            meta$niter[1], meta$nburn[1], meta$nthin[1], meta$nsamp[1]))
cat(sprintf("  slab mean c = sqrt(sqrt(np)/2), %.1f to %.1f over the design\n",
            min(meta$c_slab), max(meta$c_slab)))
cat(sprintf("  zero proportion %.3f to %.3f over configurations\n",
            min(cfg$zero_total), max(cfg$zero_total)))
cat("  observed zero proportion by dropout level\n")
print(round(tapply(A$zero_total, A$pi, mean), 3))
cat("  structural share of the observed zeros\n")
print(round(tapply(A$zero_struct / A$zero_total, A$pi, mean), 3))
cat("\n  true singular values, which differ by matrix size\n")
print(round(cbind(d0_cfg[first, 1:K0, drop = FALSE],
                  ratio = d0_cfg[first, K0] / d0_cfg[first, 1]), 2))

head2("4.3 constraint violation, cost and mixing")
cat(sprintf("  largest constraint violation : U %.2e | V %.2e\n",
            max(A$viol_U, na.rm = TRUE), max(A$viol_V, na.rm = TRUE)))
print(round(cfg[, c("n", "p", "pi", "ms_per_iter", "ess_M", "ess_M_run",
                    "acc_U", "acc_V", "acc_d", "acc_nu")], 3), row.names = FALSE)
cat(sprintf("\n  ESS(M) is the median over %d randomly chosen entries\n", meta$n_ess[1]))
for(p in c(0.3, 0.4, 0.5, 0.6, 0.7)){
  q <- cfg[cfg$pi == p, ]
  cat(sprintf("  cost per iteration at pi = %.1f : %.1f ms at %s to %.1f ms at %s\n",
              p, q$ms_per_iter[1], q$size[1], q$ms_per_iter[nrow(q)], q$size[nrow(q)]))
}
cat(sprintf("  Z flips after burn-in, median per configuration : %.0f to %.0f\n",
            min(cfg$flip_post), max(cfg$flip_post)))

head2("4.4 recovery")
h <- A[A$pi == 0.5, ]
cat(sprintf("  Rel.Err(M) at pi = 0.5 : %.3f at %s to %.3f at %s\n",
            median(h$rel_M[h$n == min(h$n)]), as.character(h$size[which.min(h$n)]),
            median(h$rel_M[h$n == max(h$n)]), as.character(h$size[which.max(h$n)])))
cat(sprintf("  Rel.Err(M) pooled : %.3f at pi = %.1f to %.3f at pi = %.1f\n",
            median(A$rel_M[A$pi == min(A$pi)]), min(A$pi),
            median(A$rel_M[A$pi == max(A$pi)]), max(A$pi)))
cat(sprintf("  CP(M) : median %.3f over configurations, range %.3f to %.3f\n",
            median(cfg$cp_M), min(cfg$cp_M), max(cfg$cp_M)))
cat("\n  Rel.Err(M) and CP(M) by matrix size\n")
print(round(cbind(rel_M = tapply(A$rel_M, A$size, median),
                  cp_M  = tapply(A$cp_M,  A$size, median)), 4))

head2("4.4 rank selection")
cat(sprintf("  correct on %.0f%% of %d datasets\n",
            100 * mean(A$correct, na.rm = TRUE), nrow(A)))
cat("\n  selected rank by matrix size, pooled over dropout levels\n")
print(tab_rank)
cat("\n  selected rank by dropout level, pooled over sizes\n")
print(table(K_hat = A$K_hat, pi = A$pi))

# K_hat counts the selected dimensions; n_match counts how many of the K0 true
# components those dimensions are assigned to. The two separate a missed
# component from an extra direction retained alongside all three.
cat(sprintf("\n  true components matched : %.2f of %d on average\n", mn(A$n_match), K0))
print(round(cbind(K_hat   = tapply(A$K_hat,   A$size, mean),
                  matched = tapply(A$n_match, A$size, mean)), 2))
for(s in sizes){
  cat(sprintf("\n  K_hat against matched components at %s\n", s))
  print(table(K_hat = A$K_hat[A$size == s], matched = A$n_match[A$size == s]))
}

cat("\n  selection probability over configurations\n")
cat(sprintf("    k <= K0  : min %.3f\n", min(sel_cfg[, 1:K0], na.rm = TRUE)))
cat(sprintf("    k = K0+1 : %.3f to %.3f\n",
            min(sel_cfg[, K0 + 1], na.rm = TRUE), max(sel_cfg[, K0 + 1], na.rm = TRUE)))
if(K > K0 + 1)
  cat(sprintf("    k > K0+1 : max %.3f\n", max(sel_cfg[, (K0 + 2):K], na.rm = TRUE)))
cat(sprintf("  posterior d at k = K0+1 against the smallest true value : %.3f to %.3f\n",
            min(d_cfg[, K0 + 1] / d0_cfg[, K0]), max(d_cfg[, K0 + 1] / d0_cfg[, K0])))

# Recovery of M split by whether the rank was recovered, within each matrix
# size: pooling mixes the two failure modes with the dependence of the
# relative error on np.
cat("\n  recovery split by whether K_hat = K0, within each matrix size\n")
for(s in sizes){
  d <- A[A$size == s, ]
  if(length(unique(d$correct)) < 2) next
  cat(sprintf("    %s\n", s))
  print(round(rbind(rel_M = tapply(d$rel_M, d$correct, median),
                    cp_M  = tapply(d$cp_M,  d$correct, median),
                    n     = table(d$correct)), 4))
}

# Compare correct and incorrect rank selections within each configuration.
cat("\n  signal recovery by rank correctness, within each size and dropout level\n")

for(s in sizes){
  for(pi_level in sort(unique(A$pi))){
    d <- A[A$size == s & A$pi == pi_level & !is.na(A$correct), ]
    if(nrow(d) == 0) next
    
    group <- factor(d$correct,
                    levels = c(FALSE, TRUE),
                    labels = c("Incorrect", "Correct"))
    
    cat(sprintf("\n    %s, pi = %.1f\n", s, pi_level))
    
    comparison <- rbind(
      N    = as.numeric(table(group)),
      RE_M = tapply(d$rel_M, group, median, na.rm = TRUE),
      CP_M = tapply(d$cp_M,  group, median, na.rm = TRUE)
    )
    
    print(round(comparison, 4))
  }
}

head2("Appendix: additive effects")
cat(sprintf("  Rel.Err : a %.4f | b %.4f | a+b %.4f\n",
            median(A$rel_a), median(A$rel_b), median(A$rel_ab)))
cat(sprintf("  CP      : a %.3f | b %.3f | a+b %.3f\n",
            median(A$cp_a), median(A$cp_b), median(A$cp_ab)))

head2("Appendix: dispersion and dropout")
cat(sprintf("  Rel.Err(phi) %.4f | CP(phi) %.3f\n",
            median(A$rel_phi), median(A$cp_phi)))
cat(sprintf("  AUC model %.3f against oracle %.3f, ratio %.3f (%.3f to %.3f)\n",
            median(A$auc_model), median(A$auc_oracle), median(A$auc_ratio),
            min(A$auc_ratio), max(A$auc_ratio)))
cat(sprintf("  Brier model %.4f against oracle %.4f\n",
            median(A$brier_model), median(A$brier_oracle)))
cat(sprintf("  AUC by configuration, medians : model %.3f to %.3f | oracle %.3f to %.3f\n",
            min(cfg$auc_model), max(cfg$auc_model), min(cfg$auc_oracle), max(cfg$auc_oracle)))

# ------------------------------------------------------------
# Selected rank. One panel per matrix size, with dropout levels in rows.
# Cells are percentages of the datasets at that configuration,
# and the true rank is outlined.
# ------------------------------------------------------------
suppressPackageStartupMessages({ library(ggplot2) })

frq <- t(sapply(seq_len(nrow(cfg)), function(i){
  d <- dat_of(i)
  100 * tabulate(factor(d$K_hat, levels = 0:K), nbins = K + 1) / nrow(d)
}))
dimnames(frq) <- list(cfg$key, as.character(0:K))

hdf <- data.frame(
  size = factor(rep(cfg$size, times = K + 1), levels = rev(unique(cfg$size))),
  pi   = factor(rep(cfg$pi,   times = K + 1),
                levels = sort(unique(cfg$pi)),
                labels = sprintf("pi == %.1f", sort(unique(cfg$pi)))),
  k    = rep(0:K, each = nrow(cfg)),
  pct  = as.vector(frq))

hdf$size_lab <- factor(sprintf("(%d, %d)", 
                               rep(cfg$n, times = K + 1), 
                               rep(cfg$p, times = K + 1)),
                       levels = unique(sprintf("(%d, %d)", cfg$n, cfg$p)))
hdf$pi_lab <- factor(rep(cfg$pi, times = K + 1),
                     levels = rev(sort(unique(cfg$pi))))

p_rank2 <- ggplot(hdf, aes(factor(k), pi_lab, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f", pct), ""),
                colour = pct > 50), size = 3, show.legend = FALSE) +
  annotate("rect", xmin = K0 + 0.5, xmax = K0 + 1.5,
           ymin = 0.5, ymax = length(unique(cfg$pi)) + 0.5,
           fill = NA, colour = "grey25", linewidth = 0.7) +
  facet_wrap(~ size_lab, nrow = 2) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#4292C6", "#08306B"),
                       limits = c(0, 100), name = "% of datasets",
                       guide = guide_colorbar(barwidth = 8, barheight = 0.4,
                                              title.position = "left", title.vjust = 0.9)) +
  scale_colour_manual(values = c(`FALSE` = "grey25", `TRUE` = "white")) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "selected rank", y = expression(pi)) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(size = 7.5),
        axis.ticks = element_blank(),
        legend.position = "bottom",
        legend.title = element_text(size = 7.5))

ggsave(file.path(res_dir, "fig_supp_sim_rank_selection.png"), p_rank2,
       width = 7, height = 4.5, dpi = 300)

# Posterior inclusion probabilities across all datasets.
# Uses runs, meta, K and res_dir defined above.
pip_all <- do.call(rbind, lapply(runs, function(r) {
  ok <- r$res$ok
  prob <- r$sel[ok, , drop = FALSE]
  stopifnot(nrow(r$sel) == nrow(r$res), ncol(prob) == K, all(is.finite(prob)), all(prob >= 0 & prob <= 1), all(rowSums(prob > 0.5) == r$res$K_hat[ok]))
  if (!nrow(prob)) return(NULL)
  data.frame(size = sprintf("(%d, %d)", r$meta$n, r$meta$p),
             pi = r$meta$pi,
             dataset = rep(r$res$dat[ok], times = K),
             component = rep(seq_len(K), each = nrow(prob)),
             probability = as.vector(prob))
}))
stopifnot(!is.null(pip_all), nrow(pip_all) > 0)
pip_all$size <- factor(pip_all$size, levels = unique(sprintf("(%d, %d)", meta$n, meta$p)))
pip_all$pi <- factor(pip_all$pi, levels = sort(unique(meta$pi)))
pip_all$component <- factor(pip_all$component, levels = seq_len(K))

# Colour denotes dropout level; horizontal position denotes component.
pip_palette <- c("#0072B2", "#009E73", "#E69F00", "#D55E00", "#CC79A7")
stopifnot(nlevels(pip_all$pi) <= length(pip_palette))
pip_colours <- setNames(pip_palette[seq_len(nlevels(pip_all$pi))], levels(pip_all$pi))

p_inclusion_all <- ggplot(pip_all, aes(component, probability, colour = pi, fill = pi)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey45") +
  geom_boxplot(position = position_dodge(width = 0.82), width = 0.70,
               alpha = 0.15, outlier.shape = NA, linewidth = 0.35) +
  geom_point(position = position_jitterdodge(jitter.width = 0.20,
                                             dodge.width = 0.82, seed = 20261006),
             size = 0.45, alpha = 0.20, show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "white",
               size = 1.6, position = position_dodge(width = 0.82), show.legend = FALSE) +
  facet_wrap(~ size, nrow = 2) +
  scale_colour_manual(values = pip_colours, name = expression(pi[target])) +
  scale_fill_manual(values = pip_colours, name = expression(pi[target])) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(ylim = c(-0.02, 1.02)) +
  labs(x = "Component", y = "Posterior inclusion probability") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "bottom", strip.background = element_rect(fill = "grey95"))
ggsave(file.path(res_dir, "fig_supp_sim_rank_pip.png"), p_inclusion_all,
       width = 7, height = 4.5, dpi = 300)


cat(sprintf("\nSupplementary tables in %s\n", tex_dir))
