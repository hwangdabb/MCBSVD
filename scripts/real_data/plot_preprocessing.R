# Figure S4 from saved statistics in data/realdata_input.RData.
# Run from the repository root; writes to output/figures/ without rerunning preprocessing.

source("scripts/paths.R")
library(ggplot2)
library(patchwork)
source("scripts/real_data/common.R")
load(file.path(PATHS$data, "realdata_input.RData"))
fig_dir <- PATHS$figures
dir.create(fig_dir, showWarnings = FALSE)
thm <- thm_bw(10)
n_hvg <- length(hvg_genes)
cut_sv <- hvg_info$variance.standardized[n_hvg]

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

# Manuscript version: retain the cutoff annotation without a heading.
ggsave(file.path(fig_dir, "fig_supp_prep_hvg.png"), p4_base + p4_ann,
       width = 8.5, height = 5, dpi = 300)

