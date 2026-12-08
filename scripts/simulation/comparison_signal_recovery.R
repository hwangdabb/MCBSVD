# Main Figure 2: MC-BSVD and ZINB-WaVE signal-recovery errors on paired datasets.
# Run zinbwave_report.R first to update its comparison CSV files.
# Run from the repository root; the figure is written to output/figures/.

source("scripts/paths.R")
library(ggplot2)

script <- grep("^--file=", commandArgs(), value = TRUE)
folder <- PATHS$figures
read_result <- function(name) read.csv(file.path(PATHS$zinbwave, name))

# Pair both methods by configuration and dataset ID.
keys <- c("n", "p", "target_pi", "dat")
mc <- subset(read_result("rank_selection_by_dataset.csv"), method == "MCBSVD_paired")
z <- merge(subset(read_result("rank_re_all.csv"), status == "ok"), mc[keys], by = keys)
stopifnot(!anyDuplicated(mc[keys]), !anyDuplicated(z[c(keys, "rank")]),
          all(z$rank %in% 2:8), nrow(z) == 7 * nrow(mc))

mc$group <- "MC"
z$group <- as.character(z$rank)
cols <- c(keys, "group", "rel_M")
d <- rbind(mc[cols], z[cols])
stopifnot(all(is.finite(d$rel_M) & d$rel_M > 0))
d$group <- factor(d$group, c("MC", 2:8))
d$size <- reorder(sprintf("(%d, %d)", d$n, d$p), d$n)
d$pi <- factor(d$target_pi, levels = 3:7 / 10, labels = sprintf("%.1f", 3:7 / 10))

rank_colours <- c("#D74B27", "#D7E5EA", "#AECCD6", "#88AEBF", "#7691A8",
                  "#696F91", "#565574", "#40394F")
by_config <- ggplot(d, aes(pi, rel_M)) +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 1.5, 0.5),
                     expand = expansion(mult = c(0, .04))) +
  geom_point(aes(colour = group), size = 0.4, alpha = 0.3, show.legend = FALSE,
             position = position_jitterdodge(jitter.width = 0.14, jitter.height = 0,
                                             dodge.width = 0.86, seed = 31)) +
  geom_boxplot(aes(fill = group), position = position_dodge(0.86), width = 0.76,
               colour = "#304650", linewidth = 0.28, outlier.shape = NA) +
  facet_wrap(~ size, ncol = 2) +
  scale_colour_manual(values = rank_colours, guide = "none") +
  scale_fill_manual(NULL, values = rank_colours,
                    labels = c("MC-BSVD", sprintf("ZINB-WaVE (K=%d)", 2:8))) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = expression(pi[target]), y = "Relative squared Frobenius error (RE)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey91", linewidth = 0.3),
        strip.background = element_rect(fill = "grey96"), strip.text = element_text(size = 9),
        axis.text = element_text(colour = "grey25"), axis.text.x = element_text(size = 8),
        legend.position = "right",
        legend.text = element_text(size = 7),
        legend.key.height = grid::unit(0.30, "cm"), legend.key.width = grid::unit(0.38, "cm"),
        legend.key.spacing.y = grid::unit(0.03, "cm"))

# Main Figure 2: violins with medians, each panel on its own y scale.
dg <- position_dodge(0.86)
by_config_violin <- ggplot(d, aes(pi, rel_M, fill = group)) +
  geom_violin(position = dg, width = 0.84, scale = "width", colour = "#304650", linewidth = 0.2) +
  stat_summary(aes(group = group), fun = median, geom = "point", position = dg,
               shape = 21, size = 0.7, stroke = 0.25, fill = "white", colour = "#304650") +
  facet_wrap(~ size, ncol = 2, scales = "free_y") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .04))) +
  scale_fill_manual(NULL, values = rank_colours,
                    labels = c("MC-BSVD", sprintf("ZINB-WaVE (K=%d)", 2:8))) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = expression(pi[target]), y = "Relative squared Frobenius error (RE)") +
  by_config$theme                                                  # theme of by_config above

ggsave(file.path(folder, "fig_main_sim_signal_recovery.png"), by_config_violin,
       width = 9.45, height = 4.8, dpi = 320, bg = "white")
