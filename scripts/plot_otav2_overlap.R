#!/usr/bin/env Rscript
# Barplot of the number of samples per OTAv3 data source, each bar split into the samples found in the
# OTAv2 metadata and those that are not (summary_files/otav2_overlap.tsv from align_metadata.R).
# Bars are ordered by the fraction of samples in OTAv2, then by the number of samples (largest first).
# Writes OTAv3_metadata/summary_plots/otav2_overlap_barplot.png.
# Run from OTAv3_data after align_metadata.R: Rscript scripts/plot_otav2_overlap.R

source("scripts/otav3_common.R")
library(ggplot2)

plot_dir <- file.path(metadata_dir, "summary_plots")
dir.create(plot_dir, showWarnings = FALSE)

# One row per data source (otav2_overlap.tsv has one row per source and cohort)
overlap <- fread(file.path(metadata_summary_dir, "otav2_overlap.tsv"), data.table = TRUE)
by_source <- overlap[, .(n_samples = sum(n_samples), n_in_otav2 = sum(n_in_otav2)), by = data_source]
by_source[, frac_in_otav2 := n_in_otav2 / n_samples]
setorder(by_source, -frac_in_otav2, -n_samples)

# Stacked segments: in OTAv2 first, so it sits at the baseline
groups <- c("In OTAv2", "Not in OTAv2")
d <- rbind(by_source[, .(data_source, group = groups[1], n = n_in_otav2)],
           by_source[, .(data_source, group = groups[2], n = n_samples - n_in_otav2)])
# First bar at the top
d[, data_source := factor(data_source, levels = rev(by_source$data_source))]
d[, group := factor(group, levels = groups)]
by_source[, data_source := factor(data_source, levels = levels(d$data_source))]
by_source[, label := paste0(scales::comma(n_samples, accuracy = 0), " (", round(100 * frac_in_otav2), "%)")]

p <- ggplot(d, aes(n, data_source, fill = group)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7, colour = "white", size = 0.4) +
  geom_text(data = by_source, aes(n_samples, data_source, label = label), inherit.aes = FALSE,
            hjust = -0.05, size = 3, colour = "#3d3d3d") +
  scale_fill_manual(values = setNames(c("#2a78d6", "#eb6834"), groups), name = NULL) +
  scale_x_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Samples", y = NULL, title = "OTAv3 samples per data source and their overlap with OTAv2",
       subtitle = paste("Labels: samples (% in OTAv2).",
                        "Ordered by the fraction of samples in OTAv2, then by the number of samples")) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left",
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#e6e6e6", size = 0.3),
        plot.margin = margin(10, 20, 10, 10),
        axis.text = element_text(colour = "#3d3d3d"),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "#3d3d3d", size = 9))
out_file <- file.path(plot_dir, "otav2_overlap_barplot.png")
ggsave(out_file, p, width = 10, height = 2 + 0.28 * nrow(by_source), dpi = 150, bg = "white")
message("Wrote ", out_file)
