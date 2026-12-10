#!/usr/bin/env Rscript
# Heatmap of the number of samples per Tissue_Origin (rows, most samples first) and data source (columns, most
# samples first) from summary_files/tissue_origin_by_data_source.tsv (align_metadata.R). Cells show the
# sample counts (empty if none); the colour scale is logarithmic since counts range from 1 to thousands.
# Bar plots give the total samples per data source (top) and per Tissue_Origin (right).
# Writes OTAv3_metadata/summary_plots/tissue_origin_by_data_source_heatmap.png.
# Run from OTAv3_data after align_metadata.R: Rscript scripts/plot_tissue_origin_heatmap.R

source("scripts/otav3_common.R")
library(ComplexHeatmap)
library(circlize)
library(grid)

plot_dir <- file.path(metadata_dir, "summary_plots")
dir.create(plot_dir, showWarnings = FALSE)

tab <- fread(file.path(metadata_summary_dir, "tissue_origin_by_data_source.tsv"), data.table = FALSE,
             check.names = FALSE)
mat <- as.matrix(tab[, -1, drop = FALSE])
rownames(mat) <- tab$Tissue_Origin
# Data sources with the most samples first
mat <- mat[, order(-colSums(mat)), drop = FALSE]
row_total <- rowSums(mat)
col_total <- colSums(mat)

# One-hue sequential scale, light to dark, on a log-like scale; zero cells are left blank (white)
breaks <- c(1, 10, 100, 1000, max(mat))
col_fun <- colorRamp2(breaks, c("#deebf7", "#9ecae1", "#4292c6", "#08519c", "#08306b"))
bar_col <- "#4292c6"
ink <- "#3d3d3d"

ht <- Heatmap(mat, name = "Samples", col = col_fun, na_col = "white",
              rect_gp = gpar(col = "white", lwd = 1),
              cluster_rows = FALSE, cluster_columns = FALSE,
              row_names_side = "left", row_names_gp = gpar(fontsize = 9, col = ink),
              column_names_side = "bottom", column_names_gp = gpar(fontsize = 9, col = ink),
              cell_fun = function(j, i, x, y, width, height, fill) {
                v <- mat[i, j]
                if (v > 0) grid.text(format(v, big.mark = ","), x, y,
                                     gp = gpar(fontsize = 6, col = if (v >= 100) "white" else ink))
              },
              top_annotation = HeatmapAnnotation(
                "Samples per\ndata source" = anno_barplot(col_total, gp = gpar(fill = bar_col, col = NA),
                                                          border = FALSE, height = unit(3, "cm"),
                                                          axis_param = list(gp = gpar(fontsize = 7))),
                annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 8, col = ink)),
              right_annotation = rowAnnotation(
                "Samples per\nTissue_Origin" = anno_barplot(row_total, gp = gpar(fill = bar_col, col = NA),
                                                            border = FALSE, width = unit(3, "cm"),
                                                            axis_param = list(gp = gpar(fontsize = 7))),
                annotation_name_rot = 0, annotation_name_gp = gpar(fontsize = 8, col = ink)),
              heatmap_legend_param = list(at = breaks, labels = format(breaks, big.mark = ","),
                                          title = "Samples"))

out_file <- file.path(plot_dir, "tissue_origin_by_data_source_heatmap.png")
png(out_file, width = 16, height = 6 + 0.2 * nrow(mat), units = "in", res = 150, bg = "white")
draw(ht, column_title = "OTAv3 samples per Tissue_Origin and data source", merge_legend = TRUE,
     column_title_gp = gpar(fontface = "bold", fontsize = 12))
invisible(dev.off())
message("Wrote ", out_file)
