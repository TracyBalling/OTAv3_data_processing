#!/usr/bin/env Rscript
# Heatmaps of shared genes between data sources (before and after gene-name standardization) and a
# barplot of samples and genes per data source, from the outputs of the align_genenames scripts.
# If gene_overlap_before/after.tsv are missing (runs made before they were saved), they are rebuilt
# from gene_map in each *_aligned.Rdata / *_genemap.Rdata. That loads every file in full, so it takes a while.
# Run from OTAv3_data: Rscript scripts/plot_alignment_summary.R [out_dir] (default OTAv3_qn_ref).
# The align scripts also source this at the end, and their out_dir is used.

source("scripts/otav3_common.R")
library(parallel)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

if (!exists("out_dir")) {
  args <- commandArgs(trailingOnly = TRUE)
  out_dir <- if (length(args) >= 1) args[1] else default_expr_dir
}
plot_dir <- file.path(out_dir, "summary_plots")
before_file <- file.path(summary_subdir(out_dir), "gene_overlap_before.tsv")
after_file <- file.path(summary_subdir(out_dir), "gene_overlap_after.tsv")

dir.create(plot_dir, showWarnings = FALSE)
report <- read.delim(file.path(summary_subdir(out_dir), "gene_name_report.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

# ---- Gene overlap tables ----
if (!file.exists(before_file) || !file.exists(after_file)) {
  files <- list_rdata_files(out_dir, "_(aligned|genemap)\\.Rdata$")
  message("Rebuilding gene overlap tables from ", length(files), " aligned files")
  sets <- mclapply(files, function(f) {
    e <- new.env()
    load(f, envir = e)
    list(ds = e$source_info[["Data Source Name"]],
         before = unique(e$gene_map$raw[!is.na(e$gene_map$raw)]),
         after = unique(e$gene_map$std))
  }, mc.cores = n_cores)
  bad <- vapply(sets, inherits, logical(1), "try-error")
  if (any(bad)) stop("Failed to load: ", paste(files[bad], collapse = ", "))

  # Same sources and order as the report (spreadsheet order)
  ord <- match(report$dataset, vapply(sets, `[[`, character(1), "ds"))
  if (anyNA(ord)) stop("No aligned file for: ", paste(report$dataset[is.na(ord)], collapse = ", "))
  before_sets <- setNames(lapply(sets[ord], `[[`, "before"), report$dataset)
  after_sets <- setNames(lapply(sets[ord], `[[`, "after"), report$dataset)
  write.table(overlap_matrix(before_sets), before_file, sep = "\t", quote = FALSE, col.names = NA)
  write.table(overlap_matrix(after_sets), after_file, sep = "\t", quote = FALSE, col.names = NA)
  rm(sets, before_sets, after_sets); invisible(gc())
}

cross_table_bf <- as.matrix(read.delim(before_file, row.names = 1, check.names = FALSE))
cross_table_af <- as.matrix(read.delim(after_file, row.names = 1, check.names = FALSE))

# ---- Heatmaps ----
# One-hue sequential ramp, light = few shared genes, dark = many. Both heatmaps share the
# same scale so before and after can be compared directly.
seq_ramp <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
overlap_max <- max(cross_table_bf, cross_table_af)
overlap_col <- colorRamp2(seq(0, overlap_max, length.out = length(seq_ramp)), seq_ramp)

fmt_k <- function(x) ifelse(x >= 1000, sprintf("%.1fk", x / 1000), as.character(x))

plot_overlap_heatmap <- function(ov, title, file) {
  at <- pretty(c(0, overlap_max))
  at <- at[at <= overlap_max]
  ht <- Heatmap(ov, name = "Shared genes", col = overlap_col,
                cluster_rows = FALSE, cluster_columns = FALSE,
                rect_gp = gpar(col = "white", lwd = 1),
                column_title = title, column_title_gp = gpar(fontsize = 13, fontface = "bold"),
                row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 9),
                column_names_rot = 90,
                heatmap_legend_param = list(at = at, labels = fmt_k(at)),
                cell_fun = function(j, i, x, y, width, height, fill) {
                  v <- ov[i, j]
                  grid.text(fmt_k(v), x, y, gp = gpar(fontsize = 6.5,
                            col = if (v >= 0.5 * overlap_max) "white" else "#1f1f1f"))
                })
  size <- 3 + 0.38 * nrow(ov)
  png(file, width = size + 1.5, height = size, units = "in", res = 150)
  draw(ht)
  dev.off()
}

plot_overlap_heatmap(cross_table_bf, "Shared genes before standardization (diagonal = genes per source)",
                     file.path(plot_dir, "gene_overlap_before_heatmap.png"))
plot_overlap_heatmap(cross_table_af, "Shared genes after standardization (diagonal = genes per source)",
                     file.path(plot_dir, "gene_overlap_after_heatmap.png"))

# ---- Samples and genes barplot ----
# Samples and genes have very different scales, so each gets its own panel and x axis. Resolved genes
# (n_resolved_after, distinct HGNC approved symbols) need a gene_name_report.tsv written since that column
# was added; the panel is left out otherwise.
plot_counts <- function(report, file) {
  measures <- c(n_samples = "Samples", n_after = "Genes (after standardization)",
                n_resolved_after = "Resolved genes (HGNC symbols)")
  if (!"n_resolved_after" %in% names(report)) {
    message("gene_name_report.tsv has no n_resolved_after; rerun align_genenames_v2.R for the resolved genes panel")
    measures <- measures[names(measures) != "n_resolved_after"]
  }
  d <- do.call(rbind, lapply(names(measures), function(col)
    data.frame(dataset = report$dataset, measure = measures[[col]], value = report[[col]])))
  d$dataset <- factor(d$dataset, levels = rev(report$dataset))
  d$measure <- factor(d$measure, levels = measures)
  # The gene panels share one x range (an invisible point at the largest gene count in each)
  gene_measures <- setdiff(measures, "Samples")
  gene_max <- data.frame(dataset = d$dataset[1], value = max(d$value[d$measure %in% gene_measures]),
                         measure = factor(gene_measures, levels = measures))
  p <- ggplot(d, aes(value, dataset)) +
    geom_col(fill = "#2a78d6", width = 0.7) +
    geom_blank(data = gene_max) +
    geom_text(aes(label = scales::comma(value, accuracy=1)), hjust = -0.15, size = 3, colour = "#3d3d3d") +
    facet_wrap(~measure, scales = "free_x") +
    scale_x_continuous(labels = scales::label_comma(), breaks = scales::breaks_extended(n = 4),
                       expand = expansion(mult = c(0, 0.2))) +
    labs(x = NULL, y = NULL, title = "Samples and genes per data source") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "#e6e6e6", size = 0.3),
          panel.spacing.x = unit(3, "lines"),
          plot.margin = margin(10, 20, 10, 10),
          strip.text = element_text(face = "bold", hjust = 0),
          axis.text = element_text(colour = "#3d3d3d"),
          plot.title = element_text(face = "bold"))
  ggsave(file, p, width = 4 + 4 * length(measures), height = 1.5 + 0.28 * nrow(report), dpi = 150, bg = "white")
}

plot_counts(report, file.path(plot_dir, "samples_genes_per_source_barplot.png"))

# ---- Gene name resolution barplot ----
# Share of each source's gene names resolved by each lookup rule (gene_name_report.tsv)
plot_name_status <- function(report, file) {
  status_cols <- c(n_ensembl_mapped = "Ensembl ID", n_approved = "Approved symbol",
                   n_prev_symbol = "Previous symbol", n_alias = "Alias", n_unresolved = "Unresolved")
  d <- do.call(rbind, lapply(names(status_cols), function(col)
    data.frame(dataset = report$dataset, status = status_cols[[col]], n = report[[col]])))
  d$dataset <- factor(d$dataset, levels = rev(report$dataset))
  d$status <- factor(d$status, levels = status_cols)
  # Categorical slots 1-4 for the lookup rules; unresolved is neutral gray
  fills <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#c4c4c4"), status_cols)
  p <- ggplot(d, aes(n, dataset, fill = status)) +
    geom_col(position = position_fill(reverse = TRUE), width = 0.7, colour = "white") +
    scale_fill_manual(values = fills, name = NULL) +
    scale_x_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.01))) +
    labs(x = "Share of gene names", y = NULL, title = "How each source's gene names were resolved") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top", legend.justification = "left",
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "#e6e6e6", size = 0.3),
          plot.margin = margin(10, 20, 10, 10),
          axis.text = element_text(colour = "#3d3d3d"),
          plot.title = element_text(face = "bold"))
  ggsave(file, p, width = 11, height = 2 + 0.28 * nrow(report), dpi = 150, bg = "white")
}

plot_name_status(report, file.path(plot_dir, "gene_name_resolution_barplot.png"))
message("Wrote summary plots to ", plot_dir)
