#!/usr/bin/env Rscript
# Examine gene overlap across the *_aligned.Rdata files from check_and_align_genenames_v2.R:
#   - UpSet plot of the genes shared between the reference datasets
#   - Number of genes found in exactly / at least k datasets across all aligned files
# Datasets are named by file (e.g. DMC26Q3_cell_line_aligned.Rdata -> DMC26Q3_cell_line).
# Every file is loaded in full to get its genes, so this takes a while. Run from OTAv3_data.

library(parallel)
library(ggplot2)
library(ComplexHeatmap)

in_dir <- "OTAv3_genemaps"
plot_dir <- file.path(in_dir, "summary_plots")
min_datasets <- 2
ref_datasets <- c("Tempus_PanCan_2026", "TCGATarget", "DMC26Q3_organoid", "DMC26Q3_cell_line")
n_cores <- 8

dir.create(plot_dir, showWarnings = FALSE)
files <- list.files(in_dir, pattern = "_genemap\\.Rdata$", full.names = TRUE)
names(files) <- sub("_genemap\\.Rdata$", "", basename(files))

# ---- Gene sets ----
# expr_qn is samples x genes with standardized gene symbols as column names
gene_sets <- mclapply(files, function(f) {
  e <- new.env()
  load(f, envir = e)
  g <- unique(e$gene_map$std)
  # g <- unique(colnames(e$expr_qn))
  g[!is.na(g) & g != ""]
}, mc.cores = n_cores)
bad <- vapply(gene_sets, inherits, logical(1), "try-error")
if (any(bad)) stop("Failed to load: ", paste(files[bad], collapse = ", "))
for (ds in names(gene_sets)) message(ds, ": ", length(gene_sets[[ds]]), " genes")

missing_ref <- setdiff(ref_datasets, names(gene_sets))
if (length(missing_ref)) stop("No aligned file for: ", paste(missing_ref, collapse = ", "))

# ---- UpSet plot of the reference datasets ----
ref_comb <- make_comb_mat(gene_sets[ref_datasets], mode = "distinct")
# The counts are drawn with decorate_annotation() rather than anno_barplot(add_numbers = TRUE):
# ComplexHeatmap < 2.7 (e.g. 2.6.2 in the RStudio container) silently ignores add_numbers.
comb_n <- comb_size(ref_comb)
set_n <- set_size(ref_comb)
comma_axis <- function(x) {
  at <- pretty(c(0, max(x)), n = 4)
  at <- at[at <= max(x)]
  list(at = at, labels = scales::comma(at))
}
ht <- UpSet(ref_comb, set_order = ref_datasets, comb_order = order(-comb_n),
            pt_size = unit(3, "mm"), lwd = 2, comb_col = "#2a78d6",
            column_title = "Genes shared between reference datasets",
            column_title_gp = gpar(fontsize = 13, fontface = "bold"),
            top_annotation = HeatmapAnnotation(
              intersection_size = anno_barplot(comb_n, border = FALSE, height = unit(5, "cm"),
                                               ylim = c(0, max(comb_n) * 1.12), axis_param = comma_axis(comb_n),
                                               gp = gpar(fill = "#2a78d6", col = NA)),
              annotation_label = "Intersection\nsize", annotation_name_side = "left",
              annotation_name_rot = 90),
            right_annotation = rowAnnotation(
              set_size = anno_barplot(set_n, border = FALSE, width = unit(3.5, "cm"),
                                      ylim = c(0, max(set_n) * 1.45), axis_param = comma_axis(set_n),
                                      gp = gpar(fill = "#2a78d6", col = NA)),
              annotation_label = "Set size"))
png(file.path(plot_dir, "ref_datasets_gene_upset.png"), width = 10, height = 5.5, units = "in", res = 150)
ht <- draw(ht)
co <- column_order(ht)
ro <- row_order(ht)
decorate_annotation("intersection_size", {
  grid.text(scales::comma(comb_n[co]), x = seq_along(co), y = unit(comb_n[co], "native") + unit(1.5, "mm"),
            default.units = "native", just = "bottom", gp = gpar(fontsize = 10, col = "#1f1f1f"))
})
decorate_annotation("set_size", {
  grid.text(scales::comma(set_n[ro]), x = unit(set_n[ro], "native") + unit(1.5, "mm"), y = rev(seq_along(ro)),
            default.units = "native", just = "left", gp = gpar(fontsize = 10, col = "#1f1f1f"))
})
dev.off()

# ---- Genes per number of datasets, across all aligned files ----
gene_count <- table(unlist(gene_sets, use.names = FALSE))
n_ds <- length(gene_sets)
exactly <- tabulate(gene_count, nbins = n_ds)
at_least <- rev(cumsum(rev(exactly)))
count_tab <- data.frame(n_datasets = seq_len(n_ds), n_genes_exactly = exactly, n_genes_at_least = at_least)
write.table(count_tab, file.path(in_dir, "genes_per_n_datasets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(count_tab, row.names = FALSE)

# Per-gene membership, for following up on specific genes
membership <- sapply(gene_sets, function(g) names(gene_count) %in% g)
gene_tab <- data.frame(gene = names(gene_count), n_datasets = as.integer(gene_count),
                       in_all_ref = rowSums(membership[, ref_datasets, drop = FALSE]) == length(ref_datasets),
                       in_any_ref = rowSums(membership[, ref_datasets, drop = FALSE]) >= 1,
                       datasets = apply(membership, 1, function(x) paste(names(gene_sets)[x], collapse = ",")))
gene_tab <- gene_tab[order(-gene_tab$n_datasets, gene_tab$gene), ]
write.table(gene_tab, file.path(in_dir, "gene_dataset_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

kept_genes <- names(gene_count)[gene_count >= min_datasets]
message(length(kept_genes), " genes present in at least ", min_datasets,
        " datasets (of ", length(gene_count), " total across ", n_ds, " datasets)")

d <- rbind(data.frame(k = count_tab$n_datasets, measure = "Genes in exactly k datasets", value = exactly),
           data.frame(k = count_tab$n_datasets, measure = "Genes in at least k datasets", value = at_least))
d$measure <- factor(d$measure, levels = c("Genes in exactly k datasets", "Genes in at least k datasets"))
p <- ggplot(d, aes(factor(k), value)) +
  geom_col(fill = "#2a78d6", width = 0.7) +
  geom_text(aes(label = scales::comma(value, accuracy=1)), vjust = 0.5, hjust = -0.15, angle = 90, size = 2.8,
            colour = "#3d3d3d") +
  facet_wrap(~measure, ncol = 1, scales = "free_y") +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Number of datasets (k)", y = "Genes",
       title = paste0("Genes by number of datasets they appear in (", n_ds, " aligned datasets)")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "#e6e6e6", size = 0.3),
        panel.spacing.y = unit(1.5, "lines"),
        plot.margin = margin(10, 20, 10, 10),
        strip.text = element_text(face = "bold", hjust = 0),
        axis.text = element_text(colour = "#3d3d3d"),
        plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "genes_per_n_datasets_barplot.png"), p,
       width = 3 + 0.35 * n_ds, height = 7, dpi = 150, bg = "white")

message("Wrote plots to ", plot_dir, " and tables to ", in_dir)
