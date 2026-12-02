#!/usr/bin/env Rscript
# Histograms of the TCGA HTSeq counts (TCGA_htseq_counts in TCGA_htseq_counts_and_meta.Rdata): raw
# counts, log2(TPM + 1) and quantile-normalized, for all genes and for the PALOMA2 target genes
# (unique gene_map$std of the PALOMA2 gene map). Same 3-panel layout as plot_hist in qn_from_genemaps.R.
# TCGA_htseq_counts rows are GENCODE v22 gene names (not unique). Their Ensembl IDs are recovered from
# one of the htseq-count files the matrix was built from (tcga_htseq_count_matrix_construction.R keeps
# the file's gene order, dropping IDs not in gencode.gene.info.v22.tsv) to get the exon lengths, and
# counts are converted to TPM over all genes. Gene names are then standardized with the TCGATarget gene
# map (from align_genenames_v2.R); genes not in it are dropped, and rows with the same standardized name
# are collapsed, keeping the highest-mean row. qn_genes chooses the genes kept and normalized, as in
# qn_from_genemaps.R:
#   "ref" only genes found in at least one reference dataset (in_any_ref in ref_genes_file)
#   "all" all standardized genes
# All kept genes are normalized together to the target distribution; the target gene histograms show
# those genes' values from that normalization (not the panel reference QN that qn_from_genemaps.R uses
# for PALOMA2 in "ref" mode).
# Writes TCGA_htseq_<qn_genes>_all_genes_QN_histogram.png and
# TCGA_htseq_<qn_genes>_PALOMA2_genes_QN_histogram.png to TCGA_htseq_histograms.
# Run from OTAv3_data: Rscript scripts/tcga_htseq_hist.R [ref|all] (default ref).

source("scripts/otav3_common.R")
library(preprocessCore)

args <- commandArgs(trailingOnly = TRUE)
qn_genes <- match.arg(if (length(args) >= 1) args[1] else "ref", c("ref", "all"))

tcga_dir <- "/LJ/CompBio2/share/data/omics/TCGA/HTSeq_Counts"
tcga_file <- file.path(tcga_dir, "TCGA_htseq_counts_and_meta.Rdata")
gencode_file <- file.path(tcga_dir, "gencode.gene.info.v22.tsv")
# Spreadsheet rows whose gene maps are used: TCGA gene names, and the target genes
tcga_source <- "TCGATarget"
target_source <- "PALOMA2"
hist_dir <- "TCGA_htseq_histograms"
n_hist_sample <- 2e8

dir.create(hist_dir, showWarnings = FALSE, recursive = TRUE)
message("QN genes: ", qn_genes, "; writing to ", hist_dir)

# ---- Quantile normalization (as in qn_from_genemaps.R) ----
target <- sort(read.csv(target_file, row.names = 1)$x)

# The target has one value per gene (16690) while each dataset has its own gene count, so
# the target's distribution is resampled to the dataset's number of genes.
fit_target <- function(tgt, n) {
  if (length(tgt) == n) return(tgt)
  approx(x = (seq_along(tgt) - 0.5) / length(tgt), y = tgt,
         xout = (seq_len(n) - 0.5) / n, rule = 2)$y
}

ref_genes <- with(read.delim(ref_genes_file, stringsAsFactors = FALSE), gene[in_any_ref])

plot_hist <- function(raw, log2tpm, qn, units, ds, file) {
  raw <- raw[!is.na(raw)]
  log2tpm <- log2tpm[!is.na(log2tpm)]
  qn <- qn[!is.na(qn)]
  # The two log2(TPM + 1) panels share breaks so they can be compared; raw data is in its own units
  breaks <- seq(min(log2tpm, qn), max(log2tpm, qn), length.out = 101)
  png(file, width = 2000, height = 600, res = 120)
  par(mfrow = c(1, 3))
  hist(raw, breaks = 100, col = "grey85", border = "white",
       main = paste(ds, "raw"), xlab = units)
  hist(log2tpm, breaks = breaks, col = "grey70", border = "white",
       main = paste(ds, "log2(TPM + 1), before QN"), xlab = "log2(TPM + 1)")
  hist(qn, breaks = breaks, col = "steelblue", border = "white",
       main = paste(ds, "after QN"), xlab = "log2(TPM + 1)")
  invisible(dev.off())
}

sources <- read_sources()
source_gene_map <- function(ds) load_gene_map(sources[match(ds, sources[["Data Source Name"]]), ])

# ---- TCGA counts and gene lengths ----
counts <- load_rdata_obj(tcga_file, "TCGA_htseq_counts")
message("read ", nrow(counts), " genes x ", ncol(counts), " samples")
gencode <- read.delim(gencode_file, stringsAsFactors = FALSE)

htseq_file <- list.files(list.files(file.path(tcga_dir, "female"), full.names = TRUE)[1],
                         pattern = "\\.htseq\\.counts(|\\.txt)\\.gz$", full.names = TRUE)
ens <- read.table(gzfile(htseq_file[1]), stringsAsFactors = FALSE)[[1]]
ens <- ens[ens %in% gencode$gene_id]
gi <- gencode[match(ens, gencode$gene_id), ]
if (!identical(gi$gene_name, rownames(counts)))
  stop("Ensembl IDs from ", htseq_file[1], " do not line up with the TCGA_htseq_counts rows")

# TPM over all genes, from counts per kb of exon length
rate <- counts / (gi$exon_length / 1000)
tpm <- t(t(rate) / colSums(rate)) * 1e6
rm(rate); invisible(gc())

# ---- Standardize gene names with the TCGA gene map and collapse, keeping the highest-mean (TPM) row ----
tcga_map <- source_gene_map(tcga_source)
std <- tcga_map$std[match(rownames(counts), tcga_map$raw)]
message(sum(!is.na(std)), " of ", nrow(counts), " rows (", length(unique(std[!is.na(std)])), " of ",
        nrow(tcga_map), " ", tcga_source, " gene map names) are in the ", tcga_source, " gene map")
ord <- order(std, -rowMeans(tpm), na.last = NA)
keep <- ord[!duplicated(std[ord])]
n_std <- length(keep)
if (qn_genes == "ref") keep <- keep[std[keep] %in% ref_genes]
message("QN on ", length(keep), " of ", n_std, " standardized genes (", qn_genes, ")")

# Genes x samples (quantile normalization works on columns)
units <- "TPM"
raw <- counts[keep, , drop = FALSE]
tpm <- tpm[keep, , drop = FALSE]
log2tpm <- to_log2tpm1(tpm, units)
rownames(raw) <- rownames(log2tpm) <- std[keep]
#rm(counts, tpm); invisible(gc())
message("log2(TPM + 1) range ", paste(signif(range(log2tpm), 3), collapse = " to "))

expr_qn <- normalize.quantiles.use.target(log2tpm, target = fit_target(target, nrow(log2tpm)))
dimnames(expr_qn) <- dimnames(log2tpm)

# ---- PALOMA2 target genes ----
target_genes <- unique(source_gene_map(target_source)$std)
tcga_target_genes <- intersect(target_genes, rownames(log2tpm))
message(length(tcga_target_genes), " of ", length(target_genes), " ", target_source,
        " genes are in the TCGA QN genes")
missing_genes <- setdiff(target_genes, rownames(log2tpm))
if (length(missing_genes)) message("  not found: ", paste(missing_genes, collapse = ", "))

# ---- Histograms ----
ds <- "TCGA HTSeq"
# idx <- sample.int(length(log2tpm), min(length(log2tpm), n_hist_sample))
# plot_hist(raw = tpm[idx], log2tpm = log2tpm[idx], qn = expr_qn[idx], units = "TPM",
#          ds = paste0(ds, ", ", nrow(log2tpm), " genes,"),
#          file = file.path(hist_dir, paste0("TCGA_htseq_", qn_genes, "_all_genes_QN_histogram.png")))
plot_hist(raw = tpm, log2tpm = log2tpm, qn = expr_qn, units = "TPM",
          ds = paste0(ds, ", ", nrow(log2tpm), " genes,"),
          file = file.path(hist_dir, paste0("TCGA_htseq_", qn_genes, "_all_genes_QN_histogram.png")))

g <- match(tcga_target_genes, rownames(log2tpm))
# n <- length(g) * ncol(log2tpm)
# idx <- sample.int(n, min(n, n_hist_sample))
# plot_hist(raw = tpm[g, ][idx], log2tpm = log2tpm[g, ][idx], qn = expr_qn[g, ][idx], units = "TPM",
#          ds = paste0(ds, ", ", length(g), " ", target_source, " genes,"),
#          file = file.path(hist_dir, paste0("TCGA_htseq_", qn_genes, "_", target_source, "_genes_QN_histogram.png")))
plot_hist(raw = tpm[g, ], log2tpm = log2tpm[g, ], qn = expr_qn[g, ], units = "TPM",
          ds = paste0(ds, ", ", length(g), " ", target_source, " genes,"),
          file = file.path(hist_dir, paste0("TCGA_htseq_", qn_genes, "_", target_source, "_genes_QN_histogram.png")))
message("wrote histograms to ", hist_dir)
