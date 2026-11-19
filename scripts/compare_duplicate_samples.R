#!/usr/bin/env Rscript
# Checks whether sample IDs found in more than one data source (see duplicated_sample_ids.tsv from
# align_metadata.R) have the same expression values in each source.
# For every pair of sources sharing a sample ID, that sample's values are compared on the genes in both:
#   raw      values as stored in the source's Expression Path, genes renamed with gene_map$std and
#            collapsed to the highest-mean row as in qn_from_genemaps.R
#   log2tpm  raw values converted to log2(TPM + 1) from Preferred Expression Version, so sources stored
#            in different units (PALOMA2 log2CPM, PALOMA3 CPM) can be compared
#   qn       expr_qn from <expr_dir>/<Data Source Name>_aligned.Rdata
# Values within tol of each other count as identical (text files round differently). As a baseline,
# the sample is also correlated with the other duplicated samples of the second source (log2tpm).
# Writes to OTAv3_metadata/summary_files:
#   duplicated_sample_expression.tsv          one row per sample ID and pair of sources
#   duplicated_sample_expression_summary.tsv  one row per pair of sources
# Run from OTAv3_data after align_metadata.R: Rscript scripts/compare_duplicate_samples.R [expr_dir]
# (default OTAv3_qn_ref).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
expr_dir <- if (length(args) >= 1) args[1] else default_expr_dir

sample_meta_file <- file.path(metadata_summary_dir, "OTAv3_sample_metadata.tsv")
out_file <- file.path(metadata_summary_dir, "duplicated_sample_expression.tsv")
summary_file <- file.path(metadata_summary_dir, "duplicated_sample_expression_summary.tsv")
tol <- 1e-6

# Raw values (samples x standardized genes) of the given samples. Samples are picked by ID, so
# source_opts$keep is not needed.
read_raw <- function(row, samples) {
  ds <- row[["Data Source Name"]]
  path <- resolve_path(row[["Expression Path"]])
  if (is.na(path)) stop("file not found: ", row[["Expression Path"]])
  m <- read_source(path, source_opts[[ds]])$mat
  gene_map <- load_gene_map(row)
  if (nrow(gene_map) != nrow(m)) stop(ds, ": gene map has ", nrow(gene_map), " genes but the file has ", nrow(m))
  colnames(m) <- trimws(colnames(m))
  x <- collapse_genes(m, gene_map$std)
  x[rownames(x) %in% samples, !is.na(colnames(x)) & colnames(x) != "", drop = FALSE]
}

# ---- Duplicated sample IDs ----
sample_meta <- fread(sample_meta_file, select = c("sample_id", "data_source"), colClasses = "character",
                     data.table = FALSE)
dup_ids <- unique(sample_meta$sample_id[duplicated(sample_meta$sample_id)])
if (!length(dup_ids)) {
  message("No sample IDs appear in more than one data source")
  quit(save = "no")
}
dup <- sample_meta[sample_meta$sample_id %in% dup_ids, ]
dup_sources <- unique(dup$data_source)
message(length(dup_ids), " sample IDs in more than one of: ", paste(dup_sources, collapse = ", "))

# ---- Expression of the duplicated samples in each source ----
sources <- read_sources()
expr <- list()
for (ds in dup_sources) {
  message("== ", ds)
  row <- sources[match(ds, sources[["Data Source Name"]]), ]
  samples <- dup$sample_id[dup$data_source == ds]
  raw <- read_raw(row, samples)
  units <- source_units(row)
  qn <- load_rdata_obj(rdata_file(expr_dir, row, "_aligned.Rdata"), "expr_qn")
  qn <- qn[rownames(qn) %in% samples, , drop = FALSE]
  message("  ", nrow(raw), " of ", length(samples), " samples in the raw file (units '", units, "'), ",
          nrow(qn), " in expr_qn")
  expr[[ds]] <- list(raw = raw, log2tpm = to_log2tpm1(raw, units), qn = qn, units = units)
  invisible(gc())
}

# ---- Compare each sample between each pair of sources ----
compare <- function(a, b, id, scale) {
  genes <- intersect(colnames(a), colnames(b))
  if (!id %in% rownames(a) || !id %in% rownames(b) || !length(genes))
    return(setNames(c(0, NA, NA, NA), paste0(scale, c("_n_genes", "_n_identical", "_max_abs_diff", "_cor"))))
  x <- a[id, genes]
  y <- b[id, genes]
  ok <- !is.na(x) & !is.na(y)
  d <- abs(x[ok] - y[ok])
  setNames(c(sum(ok), sum(d <= tol), if (any(ok)) max(d) else NA, if (sum(ok) > 2) cor(x[ok], y[ok]) else NA),
           paste0(scale, c("_n_genes", "_n_identical", "_max_abs_diff", "_cor")))
}

# Baseline for the correlations: log2(TPM + 1) correlation of the sample in a with every duplicated
# sample in b. If the same ID is no closer than the other IDs, the two are probably different samples.
cor_to_all <- function(a, b, id) {
  genes <- intersect(colnames(a), colnames(b))
  if (!id %in% rownames(a) || !length(genes)) return(numeric(0))
  drop(cor(a[id, genes], t(b[, genes, drop = FALSE]), use = "pairwise.complete.obs"))
}

rows <- list()
for (id in dup_ids) {
  ds_id <- sort(dup$data_source[dup$sample_id == id])
  for (p in combn(ds_id, 2, simplify = FALSE)) {
    a <- expr[[p[1]]]
    b <- expr[[p[2]]]
    vals <- c(compare(a$raw, b$raw, id, "raw"), compare(a$log2tpm, b$log2tpm, id, "log2tpm"),
              compare(a$qn, b$qn, id, "qn"))
    cors <- cor_to_all(a$log2tpm, b$log2tpm, id)
    other <- cors[names(cors) != id]
    rows[[length(rows) + 1]] <- data.frame(sample_id = id, source_1 = p[1], source_2 = p[2],
                                           units_1 = a$units, units_2 = b$units, t(vals),
                                           log2tpm_cor_other_ids = if (length(other)) median(other) else NA,
                                           same_id_best_match = id %in% names(cors) && length(other) > 0 &&
                                             cors[[id]] > max(other),
                                           check.names = FALSE)
  }
}
res <- do.call(rbind, rows)

# Identical on a scale = every shared gene within tol
same <- function(scale) res[[paste0(scale, "_n_genes")]] > 0 &
  res[[paste0(scale, "_n_identical")]] == res[[paste0(scale, "_n_genes")]]
res$verdict <- ifelse(same("raw"), "identical raw",
               ifelse(same("log2tpm"), "identical after unit conversion",
               ifelse(same("qn"), "identical after QN only", "different")))
res <- res[order(res$source_1, res$source_2, res$sample_id), ]
write.table(res, out_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- Summary per pair of sources ----
res$pair <- paste(res$source_1, res$source_2, sep = " vs ")
summ <- do.call(rbind, lapply(split(res, res$pair), function(r) data.frame(
  sources = r$pair[1],
  n_sample_ids = nrow(r),
  n_genes = median(r$raw_n_genes),
  identical_raw = sum(r$raw_n_genes > 0 & r$raw_n_identical == r$raw_n_genes),
  identical_log2tpm = sum(r$log2tpm_n_genes > 0 & r$log2tpm_n_identical == r$log2tpm_n_genes),
  identical_qn = sum(r$qn_n_genes > 0 & r$qn_n_identical == r$qn_n_genes),
  median_log2tpm_max_diff = signif(median(r$log2tpm_max_abs_diff), 3),
  median_log2tpm_cor = signif(median(r$log2tpm_cor), 3),
  median_log2tpm_cor_other_ids = signif(median(r$log2tpm_cor_other_ids), 3),
  same_id_best_match = sum(r$same_id_best_match),
  check.names = FALSE)))
write.table(summ, summary_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
print(summ, row.names = FALSE)
message("Wrote ", nrow(res), " sample comparisons to ", out_file, " and the summary to ", summary_file)
