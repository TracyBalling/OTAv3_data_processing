#!/usr/bin/env Rscript
# Builds the inputs for one Cellixv11 run from the OTAv3_qn_ref *_aligned.Rdata files (expr_qn, samples x
# genes) and their rows of the OTAv3 metadata (meta_file, OTAv3_meta.tsv).
# Called by submit_Cellixv11_ref_Tempus_all.sh inside the cellix docker image (which has R).
#
# Cellix wants combined_qn (genes x samples) and an annotation csv (index sample_id) with a "cohort" column,
# so this writes <out_prefix>.Rdata (combined_qn) and <out_prefix>.annotation.csv, restricted to the genes
# shared by all the samples, plus <out_prefix>.input_info.tsv (sample and gene counts, and the genes and samples
# affected by missing values).
#
# Usage: Rscript prep_cellixv11_input.R mode=<mode> data_dir=<dir> meta_file=<file> <other arguments>
# Every argument is written name=value (no spaces around "="). The modes and their arguments:
#   mode=combine   Combines the samples of the Rdata files in files (comma separated; relative to data_dir or absolute
#                  paths) into one combined_qn. The files are *_aligned.Rdata files or Cellix-corrected *_corrected.Rdata
#                  files (expr_qn, samples x genes, from post_cellixv11_process.R). Also out_prefix (the path and name
#                  start of the output files) and optionally ref_label.
#                  The cohort of a sample is, in order: the label of its file (written <file>=<label> in files), else
#                  ref_label if it is given, else its data source (Data Source Name); the original Cohort is kept as
#                  original_cohort. A sample whose ID is in an earlier file is dropped (the first file wins), and
#                  only the genes with a value in every sample of all the files are kept.
#   mode=data_sources  prints "<Data_Source><tab><file>" for each of files (relative to data_dir), the Data_Source
#                  of the samples in each aligned file
# Arguments for all modes: data_dir (directory of the aligned files), meta_file (OTAv3_meta.tsv).
#
# Example (the reference is Tempus and the corrected DMC26Q3 cell line, both labeled Tempus; the target is the Champions
# PDX data, which keeps its data source as its cohort; writes /work/inputs/green/Champions_PDX_Altius_v20250428.Rdata,
# .annotation.csv and .input_info.tsv):
#   Rscript prep_cellixv11_input.R mode=combine \
#     data_dir=/data/OTAv3_qn_ref meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv \
#     out_prefix=/work/inputs/green/Champions_PDX_Altius_v20250428 \
#     files=green/Tempus_PanCan_2026_aligned.Rdata=Tempus,/work/output/green/DMC26Q3_cell_line_corrected.Rdata=Tempus,green/Champions_PDX_Altius_v20250428_aligned.Rdata

args <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(sub("^[^=]*=", "", args)), sub("=.*$", "", args))
arg <- function(k, default = NULL) if (!is.null(opt[[k]]) && nzchar(opt[[k]])) opt[[k]] else default
split_files <- function(x) strsplit(x, ",", fixed = TRUE)[[1]]

meta_file <- arg("meta_file")
data_dir <- arg("data_dir")
out_prefix <- arg("out_prefix")
ref_label <- arg("ref_label")  # NULL: the samples keep their data sources as cohorts
mode <- arg("mode", "combine")

# OTAv3_meta.tsv: one row per sample of all the data sources, so sample IDs must be unique
all_meta <- read.delim(meta_file, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
if (anyDuplicated(all_meta$Sample_ID)) stop("duplicated Sample_ID in ", meta_file)

# Files are relative to data_dir unless they are absolute paths
data_path <- function(f) if (startsWith(f, "/")) f else file.path(data_dir, f)

# genes x samples matrix and annotation for one aligned (or Cellix-corrected) Rdata file
load_source <- function(f) {
  e <- new.env()
  load(data_path(f), e)
  mat <- t(e$expr_qn)
  meta <- all_meta[match(colnames(mat), all_meta$Sample_ID), ]
  if (anyNA(meta$Sample_ID)) stop(sum(is.na(meta$Sample_ID)), " samples of ", f, " are not in ", meta_file)
  meta$Tissue_Origin[is.na(meta$Tissue_Origin) | meta$Tissue_Origin == ""] <- "Unknown"
  annot <- data.frame(sample_id = meta$Sample_ID, original_cohort = meta$Cohort, Data_Source = meta$Data_Source,
                      Tissue_Origin = meta$Tissue_Origin, Sample_Type = meta$Sample_Type,
                      Clinical_PreClinical = meta$Clinical_PreClinical, Tumor_Normal = meta$Tumor_Normal,
                      stringsAsFactors = FALSE)
  list(mat = mat, annot = annot)
}

if (mode == "data_sources") {
  # Aligned files are named <Data_Source with other characters as "_">_aligned.Rdata (safe_name in otav3_common.R)
  ds_all <- unique(all_meta$Data_Source)
  ds_file <- gsub("[^A-Za-z0-9._-]+", "_", ds_all)
  for (f in split_files(arg("files"))) {
    ds <- ds_all[ds_file == sub("_aligned.Rdata$", "", basename(f))]
    if (length(ds) != 1) stop(f, ": no single Data_Source in ", meta_file, " matches its file name")
    cat(ds, f, sep = "\t"); cat("\n")
  }
  quit(save = "no")
}

# files: "<path>" or "<path>=<label>" items; the cohort of a file's samples is its label, else ref_label, else
# their data source
items <- split_files(arg("files", ""))
file_path <- sub("=[^=]*$", "", items)
file_label <- ifelse(grepl("=", items, fixed = TRUE), sub("^.*=", "", items), NA_character_)
if (!length(items)) stop("no files")

sources <- lapply(seq_along(file_path), function(k) {
  source_data <- load_source(file_path[k])
  source_data$annot$cohort <- if (!is.na(file_label[k])) file_label[k] else if (!is.null(ref_label)) ref_label else source_data$annot$Data_Source
  source_data
})
# A sample already in an earlier file is the same sample: the first file wins
seen <- character(0)
n_samp_dropped <- 0
for (k in seq_along(sources)) {
  dup <- sources[[k]]$annot$sample_id %in% seen
  n_samp_dropped <- n_samp_dropped + sum(dup)
  sources[[k]]$mat <- sources[[k]]$mat[, !dup, drop = FALSE]
  sources[[k]]$annot <- sources[[k]]$annot[!dup, ]
  seen <- c(seen, sources[[k]]$annot$sample_id)
}
shared_genes <- Reduce(intersect, lapply(sources, function(source_data) rownames(source_data$mat)))
n_gn_shared <- length(shared_genes)
# samples with a missing value in any shared gene (they are kept; the genes with missing values are dropped)
n_samp_with_missing <- sum(vapply(sources, function(source_data)
  sum(colSums(is.na(source_data$mat[shared_genes, , drop = FALSE])) > 0), integer(1)))
# some sources have blank cells (Champions PDX: ~2200 genes blank in a block of samples); Cellix rejects NaNs,
# so keep only the genes with a value in every sample
genes <- shared_genes
for (source_data in sources) genes <- genes[complete.cases(source_data$mat[genes, , drop = FALSE])]
n_gn_missing <- n_gn_shared - length(genes)
cat("dropped", n_gn_missing, "of", n_gn_shared, "shared genes with missing values;",
    n_samp_with_missing, "samples with missing values in the shared genes;",
    n_samp_dropped, "samples dropped (already in an earlier file)\n")
combined_qn <- do.call(cbind, lapply(sources, function(source_data) source_data$mat[genes, , drop = FALSE]))
annot <- do.call(rbind, lapply(sources, `[[`, "annot"))

stopifnot(identical(colnames(combined_qn), annot$sample_id))
rownames(annot) <- annot$sample_id
# Cellix converts combined_qn with pandas2ri.rpy2py, which needs a data.frame (a matrix comes back as an ndarray)
combined_qn <- as.data.frame(combined_qn)
save(combined_qn, file = paste0(out_prefix, ".Rdata"))
write.csv(annot[, names(annot) != "sample_id"], paste0(out_prefix, ".annotation.csv"), quote = TRUE)
write.table(data.frame(n_samples = ncol(combined_qn), n_samp_dropped = n_samp_dropped, n_gn_shared = n_gn_shared,
                       n_gn_missing = n_gn_missing, n_samp_with_missing = n_samp_with_missing,
                       n_genes = nrow(combined_qn)),
            paste0(out_prefix, ".input_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out_prefix, ":", ncol(combined_qn), "samples,", nrow(combined_qn), "genes\n")
