#!/usr/bin/env Rscript
# Builds the inputs for one Cellixv11 run from the OTAv3_qn_ref *_aligned.Rdata files (expr_qn, samples x
# genes) and their rows of the OTAv3 metadata (meta_file, OTAv3_meta.tsv).
# Called by submit_Cellixv11_ref_Tempus_all.sh inside the cellix docker image (which has R).
#
# Cellix wants combined_qn (genes x samples) and an annotation csv (index sample_id) with a "cohort" column,
# so this writes <out_prefix>.Rdata (combined_qn) and <out_prefix>.annotation.csv, restricted to the genes
# shared by the reference and target, plus <out_prefix>.input_info.tsv (sample and gene counts).
#
# Usage (key=value arguments; files are relative to data_dir, comma separated):
#   mode=pair      reference = ref_files (whole files, every sample labeled ref_label), or an existing
#                  combined_qn (ref_rdata) with its annotation (ref_annotation);
#                  target = all samples of target_files
#   mode=ref_plus  reference = ref_files (Tempus) + the Cellix-corrected samples (corrected_csv, samples x genes)
#                  of corrected_files, both labeled ref_label.  The result is the reference for all other cohorts.
# The cohort of every sample is its data source (Data Source Name); the original Cohort is kept as original_cohort.
#   mode=data_sources  prints "<Data_Source><tab><file>" for each of files (relative to data_dir), the Data_Source
#                  of the samples in each aligned file
# Other keys: data_dir, meta_file, out_prefix, ref_label, mnn_subset_cohort, mnn_subset_tumor_normal,
#   mnn_subset_out (writes the target samples of that cohort and Tumor_Normal for --mnn_subset)

args <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(sub("^[^=]*=", "", args)), sub("=.*$", "", args))
arg <- function(k, default = NULL) if (!is.null(opt[[k]]) && nzchar(opt[[k]])) opt[[k]] else default
split_files <- function(x) strsplit(x, ",", fixed = TRUE)[[1]]

meta_file <- arg("meta_file")
data_dir <- arg("data_dir")
out_prefix <- arg("out_prefix")
ref_label <- arg("ref_label", "Tempus")
mode <- arg("mode", "pair")

# OTAv3_meta.tsv: one row per sample of all the data sources, so sample IDs must be unique
all_meta <- read.delim(meta_file, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
if (anyDuplicated(all_meta$Sample_ID)) stop("duplicated Sample_ID in ", meta_file)

# genes x samples matrix and annotation for one aligned Rdata file
load_source <- function(f) {
  e <- new.env()
  load(f, e)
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

load_sources <- function(files) {
  s <- lapply(files, load_source)
  genes <- Reduce(intersect, lapply(s, function(x) rownames(x$mat)))
  list(mat = do.call(cbind, lapply(s, function(x) x$mat[genes, , drop = FALSE])),
       annot = do.call(rbind, lapply(s, `[[`, "annot")))
}

if (mode == "ref_plus") {
  ref <- load_sources(file.path(data_dir, split_files(arg("ref_files"))))
  ref$annot$cohort <- ref_label
  cor <- t(as.matrix(read.csv(arg("corrected_csv"), row.names = 1, check.names = FALSE)))
  genes <- intersect(rownames(ref$mat), rownames(cor))
  cor <- cor[genes, , drop = FALSE]
  cs <- load_sources(file.path(data_dir, split_files(arg("corrected_files"))))
  cs$annot <- cs$annot[match(colnames(cor), cs$annot$sample_id), ]
  cs$annot$cohort <- ref_label
  combined_qn <- cbind(ref$mat[genes, ], cor)
  annot <- rbind(ref$annot, cs$annot)
  n_ref <- ncol(ref$mat); n_target <- ncol(cor); n_dropped <- 0
} else {
  if (!is.null(arg("ref_rdata"))) {
    e <- new.env()
    load(arg("ref_rdata"), e)
    ra <- read.csv(arg("ref_annotation"), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
    ref <- list(mat = as.matrix(e$combined_qn), annot = cbind(sample_id = rownames(ra), ra, stringsAsFactors = FALSE))
  } else {
    ref <- load_sources(file.path(data_dir, split_files(arg("ref_files"))))
    ref$annot$cohort <- ref_label
  }
  tgt <- load_sources(file.path(data_dir, split_files(arg("target_files"))))
  # samples already in the reference are the same sample: keep the reference copy
  dup_ref <- tgt$annot$sample_id %in% ref$annot$sample_id
  tgt$mat <- tgt$mat[, !dup_ref, drop = FALSE]
  tgt$annot <- tgt$annot[!dup_ref, ]
  # IDs repeated between target sources are made unique with the data source
  dup_tgt <- duplicated(tgt$annot$sample_id) | duplicated(tgt$annot$sample_id, fromLast = TRUE)
  tgt$annot$sample_id[dup_tgt] <- paste(tgt$annot$sample_id[dup_tgt], tgt$annot$Data_Source[dup_tgt], sep = "|")
  colnames(tgt$mat) <- tgt$annot$sample_id
  tgt$annot$cohort <- tgt$annot$Data_Source
  genes <- intersect(rownames(ref$mat), rownames(tgt$mat))
  combined_qn <- cbind(ref$mat[genes, , drop = FALSE], tgt$mat[genes, , drop = FALSE])
  cols <- intersect(names(ref$annot), names(tgt$annot))
  annot <- rbind(ref$annot[, cols], tgt$annot[, cols])
  n_ref <- ncol(ref$mat); n_target <- ncol(tgt$mat); n_dropped <- sum(dup_ref)
  if (!is.null(arg("mnn_subset_cohort"))) {
    sub <- tgt$annot$sample_id[tgt$annot$original_cohort == arg("mnn_subset_cohort") &
                                 tgt$annot$Tumor_Normal == arg("mnn_subset_tumor_normal", "Tumor")]
    writeLines(sub, arg("mnn_subset_out"))
  }
}

stopifnot(identical(colnames(combined_qn), annot$sample_id))
rownames(annot) <- annot$sample_id
# Cellix converts combined_qn with pandas2ri.rpy2py, which needs a data.frame (a matrix comes back as an ndarray)
combined_qn <- as.data.frame(combined_qn)
save(combined_qn, file = paste0(out_prefix, ".Rdata"))
write.csv(annot[, names(annot) != "sample_id"], paste0(out_prefix, ".annotation.csv"), quote = TRUE)
write.table(data.frame(n_ref_samples = n_ref, n_target_samples = n_target,
                       n_target_dup_in_ref_dropped = n_dropped, n_genes = nrow(combined_qn)),
            paste0(out_prefix, ".input_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out_prefix, ":", n_ref, "ref +", n_target, "target samples,", nrow(combined_qn), "genes\n")
