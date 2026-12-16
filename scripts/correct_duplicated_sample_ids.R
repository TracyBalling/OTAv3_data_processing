#!/usr/bin/env Rscript
# Makes sample IDs unique across data sources. The data sources named in duplicated_sample_ids.tsv
# (align_metadata.R; its data_sources column holds "|"-separated combinations of sources that share
# sample IDs) have every sample ID renamed to <Data Source Name>_<original sample ID> in:
#   <expr_dir>/<green|red>/<Data Source Name>_aligned.Rdata       rownames of expr_qn
#   OTAv3_metadata/<green|red>/<Data Source Name>_metadata.tsv    Sample_ID column
#   OTAv3_metadata/summary_files/OTAv3_meta.tsv                   Sample_ID of the source's rows
# All of a listed source's samples are renamed, not just the duplicated ones, so its IDs are consistent.
# The files are rewritten in place. All checks are done before anything is written: each metadata file's
# Sample_ID must match its expression file's rownames, in the same order. A source whose IDs already start
# with <Data Source Name>_ in all three files is skipped, so the script can be run again safely.
# Rerunning align_metadata.R afterwards would match the metadata files' raw IDs to the renamed
# expression IDs, so run this script after align_metadata.R and the compare_*.R scripts.
# Run from OTAv3_data: Rscript scripts/correct_duplicated_sample_ids.R [expr_dir] (default OTAv3_qn_ref).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
expr_dir <- if (length(args) >= 1) args[1] else default_expr_dir

dup_file <- file.path(metadata_summary_dir, "duplicated_sample_ids.tsv")
meta_file <- file.path(metadata_summary_dir, "OTAv3_meta.tsv")

new_id <- function(ds, id) paste0(ds, "_", id)
is_renamed <- function(ds, ids) all(startsWith(ids, paste0(ds, "_")))

# ---- Data sources with duplicated sample IDs ----
dup <- read.delim(dup_file, colClasses = "character")
dup_sources <- unique(trimws(unlist(strsplit(dup$data_sources, "|", fixed = TRUE))))
message("Data sources with duplicated sample IDs: ", paste(dup_sources, collapse = ", "))

sources <- read_sources()
unknown <- setdiff(dup_sources, sources[["Data Source Name"]])
if (length(unknown)) stop("not in ", sources_file, ": ", paste(unknown, collapse = ", "))

sample_meta <- fread(meta_file, colClasses = "character", data.table = FALSE)
if (!all(c("Sample_ID", "Data_Source") %in% names(sample_meta)))
  stop(meta_file, " needs Sample_ID and Data_Source columns")

# ---- Read and check everything before writing ----
work <- list()
for (ds in dup_sources) {
  row <- sources[match(ds, sources[["Data Source Name"]]), ]
  expr_file <- rdata_file(expr_dir, row, "_aligned.Rdata")
  src_meta_file <- rdata_file(metadata_dir, row, "_metadata.tsv")
  if (!file.exists(expr_file)) stop(ds, ": no aligned expression file ", expr_file)
  if (!file.exists(src_meta_file)) stop(ds, ": no metadata file ", src_meta_file)

  e <- new.env()
  load(expr_file, envir = e)
  expr_ids <- rownames(e$expr_qn)
  src_meta <- fread(src_meta_file, colClasses = "character", data.table = FALSE)
  in_meta <- which(sample_meta$Data_Source == ds)

  done <- c(expression = is_renamed(ds, expr_ids), metadata = is_renamed(ds, src_meta$Sample_ID),
            OTAv3_meta = length(in_meta) > 0 && is_renamed(ds, sample_meta$Sample_ID[in_meta]))
  if (all(done)) { message("== ", ds, ": already renamed, skipped"); next }
  if (any(done)) stop(ds, ": IDs already renamed in only some files (", paste(names(done)[done], collapse = ", "), ")")

  if (!identical(src_meta$Sample_ID, expr_ids))
    stop(ds, ": Sample_ID of ", src_meta_file, " does not match the rownames of expr_qn in ", expr_file)
  if (!setequal(sample_meta$Sample_ID[in_meta], expr_ids))
    stop(ds, ": Sample_ID of its ", length(in_meta), " rows in ", meta_file, " does not match the expression samples")
  message("== ", ds, ": ", length(expr_ids), " samples")
  work[[ds]] <- list(e = e, expr_file = expr_file, src_meta = src_meta, src_meta_file = src_meta_file, in_meta = in_meta)
}

# ---- Rename and write ----
for (ds in names(work)) {
  w <- work[[ds]]
  rownames(w$e$expr_qn) <- new_id(ds, rownames(w$e$expr_qn))
  save(list = ls(w$e), file = w$expr_file, envir = w$e)
  w$src_meta$Sample_ID <- new_id(ds, w$src_meta$Sample_ID)
  fwrite(w$src_meta, w$src_meta_file, na = "", sep = "\t")
  sample_meta$Sample_ID[w$in_meta] <- new_id(ds, sample_meta$Sample_ID[w$in_meta])
  message("  renamed ", ds, ": ", rownames(w$e$expr_qn)[1], ", ...")
}
if (length(work)) fwrite(sample_meta, meta_file, na = "", sep = "\t")

n_dup <- length(unique(sample_meta$Sample_ID[duplicated(sample_meta$Sample_ID)]))
message("Sample IDs still in more than one data source in ", basename(meta_file), ": ", n_dup)
