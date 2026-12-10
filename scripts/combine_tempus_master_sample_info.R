#!/usr/bin/env Rscript
# Combines the most recent master_sample_info*.csv of each Pfizer_* TEMPUS dataset into one file and
# checks its sample IDs against the TEMPUS PanCan cancer-cell-specific Log2TPM matrix (InstaPrism CSE).
# For each dataset, one file is used: the most recent in Pfizer_QC_ingest, or in
# Pfizer_Advanced_Molecular_Data_Package only if Pfizer_QC_ingest has none. Subdirectories of these
# (archive/, ready2rm/) are not searched. The most recent file is the one with the latest date in its name
# (vYYYYMMDD or YYYYMMDD; file modification date if none); a dated file wins over an undated one from the
# same date. Samples missing from the file used are left out, not filled in from the other directory.
# Each file's sample IDs are in sample_id, or ID for files without sample_id (Pfizer_mBC-CDK4-6, whose
# IDs are <patient_id>_Pre/_Post as in the Log2TPM matrix).
# Only rows with an RNA analysis ID (rna_analysis_id, or RNASeq_analysis_id in Pfizer_mBC-CDK4-6) are
# kept; files with neither column (Pfizer_Prostate-PARPi, DNA only) keep no rows.
# Prints:
#   the files used and the number of rows with an RNA analysis ID
#   the number of datasets each column is in
#   per dataset, the number of sample IDs found / not found in the Log2TPM matrix
#   the number of Log2TPM samples not found in any of the files
#   the same for the OTAv2 sample metadata (otav2_tsv_file; sample IDs in its first, unnamed column):
#   per file, the number of sample IDs found / not found, the OTAv2 cohort (tempus.cohort, else
#   cohort) of those found, and the number of OTAv2 Tempus samples not found in any of the files
#   the number of sample IDs shared by more than one file, per pair and per combination of files
# Writes to OTAv3_metadata:
#   master_sample_info.Pfizer_TEMPUS_combined.csv  every kept row of the files (all columns, as text;
#     empty where a file lacks the column) after the columns dataset, source_file (the row's file),
#     master_sample_id (the sample ID used above), master_rna_analysis_id, in_log2tpm and in_otav2. Sample IDs in both
#     Pfizer_ADC and Pfizer_UT_2026 keep only the Pfizer_UT_2026 row (drop_shared), so that each sample
#     ID has one row.
#   master_sample_info.Pfizer_TEMPUS_columns.tsv  each column of the files (rows; those in the most datasets
#     first), the number of datasets it is in and whether each dataset (columns) has it.
# Run from OTAv3_data: Rscript scripts/combine_tempus_master_sample_info.R

source("scripts/otav3_common.R")
# Wide enough to print the pairwise table without wrapping
options(width = 250)

tempus_dir <- "/LJ/CompBio2/share/data/omics/TEMPUS"
# In order of preference: the second is used only if the first has no master_sample_info*.csv.
# Samples missing from the file used are excluded, not taken from the other directory.
master_subdirs <- c("Pfizer_Advanced_Molecular_Data_Package")#, "Pfizer_QC_ingest")
log2tpm_file <- file.path(tempus_dir, "PanCancer_Analysis/InstaPrism/CSE/TEMPUS_PanCan_UT2026_PancanKRASi_SpatialPilotQ126/Log2TPM/V2",
                          "Cancer_cell_specific_expression.Log2TPM.InstaPrism.TEMPUS.PanCan.UT2026.PancanKRASi.SpatialPilotQ126_deconv_by_pancan.d4c.cca.v2.sex.chr.included.txt")
otav2_tsv_file <- "/LJ/CompBio2/work/ballit03/data/OTAv2_sample_metadata_20260320.tsv"
id_cols <- c("sample_id", "ID")
rna_id_cols <- c("rna_analysis_id", "RNASeq_analysis_id")
# Dataset whose rows are dropped from the combined file (name) for sample IDs also in another dataset (value)
drop_shared <- c(Pfizer_ADC = "Pfizer_UT_2026")
out_file <- file.path(metadata_dir, "master_sample_info.Pfizer_TEMPUS_combined.csv")
columns_file <- file.path(metadata_dir, "master_sample_info.Pfizer_TEMPUS_columns.tsv")

# ---- 1) Most recent master_sample_info*.csv per dataset, from the first of master_subdirs that has one ----
file_date <- function(p) {
  d <- as.Date(sub("^master_sample_info\\.v?([0-9]{8}).*$", "\\1", basename(p)), format = "%Y%m%d")
  ifelse(is.na(d), as.Date(file.mtime(p)), d)
}

most_recent <- function(dir) {
  fs <- list.files(dir, pattern = "^master_sample_info.*\\.csv$", full.names = TRUE)
  if (!length(fs)) return(NA_character_)
  dated <- grepl("^master_sample_info\\.v?[0-9]{8}", basename(fs))
  fs[order(-file_date(fs), !dated)][1]
}

# Per dataset, one file: from the first of master_subdirs that has one (NA if none does)
datasets <- basename(Sys.glob(file.path(tempus_dir, "Pfizer_*")))
master_files <- vapply(setNames(datasets, datasets), function(ds) {
  fs <- vapply(file.path(tempus_dir, ds, master_subdirs), most_recent, character(1), USE.NAMES = FALSE)
  fs[!is.na(fs)][1]
}, character(1))
for (ds in names(master_files)[is.na(master_files)]) message("No master_sample_info*.csv for ", ds)
master_files <- master_files[!is.na(master_files)]
message("Most recent master_sample_info file per dataset (", paste(master_subdirs, collapse = ", else "), "):")
for (ds in names(master_files))
  message(sprintf("  %-26s %s", ds, sub(paste0(tempus_dir, "/"), "", master_files[[ds]], fixed = TRUE)))

# All columns as text, since the same column can hold numbers in one file and text in another.
# The first, unnamed column (row names when the file was written from R) is dropped.
read_master <- function(p) {
  m <- fread(p, colClasses = "character", data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  if (names(m)[1] %in% c("", "V1")) m <- m[, -1, drop = FALSE]
  m
}

# Columns added to each file's rows ahead of its own
added_cols <- c("source_file", "master_sample_id", "master_rna_analysis_id")
with_ids <- function(m, p) {
  id_col <- intersect(id_cols, names(m))[1]
  if (is.na(id_col)) stop("No ", paste(id_cols, collapse = " or "), " column in ", p)
  rna_col <- intersect(rna_id_cols, names(m))[1]
  data.frame(source_file = rep(p, nrow(m)), master_sample_id = trimws(m[[id_col]]),
             master_rna_analysis_id = if (is.na(rna_col)) rep(NA_character_, nrow(m)) else trimws(m[[rna_col]]),
             m, check.names = FALSE, stringsAsFactors = FALSE)
}

raw <- lapply(master_files, function(p) with_ids(read_master(p), p))

# Columns (rows, those in the most datasets first) by dataset (columns)
file_cols <- lapply(raw, function(m) setdiff(names(m), added_cols))
all_cols <- unique(unlist(file_cols))
col_tab <- data.frame(column = all_cols, vapply(file_cols, function(x) all_cols %in% x, logical(length(all_cols))),
                      check.names = FALSE)
col_tab <- data.frame(column = col_tab$column, n_files = rowSums(col_tab[, -1, drop = FALSE]), col_tab[, -1, drop = FALSE],
                      check.names = FALSE)
col_tab <- col_tab[order(-col_tab$n_files), ]
fwrite(col_tab, columns_file, sep = "\t")
message("\n", length(all_cols), " columns; number of columns by the number of datasets they are in:")
print(table(n_files = col_tab$n_files))
message("Columns in all ", length(raw), " datasets: ",
        paste(col_tab$column[col_tab$n_files == length(raw)], collapse = ", "))
message("Wrote ", columns_file)

# Rows with an RNA analysis ID
message("\nRows with an RNA analysis ID:")
master <- lapply(names(raw), function(ds) {
  m <- raw[[ds]]
  keep <- !is.na(m$master_rna_analysis_id) & m$master_rna_analysis_id != ""
  message(sprintf("  %-26s %5d of %5d rows%s", ds, sum(keep), nrow(m),
                  if (all(is.na(m$master_rna_analysis_id))) paste0(" (no ", paste(rna_id_cols, collapse = " or "), " column)")
                  else ""))
  data.frame(dataset = rep(ds, sum(keep)), m[keep, , drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
})
names(master) <- names(raw)

# ---- 2) Sample IDs found in the Log2TPM matrix ----
# The header line holds the sample IDs only (no column name for the gene column)
log2tpm_ids <- strsplit(readLines(log2tpm_file, n = 1), "\t")[[1]]
log2tpm_ids <- log2tpm_ids[log2tpm_ids != ""]
message("\n", length(log2tpm_ids), " samples (", length(unique(log2tpm_ids)), " unique) in ", basename(log2tpm_file))

ids_by_file <- lapply(master, function(m) unique(m$master_sample_id[!is.na(m$master_sample_id) & m$master_sample_id != ""]))
match_tab <- data.frame(dataset = names(master),
                        file = basename(master_files),
                        n_rows_all = vapply(raw, nrow, integer(1)),
                        n_rows_rna = vapply(master, nrow, integer(1)),
                        n_sample_ids = lengths(ids_by_file),
                        n_in_log2tpm = vapply(ids_by_file, function(x) sum(x %in% log2tpm_ids), integer(1)),
                        row.names = NULL)
match_tab$n_not_in_log2tpm <- match_tab$n_sample_ids - match_tab$n_in_log2tpm
message("Sample IDs (unique per file) found / not found in the Log2TPM matrix:")
print(match_tab, row.names = FALSE)

all_master_ids <- unique(unlist(ids_by_file))
not_in_master <- setdiff(log2tpm_ids, all_master_ids)
message("\n", length(not_in_master), " of ", length(unique(log2tpm_ids)),
        " Log2TPM samples are not in any master_sample_info file")
if (length(not_in_master)) message("  e.g. ", paste(head(not_in_master, 5), collapse = ", "))

# ---- 2b) Sample IDs found in the OTAv2 sample metadata ----
# The header has no name for the first column (sample IDs, written as row names), which fread warns about
otav2 <- suppressWarnings(fread(otav2_tsv_file, colClasses = "character", data.table = FALSE, showProgress = FALSE))
otav2_ids <- trimws(otav2[[1]])
otav2_cohort <- ifelse(is.na(otav2$tempus.cohort) | otav2$tempus.cohort == "", otav2$cohort, otav2$tempus.cohort)
message("\n", length(otav2_ids), " samples (", length(unique(otav2_ids)), " unique, ", sum(otav2$cohort == "Tempus"),
        " in cohort Tempus) in ", basename(otav2_tsv_file))

otav2_tab <- match_tab[, c("dataset", "file", "n_rows_all", "n_rows_rna", "n_sample_ids")]
otav2_tab$n_in_otav2 <- vapply(ids_by_file, function(x) sum(x %in% otav2_ids), integer(1))
otav2_tab$n_not_in_otav2 <- otav2_tab$n_sample_ids - otav2_tab$n_in_otav2
message("Sample IDs (unique per file) found / not found in the OTAv2 sample metadata:")
print(otav2_tab, row.names = FALSE)

# OTAv2 cohort of the sample IDs found, per file
found <- data.frame(dataset = rep(names(ids_by_file), lengths(ids_by_file)), id = unlist(ids_by_file))
found <- found[found$id %in% otav2_ids, ]
if (nrow(found)) {
  message("OTAv2 cohort (tempus.cohort, else cohort) of the sample IDs found:")
  print(table(dataset = found$dataset, otav2_cohort = otav2_cohort[match(found$id, otav2_ids)]))
}

otav2_tempus_ids <- unique(otav2_ids[otav2$cohort == "Tempus"])
not_in_master <- setdiff(otav2_tempus_ids, all_master_ids)
message("\n", length(not_in_master), " of ", length(otav2_tempus_ids),
        " OTAv2 Tempus samples are not in any master_sample_info file")
if (length(not_in_master)) message("  e.g. ", paste(head(not_in_master, 5), collapse = ", "))

combined <- as.data.frame(rbindlist(master, fill = TRUE))
# Sample IDs in both files of a drop_shared pair keep only the second file's row
for (ds in names(drop_shared)) {
  drop <- combined$dataset == ds & combined$master_sample_id %in% ids_by_file[[drop_shared[[ds]]]]
  message("\nDropped ", sum(drop), " ", ds, " rows whose sample IDs are also in ", drop_shared[[ds]])
  combined <- combined[!drop, ]
}
n_dup <- sum(duplicated(combined$master_sample_id))
if (n_dup) message(n_dup, " rows still repeat a sample ID in the combined file")
combined$in_log2tpm <- combined$master_sample_id %in% log2tpm_ids
combined$in_otav2 <- combined$master_sample_id %in% otav2_ids
first_cols <- c("dataset", "source_file", "master_sample_id", "master_rna_analysis_id", "in_log2tpm", "in_otav2")
combined <- combined[, c(first_cols, setdiff(names(combined), first_cols))]
fwrite(combined, out_file, na = "")
message("Wrote ", nrow(combined), " rows x ", ncol(combined), " columns to ", out_file)

# ---- 3) Sample IDs shared across files ----
dup_within <- vapply(master, function(m) sum(duplicated(m$master_sample_id)), integer(1))
if (any(dup_within > 0))
  message("\nRows repeating a sample ID within a file: ",
          paste(names(dup_within)[dup_within > 0], dup_within[dup_within > 0], sep = " ", collapse = ", "))

id_file <- data.frame(id = unlist(ids_by_file), dataset = rep(names(ids_by_file), lengths(ids_by_file)))
n_files <- table(id_file$id)
shared_ids <- names(n_files)[n_files > 1]
message("\n", length(shared_ids), " of ", length(all_master_ids), " sample IDs are in more than one file (",
        sum(shared_ids %in% log2tpm_ids), " of them in the Log2TPM matrix)")

if (length(shared_ids)) {
  # Shared sample IDs per pair of files (diagonal: sample IDs in the file)
  inc <- table(factor(id_file$id), factor(id_file$dataset, levels = names(ids_by_file))) > 0
  pairwise <- crossprod(inc)
  storage.mode(pairwise) <- "integer"
  message("Sample IDs shared by each pair of files (diagonal: sample IDs in the file):")
  print(pairwise)

  shared <- id_file[id_file$id %in% shared_ids, ]
  combos <- tapply(shared$dataset, shared$id, function(x) paste(sort(x), collapse = "; "))
  combo_tab <- as.data.frame(table(datasets = combos), responseName = "n_sample_ids", stringsAsFactors = FALSE)
  combo_tab$n_in_log2tpm <- vapply(combo_tab$datasets, function(d) sum(names(combos)[combos == d] %in% log2tpm_ids),
                                   integer(1))
  message("Sample IDs per combination of files they are in:")
  print(combo_tab[order(-combo_tab$n_sample_ids), ], row.names = FALSE)
}
