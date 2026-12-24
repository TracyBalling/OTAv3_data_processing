#!/usr/bin/env Rscript
# Aligns the sample metadata in the Metadata Path column of otav3_data_sources.xlsx to the samples in
# the aligned expression files (rownames of expr_qn in <expr_dir>/<Data Source Name>_aligned.Rdata),
# so each metadata table has one row per expression sample, in the same order.
# Each metadata file is joined on whichever of its columns matches the most samples, trying the sample
# IDs, a per-source key (meta_opts) and ID-like columns already joined (e.g. cBioPortal sample file
# -> PATIENT_ID -> patient file). The curated OTAv2 metadata is also used for any sample it covers.
# Core columns are harmonized to the OTAv2 vocabulary (Cohort, Tissue_Origin, Sample_Type,
# Clinical_PreClinical, Tumor_Normal, ...). OTAv2 values are used where present; otherwise
# Tissue_Origin comes from OncotreeLineage or from Cancer_Type via value_mappings.tsv.
# The harmonization tables are read from reference_files:
#   core_candidates.tsv            metadata columns each core column is picked from (core_candidates)
#   value_mappings.tsv             raw -> aligned values of the core columns (Data Category -> default
#                                  Sample_Type and Clinical_PreClinical, Cancer_Type -> Tissue_Origin, Sex,
#                                  Primary_Metastatic, Tumor_Normal; see map_values)
#   column_mapping_reference.tsv   a reviewed copy of column_mapping.tsv (below)
# OTAv3 column names are as in column_mapping_reference.tsv: words start with a capital letter and are
# separated by "_" (Sample_ID, Data_Source, Patient_ID, Sample_Collection_Site, ...).
# The OTAv3 metadata (OTAv3_meta.tsv) merges the harmonized core columns with the columns mapped in
# column_mapping_reference.tsv. Each OTAv3 column
# holds the "|"-separated unique values of the metadata columns mapped to it, with each value replaced by
# its harmonized value where it has one (see harmonize_values) and kept raw otherwise. Samples with no
# mapped value get the harmonized value (including defaults such as Sample_Type from Data Category).
# The number of sample IDs whose mapped columns still disagree is printed.
# Writes to out_dir (OTAv3_metadata):
#   green/ or red/<Data Source Name>_metadata.tsv  OTAv3 columns + every matched column from that
#                                                   source's files, by Pfizer privacy category
#   summary_files/OTAv3_meta.tsv              OTAv3 columns for all sources
#   summary_files/metadata_report.tsv         samples matched and not matched per source and metadata file,
#                                             and sample IDs duplicated within the source's expression file
#   summary_files/mapping_files/tissue_origin_mapping.tsv, cancer_type_mapping.tsv  raw column and value ->
#                                             Tissue_Origin / Cancer_Type counts per source, to review
#   summary_files/tissue_origin_by_data_source.tsv  number of samples per Tissue_Origin (rows) and data
#                                             source (columns)
#   summary_files/mapping_files/<column>_mapping.tsv  data_source, file, raw_column, raw_value, clean_value, needs_review (N if clean is
#                                             the same or very close to raw, or from value_mappings.tsv; else Y),
#                                             n_samples per source, for the categorical core columns in value_map_cols
#   summary_files/column_mapping.tsv          every column of each source's metadata files, whether it was
#                                             joined, which core column(s) harmonize picks it for and
#                                             its most frequent values (in the source's samples if joined,
#                                             else in the whole file); plus rows for the values filled in
#                                             for samples with no metadata value: "default" from the
#                                             otav3_data_sources.xlsx columns (Data Source Name, Data
#                                             Category) or constants (file and column empty), "derived"
#                                             from Cancer_Type (Tissue_Origin, via value_mappings.tsv) or the
#                                             sample IDs (column Sample_ID of the aligned expression file),
#                                             with the number of samples and the values filled in
#   summary_files/otav2_overlap.tsv          samples per source and cohort found / not found in the OTAv2
#                                             metadata, for the sources checked against it
#   summary_files/otav2_coverage.tsv       per OTAv2 cohort: its number of samples, one row per OTAv3 data
#                                             source sharing samples with it (n_shared; a single row with no
#                                             source if none does), and the number of its samples in no
#                                             checked source (n_missing_from_otav3)
#   summary_files/otav2_missing_from_otav3.tsv  OTAv2 cohort, sample ID, lineage, Sample_Type and Tumor_Normal
#                                             of the OTAv2 samples in no checked source (the n_missing_from_otav3
#                                             samples)
#   summary_files/missing_values_by_column.tsv  for each OTAv3_meta.tsv column, whether it is required
#                                             (reference_files/OTAv3_metadata_model_v1.xlsx) and the data
#                                             sources with samples missing a value (required columns first), and
#                                             one column per data source with the raw <file>:<column>(s) behind it
#   summary_files/duplicated_sample_ids.tsv  number of sample IDs found in each combination of data sources
# Each OTAv3 column is filled from the column_mapping_reference.tsv columns, ranked by their "(n)" (see
# read_column_ref). With --use_candidates (default TRUE) the core_candidates.tsv columns (and the sources'
# meta_opts candidates) are used only for an OTAv3 column the reference gives the source no metadata column;
# with --use_candidates=FALSE only the reference columns, defaults and derived values are used.
# Default values for samples with no metadata value come from the data-source spreadsheet: Data Category
# (Sample_Type, Clinical_PreClinical), Data Source Name (Cohort) and the optional columns Cancer_Type and
# Tumor_Normal. Where the spreadsheet has none of the last two, the source's default row in
# column_mapping_reference (status default, no file or column) is used; otherwise the value stays empty.
#
# Run from OTAv3_data: Rscript scripts/align_metadata.R [expr_dir] [--use_candidates=TRUE|FALSE]
# (expr_dir default OTAv3_qn_ref).

source("scripts/otav3_common.R")
# Reference files #--------------------------------------------------------------------------
reference_dir <- "reference_files"
metadata_model_file <- file.path(reference_dir, "OTAv3_metadata_model_v1_20261224_014134.xlsx")
column_ref_file <- file.path(reference_dir, "column_mapping_12232026_v2.tsv")
core_candidates_file <- file.path(reference_dir, "core_candidates.tsv")
value_mappings_file <- file.path(reference_dir, "value_mappings_20261224_014134.tsv")

args <- commandArgs(trailingOnly = TRUE)
# --use_candidates=FALSE or --use_candidates FALSE
uc <- grep("^--use_candidates", args)
use_candidates <- TRUE
if (length(uc)) {
  val <- if (grepl("=", args[uc[1]])) sub("^[^=]*=", "", args[uc[1]]) else args[uc[1] + 1]
  use_candidates <- as.logical(toupper(val))
  if (is.na(use_candidates)) stop("--use_candidates must be TRUE or FALSE")
  args <- args[-c(uc[1], if (!grepl("=", args[uc[1]])) uc[1] + 1)]
}
expr_dir <- if (length(args) >= 1) args[1] else default_expr_dir
message("use_candidates: ", use_candidates)

out_dir <- metadata_dir
summary_dir <- metadata_summary_dir
create_output_dirs(out_dir)
mapping_dir <- file.path(summary_dir, "mapping_files")
dir.create(mapping_dir, showWarnings = FALSE)

# ---- Readers ----
# Text files may have cBioPortal-style "#" header lines and latin-1 bytes (TCGA/GTEX phenotype files)
fix_encoding <- function(file_meta) {
  for (cn in names(file_meta)) if (is.character(file_meta[[cn]])) {
    bad <- !validUTF8(file_meta[[cn]])
    if (any(bad)) file_meta[[cn]][bad] <- iconv(file_meta[[cn]][bad], "latin1", "UTF-8")
  }
  file_meta
}

read_meta <- function(p) {
  if (grepl("\\.xlsx?$", p, ignore.case = TRUE)) {
    file_meta <- as.data.frame(suppressMessages(read_excel(p, col_types = "text")))
  } else {
    lines <- readLines(p, warn = FALSE)
    file_meta <- fread(text = lines[!startsWith(lines, "#")], data.table = FALSE, colClasses = "character",
               check.names = FALSE, showProgress = FALSE)
  }
  fix_encoding(file_meta)
}

# One row per model from the per-tumor-type sheets (3 header rows; model first, then its CLINICAL SUBTYPE, or
# CLINICAL PATHOLOGY in OVARY). xeno_subtype_key: the subtype with each code of the sheet's SUBTYPE KEY table
# (codes and descriptions in the two columns under its header, several per cell on separate lines; XX in a
# code is any site code, e.g. NE-XX) replaced by its description. A code the sheet's key lacks (or a sheet with
# no key) takes its description from the other sheets' keys, in workbook order; NA if none of the subtype's
# codes is in any key. xeno_subtype_key_sheet: the sheet each description came from ("|"-separated if more than one).
read_xenostart <- function(p) {
  split_lines <- function(v) { v <- trimws(unlist(strsplit(v[!is.na(v)], "[\r\n]+"))); v[v != ""] }
  sheets <- setdiff(excel_sheets(p), "-TREATMENT KEY-")
  tabs <- lapply(sheets, function(sh) suppressMessages(read_excel(p, sheet = sh, col_names = FALSE, col_types = "text")))
  names(tabs) <- sheets
  # Codes and descriptions of each sheet's SUBTYPE KEY table (NULL if the sheet has none)
  keys <- lapply(sheets, function(sh) {
    x <- tabs[[sh]]
    kc <- which(unlist(x[1, ]) == "SUBTYPE KEY")
    if (!length(kc)) return(NULL)
    codes <- split_lines(x[[kc]][-1])
    desc <- split_lines(x[[kc + 1]][-1])
    if (length(codes) != length(desc)) stop(sh, ": SUBTYPE KEY has ", length(codes), " codes and ",
                                            length(desc), " descriptions")
    data.frame(code = codes, desc = desc, from = sh, stringsAsFactors = FALSE)
  })
  names(keys) <- sheets
  all_keys <- do.call(rbind, unname(keys))
  file_meta <- do.call(rbind, lapply(sheets, function(sh) {
    x <- tabs[[sh]]
    header <- unlist(x[1, ])
    model <- trimws(x[[1]][-(1:3)])
    subtype <- trimws(x[[which(header %in% c("CLINICAL SUBTYPE", "CLINICAL PATHOLOGY"))[1]]][-(1:3)])
    # The sheet's own codes first, then the other sheets' (a code comes from the first sheet that has it)
    kt <- rbind(keys[[sh]], all_keys)
    kt <- kt[!duplicated(kt$code), ]
    # Longest codes first (exact before XX), so ML* is matched before ML, MUC-AC before AC and NE-MC before NE-XX
    kt <- kt[order(-nchar(kt$code), grepl("XX", kt$code)), ]
    code_re <- gsub("XX", "[A-Z]{2}", gsub("([][.|()^{}+$*?\\\\])", "\\\\\\1", kt$code, perl = TRUE), fixed = TRUE)
    re <- paste0("(?<![A-Za-z0-9])(", paste(code_re, collapse = "|"), ")(?![A-Za-z0-9])")
    s <- ifelse(is.na(subtype), "", subtype)
    m <- gregexpr(re, s, perl = TRUE)
    hits <- regmatches(s, m)
    idx <- lapply(hits, function(h) vapply(h, function(z)
      which(vapply(code_re, function(r) grepl(paste0("^", r, "$"), z), logical(1)))[1], integer(1), USE.NAMES = FALSE))
    regmatches(s, m) <- lapply(idx, function(i) kt$desc[i])
    subtype_key <- ifelse(lengths(hits) > 0, s, NA_character_)
    subtype_key_sheet <- vapply(idx, function(i)
      if (length(i)) paste(unique(kt$from[i]), collapse = "|") else NA_character_, character(1))
    # Some sheets have rows distinguishing samples from different tissues or subtypes within a sheet
    # The code below appends these values to the sheet name
    #if (sh == "OTHER") {
    is_group <- !is.na(model) & is.na(subtype) & !grepl("^ST[A-Z]*[0-9]", model)
    group <- c(NA, model[is_group])[cumsum(is_group) + 1]
    sh <- ifelse(is.na(group), sh, paste0(sh, " (", group, ")"))
    #}
    data.frame(xeno_model = model, xeno_clinical_subtype = subtype, xeno_subtype_key = subtype_key,
               xeno_subtype_key_sheet = subtype_key_sheet, xeno_sheet = sh, stringsAsFactors = FALSE)
  }))
  # filter out rows that aren't model ids (these could be extra header rows, etc).
  is_model <- grepl("^ST[A-Z]*[0-9]", file_meta$xeno_model)
  dup <- unique(na.omit(file_meta$xeno_model[duplicated(file_meta$xeno_model)]))
  if (length(dup)) message("  ", basename(p), ": duplicated xeno_model (first row kept): ", paste(dup, collapse = ", "))
  message("  ", basename(p), ": ", sum(!is_model), " rows whose xeno_model does not match ^ST[A-Z]*[0-9] dropped")
  file_meta[is_model & !duplicated(file_meta$xeno_model), ]
}


# ---- Joining ----
id_col_re <- "patient|sample|subj|case|model"

# Up to n most frequent non-empty values, "|"-separated (for column_mapping.tsv). Tabs and line breaks
# (in some Excel cells) are replaced by spaces so they don't split the .tsv row.
top_values <- function(x, n = 7) {
  x <- trimws(gsub("[\t\r\n]+", " ", as.character(x)))
  x <- x[!is.na(x) & x != ""]
  if (!length(x)) return(NA_character_)
  paste(head(names(sort(table(x), decreasing = TRUE)), n), collapse = "|")
}

# Joins one metadata file's table (file_meta) to the source's metadata so far (joined_meta, one row per
# expression sample) on the file_meta column (with unique values) and key vector that share the most samples.
# keys: named list of vectors parallel to joined_meta$sample_id. Candidate ID columns and keys are compared
# with leading/trailing whitespace removed (the expression sample IDs are already trimmed).
# cols describes each column of file_meta: its name in joined_meta (NA if not added), what happened to it
# and its most frequent values in the whole file. key_values: each sample's value of the join column (NA
# if unmatched).
attach_meta <- function(joined_meta, file_meta, keys) {
  keys <- lapply(keys, trimws)
  best <- list(n = 0)
  for (cn in names(file_meta)) {
    v <- trimws(file_meta[[cn]])
    v <- v[!is.na(v) & v != ""]
    if (!length(v) || anyDuplicated(v)) next
    for (k in names(keys)) {
      n <- sum(keys[[k]] %in% v)
      if (n > best$n) best <- list(n = n, col = cn, key = k)
    }
  }
  if (best$n == 0)
    return(list(joined_meta = joined_meta, n = 0, n_trimmed = 0, on = NA_character_,
                cols = data.frame(column = names(file_meta), joined_column = NA_character_,
                                  status = "file not joined", joined_to = NA_character_,
                                  top_values = vapply(file_meta, top_values, character(1)),
                                  stringsAsFactors = FALSE, row.names = NULL)))
  join_col <- file_meta[[best$col]]
  n_trimmed <- sum(trimws(join_col) != join_col, na.rm = TRUE)
  idx <- match(keys[[best$key]], trimws(join_col), incomparables = NA)
  m <- file_meta[idx, setdiff(names(file_meta), best$col), drop = FALSE]
  has_value <- colSums(!is.na(m) & m != "") > 0
  m <- m[, has_value, drop = FALSE]
  # ID columns are kept trimmed so later files can join on them
  for (cn in grep(id_col_re, names(m), ignore.case = TRUE, value = TRUE)) m[[cn]] <- trimws(m[[cn]])
  names(m) <- make.unique(c(names(joined_meta), names(m)))[-seq_len(ncol(joined_meta))]
  joined_column <- rep(NA_character_, length(has_value))
  joined_column[has_value] <- names(m)
  cols <- data.frame(column = c(best$col, names(has_value)), joined_column = c(NA, joined_column),
                     status = c("join key", ifelse(has_value, "joined", "empty for these samples")),
                     joined_to = c(best$key, rep(NA, length(has_value))), stringsAsFactors = FALSE)
  cols$top_values <- vapply(file_meta[cols$column], top_values, character(1), USE.NAMES = FALSE)
  list(joined_meta = cbind(joined_meta, m), n = best$n, n_trimmed = n_trimmed,
       on = paste0(best$col, " = ", best$key), cols = cols, key_values = trimws(join_col)[idx])
}

# ID-like columns already joined can key the next file
id_keys <- function(joined_meta) {
  cols <- grep(id_col_re, names(joined_meta), ignore.case = TRUE, value = TRUE)
  as.list(joined_meta[cols])
}

# ---- Harmonizing ----
# This returns, for each position, the first non-NA value across its arguments, checked in order. 
# It works like SQL's COALESCE or dplyr::coalesce.
coalesce <- function(...) {
  v <- list(...)
  out <- v[[1]]
  for (x in v[-1]) {
    fill <- is.na(out)
    out[fill] <- rep_len(x, length(out))[fill]
  }
  out
}

# Base name of a joined column (make.unique copies col.1, col.2 -> col)
base_column <- function(cn) sub("\\.[0-9]+$", "", cn)

# First non-missing value over the candidate columns (in order), including make.unique copies (col.1).
# A candidate can also be the exact name of a joined column (e.g. CANCER_TYPE.1).
# pick_source also returns the column and raw (before norm) value each sample's value came from.
pick_source <- function(joined_meta, cand, norm = identity) {
  base <- base_column(names(joined_meta))
  out <- data.frame(value = rep(NA_character_, nrow(joined_meta)), column = NA_character_,
                    raw_value = NA_character_, stringsAsFactors = FALSE)
  for (b in cand) for (cn in names(joined_meta)[base == b | names(joined_meta) == b]) {
    v <- as.character(joined_meta[[cn]])
    v[trimws(v) %in% c("", "NA", "N/A", "-")] <- NA
    nv <- norm(v)
    fill <- is.na(out$value) & !is.na(nv)
    out$value[fill] <- nv[fill]
    out$column[fill] <- cn
    out$raw_value[fill] <- v[fill]
  }
  out
}

pick <- function(joined_meta, cand, norm = identity) pick_source(joined_meta, cand, norm)$value

read_reference <- function(file, cols) {
  tab <- fread(file, data.table = FALSE, colClasses = "character")
  missing <- setdiff(cols, names(tab))
  if (length(missing)) stop(file, " has no column ", paste(missing, collapse = ", "))
  tab[cols]
}

# Raw value -> aligned value of an OTAv3 column, one row per raw_value in value_mappings_file. match is
# "exact" (the whole value) or "contains" (a regular expression found anywhere in it); both ignore case and
# leading/trailing whitespace. Rows with a data_source apply only to that data source and are tried before
# the rows with none, which apply to all; otherwise the first matching row wins. What raw_value is compared to:
#   Sample_Type, Clinical_PreClinical  the spreadsheet's Data Category (the default for samples with no value)
#   Tissue_Origin                      Cancer_Type and Tissue_Origin metadata values. A value in the Accepted_values
#                                      of the column's sheet in the metadata model is never changed (map_values).
#                                      Ambiguous types (CrownBio peritoneal, mixed Mullerian, metastatic
#                                      carcinoma; XenoSTART endocrine, hematologic) are left empty; see
#                                      tissue_origin_mapping.tsv.
#   Tumor_Normal                       Tumor_Normal and OncotreePrimaryDisease values
#   Sex, Primary_Metastatic            their metadata values; for HerranzOrs2026_Organoid_RNAseq, Primary_Metastatic
#                                      also organoid_derived_from_metastasis (Yes/No)
#   Cancer_Type                        XenoSTART only: the site code the sample ID starts with (BR_RNA_...)
value_mappings <- read_reference(value_mappings_file,
                                 c("data_source", "OTAv3_column", "raw_value", "aligned_value", "match"))
bad_match <- setdiff(value_mappings$match, c("exact", "contains"))
if (length(bad_match)) stop(value_mappings_file, ": match must be exact or contains, not ", paste(bad_match, collapse = ", "))

# Aligned value of each x for OTAv3 column col in data source ds (NA if no value_mappings row matches). A value
# in the Accepted_values of col in metadata_model_file (accepted_values) is already valid, so no rule changes it.
map_values <- function(col, x, ds = NA_character_) {
  rules <- value_mappings[value_mappings$OTAv3_column == col, ]
  if (!nrow(rules)) stop(value_mappings_file, " has no rows for ", col)
  for_all <- is.na(rules$data_source) | trimws(rules$data_source) == ""
  rules <- rules[for_all | rules$data_source %in% ds, ]
  rules <- rules[order(is.na(rules$data_source) | trimws(rules$data_source) == ""), ]
  y <- tolower(trimws(x))
  out <- rep(NA_character_, length(x))
  for (k in seq_len(nrow(rules))) {
    raw <- tolower(trimws(rules$raw_value[k]))
    is_match <- if (rules$match[k] == "exact") y %in% raw else grepl(raw, y, perl = TRUE)
    hit <- is.na(out) & is_match
    out[hit] <- rules$aligned_value[k]
  }
  valid <- trimws(x) %in% accepted_values(col)
  out[valid] <- trimws(x)[valid]
  out
}

lineage_from_text <- function(x, ds = NA_character_) map_values("Tissue_Origin", x, ds)

timepoint_re <- "^.*_(Baseline|BASELINE|EoT|PD|Pre|Post|[0-9]+weeks)$"

# Metadata columns each core column is picked from (one row per OTAv3_column and metadata_column in
# core_candidates_file, in order of preference; the core columns' order is their order in OTAv3_meta.tsv),
# and the normalization of their values in data source ds (value_mappings). Tissue_Origin also comes from
# Cancer_Type and Tumor_Normal from OncotreePrimaryDisease. Sources can add columns used by their core
# function (meta_opts candidates). Also used for column_mapping.tsv and the <column>_mapping.tsv tables.
core_candidates <- with(read_reference(core_candidates_file, c("OTAv3_column", "metadata_column")),
                        split(metadata_column, factor(OTAv3_column, levels = unique(OTAv3_column))))
core_norms <- list(Primary_Metastatic = function(x, ds) map_values("Primary_Metastatic", x, ds),
                   Sample_Type = function(x, ds) map_values("Sample_Type", x, ds),
                   Clinical_PreClinical = function(x, ds) map_values("Clinical_PreClinical", x, ds),
                   Sex = function(x, ds) map_values("Sex", x, ds))

# Harmonized value of each raw value of a core column, NA if it has none (harmonize_values); see map_values.
value_norms <- c(core_norms, list(
  Tissue_Origin = function(x, ds) map_values("Tissue_Origin", x, ds),
  Tumor_Normal = function(x, ds) map_values("Tumor_Normal", x, ds)))

# Returns core (the harmonized columns) and filled: the values harmonize fills in where no metadata column
# has one (one row per sample and OTAv3 column), with where each comes from (see record) and its status:
# "default" (spreadsheet column or constant) or "derived" (from Cancer_Type or the sample ID).
# expr_file: the aligned expression file whose sample IDs Timepoint (and opts$id_derived) are derived from.
harmonize <- function(joined_meta, ds, src, opts, expr_file) {
  ids <- joined_meta$sample_id
  category <- src[["Data Category"]]
  # Defaults for samples with no metadata value of Cancer_Type and Tumor_Normal: the data-source spreadsheet's
  # column of that name, else the reference's default row for the source (no file or column; its column is
  # "<default>"); NA (and no file or column) if neither has a value
  default_source <- function(col) {
    v <- if (col %in% names(src)) trimws(as.character(src[[col]])) else NA_character_
    if (!is.na(v) && v != "") return(list(value = v, file = sources_file, column = col))
    v <- ref_defaults$value[ref_defaults$data_source == ds & ref_defaults$OTAv3_column == col][1]
    if (!is.na(v)) return(list(value = v, file = column_ref_file, column = "<default>"))
    list(value = NA_character_, file = NA_character_, column = NA_character_)
  }
  fill_sheet_default <- function(col, x) {
    d <- default_source(col)
    fill_default(col, x, d$value, d$file, d$column)
  }
  cand <- opts$cand
  # The value of the first candidate column that has one (the reference's columns, then the core_candidates ones, so
  # a candidate is used only for samples the reference gives no value), normalized, or raw if it has no normalized value
  pick_norm <- function(col) pick(joined_meta, cand[[col]], function(x) {
    nx <- value_norms[[col]](x, ds)
    ifelse(is.na(nx), x, nx)
  })
  filled <- list()
  # Records the samples whose value x (NA if not filled in) of OTAv3 column col comes from file and column
  # (one for all samples or per sample; NA for constants) or joined_column (a column of joined_meta)
  record <- function(col, x, status, file = NA_character_, column = NA_character_, joined_column = NA_character_) {
    i <- which(!is.na(x))
    at <- function(v) rep_len(v, length(x))[i]
    filled[[length(filled) + 1]] <<- data.frame(OTAv3_column = rep(col, length(i)), file = at(file),
                                                column = at(column), joined_column = at(joined_column),
                                                status = rep(status, length(i)), sample = i, value = x[i],
                                                stringsAsFactors = FALSE)
  }
  # Samples with no value (x NA) get the default, from the spreadsheet's file and column or a constant
  fill_default <- function(col, x, default, file = NA_character_, column = NA_character_) {
    record(col, ifelse(is.na(x), default, NA_character_), "default", file, column)
    coalesce(x, default)
  }
  # Derived values (x) fill samples with no value (v NA)
  fill_derived <- function(col, v, x, ...) {
    x[!is.na(v)] <- NA
    record(col, x, "derived", ...)
    coalesce(v, x)
  }
  n <- length(ids)
  ct <- pick_source(joined_meta, cand$Cancer_Type)
  cancer_type <- fill_sheet_default("Cancer_Type", ct$value)
  # Tissue_Origin from the metadata column Cancer_Type was picked from, else from the Cancer_Type default
  # Metadata Tissue_Origin values go through value_mappings; a value it doesn't recognize is kept raw
  tissue <- fill_derived("Tissue_Origin", pick_norm("Tissue_Origin"), lineage_from_text(cancer_type, ds),
                         file = column_ref_file, column = ifelse(is.na(ct$column), "Cancer_Type", NA),
                         joined_column = ct$column)
  core <- data.frame(
    Sample_ID = ids,
    Data_Source = fill_default("Data_Source", rep(NA_character_, n), ds, sources_file, "Data Source Name"),
    Cohort = fill_default("Cohort", pick(joined_meta, cand$Cohort), ds, sources_file, "Data Source Name"),
    Patient_ID = pick(joined_meta, cand$Patient_ID),
    Tissue_Origin = tissue,
    Sample_Type = fill_default("Sample_Type", pick_norm("Sample_Type"), map_values("Sample_Type", category, ds),
                               sources_file, "Data Category"),
    Clinical_PreClinical = fill_default("Clinical_PreClinical", pick_norm("Clinical_PreClinical"),
                                        map_values("Clinical_PreClinical", category, ds), sources_file, "Data Category"),
    Tumor_Normal = fill_sheet_default("Tumor_Normal", coalesce(pick(joined_meta, c(opts$ref_cand$Tumor_Normal,
                                                                       if (use_candidates && !length(opts$ref_cand$Tumor_Normal)) "Tumor_Normal")),
                                                         map_values("Tumor_Normal",
                                                                    pick(joined_meta, if (use_candidates && !length(opts$ref_cand$Tumor_Normal)) "OncotreePrimaryDisease"),
                                                                    ds))),
    Cancer_Type = cancer_type,
    Oncotree_Code = pick(joined_meta, cand$Oncotree_Code),
    Primary_Metastatic = pick_norm("Primary_Metastatic"),
    Sample_Collection_Site = pick(joined_meta, cand$Sample_Collection_Site),
    Sex = pick_norm("Sex"),
    Age = pick(joined_meta, cand$Age),
    Timepoint = fill_derived("Timepoint", pick(joined_meta, cand$Timepoint),
                             ifelse(grepl(timepoint_re, ids), sub(timepoint_re, "\\1", ids), NA),
                             file = expr_file, column = "Sample_ID"),
    PAM50 = pick(joined_meta, cand$PAM50),
    stringsAsFactors = FALSE)
  if (!is.null(opts$core)) {
    new <- opts$core(core, joined_meta)
    # Columns in opts$derived are recorded for every sample (map_reference adds the value to the mapped ones)
    if (!is.null(opts$derived)) {
      d <- opts$derived(new, ds)
      for (col in names(d)) record(col, d[[col]], "derived", expr_file, "Sample_ID")
    }
    for (col in setdiff(opts$id_derived, names(opts$derived))) {
      changed <- ifelse(is.na(core[[col]]) | is.na(new[[col]]), is.na(core[[col]]) != is.na(new[[col]]),
                        core[[col]] != new[[col]])
      record(col, ifelse(changed, new[[col]], NA), "derived", expr_file, "Sample_ID")
    }
    core <- new
  }
  list(core = core, filled = do.call(rbind, filled))
}

# Rows of a column_mapping table with the OTAv3 column named as column_mapping_reference names it, with its "(n)" rank,
# where the reference maps the row's file and column; other rows keep their OTAv3 column
with_reference_label <- function(rows, ref) {
  if (is.null(rows)) return(rows)
  lab <- ref$OTAv3_column[match(paste(rows$file, rows$column), paste(ref$file, ref$column))]
  rows$OTAv3_column <- ifelse(is.na(lab), rows$OTAv3_column, lab)
  rows
}

# Derived rows (filled from the sample IDs or other columns) that map_reference ranks by the reference's "(n)" fallbacks
# (read_ref_fallbacks) get the rank in their OTAv3 column too, "Tissue_Origin (2)", so the table can be read back as a
# reference with the same ranks. Rows that already have a rank keep it.
with_fallback_rank <- function(rows, fallbacks) {
  if (is.null(rows)) return(rows)
  k <- match(paste(rows$data_source, rows$OTAv3_column), paste(fallbacks$data_source, fallbacks$OTAv3_column))
  ranked <- rows$status == "derived" & !is.na(k) & !grepl(priority_re, rows$OTAv3_column)
  rows$OTAv3_column[ranked] <- paste0(rows$OTAv3_column[ranked], " (", fallbacks$priority[k[ranked]], ")")
  rows
}

# column_mapping.tsv rows for the values harmonize filled in (filled) that are still in ota (the source's
# OTAv3 metadata), one per OTAv3 column and source: n_samples_with_value is the number of samples and
# top_values their most frequent values. Values derived from a metadata column (joined_column) get its
# file and column from cols (the source's column_mapping rows).
filled_rows <- function(filled, ota, cols, ds) {
  final <- character(nrow(filled))
  for (col in unique(filled$OTAv3_column)) {
    k <- filled$OTAv3_column == col
    final[k] <- ota[[col]][filled$sample[k]]
  }
  f <- filled[!is.na(final) & mapply(function(v, x) v %in% strsplit(x, "|", fixed = TRUE)[[1]], filled$value, final), ]
  k <- match(f$joined_column, cols$joined_column, incomparables = NA)
  f$file[!is.na(k)] <- cols$file[k[!is.na(k)]]
  f$column[!is.na(k)] <- cols$column[k[!is.na(k)]]
  if (!nrow(f)) return(NULL)
  f <- as.data.table(f)[, .(n_samples_with_value = .N, top_values = top_values(value)),
                        by = .(OTAv3_column, file, column, joined_column, status)]
  data.frame(data_source = ds, f[, .(file, column, joined_column, status)], joined_to = NA_character_,
             f[, .(top_values, n_samples_with_value, OTAv3_column)], stringsAsFactors = FALSE)
}

# Core columns that each metadata column (names in joined_meta) is picked from, "|"-separated; NA if none
core_columns_of <- function(cols, opts) {
  cand <- if (use_candidates) c(core_candidates, opts$candidates) else list()
  vapply(base_column(cols), function(b) {
    hit <- unique(names(cand)[vapply(cand, function(x) b %in% x, logical(1))])
    if (length(hit)) paste(hit, collapse = "|") else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# Raw column and value behind each sample's value of a core column in data source ds, picked as in
# harmonize: normalized, else the raw value, then from the source's extra candidates (unnormalized)
trace_source <- function(joined_meta, col, opts, ds) {
  s <- pick_source(joined_meta, opts$cand[[col]])
  for (extra in list(opts$cand[[col]], if (use_candidates && !length(opts$ref_cand[[col]])) opts$candidates[[col]])) {
    if (!length(extra)) next
    e <- pick_source(joined_meta, extra)
    fill <- is.na(s$value) & !is.na(e$value)
    s[fill, ] <- e[fill, ]
  }
  s
}

# Rows of a <column>_mapping.tsv for one data source: the metadata file (basename) and column behind each
# sample's value (s, from trace_source; cols maps joined columns to their file and column), its raw value
# and the clean value
trace_rows <- function(s, clean, cols, ds) {
  k <- match(s$column, cols$joined_column, incomparables = NA)
  data.frame(data_source = ds, file = basename(cols$file[k]), raw_column = cols$column[k],
             raw_value = s$raw_value, clean_value = clean, stringsAsFactors = FALSE)
}

# TRUE where clean is the same as raw or very close to it: equal after dropping case and non-alphanumeric
# characters, or within 15% edit distance (of the longer string)
very_close <- function(raw, clean) {
  a <- gsub("[^a-z0-9]", "", tolower(raw))
  b <- gsub("[^a-z0-9]", "", tolower(clean))
  d <- mapply(function(x, y) drop(adist(x, y)), a, b, USE.NAMES = FALSE)
  d <= 0.15 * pmax(nchar(a), nchar(b))
}

# Count samples per raw -> clean value and write the table; missing file, column and values are <none>.
# value_col: the OTAv3_column of value_mappings.tsv the raw values are mapped with. needs_review is N if the
# clean value is the same or very close to the raw value, or is what value_mappings.tsv maps the raw value
# to (for the data source); otherwise Y. A clean value with several "|"-separated values is always Y, and so
# is a clean value not in the Accepted_values column of the sheet named value_col in metadata_model_file (no
# check if the workbook has no such sheet).

model_sheets <- excel_sheets(metadata_model_file)
accepted_cache <- list()
accepted_values <- function(col) {
  if (!col %in% model_sheets) return(NULL)
  if (!is.null(accepted_cache[[col]])) return(accepted_cache[[col]])
  tab <- as.data.frame(read_excel(metadata_model_file, sheet = col, col_types = "text"))
  if (!"Accepted_values" %in% names(tab)) stop(basename(metadata_model_file), " sheet ", col, " has no Accepted_values column")
  x <- trimws(tab$Accepted_values)
  accepted_cache[[col]] <<- x[!is.na(x) & x != ""]
}

write_value_mapping <- function(rows, name, value_col = name) {
  v <- rbindlist(rows)
  for (cn in c("file", "raw_column", "raw_value", "clean_value")) v[[cn]][is.na(v[[cn]])] <- "<none>"
  v <- v[, .(n_samples = .N), by = .(data_source, file, raw_column, raw_value, clean_value)]
  # Several raw values that are all the same (Bone|Bone|Bone, Head and neck|Head and Neck: compared ignoring
  # case and whitespace) count as that one value; different ones (Bone|Soft Tissue) always need review, as
  # does a clean value with several values
  raw_parts <- strsplit(v$raw_value, "|", fixed = TRUE)
  raw_unique <- lapply(raw_parts, function(x) x[!duplicated(tolower(trimws(x)))])
  multi_raw <- lengths(raw_unique) > 1
  v$raw_check <- ifelse(multi_raw, v$raw_value, vapply(raw_unique, function(x) if (length(x)) x[1] else "", ""))
  v$needs_review <- ifelse(very_close(v$raw_check, v$clean_value), "N", "Y")
  # Raw values (several source values joined, "CDX|Tumor") that a value_mappings rule maps to the clean value
  ref_matched <- rep(FALSE, nrow(v))
  if (any(value_mappings$OTAv3_column == value_col)) {
    u <- unique(v[, c("data_source", "raw_check")])
    u$ref_value <- unlist(lapply(seq_len(nrow(u)), function(r) map_values(value_col, u$raw_check[r], u$data_source[r])))
    ref_value <- u$ref_value[match(paste(v$data_source, v$raw_check), paste(u$data_source, u$raw_check))]
    ref_matched <- !is.na(ref_value) & ref_value == v$clean_value
    v$needs_review[ref_matched] <- "N"
  }
  # A value derived from the sample ID is treated as having a value_mappings row (Cancer_Type's rows give it)
  v$needs_review[v$raw_column %in% "<Sample_ID_derived>"] <- "N"
  v$needs_review[(multi_raw & !ref_matched) | grepl("|", v$clean_value, fixed = TRUE)] <- "Y"
  accepted <- accepted_values(value_col)
  if (!is.null(accepted)) v$needs_review[!v$clean_value %in% accepted] <- "Y"
  v$raw_check <- NULL
  write.table(v[order(data_source, -n_samples)], file.path(mapping_dir, paste0(tolower(name), "_mapping.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Categorical core columns with a raw -> clean value table (<column>_mapping.tsv)
value_map_cols <- c("Sample_Type", "Clinical_PreClinical", "Tumor_Normal", "Primary_Metastatic", "Sex", "PAM50",
                    "Timepoint")

# ---- OTAv3_meta.tsv columns ----
# column_mapping_reference.tsv is column_mapping.tsv with OTAv3_column reviewed and OTAv3_column_add added,
# each naming the OTAv3_meta.tsv column(s) ("|"-separated) a source's metadata column feeds. Rows
# with no file and column give the source a constant value (top_values). Names differing only in case or
# underscores (HER2_STATUS, HER2_Status) are merged under the core column name (names(core_candidates))
# or else their most frequent spelling. Names that don't follow the OTAv3 convention (words starting with
# a capital letter or digit, separated by "_") are reported. Sample_ID is skipped since OTAv3_meta.tsv is
# keyed by the expression Sample_ID. Rows reviewed on an earlier OTAv2 metadata file
# (OTAv2_sample_metadata_<date>.tsv) apply to the current one, otav2_meta_file.

otav3_name_re <- "^[A-Z0-9][A-Za-z0-9]*(_[A-Z0-9][A-Za-z0-9]*)*$"
name_key <- function(x) tolower(gsub("_", "", x))

# Marks a fallback column, "Tissue_Origin (2)" (see read_column_ref)
priority_re <- "\\s*\\(\\s*([0-9]+)\\s*\\)\\s*$"

read_column_ref <- function(ref_file) {
  reviewed <- fread(ref_file, data.table = FALSE, colClasses = "character", na.strings = "")
  # replace any OTAV3_sample_metadata_* file in the column_mapping_reference.tsv file 
  # with the currently used otav2_meta_file, as defined in otav3_common.R
  reviewed$file[grepl("/OTAv2_sample_metadata_[^/]*$", reviewed$file)] <- otav2_meta_file
  # Defaults and derived values are filled in by harmonize; as constants they would also replace the
  # samples' metadata values
  reviewed <- reviewed[!reviewed$status %in% c("default", "derived"), ]
  # A name followed by a number in parentheses, "Tissue_Origin (2)", gives the column a rank: a sample's value comes
  # from the lowest rank that has one, and the values of columns of the same rank are joined. The columns with no
  # number share the lowest rank no number uses (rank 2 if only "(1)" is used, rank 1 if only "(2)", rank 3 if both).
  targets <- lapply(seq_len(nrow(reviewed)), function(i) {
    x <- trimws(unlist(strsplit(c(reviewed$OTAv3_column[i], reviewed$OTAv3_column_add[i]), "|", fixed = TRUE)))
    x <- x[!is.na(x) & x != ""]
    t <- data.frame(name = sub(priority_re, "", x),
                    priority = suppressWarnings(as.integer(ifelse(grepl(priority_re, x), sub(paste0("^.*", priority_re), "\\1", x), NA))),
                    stringsAsFactors = FALSE)
    t[!duplicated(t$name), ]
  })
  ref <- reviewed[rep(seq_len(nrow(reviewed)), vapply(targets, nrow, integer(1))), c("data_source", "file", "column", "top_values")]
  ref$OTAv3_column <- unlist(lapply(targets, `[[`, "name"))
  ref$priority <- unlist(lapply(targets, `[[`, "priority"))
  key <- name_key(ref$OTAv3_column)
  core_names <- c("Sample_ID", "Data_Source", names(core_candidates))
  spelling <- tapply(ref$OTAv3_column, key, function(x) names(which.max(table(x))))
  spelling[] <- ifelse(names(spelling) %in% name_key(core_names),
                       core_names[match(names(spelling), name_key(core_names))], spelling)
  for (k in names(spelling)) {
    v <- unique(ref$OTAv3_column[key == k])
    if (!identical(v, spelling[[k]]))
      message("column_mapping_reference.tsv: ", paste(v, collapse = ", "), " -> ", spelling[[k]])
  }
  bad <- spelling[!grepl(otav3_name_re, spelling)]
  if (length(bad)) message("column_mapping_reference.tsv: not in the OTAv3 naming convention: ",
                           paste(bad, collapse = ", "))
  ref$OTAv3_column <- as.vector(spelling[key])
  ref <- unique(ref[key != "sampleid", ])
  rownames(ref) <- NULL
  ref
}

# Ranks of the derived rows in the reference, "Tissue_Origin (2)": data_source, OTAv3_column and priority.
# map_reference ranks the values derived from the sample IDs (opts$derived) as it does the metadata columns.
read_ref_fallbacks <- function(ref_file) {
  reviewed <- fread(ref_file, data.table = FALSE, colClasses = "character", na.strings = "")
  d <- reviewed[reviewed$status %in% "derived" & grepl(priority_re, reviewed$OTAv3_column), ]
  data.frame(data_source = d$data_source, OTAv3_column = sub(priority_re, "", d$OTAv3_column),
             priority = as.integer(sub(paste0("^.*", priority_re), "\\1", d$OTAv3_column)), stringsAsFactors = FALSE)
}

# Reference rows giving a source a default value (status default, no column or "<default>"; the file is ignored): data_source, OTAv3_column
# and the value (top_values). harmonize uses them for Cancer_Type and Tumor_Normal where the spreadsheet has none.
read_ref_defaults <- function(ref_file) {
  reviewed <- fread(ref_file, data.table = FALSE, colClasses = "character", na.strings = "")
  # (the file may name the reference itself, as in rows copied from column_mapping.tsv)
  d <- reviewed[reviewed$status %in% "default" & (is.na(reviewed$column) | reviewed$column == "<default>") &
                  !is.na(reviewed$OTAv3_column) & !is.na(reviewed$top_values), ]
  data.frame(data_source = d$data_source, OTAv3_column = d$OTAv3_column, value = trimws(d$top_values),
             stringsAsFactors = FALSE)
}

# Metadata values compared as in pick_source; tabs and line breaks become spaces
clean_values <- function(v) {
  v <- trimws(gsub("[\t\r\n]+", " ", as.character(v)))
  v[v %in% c("", "NA", "N/A", "-")] <- NA
  v
}

# Raw values of core column col (matrix: samples x mapped metadata columns, cleaned) -> harmonized values.
# A value becomes its value_norms value; else, if it is the raw value harmonize picked for that sample
# (trace_source), the sample's harmonized value in core (e.g. HerranzOrs Yes/No -> Metastatic/Primary,
# DMC OncotreePrimaryDisease -> Tumor); else it is kept raw.
harmonize_values <- function(m, col, core, joined_meta, opts) {
  ds <- core$Data_Source[1]
  traced <- clean_values(trace_source(joined_meta, col, opts, ds)$raw_value)
  norm <- value_norms[[col]]
  for (k in seq_len(ncol(m))) {
    x <- m[, k]
    h <- if (is.null(norm)) rep(NA_character_, length(x)) else norm(x, ds)
    picked <- is.na(h) & !is.na(x) & !is.na(traced) & x == traced
    h[picked] <- core[[col]][picked]
    m[, k] <- ifelse(is.na(h), x, h)
  }
  m
}

# One source's OTAv3 metadata: core (harmonize's columns) merged with the columns ref maps. For each
# sample, an OTAv3 column is the unique harmonized (harmonize_values; core columns only) or raw values of
# the metadata columns ref maps to it, "|"-separated in reference order; samples with no mapped value keep
# core's value. cols: the source's column_mapping rows; join_values: each file's join key values per
# sample (attach_meta key_values). Also returns, for columns fed by more than one metadata column, the
# number of sample IDs whose values still disagree, and the reference rows whose file and column were
# not found, and used: the metadata columns (<file>:<column>) that gave each OTAv3 column a value, and
# traced: for the columns in trace_cols, each sample's files, raw columns and raw values ("|"-separated).
trace_cols <- c(value_map_cols, "Tissue_Origin", "Cancer_Type")

map_reference <- function(ref, core, joined_meta, cols, join_values, opts) {
  n <- nrow(core)
  ids <- core$Sample_ID
  vals <- lapply(seq_len(nrow(ref)), function(i) {
    if (is.na(ref$file[i]) && is.na(ref$column[i])) return(rep(ref$top_values[i], n))
    k <- which(cols$file == ref$file[i] & cols$column == ref$column[i])
    if (!length(k)) return(NULL)
    k <- k[1]
    if (cols$status[k] == "join key") return(join_values[[cols$file[k]]])
    if (is.na(cols$joined_column[k])) return(rep(NA_character_, n))
    joined_meta[[cols$joined_column[k]]]
  })
  found <- !vapply(vals, is.null, logical(1))
  label <- ifelse(is.na(ref$column), "<constant>", paste0(basename(ref$file), ":", ref$column))
  out <- core
  mismatch <- list()
  used <- list()
  traced <- list()
  derived_added <- list()
  for (tc in unique(ref$OTAv3_column)) {
    is_core <- tc %in% names(core)
    i <- which(ref$OTAv3_column == tc & found)
    if (!length(i)) { if (!is_core) out[[tc]] <- NA_character_; next }
    m <- matrix(unlist(lapply(vals[i], clean_values)), nrow = n)
    # Columns ranked by the reference ("<column> (n)") fill a sample in order of n, a lower rank's columns blocking
    # the higher ones for the samples they have a value for; columns of the same rank are all used. Columns with no
    # number, and the values derived from the sample IDs (opts$derived) unless the reference ranks them, have the
    # lowest rank no column uses.
    dprio <- ref_fallbacks$priority[ref_fallbacks$data_source == core$Data_Source[1] & ref_fallbacks$OTAv3_column == tc][1]
    ranks <- c(ref$priority[i], dprio)
    ranks <- ranks[!is.na(ranks)]
    free <- min(setdiff(seq_len(length(ranks) + 1), ranks))
    tier <- ifelse(is.na(ref$priority[i]), free, ref$priority[i])
    dtier <- if (is.na(dprio)) free else dprio
    dv <- if (!is.null(opts$derived)) opts$derived(core, core$Data_Source[1])[[tc]]
    dv_use <- rep(FALSE, n)
    taken <- rep(FALSE, n)
    for (t in sort(unique(c(tier, if (!is.null(dv)) dtier)))) {
      k <- tier == t
      m[taken, k] <- NA
      if (!is.null(dv) && dtier == t) dv_use <- !is.na(dv) & !taken
      taken <- taken | rowSums(!is.na(m[, k, drop = FALSE])) > 0 | (if (!is.null(dv) && dtier == t) !is.na(dv) else FALSE)
    }
    # Metadata columns with a file and name (or the reference's constants) that gave a value
    has_src <- is.na(ref$column[i]) | (!is.na(ref$file[i]) & trimws(ref$file[i]) != "" & trimws(ref$column[i]) != "")
    used[[tc]] <- label[i][colSums(!is.na(m)) > 0 & has_src]
    # Where a sample's OTAv2 metadata value differs from the value(s) in its other metadata files, the raw
    # metadata value is used (and harmonized below) instead of the OTAv2 one
    if (is_core) {
      isv2 <- !is.na(ref$file[i]) & basename(ref$file[i]) == basename(otav2_meta_file)
      if (any(isv2) && !all(isv2)) {
        lower <- function(x) tolower(trimws(x[!is.na(x)]))
        both <- which(rowSums(!is.na(m[, isv2, drop = FALSE])) > 0 & rowSums(!is.na(m[, !isv2, drop = FALSE])) > 0)
        for (r in both) if (!setequal(lower(m[r, isv2]), lower(m[r, !isv2]))) m[r, isv2] <- NA
      }
    }
    # Per sample, the files, columns and raw values of every metadata column with a value, "|"-separated
    # (files once each), for the <column>_mapping.tsv tables
    if (tc %in% trace_cols) {
      j <- which(has_src & !is.na(ref$column[i]))
      tf <- basename(ref$file[i][j])
      tcn <- ref$column[i][j]
      pieces <- lapply(seq_len(n), function(r) {
        nz <- which(!is.na(m[r, j]))
        if (!length(nz)) return(rep(NA_character_, 3))
        c(paste(unique(tf[nz]), collapse = "|"), paste(tcn[nz], collapse = "|"), paste(m[r, j][nz], collapse = "|"))
      })
      traced[[tc]] <- data.frame(file = vapply(pieces, `[`, "", 1), raw_column = vapply(pieces, `[`, "", 2),
                                 raw_value = vapply(pieces, `[`, "", 3), stringsAsFactors = FALSE)
    }
    if (is_core) {
      # A sample whose metadata columns give several values, joined "|" ("CDX|Tumor"), is normalized as a whole first
      # (value_mappings may match the joined value); a match replaces the sample's values in the columns before
      # harmonize_values normalizes each column
      if (!is.null(value_norms[[tc]]) && ncol(m) > 1) {
        joined <- vapply(seq_len(n), function(r) paste(m[r, !is.na(m[r, ])], collapse = "|"), character(1))
        whole <- value_norms[[tc]](joined, core$Data_Source[1])
        whole[joined == ""] <- NA
        hit <- which(!is.na(whole))
        m[hit, ] <- NA
        m[hit, 1] <- whole[hit]
      }
      m <- harmonize_values(m, tc, core, joined_meta, opts)
    }
    u <- lapply(seq_len(n), function(r) { x <- m[r, ]; unique(x[!is.na(x)]) })
    # Values the source derives from the sample IDs (opts$derived) are added to the mapped ones (dv_use, above)
    if (!is.null(dv)) {
      u[dv_use] <- Map(function(x, y) unique(c(x, y)), u[dv_use], dv[dv_use])
      derived_added[[tc]] <- dv_use
    }
    has <- lengths(u) > 0
    merged <- ifelse(has, vapply(u, paste, character(1), collapse = "|"), NA_character_)
    if (is_core) out[[tc]][has] <- merged[has] else out[[tc]] <- merged
    if (length(i) > 1)
      mismatch[[tc]] <- data.frame(data_source = core$Data_Source[1], OTAv3_column = tc,
                                   metadata_columns = paste(label[i], collapse = "|"),
                                   n_sample_ids = length(unique(ids)),
                                   n_sample_ids_mismatched = length(unique(ids[lengths(u) > 1])))
  }
  list(meta = out, mismatch = do.call(rbind, mismatch), not_found = label[!found], used = used, traced = traced,
       derived_added = derived_added)
}

# ---- Per-source options ----
# key: function(sample_ids) -> IDs used by the metadata files. 
# extra_paths: metadata files used in addition to the spreadsheet's (joined first). 
# reader: replaces read_meta for the spreadsheet's paths.
# use_otav2: FALSE to skip the OTAv2 metadata. 
# core: function(core, joined_meta) -> core, for source-specific fixes. 
# id_derived: core columns that core derives from the sample IDs, for column_mapping.tsv. 
# candidates: list of core column -> metadata columns that core reads, for column_mapping.tsv and the <column>_mapping.tsv tables.
passage_key <- function(ids) sub("P[0-9]+$", "", ids)

meta_opts <- list(
  # Expression IDs are <XenoSTART code>_RNA_<model>_<run>; Metadata Path is the per-tumor-type annotation workbook.
  # The site code gives Cancer_Type (value_mappings) where the metadata has none.
  "XenoSTART" = list(
    key = function(ids) sub("^[A-Z-]+_RNA_(ST[0-9A-Z]+)_.*$", "\\1", ids),
    reader = read_xenostart,
    id_derived = c("Cancer_Type", "Tissue_Origin"),
    # Derived from the site code of the sample ID; OTAv3_meta.tsv has these values as well as the metadata ones
    derived = function(core, ds) {
      site <- map_values("Cancer_Type", sub("_.*", "", core$Sample_ID), ds)
      list(Cancer_Type = site, Tissue_Origin = lineage_from_text(site, ds))
    },
    core = function(core, joined_meta) {
      d <- meta_opts[["XenoSTART"]]$derived(core, core$Data_Source[1])
      core$Cancer_Type <- coalesce(core$Cancer_Type, d$Cancer_Type)
      core$Tissue_Origin <- coalesce(core$Tissue_Origin, d$Tissue_Origin)
      core
    }),
  # Expression IDs add the passage (AD10272P0, AD10272BP6) to the metadata SAMPLE_NAME/SampleName
  "CrownBio PDX" = list(key = passage_key),
  "CrownBio PDO" = list(key = passage_key),
  # Expression IDs are RNAIDs; the mapping file links them to SUBJID in the clinical file
  "B7H4" = list(extra_paths = b7h4_rna_map_file),
  # data_clinical_sample.txt is not readable, so the patient file is joined on <PATIENT_ID>_<timepoint>
  "SMC_Palbo" = list(key = function(ids) sub("_[^_]+$", "", ids)),
  "HerranzOrs2026_Organoid_RNAseq" = list(
    candidates = list(Primary_Metastatic = "organoid_derived_from_metastasis",
                      Sample_Collection_Site = "anatomic_site_primary"),
    core = function(core, joined_meta) {
      if (!use_candidates) return(core)
      # Candidates are used only for a column the reference gives no metadata column (opts: see the loop below)
      if (!length(opts$ref_cand$Primary_Metastatic)) {
        met <- pick(joined_meta, "organoid_derived_from_metastasis")
        core$Primary_Metastatic <- coalesce(core$Primary_Metastatic,
                                            map_values("Primary_Metastatic", met, core$Data_Source[1]))
      }
      if (!length(opts$ref_cand$Sample_Collection_Site))
        core$Sample_Collection_Site <- coalesce(core$Sample_Collection_Site,
                                                pick(joined_meta, "anatomic_site_primary"))
      core
    })
)

# ---- Align each data source ----
sources <- read_sources()
meta_cache <- list()
report_rows <- list()
col_rows <- list()
otav2_rows <- list()
value_rows <- list()
tissue_rows <- list()
cancer_rows <- list()
used_rows <- list()
meta_rows <- list()
mismatch_rows <- list()
skipped <- character(0)

if (!file.exists(column_ref_file)) stop("No ", column_ref_file)
column_ref <- read_column_ref(column_ref_file)
ref_defaults <- read_ref_defaults(column_ref_file)
ref_fallbacks <- read_ref_fallbacks(column_ref_file)

# Sample IDs in the OTAv2 metadata (its first, unnamed column), for otav2_overlap.tsv
meta_cache[[otav2_meta_file]] <- read_meta(otav2_meta_file)
otav2_ids <- trimws(meta_cache[[otav2_meta_file]][[1]])

for (i in seq_len(nrow(sources))) {
  ds <- sources[["Data Source Name"]][i]
  message("== ", ds)
  # Sources without an expression file have no privacy category, so no aligned file either
  f <- tryCatch(rdata_file(expr_dir, sources[i, ], "_aligned.Rdata"), error = function(err) NA_character_)
  if (is.na(f) || !file.exists(f)) {
    message("  skipped: ", if (is.na(f)) "no Pfizer privacy category" else paste("no", f))
    skipped <- c(skipped, ds)
    next
  }
  ids <- rownames(load_rdata_obj(f, "expr_qn"))
  # Sample IDs occurring more than once in the expression file (each copy gets the same metadata)
  n_dup_ids <- length(unique(ids[duplicated(ids)]))
  if (n_dup_ids) message("  ", n_dup_ids, " sample IDs are duplicated in ", basename(f))
  opts <- meta_opts[[ds]]
  if (is.null(opts)) opts <- list()

  mp <- sources[["Metadata Path"]][i]
  paths <- if (is.na(mp)) character(0) else trimws(strsplit(mp, ",")[[1]])
  paths <- paths[paths != ""]
  paths <- c(opts$extra_paths, paths)
  paths <- if (isFALSE(opts$use_otav2)) setdiff(paths, otav2_meta_file) else union(paths, otav2_meta_file)

  joined_meta <- data.frame(sample_id = ids, stringsAsFactors = FALSE)
  src_cols <- list()
  join_values <- list()
  base_keys <- list(sample_id = ids)
  # correct_duplicated_sample_ids.R renames every ID to <Data Source Name>_<ID>; the metadata has the ID without the prefix.
  # The unprefixed IDs are a join key (attach_meta uses a file's key only where it matches more samples than sample_id),
  # and the output keeps the prefixed IDs to match the expression matrix
  prefix <- paste0(ds, "_")
  prefixed <- all(startsWith(ids, prefix))
  unprefixed <- if (prefixed) substring(ids, nchar(prefix) + 1) else ids
  if (!is.null(opts$key)) base_keys$key <- opts$key(unprefixed)
  if (is.null(opts$key) && prefixed) base_keys$key <- unprefixed
  # Files that match nothing are retried once after the rest, since a later file can add the ID column
  # they join on (e.g. the cBioPortal patient file needs PATIENT_ID from the sample file)
  pending <- paths
  for (pass in 1:2) {
    retry <- character(0)
    for (p in pending) {
      use_reader <- !is.null(opts$reader) && !p %in% c(opts$extra_paths, otav2_meta_file)
      cache_id <- if (use_reader) paste(ds, p) else p
      if (is.null(meta_cache[[cache_id]])) {
        meta_cache[[cache_id]] <- tryCatch(if (use_reader) opts$reader(p) else read_meta(p), error = function(err) {
          message("  could not read ", p, ": ", conditionMessage(err))
          NA
        })
      }
      file_meta <- meta_cache[[cache_id]]
      if (!is.data.frame(file_meta)) {
        report_rows[[length(report_rows) + 1]] <- data.frame(dataset = ds, file = p, n_samples = length(ids),
                                                             n_duplicated_ids = n_dup_ids, n_matched = NA,
                                                             n_unmatched = NA, n_ids_trimmed = NA, joined_on = "unreadable")
        src_cols[[length(src_cols) + 1]] <- data.frame(data_source = ds, file = p, column = NA, joined_column = NA,
                                                       status = "file unreadable", joined_to = NA, top_values = NA)
        next
      }
      j <- attach_meta(joined_meta, file_meta, c(base_keys, id_keys(joined_meta)))
      if (j$n == 0 && pass == 1) { retry <- c(retry, p); next }
      joined_meta <- j$joined_meta
      join_values[[p]] <- j$key_values
      src_cols[[length(src_cols) + 1]] <- data.frame(data_source = ds, file = p, j$cols)
      message(sprintf("  %s: %d of %d samples%s%s", basename(p), j$n, length(ids),
                      if (is.na(j$on)) " (no matching column)" else paste0(" on ", j$on),
                      if (j$n_trimmed) paste0(" (", j$n_trimmed, " IDs had leading/trailing whitespace)") else ""))
      # n_unmatched: samples whose join key is not in the file's join column (all samples if no column matched)
      report_rows[[length(report_rows) + 1]] <- data.frame(dataset = ds, file = p, n_samples = length(ids),
                                                           n_duplicated_ids = n_dup_ids, n_matched = j$n,
                                                           n_unmatched = length(ids) - j$n,
                                                           n_ids_trimmed = j$n_trimmed, joined_on = j$on)
    }
    pending <- retry
  }
  # Large shared files stay cached; the rest are small enough to reread
  meta_cache <- meta_cache[intersect(names(meta_cache), c(otav2_meta_file, dmc_master_file))]

  # Summary rows: what each metadata column fed (harmonize's candidates)
  cols <- do.call(rbind, src_cols)
  has_joined <- !is.na(cols$joined_column)
  cols$n_samples_with_value <- NA_integer_
  cols$n_samples_with_value[has_joined] <- vapply(cols$joined_column[has_joined], function(cn)
    sum(!is.na(joined_meta[[cn]]) & trimws(joined_meta[[cn]]) != ""), integer(1))
  # Joined columns: most frequent values in this source's samples rather than the whole file
  cols$top_values[has_joined] <- vapply(cols$joined_column[has_joined], function(cn) top_values(joined_meta[[cn]]),
                                        character(1))
  cols$OTAv3_column <- core_columns_of(cols$joined_column, opts)
  # A join key holds the same values as the sample ID or ID column it matched
  key <- cols$status == "join key"
  cols$OTAv3_column[key] <- ifelse(cols$joined_to[key] %in% c("sample_id", "key"), "Sample_ID",
                                   core_columns_of(cols$joined_to[key], opts))

  # Candidate columns per core column: the joined columns column_mapping_reference.tsv maps to it first (in
  # reference order), or the core_candidates.tsv columns if use_candidates and the reference has none
  # (in rank order, see below)
  ref_ds <- column_ref[column_ref$data_source == ds & !is.na(column_ref$column), ]
  # Reference order as in map_reference: by the "(n)" rank, the un-numbered rows having the lowest rank no
  # number (of the OTAv3 column's metadata or derived rows) uses
  ref_rank <- ref_ds$priority
  for (tc in unique(ref_ds$OTAv3_column)) {
    k <- ref_ds$OTAv3_column == tc
    used_n <- c(ref_ds$priority[k], ref_fallbacks$priority[ref_fallbacks$data_source == ds & ref_fallbacks$OTAv3_column == tc])
    used_n <- used_n[!is.na(used_n)]
    ref_rank[k & is.na(ref_rank)] <- min(setdiff(seq_len(length(used_n) + 1), used_n))
  }
  ref_ds <- ref_ds[order(ref_rank), ]
  ref_k <- match(paste(ref_ds$file, ref_ds$column), paste(cols$file, cols$column))
  ref_joined <- cols$joined_column[ref_k]
  has_ref <- !is.na(ref_joined)
  ref_by_col <- split(ref_joined[has_ref], ref_ds$OTAv3_column[has_ref])
  # The core_candidates.tsv columns are used only for a column the reference gives no (found) metadata column
  opts$cand <- sapply(names(core_candidates), function(cn)
    if (length(ref_by_col[[cn]])) ref_by_col[[cn]] else if (use_candidates) core_candidates[[cn]] else character(0),
    simplify = FALSE)
  opts$ref_cand <- ref_by_col

  # OTAv3 metadata: harmonized core columns merged with the column_mapping_reference.tsv mapping
  h <- harmonize(joined_meta, ds, sources[i, ], opts, f)
  core <- h$core
  mr <- map_reference(column_ref[column_ref$data_source == ds, ], core, joined_meta, cols, join_values, opts)
  if (length(mr$not_found)) message("  column_mapping_reference.tsv columns not found: ", paste(mr$not_found, collapse = ", "))
  ota <- mr$meta
  # Plus the defaults and derived values that filled samples with no metadata value
  fr <- filled_rows(h$filled, ota, cols, ds)
  col_rows[[ds]] <- rbind(with_reference_label(cols, ref_ds),
                          with_fallback_rank(with_reference_label(fr, ref_ds), ref_fallbacks))
  # Raw metadata columns (<file basename>:<column>) behind each OTAv3 column: the reference's columns, the
  # columns harmonize picked from, and the files and columns of the filled-in defaults and derived values
  used <- mr$used
  # <file basename>:<column>; NA when the file or column is missing (constants, defaults with no source)
  used_label <- function(file, column) {
    ok <- !is.na(file) & trimws(file) != "" & !is.na(column) & trimws(column) != ""
    ifelse(ok, paste0(basename(file), ":", column), NA_character_)
  }
  add_used <- function(col, lab) used[[col]] <<- unique(c(used[[col]], lab[!is.na(lab)]))
  for (col in names(opts$cand)) {
    k <- match(unique(na.omit(trace_source(joined_meta, col, opts, ds)$column)), cols$joined_column)
    add_used(col, used_label(cols$file[k], cols$column[k]))
  }
  if (!is.null(fr)) for (col in unique(fr$OTAv3_column)) {
    k <- fr$OTAv3_column == col
    add_used(col, used_label(fr$file[k], fr$column[k]))
  }
  used_rows[[ds]] <- used
  message("  Tissue_Origin: ", paste(names(table(ota$Tissue_Origin)), table(ota$Tissue_Origin), sep = " ", collapse = ", "))
  meta_rows[[ds]] <- ota
  mismatch_rows[[ds]] <- mr$mismatch
  write.table(cbind(ota, joined_meta[, -1, drop = FALSE]), rdata_file(out_dir, sources[i, ], "_metadata.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  # Summary rows: OTAv2 coverage (sources checked against OTAv2 only), raw -> OTAv3 core values
  if (!isFALSE(opts$use_otav2)) {
    # The OTAv2 sample ID each sample matched: its sample ID, else its per-source key
    otav2_id <- Reduce(function(m, k) ifelse(is.na(m) & trimws(k) %in% otav2_ids, trimws(k), m),
                       base_keys, rep(NA_character_, length(ids)))
    otav2_rows[[ds]] <- data.frame(data_source = ds, cohort = ota$Cohort, in_otav2 = !is.na(otav2_id),
                                   otav2_id = otav2_id)
  }
  # Samples with no metadata value that got the default of OTAv3 column col: the file the default was taken
  # from (otav3_data_sources.xlsx or the column_mapping reference), raw_column <default> and the default itself
  # (the spreadsheet value, e.g. Data Category, before it is mapped to the clean value)
  default_rows <- function(tr, col) {
    f <- h$filled
    if (is.null(f)) return(tr)
    f <- f[f$OTAv3_column == col & f$status == "default" & !is.na(f$file), ]
    f <- f[ota[[col]][f$sample] %in% f$value & is.na(tr$raw_column[f$sample]), ]
    raw <- vapply(seq_len(nrow(f)), function(r)
      if (f$file[r] == sources_file && f$column[r] %in% names(sources)) as.character(sources[[f$column[r]]][i])
      else f$value[r], character(1))
    tr$file[f$sample] <- basename(f$file)
    tr$raw_column[f$sample] <- "<default>"
    tr$raw_value[f$sample] <- raw
    # A Data Category that maps to no clean value is still the raw default
    k <- col %in% c("Sample_Type", "Clinical_PreClinical") & is.na(tr$raw_column) & !is.na(sources[["Data Category"]][i])
    tr$file[k] <- sources_file
    tr$raw_column[k] <- "<default>"
    tr$raw_value[k] <- as.character(sources[["Data Category"]][i])
    tr
  }
  # Samples whose value comes from the reference's metadata columns list all of them (files, raw columns and
  # raw values "|"-separated) instead of only the first one picked
  all_sources <- function(tr, col) {
    t <- mr$traced[[col]]
    if (is.null(t)) return(tr)
    k <- !is.na(t$raw_column)
    tr[k, c("file", "raw_column", "raw_value")] <- t[k, c("file", "raw_column", "raw_value")]
    tr
  }
  for (col in value_map_cols) {
    value_rows[[col]][[ds]] <- default_rows(all_sources(trace_rows(trace_source(joined_meta, col, opts, ds),
                                                                   ota[[col]], cols, ds), col), col)
  }
  # Raw Tissue_Origin and Cancer_Type columns and values behind each sample's final values
  # Tissue_Origin derived from Cancer_Type has no Tissue_Origin column of its own: it lists the Cancer_Type column
  ct <- trace_source(joined_meta, "Cancer_Type", opts, ds)
  to <- trace_source(joined_meta, "Tissue_Origin", opts, ds)
  from_ct <- is.na(to$column) & !is.na(ct$column)
  to[from_ct, ] <- ct[from_ct, ]
  # Values the source derives from the sample IDs (id_derived): the raw value is the site code the ID starts with
  id_derived <- function(tr, col) {
    k <- col %in% opts$id_derived & is.na(tr$raw_column)
    tr$raw_column[k] <- "<Sample_ID_derived>"
    tr$raw_value[k] <- sub("_.*", "", ota$Sample_ID[k])
    # Derived values added to metadata ones are listed after them
    a <- mr$derived_added[[col]]
    k <- if (is.null(a)) rep(FALSE, nrow(tr)) else a & !k
    tr$raw_column[k] <- paste0(tr$raw_column[k], "|<Sample_ID_derived>")
    tr$raw_value[k] <- paste0(tr$raw_value[k], "|", sub("_.*", "", ota$Sample_ID[k]))
    tr
  }
  cancer_rows[[ds]] <- default_rows(id_derived(all_sources(trace_rows(ct, ota$Cancer_Type, cols, ds), "Cancer_Type"),
                                               "Cancer_Type"), "Cancer_Type")
  # A Tissue_Origin derived from Cancer_Type lists the Cancer_Type's file, column and raw value (a metadata
  # column, <Sample_ID_derived> or <default>), whether or not it has a clean value
  tr <- id_derived(all_sources(trace_rows(to, ota$Tissue_Origin, cols, ds), "Tissue_Origin"), "Tissue_Origin")
  from_ct <- is.na(tr$raw_column) & !is.na(cancer_rows[[ds]]$raw_column)
  tr[from_ct, c("file", "raw_column", "raw_value")] <- cancer_rows[[ds]][from_ct, c("file", "raw_column", "raw_value")]
  tissue_rows[[ds]] <- tr
}


# ---- Combined table and reports ----
# OTAv3 columns: harmonize's core columns, then the other column_mapping_reference.tsv columns in
# reference order
sample_meta <- as.data.frame(rbindlist(meta_rows, fill = TRUE))
meta_cols <- unique(c("Sample_ID", "Data_Source", names(core_candidates), column_ref$OTAv3_column))
for (cn in setdiff(meta_cols, names(sample_meta))) sample_meta[[cn]] <- NA_character_
sample_meta <- sample_meta[, meta_cols]
fwrite(sample_meta, file.path(summary_dir, "OTAv3_meta.tsv"), na = "", sep="\t")
write.table(do.call(rbind, report_rows), file.path(summary_dir, "metadata_report.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

mismatch <- do.call(rbind, mismatch_rows)
if (length(mismatch)) {
  message("Sample IDs whose metadata columns mapped to the same OTAv3 column have different (harmonized) values:")
  print(mismatch, row.names = FALSE)
  write.table(mismatch, file.path(summary_dir, "value_mismatches.tsv"), sep="\t", quote=FALSE, row.names=FALSE, na="")
}

# Raw column and value -> clean value counts per source, to review the value_mappings.tsv Tissue_Origin rows and the OTAv2 values
write_value_mapping(tissue_rows, "Tissue_Origin", "Tissue_Origin")
write_value_mapping(cancer_rows, "Cancer_Type", "Cancer_Type")

# Samples per Tissue_Origin (rows, most samples first) and data source (columns, in spreadsheet order)
tissue_tab <- table(sample_meta$Tissue_Origin,
                    factor(sample_meta$Data_Source, levels = unique(sample_meta$Data_Source)))
tissue_tab <- tissue_tab[order(-rowSums(tissue_tab)), , drop = FALSE]
write.table(data.frame(Tissue_Origin = rownames(tissue_tab), as.data.frame.matrix(tissue_tab), check.names = FALSE),
            file.path(summary_dir, "tissue_origin_by_data_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Raw column and value -> clean value counts per source for the other categorical core columns.
# raw_column <default>: no metadata value, so the clean value is the default (file: otav3_data_sources.xlsx or the
# column_mapping reference; raw_value: the default). <none>: no value at all.
for (col in value_map_cols) write_value_mapping(value_rows[[col]], col)

# Every column of each source's metadata files: what happened to it, its name in <Data Source Name>_metadata.tsv,
# the core column(s) harmonize picks it for (empty if none) and its most frequent values; then the values filled in
cols <- do.call(rbind, col_rows)
cols$file_basename <- basename(cols$file)
cols <- cols[, c("data_source", "OTAv3_column", "file_basename", "column", "status", "joined_to",
                 "n_samples_with_value", "top_values", "file")]
write.table(cols, file.path(summary_dir, "column_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Samples per source and cohort whose sample ID (or per-source key) is in the OTAv2 metadata, for the
# sources checked against OTAv2 (sources with meta_opts use_otav2 = FALSE are left out).
coverage <- rbindlist(otav2_rows)[, .(n_samples = .N, n_in_otav2 = sum(in_otav2), n_not_in_otav2 = sum(!in_otav2)),
                                  by = .(data_source, cohort)]
write.table(coverage, file.path(summary_dir, "otav2_overlap.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Per OTAv2 cohort, the OTAv3 sources sharing its samples (matched as above) and its samples in none of them.
# A sample can be in more than one source, so n_shared can add up to more than n_samples - n_missing_from_otav3.
matched <- unique(rbindlist(otav2_rows)[in_otav2 == TRUE, .(otav2_id, data_source)])
otav2_cohorts <- unique(data.table(otav2_id = otav2_ids, otav2_cohort = meta_cache[[otav2_meta_file]]$cohort))
cohort_counts <- otav2_cohorts[, .(n_samples = .N, n_missing_from_otav3 = sum(!otav2_id %in% matched$otav2_id)),
                               by = otav2_cohort]
matched[, otav2_cohort := otav2_cohorts$otav2_cohort[match(otav2_id, otav2_cohorts$otav2_id)]]
shared_counts <- matched[, .(n_shared = .N), by = .(otav2_cohort, otav3_data_source = data_source)]
coverage_v2 <- merge(cohort_counts, shared_counts, by = "otav2_cohort", all.x = TRUE, sort = FALSE)
coverage_v2[is.na(n_shared), n_shared := 0L]
setorder(coverage_v2, -n_samples, otav2_cohort, -n_shared)
setcolorder(coverage_v2, c("otav2_cohort", "n_samples", "otav3_data_source", "n_shared", "n_missing_from_otav3"))
write.table(coverage_v2, file.path(summary_dir, "otav2_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE,
            na = "")
missing_otav2 <- otav2_cohorts[!otav2_id %in% matched$otav2_id, .(otav2_cohort, otav2_sample_id = otav2_id)]
# Their OTAv2 lineage, Sample_Type and Tumor_Normal (first row of each sample ID)
k <- match(missing_otav2$otav2_sample_id, otav2_ids)
for (cn in c("lineage", "Sample_Type", "Tumor_Normal")) missing_otav2[[cn]] <- meta_cache[[otav2_meta_file]][[cn]][k]
setorder(missing_otav2, otav2_cohort, otav2_sample_id)
write.table(missing_otav2, file.path(summary_dir, "otav2_missing_from_otav3.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
message(nrow(missing_otav2), " OTAv2 samples are in no OTAv3 data source (otav2_missing_from_otav3.tsv)")

# For each OTAv3_meta.tsv column, whether metadata_model_file marks it Required (Y/N; empty if the column
# is not in the model) and the data sources with samples missing a value (empty) as "|"-separated "<source> (<n missing> of <n samples>)", in spreadsheet order
metadata_model <- as.data.frame(read_excel(metadata_model_file, sheet = 1, col_types = "text"))
required <- setNames(trimws(metadata_model$Required), trimws(metadata_model$OTAv3_column))
not_in_meta <- setdiff(names(required), names(sample_meta))
if (length(not_in_meta)) message(basename(metadata_model_file), " columns not in OTAv3_meta.tsv: ",
                                 paste(not_in_meta, collapse = ", "))
is_missing <- function(x) is.na(x) | trimws(x) == ""
source_f <- factor(sample_meta$Data_Source, levels = unique(sample_meta$Data_Source))
n_per_source <- table(source_f)
missing_tab <- do.call(rbind, lapply(names(sample_meta), function(cn) {
  miss <- tapply(is_missing(sample_meta[[cn]]), source_f, sum)
  src <- names(miss)[miss > 0]
  data.frame(column = cn, required = unname(required[cn]), n_sources_missing = length(src),
             n_samples_missing = sum(miss),
             data_sources_missing = if (length(src)) paste0(src, " (", miss[src], " of ", n_per_source[src], ")",
                                                            collapse = "|") else "")
}))
# One column per data source: the raw metadata columns (<file basename>:<column>, "|"-separated) that filled the
# OTAv3_meta column, <none> if it has none there
for (ds in levels(source_f)) {
  missing_tab[[ds]] <- vapply(missing_tab$column, function(cn) {
    u <- used_rows[[ds]][[cn]]
    if (length(u)) paste(u, collapse = "|") else "<none>"
  }, character(1))
}
# Required columns first
missing_tab <- missing_tab[order(!(missing_tab$required %in% "Y")), ]
write.table(missing_tab, file.path(summary_dir, "missing_values_by_column.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

print(table(sample_meta$Data_Source, is.na(sample_meta$Tissue_Origin), dnn = c("Data_Source", "Tissue_Origin missing")))

# Sample IDs found in more than one data source, counted per combination of sources ("|"-separated)
dup_ids <- unique(sample_meta$Sample_ID[duplicated(sample_meta$Sample_ID)])
if (length(dup_ids)) {
  dup <- sample_meta[sample_meta$Sample_ID %in% dup_ids, c("Sample_ID", "Data_Source")]
  dup_sources <- tapply(dup$Data_Source, dup$Sample_ID, function(x) paste(sort(unique(x)), collapse = "|"))
  dup_table <- as.data.frame(table(data_sources = dup_sources), responseName = "n_sample_ids", stringsAsFactors = FALSE)
  dup_table <- dup_table[order(-dup_table$n_sample_ids), ]
  write.table(dup_table, file.path(summary_dir, "duplicated_sample_ids.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(dup_ids), " sample IDs appear in more than one data source:")
  print(dup_table, row.names = FALSE)
}
if (length(skipped)) message("Skipped (no aligned expression file): ", paste(skipped, collapse = ", "))
message("Wrote ", nrow(sample_meta), " samples to ", file.path(summary_dir, "OTAv3_meta.tsv"))

