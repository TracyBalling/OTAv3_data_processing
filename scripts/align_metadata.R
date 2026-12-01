#!/usr/bin/env Rscript
# Aligns the sample metadata in the Metadata Path column of otav3_data_sources.xlsx to the samples in
# the aligned expression files (rownames of expr_qn in <expr_dir>/<Data Source Name>_aligned.Rdata),
# so each metadata table has one row per expression sample, in the same order.
# Each metadata file is joined on whichever of its columns matches the most samples, trying the sample
# IDs, a per-source key (meta_opts) and ID-like columns already joined (e.g. cBioPortal sample file
# -> PATIENT_ID -> patient file). The curated OTAv2 metadata is also used for any sample it covers.
# Core columns are harmonized to the OTAv2 vocabulary (Cohort, Tissue_Origin, Sample_Type,
# Clinical_PreClinical, Tumor_Normal, ...). OTAv2 values are used where present; otherwise
# Tissue_Origin comes from OncotreeLineage or from Cancer_Type via lineage_rules.
# OTAv3 column names are as in column_mapping_reference.tsv: words start with a capital letter and are
# separated by "_" (Sample_ID, Data_Source, Patient_ID, Sample_Collection_Site, ...).
# The OTAv3 metadata (OTAv3_meta.csv) merges the harmonized core columns with the columns mapped in
# summary_files/column_mapping_reference.tsv (a reviewed copy of column_mapping.tsv). Each OTAv3 column
# holds the "|"-separated unique values of the metadata columns mapped to it, with each value replaced by
# its harmonized value where it has one (see harmonize_values) and kept raw otherwise. Samples with no
# mapped value get the harmonized value (including defaults such as Sample_Type from Data Category).
# The number of sample IDs whose mapped columns still disagree is printed.
# Writes to out_dir (OTAv3_metadata):
#   green/ or red/<Data Source Name>_metadata.tsv  OTAv3 columns + every matched column from that
#                                                   source's files, by Pfizer privacy category
#   summary_files/OTAv3_meta.csv              OTAv3 columns for all sources
#   summary_files/metadata_report.tsv         samples matched and not matched per source and metadata file,
#                                             and sample IDs duplicated within the source's expression file
#   summary_files/tissue_origin_mapping.tsv  Cancer_Type -> Tissue_Origin counts per source, to review
#   summary_files/tissue_origin_by_data_source.tsv  number of samples per Tissue_Origin (rows) and data
#                                             source (columns)
#   summary_files/mapping_files/<column>_mapping.tsv  raw column and value -> OTAv3 value counts per
#                                             source, for the categorical core columns in value_map_cols
#   summary_files/column_mapping.tsv          every column of each source's metadata files, whether it was
#                                             joined, which core column(s) harmonize picks it for and
#                                             its most frequent values (in the source's samples if joined,
#                                             else in the whole file); plus rows for the values filled in
#                                             for samples with no metadata value: "default" from the
#                                             otav3_data_sources.xlsx columns (Data Source Name, Data
#                                             Category) or constants (file and column empty), "derived"
#                                             from Cancer_Type (Tissue_Origin, via lineage_rules) or the
#                                             sample IDs (column Sample_ID of the aligned expression file),
#                                             with the number of samples and the values filled in
#   summary_files/otav2_coverage.tsv          samples per source and cohort found / not found in the OTAv2
#                                             metadata, for the sources checked against it
#   summary_files/missing_values_by_column.tsv  for each OTAv3_meta.csv column, the data sources
#                                             with samples missing a value
#   summary_files/duplicated_sample_ids.tsv  number of sample IDs found in each combination of data sources
# Run from OTAv3_data: Rscript scripts/align_metadata.R [expr_dir] (default OTAv3_qn_ref).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
expr_dir <- if (length(args) >= 1) args[1] else default_expr_dir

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

# One row per model from the per-tumor-type sheets (3 header rows; model and clinical subtype first)
read_xenostart <- function(p) {
  sheets <- setdiff(excel_sheets(p), "-TREATMENT KEY-")
  file_meta <- do.call(rbind, lapply(sheets, function(sh) {
    x <- suppressMessages(read_excel(p, sheet = sh, col_names = FALSE, skip = 3, col_types = "text"))
    data.frame(xeno_model = x[[1]], xeno_clinical_subtype = x[[2]], xeno_sheet = sh, stringsAsFactors = FALSE)
  }))
  file_meta[grepl("^ST[0-9]", file_meta$xeno_model) & !duplicated(file_meta$xeno_model), ]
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
# pick_source also returns the column and raw (before norm) value each sample's value came from.
pick_source <- function(joined_meta, cand, norm = identity) {
  base <- base_column(names(joined_meta))
  out <- data.frame(value = rep(NA_character_, nrow(joined_meta)), column = NA_character_,
                    raw_value = NA_character_, stringsAsFactors = FALSE)
  for (b in cand) for (cn in names(joined_meta)[base == b]) {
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

norm_sex <- function(x) {
  y <- tolower(trimws(x))
  ifelse(y %in% c("f", "female"), "Female", ifelse(y %in% c("m", "male"), "Male", NA_character_))
}

norm_primary_met <- function(x) {
  y <- tolower(x)
  out <- rep(NA_character_, length(x))
  out[grepl("primary", y)] <- "Primary"
  out[grepl("metasta", y)] <- "Metastatic"
  out[grepl("recurr", y)] <- "Recurrent"
  out
}

# Cancer_Type -> OTAv2 Tissue_Origin (OncoTree lineage); first matching pattern wins. Ambiguous types
# (CrownBio peritoneal, mixed Mullerian, metastatic carcinoma; XenoSTART endocrine, hematologic) are
# left Unknown; see tissue_origin_mapping.tsv.
lineage_rules <- c(
  "mesothelioma"                              = "Pleura",
  "gist"                                      = "Soft Tissue",
  "cholangio|bile duct|biliary|gallbladder"   = "Biliary Tract",
  "ampull"                                    = "Ampulla of Vater",
  "colorectal|colon|rectum|appendi|bowel"     = "Bowel",
  "breast"                                    = "Breast",
  "lung"                                      = "Lung",
  "pancrea"                                   = "Pancreas",
  "gastric|stomach|oesophag|esophag"          = "Esophagus/Stomach",
  "ovar|fallopian"                            = "Ovary/Fallopian Tube",
  "uter|endometri"                            = "Uterus",
  "cervi"                                     = "Cervix",
  "head and neck"                             = "Head and Neck",
  "liver|hepato"                              = "Liver",
  "bladder|urothelial"                        = "Bladder/Urinary Tract",
  "renal|kidney"                              = "Kidney",
  "brain|glio"                                = "CNS/Brain",
  "neuroblastoma"                             = "Peripheral Nervous System",
  "prostate"                                  = "Prostate",
  "skin|melanoma|dermatolog"                  = "Skin",
  "thyroid"                                   = "Thyroid",
  "testi"                                     = "Testis",
  "adrenal"                                   = "Adrenal Gland",
  "sarcoma"                                   = "Soft Tissue",
  "vulva|vagin"                               = "Vulva/Vagina"
)

lineage_from_text <- function(x) {
  y <- tolower(x)
  out <- rep(NA_character_, length(x))
  for (p in names(lineage_rules)) {
    hit <- is.na(out) & grepl(p, y)
    out[hit] <- lineage_rules[[p]]
  }
  out
}

category_type <- c("cell line" = "cell_line", "organoid" = "3D_Organoid", "PDX" = "Patient_Derived_Xenograft",
                   "CDX" = "Cell_Line_Xenograft", "Clinical tumor" = "tissue_biopsy")

timepoint_re <- "^.*_(Baseline|BASELINE|EoT|PD|Pre|Post|[0-9]+weeks)$"

# Metadata columns each core column is picked from, in order of preference, and the normalization of
# their values. Tissue_Origin also comes from Cancer_Type (lineage_rules) and Tumor_Normal from
# OncotreePrimaryDisease ("Non-Cancerous"). Sources can add columns used by their core function
# (meta_opts candidates). Also used for column_mapping.tsv and the <column>_mapping.tsv tables.
core_candidates <- list(
  Cohort = "cohort",
  Patient_ID = c("PATIENT_ID", "PatientID", "patientID", "Case.ID", "individual_ID", "SUBJID", "USUBJID"),
  Tissue_Origin = c("Tissue_Origin", "OncotreeLineage"),
  Sample_Type = "Sample_Type",
  Clinical_PreClinical = "Clinical_PreClinical",
  Tumor_Normal = c("Tumor_Normal", "OncotreePrimaryDisease"),
  Cancer_Type = c("OncotreePrimaryDisease", "primary_disease", "detailed_category", "CANCER_TYPE", "Cancertype",
                  "Tumor.type", "primary_tumour_type", "MHTERM.sm", "indication", "diagnoses.primary_diagnosis"),
  Oncotree_Code = c("OncotreeCode", "OncotreeCode.x"),
  Primary_Metastatic = c("PrimaryOrMetastasis", "PrimaryMetastasis", "Tumor.status", "Tumor.Descriptor",
                         "BIOPSY_ORIGIN", "MHTUSPRD", "sample_type", "_sample_type"),
  Sample_Collection_Site = c("SampleCollectionSite", "BIOPSY_SITE", "CollectionSite", "Harvest.site",
                             "metastasis_anatomic_site", "PRBALOC"),
  Sex = c("sex", "SEX", "Sex", "GENDER", "Gender", "gender", "_gender", "demographic.gender"),
  Age = c("AGE", "Age", "AAGE", "age_at_attendance"),
  Timepoint = c("TIME_POINT", "TIME_POINTS", "TIME", "VISIT", "SGN_B7H4_time", "tempus.prepost"),
  PAM50 = c("pam50", "SUBTYPE_PAM50", "PAM50_SUBTYPE"))
core_norms <- list(Primary_Metastatic = norm_primary_met, Sex = norm_sex)

# Harmonized value of each raw value of a core column, NA if it has none (harmonize_values). Tissue_Origin
# values already in the OTAv2 vocabulary (tissue_vocab, set once the OTAv2 metadata is read) are kept;
# others go through lineage_rules.
value_norms <- c(core_norms, list(
  Tissue_Origin = function(x) ifelse(x %in% tissue_vocab, x, lineage_from_text(x)),
  Tumor_Normal = function(x) ifelse(x %in% "Non-Cancerous", "Immortalised Normal", NA_character_)))

# Returns core (the harmonized columns) and filled: the values harmonize fills in where no metadata column
# has one (one row per sample and OTAv3 column), with where each comes from (see record) and its status:
# "default" (spreadsheet column or constant) or "derived" (from Cancer_Type or the sample ID).
# expr_file: the aligned expression file whose sample IDs Timepoint (and opts$id_derived) are derived from.
harmonize <- function(joined_meta, ds, category, opts, expr_file) {
  ids <- joined_meta$sample_id
  cand <- core_candidates
  # Normalized value, else the raw value when no candidate has one the normalization recognizes
  pick_norm <- function(col) coalesce(pick(joined_meta, cand[[col]], core_norms[[col]]),
                                      pick(joined_meta, cand[[col]]))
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
  cancer_type <- fill_default("Cancer_Type", ct$value,
                              if (is.null(opts$cancer_type)) NA_character_ else opts$cancer_type)
  # Tissue_Origin from the metadata column Cancer_Type was picked from, else from the Cancer_Type default
  tissue <- fill_derived("Tissue_Origin", pick(joined_meta, cand$Tissue_Origin), lineage_from_text(cancer_type),
                         column = ifelse(is.na(ct$column), "Cancer_Type", NA), joined_column = ct$column)
  core <- data.frame(
    Sample_ID = ids,
    Data_Source = fill_default("Data_Source", rep(NA_character_, n), ds, sources_file, "Data Source Name"),
    Cohort = fill_default("Cohort", pick(joined_meta, cand$Cohort), ds, sources_file, "Data Source Name"),
    Patient_ID = pick(joined_meta, cand$Patient_ID),
    Tissue_Origin = fill_default("Tissue_Origin", tissue, "Unknown"),
    Sample_Type = fill_default("Sample_Type", pick(joined_meta, cand$Sample_Type), unname(category_type[category]),
                               sources_file, "Data Category"),
    Clinical_PreClinical = fill_default("Clinical_PreClinical", pick(joined_meta, cand$Clinical_PreClinical),
                                        if (identical(category, "Clinical tumor")) "Clinical" else "Pre_Clinical",
                                        sources_file, "Data Category"),
    Tumor_Normal = fill_default("Tumor_Normal", coalesce(pick(joined_meta, "Tumor_Normal"),
                                                         ifelse(pick(joined_meta, "OncotreePrimaryDisease") %in%
                                                                  "Non-Cancerous", "Immortalised Normal", NA)),
                                "Tumor"),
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
    for (col in opts$id_derived) {
      changed <- ifelse(is.na(core[[col]]) | is.na(new[[col]]), is.na(core[[col]]) != is.na(new[[col]]),
                        core[[col]] != new[[col]])
      record(col, ifelse(changed, new[[col]], NA), "derived", expr_file, "Sample_ID")
    }
    core <- new
  }
  list(core = core, filled = do.call(rbind, filled))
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
  f <- filled[!is.na(final) & final == filled$value, ]
  k <- match(f$joined_column, cols$joined_column, incomparables = NA)
  f$file[!is.na(k)] <- cols$file[k[!is.na(k)]]
  f$column[!is.na(k)] <- cols$column[k[!is.na(k)]]
  if (!nrow(f)) return(NULL)
  f <- as.data.table(f)[, .(n_samples_with_value = .N, top_values = top_values(value)),
                        by = .(OTAv3_column, file, column, joined_column, status)]
  data.frame(data_source = ds, f[, .(file, column, joined_column, status)], joined_to = NA_character_,
             f[, .(top_values, n_samples_with_value, OTAv3_column)], stringsAsFactors = FALSE)
}

# Core columns that each metadata column (names in joined_meta) is picked from; NA if none
core_columns_of <- function(cols, opts) {
  cand <- c(core_candidates, opts$candidates)
  vapply(base_column(cols), function(b) {
    hit <- unique(names(cand)[vapply(cand, function(x) b %in% x, logical(1))])
    if (length(hit)) paste(hit, collapse = "; ") else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# Raw column and value behind each sample's value of a core column, picked as in harmonize: normalized,
# else the raw value, then from the source's extra candidates (unnormalized)
trace_source <- function(joined_meta, col, opts) {
  norm <- if (is.null(core_norms[[col]])) identity else core_norms[[col]]
  s <- pick_source(joined_meta, core_candidates[[col]], norm)
  for (extra in list(core_candidates[[col]], opts$candidates[[col]])) {
    if (!length(extra)) next
    e <- pick_source(joined_meta, extra)
    fill <- is.na(s$value) & !is.na(e$value)
    s[fill, ] <- e[fill, ]
  }
  s
}

# Categorical core columns with a raw -> clean value table (<column>_mapping.tsv)
value_map_cols <- c("Sample_Type", "Clinical_PreClinical", "Tumor_Normal", "Primary_Metastatic", "Sex", "PAM50",
                    "Timepoint")

# ---- OTAv3_meta.csv columns ----
# column_mapping_reference.tsv is column_mapping.tsv with OTAv3_column reviewed and OTAv3_column_add added,
# each naming the OTAv3_meta.csv column(s) ("," or ";"-separated) a source's metadata column feeds. Rows
# with no file and column give the source a constant value (top_values). Names differing only in case or
# underscores (HER2_STATUS, HER2_Status) are merged under the core column name (names(core_candidates))
# or else their most frequent spelling. Names that don't follow the OTAv3 convention (words starting with
# a capital letter or digit, separated by "_") are reported. Sample_ID is skipped since OTAv3_meta.csv is
# keyed by the expression Sample_ID.
column_ref_file <- file.path(summary_dir, "column_mapping_reference.tsv")
otav3_name_re <- "^[A-Z0-9][A-Za-z0-9]*(_[A-Z0-9][A-Za-z0-9]*)*$"
name_key <- function(x) tolower(gsub("_", "", x))

read_column_ref <- function(p) {
  r <- fread(p, data.table = FALSE, colClasses = "character", na.strings = "")
  # Defaults and derived values are filled in by harmonize; as constants they would also replace the
  # samples' metadata values
  r <- r[!r$status %in% c("default", "derived"), ]
  targets <- lapply(seq_len(nrow(r)), function(i) {
    x <- trimws(unlist(strsplit(c(r$OTAv3_column[i], r$OTAv3_column_add[i]), "[;,]")))
    unique(x[!is.na(x) & x != ""])
  })
  ref <- r[rep(seq_len(nrow(r)), lengths(targets)), c("data_source", "file", "column", "top_values")]
  ref$OTAv3_column <- unlist(targets)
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
  traced <- clean_values(trace_source(joined_meta, col, opts)$raw_value)
  norm <- value_norms[[col]]
  for (k in seq_len(ncol(m))) {
    x <- m[, k]
    h <- if (is.null(norm)) rep(NA_character_, length(x)) else norm(x)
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
# not found.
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
  for (tc in unique(ref$OTAv3_column)) {
    is_core <- tc %in% names(core)
    i <- which(ref$OTAv3_column == tc & found)
    if (!length(i)) { if (!is_core) out[[tc]] <- NA_character_; next }
    m <- matrix(unlist(lapply(vals[i], clean_values)), nrow = n)
    if (is_core) m <- harmonize_values(m, tc, core, joined_meta, opts)
    u <- lapply(seq_len(n), function(r) { x <- m[r, ]; unique(x[!is.na(x)]) })
    has <- lengths(u) > 0
    merged <- ifelse(has, vapply(u, paste, character(1), collapse = "|"), NA_character_)
    if (is_core) out[[tc]][has] <- merged[has] else out[[tc]] <- merged
    if (length(i) > 1)
      mismatch[[tc]] <- data.frame(data_source = core$Data_Source[1], OTAv3_column = tc,
                                   metadata_columns = paste(label[i], collapse = "; "),
                                   n_sample_ids = length(unique(ids)),
                                   n_sample_ids_mismatched = length(unique(ids[lengths(u) > 1])))
  }
  list(meta = out, mismatch = do.call(rbind, mismatch), not_found = label[!found])
}

# ---- Per-source options ----
# key: function(sample_ids) -> IDs used by the metadata files. extra_paths: metadata files used in
# addition to the spreadsheet's (joined first). reader: replaces read_meta for the spreadsheet's paths.
# use_otav2: FALSE to skip the OTAv2 metadata. cancer_type: default when the files have none.
# core: function(core, joined_meta) -> core, for source-specific fixes. id_derived: core columns that core
# derives from the sample IDs, for column_mapping.tsv. candidates: list of core column ->
# metadata columns that core reads, for column_mapping.tsv and the <column>_mapping.tsv tables.
passage_key <- function(ids) sub("P[0-9]+$", "", ids)
xeno_sites <- c(AM = "Ampullary", BD = "Bile duct", BL = "Bladder", BN = "Brain", BR = "Breast", "BR-PILOT" = "Breast",
                CR = "Colorectal", CV = "Cervical", DM = "Dermatologic", ML = "Dermatologic", EN = "Endocrine",
                ES = "Esophageal", GI = "Gastric", HM = "Hematologic", HN = "Head and neck", LU = "Lung",
                LV = "Liver", OV = "Ovary", PN = "Pancreas", PR = "Prostate", RN = "Renal", KD = "Renal",
                SA = "Sarcoma", SB = "Small bowel", UT = "Uterine", VU = "Vulva")

meta_opts <- list(
  # Master table rows match the expression IDs (PfizerName) and carry the ModelID used by Model.csv.
  # OTAv2 c3v3 also has many of these cell lines, but under the old cohort.
  "DMC26Q3 cell line" = list(extra_paths = dmc_master_file),
  "DMC26Q3 organoid"  = list(extra_paths = dmc_master_file),
  # Expression IDs are <XenoSTART code>_RNA_<model>_<run>; Metadata Path is a directory
  "XenoSTART" = list(
    key = function(ids) sub("^[A-Z-]+_RNA_(ST[0-9A-Z]+)_.*$", "\\1", ids),
    reader = function(p) read_xenostart(xenostart_meta_file),
    id_derived = c("Cancer_Type", "Tissue_Origin"),
    core = function(core, joined_meta) {
      site <- unname(xeno_sites[sub("_.*", "", core$Sample_ID)])
      core$Cancer_Type <- coalesce(core$Cancer_Type, site)
      core$Tissue_Origin <- ifelse(core$Tissue_Origin == "Unknown", coalesce(lineage_from_text(site), "Unknown"),
                                   core$Tissue_Origin)
      core
    }),
  # Expression IDs add the passage (AD10272P0, AD10272BP6) to the metadata SAMPLE_NAME/SampleName
  "CrownBio PDX" = list(key = passage_key),
  "CrownBio PDO" = list(key = passage_key),
  # Expression IDs are RNAIDs; the mapping file links them to SUBJID in the clinical file
  "B7H4" = list(extra_paths = b7h4_rna_map_file),
  # data_clinical_sample.txt is not readable, so the patient file is joined on <PATIENT_ID>_<timepoint>
  "SMC_Palbo" = list(key = function(ids) sub("_[^_]+$", "", ids), cancer_type = "Breast Cancer"),
  "PALOMA2" = list(cancer_type = "Breast Cancer"),
  "PALOMA3" = list(cancer_type = "Breast Cancer"),
  "BEACON" = list(cancer_type = "Colorectal Cancer"),
  # Metadata Path is empty in the spreadsheet
  "HerranzOrs2026_Organoid_RNAseq" = list(
    extra_paths = herranz_meta_file,
    candidates = list(Primary_Metastatic = "organoid_derived_from_metastasis",
                      Sample_Collection_Site = "anatomic_site_primary"),
    core = function(core, joined_meta) {
      met <- pick(joined_meta, "organoid_derived_from_metastasis")
      core$Primary_Metastatic <- coalesce(core$Primary_Metastatic,
                                          ifelse(met == "Yes", "Metastatic", ifelse(met == "No", "Primary", NA)))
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
meta_rows <- list()
mismatch_rows <- list()
skipped <- character(0)

if (!file.exists(column_ref_file)) stop("No ", column_ref_file)
column_ref <- read_column_ref(column_ref_file)

# Sample IDs in the OTAv2 metadata (its first, unnamed column), for otav2_coverage.tsv
meta_cache[[otav2_meta_file]] <- read_meta(otav2_meta_file)
otav2_ids <- trimws(meta_cache[[otav2_meta_file]][[1]])
# Tissue_Origin values kept as they are by value_norms
tissue_vocab <- unique(c(unname(lineage_rules), meta_cache[[otav2_meta_file]]$Tissue_Origin))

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
  if (!is.null(opts$key)) base_keys$key <- opts$key(ids)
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

  # OTAv3 metadata: harmonized core columns merged with the column_mapping_reference.tsv mapping
  h <- harmonize(joined_meta, ds, sources[["Data Category"]][i], opts, f)
  core <- h$core
  mr <- map_reference(column_ref[column_ref$data_source == ds, ], core, joined_meta, cols, join_values, opts)
  if (length(mr$not_found)) message("  column_mapping_reference.tsv columns not found: ", paste(mr$not_found, collapse = ", "))
  ota <- mr$meta
  # Plus the defaults and derived values that filled samples with no metadata value
  col_rows[[ds]] <- rbind(cols, filled_rows(h$filled, ota, cols, ds))
  message("  Tissue_Origin: ", paste(names(table(ota$Tissue_Origin)), table(ota$Tissue_Origin), sep = " ", collapse = ", "))
  meta_rows[[ds]] <- ota
  mismatch_rows[[ds]] <- mr$mismatch
  write.table(cbind(ota, joined_meta[, -1, drop = FALSE]), rdata_file(out_dir, sources[i, ], "_metadata.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  # Summary rows: OTAv2 coverage (sources checked against OTAv2 only), raw -> OTAv3 core values
  if (!isFALSE(opts$use_otav2)) {
    in_otav2 <- Reduce(`|`, lapply(base_keys, function(k) trimws(k) %in% otav2_ids))
    otav2_rows[[ds]] <- data.frame(data_source = ds, cohort = ota$Cohort, in_otav2 = in_otav2)
  }
  for (col in value_map_cols) {
    s <- trace_source(joined_meta, col, opts)
    value_rows[[col]][[ds]] <- data.frame(data_source = ds, data_category = sources[["Data Category"]][i],
                                          raw_column = s$column, raw_value = s$raw_value, value = ota[[col]])
  }
}

# ---- Combined table and reports ----
# OTAv3 columns: harmonize's core columns, then the other column_mapping_reference.tsv columns in
# reference order
sample_meta <- as.data.frame(rbindlist(meta_rows, fill = TRUE))
meta_cols <- unique(c("Sample_ID", "Data_Source", names(core_candidates), column_ref$OTAv3_column))
for (cn in setdiff(meta_cols, names(sample_meta))) sample_meta[[cn]] <- NA_character_
sample_meta <- sample_meta[, meta_cols]
fwrite(sample_meta, file.path(summary_dir, "OTAv3_meta.csv"), na = "")
write.table(do.call(rbind, report_rows), file.path(summary_dir, "metadata_report.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

mismatch <- do.call(rbind, mismatch_rows)
if (length(mismatch)) {
  message("Sample IDs whose metadata columns mapped to the same OTAv3 column have different (harmonized) values:")
  print(mismatch, row.names = FALSE)
  write.table(mismatch, file.path(summary_dir, "value_mismatches.tsv"), sep="\t", quote=FALSE, row.names=FALSE, na="")
}

# Cancer_Type -> Tissue_Origin counts per source, to review lineage_rules and the OTAv2 values
mapping <- aggregate(Sample_ID ~ Data_Source + Cancer_Type + Tissue_Origin,
                     data = transform(sample_meta, Cancer_Type = ifelse(is.na(Cancer_Type), "<none>", Cancer_Type)),
                     FUN = length)
names(mapping)[names(mapping) == "Sample_ID"] <- "n_samples"
write.table(mapping[order(mapping$Data_Source, -mapping$n_samples), ], file.path(summary_dir, "tissue_origin_mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Samples per Tissue_Origin (rows, most samples first) and data source (columns, in spreadsheet order)
tissue_tab <- table(sample_meta$Tissue_Origin,
                    factor(sample_meta$Data_Source, levels = unique(sample_meta$Data_Source)))
tissue_tab <- tissue_tab[order(-rowSums(tissue_tab)), , drop = FALSE]
write.table(data.frame(Tissue_Origin = rownames(tissue_tab), as.data.frame.matrix(tissue_tab), check.names = FALSE),
            file.path(summary_dir, "tissue_origin_by_data_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Raw column and value -> clean value counts per source for the other categorical core columns.
# raw_column <none>: no metadata value, so the clean value is the default (from Data Category, Sample_ID, ...).
for (col in value_map_cols) {
  v <- rbindlist(value_rows[[col]])
  for (cn in c("data_category", "raw_column", "raw_value", "value")) v[[cn]][is.na(v[[cn]])] <- "<none>"
  v <- v[, .(n_samples = .N), by = .(data_source, data_category, raw_column, raw_value, value)]
  setnames(v, "value", col)
  write.table(v[order(data_source, -n_samples)], file.path(summary_dir, "mapping_files", paste0(col, "_mapping.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Every column of each source's metadata files: what happened to it, its name in <Data Source Name>_metadata.tsv,
# the core column(s) harmonize picks it for (empty if none) and its most frequent values; then the values filled in
cols <- do.call(rbind, col_rows)
cols <- cols[, c("data_source", "file", "column", "status", "joined_to", "n_samples_with_value", "joined_column",
                 "OTAv3_column", "top_values")]
names(cols)[names(cols) == "joined_column"] <- "source_metadata_column"
write.table(cols, file.path(summary_dir, "column_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Samples per source and cohort whose sample ID (or per-source key) is in the OTAv2 metadata, for the
# sources checked against OTAv2 (sources with meta_opts use_otav2 = FALSE are left out).
coverage <- rbindlist(otav2_rows)[, .(n_samples = .N, n_in_otav2 = sum(in_otav2), n_not_in_otav2 = sum(!in_otav2)),
                                  by = .(data_source, cohort)]
write.table(coverage, file.path(summary_dir, "otav2_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# For each OTAv3_meta.csv column, the data sources with samples missing a value (empty, or
# Unknown for Tissue_Origin) as "<source> (<n missing> of <n samples>)", in spreadsheet order
is_missing <- function(x) is.na(x) | trimws(x) %in% c("", "Unknown")
source_f <- factor(sample_meta$Data_Source, levels = unique(sample_meta$Data_Source))
n_per_source <- table(source_f)
missing_tab <- do.call(rbind, lapply(names(sample_meta), function(cn) {
  miss <- tapply(is_missing(sample_meta[[cn]]), source_f, sum)
  src <- names(miss)[miss > 0]
  data.frame(column = cn, n_sources_missing = length(src), n_samples_missing = sum(miss),
             data_sources_missing = if (length(src)) paste0(src, " (", miss[src], " of ", n_per_source[src], ")",
                                                            collapse = "; ") else "")
}))
write.table(missing_tab, file.path(summary_dir, "missing_values_by_column.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

print(table(sample_meta$Data_Source, sample_meta$Tissue_Origin == "Unknown", dnn = c("Data_Source", "Tissue_Origin unknown")))

# Sample IDs found in more than one data source, counted per combination of sources
dup_ids <- unique(sample_meta$Sample_ID[duplicated(sample_meta$Sample_ID)])
if (length(dup_ids)) {
  dup <- sample_meta[sample_meta$Sample_ID %in% dup_ids, c("Sample_ID", "Data_Source")]
  dup_sources <- tapply(dup$Data_Source, dup$Sample_ID, function(x) paste(sort(unique(x)), collapse = "; "))
  dup_table <- as.data.frame(table(data_sources = dup_sources), responseName = "n_sample_ids", stringsAsFactors = FALSE)
  dup_table <- dup_table[order(-dup_table$n_sample_ids), ]
  write.table(dup_table, file.path(summary_dir, "duplicated_sample_ids.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(dup_ids), " sample IDs appear in more than one data source:")
  print(dup_table, row.names = FALSE)
}
if (length(skipped)) message("Skipped (no aligned expression file): ", paste(skipped, collapse = ", "))
message("Wrote ", nrow(sample_meta), " samples to ", file.path(summary_dir, "OTAv3_meta.csv"))
