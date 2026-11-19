#!/usr/bin/env Rscript
# Aligns the sample metadata in the Metadata Path column of otav3_data_sources.xlsx to the samples in
# the aligned expression files (rownames of expr_qn in <expr_dir>/<Data Source Name>_aligned.Rdata),
# so each metadata table has one row per expression sample, in the same order.
# Each metadata file is joined on whichever of its columns matches the most samples, trying the sample
# IDs, a per-source key (meta_opts) and ID-like columns already joined (e.g. cBioPortal sample file
# -> PATIENT_ID -> patient file). The curated OTAv2 metadata is also used for any sample it covers.
# Core columns are harmonized to the OTAv2 vocabulary (cohort, Tissue_Origin, Sample_Type,
# Clinical_PreClinical, Tumor_Normal, ...). OTAv2 values are used where present; otherwise
# Tissue_Origin comes from OncotreeLineage or from cancer_type via lineage_rules.
# Writes to out_dir (OTAv3_metadata):
#   green/ or red/<Data Source Name>_metadata.tsv  core columns + every matched column from that
#                                                   source's files, by Pfizer privacy category
#   summary_files/OTAv3_sample_metadata.tsv   core columns for all sources
#   summary_files/metadata_report.tsv         samples matched per source and metadata file
#   summary_files/tissue_origin_mapping.tsv  cancer_type -> Tissue_Origin counts per source, to review
#   summary_files/<column>_mapping.tsv        raw column and value -> clean value counts per source, for
#                                             the categorical core columns in value_map_cols
#   summary_files/column_mapping.tsv          every column of each source's metadata files, whether it was
#                                             joined, which OTAv3_sample_metadata.tsv column(s) it feeds and
#                                             its most frequent values (in the source's samples if joined,
#                                             else in the whole file)
#   summary_files/otav2_coverage.tsv          samples per source and cohort found / not found in the OTAv2
#                                             metadata
#   summary_files/missing_values_by_column.tsv  for each OTAv3_sample_metadata.tsv column, the data sources
#                                             with samples missing a value
#   summary_files/duplicated_sample_ids.tsv  number of sample IDs found in each combination of data sources
# Run from OTAv3_data: Rscript scripts/align_metadata.R [expr_dir] (default OTAv3_qn_ref).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
expr_dir <- if (length(args) >= 1) args[1] else default_expr_dir

out_dir <- metadata_dir
summary_dir <- metadata_summary_dir
create_output_dirs(out_dir)
# dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Readers ----
# Text files may have cBioPortal-style "#" header lines and latin-1 bytes (TCGA/GTEX phenotype files)
fix_encoding <- function(d) {
  for (cn in names(d)) if (is.character(d[[cn]])) {
    bad <- !validUTF8(d[[cn]])
    if (any(bad)) d[[cn]][bad] <- iconv(d[[cn]][bad], "latin1", "UTF-8")
  }
  d
}

read_meta <- function(p) {
  if (grepl("\\.xlsx?$", p, ignore.case = TRUE)) {
    d <- as.data.frame(suppressMessages(read_excel(p, col_types = "text")))
  } else {
    lines <- readLines(p, warn = FALSE)
    d <- fread(text = lines[!startsWith(lines, "#")], data.table = FALSE, colClasses = "character",
               check.names = FALSE, showProgress = FALSE)
  }
  fix_encoding(d)
}

# One row per model from the per-tumor-type sheets (3 header rows; model and clinical subtype first)
read_xenostart <- function(p) {
  sheets <- setdiff(excel_sheets(p), "-TREATMENT KEY-")
  d <- do.call(rbind, lapply(sheets, function(sh) {
    x <- suppressMessages(read_excel(p, sheet = sh, col_names = FALSE, skip = 3, col_types = "text"))
    data.frame(xeno_model = x[[1]], xeno_clinical_subtype = x[[2]], xeno_sheet = sh, stringsAsFactors = FALSE)
  }))
  d[grepl("^ST[0-9]", d$xeno_model) & !duplicated(d$xeno_model), ]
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

# Joins d to res on the d column (with unique values) and key vector that share the most samples.
# keys: named list of vectors parallel to res$sample_id. Candidate ID columns and keys are compared
# with leading/trailing whitespace removed (the expression sample IDs are already trimmed).
# cols describes each column of d: its name in res (NA if not added), what happened to it and its most
# frequent values in the whole file.
attach_meta <- function(res, d, keys) {
  keys <- lapply(keys, trimws)
  best <- list(n = 0)
  for (cn in names(d)) {
    v <- trimws(d[[cn]])
    v <- v[!is.na(v) & v != ""]
    if (!length(v) || anyDuplicated(v)) next
    for (k in names(keys)) {
      n <- sum(keys[[k]] %in% v)
      if (n > best$n) best <- list(n = n, col = cn, key = k)
    }
  }
  if (best$n == 0)
    return(list(res = res, n = 0, n_trimmed = 0, on = NA_character_,
                cols = data.frame(column = names(d), res_column = NA_character_, status = "file not joined",
                                  joined_to = NA_character_, top_values = vapply(d, top_values, character(1)),
                                  stringsAsFactors = FALSE, row.names = NULL)))
  join_col <- d[[best$col]]
  n_trimmed <- sum(trimws(join_col) != join_col, na.rm = TRUE)
  m <- d[match(keys[[best$key]], trimws(join_col), incomparables = NA), setdiff(names(d), best$col), drop = FALSE]
  has_value <- colSums(!is.na(m) & m != "") > 0
  m <- m[, has_value, drop = FALSE]
  # ID columns are kept trimmed so later files can join on them
  for (cn in grep(id_col_re, names(m), ignore.case = TRUE, value = TRUE)) m[[cn]] <- trimws(m[[cn]])
  names(m) <- make.unique(c(names(res), names(m)))[-seq_len(ncol(res))]
  res_column <- rep(NA_character_, length(has_value))
  res_column[has_value] <- names(m)
  cols <- data.frame(column = c(best$col, names(has_value)), res_column = c(NA, res_column),
                     status = c("join key", ifelse(has_value, "joined", "empty for these samples")),
                     joined_to = c(best$key, rep(NA, length(has_value))), stringsAsFactors = FALSE)
  cols$top_values <- vapply(d[cols$column], top_values, character(1), USE.NAMES = FALSE)
  list(res = cbind(res, m), n = best$n, n_trimmed = n_trimmed, on = paste0(best$col, " = ", best$key), cols = cols)
}

# ID-like columns already joined can key the next file
id_keys <- function(res) {
  cols <- grep(id_col_re, names(res), ignore.case = TRUE, value = TRUE)
  as.list(res[cols])
}

# ---- Harmonizing ----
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
pick_source <- function(raw, cand, norm = identity) {
  base <- base_column(names(raw))
  out <- data.frame(value = rep(NA_character_, nrow(raw)), column = NA_character_, raw_value = NA_character_,
                    stringsAsFactors = FALSE)
  for (b in cand) for (cn in names(raw)[base == b]) {
    v <- as.character(raw[[cn]])
    v[trimws(v) %in% c("", "NA", "N/A", "-")] <- NA
    nv <- norm(v)
    fill <- is.na(out$value) & !is.na(nv)
    out$value[fill] <- nv[fill]
    out$column[fill] <- cn
    out$raw_value[fill] <- v[fill]
  }
  out
}

pick <- function(raw, cand, norm = identity) pick_source(raw, cand, norm)$value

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

# cancer_type -> OTAv2 Tissue_Origin (OncoTree lineage); first matching pattern wins. Ambiguous types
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
# their values. Tissue_Origin also comes from cancer_type (lineage_rules) and Tumor_Normal from
# OncotreePrimaryDisease ("Non-Cancerous"). Sources can add columns used by their core function
# (meta_opts candidates). Also used for column_mapping.tsv and the <column>_mapping.tsv tables.
core_candidates <- list(
  cohort = "cohort",
  patient_id = c("PATIENT_ID", "PatientID", "patientID", "Case.ID", "individual_ID", "SUBJID", "USUBJID"),
  Tissue_Origin = c("Tissue_Origin", "OncotreeLineage"),
  Sample_Type = "Sample_Type",
  Clinical_PreClinical = "Clinical_PreClinical",
  Tumor_Normal = c("Tumor_Normal", "OncotreePrimaryDisease"),
  cancer_type = c("OncotreePrimaryDisease", "primary_disease", "detailed_category", "CANCER_TYPE", "Cancertype",
                  "Tumor.type", "primary_tumour_type", "MHTERM.sm", "indication", "diagnoses.primary_diagnosis"),
  OncotreeCode = c("OncotreeCode", "OncotreeCode.x"),
  primary_metastatic = c("PrimaryOrMetastasis", "PrimaryMetastasis", "Tumor.status", "Tumor.Descriptor",
                         "BIOPSY_ORIGIN", "MHTUSPRD", "sample_type", "_sample_type"),
  SampleCollectionSite = c("SampleCollectionSite", "BIOPSY_SITE", "CollectionSite", "Harvest.site",
                           "metastasis_anatomic_site", "PRBALOC"),
  sex = c("sex", "SEX", "Sex", "GENDER", "Gender", "gender", "_gender", "demographic.gender"),
  age = c("AGE", "Age", "AAGE", "age_at_attendance"),
  timepoint = c("TIME_POINT", "TIME_POINTS", "TIME", "VISIT", "SGN_B7H4_time", "tempus.prepost"),
  pam50 = c("pam50", "SUBTYPE_PAM50", "PAM50_SUBTYPE"))
core_norms <- list(primary_metastatic = norm_primary_met, sex = norm_sex)

harmonize <- function(raw, ds, category, opts) {
  ids <- raw$sample_id
  cand <- core_candidates
  cancer_type <- coalesce(pick(raw, cand$cancer_type), if (is.null(opts$cancer_type)) NA_character_ else opts$cancer_type)
  core <- data.frame(
    sample_id = ids,
    data_source = ds,
    cohort = coalesce(pick(raw, cand$cohort), ds),
    patient_id = pick(raw, cand$patient_id),
    Tissue_Origin = coalesce(pick(raw, cand$Tissue_Origin), lineage_from_text(cancer_type), "Unknown"),
    Sample_Type = coalesce(pick(raw, cand$Sample_Type), unname(category_type[category])),
    Clinical_PreClinical = coalesce(pick(raw, cand$Clinical_PreClinical),
                                    if (identical(category, "Clinical tumor")) "Clinical" else "Pre_Clinical"),
    Tumor_Normal = coalesce(pick(raw, "Tumor_Normal"),
                            ifelse(pick(raw, "OncotreePrimaryDisease") %in% "Non-Cancerous", "Immortalised Normal", NA),
                            "Tumor"),
    cancer_type = cancer_type,
    OncotreeCode = pick(raw, cand$OncotreeCode),
    primary_metastatic = pick(raw, cand$primary_metastatic, core_norms$primary_metastatic),
    SampleCollectionSite = pick(raw, cand$SampleCollectionSite),
    sex = pick(raw, cand$sex, core_norms$sex),
    age = pick(raw, cand$age),
    timepoint = coalesce(pick(raw, cand$timepoint), ifelse(grepl(timepoint_re, ids), sub(timepoint_re, "\\1", ids), NA)),
    pam50 = pick(raw, cand$pam50),
    stringsAsFactors = FALSE)
  if (!is.null(opts$core)) core <- opts$core(core, raw)
  core
}

# Core columns that each metadata column (names in res) is picked from; NA if none
core_columns_of <- function(cols, opts) {
  cand <- c(core_candidates, opts$candidates)
  vapply(base_column(cols), function(b) {
    hit <- unique(names(cand)[vapply(cand, function(x) b %in% x, logical(1))])
    if (length(hit)) paste(hit, collapse = "; ") else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# Raw column and value behind each sample's value of a core column, picked as in harmonize
# (then from the source's extra candidates, unnormalized)
trace_source <- function(raw, col, opts) {
  norm <- if (is.null(core_norms[[col]])) identity else core_norms[[col]]
  s <- pick_source(raw, core_candidates[[col]], norm)
  if (length(opts$candidates[[col]])) {
    e <- pick_source(raw, opts$candidates[[col]])
    fill <- is.na(s$value) & !is.na(e$value)
    s[fill, ] <- e[fill, ]
  }
  s
}

# Categorical core columns with a raw -> clean value table (<column>_mapping.tsv)
value_map_cols <- c("Sample_Type", "Clinical_PreClinical", "Tumor_Normal", "primary_metastatic", "sex", "pam50",
                    "timepoint")

# ---- Per-source options ----
# key: function(sample_ids) -> IDs used by the metadata files. extra_paths: metadata files used in
# addition to the spreadsheet's (joined first). reader: replaces read_meta for the spreadsheet's paths.
# use_otav2: FALSE to skip the OTAv2 metadata. cancer_type: default when the files have none.
# core: function(core, raw) -> core, for source-specific fixes. candidates: list of core column ->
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
  "DMC26Q3 cell line" = list(extra_paths = dmc_master_file, use_otav2 = FALSE),
  "DMC26Q3 organoid"  = list(extra_paths = dmc_master_file, use_otav2 = FALSE),
  # Expression IDs are <XenoSTART code>_RNA_<model>_<run>; Metadata Path is a directory
  "XenoSTART" = list(
    key = function(ids) sub("^[A-Z-]+_RNA_(ST[0-9A-Z]+)_.*$", "\\1", ids),
    reader = function(p) read_xenostart(xenostart_meta_file),
    core = function(core, raw) {
      site <- unname(xeno_sites[sub("_.*", "", core$sample_id)])
      core$cancer_type <- coalesce(core$cancer_type, site)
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
    candidates = list(primary_metastatic = "organoid_derived_from_metastasis",
                      SampleCollectionSite = "anatomic_site_primary"),
    core = function(core, raw) {
      met <- pick(raw, "organoid_derived_from_metastasis")
      core$primary_metastatic <- coalesce(core$primary_metastatic,
                                          ifelse(met == "Yes", "Metastatic", ifelse(met == "No", "Primary", NA)))
      core$SampleCollectionSite <- coalesce(core$SampleCollectionSite, pick(raw, "anatomic_site_primary"))
      core
    })
)

# ---- Align each data source ----
sources <- read_sources()
meta_cache <- list()
core_rows <- list()
report_rows <- list()
col_rows <- list()
otav2_rows <- list()
value_rows <- list()
skipped <- character(0)

# Sample IDs in the OTAv2 metadata (its first, unnamed column), for otav2_coverage.tsv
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
  opts <- meta_opts[[ds]]
  if (is.null(opts)) opts <- list()

  mp <- sources[["Metadata Path"]][i]
  paths <- if (is.na(mp)) character(0) else trimws(strsplit(mp, ",")[[1]])
  paths <- paths[paths != ""]
  paths <- c(opts$extra_paths, paths)
  paths <- if (isFALSE(opts$use_otav2)) setdiff(paths, otav2_meta_file) else union(paths, otav2_meta_file)

  res <- data.frame(sample_id = ids, stringsAsFactors = FALSE)
  src_cols <- list()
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
      d <- meta_cache[[cache_id]]
      if (!is.data.frame(d)) {
        report_rows[[length(report_rows) + 1]] <- data.frame(dataset = ds, file = p, n_samples = length(ids),
                                                             n_matched = NA, n_ids_trimmed = NA, joined_on = "unreadable")
        src_cols[[length(src_cols) + 1]] <- data.frame(data_source = ds, file = p, column = NA, res_column = NA,
                                                       status = "file unreadable", joined_to = NA, top_values = NA)
        next
      }
      j <- attach_meta(res, d, c(base_keys, id_keys(res)))
      if (j$n == 0 && pass == 1) { retry <- c(retry, p); next }
      res <- j$res
      src_cols[[length(src_cols) + 1]] <- data.frame(data_source = ds, file = p, j$cols)
      message(sprintf("  %s: %d of %d samples%s%s", basename(p), j$n, length(ids),
                      if (is.na(j$on)) " (no matching column)" else paste0(" on ", j$on),
                      if (j$n_trimmed) paste0(" (", j$n_trimmed, " IDs had leading/trailing whitespace)") else ""))
      report_rows[[length(report_rows) + 1]] <- data.frame(dataset = ds, file = p, n_samples = length(ids),
                                                           n_matched = j$n, n_ids_trimmed = j$n_trimmed, joined_on = j$on)
    }
    pending <- retry
  }
  # Large shared files stay cached; the rest are small enough to reread
  meta_cache <- meta_cache[intersect(names(meta_cache), c(otav2_meta_file, dmc_master_file))]

  core <- harmonize(res, ds, sources[["Data Category"]][i], opts)
  message("  Tissue_Origin: ", paste(names(table(core$Tissue_Origin)), table(core$Tissue_Origin), sep = " ", collapse = ", "))
  core_rows[[ds]] <- core
  write.table(cbind(core, res[, -1, drop = FALSE]), rdata_file(out_dir, sources[i, ], "_metadata.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  # Summary rows: OTAv2 coverage, what each metadata column fed, raw -> clean core values
  in_otav2 <- Reduce(`|`, lapply(base_keys, function(k) trimws(k) %in% otav2_ids))
  otav2_rows[[ds]] <- data.frame(data_source = ds, cohort = core$cohort, in_otav2 = in_otav2,
                                 otav2_used = !isFALSE(opts$use_otav2))
  cols <- do.call(rbind, src_cols)
  has_res <- !is.na(cols$res_column)
  cols$n_samples_with_value <- NA_integer_
  cols$n_samples_with_value[has_res] <- vapply(cols$res_column[has_res], function(cn)
    sum(!is.na(res[[cn]]) & trimws(res[[cn]]) != ""), integer(1))
  # Joined columns: most frequent values in this source's samples rather than the whole file
  cols$top_values[has_res] <- vapply(cols$res_column[has_res], function(cn) top_values(res[[cn]]), character(1))
  cols$OTAv3_column <- core_columns_of(cols$res_column, opts)
  # A join key holds the same values as the sample ID or ID column it matched
  key <- cols$status == "join key"
  cols$OTAv3_column[key] <- ifelse(cols$joined_to[key] %in% c("sample_id", "key"), "sample_id",
                                   core_columns_of(cols$joined_to[key], opts))
  col_rows[[ds]] <- cols
  for (col in value_map_cols) {
    s <- trace_source(res, col, opts)
    value_rows[[col]][[ds]] <- data.frame(data_source = ds, data_category = sources[["Data Category"]][i],
                                          raw_column = s$column, raw_value = s$raw_value, value = core[[col]])
  }
}

# ---- Combined table and reports ----
sample_meta <- do.call(rbind, core_rows)
rownames(sample_meta) <- NULL
write.table(sample_meta, file.path(summary_dir, "OTAv3_sample_metadata.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")
write.table(do.call(rbind, report_rows), file.path(summary_dir, "metadata_report.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

# cancer_type -> Tissue_Origin counts per source, to review lineage_rules and the OTAv2 values
mapping <- aggregate(sample_id ~ data_source + cancer_type + Tissue_Origin,
                     data = transform(sample_meta, cancer_type = ifelse(is.na(cancer_type), "<none>", cancer_type)),
                     FUN = length)
names(mapping)[names(mapping) == "sample_id"] <- "n_samples"
write.table(mapping[order(mapping$data_source, -mapping$n_samples), ], file.path(summary_dir, "tissue_origin_mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Raw column and value -> clean value counts per source for the other categorical core columns.
# raw_column <none>: no metadata value, so the clean value is the default (from Data Category, sample_id, ...).
for (col in value_map_cols) {
  v <- rbindlist(value_rows[[col]])
  for (cn in c("data_category", "raw_column", "raw_value", "value")) v[[cn]][is.na(v[[cn]])] <- "<none>"
  v <- v[, .(n_samples = .N), by = .(data_source, data_category, raw_column, raw_value, value)]
  setnames(v, "value", col)
  write.table(v[order(data_source, -n_samples)], file.path(summary_dir, paste0(col, "_mapping.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Every column of each source's metadata files: what happened to it, its name in <Data Source Name>_metadata.tsv,
# the OTAv3_sample_metadata.tsv column(s) it is picked for (empty if none) and its most frequent values
cols <- do.call(rbind, col_rows)
cols <- cols[, c("data_source", "file", "column", "status", "joined_to", "n_samples_with_value", "res_column",
                 "OTAv3_column", "top_values")]
names(cols)[names(cols) == "res_column"] <- "source_metadata_column"
write.table(cols, file.path(summary_dir, "column_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Samples per source and cohort whose sample ID (or per-source key) is in the OTAv2 metadata.
# otav2_used is FALSE for sources whose metadata skips OTAv2 (meta_opts use_otav2).
coverage <- rbindlist(otav2_rows)[, .(n_samples = .N, n_in_otav2 = sum(in_otav2), n_not_in_otav2 = sum(!in_otav2)),
                                  by = .(data_source, cohort, otav2_used)]
write.table(coverage, file.path(summary_dir, "otav2_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# For each OTAv3_sample_metadata.tsv column, the data sources with samples missing a value (empty, or
# Unknown for Tissue_Origin) as "<source> (<n missing> of <n samples>)", in spreadsheet order
is_missing <- function(x) is.na(x) | trimws(x) %in% c("", "Unknown")
source_f <- factor(sample_meta$data_source, levels = unique(sample_meta$data_source))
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

print(table(sample_meta$data_source, sample_meta$Tissue_Origin == "Unknown", dnn = c("data_source", "Tissue_Origin unknown")))

# Sample IDs found in more than one data source, counted per combination of sources
dup_ids <- unique(sample_meta$sample_id[duplicated(sample_meta$sample_id)])
if (length(dup_ids)) {
  dup <- sample_meta[sample_meta$sample_id %in% dup_ids, c("sample_id", "data_source")]
  dup_sources <- tapply(dup$data_source, dup$sample_id, function(x) paste(sort(unique(x)), collapse = "; "))
  dup_table <- as.data.frame(table(data_sources = dup_sources), responseName = "n_sample_ids", stringsAsFactors = FALSE)
  dup_table <- dup_table[order(-dup_table$n_sample_ids), ]
  write.table(dup_table, file.path(summary_dir, "duplicated_sample_ids.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(dup_ids), " sample IDs appear in more than one data source:")
  print(dup_table, row.names = FALSE)
}
if (length(skipped)) message("Skipped (no aligned expression file): ", paste(skipped, collapse = ", "))
message("Wrote ", nrow(sample_meta), " samples to ", file.path(summary_dir, "OTAv3_sample_metadata.tsv"))
