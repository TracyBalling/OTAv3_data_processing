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
# Writes to out_dir:
#   OTAv3_sample_metadata.tsv  core columns for all sources
#   <Data Source Name>_metadata.tsv  core columns + every matched column from that source's files
#   metadata_report.tsv        samples matched per source and metadata file
#   tissue_origin_mapping.tsv  cancer_type -> Tissue_Origin counts per source, to review
#   duplicated_sample_ids.tsv  number of sample IDs found in each combination of data sources
# Run from OTAv3_data: Rscript scripts/align_metadata.R [expr_dir] (default OTAv3_qn_ref).

library(data.table)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
expr_dir <- if (length(args) >= 1) args[1] else "OTAv3_qn_ref"

sources_file <- "otav3_data_sources.xlsx"
out_dir <- "OTAv3_metadata"
otav2_meta_file <- "/LJ/CompBio2/share/data/omics/OTAv2/OTAv2_sample_metadata_20260320.csv"
dmc_master_file <- "/LJ/CompBio2/share/data/omics/Cancer_Cell_Compendium_v3/Master_table/Master_cellline.v20261106.csv"
xenostart_meta_file <- "/LJ/CompBio2/share/data/omics/XenoSTART/v20210305/metadata/XenoSTART XPDX Annotation Table.v20220525.xlsx"
b7h4_rna_map_file <- "/LJ/CompBio2/share/data/omics/OTAv3/0.rawdata/SGN-B7H4/SGN-B7H4__RNAseq_Mapping_final_20250513_20250707_ENCRYPT.tsv"
herranz_meta_file <- "/LJ/CompBio2/share/data/omics/OTAv3/0.rawdata/HerranzOrs2026_Organoid_RNAseq/HerranzOrs2026_organoid_sample_metadata.tsv"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(paste0(out_dir, "/summary_files"), showWarnings = FALSE)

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

expr_samples <- function(out_name) {
  f <- file.path(expr_dir, paste0(out_name, "_aligned.Rdata"))
  if (!file.exists(f)) return(NULL)
  e <- new.env()
  load(f, envir = e)
  rownames(e$expr_qn)
}

# ---- Joining ----
id_col_re <- "patient|sample|subj|case|model"

# Joins d to res on the d column (with unique values) and key vector that share the most samples.
# keys: named list of vectors parallel to res$sample_id. Candidate ID columns and keys are compared
# with leading/trailing whitespace removed (the expression sample IDs are already trimmed).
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
  if (best$n == 0) return(list(res = res, n = 0, n_trimmed = 0, on = NA_character_))
  join_col <- d[[best$col]]
  n_trimmed <- sum(trimws(join_col) != join_col, na.rm = TRUE)
  m <- d[match(keys[[best$key]], trimws(join_col), incomparables = NA), setdiff(names(d), best$col), drop = FALSE]
  m <- m[, colSums(!is.na(m) & m != "") > 0, drop = FALSE]
  # ID columns are kept trimmed so later files can join on them
  for (cn in grep(id_col_re, names(m), ignore.case = TRUE, value = TRUE)) m[[cn]] <- trimws(m[[cn]])
  names(m) <- make.unique(c(names(res), names(m)))[-seq_len(ncol(res))]
  list(res = cbind(res, m), n = best$n, n_trimmed = n_trimmed, on = paste0(best$col, " = ", best$key))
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

# First non-missing value over the candidate columns (in order), including make.unique copies (col.1)
pick <- function(raw, cand, norm = identity) {
  base <- sub("\\.[0-9]+$", "", names(raw))
  out <- rep(NA_character_, nrow(raw))
  for (b in cand) for (cn in names(raw)[base == b]) {
    v <- as.character(raw[[cn]])
    v[trimws(v) %in% c("", "NA", "N/A", "-")] <- NA
    v <- norm(v)
    fill <- is.na(out) & !is.na(v)
    out[fill] <- v[fill]
  }
  out
}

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

harmonize <- function(raw, ds, category, opts) {
  ids <- raw$sample_id
  cancer_type <- coalesce(pick(raw, c("OncotreePrimaryDisease", "primary_disease", "detailed_category", "CANCER_TYPE",
                                      "Cancertype", "Tumor.type", "primary_tumour_type", "MHTERM.sm", "indication",
                                      "diagnoses.primary_diagnosis")),
                          if (is.null(opts$cancer_type)) NA_character_ else opts$cancer_type)
  core <- data.frame(
    sample_id = ids,
    data_source = ds,
    cohort = coalesce(pick(raw, "cohort"), ds),
    patient_id = pick(raw, c("PATIENT_ID", "PatientID", "patientID", "Case.ID", "individual_ID", "SUBJID", "USUBJID")),
    Tissue_Origin = coalesce(pick(raw, c("Tissue_Origin", "OncotreeLineage")), lineage_from_text(cancer_type), "Unknown"),
    Sample_Type = coalesce(pick(raw, "Sample_Type"), unname(category_type[category])),
    Clinical_PreClinical = coalesce(pick(raw, "Clinical_PreClinical"),
                                    if (identical(category, "Clinical tumor")) "Clinical" else "Pre_Clinical"),
    Tumor_Normal = coalesce(pick(raw, "Tumor_Normal"),
                            ifelse(pick(raw, "OncotreePrimaryDisease") %in% "Non-Cancerous", "Immortalised Normal", NA),
                            "Tumor"),
    cancer_type = cancer_type,
    OncotreeCode = pick(raw, c("OncotreeCode", "OncotreeCode.x")),
    primary_metastatic = pick(raw, c("PrimaryOrMetastasis", "PrimaryMetastasis", "Tumor.status", "Tumor.Descriptor",
                                     "BIOPSY_ORIGIN", "MHTUSPRD", "sample_type", "_sample_type"), norm_primary_met),
    SampleCollectionSite = pick(raw, c("SampleCollectionSite", "BIOPSY_SITE", "CollectionSite", "Harvest.site",
                                       "metastasis_anatomic_site", "PRBALOC")),
    sex = pick(raw, c("sex", "SEX", "Sex", "GENDER", "Gender", "gender", "_gender", "demographic.gender"), norm_sex),
    age = pick(raw, c("AGE", "Age", "AAGE", "age_at_attendance")),
    timepoint = coalesce(pick(raw, c("TIME_POINT", "TIME_POINTS", "TIME", "VISIT", "SGN_B7H4_time", "tempus.prepost")),
                         ifelse(grepl(timepoint_re, ids), sub(timepoint_re, "\\1", ids), NA)),
    pam50 = pick(raw, c("pam50", "SUBTYPE_PAM50", "PAM50_SUBTYPE")),
    stringsAsFactors = FALSE)
  if (!is.null(opts$core)) core <- opts$core(core, raw)
  core
}

# ---- Per-source options ----
# key: function(sample_ids) -> IDs used by the metadata files. extra_paths: metadata files used in
# addition to the spreadsheet's (joined first). reader: replaces read_meta for the spreadsheet's paths.
# use_otav2: FALSE to skip the OTAv2 metadata. cancer_type: default when the files have none.
# core: function(core, raw) -> core, for source-specific fixes.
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
    core = function(core, raw) {
      met <- pick(raw, "organoid_derived_from_metastasis")
      core$primary_metastatic <- coalesce(core$primary_metastatic,
                                          ifelse(met == "Yes", "Metastatic", ifelse(met == "No", "Primary", NA)))
      core$SampleCollectionSite <- coalesce(core$SampleCollectionSite, pick(raw, "anatomic_site_primary"))
      core
    })
)

# ---- Align each data source ----
sources <- as.data.frame(read_excel(sources_file), check.names = FALSE)
meta_cache <- list()
core_rows <- list()
report_rows <- list()
skipped <- character(0)

for (i in seq_len(nrow(sources))) {
  ds <- sources[["Data Source Name"]][i]
  out_name <- gsub("[^A-Za-z0-9._-]+", "_", ds)
  message("== ", ds)
  ids <- expr_samples(out_name)
  if (is.null(ids)) {
    message("  skipped: no ", out_name, "_aligned.Rdata in ", expr_dir)
    skipped <- c(skipped, ds)
    next
  }
  opts <- meta_opts[[ds]]
  if (is.null(opts)) opts <- list()

  mp <- sources[["Metadata Path"]][i]
  paths <- if (is.na(mp)) character(0) else trimws(strsplit(mp, ",")[[1]])
  paths <- paths[paths != ""]
  paths <- c(opts$extra_paths, paths)
  paths <- if (isFALSE(opts$use_otav2)) setdiff(paths, otav2_meta_file) else union(paths, otav2_meta_file)

  res <- data.frame(sample_id = ids, stringsAsFactors = FALSE)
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
        next
      }
      j <- attach_meta(res, d, c(base_keys, id_keys(res)))
      if (j$n == 0 && pass == 1) { retry <- c(retry, p); next }
      res <- j$res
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
  write.table(cbind(core, res[, -1, drop = FALSE]), file.path(out_dir, paste0(out_name, "_metadata.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# ---- Combined table and reports ----
sample_meta <- do.call(rbind, core_rows)
rownames(sample_meta) <- NULL
write.table(sample_meta, file.path(out_dir, "summary_files/OTAv3_sample_metadata.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")
write.table(do.call(rbind, report_rows), file.path(out_dir, "summary_files/metadata_report.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

# cancer_type -> Tissue_Origin counts per source, to review lineage_rules and the OTAv2 values
mapping <- aggregate(sample_id ~ data_source + cancer_type + Tissue_Origin,
                     data = transform(sample_meta, cancer_type = ifelse(is.na(cancer_type), "<none>", cancer_type)),
                     FUN = length)
names(mapping)[names(mapping) == "sample_id"] <- "n_samples"
write.table(mapping[order(mapping$data_source, -mapping$n_samples), ], file.path(out_dir, "summary_files/tissue_origin_mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(table(sample_meta$data_source, sample_meta$Tissue_Origin == "Unknown", dnn = c("data_source", "Tissue_Origin unknown")))

# Sample IDs found in more than one data source, counted per combination of sources
dup_ids <- unique(sample_meta$sample_id[duplicated(sample_meta$sample_id)])
if (length(dup_ids)) {
  dup <- sample_meta[sample_meta$sample_id %in% dup_ids, c("sample_id", "data_source")]
  dup_sources <- tapply(dup$data_source, dup$sample_id, function(x) paste(sort(unique(x)), collapse = "; "))
  dup_table <- as.data.frame(table(data_sources = dup_sources), responseName = "n_sample_ids", stringsAsFactors = FALSE)
  dup_table <- dup_table[order(-dup_table$n_sample_ids), ]
  write.table(dup_table, file.path(out_dir, "summary_files/duplicated_sample_ids.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(dup_ids), " sample IDs appear in more than one data source:")
  print(dup_table, row.names = FALSE)
}
if (length(skipped)) message("Skipped (no aligned expression file): ", paste(skipped, collapse = ", "))
message("Wrote ", nrow(sample_meta), " samples to ", file.path(out_dir, "OTAv3_sample_metadata.tsv"))
