# Settings and functions shared by the OTAv3 scripts. Each script sources this first:
#   source("scripts/otav3_common.R")
# Paths are relative to OTAv3_data, which the scripts are run from.
# Output directories keep summary tables in <dir>/summary_files and per-source Rdata files in
# <dir>/green (green and orange data sources) or <dir>/red, from the spreadsheet's Pfizer privacy category.

library(data.table)
library(readxl)

# ---- Files and directories ----
summary_subdir <- function(dir) file.path(dir, "summary_files")

sources_file <- "otav3_data_sources.xlsx"
# Downloaded from https://www.genenames.org/download/archive/ on 10/29/2026
hgnc_file <- "hgnc_complete_set_2026-10-29.txt"
target_file <- "2.0.QantileNorm_target_distribution.csv"
# <Data Source Name>_genemap.Rdata from align_genenames_v2.R
genemap_dir <- "OTAv3_genemaps"
# Per-gene dataset membership from examine_gene_union.R; in_any_ref picks the "ref" QN genes
ref_genes_file <- file.path(summary_subdir(genemap_dir), "gene_dataset_membership.tsv")
# <Data Source Name>_aligned.Rdata from qn_from_genemaps.R used by the downstream scripts
default_expr_dir <- "OTAv3_qn_ref"
metadata_dir <- "OTAv3_metadata"
metadata_summary_dir <- summary_subdir(metadata_dir)

dmc_master_file <- "/LJ/CompBio2/share/data/omics/Cancer_Cell_Compendium_v3/Master_table/Master_cellline.v20261106.csv"
hcmi_meta_file <- "/LJ/CompBio2/share/data/omics/HCMI/hcmi_all_metadata.tsv"
otav2_meta_file <- "/LJ/CompBio2/share/data/omics/OTAv2/OTAv2_sample_metadata_20261202.csv"
b7h4_rna_map_file <- "/LJ/CompBio2/share/data/omics/OTAv3/0.rawdata/SGN-B7H4/SGN-B7H4__RNAseq_Mapping_final_20250513_20250707_ENCRYPT.tsv"
# Study (_study: GTEX, TCGA or TARGET) of each sample in the TcgaTargetGtex expression file
tcga_target_gtex_pheno_file <- "/LJ/CompBio2/share/data/omics/TCGA_Target_GTEX/TcgaTargetGTEX_phenotype.txt"

# Reference datasets (file names, see safe_name); genes in any of them are the "ref" QN genes
ref_datasets <- c("Tempus_PanCan_2026", "TCGA", "DMC26Q3_cell_line")
n_cores <- 8

# "SYMBOL(ENSG...)" gene IDs (CrownBio)
pair_re <- "^(.+)\\((ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?)\\)$"

# ---- Data sources ----
read_sources <- function() as.data.frame(read_excel(sources_file), check.names = FALSE)

# Files in a data source's Expression Path ("," separated; TCGATarget has two)
expression_paths <- function(row) {
  p <- trimws(strsplit(row[["Expression Path"]], ",")[[1]])
  p[p != ""]
}

# Data source name as used in file names (<name>_genemap.Rdata, <name>_aligned.Rdata, ...)
safe_name <- function(ds) gsub("[^A-Za-z0-9._-]+", "_", ds)

# Pfizer privacy category (spreadsheet column) -> Rdata subdirectory
privacy_col <- "Pfizer pivacy category?"
privacy_dirs <- c(green = "green", orange = "green", red = "red")

privacy_dir <- function(dir, category) {
  sub <- unname(privacy_dirs[tolower(trimws(category))])
  if (is.na(sub)) stop("unknown Pfizer privacy category: ", category)
  file.path(dir, sub)
}

# Rdata file of a data source (row is its spreadsheet row): <dir>/<green|red>/<name><suffix>
rdata_file <- function(dir, row, suffix) {
  file.path(privacy_dir(dir, row[[privacy_col]]), paste0(safe_name(row[["Data Source Name"]]), suffix))
}

# Rdata files matching pattern in all privacy subdirectories of dir
list_rdata_files <- function(dir, pattern) {
  list.files(file.path(dir, unique(privacy_dirs)), pattern = pattern, full.names = TRUE)
}

create_output_dirs <- function(dir) {
  for (d in c(file.path(dir, unique(privacy_dirs)), summary_subdir(dir)))
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

load_rdata_obj <- function(f, obj) {
  e <- new.env()
  load(f, envir = e)
  e[[obj]]
}

load_gene_map <- function(row) {
  f <- rdata_file(genemap_dir, row, "_genemap.Rdata")
  if (!file.exists(f)) stop("no gene map: ", f)
  load_rdata_obj(f, "gene_map")
}

# ---- Readers: each returns mat (genes x samples), annot (gene annotation columns), env (RData only) ----

# The spreadsheet sometimes differs from the file name only by case (.Rdata vs .RData)
resolve_path <- function(p) {
  if (file.exists(p)) return(p)
  hit <- list.files(dirname(p), full.names = TRUE)
  hit <- hit[tolower(basename(hit)) == tolower(basename(p))]
  if (length(hit) == 1) {
    message("  using ", hit, " (case differs from spreadsheet)")
    return(hit)
  }
  NA_character_
}

# Leading non-numeric columns are annotation (gene IDs, or sample IDs if transpose); the rest are values.
# samples: if given, only these sample columns are read (for the 8.4G TcgaTargetGtex file).
read_text <- function(path, transpose = FALSE, samples = NULL) {
  sel <- NULL
  if (!is.null(samples)) {
    hdr <- names(fread(path, nrows = 0))
    sel <- c(hdr[1], hdr[hdr %in% samples])
    message("  reading ", length(sel) - 1, " of ", length(hdr) - 1, " sample columns")
  }
  d <- fread(path, select = sel, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  d$Entrez_Gene_Id <- NULL
  is_val <- vapply(d, function(x) is.numeric(x) || is.logical(x), logical(1))
  n_annot <- match(TRUE, is_val) - 1
  if (is.na(n_annot) || n_annot < 1 || !all(is_val[-seq_len(n_annot)]))
    stop("Cannot separate annotation and numeric columns in ", path)
  m <- as.matrix(d[, -seq_len(n_annot), drop = FALSE])
  storage.mode(m) <- "double"
  annot <- d[, seq_len(n_annot), drop = FALSE]
  if (transpose) {
    if (n_annot != 1) stop("Expected one sample ID column in ", path)
    rownames(m) <- annot[[1]]
    m <- t(m)
    annot <- data.frame(gene = rownames(m), stringsAsFactors = FALSE)
  }
  list(mat = m, annot = annot)
}

# obj_names are genes x samples matrices/data frames with identical rows; they are cbind-ed.
read_rdata <- function(path, obj_names = NULL) {
  e <- new.env()
  load(path, envir = e)
  if (is.null(obj_names)) obj_names <- ls(e)
  if (length(obj_names) == 0 || !all(obj_names %in% ls(e)))
    stop("Objects not found in ", path, ": ", paste(obj_names, collapse = ", "))
  mats <- lapply(obj_names, function(o) as.matrix(get(o, envir = e)))
  genes <- rownames(mats[[1]])
  if (!all(vapply(mats, function(m) identical(rownames(m), genes), logical(1))))
    stop("Gene rows differ between objects in ", path)
  rm(list = obj_names, envir = e)
  list(mat = do.call(cbind, mats), annot = data.frame(gene = genes, stringsAsFactors = FALSE), env = e)
}

# Sample IDs whose _study in tcga_target_gtex_pheno_file is one of study (and, if given, whose
# _sample_type is one of sample_type)
study_samples <- function(study, sample_type = NULL) {
  pheno <- fread(tcga_target_gtex_pheno_file, select = c("sample", "_study", "_sample_type"),
                 data.table = FALSE, colClasses = "character")
  ok <- pheno[["_study"]] %in% study
  if (!is.null(sample_type)) ok <- ok & pheno[["_sample_type"]] %in% sample_type
  pheno$sample[ok]
}

read_source <- function(path, opts) {
  if (grepl("\\.rdata$", path, ignore.case = TRUE)) read_rdata(path, opts$objects)
  else read_text(path, isTRUE(opts$transpose), if (!is.null(opts$study)) study_samples(opts$study, opts$sample_type))
}

# ---- Per-source options ----
# transpose: file is samples x genes. objects: RData objects to use.
# study: _study values (tcga_target_gtex_pheno_file) of the TcgaTargetGtex sample columns to read.
# sample_type: with study, only samples with these _sample_type values are read.
# keep: function(samples, src) -> logical, selects this row's samples when files are shared.
# units: overrides the spreadsheet's Expression Units ("," separated, one per file, for
# sources with more than one Expression Path file).
# file_opts: for sources with more than one Expression Path file, one list per file (NULL for none) of
# options that replace the source's for that file.
dmc_keep <- function(model_type) function(samples, src) {
  cm <- read.csv(dmc_master_file, colClasses = "character")
  cm$ModelType[match(samples, cm$PfizerName)] %in% model_type
}
prc_keep <- function(species, tissue = NULL) function(samples, src) {
  ss <- src$env$sample_summary[samples, , drop = FALSE]
  ss$Species.Strains.Hosts %in% species & (if (is.null(tissue)) TRUE else ss$Tissue %in% tissue)
}
# TCGA and TARGET share the TcgaTargetGtex-derived files; their sample IDs start with the study name
study_keep <- function(study) function(samples, src) startsWith(samples, paste0(study, "-"))

# HCMI Specimen.Type -> OTAv3 HCMI data source: 
# 3D -> organoid; 
# 2D, cell line or adherent suspension -> cell line; 
# original cells, pleural effusion or solid tissue -> patient. 
# Anything else (Unknown) -> NA.
# This ends up with the following
# HCMI organoid (571): 3D Organoid (542), 3D Neurosphere (28), 3D Air-Liquid Interface Organoid (1)
# HCMI cell line (116) | Adherent Cell Line (93), 2D Modified Conditionally Reprogrammed Cells (16), Mixed Adherent Suspension (7)
# HCMI patient (462) | Solid Tissue (444), Human Original Cells (16), Pleural Effusion (2)
# none (4) | Unknown
hcmi_specimen_class <- function(type) {
  ifelse(grepl("^3D ", type), "organoid",
         ifelse(grepl("^2D |Cell Line|Adherent Suspension", type), "cell line",
                ifelse(type %in% c("Human Original Cells", "Pleural Effusion", "Solid Tissue"), "patient", NA_character_)))
}
hcmi_keep <- function(specimen_class) function(samples, src) {
  meta <- read.delim(hcmi_meta_file, check.names = FALSE, colClasses = "character")
  hcmi_specimen_class(meta$Specimen.Type[match(samples, meta$Sample.ID)]) %in% specimen_class
}

prc_objects <- c("TPM_all_hg38", "TPM_all_xeno")

source_opts <- list(
  "DMC26Q3 cell line" = list(transpose = TRUE, keep = dmc_keep("Cell Line")),
  "DMC26Q3 organoid"  = list(transpose = TRUE, keep = dmc_keep("Organoid")),
  "GTEX"              = list(study = "GTEX"),
  # Expression Path is the BayesPrism tumor file, then TcgaTargetGtex (as for GTEX) for the TCGA
  # normal samples it lacks (Solid Tissue Normal only).
  "TCGA"   = list(keep = study_keep("TCGA"),
                  file_opts = list(NULL, list(study = "TCGA", sample_type = "Solid Tissue Normal"))),
  "TARGET" = list(keep = study_keep("TARGET"),
                  file_opts = list(NULL, list(study = "TARGET", sample_type = "Solid Tissue Normal"))),
  "PRC26Q1_CDX"       = list(objects = prc_objects, keep = prc_keep("CDX")),
  "PRC26Q1_PDX"       = list(objects = prc_objects, keep = prc_keep("PDX")),
  "PRC26Q1_celline"   = list(objects = prc_objects, keep = prc_keep("Human", "Cell_line")),
  "PRC26Q1_patient"   = list(objects = prc_objects, keep = prc_keep("Human", "Tumor")),
  # hcmi_tpmqn is already log2(TPM + 1) quantile-normalized
  "HCMI organoid"     = list(objects = "hcmi_tpmqn", keep = hcmi_keep("organoid")),
  "HCMI patient"      = list(objects = "hcmi_tpmqn", keep = hcmi_keep("patient")),
  "HCMI cell line"    = list(objects = "hcmi_tpmqn", keep = hcmi_keep("cell line"))
)

# Units of a data source: the source_opts override, else the spreadsheet's Expression Units
source_units <- function(row) {
  u <- source_opts[[row[["Data Source Name"]]]]$units
  if (!is.null(u)) u else row[["Expression Units"]]
}

# ---- Expression values ----
# Collapses gene rows of m (genes x samples) whose names standardize to the same symbol, keeping the
# highest-mean row. Returns samples x genes with the standardized names as column names.
collapse_genes <- function(m, std) {
  ord <- order(std, -rowMeans(m, na.rm = TRUE))
  keep <- ord[!duplicated(std[ord])]
  out <- t(m[keep, , drop = FALSE])
  colnames(out) <- std[keep]
  out
}



  
# Converts values to log2(TPM + 1), the scale of the QN target. units is the spreadsheet's
# Expression Units (or a source_opts override); CPM is treated like TPM for the following reasons: 
#
# **1. TPM can't be computed from CPM alone.** You need a length for every gene measured:
# CPM_i = count_i / Σ count_j × 1e6
# TPM_i = (count_i / len_i) / Σ (count_j / len_j) × 1e6
#      = (CPM_i / len_i) / Σ (CPM_j / len_j) × 1e6
# The CPM files carry no gene lengths. And in a panel, Σ covers only the panel's genes, 
# so a "TPM" built from them still wouldn't sit on the same scale as transcriptome-wide TPM.

# **2. Only PALOMA2 (log2CPM) and PALOMA3 (CPM) use CPM, and both are 2,559-gene targeted panels.** 
# The gene count and the `ER.013`-style control names look like the HTG EdgeSeq Oncology Biomarker Panel, though that's unconfirmed. 
# In a probe-based assay like that, each gene is read through one fixed-length probe, 
# so counts don't grow with transcript length. Dividing by gene length would add a bias rather than remove one. 
# If the assay is HTG EdgeSeq, CPM is already the right length-independent measure.

# **3. QN would cancel any per-sample scaling.** 
# Quantile normalization only uses each gene's rank within its sample. 
# Turning CPM into TPM changes two things: a per-sample scale factor, which QN removes anyway, 
# and gene ranks via the length correction, which point 2 says you don't want here. 
# On top of that, in `ref` mode these panels are normalized to the TCGATarget values of the same genes, which takes care of the cross-assay scale.

# **When this would be wrong:** 
# a whole-transcriptome RNA-seq source given in CPM. 
# There, long genes collect more reads, so within-sample ranks are length-biased 
# and QN won't fix that. Such a source would need counts or CPM plus gene lengths 
# and a proper TPM conversion. It's worth checking each new CPM source before treating it like TPM.


to_log2tpm1 <- function(x, units) {
  u <- tolower(gsub("\\s", "", units))
  if (is.na(u)) stop("no units given; set Expression Units or a units override")
  if (grepl("log2?\\(tpm\\+1\\)", u)) return(x)
  if (u == "log2(tpm+0.001)") return(log2(pmax(2^x - 0.001, 0) + 1))
  if (u %in% c("tpm", "lineartpm", "cpm")) return(log2(x + 1))
  if (u == "log2cpm") return(log2(2^x + 1))
  stop("unknown units: ", units)
}

# ---- Gene name reports ----
# Per-source gene name counts (a gene_name_report.tsv row) and the collapsed and unresolved names.
# raw, std, status are the gene_map columns.
gene_name_tables <- function(ds, raw, std, status) {
  multi <- std %in% std[duplicated(std)]
  unresolved <- raw[status == "unresolved"]
  list(
    stats = data.frame(
      n_genes = length(raw),
      n_NA_or_blank = sum(is.na(raw) | raw == ""),
      n_ensembl_id = sum(grepl("^ENSG", raw)),
      n_ensembl_versioned = sum(grepl("^ENSG[0-9]+\\.[0-9]+$", raw)),
      n_whitespace = sum(grepl("\\s", raw)),
      n_lowercase = sum(grepl("[a-z]", raw)),
      n_duplicated = sum(duplicated(raw)),
      n_dup_after = sum(duplicated(std)),
      n_changed = sum(raw != std, na.rm = TRUE),
      n_ensembl_mapped = sum(status == "ensembl"),
      n_approved = sum(status == "approved"),
      n_prev_symbol = sum(status == "prev_symbol"),
      n_alias = sum(status == "alias"),
      n_unresolved = sum(status == "unresolved"),
      # Distinct standardized genes from resolved names (an HGNC approved symbol)
      n_resolved_after = length(unique(std[status != "unresolved"]))),
    collapsed = data.frame(dataset = rep(ds, sum(multi)), std = std[multi], raw = raw[multi],
                           status = status[multi], stringsAsFactors = FALSE),
    unresolved = data.frame(dataset = rep(ds, length(unresolved)), gene = unresolved, stringsAsFactors = FALSE))
}

# Data source x data source matrix of shared gene counts (diagonal = genes per source)
overlap_matrix <- function(sets) sapply(sets, function(a) sapply(sets, function(b) length(intersect(a, b))))

cross_summary <- function(sets, label) {
  cnt <- table(unlist(sets, use.names = FALSE))
  message(sprintf("%s: %d unique genes; %d in all datasets; %d in >=2 datasets",
                  label, length(cnt), sum(cnt == length(sets)), sum(cnt >= 2)))
  ov <- overlap_matrix(sets)
  print(ov)
  invisible(ov)
}

# Writes gene_name_report.tsv, unresolved_gene_names.tsv, collapsed_gene_names.tsv and
# gene_overlap_before/after.tsv to the summary_files directory of out_dir. Returns the report.
write_gene_name_reports <- function(out_dir, diag_rows, unresolved_rows, collapse_rows, before_sets, after_sets) {
  out_dir <- summary_subdir(out_dir)
  report <- do.call(rbind, diag_rows)
  write.table(report, file.path(out_dir, "gene_name_report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, unresolved_rows), file.path(out_dir, "unresolved_gene_names.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, collapse_rows), file.path(out_dir, "collapsed_gene_names.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  print(t(report))
  write.table(cross_summary(before_sets, "Before standardization"), file.path(out_dir, "gene_overlap_before.tsv"),
              sep = "\t", quote = FALSE, col.names = NA)
  write.table(cross_summary(after_sets, "After standardization"), file.path(out_dir, "gene_overlap_after.tsv"),
              sep = "\t", quote = FALSE, col.names = NA)
  invisible(report)
}
