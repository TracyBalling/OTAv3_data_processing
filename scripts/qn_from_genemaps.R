#!/usr/bin/env Rscript
# Takes the gene-name standardization from the
# <Data Source Name>_genemap.Rdata files written by align_genenames_v2.R.
# Reads each expression file in the Expression Path column of otav3_data_sources.xlsx
# (csv/txt/tsv/RData), renames genes with gene_map$std, converts to log2(TPM + 1) and
# quantile-normalizes. qn_genes chooses which genes are kept and normalized:
#   "ref" only genes found in at least one reference dataset (in_any_ref in ref_genes_file,
#         gene_dataset_membership.tsv from examine_gene_union.R)
#   "all" all standardized genes in each source
# Sources are normalized to the target distribution as in quantile_normalize.R. In "ref" mode only,
# targeted panels with fewer than panel_max_genes genes are instead normalized to the distribution of
# the same genes in the QN'd panel_ref_sources samples; in "all" mode they use the common target.
# Writes one <Data Source Name>_aligned.Rdata per spreadsheet row to OTAv3_qn_<qn_genes>, histograms
# of the raw, log2(TPM + 1) and QN values (and of the panel reference values for panels), and a
# diagnostics report.
# Each output holds (samples x genes, like the OTAv1 *_log2TPM_mat objects):
#   expr_qn     log2(TPM + 1), quantile-normalized
#   gene_map    raw -> standardized gene name (all genes, from the genemap file)
#   source_info the spreadsheet row
# Run from OTAv3_data: Rscript scripts/qn_from_genemaps.R [ref|all] (default ref).

library(data.table)
library(readxl)
library(preprocessCore)

args <- commandArgs(trailingOnly = TRUE)
qn_genes <- match.arg(if (length(args) >= 1) args[1] else "ref", c("ref", "all"))

sources_file <- "otav3_data_sources.xlsx"
genemap_dir <- "OTAv3_genemaps"
out_dir <- paste0("OTAv3_qn_", qn_genes)
hist_dir <- file.path(out_dir, "histograms")
target_file <- "2.0.QantileNorm_target_distribution.csv"
ref_genes_file <- file.path(genemap_dir, "gene_dataset_membership.tsv")
# In "ref" mode, sources with fewer genes than this (the ~2.5K-gene PALOMA2/3 and A4061032/79 panels)
# are normalized to panel_ref_sources, which must come earlier in the spreadsheet
panel_max_genes <- 3000
panel_ref_sources <- c("TCGATarget") #, "Tempus PanCan 2026")
n_hist_sample <- 2e6
dmc_master_file <- "/LJ/CompBio2/share/data/omics/Cancer_Cell_Compendium_v3/Master_table/Master_cellline.v20261106.csv"
hcmi_meta_file <- "/LJ/CompBio2/share/data/omics/HCMI/OTA_HCMI_sample_metadata.tsv"

dir.create(hist_dir, showWarnings = FALSE, recursive = TRUE)
message("QN genes: ", qn_genes, "; writing to ", out_dir)

# ---- Gene maps from align_genenames_v2.R ----
pair_re <- "^(.+)\\((ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?)\\)$"

load_gene_map <- function(out_name) {
  f <- file.path(genemap_dir, paste0(out_name, "_genemap.Rdata"))
  if (!file.exists(f)) stop("no gene map: ", f)
  e <- new.env()
  load(f, envir = e)
  e$gene_map
}

# gene_map rows must line up with the file's gene rows; a mismatch means the genemap file is stale.
# raw is the single ID column, the symbol column of an Ensembl + symbol pair, or the symbol part of
# "SYMBOL(ENSG...)" (see align_gene_ids in align_genenames_v2.R).
check_gene_map <- function(gene_map, annot) {
  if (nrow(gene_map) != nrow(annot))
    stop("gene map has ", nrow(gene_map), " genes but the expression file has ", nrow(annot))
  ids <- c(lapply(annot, as.character), list(sub(pair_re, "\\1", as.character(annot[[1]]))))
  if (!any(vapply(ids, identical, logical(1), gene_map$raw)))
    stop("gene map raw names do not match the expression file's gene IDs")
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
# col_pattern keeps only matching sample columns at read time (for the 8.4G TcgaTargetGtex file).
read_text <- function(path, transpose = FALSE, col_pattern = NULL) {
  sel <- NULL
  if (!is.null(col_pattern)) {
    hdr <- names(fread(path, nrows = 0))
    sel <- c(hdr[1], grep(col_pattern, hdr, value = TRUE))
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

read_source <- function(path, opts) {
  if (grepl("\\.rdata$", path, ignore.case = TRUE)) read_rdata(path, opts$objects)
  else read_text(path, isTRUE(opts$transpose), opts$col_pattern)
}

# ---- Quantile normalization ----
target <- sort(read.csv(target_file, row.names = 1)$x)

# Converts values to log2(TPM + 1), the scale of the QN target. units is the spreadsheet's
# Preferred Expression Version (or a source_opts override); CPM is treated like TPM.
to_log2tpm1 <- function(x, units) {
  u <- tolower(gsub("\\s", "", units))
  if (is.na(u)) stop("no units given; set Preferred Expression Version or a units override")
  if (grepl("log2?\\(tpm\\+1\\)", u)) return(x)
  if (u == "log2(tpm+0.001)") return(log2(pmax(2^x - 0.001, 0) + 1))
  if (u %in% c("tpm", "lineartpm", "cpm")) return(log2(x + 1))
  if (u == "log2cpm") return(log2(2^x + 1))
  stop("unknown units: ", units)
}

# The target has one value per gene (16690) while each dataset has its own gene count, so
# the target's distribution is resampled to the dataset's number of genes.
fit_target <- function(tgt, n) {
  if (length(tgt) == n) return(tgt)
  approx(x = (seq_along(tgt) - 0.5) / length(tgt), y = tgt,
         xout = (seq_len(n) - 0.5) / n, rule = 2)$y
}

ref_genes <- with(read.delim(ref_genes_file, stringsAsFactors = FALSE), gene[in_any_ref])

# QN'd samples x genes matrices of panel_ref_sources, filled in as they are processed
panel_ref <- list()

# Target for a small panel: mean quantiles over all panel_ref_sources samples of the panel's genes.
# Genes missing from one source are skipped in its samples (determine.target interpolates each
# sample to length(genes)). Per-source targets are weighted by sample count, which equals
# determine.target on the combined samples.
panel_target <- function(genes) {
  missing <- setdiff(panel_ref_sources, names(panel_ref))
  if (length(missing))
    stop("panel reference not yet normalized (must come earlier in the spreadsheet): ", paste(missing, collapse = ", "))
  n <- length(genes)
  tgt <- vapply(panel_ref, function(m)
    nrow(m) * normalize.quantiles.determine.target(t(m[, intersect(genes, colnames(m)), drop = FALSE]),
                                                   target.length = n), numeric(n))
  rowSums(tgt) / sum(vapply(panel_ref, nrow, integer(1)))
}

# Histogram of the QN'd panel_ref_sources values of a panel's genes, and of the target built from them
plot_panel_ref_hist <- function(genes, qn_target, ds, file) {
  ref_vals <- unlist(lapply(panel_ref, function(m) m[, intersect(genes, colnames(m)), drop = FALSE]),
                     use.names = FALSE)
  ref_vals <- ref_vals[!is.na(ref_vals)]
  if (length(ref_vals) > n_hist_sample) ref_vals <- ref_vals[sample.int(length(ref_vals), n_hist_sample)]
  n_found <- sum(genes %in% unique(unlist(lapply(panel_ref, colnames))))
  ref_name <- paste(panel_ref_sources, collapse = " + ")
  breaks <- seq(min(ref_vals, qn_target), max(ref_vals, qn_target), length.out = 101)
  png(file, width = 1400, height = 600, res = 120)
  par(mfrow = c(1, 2))
  hist(ref_vals, breaks = breaks, col = "grey70", border = "white",
       main = paste0(ref_name, " QN values, ", n_found, " of ", length(genes), " ", ds, " genes"),
       xlab = "log2(TPM + 1)")
  hist(qn_target, breaks = breaks, col = "steelblue", border = "white",
       main = paste(ds, "QN target"), xlab = "log2(TPM + 1)")
  dev.off()
}

plot_hist <- function(raw, log2tpm, qn, units, ds, file) {
  raw <- raw[!is.na(raw)]
  log2tpm <- log2tpm[!is.na(log2tpm)]
  qn <- qn[!is.na(qn)]
  # The two log2(TPM + 1) panels share breaks so they can be compared; raw data is in its own units
  breaks <- seq(min(log2tpm, qn), max(log2tpm, qn), length.out = 101)
  png(file, width = 2000, height = 600, res = 120)
  par(mfrow = c(1, 3))
  hist(raw, breaks = 100, col = "grey85", border = "white",
       main = paste(ds, "raw"), xlab = units)
  hist(log2tpm, breaks = breaks, col = "grey70", border = "white",
       main = paste(ds, "log2(TPM + 1), before QN"), xlab = "log2(TPM + 1)")
  hist(qn, breaks = breaks, col = "steelblue", border = "white",
       main = paste(ds, "after QN"), xlab = "log2(TPM + 1)")
  dev.off()
}

# ---- Per-source options ----
# transpose: file is samples x genes. col_pattern: sample columns to read. objects: RData objects to use.
# keep: function(samples, src) -> logical, selects this row's samples when files are shared.
# units: overrides the spreadsheet's Preferred Expression Version.
dmc_keep <- function(model_type) function(samples, src) {
  cm <- read.csv(dmc_master_file, colClasses = "character")
  cm$ModelType[match(samples, cm$PfizerName)] %in% model_type
}
prc_keep <- function(species, tissue = NULL) function(samples, src) {
  ss <- src$env$sample_summary[samples, , drop = FALSE]
  ss$Species.Strains.Hosts %in% species & (if (is.null(tissue)) TRUE else ss$Tissue %in% tissue)
}
hcmi_keep <- function(type_pattern) function(samples, src) {
  meta <- read.delim(hcmi_meta_file, check.names = FALSE, colClasses = "character")
  meta <- meta[match(samples, rownames(meta)), ]
  meta$cohort %in% "HCMI-CMDC" & grepl(type_pattern, meta$type)
}
prc_objects <- c("TPM_all_hg38", "TPM_all_xeno")

source_opts <- list(
  "DMC26Q3 cell line" = list(transpose = TRUE, keep = dmc_keep("Cell Line")),
  "DMC26Q3 organoid"  = list(transpose = TRUE, keep = dmc_keep("Organoid")),
  "GTEX"              = list(col_pattern = "^GTEX-"),
  # Spreadsheet says TPM, but XenoSTART_log2TPM_mat.RData (combine_xenostart_tpm.R) is log2(TPM + 1)
  # "XenoSTART"         = list(units = "log2(TPM+1)"),
  "PRC26Q1_CDX"       = list(objects = prc_objects, keep = prc_keep("CDX")),
  "PRC26Q1_PDX"       = list(objects = prc_objects, keep = prc_keep("PDX")),
  "PRC26Q1_celline"   = list(objects = prc_objects, keep = prc_keep("Human", "Cell_line")),
  "PRC26Q1_patient"   = list(objects = prc_objects, keep = prc_keep("Human", "Tumor")),
  # hcmi_tpmqn is already log2(TPM + 1) quantile-normalized
  "HCMI organoid"     = list(objects = "hcmi_tpmqn", keep = hcmi_keep("Organoid"), units = "log2(TPM+1)"),
  "HCMI patient"      = list(objects = "hcmi_tpmqn", keep = hcmi_keep("^patient$"), units = "log2(TPM+1)"),
  "HCMI cell line"    = list(objects = "hcmi_tpmqn", keep = hcmi_keep("^cell_line$"), units = "log2(TPM+1)")
)

# ---- Align and normalize each data source ----
sources <- as.data.frame(read_excel(sources_file), check.names = FALSE)

diag_rows <- list()
unresolved_rows <- list()
before_sets <- list()
after_sets <- list()
collapse_rows <- list()
failed <- character(0)

# Consecutive rows that share a file (DMC, PRC, HCMI) reuse the last read
cache_key <- NULL
src <- NULL

for (i in seq_len(nrow(sources))) {
  ds <- sources[["Data Source Name"]][i]
  path <- sources[["Expression Path"]][i]
  message("== ", ds)
  if (is.na(path)) { message("  skipped: no Expression Path"); next }
  path <- resolve_path(path)
  if (is.na(path)) {
    message("  FAILED: file not found: ", sources[["Expression Path"]][i])
    failed <- c(failed, ds)
    next
  }
  opts <- source_opts[[ds]]
  out_name <- gsub("[^A-Za-z0-9._-]+", "_", ds)

  ok <- tryCatch({
    gene_map <- load_gene_map(out_name)
    key <- paste(path, deparse(opts[c("transpose", "col_pattern", "objects")]))
    if (!identical(key, cache_key)) {
      src <- NULL; cache_key <- NULL; invisible(gc())
      src <- read_source(path, opts)
      cache_key <- key
      message("  read ", nrow(src$mat), " genes x ", ncol(src$mat), " samples")
    }
    check_gene_map(gene_map, src$annot)

    m <- src$mat
    if (!is.null(opts$keep)) {
      m <- m[, opts$keep(colnames(m), src), drop = FALSE]
      message("  kept ", ncol(m), " of ", ncol(src$mat), " samples")
    }
    if (ncol(m) == 0) stop("no samples selected")
    # Leading/trailing whitespace in sample IDs (trimmed after keep, which matches the IDs as given)
    trimmed <- trimws(colnames(m))
    n_trimmed <- sum(trimmed != colnames(m))
    if (n_trimmed) message("  removed leading/trailing whitespace from ", n_trimmed, " sample IDs")
    colnames(m) <- trimmed
    if (anyDuplicated(colnames(m))) stop("duplicated sample names")
    before <- gene_map$raw
    std <- gene_map$std
    status <- gene_map$status

    # Collapse names that standardize to the same symbol, keeping the highest-mean gene row
    gene_means <- rowMeans(m, na.rm = TRUE)
    ord <- order(std, -gene_means)
    keep <- ord[!duplicated(std[ord])]
    expr_mat <- t(m[keep, , drop = FALSE])
    colnames(expr_mat) <- std[keep]
    rm(m); invisible(gc())
    std_genes <- colnames(expr_mat)
    use <- !is.na(std_genes) & std_genes != ""
    if (qn_genes == "ref") use <- use & std_genes %in% ref_genes
    expr_mat <- expr_mat[, use, drop = FALSE]
    message("  QN on ", ncol(expr_mat), " of ", length(std_genes), " standardized genes (", qn_genes, ")")
    if (ncol(expr_mat) == 0) stop("no genes to normalize")

    # Quantile normalization works on columns, so samples must be columns (genes x samples)
    units <- if (!is.null(opts$units)) opts$units else sources[["Preferred Expression Version"]][i]
    log2tpm <- to_log2tpm1(expr_mat, units)
    log2tpm_range <- range(log2tpm, na.rm = TRUE)
    message("  units '", units, "' -> log2(TPM + 1) range ", paste(signif(log2tpm_range, 3), collapse = " to "))
    if (log2tpm_range[1] < 0 || log2tpm_range[2] > 21)
      warning(ds, ": log2(TPM + 1) range ", paste(signif(log2tpm_range, 3), collapse = " to "),
              " is outside 0-21; check its units", call. = FALSE)
    is_panel <- qn_genes == "ref" && ncol(log2tpm) < panel_max_genes
    qn_target_name <- if (is_panel) paste(panel_ref_sources, collapse = " + ") else target_file
    qn_target <- if (is_panel) panel_target(colnames(log2tpm)) else fit_target(target, ncol(log2tpm))
    message("  QN target: ", qn_target_name)
    if (is_panel)
      plot_panel_ref_hist(colnames(log2tpm), qn_target, ds,
                          file.path(hist_dir, paste0(out_name, "_panel_reference_histogram.png")))
    expr_qn <- t(normalize.quantiles.use.target(t(log2tpm), target = qn_target))
    dimnames(expr_qn) <- dimnames(expr_mat)
    if (qn_genes == "ref" && ds %in% panel_ref_sources) panel_ref[[ds]] <- expr_qn

    idx <- sample.int(length(log2tpm), min(length(log2tpm), n_hist_sample))
    plot_hist(raw = expr_mat[idx], log2tpm = log2tpm[idx], qn = expr_qn[idx], units = units, ds = ds,
              file = file.path(hist_dir, paste0(out_name, "_QN_histogram.png")))
    rm(log2tpm); invisible(gc())

    source_info <- sources[i, , drop = FALSE]
    out_file <- file.path(out_dir, paste0(out_name, "_aligned.Rdata"))
    save(expr_qn, gene_map, source_info, file = out_file)
    message("  wrote ", nrow(expr_mat), " samples x ", ncol(expr_mat), " genes to ", out_file)
    rm(expr_qn)

    multi <- std %in% std[duplicated(std)]
    collapse_rows[[ds]] <- data.frame(dataset = rep(ds, sum(multi)), std = std[multi], raw = before[multi],
                                      status = status[multi], stringsAsFactors = FALSE)
    diag_rows[[ds]] <- data.frame(
      dataset = ds,
      n_samples = nrow(expr_mat),
      n_trimmed = n_trimmed,
      units = units,
      min_log2tpm1 = log2tpm_range[1],
      max_log2tpm1 = log2tpm_range[2],
      n_genes = length(before),
      n_NA_or_blank = sum(is.na(before) | before == ""),
      n_ensembl_id = sum(grepl("^ENSG", before)),
      n_ensembl_versioned = sum(grepl("^ENSG[0-9]+\\.[0-9]+$", before)),
      n_whitespace = sum(grepl("\\s", before)),
      n_lowercase = sum(grepl("[a-z]", before)),
      n_duplicated = sum(duplicated(before)),
      n_dup_after = sum(duplicated(std)),
      n_changed = sum(before != std, na.rm = TRUE),
      n_ensembl_mapped = sum(status == "ensembl"),
      n_approved = sum(status == "approved"),
      n_prev_symbol = sum(status == "prev_symbol"),
      n_alias = sum(status == "alias"),
      n_unresolved = sum(status == "unresolved"),
      n_after = length(std_genes),
      n_collapsed = length(before) - length(std_genes),
      n_qn_genes = ncol(expr_mat),
      qn_genes = qn_genes,
      qn_target = qn_target_name,
      stringsAsFactors = FALSE)
    unresolved <- before[status == "unresolved"]
    unresolved_rows[[ds]] <- data.frame(dataset = rep(ds, length(unresolved)), gene = unresolved,
                                        stringsAsFactors = FALSE)
    before_sets[[ds]] <- unique(before[!is.na(before)])
    after_sets[[ds]] <- std_genes
    rm(expr_mat); invisible(gc())
    TRUE
  }, error = function(err) {
    message("  FAILED: ", conditionMessage(err))
    FALSE
  })
  if (!ok) failed <- c(failed, ds)
}
rm(src, panel_ref); invisible(gc())

# ---- Reports ----
report <- do.call(rbind, diag_rows)
write.table(report, file.path(out_dir, "gene_name_report.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, unresolved_rows), file.path(out_dir, "unresolved_gene_names.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, collapse_rows), file.path(out_dir, "collapsed_gene_names.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(t(report))

message("Sample IDs with leading/trailing whitespace removed:")
print(report[, c("dataset", "n_samples", "n_trimmed")], row.names = FALSE)

# Returns the data source x data source matrix of shared gene counts (diagonal = genes per source)
cross_summary <- function(sets, label) {
  cnt <- table(unlist(sets, use.names = FALSE))
  message(sprintf("%s: %d unique genes; %d in all datasets; %d in >=2 datasets",
                  label, length(cnt), sum(cnt == length(sets)), sum(cnt >= 2)))
  ov <- sapply(sets, function(a) sapply(sets, function(b) length(intersect(a, b))))
  print(ov)
  invisible(ov)
}

cross_table_bf <- cross_summary(before_sets, "Before standardization")
cross_table_af <- cross_summary(after_sets, "After standardization")
write.table(cross_table_bf, file.path(out_dir, "gene_overlap_before.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(cross_table_af, file.path(out_dir, "gene_overlap_after.tsv"), sep = "\t", quote = FALSE, col.names = NA)

# ---- Summary plots (heatmaps of the overlap tables, samples/genes barplot) ----
source("scripts/plot_alignment_summary.R")

if (length(failed)) message("FAILED data sources: ", paste(failed, collapse = ", "))
