#!/usr/bin/env Rscript
# align_genenames_v2.R: reads each expression file in the Expression Path column of
# otav3_data_sources.xlsx (csv/txt/tsv/RData) and standardizes gene names to current HGNC approved
# symbols.  Writes one <Data Source Name>_genemap.Rdata per spreadsheet row and a diagnostics report.
# Each output holds:
#   gene_map    raw -> standardized gene name
#   source_info the spreadsheet row
# hgnc_complete_set_2026-10-29.txt downloaded from https://www.genenames.org/download/archive/ on 10/29/2026
# Run from OTAv3_data.

library(data.table)
library(readxl)

sources_file <- "otav3_data_sources.xlsx"
out_dir <- "OTAv3_genemaps"
hgnc_file <- "hgnc_complete_set_2026-10-29.txt"
dmc_master_file <- "/LJ/CompBio2/share/data/omics/Cancer_Cell_Compendium_v3/Master_table/Master_cellline.v20261106.csv"
hcmi_meta_file <- "/LJ/CompBio2/share/data/omics/HCMI/OTA_HCMI_sample_metadata.tsv"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- HGNC lookup tables ----
hgnc <- read.delim(hgnc_file, colClasses = "character", na.strings = "", quote = "")
hgnc <- hgnc[hgnc$status == "Approved", ]

# Keep only keys that map to exactly one approved symbol
unique_map <- function(keys, vals) {
  d <- unique(data.frame(key = keys, val = vals, stringsAsFactors = FALSE))
  d <- d[!is.na(d$key) & d$key != "", ]
  n <- table(d$key)
  d <- d[d$key %in% names(n)[n == 1], ]
  setNames(d$val, d$key)
}

# Multi-valued fields are quoted in the HGNC file ("CENPJ|MCPH6") and read.delim(quote = "") keeps
# the quotes, so strip them before splitting
split_col <- function(col) {
  parts <- strsplit(gsub("\"", "", ifelse(is.na(hgnc[[col]]), "", hgnc[[col]])), "|", fixed = TRUE)
  data.frame(key = toupper(unlist(parts)), val = rep(hgnc$symbol, lengths(parts)),
             stringsAsFactors = FALSE)
}

sym2sym   <- setNames(hgnc$symbol, toupper(hgnc$symbol))
sym2sym   <- sym2sym[!duplicated(names(sym2sym))]
ens2sym   <- unique_map(hgnc$ensembl_gene_id, hgnc$symbol)
prev_map  <- with(split_col("prev_symbol"),  unique_map(key, val))
alias_map <- with(split_col("alias_symbol"), unique_map(key, val))

# Priority: Ensembl ID -> approved symbol -> previous symbol -> alias.
# Names with no unambiguous match are kept unchanged and flagged "unresolved".
standardize_names <- function(x) {
  x <- trimws(x)
  is_ensg <- grepl("^ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?$", x)
  key <- ifelse(is_ensg, sub("^(ENSG[0-9]+)(\\.[0-9]+)?(_PAR_Y)?$", "\\1", x), toupper(x))
  new <- rep(NA_character_, length(x))
  status <- rep(NA_character_, length(x))
  rules <- list(ensembl = ens2sym, approved = sym2sym, prev_symbol = prev_map, alias = alias_map)
  for (rule in names(rules)) {
    hit <- unname(rules[[rule]][key])
    fill <- is.na(new) & !is.na(hit)
    new[fill] <- hit[fill]
    status[fill] <- rule
  }
  status[is.na(status)] <- "unresolved"
  new[is.na(new)] <- x[is.na(new)]
  list(std = new, status = status)
}

# For files that carry both an Ensembl ID and a symbol: use the Ensembl ID where it resolves,
# otherwise fall back to the symbol. raw is the symbol, so "before" sets compare across datasets.
standardize_pair <- function(ens, sym) {
  a <- standardize_names(ens)
  b <- standardize_names(sym)
  use_sym <- a$status == "unresolved"
  list(raw = sym, std = ifelse(use_sym, b$std, a$std), status = ifelse(use_sym, b$status, a$status))
}

# Gene annotation is one ID column, one "SYMBOL(ENSG...)" column (CrownBio), or separate
# Ensembl and symbol columns (HerranzOrs2026).
align_gene_ids <- function(annot) {
  if (ncol(annot) == 2) {
    is_ens <- vapply(annot, function(x) mean(grepl("^ENSG", x)) > 0.5, logical(1))
    if (sum(is_ens) != 1) stop("Expected one Ensembl and one symbol column, got: ", paste(names(annot), collapse = ", "))
    return(standardize_pair(annot[[which(is_ens)]], annot[[which(!is_ens)]]))
  }
  if (ncol(annot) != 1) stop("Unexpected gene annotation columns: ", paste(names(annot), collapse = ", "))
  x <- as.character(annot[[1]])
  pair_re <- "^(.+)\\((ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?)\\)$"
  if (mean(grepl(pair_re, x)) > 0.5) {
    is_pair <- grepl(pair_re, x)
    return(standardize_pair(ifelse(is_pair, sub(pair_re, "\\2", x), x),
                            ifelse(is_pair, sub(pair_re, "\\1", x), x)))
  }
  c(list(raw = x), standardize_names(x))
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
  "XenoSTART"         = list(units = "log2(TPM+1)"),
  "PRC26Q1_CDX"       = list(objects = prc_objects, keep = prc_keep("CDX")),
  "PRC26Q1_PDX"       = list(objects = prc_objects, keep = prc_keep("PDX")),
  "PRC26Q1_celline"   = list(objects = prc_objects, keep = prc_keep("Human", "Cell_line")),
  "PRC26Q1_patient"   = list(objects = prc_objects, keep = prc_keep("Human", "Tumor")),
  # hcmi_tpmqn is already log2(TPM + 1) quantile-normalized
  "HCMI organoid"     = list(objects = "hcmi_tpmqn", keep = hcmi_keep("Organoid"), units = "log2(TPM+1)"),
  "HCMI patient"      = list(objects = "hcmi_tpmqn", keep = hcmi_keep("^patient$"), units = "log2(TPM+1)"),
  "HCMI cell line"    = list(objects = "hcmi_tpmqn", keep = hcmi_keep("^cell_line$"), units = "log2(TPM+1)")
)

# ---- Check and standardize each data source ----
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
s <- NULL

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

  ok <- tryCatch({
    key <- paste(path, deparse(opts[c("transpose", "col_pattern", "objects")]))
    if (!identical(key, cache_key)) {
      src <- NULL; s <- NULL; cache_key <- NULL; invisible(gc())
      src <- read_source(path, opts)
      s <- align_gene_ids(src$annot)
      cache_key <- key
      message("  read ", nrow(src$mat), " genes x ", ncol(src$mat), " samples")
    }

    m <- src$mat
    if (!is.null(opts$keep)) {
      m <- m[, opts$keep(colnames(m), src), drop = FALSE]
      message("  kept ", ncol(m), " of ", ncol(src$mat), " samples")
    }
    if (ncol(m) == 0) stop("no samples selected")
    if (anyDuplicated(colnames(m))) stop("duplicated sample names")
    before <- s$raw

    # Collapse names that standardize to the same symbol, keeping the highest-mean gene row
    gene_means <- rowMeans(m, na.rm = TRUE)
    ord <- order(s$std, -gene_means)
    keep <- ord[!duplicated(s$std[ord])]
    expr_mat <- t(m[keep, , drop = FALSE])
    colnames(expr_mat) <- s$std[keep]
    rm(m); invisible(gc())

    out_name <- gsub("[^A-Za-z0-9._-]+", "_", ds)
    gene_map <- data.frame(raw = before, std = s$std, status = s$status, stringsAsFactors = FALSE)
    source_info <- sources[i, , drop = FALSE]
    out_file <- file.path(out_dir, paste0(out_name, "_genemap.Rdata"))
    save(gene_map, source_info, file = out_file)
    message("  wrote ", nrow(gene_map), " genes to ", out_file)

    multi <- s$std %in% s$std[duplicated(s$std)]
    collapse_rows[[ds]] <- data.frame(dataset = rep(ds, sum(multi)), std = s$std[multi], raw = before[multi],
                                      status = s$status[multi], stringsAsFactors = FALSE)
    diag_rows[[ds]] <- data.frame(
      dataset = ds,
      n_samples = nrow(expr_mat),
      n_genes = length(before),
      n_NA_or_blank = sum(is.na(before) | before == ""),
      n_ensembl_id = sum(grepl("^ENSG", before)),
      n_ensembl_versioned = sum(grepl("^ENSG[0-9]+\\.[0-9]+$", before)),
      n_whitespace = sum(grepl("\\s", before)),
      n_lowercase = sum(grepl("[a-z]", before)),
      n_duplicated = sum(duplicated(before)),
      n_dup_after = sum(duplicated(s$std)),
      n_changed = sum(before != s$std, na.rm = TRUE),
      n_ensembl_mapped = sum(s$status == "ensembl"),
      n_approved = sum(s$status == "approved"),
      n_prev_symbol = sum(s$status == "prev_symbol"),
      n_alias = sum(s$status == "alias"),
      n_unresolved = sum(s$status == "unresolved"),
      n_after = ncol(expr_mat),
      n_collapsed = length(before) - ncol(expr_mat),
      stringsAsFactors = FALSE)
    unresolved <- before[s$status == "unresolved"]
    unresolved_rows[[ds]] <- data.frame(dataset = rep(ds, length(unresolved)), gene = unresolved,
                                        stringsAsFactors = FALSE)
    before_sets[[ds]] <- unique(before[!is.na(before)])
    after_sets[[ds]] <- colnames(expr_mat)
    rm(expr_mat); invisible(gc())
    TRUE
  }, error = function(err) {
    message("  FAILED: ", conditionMessage(err))
    FALSE
  })
  if (!ok) failed <- c(failed, ds)
}
rm(src); invisible(gc())

# ---- Reports ----
report <- do.call(rbind, diag_rows)
write.table(report, file.path(out_dir, "gene_name_report.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, unresolved_rows), file.path(out_dir, "unresolved_gene_names.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, collapse_rows), file.path(out_dir, "collapsed_gene_names.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(t(report))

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
