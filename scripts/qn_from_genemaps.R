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
# Writes one <Data Source Name>_aligned.Rdata per spreadsheet row to the green or red subdirectory (by
# Pfizer privacy category) of OTAv3_qn_<qn_genes>, histograms of the raw, log2(TPM + 1) and QN values
# (and of the panel reference values for panels), and a diagnostics report (to summary_files).
# Sources whose <Data Source Name>_aligned.Rdata already exists are skipped (delete the file to redo
# one). They stay in the reports: gene name counts come from their gene map, and sample, units and QN
# values from the previous gene_name_report.tsv. A skipped panel reference source is loaded from its
# aligned file if a panel needs it.
# Each output holds (samples x genes, like the OTAv1 *_log2TPM_mat objects):
#   expr_qn     log2(TPM + 1), quantile-normalized
#   gene_map    raw -> standardized gene name (all genes, from the genemap file)
#   source_info the spreadsheet row
# Run from OTAv3_data: Rscript scripts/qn_from_genemaps.R [ref|all] (default ref).

source("scripts/otav3_common.R")
library(preprocessCore)

args <- commandArgs(trailingOnly = TRUE)
qn_genes <- match.arg(if (length(args) >= 1) args[1] else "ref", c("ref", "all"))

out_dir <- paste0("OTAv3_qn_", qn_genes)
hist_dir <- file.path(out_dir, "histograms")
# In "ref" mode, sources with fewer genes than this (the ~2.5K-gene PALOMA2/3 and A4061032/79 panels)
# are normalized to panel_ref_sources, which must come earlier in the spreadsheet
panel_max_genes <- 3000
panel_ref_sources <- c("TCGATarget") #, "Tempus PanCan 2026")
n_hist_sample <- 2e6

create_output_dirs(out_dir)
dir.create(hist_dir, showWarnings = FALSE, recursive = TRUE)
message("QN genes: ", qn_genes, "; writing to ", out_dir)

# ---- Gene maps from align_genenames_v2.R ----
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

# ---- Quantile normalization ----
target <- sort(read.csv(target_file, row.names = 1)$x)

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
# Aligned files of panel_ref_sources skipped because they already exist
panel_ref_files <- list()

# Loads the skipped panel_ref_sources' expr_qn into panel_ref (only when a panel needs them)
load_panel_refs <- function(panel_ref, panel_ref_files) {
  for (r in setdiff(names(panel_ref_files), names(panel_ref))) {
    message("  loading panel reference from ", panel_ref_files[[r]])
    panel_ref[[r]] <- load_rdata_obj(panel_ref_files[[r]], "expr_qn")
  }
  panel_ref
}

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

# ---- Align and normalize each data source ----
sources <- read_sources()

diag_rows <- list()
unresolved_rows <- list()
before_sets <- list()
after_sets <- list()
collapse_rows <- list()
failed <- character(0)

# Report values that need the expression data (gene_name_report.tsv columns). For sources skipped
# because their aligned file exists they come from the previous gene_name_report.tsv (NA if absent).
run_cols <- c("n_samples", "n_trimmed", "units", "min_log2tpm1", "max_log2tpm1", "n_qn_genes", "qn_target")
report_file <- file.path(summary_subdir(out_dir), "gene_name_report.tsv")
prev_report <- if (file.exists(report_file)) {
  read.delim(report_file, check.names = FALSE, stringsAsFactors = FALSE)
} else data.frame(dataset = character(0))
prev_run <- function(ds) {
  r <- prev_report[match(ds, prev_report$dataset), , drop = FALSE]
  if (is.na(r$dataset)) message("  not in the previous gene_name_report.tsv; sample and QN counts are NA")
  setNames(lapply(run_cols, function(cn) if (cn %in% names(r)) r[[cn]] else NA), run_cols)
}

# Consecutive rows that share a file (DMC, PRC, HCMI) reuse the last read
cache_key <- NULL
src <- NULL

for (i in seq_len(nrow(sources))) {
  ds <- sources[["Data Source Name"]][i]
  path <- sources[["Expression Path"]][i]
  message("== ", ds)
  if (is.na(path)) { message("  skipped: no Expression Path"); next }
  opts <- source_opts[[ds]]
  out_name <- safe_name(ds)

  ok <- tryCatch({
    gene_map <- load_gene_map(sources[i, ])
    source_info <- sources[i, , drop = FALSE]
    out_file <- rdata_file(out_dir, source_info, "_aligned.Rdata")

    if (file.exists(out_file)) {
      # Already aligned: not reprocessed (delete the file to redo it), but kept in the reports
      message("  skipped: ", out_file, " already exists")
      if (qn_genes == "ref" && ds %in% panel_ref_sources) panel_ref_files[[ds]] <- out_file
      run <- prev_run(ds)
    } else {
      resolved <- resolve_path(path)
      if (is.na(resolved)) stop("file not found: ", path)
      path <- resolved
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

      # Collapse names that standardize to the same symbol, keeping the highest-mean gene row
      expr_mat <- collapse_genes(m, gene_map$std)
      rm(m); invisible(gc())
      std_genes <- colnames(expr_mat)
      use <- !is.na(std_genes) & std_genes != ""
      if (qn_genes == "ref") use <- use & std_genes %in% ref_genes
      expr_mat <- expr_mat[, use, drop = FALSE]
      message("  QN on ", ncol(expr_mat), " of ", length(std_genes), " standardized genes (", qn_genes, ")")
      if (ncol(expr_mat) == 0) stop("no genes to normalize")

      # Quantile normalization works on columns, so samples must be columns (genes x samples)
      units <- source_units(sources[i, ])
      log2tpm <- to_log2tpm1(expr_mat, units)
      log2tpm_range <- range(log2tpm, na.rm = TRUE)
      message("  units '", units, "' -> log2(TPM + 1) range ", paste(signif(log2tpm_range, 3), collapse = " to "))
      if (log2tpm_range[1] < 0 || log2tpm_range[2] > 21)
        warning(ds, ": log2(TPM + 1) range ", paste(signif(log2tpm_range, 3), collapse = " to "),
                " is outside 0-21; check its units", call. = FALSE)
      is_panel <- qn_genes == "ref" && ncol(log2tpm) < panel_max_genes
      qn_target_name <- if (is_panel) paste(panel_ref_sources, collapse = " + ") else target_file
      if (is_panel) panel_ref <- load_panel_refs(panel_ref, panel_ref_files)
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

      save(expr_qn, gene_map, source_info, file = out_file)
      message("  wrote ", nrow(expr_mat), " samples x ", ncol(expr_mat), " genes to ", out_file)
      rm(expr_qn)
      run <- list(n_samples = nrow(expr_mat), n_trimmed = n_trimmed, units = units,
                  min_log2tpm1 = log2tpm_range[1], max_log2tpm1 = log2tpm_range[2],
                  n_qn_genes = ncol(expr_mat), qn_target = qn_target_name)
      rm(expr_mat); invisible(gc())
    }

    # The genes after collapsing are the unique standardized names
    before <- gene_map$raw
    after <- unique(gene_map$std)
    tabs <- gene_name_tables(ds, before, gene_map$std, gene_map$status)
    collapse_rows[[ds]] <- tabs$collapsed
    unresolved_rows[[ds]] <- tabs$unresolved
    diag_rows[[ds]] <- data.frame(
      dataset = ds,
      run[c("n_samples", "n_trimmed", "units", "min_log2tpm1", "max_log2tpm1")],
      tabs$stats,
      n_after = length(after),
      n_collapsed = length(before) - length(after),
      run["n_qn_genes"],
      qn_genes = qn_genes,
      run["qn_target"],
      stringsAsFactors = FALSE)
    before_sets[[ds]] <- unique(before[!is.na(before)])
    after_sets[[ds]] <- after
    TRUE
  }, error = function(err) {
    message("  FAILED: ", conditionMessage(err))
    FALSE
  })
  if (!ok) failed <- c(failed, ds)
}
rm(src, panel_ref); invisible(gc())

# ---- Reports ----
report <- write_gene_name_reports(out_dir, diag_rows, unresolved_rows, collapse_rows, before_sets, after_sets)

message("Sample IDs with leading/trailing whitespace removed:")
print(report[, c("dataset", "n_samples", "n_trimmed")], row.names = FALSE)

# ---- Summary plots (heatmaps of the overlap tables, samples/genes barplot) ----
source("scripts/plot_alignment_summary.R")

if (length(failed)) message("FAILED data sources: ", paste(failed, collapse = ", "))
