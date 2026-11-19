#!/usr/bin/env Rscript
# align_genenames_v2.R: reads each expression file in the Expression Path column of
# otav3_data_sources.xlsx (csv/txt/tsv/RData) and standardizes gene names to current HGNC approved
# symbols.  Writes one <Data Source Name>_genemap.Rdata per spreadsheet row (to the green or red
# subdirectory, by Pfizer privacy category) and a diagnostics report (to summary_files).
# Each output holds:
#   gene_map    raw -> standardized gene name
#   source_info the spreadsheet row
# Run from OTAv3_data.

source("scripts/otav3_common.R")

out_dir <- genemap_dir

create_output_dirs(out_dir)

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
  if (mean(grepl(pair_re, x)) > 0.5) {
    is_pair <- grepl(pair_re, x)
    return(standardize_pair(ifelse(is_pair, sub(pair_re, "\\2", x), x),
                            ifelse(is_pair, sub(pair_re, "\\1", x), x)))
  }
  c(list(raw = x), standardize_names(x))
}

# ---- Check and standardize each data source ----
sources <- read_sources()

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
    expr_mat <- collapse_genes(m, s$std)
    rm(m); invisible(gc())

    gene_map <- data.frame(raw = before, std = s$std, status = s$status, stringsAsFactors = FALSE)
    source_info <- sources[i, , drop = FALSE]
    out_file <- rdata_file(out_dir, source_info, "_genemap.Rdata")
    save(gene_map, source_info, file = out_file)
    message("  wrote ", nrow(gene_map), " genes to ", out_file)

    tabs <- gene_name_tables(ds, before, s$std, s$status)
    collapse_rows[[ds]] <- tabs$collapsed
    unresolved_rows[[ds]] <- tabs$unresolved
    diag_rows[[ds]] <- data.frame(dataset = ds, n_samples = nrow(expr_mat), tabs$stats,
                                  n_after = ncol(expr_mat), n_collapsed = length(before) - ncol(expr_mat),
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
write_gene_name_reports(out_dir, diag_rows, unresolved_rows, collapse_rows, before_sets, after_sets)

# ---- Summary plots (heatmaps of the overlap tables, samples/genes barplot) ----
source("scripts/plot_alignment_summary.R")

if (length(failed)) message("FAILED data sources: ", paste(failed, collapse = ", "))
