#!/usr/bin/env Rscript
# align_genenames_v2.R: reads each expression file in the Expression Path column of
# otav3_data_sources.xlsx (csv/txt/tsv/RData) and standardizes gene names to current HGNC approved
# symbols.  Writes one <Data Source Name>_genemap.Rdata per spreadsheet row (to the green or red
# subdirectory, by Pfizer privacy category) and a diagnostics report (to summary_files).
# A gene map that already exists is not rebuilt: it is read and used for the reports. Delete it to
# rebuild it from the expression file.
# Each output holds:
#   gene_map    raw -> standardized gene name
#   source_info the spreadsheet row
#   samples     the source's sample names (gene maps written before this was added don't have it;
#               their n_samples in the report comes from the previous gene_name_report.tsv)
# For a source with more than one Expression Path file, n_after and the after-standardization gene set in the
# reports are the standardized genes in every file (the genes qn_from_genemaps.R normalizes); the later files'
# gene names are taken from the gene maps of the data sources that have them as their Expression Path.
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
first_file_sets <- list()
collapse_rows <- list()
failed <- character(0)

# n_samples from the last gene_name_report.tsv, for existing gene maps saved without sample names
report_file <- file.path(summary_subdir(out_dir), "gene_name_report.tsv")
prev_n_samples <- if (file.exists(report_file)) {
  r <- read.delim(report_file, check.names = FALSE, stringsAsFactors = FALSE)
  setNames(r$n_samples, r$dataset)
} else integer(0)

# Sample IDs of one expression file as qn_from_genemaps.R (source_matrix) selects them: those opts$keep
# selects, with leading/trailing whitespace removed
file_samples <- function(src, opts) {
  samples <- colnames(src$mat)
  if (!is.null(opts$keep)) {
    samples <- samples[opts$keep(samples, src)]
    message("  kept ", length(samples), " of ", ncol(src$mat), " samples")
  }
  trimws(samples)
}

# Consecutive rows that share a file (DMC, PRC, HCMI) reuse the last read
cache_key <- NULL
src <- NULL
s <- NULL

for (i in seq_len(nrow(sources))) {
  ds <- sources[["Data Source Name"]][i]
  path <- sources[["Expression Path"]][i]
  message("== ", ds)
  if (is.na(path)) { message("  skipped: no Expression Path"); next }
  # Sources with more than one file (TCGA, TARGET): the gene map is of the first, but its samples are those of all
  # the files (as in qn_from_genemaps.R, which takes the genes of the others from the data sources that have
  # them as their Expression Path)
  path <- resolve_path(expression_paths(sources[i, ])[1])
  if (is.na(path)) {
    message("  FAILED: file not found: ", sources[["Expression Path"]][i])
    failed <- c(failed, ds)
    next
  }
  opts <- source_opts[[ds]]

  ok <- tryCatch({
    source_info <- sources[i, , drop = FALSE]
    out_file <- rdata_file(out_dir, source_info, "_genemap.Rdata")
    if (file.exists(out_file)) {
      # Existing gene map: reused for the reports (delete it to rebuild from the expression file)
      e <- new.env()
      load(out_file, envir = e)
      gene_map <- e$gene_map
      n_samples <- if (is.null(e$samples)) unname(prev_n_samples[ds]) else length(e$samples)
      message("  using existing ", out_file, " (", nrow(gene_map), " genes)")
      if (is.null(e$samples)) message("  no sample names saved; n_samples from the previous gene_name_report.tsv")
      rm(e)
    } else {
      fopts <- c(opts$file_opts[[1]], opts)
      key <- paste(path, deparse(fopts[c("transpose", "study", "objects")]))
      if (!identical(key, cache_key)) {
        src <- NULL; s <- NULL; cache_key <- NULL; invisible(gc())
        src <- read_source(path, fopts)
        s <- align_gene_ids(src$annot)
        cache_key <- key
        message("  read ", nrow(src$mat), " genes x ", ncol(src$mat), " samples")
      }

      samples <- file_samples(src, fopts)
      if (anyDuplicated(samples)) stop("duplicated sample names")
      # Samples of the other files of the source, except those already read from an earlier file
      other_paths <- expression_paths(source_info)[-1]
      for (k in seq_along(other_paths) + 1) {
        resolved <- resolve_path(other_paths[k - 1])
        if (is.na(resolved)) stop("file not found: ", other_paths[k - 1])
        fopts_k <- c(opts$file_opts[[k]], opts)
        message("  file ", k, ": ", basename(resolved))
        src_k <- read_source(resolved, fopts_k)
        samples_k <- file_samples(src_k, fopts_k)
        rm(src_k); invisible(gc())
        if (anyDuplicated(samples_k)) stop("duplicated sample names in file ", k)
        message("  ", length(samples_k), " samples in file ", k, ", ", sum(samples_k %in% samples), " already in an earlier file")
        samples <- c(samples, samples_k[!samples_k %in% samples])
      }
      if (length(samples) == 0) stop("no samples selected")

      gene_map <- data.frame(raw = s$raw, std = s$std, status = s$status, stringsAsFactors = FALSE)
      save(gene_map, source_info, samples, file = out_file)
      message("  wrote ", nrow(gene_map), " genes to ", out_file)
      n_samples <- length(samples)
    }

    # Names that standardize to the same symbol are collapsed to one gene (collapse_genes in
    # qn_from_genemaps.R), so the genes after standardization are the unique std names
    before <- gene_map$raw
    after <- unique(gene_map$std)
    tabs <- gene_name_tables(ds, before, gene_map$std, gene_map$status)
    collapse_rows[[ds]] <- tabs$collapsed
    unresolved_rows[[ds]] <- tabs$unresolved
    diag_rows[[ds]] <- data.frame(dataset = ds, n_samples = n_samples, tabs$stats,
                                  n_after = length(after), n_collapsed = length(before) - length(after),
                                  n_after_first_file = length(after),
                                  stringsAsFactors = FALSE)
    before_sets[[ds]] <- unique(before[!is.na(before)])
    after_sets[[ds]] <- after
    first_file_sets[[ds]] <- after
    TRUE
  }, error = function(err) {
    message("  FAILED: ", conditionMessage(err))
    FALSE
  })
  if (!ok) failed <- c(failed, ds)
}
rm(src); invisible(gc())

# ---- Sources with more than one expression file ----
# qn_from_genemaps.R keeps only the standardized genes in every file, taking each later file's gene names from the
# gene map of the data source that has that file as its Expression Path. So for these sources n_after and the
# after-standardization gene set are the intersection over the files (n_after_first_file is the first file's genes).
source_names <- sources[["Data Source Name"]]
for (ds in names(after_sets)) {
  paths <- expression_paths(sources[match(ds, source_names), ])
  genes <- after_sets[[ds]]
  for (p in paths[-1]) {
    k <- which(trimws(sources[["Expression Path"]]) == p)
    other <- intersect(source_names[k], names(first_file_sets))
    if (!length(other)) {
      message("WARNING: ", ds, ": no gene map for ", basename(p), "; genes are those of its first file only")
      genes <- NULL
      break
    }
    genes <- intersect(genes, first_file_sets[[other[1]]])
  }
  if (!is.null(genes) && length(paths) > 1) {
    genes <- genes[!is.na(genes) & genes != ""]
    message(ds, ": ", length(genes), " standardized genes in all ", length(paths), " files (first file: ",
            length(first_file_sets[[ds]]), ")")
    after_sets[[ds]] <- genes
    diag_rows[[ds]]$n_after <- length(genes)
  }
}

# ---- Reports ----
write_gene_name_reports(out_dir, diag_rows, unresolved_rows, collapse_rows, before_sets, after_sets)

# ---- Summary plots (heatmaps of the overlap tables, samples/genes barplot) ----
source("scripts/plot_alignment_summary.R")

if (length(failed)) message("FAILED data sources: ", paste(failed, collapse = ", "))
