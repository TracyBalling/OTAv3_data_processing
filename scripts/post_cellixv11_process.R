#!/usr/bin/env Rscript
# Converts the <prefix>.corrected.csv files written by Cellixv11 (submit_Cellixv11_ref_Tempus_all.sh) to Rdata.
# For each csv (samples x genes, first column the sample_id) writes <out_dir>/<prefix>_corrected.Rdata with
#   expr_qn      the corrected matrix (samples x genes, same orientation as expr_qn in the *_aligned.Rdata files)
#   cellix_meta  the key=value settings and counts of <prefix>.meta.txt (a named character vector), if present
#
# Usage (key=value arguments, run from OTAv3_data):
#   Rscript scripts/post_cellixv11_process.R in_dir=cellixv11/proj_Tempus/output/green out_dir=cellixv11/proj_Tempus/output/green
# Other keys: files (comma separated prefixes to convert, default every *.corrected.csv in in_dir),
#   force=1 (overwrite existing Rdata files)

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(sub("^[^=]*=", "", args)), sub("=.*$", "", args))
arg <- function(k, default = NULL) if (!is.null(opt[[k]]) && nzchar(opt[[k]])) opt[[k]] else default

in_dir <- arg("in_dir", ".")
out_dir <- arg("out_dir", in_dir)
force <- arg("force", "0") == "1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prefixes <- if (!is.null(arg("files"))) strsplit(arg("files"), ",", fixed = TRUE)[[1]] else
  sub("\\.corrected\\.csv$", "", list.files(in_dir, pattern = "\\.corrected\\.csv$"))
if (!length(prefixes)) stop("no *.corrected.csv files in ", in_dir)

for (prefix in prefixes) {
  csv <- file.path(in_dir, paste0(prefix, ".corrected.csv"))
  out <- file.path(out_dir, paste0(prefix, "_corrected.Rdata"))
  if (file.exists(out) && !force) { cat(prefix, ": ", out, " exists, skipping\n", sep = ""); next }

  d <- fread(csv, data.table = FALSE, check.names = FALSE)
  expr_qn <- as.matrix(d[, -1, drop = FALSE])
  rownames(expr_qn) <- d[[1]]
  rm(d)
  if (anyDuplicated(rownames(expr_qn))) stop(csv, ": duplicated sample IDs")
  if (anyNA(expr_qn)) warning(csv, ": ", sum(is.na(expr_qn)), " missing values")

  cellix_meta <- NULL
  meta_file <- file.path(in_dir, paste0(prefix, ".meta.txt"))
  if (file.exists(meta_file)) {
    kv <- strsplit(readLines(meta_file), "=", fixed = TRUE)
    kv <- kv[lengths(kv) >= 2]
    cellix_meta <- setNames(vapply(kv, function(x) paste(x[-1], collapse = "="), ""), vapply(kv, `[`, "", 1))
  }

  save(expr_qn, cellix_meta, file = out)
  cat(prefix, ": ", nrow(expr_qn), " samples x ", ncol(expr_qn), " genes -> ", out, "\n", sep = "")
}
