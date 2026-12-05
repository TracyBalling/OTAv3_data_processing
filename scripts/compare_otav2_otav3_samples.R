#!/usr/bin/env Rscript
# Overlap between the OTAv2 and OTAv3 samples, matched on sample ID (trimmed of whitespace).
# OTAv2 samples come from two files:
#   otav2_tsv_file  sample metadata; sample IDs in its first, unnamed column, cohort in cohort. Includes 312
#                   Champion_PDX samples (CTG-*) without RNA-seq data.
#   otav2_blk_file  expression; sample IDs are the row or column names (whichever match more metadata IDs)
#                   of the first object in the file whose dimnames match the metadata (combined_qn)
# OTAv3 samples come from OTAv3_meta.csv (align_metadata.R): one row per sample of the aligned expression
# files, with Sample_ID, Data_Source and Cohort (the OTAv2 cohort where the sample is in OTAv2). A sample ID
# can be in more than one OTAv3 data source.
# Sample IDs in only one of OTAv2 and OTAv3 are also compared ignoring case and non-alphanumeric characters,
# to flag IDs that may be the same sample written differently.
# Prints:
#   the number of sample IDs in each set (OTAv2 metadata, OTAv2_blk, OTAv3) and shared by each pair
#   per OTAv2 cohort: samples in the metadata, in OTAv2_blk, in OTAv3, not in OTAv3, and not in OTAv3 but
#   matching an OTAv3 sample ID when ignoring case and punctuation
#   per OTAv3 data source: samples, in the OTAv2 metadata, in OTAv2_blk, in neither
#   the number of shared samples per OTAv2 cohort (rows) and OTAv3 data source (columns)
# Writes to OTAv3_metadata/summary_files:
#   otav2_otav3_samples.tsv           one row per sample ID in OTAv2 or OTAv3: otav2_cohort, in_otav2_meta,
#                                     in_otav2_blk, in_otav3, otav3_data_source and otav3_cohort ("|"-separated
#                                     if in more than one OTAv3 data source), and similar_id (for IDs in only
#                                     one of OTAv2 and OTAv3, an ID on the other side that is the same when
#                                     ignoring case and punctuation)
#   otav2_otav3_by_otav2_cohort.tsv   the per OTAv2 cohort table
#   otav2_otav3_by_otav3_source.tsv   the per OTAv3 data source table
# Loading OTAv2_blk.RData (4 GB compressed; 16,690 genes x 49,431 samples) needs at least 7 GB of memory.
# Run from OTAv3_data after align_metadata.R: Rscript scripts/compare_otav2_otav3_samples.R

source("scripts/otav3_common.R")
options(width = 250)

otav2_dir <- "/LJ/CompBio2/share/data/omics/OTAv2"
otav2_tsv_file <- file.path(otav2_dir, "OTAv2_sample_metadata_20260320.csv")
otav2_blk_file <- file.path(otav2_dir, "OTAv2_blk.RData")
otav3_meta_file <- file.path(metadata_summary_dir, "OTAv3_meta.csv")
#samples_file <- file.path(metadata_summary_dir, "otav2_otav3_samples.tsv")
cohort_file <- file.path(metadata_summary_dir, "otav2_otav3_by_otav2_cohort.tsv")
source_file <- file.path(metadata_summary_dir, "otav2_otav3_by_otav3_source.tsv")

# Sample IDs compared ignoring case and anything but letters and digits
loose_id <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))

# ---- OTAv2 metadata ----
# The header has no name for the first column (sample IDs, written as row names), which fread warns about
otav2 <- suppressWarnings(fread(otav2_tsv_file, colClasses = "character", data.table = FALSE, showProgress = FALSE))
otav2_ids <- trimws(otav2[[1]])
message(length(otav2_ids), " samples (", length(unique(otav2_ids)), " unique) in ", basename(otav2_tsv_file))

# ---- OTAv2 expression ----
message("Objects in ", basename(otav2_blk_file), ":")
e <- new.env()
obj_names <- load(otav2_blk_file, envir = e)
blk_ids <- NULL
for (nm in obj_names) {
  dn <- dimnames(e[[nm]])
  if (length(dn) != 2) {
    message("  ", nm, ": ", class(e[[nm]])[1], " (no row and column names)")
    next
  }
  n_match <- vapply(dn, function(x) sum(unique(trimws(x)) %in% otav2_ids), integer(1))
  message(sprintf("  %s: %s, %d x %d; %d row names and %d column names are metadata sample IDs",
                  nm, class(e[[nm]])[1], nrow(e[[nm]]), ncol(e[[nm]]), n_match[1], n_match[2]))
  if (is.null(blk_ids) && max(n_match) > 0) {
    blk_ids <- trimws(dn[[which.max(n_match)]])
    message("  -> sample IDs from the ", c("row", "column")[which.max(n_match)], " names of ", nm)
  }
}
rm(e); invisible(gc())
if (is.null(blk_ids)) stop("no object in ", otav2_blk_file, " has row or column names matching the OTAv2 metadata")
message(length(blk_ids), " samples (", length(unique(blk_ids)), " unique) in ", basename(otav2_blk_file))

# ---- OTAv3 ----
otav3 <- fread(otav3_meta_file, select = c("Sample_ID", "Data_Source", "Cohort"), colClasses = "character",
               showProgress = FALSE)
otav3[, Sample_ID := trimws(Sample_ID)]
otav3_ids <- unique(otav3$Sample_ID)
message(nrow(otav3), " samples (", length(otav3_ids), " unique) in ", otav3_meta_file)

# ---- Overlap of the sets ----
sets <- list(OTAv2_meta = unique(otav2_ids), OTAv2_blk = unique(blk_ids), OTAv3 = otav3_ids)
message("\nSample IDs in each set (diagonal) and in both of each pair:")
print(overlap_matrix(sets))

blk_only <- setdiff(blk_ids, otav2_ids)
message("\n", length(blk_only), " OTAv2_blk samples are not in the OTAv2 metadata")
if (length(blk_only)) message("  e.g. ", paste(head(blk_only, 5), collapse = ", "))
meta_only <- setdiff(otav2_ids, blk_ids)
message(length(meta_only), " OTAv2 metadata samples are not in OTAv2_blk; by cohort:")
if (length(meta_only)) print(table(cohort = otav2$cohort[match(meta_only, otav2_ids)]))

# ---- One row per sample ID ----
v3_by_id <- otav3[, .(otav3_data_source = paste(unique(Data_Source), collapse = "|"),
                      otav3_cohort = paste(unique(Cohort), collapse = "|")), by = Sample_ID]
all_ids <- unique(c(otav2_ids, blk_ids, otav3_ids))
samples <- data.table(sample_id = all_ids,
                      otav2_cohort = otav2$cohort[match(all_ids, otav2_ids)],
                      in_otav2_meta = all_ids %in% otav2_ids,
                      in_otav2_blk = all_ids %in% blk_ids,
                      in_otav3 = all_ids %in% otav3_ids)
i3 <- match(all_ids, v3_by_id$Sample_ID)
samples[, `:=`(otav3_data_source = v3_by_id$otav3_data_source[i3], otav3_cohort = v3_by_id$otav3_cohort[i3])]
otav2_all <- union(otav2_ids, blk_ids)
samples[, similar_id := NA_character_]
samples[in_otav3 == FALSE, similar_id := otav3_ids[match(loose_id(sample_id), loose_id(otav3_ids))]]
samples[in_otav3 & !in_otav2_meta & !in_otav2_blk,
        similar_id := otav2_all[match(loose_id(sample_id), loose_id(otav2_all))]]
# fwrite(samples, samples_file, sep = "\t", na = "")
# message("\nWrote ", nrow(samples), " sample IDs to ", samples_file)

# ---- Per OTAv2 cohort ----
by_cohort <- samples[in_otav2_meta == TRUE, .(n_otav2_meta = .N, n_otav2_blk = sum(in_otav2_blk), n_in_otav3 = sum(in_otav3),
                                      n_not_in_otav3 = sum(!in_otav3),
                                      n_blk_not_in_otav3 = sum(in_otav2_blk & !in_otav3),
                                      n_similar_id_in_otav3 = sum(!in_otav3 & !is.na(similar_id))),
                     by = .(otav2_cohort)][order(-n_otav2_meta)]
by_cohort <- rbind(by_cohort, by_cohort[, c(.(otav2_cohort = "Total"), lapply(.SD, sum)),
                                        .SDcols = setdiff(names(by_cohort), "otav2_cohort")])
message("\nOTAv2 metadata samples per OTAv2 cohort, found / not found in OTAv3:")
print(by_cohort, row.names = FALSE)
fwrite(by_cohort, cohort_file, sep = "\t")
message("Wrote ", cohort_file)

not_found <- samples[in_otav2_meta & !in_otav3]
if (nrow(not_found)) {
  message("Examples of OTAv2 samples not in OTAv3, per cohort:")
  ex <- not_found[, .(examples = paste(head(sample_id, 4), collapse = ", ")), by = otav2_cohort]
  for (i in seq_len(nrow(ex))) message(sprintf("  %-20s %s", ex$otav2_cohort[i], ex$examples[i]))
}
similar <- samples[!is.na(similar_id)]
if (nrow(similar)) {
  message(nrow(similar), " sample IDs in only one of OTAv2 and OTAv3 match an ID on the other side when ",
          "ignoring case and punctuation, e.g.:")
  print(head(similar[, .(sample_id, similar_id, otav2_cohort, otav3_data_source)], 10), row.names = FALSE)
}

# ---- Per OTAv3 data source ----
otav3[, `:=`(in_otav2_meta = Sample_ID %in% otav2_ids, in_otav2_blk = Sample_ID %in% blk_ids)]
by_source <- otav3[, .(n_samples = .N, n_in_otav2_meta = sum(in_otav2_meta), n_in_otav2_blk = sum(in_otav2_blk),
                       n_not_in_otav2 = sum(!in_otav2_meta & !in_otav2_blk)),
                   by = .(otav3_data_source = Data_Source)]
by_source <- rbind(by_source, by_source[, c(.(otav3_data_source = "Total"), lapply(.SD, sum)),
                                        .SDcols = setdiff(names(by_source), "otav3_data_source")])
message("\nOTAv3 samples per data source, found / not found in OTAv2:")
print(by_source, row.names = FALSE)
fwrite(by_source, source_file, sep = "\t")
message("Wrote ", source_file)

# ---- Shared samples per OTAv2 cohort and OTAv3 data source ----
shared <- otav3[in_otav2_meta == TRUE]
message("\nShared samples per OTAv2 cohort (rows) and OTAv3 data source (columns):")
print(table(otav2_cohort = otav2$cohort[match(shared$Sample_ID, otav2_ids)], otav3_data_source = shared$Data_Source))
