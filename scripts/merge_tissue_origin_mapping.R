#!/usr/bin/env Rscript
# Merges a reviewed tissue_origin_mapping file (xlsx, from align_metadata.R's mapping_files/tissue_origin_mapping.tsv)
# into the reference tables:
#   reference_files/OTAv3_metadata_model_v1.xlsx  clean_values missing from the Accepted_values column of its
#                                                 Tissue_Origin sheet are appended to it
#   reference_files/value_mappings.csv            raw_value -> clean_value mappings the Tissue_Origin rows don't
#                                                 already give (see below) are added after the last Tissue_Origin row
# Writes new files, leaving the originals as they are:
#   reference_files/OTAv3_metadata_model_v1_<timestamp>.xlsx
#   reference_files/value_mappings_<timestamp>.csv
# Rows skipped: no raw_value or clean_value (<none>), a clean_value with several "|"-separated values, a raw_value
# with several, or a raw_value equal to its clean_value (kept as is by align_metadata.R when the clean_value is
# an accepted Tissue_Origin).
# A mapping is already given if the existing rules (as in align_metadata.R's map_values: rows with the row's data_source
# first, then those with none; "exact" or "contains" regular expression, case and surrounding whitespace ignored; the
# first match wins) map the raw_value to the clean_value. Others are added as "exact" rows: for all data sources if
# every row of the file maps that raw_value to the same clean_value and no existing rule matches it, otherwise only
# for the data source(s) of the row. Existing rules that map the raw_value to a different value are reported.
#
# Run from OTAv3_data: Rscript scripts/merge_tissue_origin_mapping.R [mapping_xlsx]
# (mapping_xlsx default OTAv3_metadata/summary_files_12082026/mapping_files/tissue_origin_mapping_12092026.xlsx).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
mapping_file <- if (length(args) >= 1) args[1] else
  "OTAv3_metadata/summary_files/mapping_files/tissue_origin_mapping_12102026_v2.xlsx"
reference_dir <- "reference_files"
model_file <- file.path(reference_dir, "OTAv3_metadata_model_v1_20261211_035236.xlsx")
value_mappings_file <- file.path(reference_dir, "value_mappings_20261211_035236.csv")
column <- "Tissue_Origin"
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

# ---- Reviewed mapping ----
mapping <- as.data.frame(read_excel(mapping_file, sheet = 1, col_types = "text"))
need <- c("data_source", "raw_value", "clean_value")
if (length(setdiff(need, names(mapping)))) stop(mapping_file, " has no column ", paste(setdiff(need, names(mapping)), collapse = ", "))
mapping$raw_value <- trimws(mapping$raw_value)
mapping$clean_value <- trimws(mapping$clean_value)
mapping <- unique(mapping[, need])
no_value <- function(x) is.na(x) | x == "" | x == "<none>"

# ---- Accepted values ----
model_sheets <- excel_sheets(model_file)
if (!column %in% model_sheets) stop(model_file, " has no sheet ", column)
model <- lapply(setNames(model_sheets, model_sheets), function(sh)
  as.data.frame(read_excel(model_file, sheet = sh, col_types = "text")))
accepted <- trimws(model[[column]]$Accepted_values)
accepted <- accepted[!is.na(accepted) & accepted != ""]

clean <- unique(mapping$clean_value[!no_value(mapping$clean_value)])
multi_clean <- clean[grepl("|", clean, fixed = TRUE)]
if (length(multi_clean)) message("Skipped clean_values with several values: ", paste(multi_clean, collapse = "; "))
clean <- setdiff(clean, multi_clean)
new_accepted <- setdiff(clean, accepted)
case_variants <- new_accepted[tolower(new_accepted) %in% tolower(accepted)]
if (length(case_variants))
  message("Added clean_values differing only in case from an accepted value: ", paste(case_variants, collapse = "; "))
message(length(new_accepted), " new accepted ", column, " values: ", paste(new_accepted, collapse = "; "))

# ---- Value mappings ----
vm <- fread(value_mappings_file, data.table = FALSE, colClasses = "character", na.strings = "")
raw_bytes <- readBin(value_mappings_file, "raw", file.size(value_mappings_file))
crlf <- any(raw_bytes == as.raw(13))
rules_all <- vm[vm$OTAv3_column == column, ]
is_blank <- function(x) is.na(x) | trimws(x) == ""

# Existing aligned value of raw (NA if no rule matches) for data source ds; global_only ignores the rows of data sources
existing_value <- function(raw, ds, global_only = FALSE) {
  rules <- rules_all[is_blank(rules_all$data_source) | (!global_only & rules_all$data_source %in% ds), ]
  rules <- rules[order(is_blank(rules$data_source)), ]
  y <- tolower(trimws(raw))
  for (k in seq_len(nrow(rules))) {
    r <- tolower(trimws(rules$raw_value[k]))
    hit <- if (rules$match[k] == "exact") y == r else grepl(r, y, perl = TRUE)
    if (hit) return(rules$aligned_value[k])
  }
  NA_character_
}

m <- mapping[!no_value(mapping$raw_value) & !no_value(mapping$clean_value) &
               !grepl("|", mapping$raw_value, fixed = TRUE) & !grepl("|", mapping$clean_value, fixed = TRUE) &
               mapping$raw_value != mapping$clean_value, ]
m$existing <- mapply(existing_value, m$raw_value, m$data_source, USE.NAMES = FALSE)
covered <- !is.na(m$existing) & m$existing == m$clean_value
conflict <- !is.na(m$existing) & !covered
if (any(conflict)) {
  message("Existing ", column, " rules map these raw_values to a different value than the file (the added row is data-source specific):")
  print(m[conflict, c("data_source", "raw_value", "clean_value", "existing")], row.names = FALSE)
}
todo <- m[!covered, ]
# For all data sources: the same clean_value everywhere the raw_value occurs and no existing global rule matches it
key <- tolower(todo$raw_value)
n_clean <- tapply(tolower(m$clean_value), tolower(m$raw_value), function(x) length(unique(x)))
global_ok <- n_clean[key] == 1 & is.na(mapply(existing_value, todo$raw_value, "", MoreArgs = list(global_only = TRUE)))
new_rows <- rbind(
  if (any(global_ok)) data.frame(data_source = NA_character_, OTAv3_column = column,
                                 raw_value = todo$raw_value[global_ok], aligned_value = todo$clean_value[global_ok],
                                 match = "exact", Notes = NA_character_, stringsAsFactors = FALSE),
  if (any(!global_ok)) data.frame(data_source = todo$data_source[!global_ok], OTAv3_column = column,
                                  raw_value = todo$raw_value[!global_ok], aligned_value = todo$clean_value[!global_ok],
                                  match = "exact", Notes = NA_character_, stringsAsFactors = FALSE))
new_rows <- unique(new_rows)
message(nrow(new_rows), " new ", column, " rows for ", file.path(reference_dir), "/value_mappings_", stamp, ".csv (",
        sum(is.na(new_rows$data_source)), " for all data sources)")

# ---- Write ----
last <- max(which(vm$OTAv3_column == column))
vm_new <- rbind(vm[seq_len(last), ], new_rows, vm[seq_len(nrow(vm))[-seq_len(last)], ])
out_vm <- file.path(reference_dir, paste0("value_mappings_", stamp, ".tsv"))
fwrite(vm_new, out_vm, na = "", eol = if (crlf) "\r\n" else "\n", sep="\t")

model[[column]] <- data.frame(Accepted_values = c(accepted, new_accepted), stringsAsFactors = FALSE)
out_model <- file.path(reference_dir, paste0("OTAv3_metadata_model_v1_", stamp, ".xlsx"))
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(model, out_model)
} else if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(model, out_model)
} else stop("Install openxlsx or writexl to write ", out_model)
message("Wrote ", out_vm, " and ", out_model)
