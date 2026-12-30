#!/usr/bin/env Rscript
# Merges a reviewed <column>_mapping.csv or .tsv file (e.g. align_metadata.R's summary_files/mapping_files/tissue_origin_mapping.tsv,
# with data_source, raw_value and clean_value columns) into the reference tables:
#   reference_files/OTAv3_metadata_model_v1.xlsx  clean_values missing from the Accepted_values column of the model's sheet
#                                                 for the column are appended to it (if the model has a sheet for it)
#   reference_files/value_mappings.tsv            raw_value -> clean_value mappings the column's existing rows don't
#                                                 already give (see below) are added after its last row (at the end if it has none)
# Writes new files, leaving the originals as they are:
#   reference_files/OTAv3_metadata_model_v1_<timestamp>.xlsx
#   reference_files/value_mappings_<timestamp>.tsv
# Rows skipped: no raw_value or clean_value (<none>), a clean_value with several "|"-separated values, a raw_value
# with several, or a raw_value equal to its clean_value (kept as is by align_metadata.R when the clean_value is
# an accepted value of the column).
# A mapping is already given if the existing rules (as in align_metadata.R's map_values: rows with the row's data_source
# first, then those with none; "exact" or "contains" regular expression, case and surrounding whitespace ignored; the
# first match wins) map the raw_value to the clean_value. Others are added as "exact" rows: for all data sources if
# every row of the file maps that raw_value to the same clean_value and no existing rule matches it, otherwise only
# for the data source(s) of the row. Existing rules that map the raw_value to a different value are reported.
#
# The new files are then checked against each other: the value_mappings rules that would change an accepted value of
# any sheet of the model are printed (line, rule, accepted value, data sources).
#
# Run from OTAv3_data: Rscript scripts/merge_new_value_mapping_to_reference.R <mapping_file> [OTAv3_column]
# The OTAv3 column is the file name without "_mapping.csv" or "_mapping.tsv", matched ignoring case to the OTAv3 columns
# of value_mappings and the model's sheets (tissue_origin_mapping.tsv -> Tissue_Origin); give it as the second argument
# if the name doesn't match (e.g. PAM50 if the file is named pam50_mapping.tsv and the name is not in value_mappings).

source("scripts/otav3_common.R")

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript scripts/merge_new_value_mapping_to_reference.R <mapping_file> [OTAv3_column]")
mapping_file <- args[1]
reference_dir <- "reference_files"
model_file <- file.path(reference_dir, "OTAv3_metadata_model_v1_20261212_024625.xlsx")
value_mappings_file <- file.path(reference_dir, "value_mappings_20261212_024625.tsv")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

# ---- Reviewed mapping ----
mapping_sep <- if (grepl("\\.csv$", mapping_file, ignore.case = TRUE)) "," else "\t"
mapping <- fread(mapping_file, data.table = FALSE, colClasses = "character", na.strings = "", sep = mapping_sep)
need <- c("data_source", "raw_value", "clean_value")
if (length(setdiff(need, names(mapping)))) stop(mapping_file, " has no column ", paste(setdiff(need, names(mapping)), collapse = ", "))
mapping$raw_value <- trimws(mapping$raw_value)
mapping$clean_value <- trimws(mapping$clean_value)
mapping <- unique(mapping[, need])
no_value <- function(x) is.na(x) | x == "" | x == "<none>"

# ---- Model and value mappings ----
model_sheets <- excel_sheets(model_file)
model <- lapply(setNames(model_sheets, model_sheets), function(sh)
  as.data.frame(read_excel(model_file, sheet = sh, col_types = "text")))
vm <- fread(value_mappings_file, data.table = FALSE, colClasses = "character", na.strings = "")
raw_bytes <- readBin(value_mappings_file, "raw", file.size(value_mappings_file))
crlf <- any(raw_bytes == as.raw(13))

# ---- OTAv3 column ----
known <- unique(c(vm$OTAv3_column, model_sheets))
column_name <- sub("_mapping\\.(csv|tsv)$", "", basename(mapping_file), ignore.case = TRUE)
column <- if (length(args) >= 2) args[2] else known[match(tolower(column_name), tolower(known))]
if (is.na(column)) stop("No OTAv3 column named ", column_name, " in ", value_mappings_file, " or ", model_file,
                        "; give it as the second argument")
message("OTAv3 column: ", column)

# ---- Accepted values ----
has_sheet <- column %in% model_sheets
if (!has_sheet) message("The model has no sheet ", column, "; Accepted_values are not checked or written")
accepted <- if (has_sheet) trimws(model[[column]]$Accepted_values) else character(0)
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
message(nrow(new_rows), " new ", column, " rows for ", file.path(reference_dir), "/value_mappings_", stamp, ".tsv (",
        sum(is.na(new_rows$data_source)), " for all data sources)")

# ---- Write ----
last <- if (any(vm$OTAv3_column == column)) max(which(vm$OTAv3_column == column)) else nrow(vm)
vm_new <- rbind(vm[seq_len(last), ], new_rows, vm[seq_len(nrow(vm))[-seq_len(last)], ])
out_vm <- file.path(reference_dir, paste0("value_mappings_", stamp, ".tsv"))
fwrite(vm_new, out_vm, na = "", eol = if (crlf) "\r\n" else "\n", sep="\t")

out_model <- file.path(reference_dir, paste0("OTAv3_metadata_model_v1_", stamp, ".xlsx"))
if (has_sheet) {
  model[[column]] <- data.frame(Accepted_values = c(accepted, new_accepted), stringsAsFactors = FALSE)
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    openxlsx::write.xlsx(model, out_model)
  } else if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(model, out_model)
  } else stop("Install openxlsx or writexl to write ", out_model)
}

# ---- Rules that change Accepted_values ----
# For every sheet of the new model file with an Accepted_values column that value_mappings has rows for: each accepted
# value is mapped as align_metadata.R's map_values does (for all data sources and for each data source with rules of its
# own); a value that a rule maps to something else would be changed by align_metadata.R, so it is reported.
changed <- list()
for (sh in names(model)) {
  acc <- trimws(model[[sh]]$Accepted_values)
  acc <- acc[!is.na(acc) & acc != ""]
  rules_sh <- vm_new[vm_new$OTAv3_column %in% sh, ]
  if (!length(acc) || !nrow(rules_sh)) next
  rules_sh$line <- which(vm_new$OTAv3_column %in% sh) + 1  # line of the file (header is line 1)
  for (ds in c(NA_character_, unique(rules_sh$data_source[!is_blank(rules_sh$data_source)]))) {
    r <- rules_sh[is_blank(rules_sh$data_source) | rules_sh$data_source %in% ds, ]
    r <- r[order(is_blank(r$data_source)), ]
    for (v in acc) {
      y <- tolower(v)
      for (k in seq_len(nrow(r))) {
        p <- tolower(trimws(r$raw_value[k]))
        if (if (r$match[k] %in% "exact") y == p else grepl(p, y, perl = TRUE)) {
          if (!identical(r$aligned_value[k], v))
            changed[[length(changed) + 1]] <- data.frame(line = r$line[k], OTAv3_column = sh,
              rule_data_source = ifelse(is.na(r$data_source[k]), "<all>", r$data_source[k]), raw_value = r$raw_value[k],
              aligned_value = r$aligned_value[k], match = ifelse(is.na(r$match[k]), "contains", r$match[k]),
              accepted_value = v, applies_to = ifelse(is.na(ds), "<all>", ds), stringsAsFactors = FALSE)
          break
        }
      }
    }
  }
}
if (length(changed)) {
  changed <- do.call(rbind, changed)
  # One row per rule and accepted value; the data sources it applies to "|"-separated
  changed <- aggregate(applies_to ~ line + OTAv3_column + rule_data_source + raw_value + aligned_value + match +
                         accepted_value, changed, function(x) paste(unique(x), collapse = "|"))
  changed <- changed[order(changed$line, changed$accepted_value), ]
  message("value_mappings rules that would change an Accepted_values value in ", basename(out_model), " (line of ",
          basename(out_vm), "):")
  print(changed, row.names = FALSE)
} else message("No value_mappings rule changes an Accepted_values value")
message("Wrote ", out_vm, if (has_sheet) paste0(" and ", out_model))
