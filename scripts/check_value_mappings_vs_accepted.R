#!/usr/bin/env Rscript
# Checks the value_mappings rules against the Accepted_values of every sheet of the metadata model and prints the rules
# that would change an accepted value (as align_metadata.R's map_values does: rows with the data source first, then
# those with none; "exact" or "contains" regular expression, case and surrounding whitespace ignored; first match wins).
# Same table as the end of merge_tissue_origin_mapping.R (line of the value_mappings file, rule, accepted value, data sources).
#
# Run from OTAv3_data: Rscript scripts/check_value_mappings_vs_accepted.R [model_xlsx] [value_mappings_file]
# (defaults reference_files/OTAv3_metadata_model_v1.xlsx and reference_files/value_mappings.tsv).

suppressMessages({library(data.table); library(readxl)})

args <- commandArgs(trailingOnly = TRUE)
model_file <- if (length(args) >= 1) args[1] else "reference_files/OTAv3_metadata_model_v1_20261211_045206.xlsx"
value_mappings_file <- if (length(args) >= 2) args[2] else "reference_files/value_mappings_20261211_045206.tsv"

is_blank <- function(x) is.na(x) | trimws(x) == ""

vm_new <- fread(value_mappings_file, data.table = FALSE, colClasses = "character", na.strings = "")
model <- sapply(excel_sheets(model_file), function(sh)
  as.data.frame(read_excel(model_file, sheet = sh, col_types = "text")), simplify = FALSE)

changed <- list()
for (sh in names(model)) {
  if (!"Accepted_values" %in% names(model[[sh]])) next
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
  message("value_mappings rules that would change an Accepted_values value in ", basename(model_file), " (line of ",
          basename(value_mappings_file), "):")
  print(changed, row.names = FALSE)
} else message("No value_mappings rule changes an Accepted_values value")
