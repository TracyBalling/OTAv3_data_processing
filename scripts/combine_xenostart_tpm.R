#!/usr/bin/env Rscript
# Combine the per-sample XenoSTART expression files into one genes x samples log2(TPM + 1) matrix.
# Rows are the union of Ensembl gene IDs across files; genes absent from a sample's file are NA
# (30 OV samples were quantified against a smaller annotation of 56358 genes vs. 63152 for the rest).

library(data.table)

in_dir <- "/LJ/CompBio2/share/data/omics/XenoSTART/v20210305/xenostart_proccessed_data/RNA_expr_FPKM_TPM/RNA_expression_FPKM_TPM"
out_file <- "XenoSTART_log2TPM_mat.RData"

files <- list.files(in_dir, pattern = "_expression_FPKM_TPM\\.txt$", full.names = TRUE)
names(files) <- sub("_expression_FPKM_TPM\\.txt$", "", basename(files))
stopifnot(!anyDuplicated(names(files)))
message("Reading ", length(files), " files from ", in_dir)

# Returns a named TPM vector (names = Gene_ID) for one sample file.
read_tpm <- function(f, sample_id) {
  d <- fread(f, select = c("Sample", "Gene_ID", "TPM"))
  if (!all(d$Sample == sample_id)) stop("Sample column does not match file name in ", f)
  if (anyDuplicated(d$Gene_ID)) stop("Duplicate Gene_IDs in ", f)
  setNames(d$TPM, d$Gene_ID)
}

tpm_list <- Map(read_tpm, files, names(files))

all_genes <- sort(unique(unlist(lapply(tpm_list, names), use.names = FALSE)))
tpm_mat <- matrix(NA_real_, nrow = length(all_genes), ncol = length(tpm_list),
                  dimnames = list(all_genes, names(tpm_list)))
for (s in names(tpm_list)) {
  tpm_mat[names(tpm_list[[s]]), s] <- tpm_list[[s]]
}
rm(tpm_list); invisible(gc())

n_missing <- colSums(is.na(tpm_mat))
message(sum(n_missing > 0), " samples are missing some genes (NA): ",
        paste(unique(n_missing[n_missing > 0]), collapse = ", "), " genes each")

XenoSTART_log2TPM_mat <- log2(tpm_mat + 1)
rm(tpm_mat); invisible(gc())

save(XenoSTART_log2TPM_mat, file = out_file)
message("Saved log2(TPM + 1) for ", nrow(XenoSTART_log2TPM_mat), " genes x ",
        ncol(XenoSTART_log2TPM_mat), " samples to ", out_file)
