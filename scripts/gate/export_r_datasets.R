#!/usr/bin/env Rscript
# Export bundled public example datasets from installed R packages to plain TSV.
# Usage: Rscript export_r_datasets.R <dataset> <out_dir>
# dataset: dietswap | nutrimouse
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: export_r_datasets.R <dietswap|nutrimouse> <out_dir>")
dataset <- args[1]; out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (dataset == "dietswap") {
  suppressPackageStartupMessages({ library(microbiome); library(phyloseq) })
  data(dietswap, package = "microbiome")
  ab <- as.data.frame(abundances(dietswap), check.names = FALSE)
  table_df <- data.frame(feature_id = rownames(ab), ab, check.names = FALSE)
  sd <- as.data.frame(sample_data(dietswap), stringsAsFactors = FALSE)
  obs <- data.frame(sample = rownames(sd), group = as.character(sd$nationality),
                    sample_type = "sample", stringsAsFactors = FALSE)
  tt <- as.data.frame(tax_table(dietswap), stringsAsFactors = FALSE)
  tax_df <- data.frame(feature_id = rownames(tt), tt[, intersect(c("Phylum", "Family", "Genus"), colnames(tt)), drop = FALSE],
                       check.names = FALSE)
  write.table(tax_df, file.path(out_dir, "taxonomy.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  write.table(table_df, file.path(out_dir, "table.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  write.table(obs, file.path(out_dir, "observations.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  cat("dietswap", nrow(table_df), "features", ncol(table_df) - 1, "samples\n")
} else if (dataset == "nutrimouse") {
  suppressPackageStartupMessages(library(mixOmics))
  data(nutrimouse, package = "mixOmics")
  lip <- as.matrix(nutrimouse$lipid)
  mat <- t(lip)
  colnames(mat) <- paste0("M", seq_len(ncol(mat)))
  table_df <- data.frame(feature_id = colnames(lip), mat, check.names = FALSE)
  obs <- data.frame(sample = colnames(mat), group = as.character(nutrimouse$genotype),
                    sample_type = "sample", stringsAsFactors = FALSE)
  write.table(table_df, file.path(out_dir, "table.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  write.table(obs, file.path(out_dir, "observations.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  cat("nutrimouse", nrow(table_df), "features", ncol(table_df) - 1, "samples\n")
} else {
  stop("unknown dataset: ", dataset)
}
