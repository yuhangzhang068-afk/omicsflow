#!/usr/bin/env Rscript
# Independent reference for the gate metabolomics linear model family:
# OLS of each processed feature value on group (reference vs target), with BH q-values.
# Usage: Rscript reference_metabolomics.R <processed_matrix.tsv> <observations.tsv>
#          <group_col> <reference> <target> <out.tsv>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("usage: reference_metabolomics.R <processed.tsv> <obs.tsv> <group_col> <reference> <target> <out.tsv>")
proc_path <- args[1]; obs_path <- args[2]; group_col <- args[3]
reference <- args[4]; target <- args[5]; out_path <- args[6]

proc <- read.delim(proc_path, check.names = FALSE, stringsAsFactors = FALSE)
obs <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!group_col %in% colnames(obs)) stop("observations missing group column: ", group_col)
samples <- as.character(obs$sample)
missing <- setdiff(samples, colnames(proc))
if (length(missing) > 0) stop("processed matrix missing samples: ", paste(missing, collapse = ", "))
group <- factor(as.character(obs[[group_col]]), levels = c(reference, target))
if (any(is.na(group))) stop("group contains levels outside reference/target")

features <- as.character(proc$feature_id)
rows <- lapply(seq_along(features), function(i) {
  y <- as.numeric(proc[i, samples])
  fit <- lm(y ~ group)
  co <- summary(fit)$coefficients
  row_name <- paste0("group", target)
  est <- if (row_name %in% rownames(co)) co[row_name, "Estimate"] else NA_real_
  pval <- if (row_name %in% rownames(co)) co[row_name, "Pr(>|t|)"] else NA_real_
  data.frame(feature_id = features[i], log2FC = est, pvalue = pval, stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
out$qvalue <- p.adjust(out$pvalue, method = "BH")
out$significant <- out$qvalue < 0.05
write.table(out, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("reference_metabolomics", nrow(out), "features\n")
