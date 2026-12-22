#!/usr/bin/env Rscript
# Independent base-R reference for the deep bulk RNA-seq QC/differential layer.
# Computes per-sample library size, detected genes, Pearson correlation of
# log2(CPM + 1) and a per-gene Welch t-test between target and reference groups.
# Writes a JSON file; no R packages beyond base/stats are required.
#
# usage: Rscript rnaseq_qc_ref.R counts.tsv observations.tsv group_column reference target alpha out.json
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
  stop("usage: rnaseq_qc_ref.R counts.tsv observations.tsv group_column reference target alpha out.json")
}
counts_path <- args[[1]]
obs_path <- args[[2]]
group_col <- args[[3]]
ref_level <- args[[4]]
target_level <- args[[5]]
alpha <- as.numeric(args[[6]])
out_json <- args[[7]]

counts_df <- read.delim(counts_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_id" %in% colnames(counts_df)) {
  colnames(counts_df)[1] <- "gene_id"
}
gene_ids <- as.character(counts_df$gene_id)
obs <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"sample" %in% colnames(obs)) {
  colnames(obs)[1] <- "sample"
}
samples <- as.character(obs$sample)
group_values <- as.character(obs[[group_col]])

mat <- as.matrix(counts_df[, samples, drop = FALSE])
storage.mode(mat) <- "double"
mat[is.na(mat)] <- 0
rownames(mat) <- gene_ids

library_size <- colSums(mat)
detected_genes <- colSums(mat > 0)
detected_genes_ge10 <- colSums(mat >= 10)

cpm <- sweep(mat, 2, library_size, "/") * 1e6
logcpm <- log2(cpm + 1)
pearson <- cor(logcpm, method = "pearson")
pearson[is.na(pearson)] <- 0
diag(pearson) <- 1

ref_idx <- which(group_values == ref_level)
target_idx <- which(group_values == target_level)
if (length(ref_idx) == 0 || length(target_idx) == 0) {
  stop("reference or target group has no samples")
}

n_genes <- nrow(mat)
log2fc <- numeric(n_genes)
tstat <- numeric(n_genes)
pvalue <- rep(1, n_genes)
for (i in seq_len(n_genes)) {
  x <- logcpm[i, target_idx]
  y <- logcpm[i, ref_idx]
  log2fc[i] <- mean(x) - mean(y)
  if (length(x) >= 2 && length(y) >= 2 && (var(x) + var(y)) > 0) {
    tt <- tryCatch(t.test(x, y, var.equal = FALSE), error = function(e) NULL)
    if (!is.null(tt)) {
      tv <- unname(tt$statistic)
      pv <- unname(tt$p.value)
      if (is.finite(tv)) tstat[i] <- tv
      if (is.finite(pv)) pvalue[i] <- pv
    }
  }
  if (!is.finite(log2fc[i])) log2fc[i] <- 0
  if (!is.finite(tstat[i])) tstat[i] <- 0
  if (!is.finite(pvalue[i])) pvalue[i] <- 1
}

esc <- function(x) {
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", "\\\\n", x)
  x
}
fmt <- function(x) {
  if (!is.finite(x)) return("null")
  sprintf("%.12g", x)
}

json_quote <- function(x) vapply(x, function(v) sprintf("\"%s\"", esc(v)), character(1))

samples_json <- paste(json_quote(samples), collapse = ", ")
lib_items <- vapply(seq_along(samples), function(i) {
  sprintf("\"%s\": %s", esc(samples[i]), fmt(library_size[i]))
}, character(1))
detected_items <- vapply(seq_along(samples), function(i) {
  sprintf("\"%s\": %d", esc(samples[i]), as.integer(detected_genes[i]))
}, character(1))
detected10_items <- vapply(seq_along(samples), function(i) {
  sprintf("\"%s\": %d", esc(samples[i]), as.integer(detected_genes_ge10[i]))
}, character(1))
cor_rows <- vapply(seq_along(samples), function(i) {
  vals <- vapply(seq_along(samples), function(j) fmt(pearson[i, j]), character(1))
  sprintf("\"%s\": {%s}", esc(samples[i]),
          paste(sprintf("\"%s\": %s", vapply(samples, esc, character(1)), vals),
                collapse = ", "))
}, character(1))
diff_rows <- vapply(seq_len(n_genes), function(i) {
  direction <- if (log2fc[i] > 0) "up" else if (log2fc[i] < 0) "down" else "none"
  sig <- if (pvalue[i] < alpha) "true" else "false"
  sprintf("\"%s\": {\"log2fc\": %s, \"t\": %s, \"pvalue\": %s, \"direction\": \"%s\", \"significant\": %s}",
          esc(gene_ids[i]), fmt(log2fc[i]), fmt(tstat[i]), fmt(pvalue[i]), direction, sig)
}, character(1))

json <- paste0(
  "{\n",
  "  \"schema\": \"omicsflow.rnaseq_qc_ref/1\",\n",
  "  \"method\": \"base R colSums, cor on log2(CPM+1), Welch t.test on log2(CPM+1)\",\n",
  "  \"alpha\": ", fmt(alpha), ",\n",
  "  \"reference\": \"", esc(ref_level), "\",\n",
  "  \"target\": \"", esc(target_level), "\",\n",
  "  \"samples\": [", samples_json, "],\n",
  "  \"library_size\": {", paste(lib_items, collapse = ", "), "},\n",
  "  \"detected_genes\": {", paste(detected_items, collapse = ", "), "},\n",
  "  \"detected_genes_ge10\": {", paste(detected10_items, collapse = ", "), "},\n",
  "  \"pearson_log2cpm\": {\n    ", paste(cor_rows, collapse = ",\n    "), "\n  },\n",
  "  \"differential\": {\n    ", paste(diff_rows, collapse = ",\n    "), "\n  }\n",
  "}\n"
)
writeLines(json, out_json, useBytes = TRUE)
cat("rnaseq_qc_ref written:", out_json, "\n")
