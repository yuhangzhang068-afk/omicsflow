#!/usr/bin/env Rscript
# Supplementary edgeR sensitivity analysis for the public RNA-seq gate dataset.
# Does NOT replace the pre-registered edgeR comparison (QLF + filterByExpr); it records how the
# number of significant genes depends on test/filter choices so the deviation is transparent.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) stop("usage: edger_supplement.R counts.tsv observations.tsv group_col ref target alpha out.json")
counts_path <- args[[1]]; obs_path <- args[[2]]; group_col <- args[[3]]; ref <- args[[4]]
target <- args[[5]]; alpha <- as.numeric(args[[6]]); out_json <- args[[7]]

suppressPackageStartupMessages(library(edgeR))
counts <- read.delim(counts_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_id" %in% colnames(counts)) colnames(counts)[1] <- "gene_id"
obs <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
samples <- as.character(obs$sample)
mat <- round(as.matrix(counts[, samples, drop = FALSE]))
rownames(mat) <- counts$gene_id
grp <- factor(obs[[group_col]], levels = c(ref, target))
y_all <- DGEList(counts = mat, group = grp)
keep_fe <- filterByExpr(y_all, group = grp)
keep_cpm <- rowSums(cpm(y_all) >= 1) >= 3

run_variant <- function(label, keep, test, prior_count = 10, robust = FALSE, treat_lfc = 0) {
  y <- DGEList(counts = mat, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ grp)
  y <- estimateDisp(y, design)
  if (test == "QLF") {
    fit <- glmQLFit(y, design, prior.count = prior_count, robust = robust)
    if (treat_lfc > 0) res <- glmTreat(fit, coef = 2, lfc = treat_lfc) else res <- glmQLFTest(fit, coef = 2)
  } else {
    fit <- glmFit(y, design, prior.count = prior_count)
    res <- glmLRT(fit, coef = 2)
  }
  tab <- topTags(res, n = Inf)$table
  c(label = label, tested = nrow(tab), n_sig = sum(tab$FDR < alpha),
    n_raw05 = sum(tab$PValue < 0.05),
    min_fdr = if (nrow(tab)) sprintf("%.6g", min(tab$FDR)) else "NA")
}
variants <- list(
  run_variant(paste0("QLF + filterByExpr (pre-registered reference), FDR<", alpha), keep_fe, "QLF"),
  run_variant(paste0("QLF + no filter, FDR<", alpha), rep(TRUE, nrow(mat)), "QLF"),
  run_variant(paste0("QLF + CPM>=1 in >=3 samples, FDR<", alpha), keep_cpm, "QLF"),
  run_variant(paste0("QLF + prior.count=1, FDR<", alpha), keep_fe, "QLF", prior_count = 1),
  run_variant(paste0("QLF + robust, FDR<", alpha), keep_fe, "QLF", robust = TRUE),
  run_variant(paste0("QLF + glmTreat lfc=0.5, FDR<", alpha), keep_fe, "QLF", treat_lfc = 0.5),
  run_variant(paste0("QLF + glmTreat lfc=1, FDR<", alpha), keep_fe, "QLF", treat_lfc = 1),
  run_variant(paste0("LRT + filterByExpr, FDR<", alpha), keep_fe, "LRT"),
  run_variant(paste0("LRT + no filter, FDR<", alpha), rep(TRUE, nrow(mat)), "LRT"),
  run_variant(paste0("LRT + prior.count=1, FDR<", alpha), keep_fe, "LRT", prior_count = 1)
)
esc <- function(x) gsub('"', '\\\\"', as.character(x))
rows <- vapply(variants, function(v) {
  sprintf('{"label":"%s","tested":%s,"n_sig_fdr":%s,"n_raw_p05":%s,"min_fdr":%s}',
          esc(v[["label"]]), v[["tested"]], v[["n_sig"]], v[["n_raw05"]], v[["min_fdr"]])
}, character(1))
json <- paste0('{\n  "schema": "omicsflow.gate.edger_supplement/1",\n',
               '  "note": "Supplementary sensitivity analysis; does not replace the pre-registered QLF + filterByExpr edgeR comparison.",\n',
               '  "alpha": ', alpha, ', "group_column": "', esc(group_col), '", "reference": "', esc(ref),
               '", "target": "', esc(target), '",\n  "variants": [\n    ',
               paste(rows, collapse = ",\n    "), '\n  ]\n}\n')
writeLines(json, out_json)
cat("edgeR supplement written:", out_json, "\n")
