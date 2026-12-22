#!/usr/bin/env Rscript
# Run one differential-expression engine (DESeq2 or edgeR) on one contrast and write the
# OmicsFlow standard columns: gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat,
# pvalue, padj. Used only as an independent local reference for OP 2.3 (engine consistency);
# the packages are not bundled with OmicsFlow.
#
# Usage: Rscript run_engine.R <counts.tsv> <observations.tsv> <group_col> <reference> <target>
#                             <alpha> <deseq2|edger> <out.tsv>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8) {
  stop("用法: run_engine.R <counts> <observations> <group_col> <ref> <target> <alpha> <deseq2|edger> <out>")
}
counts_path <- args[1]; obs_path <- args[2]; group_col <- args[3]
reference <- args[4]; target <- args[5]; alpha <- as.numeric(args[6])
engine <- args[7]; out_path <- args[8]

suppressPackageStartupMessages({
  if (engine == "deseq2") library(DESeq2) else if (engine == "edger") library(edgeR) else stop("未知引擎: ", engine)
})

counts_df <- read.delim(counts_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_id" %in% colnames(counts_df)) colnames(counts_df)[1] <- "gene_id"
if (!"gene_name" %in% colnames(counts_df)) counts_df$gene_name <- counts_df$gene_id
sample_cols <- setdiff(colnames(counts_df), c("gene_id", "gene_name"))
obs <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!group_col %in% colnames(obs)) stop("observations 里没有分组列: ", group_col)
samples <- as.character(obs[["sample"]])
missing <- setdiff(samples, sample_cols)
if (length(missing) > 0) stop("计数矩阵缺少样本列: ", paste(missing, collapse = ", "))
mat <- as.matrix(counts_df[, samples, drop = FALSE])
storage.mode(mat) <- "numeric"
mat <- round(mat)  # DESeq2/edgeR 要求整数计数（与 OmicsFlow 约定一致）
rownames(mat) <- counts_df$gene_id
gene_ids <- counts_df$gene_id
gene_names <- counts_df$gene_name

group <- factor(as.character(obs[[group_col]]), levels = c(reference, target))
if (any(is.na(group))) stop("分组列里有不在 reference/target 里的值")

std <- data.frame(gene_id = gene_ids, gene_name = gene_names,
                  baseMean = NA_real_, log2FoldChange = NA_real_, lfcSE = NA_real_,
                  stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
                  stringsAsFactors = FALSE)

if (engine == "deseq2") {
  col_data <- data.frame(group = group, row.names = samples)
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = col_data, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("group", target, reference), alpha = alpha)
  std$baseMean <- res$baseMean
  std$log2FoldChange <- res$log2FoldChange
  std$lfcSE <- res$lfcSE
  std$stat <- res$stat
  std$pvalue <- res$pvalue
  std$padj <- res$padj
} else {
  y <- DGEList(counts = mat, group = group)
  keep <- filterByExpr(y, group = group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ group)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  coef <- grep("^group", colnames(design))[1]
  qlf <- glmQLFTest(fit, coef = coef)
  tab <- topTags(qlf, n = Inf, sort.by = "none")$table
  idx <- match(rownames(tab), gene_ids)
  logF <- tab$F
  std$baseMean[idx] <- 2^tab$logCPM
  std$log2FoldChange[idx] <- tab$logFC
  std$lfcSE[idx] <- NA_real_
  std$stat[idx] <- sign(tab$logFC) * sqrt(pmax(logF, 0))
  std$pvalue[idx] <- tab$PValue
  std$padj[idx] <- tab$FDR
}

write.table(std, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(engine, "done:", nrow(std), "genes,", sum(!is.na(std$padj)), "tested,", sum(std$padj < alpha, na.rm = TRUE), "significant\n")