#!/usr/bin/env Rscript
# Independent R DESeq2 fallback for pseudobulk differential expression.
# Called by omicsflow/scrna/de.py only if PyDESeq2 fails; DESeq2 (LGPL) is invoked as an
# external process and its code is not copied into the MIT core repository.
#
# Usage: Rscript pseudobulk_deseq2.R --counts <genes x pseudosamples tsv> --meta <meta tsv>
#   --out <result tsv> --group group --reference ctrl --target stim --design "~batch+group"

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[[i + 1]]
}
counts_path <- get_arg("--counts")
meta_path <- get_arg("--meta")
out_path <- get_arg("--out")
group_col <- get_arg("--group", "group")
reference <- get_arg("--reference")
target <- get_arg("--target")
design_str <- get_arg("--design", paste0("~", group_col))
if (is.null(counts_path) || is.null(meta_path) || is.null(out_path)) {
  stop("usage: pseudobulk_deseq2.R --counts <> --meta <> --out <> --group <> --reference <> --target <>")
}

counts <- read.delim(counts_path, row.names = 1, check.names = FALSE)
meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
rownames(meta) <- make.unique(as.character(meta$pseudosample))
meta <- meta[colnames(counts), , drop = FALSE]
for (c in colnames(meta)) meta[[c]] <- as.factor(meta[[c]])
counts <- as.matrix(counts)
mode(counts) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = as.formula(design_str))
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c(group_col, target, reference), alpha = 0.05)
out <- data.frame(gene = rownames(res), baseMean = res$baseMean,
                  log2FoldChange = res$log2FoldChange, pvalue = res$pvalue,
                  padj = res$padj, stat = res$stat, stringsAsFactors = FALSE)
write.table(out, out_path, sep = "\t", row.names = FALSE, quote = FALSE)