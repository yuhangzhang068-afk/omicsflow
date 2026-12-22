#!/usr/bin/env Rscript
# Independent reference annotation with SingleR + celldex (Monaco immune reference).
# Used only to evaluate the marker-panel annotation of the Python engine (gate §2.2 ③);
# celldex/SingleR are called as an external process and their code is not copied into the repo.
#
# Usage: Rscript scripts/scrna/reference_singler.R --input <10x_dir> --out <out_dir> [--seed 123]

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scuttle)
  library(SingleR)
  library(celldex)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[[i + 1]]
}
input <- get_arg("--input")
outdir <- get_arg("--out")
seed <- as.integer(get_arg("--seed", "123"))
ref_name <- get_arg("--reference", "MonacoImmuneData")
if (is.null(input) || is.null(outdir)) {
  stop("usage: reference_singler.R --input <10x_dir> --out <out_dir>")
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dirname(outdir), "ExperimentHub"), recursive = TRUE, showWarnings = FALSE)
options(ExperimentHub.cache = file.path(dirname(outdir), "ExperimentHub"))
set.seed(seed)

pick <- function(names) {
  for (nm in names) {
    p <- file.path(input, nm)
    if (file.exists(p)) return(p)
  }
  NULL
}
mpath <- pick(c("matrix.mtx", "matrix.mtx.gz"))
fpath <- pick(c("genes.tsv", "features.tsv", "genes.tsv.gz", "features.tsv.gz"))
bpath <- pick(c("barcodes.tsv", "barcodes.tsv.gz"))
if (is.null(mpath) || is.null(fpath) || is.null(bpath)) stop("10x files not found in --input")
mat <- readMM(mpath)
feat <- read.delim(fpath, header = FALSE, stringsAsFactors = FALSE)
barcodes <- readLines(bpath)
genes <- if (ncol(feat) > 1L) feat[[2]] else feat[[1]]
rownames(mat) <- genes
colnames(mat) <- barcodes
mat <- as(mat, "CsparseMatrix")
if (anyDuplicated(rownames(mat))) {
  grp <- factor(rownames(mat), levels = unique(rownames(mat)))
  ind <- sparseMatrix(i = as.integer(grp), j = seq_along(grp), x = 1,
                      dims = c(nlevels(grp), length(grp)))
  mat <- as(ind %*% mat, "CsparseMatrix")
  rownames(mat) <- levels(grp)
  colnames(mat) <- barcodes
}
sce <- SingleCellExperiment(list(counts = mat))
sce <- logNormCounts(sce)

cat(sprintf("[SingleR] test: %d genes x %d cells; loading reference %s ...\n",
            nrow(sce), ncol(sce), ref_name))
ref <- switch(ref_name,
              MonacoImmuneData = celldex::MonacoImmuneData(),
              HumanPrimaryCellAtlasData = celldex::HumanPrimaryCellAtlasData(),
              stop("unknown reference: ", ref_name))
common <- intersect(rownames(sce), rownames(ref))
sce <- sce[common, ]
ref <- ref[common, ]
pred <- SingleR(test = sce, ref = ref, labels = ref$label.main,
                de.method = "wilcox", assay.type.test = "logcounts")
out <- data.frame(cell = rownames(pred), singler_label = as.character(pred$labels),
                  singler_label_fine = as.character(pred$labels),
                  stringsAsFactors = FALSE)
if ("label.fine" %in% colnames(colData(ref))) {
  pred_fine <- SingleR(test = sce, ref = ref, labels = ref$label.fine,
                       de.method = "wilcox", assay.type.test = "logcounts")
  out$singler_label_fine <- as.character(pred_fine$labels)
}
out$pruned_label <- as.character(pred$pruned.labels)
write.table(out, file.path(outdir, "singler_labels.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
writeLines(sprintf('{"reference": "%s", "n_cells": %d, "n_reference_genes": %d, "n_common_genes": %d}',
                   ref_name, nrow(out), nrow(ref), length(common)),
           file.path(outdir, "singler_summary.json"))
cat(sprintf("[SingleR] labelled %d cells; top labels: %s\n", nrow(out),
            paste(names(sort(table(out$singler_label), decreasing = TRUE))[1:5], collapse = ", ")))