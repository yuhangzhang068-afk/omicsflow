#!/usr/bin/env Rscript
# Independent R reference pipeline for the omicsflow scrna engine cross-check.
# Uses scran/scater/igraph (all GPL-3 / open source, invoked as an external process only;
# no code is copied into the MIT core package).
#
# Input:  raw 10x matrix directory (matrix.mtx, genes.tsv/features.tsv, barcodes.tsv)
#         + the Python delivery directory (same cells / gene universe as the Python run)
# Steps:  subset to the Python-QC-retained cells and filtered genes -> scran logNormCounts ->
#         modelGeneVar + getTopHVGs(2000) -> PCA(30) -> SNN graph (k=15) -> Leiden (res=1.0)
#         -> Wilcoxon markers per R cluster (scran::findMarkers).
# Output: JSON + TSV files in --out-dir (consumed by scripts/scrna/reference_compare.py).

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scran)
  library(scater)
  library(igraph)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[[i + 1]]
}
input <- get_arg("--input")
delivery <- get_arg("--delivery")
outdir <- get_arg("--out")
seed <- as.integer(get_arg("--seed", "123"))
n_hvg <- as.integer(get_arg("--n-hvg", "2000"))
n_pcs <- as.integer(get_arg("--n-pcs", "30"))
k_nn <- as.integer(get_arg("--k", "15"))
resolution <- as.numeric(get_arg("--resolution", "1.0"))
if (is.null(input) || is.null(delivery) || is.null(outdir)) {
  stop("usage: reference_scran.R --input <10x_dir> --delivery <python_delivery> --out <out_dir>")
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

# ---------- read 10x matrix ----------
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
stopifnot(nrow(mat) == length(genes), ncol(mat) == length(barcodes))
rownames(mat) <- genes
colnames(mat) <- barcodes
mat <- as(mat, "CsparseMatrix")

# keeper copy of the full raw matrix for doublet detection comparison
raw_mat <- mat

# ---------- subset to Python-QC-retained cells and filtered gene universe ----------
clusters_py <- read.delim(file.path(delivery, "05.DimReduction_Clustering", "clusters.tsv"),
                          stringsAsFactors = FALSE)
hvg_py <- read.delim(file.path(delivery, "03.Normalization_HVG", "hvg.tsv"),
                     stringsAsFactors = FALSE)
common_cells <- intersect(clusters_py$cell, colnames(mat))
gene_universe <- intersect(unique(hvg_py$gene), rownames(mat))
mat <- mat[gene_universe, common_cells, drop = FALSE]
cat(sprintf("[R] subset: %d genes x %d cells\n", nrow(mat), ncol(mat)))

# sum duplicated gene symbols (kept as unique names for R)
if (anyDuplicated(rownames(mat))) {
  grp <- factor(rownames(mat), levels = unique(rownames(mat)))
  ind <- sparseMatrix(i = as.integer(grp), j = seq_along(grp), x = 1,
                      dims = c(nlevels(grp), length(grp)))
  mat <- as(ind %*% mat, "CsparseMatrix")
  rownames(mat) <- levels(grp)
  colnames(mat) <- common_cells
}

sce <- SingleCellExperiment(list(counts = mat))
sce <- logNormCounts(sce)  # scran pooled size-factor normalisation + log2

# ---------- HVG ----------
dec <- modelGeneVar(sce)
hvgs <- rownames(dec)[order(dec$bio, decreasing = TRUE)][seq_len(min(n_hvg, nrow(dec)))]
write.table(data.frame(gene = hvgs), file.path(outdir, "r_hvg.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---------- PCA / SNN graph / Leiden ----------
set.seed(seed)
sce <- runPCA(sce, subset_row = hvgs, ncomponents = n_pcs, scale = TRUE,
              BSPARAM = BiocSingular::IrlbaParam())
g <- buildSNNGraph(sce, k = k_nn, use.dimred = "PCA", type = "jaccard")
set.seed(seed)
cl <- cluster_leiden(g, objective_function = "modularity",
                     resolution = resolution, n_iterations = 2)
r_clusters <- factor(cl$membership)
names(r_clusters) <- colnames(sce)
write.table(data.frame(cell = names(r_clusters), r_cluster = as.character(r_clusters)),
            file.path(outdir, "r_clusters.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("[R] clusters: %d\n", nlevels(r_clusters)))

# ---------- Wilcoxon markers per R cluster (scran::findMarkers) ----------
fm <- findMarkers(sce, groups = r_clusters, test.type = "wilcox", direction = "up",
                  pval.type = "any")
rows <- list()
for (cl_id in names(fm)) {
  tab <- as.data.frame(fm[[cl_id]])
  tab$gene <- rownames(tab)
  tab$r_cluster <- cl_id
  # rank by effect size (AUC / logFC) like scanpy's Wilcoxon score ranking, not by p-value
  # alone (p-value ranking favours highly expressed housekeeping genes).
  score_col <- intersect(c("summary.AUC", "summary.logFC", "logFC", "mean.logFC", "coef"), colnames(tab))
  if (length(score_col) > 0) {
    tab <- tab[order(-tab[[score_col[1]]], tab$p.value, tab$gene), , drop = FALSE]
    tab$score <- tab[[score_col[1]]]
  } else {
    tab <- tab[order(tab$p.value, tab$gene), , drop = FALSE]
    tab$score <- -log10(pmax(tab$p.value, 1e-300))
  }
  tab <- head(tab, 200)
  tab$rank <- seq_len(nrow(tab))
  fdr <- if ("FDR" %in% colnames(tab)) tab$FDR else rep(NA_real_, nrow(tab))
  rows[[cl_id]] <- data.frame(r_cluster = tab$r_cluster, gene = tab$gene, rank = tab$rank,
                              score = tab$score, p.value = tab$p.value, FDR = fdr,
                              stringsAsFactors = FALSE)
}
mk <- do.call(rbind, rows)
write.table(mk, file.path(outdir, "r_markers.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# ---------- doublet comparison (scDblFinder) on Python-QC-passed cells, all genes ----------
dbl_info <- list(ran = FALSE)
try({
  library(scDblFinder)
  qc_tab <- read.delim(file.path(delivery, "02.QC", "cell_qc.tsv"), stringsAsFactors = FALSE)
  qc_cells <- qc_tab$cell[as.logical(qc_tab$pass_qc)]
  qc_cells <- intersect(qc_cells, colnames(raw_mat))
  sce_raw <- SingleCellExperiment(list(counts = raw_mat[, qc_cells, drop = FALSE]))
  set.seed(seed)
  sce_raw <- scDblFinder(sce_raw, samples = NULL, dbr = NULL)
  dbl <- data.frame(cell = colnames(sce_raw), scdblfinder_class = sce_raw$scDblFinder.class,
                    scdblfinder_score = sce_raw$scDblFinder.score)
  write.table(dbl, file.path(outdir, "r_doublets.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
  dbl_info <- list(ran = TRUE, n_doublets = sum(dbl$scdblfinder_class == "doublet"),
                   n_cells = nrow(dbl))
}, silent = TRUE)

summary_lines <- c(
  sprintf('"n_cells": %d', ncol(sce)),
  sprintf('"n_genes": %d', nrow(sce)),
  sprintf('"n_hvg": %d', length(hvgs)),
  sprintf('"n_pcs": %d', n_pcs),
  sprintf('"k": %d', k_nn),
  sprintf('"resolution": %s', format(resolution)),
  sprintf('"n_clusters": %d', nlevels(r_clusters)),
  sprintf('"doublet_check_ran": %s', ifelse(isTRUE(dbl_info$ran), "true", "false")),
  sprintf('"doublet_check_n_doublets": %s', ifelse(isTRUE(dbl_info$ran),
          as.character(dbl_info$n_doublets), "null"))
)
writeLines(paste0("{\n  ", paste(summary_lines, collapse = ",\n  "),
                  ",\n  \"engine\": \"R scran/scater + igraph cluster_leiden\"\n}"),
           file.path(outdir, "r_summary.json"))
cat("[R] done\n")