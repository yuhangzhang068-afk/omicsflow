#!/usr/bin/env Rscript
# Simulated single-cell RNA-seq with known cell types, known DE genes and known batch effects.
# Uses splatter (GPL-3) as an independent local process; no splatter code is copied into the repo.
#
# Design (pre-registered in docs/SC_SPATIAL_RULES.md):
#   * 4 cell types (CT1..CT4), 2 conditions (ctrl = Group1, trt = Group2), 4 replicates each
#   * per cell type: splatSimulate(method="groups", nGenes=2000, de.prob=0) draws ctrl/trt cells
#     from the same baseline distribution; condition DE is then applied explicitly to
#     n_de = round(nGenes * de_prob) expressed genes per cell type with |log2FC| ~ lfc_loc
#     (up/down), via Poisson resampling, so the truth set and effect size are exact.
#   * cells of each condition are split into 4 replicate samples; a shared lognormal batch
#     effect (batch1..batch4, sd = batch_sd, crossed with condition) is applied via Poisson
#     resampling. Truth tables (DE genes + direction, cell types) are written out.
#
# Usage: Rscript scripts/scrna/simulate_splatter.R --out .cache/scrna/simulated --seed 123

suppressPackageStartupMessages({
  library(splatter)
  library(SingleCellExperiment)
  library(Matrix)
})

parse_args <- function(args) {
  out <- list(out = ".cache/scrna/simulated", seed = 123L, cell_types = 4L, reps = 4L,
              cells_per_group = 480L, n_genes = 2000L, de_prob = 0.01, lfc_loc = 0.8,
              batch_sd = 0.35)
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (key %in% names(out) && i < length(args)) {
      out[[key]] <- type.convert(args[i + 1], as.is = TRUE)
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
outdir <- opt$out
dir.create(file.path(outdir, "input"), recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

cell_types <- paste0("CT", seq_len(opt$cell_types))
reps <- opt$reps
batch_names <- paste0("batch", seq_len(reps))
batch_factors <- lapply(batch_names, function(b) {
  f <- exp(rnorm(opt$n_genes, 0, opt$batch_sd) - 0.5 * opt$batch_sd^2)
  names(f) <- paste0("Gene", seq_len(opt$n_genes))
  f
})
names(batch_factors) <- batch_names

all_counts <- list()
all_cells <- list()
all_truth <- list()

for (ci in seq_along(cell_types)) {
  ct <- cell_types[ci]
  set.seed(opt$seed + 1000L * ci)
  sim <- splatSimulate(
    method = "groups", nGenes = opt$n_genes,
    batchCells = c(2L * opt$cells_per_group),
    group.prob = c(0.5, 0.5),
    de.prob = 0, de.facLoc = 0.1, de.facScale = 0.1,
    seed = opt$seed + 17L * ci, verbose = FALSE
  )
  counts <- as.matrix(assay(sim, "counts"))
  rownames(counts) <- paste0("Gene", seq_len(nrow(counts)))
  groups <- as.integer(colData(sim)$Group)  # 1 = ctrl, 2 = trt
  cond <- ifelse(groups == 1L, "ctrl", "trt")

  # explicit condition DE: choose expressed genes, assign up/down and a log2 fold change
  set.seed(opt$seed + 3000L + ci)
  gene_means <- rowMeans(counts)
  candidates <- which(gene_means >= quantile(gene_means, 0.25) & gene_means <= quantile(gene_means, 0.90))
  n_de <- max(5L, round(opt$n_genes * opt$de_prob))
  de_genes <- sort(sample(candidates, min(n_de, length(candidates))))
  signs <- sample(c(-1L, 1L), length(de_genes), replace = TRUE)
  lfc <- signs * (opt$lfc_loc + abs(rnorm(length(de_genes), 0, 0.15)))
  trt_idx <- which(cond == "trt")
  for (j in seq_along(de_genes)) {
    g <- de_genes[j]
    fac <- 2 ^ lfc[j]
    lam <- counts[g, trt_idx] * fac
    counts[g, trt_idx] <- rpois(length(lam), lambda = lam)
  }
  truth <- data.frame(cell_type = ct, gene = rownames(counts)[de_genes],
                      direction = ifelse(lfc > 0, "up", "down"),
                      defac_group1 = ifelse(lfc > 0, 1, 2 ^ abs(lfc)),
                      defac_group2 = ifelse(lfc > 0, 2 ^ lfc, 1),
                      log2fc_true = lfc, stringsAsFactors = FALSE)
  all_truth[[ct]] <- truth

  ncell <- ncol(counts)
  barcodes <- sprintf("%s_c%d", ct, seq_len(ncell))
  # split each condition into `reps` replicate samples (batch effect is crossed with condition)
  rep_id <- integer(ncell)
  set.seed(opt$seed + 5000L + ci)
  for (g in c("ctrl", "trt")) {
    idx <- which(cond == g)
    rep_id[idx] <- sample(rep(seq_len(reps), length.out = length(idx)))
  }
  # apply the shared lognormal batch effect via Poisson resampling
  new_counts <- counts
  for (r in seq_len(reps)) {
    idx <- which(rep_id == r)
    if (!length(idx)) next
    fac <- batch_factors[[r]]
    lam <- sweep(counts[, idx, drop = FALSE], 1, fac, `*`)
    new_counts[, idx] <- matrix(rpois(length(lam), lambda = as.numeric(lam)),
                                nrow = nrow(lam))
  }
  colnames(new_counts) <- barcodes
  all_counts[[ct]] <- new_counts
  all_cells[[ct]] <- data.frame(
    barcode = barcodes, sample = paste0(cond, "_rep", rep_id),
    group = cond, batch = paste0("batch", rep_id), cell_type = ct,
    replicate = rep_id, stringsAsFactors = FALSE
  )
  cat(sprintf("%s: %d cells, %d DE genes, groups ctrl=%d trt=%d\n",
              ct, ncell, nrow(truth), sum(cond == "ctrl"), sum(cond == "trt")))
}

counts <- do.call(cbind, all_counts)
cells <- do.call(rbind, all_cells)
truth_de <- do.call(rbind, all_truth)
rownames(truth_de) <- NULL
stopifnot(identical(colnames(counts), cells$barcode))
stopifnot(all(rownames(counts) == paste0("Gene", seq_len(nrow(counts)))))

# write 10x-style input (genes x cells MatrixMarket)
writeMM(as(counts, "dgTMatrix"), file.path(outdir, "input", "matrix.mtx"))
features <- data.frame(gene_id = rownames(counts), gene_symbol = rownames(counts),
                       feature_type = "Gene Expression")
write.table(features, file.path(outdir, "input", "features.tsv"), sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)
writeLines(colnames(counts), file.path(outdir, "input", "barcodes.tsv"))
write.table(cells, file.path(outdir, "observations.tsv"), sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE)
write.table(truth_de, file.path(outdir, "truth_de.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
write.table(cells, file.path(outdir, "truth_cells.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)

params <- sprintf(paste0(
  '{\n  "generator": "splatter %s (R %s)",\n  "seed": %d,\n  "cell_types": %d,\n',
  '  "replicates_per_condition": %d,\n  "cells_per_condition_per_type": %d,\n',
  '  "n_genes": %d,\n  "de_prob": %s,\n  "lfc_loc": %s,\n',
  '  "batch_effect_sd": %s,\n  "design": "4 cell types x 2 conditions x 4 replicate batches (batch crossed with condition)"\n}\n'),
  as.character(packageVersion("splatter")), getRversion(), opt$seed, opt$cell_types,
  opt$reps, opt$cells_per_group, opt$n_genes, format(opt$de_prob), format(opt$lfc_loc), format(opt$batch_sd))
writeLines(params, file.path(outdir, "params.json"))
cat(sprintf("wrote %s: %d genes x %d cells, %d truth DE rows\n",
            outdir, nrow(counts), ncol(counts), nrow(truth_de)))
