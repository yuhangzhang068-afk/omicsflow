#!/usr/bin/env Rscript
# Independent base-R reference computations for scRNA deep delivery tests.
# Modes:
#   marker_means    <counts_tsv> <clusters_tsv> <genes_csv> <out_tsv>
#   pairwise_diff   <counts_tsv> <clusters_tsv> <genes_csv> <cluster_a> <cluster_b> <out_tsv>
#   correlation     <xy_tsv> <out_tsv>
#   contingency     <matrix_tsv> <out_tsv>
# No external R packages are required.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: scrna_deep_ref.R <mode> ...")
}
mode <- args[[1]]

read_tsv <- function(path) {
  utils::read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                    stringsAsFactors = FALSE, quote = "", comment.char = "")
}

write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

read_counts <- function(path) {
  df <- read_tsv(path)
  cells <- as.character(df[[1]])
  mat <- as.matrix(df[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- cells
  mat
}

log_normalize <- function(mat) {
  lib <- rowSums(mat)
  lib[!is.finite(lib) | lib <= 0] <- 1
  log1p(sweep(mat, 1, lib, "/") * 1e4)
}

read_clusters <- function(path) {
  df <- read_tsv(path)
  df$cell <- as.character(df$cell)
  df$cluster <- as.character(df$cluster)
  df
}

gene_list <- function(x) {
  g <- strsplit(x, ",")[[1]]
  g[nzchar(g)]
}

if (mode == "marker_means") {
  counts_path <- args[[2]]
  clusters_path <- args[[3]]
  genes <- gene_list(args[[4]])
  out_path <- args[[5]]
  counts <- read_counts(counts_path)
  clusters <- read_clusters(clusters_path)
  keep <- intersect(clusters$cell, rownames(counts))
  clusters <- clusters[match(keep, clusters$cell), , drop = FALSE]
  mat <- counts[keep, , drop = FALSE]
  norm <- log_normalize(mat)
  out <- list()
  for (g in genes) {
    if (!(g %in% colnames(norm))) next
    for (cl in sort(unique(clusters$cluster))) {
      idx <- which(clusters$cluster == cl)
      out[[length(out) + 1]] <- data.frame(
        gene = g, cluster = cl, n_cells = length(idx),
        mean_lognorm = mean(norm[idx, g]), stringsAsFactors = FALSE
      )
    }
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame(
    gene = character(0), cluster = character(0), n_cells = integer(0), mean_lognorm = numeric(0)
  )
  write_tsv(res, out_path)
} else if (mode == "pairwise_diff") {
  counts_path <- args[[2]]
  clusters_path <- args[[3]]
  genes <- gene_list(args[[4]])
  cluster_a <- args[[5]]
  cluster_b <- args[[6]]
  out_path <- args[[7]]
  counts <- read_counts(counts_path)
  clusters <- read_clusters(clusters_path)
  keep <- intersect(clusters$cell, rownames(counts))
  clusters <- clusters[match(keep, clusters$cell), , drop = FALSE]
  norm <- log_normalize(counts[keep, , drop = FALSE])
  ia <- which(clusters$cluster == cluster_a)
  ib <- which(clusters$cluster == cluster_b)
  out <- list()
  for (g in genes) {
    if (!(g %in% colnames(norm))) next
    xa <- norm[ia, g]
    xb <- norm[ib, g]
    wp <- NA_real_
    if (length(xa) > 1 && length(xb) > 1) {
      wp <- suppressWarnings(stats::wilcox.test(xa, xb, exact = FALSE)$p.value)
    }
    out[[length(out) + 1]] <- data.frame(
      gene = g, cluster_a = cluster_a, cluster_b = cluster_b,
      n_a = length(xa), n_b = length(xb),
      mean_a = mean(xa), mean_b = mean(xb),
      mean_diff = mean(xa) - mean(xb), wilcox_p = wp,
      stringsAsFactors = FALSE
    )
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame(
    gene = character(0), cluster_a = character(0), cluster_b = character(0),
    n_a = integer(0), n_b = integer(0), mean_a = numeric(0), mean_b = numeric(0),
    mean_diff = numeric(0), wilcox_p = numeric(0)
  )
  write_tsv(res, out_path)
} else if (mode == "correlation") {
  df <- read_tsv(args[[2]])
  out_path <- args[[3]]
  x <- as.numeric(df[[1]])
  y <- as.numeric(df[[2]])
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  res <- data.frame(method = character(0), statistic = numeric(0),
                    pvalue = numeric(0), n = integer(0), stringsAsFactors = FALSE)
  if (length(x) >= 3 && stats::sd(x) > 0 && stats::sd(y) > 0) {
    for (m in c("pearson", "spearman", "kendall")) {
      ct <- suppressWarnings(stats::cor.test(x, y, method = m, exact = FALSE))
      res[nrow(res) + 1, ] <- list(m, unname(ct$estimate), ct$p.value, length(x))
    }
  }
  write_tsv(res, out_path)
} else if (mode == "contingency") {
  df <- read_tsv(args[[2]])
  out_path <- args[[3]]
  rn <- as.character(df[[1]])
  mat <- as.matrix(df[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- rn
  chi <- suppressWarnings(stats::chisq.test(mat))
  res <- data.frame(test = "chi_square", statistic = unname(chi$statistic),
                    dof = unname(chi$parameter), pvalue = chi$p.value,
                    odds_ratio = NA_real_, stringsAsFactors = FALSE)
  if (all(dim(mat) == c(2, 2))) {
    f <- suppressWarnings(stats::fisher.test(mat))
    res[nrow(res) + 1, ] <- list("fisher_exact", NA_real_, NA_real_, f$p.value,
                                 unname(f$estimate))
  }
  write_tsv(res, out_path)
} else {
  stop(sprintf("unknown mode: %s", mode))
}
