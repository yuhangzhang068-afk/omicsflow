#!/usr/bin/env Rscript
# Independent reference implementation of single-sample pathway activity (ssGSEA).
#
# Primary path: GSVA::gsva(GSVA::ssgseaParam(normalize = TRUE)), loaded from the
# optional repo-local .cache/Rlib (never installed globally by OmicsFlow).
# Fallback: a base-R rank-weighted ssGSEA ECDF implementation with the same
# normalization rounding convention (used only when GSVA cannot be loaded).
#
# Usage:
#   Rscript scripts/references/pathway_activity_ref.R \
#     --expr expression.tsv --gmt sets.gmt --out scores.tsv \
#     [--min-size 5] [--max-size 500] [--force-base]
#
# Input expression TSV: first column = gene symbol, remaining columns = samples.
# Output TSV: first column = sample, remaining columns = gene-set scores.

suppressWarnings(suppressMessages({
  args <- commandArgs(trailingOnly = TRUE)
}))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else ""
repo_root <- if (nzchar(script_path)) {
  dirname(dirname(dirname(normalizePath(script_path, mustWork = FALSE))))
} else {
  normalizePath(getwd(), mustWork = FALSE)
}
rlib <- file.path(repo_root, ".cache", "Rlib")
if (dir.exists(rlib)) .libPaths(c(rlib, .libPaths()))

parse_args <- function(argv) {
  out <- list(expr = NULL, gmt = NULL, out = NULL, min_size = 5L,
              max_size = 500L, force_base = FALSE)
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (key == "--force-base") {
      out$force_base <- TRUE
      i <- i + 1L
      next
    }
    if (!startsWith(key, "--")) stop("unexpected argument: ", key)
    if (i + 1L > length(argv)) stop("missing value for ", key)
    value <- argv[[i + 1L]]
    field <- gsub("-", "_", sub("^--", "", key))
    if (field %in% c("min_size", "max_size")) value <- as.integer(value)
    out[[field]] <- value
    i <- i + 2L
  }
  if (is.null(out$expr) || is.null(out$gmt) || is.null(out$out)) {
    stop("usage: pathway_activity_ref.R --expr FILE --gmt FILE --out FILE [--min-size N] [--max-size N]")
  }
  out
}

opts <- parse_args(args)
expr <- as.matrix(read.delim(opts$expr, row.names = 1, check.names = FALSE,
                             stringsAsFactors = FALSE))
storage.mode(expr) <- "double"
if (any(!is.finite(expr))) {
  warning("non-finite expression values replaced by 0")
  expr[!is.finite(expr)] <- 0
}

gmt_lines <- readLines(opts$gmt, warn = FALSE)
gene_sets <- list()
for (line in gmt_lines) {
  if (!nzchar(trimws(line))) next
  parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
  if (length(parts) < 3L) next
  term <- trimws(parts[[1]])
  genes <- unique(trimws(parts[3:length(parts)]))
  genes <- genes[nzchar(genes)]
  if (nzchar(term) && length(genes)) gene_sets[[term]] <- genes
}
if (!length(gene_sets)) stop("no gene sets parsed from GMT")
gene_sets <- gene_sets[sort(names(gene_sets))]

base_ssgsea <- function(expr, sets, min_size, max_size) {
  n_genes <- nrow(expr)
  n_samples <- ncol(expr)
  names_sets <- names(sets)
  out <- matrix(NA_real_, nrow = n_samples, ncol = length(names_sets),
                dimnames = list(colnames(expr), names_sets))
  # rank-normalise within each sample exactly like ssGSEA (10000 * rank / N)
  ranked <- apply(expr, 2, function(x) {
    r <- rank(x, ties.method = "average", na.last = "keep")
    10000 * r / n_genes
  })
  if (!is.matrix(ranked)) ranked <- matrix(ranked, nrow = n_genes, dimnames = dimnames(expr))
  for (s in seq_len(n_samples)) {
    values <- ranked[, s]
    ord_desc <- order(values, decreasing = TRUE)
    sorted_genes <- rownames(expr)[ord_desc]
    sorted_values <- values[ord_desc]
    for (term in names_sets) {
      genes <- intersect(sets[[term]], rownames(expr))
      if (length(genes) < min_size || length(genes) > max_size) next
      is_hit <- sorted_genes %in% genes
      if (sum(is_hit) == 0L) next
      hit_weights <- ifelse(is_hit, abs(sorted_values)^0.25, 0)
      if (sum(hit_weights) <= 0) hit_weights <- as.numeric(is_hit)
      p_hit <- cumsum(hit_weights) / sum(hit_weights)
      p_miss <- cumsum(ifelse(is_hit, 0, 1)) / max(sum(!is_hit), 1)
      es <- sum(p_hit - p_miss)
      out[s, term] <- es
    }
  }
  # GSVA ssGSEA normalization (normalize = TRUE): divide the whole score matrix by
  # its global range (same convention observed from GSVA::gsva(ssgseaParam(normalize=TRUE))).
  finite <- is.finite(out)
  if (any(finite)) {
    rng <- diff(range(out[finite]))
    if (rng > 0) out[finite] <- out[finite] / rng
  }
  out
}

use_gsva <- FALSE
if (!opts$force_base) {
  use_gsva <- requireNamespace("GSVA", quietly = TRUE)
  if (use_gsva) {
    ok <- tryCatch({
      suppressPackageStartupMessages(library(GSVA))
      param <- GSVA::ssgseaParam(exprData = expr, geneSets = gene_sets,
                                 minSize = opts$min_size, maxSize = opts$max_size,
                                 normalize = TRUE, verbose = FALSE)
      scores <- GSVA::gsva(param, verbose = FALSE)
      scores <- t(scores)
      write.table(scores, opts$out, sep = "\t", quote = FALSE, col.names = NA)
      TRUE
    }, error = function(e) {
      warning("GSVA reference failed, falling back to base R: ", conditionMessage(e))
      FALSE
    })
    if (ok) use_gsva <- TRUE
  }
}
if (!use_gsva) {
  cat("[pathway_activity_ref] using base R rank-weighted ssGSEA fallback\n")
  scores <- base_ssgsea(expr, gene_sets, opts$min_size, opts$max_size)
  write.table(scores, opts$out, sep = "\t", quote = FALSE, col.names = NA)
} else {
  cat("[pathway_activity_ref] used GSVA::gsva(ssgseaParam(normalize=TRUE))\n")
}
