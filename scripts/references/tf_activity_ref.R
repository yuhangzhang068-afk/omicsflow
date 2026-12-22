#!/usr/bin/env Rscript
# Independent reference implementation of TF activity with decoupleR::run_ulm.
#
# Loads decoupleR from the optional repo-local .cache/Rlib (never installed into the
# global R library by OmicsFlow).  If decoupleR is unavailable, the script falls back
# to the base-R equivalent of decoupleR's univariate linear model (Pearson correlation
# t-statistic of the zero-padded mor vector against each sample's expression vector).
#
# Usage:
#   Rscript scripts/references/tf_activity_ref.R \
#     --expr expression.tsv --network network.tsv --out scores.tsv [--minsize 5]
#
# Input expression TSV: first column = gene symbol, remaining columns = samples.
# Input network TSV: columns source, target, mor (extra columns ignored).
# Output TSV: first column = sample, remaining columns = TF activity scores.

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
  out <- list(expr = NULL, network = NULL, out = NULL, minsize = 5L,
              force_base = FALSE)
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
    if (field %in% c("minsize")) value <- as.integer(value)
    out[[field]] <- value
    i <- i + 2L
  }
  if (is.null(out$expr) || is.null(out$network) || is.null(out$out)) {
    stop("usage: tf_activity_ref.R --expr FILE --network FILE --out FILE [--minsize N]")
  }
  out
}

opts <- parse_args(args)
expr_df <- read.delim(opts$expr, row.names = 1, check.names = FALSE,
                      stringsAsFactors = FALSE)
expr <- as.matrix(expr_df)
storage.mode(expr) <- "double"
if (any(!is.finite(expr))) {
  warning("non-finite expression values replaced by 0")
  expr[!is.finite(expr)] <- 0
}

network <- read.delim(opts$network, check.names = FALSE, stringsAsFactors = FALSE)
needed <- c("source", "target", "mor")
missing_cols <- setdiff(needed, colnames(network))
if (length(missing_cols)) stop("network missing columns: ", paste(missing_cols, collapse = ", "))
network <- network[, needed, drop = FALSE]
network$source <- as.character(network$source)
network$target <- as.character(network$target)
network$mor <- as.numeric(network$mor)
network <- network[is.finite(network$mor) & nzchar(network$source) & nzchar(network$target), , drop = FALSE]
network <- network[!duplicated(network[, c("source", "target")]), , drop = FALSE]
network <- network[order(network$source, network$target, method = "radix"), , drop = FALSE]

base_ulm <- function(mat, net, minsize) {
  shared <- intersect(rownames(mat), net$target)
  net <- net[net$target %in% shared, , drop = FALSE]
  counts <- table(net$source)
  keep <- names(counts)[counts >= minsize]
  net <- net[net$source %in% keep, , drop = FALSE]
  if (!nrow(net)) stop("network empty after intersecting and minsize filtering")
  sources <- sort(unique(net$source))
  samples <- colnames(mat)
  out <- matrix(NA_real_, nrow = length(samples), ncol = length(sources),
                dimnames = list(samples, sources))
  genes <- rownames(mat)
  n_genes <- length(genes)
  df <- n_genes - 2L
  for (s in samples) {
    x <- mat[, s]
    x_center <- x - mean(x)
    x_norm <- sqrt(sum(x_center^2))
    for (tf in sources) {
      rows <- net[net$source == tf, , drop = FALSE]
      m <- numeric(n_genes)
      m[match(rows$target, genes)] <- rows$mor
      mc <- m - mean(m)
      denom <- sqrt(sum(mc^2)) * x_norm
      r <- if (denom > 0) sum(mc * x_center) / denom else 0
      r <- max(min(r, 1 - 1e-15), -1 + 1e-15)
      out[s, tf] <- r * sqrt(df / ((1 - r) * (1 + r)))
    }
  }
  out
}

use_decoupler <- FALSE
if (!opts$force_base) {
  use_decoupler <- requireNamespace("decoupleR", quietly = TRUE)
  if (use_decoupler) {
    ok <- tryCatch({
      suppressPackageStartupMessages(library(decoupleR))
      res <- decoupleR::run_ulm(mat = expr, network = network, minsize = opts$minsize)
      res <- as.data.frame(res)
      sources <- sort(unique(as.character(res$source)))
      conditions <- colnames(expr)
      scores <- matrix(NA_real_, nrow = length(conditions), ncol = length(sources),
                       dimnames = list(conditions, sources))
      for (i in seq_len(nrow(res))) {
        condition <- as.character(res$condition[[i]])
        source <- as.character(res$source[[i]])
        if (condition %in% conditions && source %in% sources) {
          scores[condition, source] <- as.numeric(res$score[[i]])
        }
      }
      write.table(scores, opts$out, sep = "\t", quote = FALSE, col.names = NA)
      TRUE
    }, error = function(e) {
      warning("decoupleR reference failed, falling back to base R: ", conditionMessage(e))
      FALSE
    })
    if (ok) use_decoupler <- TRUE
  }
}
if (!use_decoupler) {
  cat("[tf_activity_ref] using base R ULM formula fallback\n")
  scores <- base_ulm(expr, network, opts$minsize)
  write.table(scores, opts$out, sep = "\t", quote = FALSE, col.names = NA)
} else {
  cat("[tf_activity_ref] used decoupleR::run_ulm\n")
}
