#!/usr/bin/env Rscript
# Independent base-R reference implementation of marker-panel ssGSEA scoring.
#
# Mirrors the deterministic weighted-ECDF ssGSEA definition used by
# omicsflow/rnaseq_immune.py without calling any Python code or GSVA:
#   * rank each sample's genes with average ties and scale to 10000 * rank / N
#   * order genes by descending scaled rank (stable order on ties)
#   * hit weight = |scaled rank|^tau for panel genes, 0 otherwise
#   * ES = sum(cumsum(hit_weight)/sum(hit_weight) - cumsum(miss)/n_miss)
# No global rescaling (GSVA normalize = FALSE equivalent).
#
# Usage:
#   Rscript scripts/references/immune_ref.R \
#     --expr expression.tsv --gmt panels.gmt --out scores.tsv [--tau 0.25]
#
# Input expression TSV: first column = gene symbol, remaining columns = samples.
# Input GMT: term <tab> description <tab> gene1 <tab> gene2 ...
# Output TSV: first column = sample, remaining columns = panel scores.

suppressWarnings(suppressMessages({
  args <- commandArgs(trailingOnly = TRUE)
}))

parse_args <- function(argv) {
  out <- list(expr = NULL, gmt = NULL, out = NULL, tau = 0.25)
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("unexpected argument: ", key)
    if (i + 1L > length(argv)) stop("missing value for ", key)
    value <- argv[[i + 1L]]
    field <- gsub("-", "_", sub("^--", "", key))
    if (field == "tau") value <- as.numeric(value)
    out[[field]] <- value
    i <- i + 2L
  }
  if (is.null(out$expr) || is.null(out$gmt) || is.null(out$out)) {
    stop("usage: immune_ref.R --expr FILE --gmt FILE --out FILE [--tau 0.25]")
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
if (is.null(rownames(expr)) || anyDuplicated(rownames(expr))) {
  stop("expression rows must have unique gene symbols")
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

n_genes <- nrow(expr)
n_samples <- ncol(expr)
terms <- names(gene_sets)
out <- matrix(NA_real_, nrow = n_samples, ncol = length(terms),
              dimnames = list(colnames(expr), terms))

ranks <- apply(expr, 2, function(x) {
  r <- rank(x, ties.method = "average", na.last = "keep")
  10000 * r / n_genes
})
if (!is.matrix(ranks)) {
  ranks <- matrix(ranks, nrow = n_genes, ncol = n_samples,
                  dimnames = list(rownames(expr), colnames(expr)))
}
rownames(ranks) <- rownames(expr)
colnames(ranks) <- colnames(expr)

for (s in seq_len(n_samples)) {
  values <- ranks[, s]
  ord <- order(values, decreasing = TRUE, method = "radix")
  sorted_genes <- rownames(expr)[ord]
  sorted_values <- values[ord]
  for (term in terms) {
    genes <- intersect(gene_sets[[term]], rownames(expr))
    if (!length(genes)) next
    is_hit <- sorted_genes %in% genes
    if (!any(is_hit)) next
    hit_weights <- ifelse(is_hit, abs(sorted_values)^opts$tau, 0)
    if (sum(hit_weights) <= 0) hit_weights <- as.numeric(is_hit)
    p_hit <- cumsum(hit_weights) / sum(hit_weights)
    p_miss <- cumsum(ifelse(is_hit, 0, 1)) / max(sum(!is_hit), 1)
    out[s, term] <- sum(p_hit - p_miss)
  }
}

write.table(out, opts$out, sep = "\t", quote = FALSE, col.names = NA, row.names = TRUE, na = "NA")
cat(sprintf("[immune_ref] base R ssGSEA: %d samples x %d panels (tau=%s)\n",
            n_samples, length(terms), format(opts$tau)))
