#!/usr/bin/env Rscript
# Independent R reference for the clinical/phenotype association module.
#
# Recomputes the same associations with base R / recommended packages:
#   * binary grouping : wilcox.test(target vs reference, exact=FALSE, correct=FALSE)
#   * continuous      : cor.test(..., method="spearman", exact=FALSE)
#   * survival        : survival::coxph(Surv(time, event) ~ expression)
#
# Usage:
#   Rscript scripts/references/clinical_ref.R \
#     --expr expression.tsv --meta meta.tsv --out outdir \
#     [--group-col treatment --ref Control --target Treated] \
#     [--continuous age] [--time OS_time --event OS_event] \
#     [--genes genes.txt] [--cox-genes genes.txt]
#
# Input expression TSV: first column = gene id/symbol, remaining columns = samples.
# Input meta TSV: sample-level table with a "sample" column (or first column = sample).
# Optional --genes file: one gene id per line to restrict wilcox/spearman/cox.
# Optional --cox-genes file: one gene id per line to restrict cox only.
# Outputs: wilcox.tsv, spearman.tsv, cox.tsv inside --out.

suppressWarnings(suppressMessages({
  args <- commandArgs(trailingOnly = TRUE)
}))

parse_args <- function(argv) {
  out <- list(expr = NULL, meta = NULL, out = NULL, group_col = NULL, ref = NULL,
              target = NULL, continuous = NULL, time = NULL, event = NULL,
              genes = NULL, cox_genes = NULL)
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("unexpected argument: ", key)
    if (i + 1L > length(argv)) stop("missing value for ", key)
    field <- gsub("-", "_", sub("^--", "", key))
    out[[field]] <- argv[[i + 1L]]
    i <- i + 2L
  }
  if (is.null(out$expr) || is.null(out$meta) || is.null(out$out)) {
    stop("usage: clinical_ref.R --expr FILE --meta FILE --out DIR [options]")
  }
  out
}

opts <- parse_args(args)
dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)

expr_df <- read.delim(opts$expr, row.names = 1, check.names = FALSE,
                      stringsAsFactors = FALSE)
expr <- as.matrix(expr_df)
storage.mode(expr) <- "double"
if (any(!is.finite(expr))) {
  warning("non-finite expression values replaced by 0")
  expr[!is.finite(expr)] <- 0
}
if (is.null(rownames(expr)) || anyDuplicated(rownames(expr))) {
  stop("expression rows must have unique gene ids")
}

meta <- read.delim(opts$meta, check.names = FALSE, stringsAsFactors = FALSE)
sample_col <- if ("sample" %in% colnames(meta)) "sample" else colnames(meta)[1]
meta[[sample_col]] <- as.character(meta[[sample_col]])
rownames(meta) <- meta[[sample_col]]
samples <- colnames(expr)
missing_samples <- setdiff(samples, rownames(meta))
if (length(missing_samples)) stop("meta is missing samples: ", paste(missing_samples, collapse = ", "))

read_gene_list <- function(path) {
  if (is.null(path)) return(NULL)
  lines <- trimws(readLines(path, warn = FALSE))
  unique(lines[nzchar(lines)])
}

genes_all <- read_gene_list(opts$genes)
genes <- rownames(expr)
if (!is.null(genes_all)) genes <- intersect(genes, genes_all)
genes <- genes[genes %in% rownames(expr)]

# ----------------------------------------------------------------- binary group
if (!is.null(opts$group_col) && !is.null(opts$ref) && !is.null(opts$target)) {
  if (!(opts$group_col %in% colnames(meta))) stop("group column not found: ", opts$group_col)
  g <- as.character(meta[samples, opts$group_col])
  idx_ref <- which(g == opts$ref)
  idx_target <- which(g == opts$target)
  rows <- list()
  for (gene in genes) {
    x_ref <- expr[gene, samples[idx_ref]]
    x_target <- expr[gene, samples[idx_target]]
    res <- tryCatch(
      suppressWarnings(wilcox.test(x_target, x_ref, exact = FALSE, correct = FALSE)),
      error = function(e) NULL
    )
    if (is.null(res)) {
      p_val <- NA_real_
      w_stat <- NA_real_
    } else {
      p_val <- as.numeric(res$p.value)
      w_stat <- as.numeric(res$statistic)
    }
    rows[[length(rows) + 1L]] <- data.frame(
      gene = gene,
      mean_ref = mean(x_ref),
      mean_target = mean(x_target),
      delta_mean = mean(x_target) - mean(x_ref),
      W = w_stat,
      p_value = p_val,
      stringsAsFactors = FALSE
    )
  }
  wilcox_df <- if (length(rows)) do.call(rbind, rows) else data.frame(
    gene = character(0), mean_ref = numeric(0), mean_target = numeric(0),
    delta_mean = numeric(0), W = numeric(0), p_value = numeric(0)
  )
  write.table(wilcox_df, file.path(opts$out, "wilcox.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("[clinical_ref] wilcox.test: %d genes (%s vs %s)\n",
              nrow(wilcox_df), opts$target, opts$ref))
}

# ----------------------------------------------------------------- continuous
if (!is.null(opts$continuous)) {
  if (!(opts$continuous %in% colnames(meta))) stop("continuous column not found: ", opts$continuous)
  pheno <- suppressWarnings(as.numeric(meta[samples, opts$continuous]))
  valid <- which(is.finite(pheno))
  rows <- list()
  for (gene in genes) {
    x <- expr[gene, samples[valid]]
    y <- pheno[valid]
    res <- tryCatch(
      suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)),
      error = function(e) NULL
    )
    if (is.null(res)) {
      rho <- NA_real_
      p_val <- NA_real_
      t_stat <- NA_real_
    } else {
      rho <- as.numeric(res$estimate)
      p_val <- as.numeric(res$p.value)
      t_stat <- if (is.finite(rho) && abs(rho) < 1) rho * sqrt((length(valid) - 2) / (1 - rho^2)) else NA_real_
    }
    rows[[length(rows) + 1L]] <- data.frame(
      gene = gene, rho = rho, t_stat = t_stat, p_value = p_val,
      n_samples = length(valid), stringsAsFactors = FALSE
    )
  }
  spear_df <- if (length(rows)) do.call(rbind, rows) else data.frame(
    gene = character(0), rho = numeric(0), t_stat = numeric(0),
    p_value = numeric(0), n_samples = integer(0)
  )
  write.table(spear_df, file.path(opts$out, "spearman.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("[clinical_ref] cor.test spearman: %d genes (%s, n=%d)\n",
              nrow(spear_df), opts$continuous, length(valid)))
}

# ----------------------------------------------------------------- survival
parse_event <- function(values) {
  vapply(as.character(values), function(v) {
    t <- trimws(tolower(v))
    if (t %in% c("1", "true", "yes", "y", "dead", "deceased", "death", "event",
                 "recurrence", "relapsed", "progressed", "progress", "positive")) return(1)
    if (t %in% c("0", "false", "no", "n", "alive", "living", "censored", "censor",
                 "negative", "none")) return(0)
    num <- suppressWarnings(as.numeric(t))
    if (!is.na(num)) {
      if (num == 1) return(1)
      if (num == 0) return(0)
    }
    NA_real_
  }, numeric(1))
}

if (!is.null(opts$time) && !is.null(opts$event)) {
  suppressPackageStartupMessages(library(survival))
  if (!(opts$time %in% colnames(meta))) stop("time column not found: ", opts$time)
  if (!(opts$event %in% colnames(meta))) stop("event column not found: ", opts$event)
  times <- suppressWarnings(as.numeric(meta[samples, opts$time]))
  ev <- parse_event(meta[samples, opts$event])
  valid <- which(is.finite(times) & is.finite(ev) & times >= 0)
  cox_genes <- read_gene_list(opts$cox_genes)
  genes_cox <- genes
  if (!is.null(cox_genes)) genes_cox <- intersect(genes_cox, cox_genes)
  rows <- list()
  for (gene in genes_cox) {
    x <- expr[gene, samples[valid]]
    if (sd(x) <= 0) next
    fit <- tryCatch(
      suppressWarnings(coxph(Surv(times[valid], ev[valid]) ~ x)),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    sm <- tryCatch(summary(fit), error = function(e) NULL)
    if (is.null(sm)) next
    coef_val <- as.numeric(sm$coefficients[1, "coef"])
    hr_val <- as.numeric(sm$coefficients[1, "exp(coef)"])
    se_val <- as.numeric(sm$coefficients[1, "se(coef)"])
    z_val <- as.numeric(sm$coefficients[1, "z"])
    p_val <- as.numeric(sm$coefficients[1, "Pr(>|z|)"])
    rows[[length(rows) + 1L]] <- data.frame(
      gene = gene, coef = coef_val, hr = hr_val, se = se_val, z = z_val,
      p_value = p_val, n_samples = length(valid),
      n_events = sum(ev[valid] == 1), stringsAsFactors = FALSE
    )
  }
  cox_df <- if (length(rows)) do.call(rbind, rows) else data.frame(
    gene = character(0), coef = numeric(0), hr = numeric(0), se = numeric(0),
    z = numeric(0), p_value = numeric(0), n_samples = integer(0), n_events = numeric(0)
  )
  write.table(cox_df, file.path(opts$out, "cox.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("[clinical_ref] coxph: %d genes (%s/%s, n=%d, events=%d)\n",
              nrow(cox_df), opts$time, opts$event, length(valid),
              sum(ev[valid] == 1, na.rm = TRUE)))
}
