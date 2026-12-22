#!/usr/bin/env Rscript
# Independent base-R reference for omicsflow deep metabolomics outputs.
#
# Produces reference TSVs for:
#   * OLS linear model per metabolite (lm/t.test, BH p.adjust)
#   * PCA scores / variance (prcomp)
#   * pairwise Pearson / Spearman correlations (cor.test)
#   * hypergeometric pathway enrichment (phyper + p.adjust)
#   * optional decomposition: ropls::opls if installed, otherwise base-R SVD
#
# Usage:
#   Rscript metabolomics_deep_ref.R --processed processed_matrix.tsv \
#     --obs observations.tsv --group-col group --reference A --target B \
#     --out-prefix /tmp/ref [--pathways pathways.tsv] [--alpha 0.05] [--no-optional]

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL, required = FALSE) {
  i <- match(flag, args)
  if (is.na(i)) {
    if (required) stop(sprintf("missing required argument %s", flag), call. = FALSE)
    return(default)
  }
  if (i >= length(args)) stop(sprintf("missing value for %s", flag), call. = FALSE)
  args[[i + 1]]
}

has_flag <- function(flag) flag %in% args

processed_path <- get_arg("--processed", required = TRUE)
obs_path <- get_arg("--obs", required = TRUE)
group_col <- get_arg("--group-col", "group")
reference <- get_arg("--reference", required = TRUE)
target <- get_arg("--target", required = TRUE)
out_prefix <- get_arg("--out-prefix", required = TRUE)
pathways_path <- get_arg("--pathways", NULL)
alpha <- as.numeric(get_arg("--alpha", "0.05"))
no_optional <- has_flag("--no-optional")

# ---------------------------------------------------------------- read inputs
proc_df <- read.delim(processed_path, check.names = FALSE, stringsAsFactors = FALSE)
feature_ids <- as.character(proc_df[[1]])
mat_df <- proc_df[, -1, drop = FALSE]
rownames(mat_df) <- feature_ids
mat_df[] <- lapply(mat_df, function(x) as.numeric(x))
mat <- as.matrix(mat_df)

obs <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
sample_col <- if ("sample" %in% colnames(obs)) "sample" else colnames(obs)[1]
obs_samples <- as.character(obs[[sample_col]])
obs_group <- as.character(obs[[group_col]])
keep <- obs_group %in% c(reference, target) & obs_samples %in% colnames(mat)
pair_samples <- obs_samples[keep]
pair_group <- obs_group[keep]
if (length(pair_samples) < 4) stop("too few paired samples for reference", call. = FALSE)
if (!all(c(reference, target) %in% pair_group)) stop("reference/target missing in observations", call. = FALSE)

# ---------------------------------------------------------------- linear model
gpair <- factor(pair_group, levels = c(reference, target))
coef_name <- paste0("grp", target)
lin_rows <- lapply(feature_ids, function(fid) {
  y <- as.numeric(mat[fid, pair_samples])
  df <- data.frame(y = y, grp = gpair)
  fit <- lm(y ~ grp, data = df)
  cf <- summary(fit)$coefficients
  est <- if (coef_name %in% rownames(cf)) cf[coef_name, "Estimate"] else tryCatch(tail(coef(fit), 1), error = function(e) NA_real_)
  tval <- if (coef_name %in% rownames(cf)) cf[coef_name, "t value"] else NA_real_
  pval <- if (coef_name %in% rownames(cf)) cf[coef_name, "Pr(>|t|)"] else NA_real_
  tt_p <- tryCatch(
    t.test(y[gpair == target], y[gpair == reference], var.equal = TRUE)$p.value,
    error = function(e) NA_real_
  )
  data.frame(
    feature_id = fid,
    log2FC = as.numeric(est),
    pvalue = as.numeric(pval),
    t_statistic = as.numeric(tval),
    ttest_p = as.numeric(tt_p),
    stringsAsFactors = FALSE
  )
})
lin <- do.call(rbind, lin_rows)
lin$qvalue <- p.adjust(lin$pvalue, method = "BH")
lin$significant <- lin$qvalue < alpha
write.table(
  lin, file = paste0(out_prefix, "_linear.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# ---------------------------------------------------------------- PCA (prcomp)
X <- t(as.matrix(mat[feature_ids, pair_samples, drop = FALSE]))  # samples x features
sds <- apply(X, 2, sd)
keep_cols <- is.finite(sds) & sds > 0
if (sum(keep_cols) >= 1) {
  Xs <- scale(X[, keep_cols, drop = FALSE], center = TRUE, scale = sds[keep_cols])
  pc <- prcomp(Xs, center = FALSE, scale. = FALSE)
  k <- min(5, ncol(pc$x))
  scores <- as.data.frame(pc$x[, seq_len(k), drop = FALSE])
  names(scores) <- paste0("PC", seq_len(k))
  scores$sample <- pair_samples
  scores <- scores[, c("sample", paste0("PC", seq_len(k))), drop = FALSE]
  write.table(
    scores, file = paste0(out_prefix, "_pca_scores.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
  var_exp <- (pc$sdev^2) / sum(pc$sdev^2)
  var_df <- data.frame(
    component = paste0("PC", seq_along(var_exp)),
    variance_explained = var_exp * 100.0,
    cumulative = cumsum(var_exp) * 100.0,
    stringsAsFactors = FALSE
  )
  write.table(
    var_df, file = paste0(out_prefix, "_pca_variance.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}

# ---------------------------------------------------------------- correlations
pair_idx <- combn(length(feature_ids), 2)
cor_rows <- vector("list", ncol(pair_idx))
for (k in seq_len(ncol(pair_idx))) {
  i <- pair_idx[1, k]
  j <- pair_idx[2, k]
  x <- as.numeric(mat[feature_ids[i], pair_samples])
  y <- as.numeric(mat[feature_ids[j], pair_samples])
  pr <- tryCatch(suppressWarnings(cor.test(x, y, method = "pearson")), error = function(e) NULL)
  sr <- tryCatch(suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)), error = function(e) NULL)
  cor_rows[[k]] <- data.frame(
    feature_a = feature_ids[i],
    feature_b = feature_ids[j],
    pearson_r = if (is.null(pr)) NA_real_ else as.numeric(pr$estimate),
    pearson_p = if (is.null(pr)) NA_real_ else as.numeric(pr$p.value),
    spearman_rho = if (is.null(sr)) NA_real_ else as.numeric(sr$estimate),
    spearman_p = if (is.null(sr)) NA_real_ else as.numeric(sr$p.value),
    stringsAsFactors = FALSE
  )
}
cor_df <- do.call(rbind, cor_rows)
if (!is.null(cor_df)) {
  write.table(
    cor_df, file = paste0(out_prefix, "_correlations.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}

# ---------------------------------------------------------------- enrichment
if (!is.null(pathways_path) && file.exists(pathways_path)) {
  pw <- read.delim(pathways_path, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c("feature_id", "pathway_id", "pathway_name")
  if (all(need %in% colnames(pw))) {
    pw <- pw[!is.na(pw$feature_id) & !is.na(pw$pathway_id), , drop = FALSE]
    pw$feature_id <- as.character(pw$feature_id)
    pw$pathway_id <- as.character(pw$pathway_id)
    pw$pathway_name <- ifelse(is.na(pw$pathway_name), pw$pathway_id, as.character(pw$pathway_name))
    universe <- feature_ids
    sig <- lin$feature_id[lin$significant]
    N <- length(universe)
    n_sig <- length(unique(sig))
    key <- paste(pw$pathway_id, pw$pathway_name, sep = "\t")
    splits <- split(pw$feature_id, key)
    keys <- sort(names(splits))
    enr_rows <- lapply(keys, function(k) {
      fields <- strsplit(k, "\t", fixed = TRUE)[[1]]
      pid <- fields[1]
      pname <- if (length(fields) >= 2) fields[2] else fields[1]
      members <- intersect(unique(splits[[k]]), universe)
      M <- length(members)
      if (M == 0) return(NULL)
      kk <- length(intersect(members, sig))
      pval <- if (n_sig > 0) phyper(kk - 1, M, N - M, n_sig, lower.tail = FALSE) else 1.0
      data.frame(
        pathway_id = pid, pathway_name = pname,
        n_pathway_features = M, n_significant_in_pathway = kk,
        pvalue = as.numeric(pval), stringsAsFactors = FALSE
      )
    })
    enr <- do.call(rbind, enr_rows)
    if (!is.null(enr)) {
      enr$qvalue <- p.adjust(enr$pvalue, method = "BH")
      enr$significant <- enr$qvalue < alpha
      enr <- enr[order(enr$pathway_id), , drop = FALSE]
      write.table(
        enr, file = paste0(out_prefix, "_enrichment.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
      )
    }
  }
}

# ---------------------------------------------------------------- decomposition
# Try ropls OPLS-DA when available; otherwise fall back to base-R SVD.
decomp_done <- FALSE
if (!no_optional && requireNamespace("ropls", quietly = TRUE)) {
  decomp_done <- tryCatch({
    yfac <- factor(pair_group, levels = c(reference, target))
    n_cv <- min(5L, as.integer(min(table(yfac))))
    fit <- ropls::opls(
      Xs, yfac, predI = 1, orthoI = 1, crossvalI = n_cv,
      permI = 0, scaleC = "none", info.txtC = "none", fig.pdfC = "none", log10L = FALSE
    )
    sc <- as.data.frame(fit@scoreMN)
    if (ncol(sc) < 1) stop("ropls returned no scores")
    out <- data.frame(
      sample = pair_samples,
      method = "ropls_opls",
      predictive_score = as.numeric(sc[, 1]),
      orthogonal_score = if (ncol(sc) >= 2) as.numeric(sc[, 2]) else 0.0,
      stringsAsFactors = FALSE
    )
    write.table(
      out, file = paste0(out_prefix, "_decomposition_scores.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
    )
    r2x <- tryCatch(as.numeric(fit@modelDF["p1", "R2X"]), error = function(e) NA_real_)
    r2y <- tryCatch(as.numeric(fit@modelDF["p1", "R2Y"]), error = function(e) NA_real_)
    q2 <- tryCatch(as.numeric(fit@modelDF["p1", "Q2(cum)"]), error = function(e) NA_real_)
    write.table(
      data.frame(method = "ropls_opls", predI = 1L, orthoI = 1L, r2x = r2x, r2y = r2y, q2 = q2,
                 stringsAsFactors = FALSE),
      file = paste0(out_prefix, "_decomposition_summary.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
    )
    TRUE
  }, error = function(e) FALSE)
}
if (!decomp_done) {
  # Base-R SVD quantities (always available): singular values / scores on autoscaled pair matrix.
  if (exists("Xs")) {
    Xc <- scale(Xs, center = TRUE, scale = FALSE)
    sv <- svd(Xc)
    k2 <- min(2, length(sv$d))
    scores <- data.frame(sample = pair_samples, method = "base_svd", stringsAsFactors = FALSE)
    scores$svd_score1 <- sv$u[, 1] * sv$d[1]
    scores$svd_score2 <- if (k2 >= 2) sv$u[, 2] * sv$d[2] else 0.0
    write.table(
      scores, file = paste0(out_prefix, "_decomposition_scores.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
    )
    var_total <- sum(sv$d^2)
    v1 <- if (var_total > 0) sv$d[1]^2 / var_total else NA_real_
    write.table(
      data.frame(method = "base_svd", predI = NA_integer_, orthoI = 0L,
                 variance_explained_pc1 = v1, r2x = NA_real_, r2y = NA_real_, q2 = NA_real_,
                 stringsAsFactors = FALSE),
      file = paste0(out_prefix, "_decomposition_summary.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
    )
  }
}

cat("metabolomics_deep_ref done:", out_prefix, "\n")
