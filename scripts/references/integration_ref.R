#!/usr/bin/env Rscript
# Independent R reference for the OmicsFlow multi-view integration module.
#
# Recomputes, with base R SVD and stats::cancor (no Python/sklearn code path):
#   * per-view standardised PCA scores and variance explained
#   * block-scaled joint SVD (equal total variance per view, 1/sqrt(p_view) scaling)
#     joint sample scores and variance explained
#   * canonical correlations between per-view PCA scores (stats::cancor)
#
# Usage:
#   Rscript scripts/references/integration_ref.R \
#     --views views.tsv --features features.tsv --out-prefix /path/prefix
#
# views.tsv: columns view, path
#   path points to a TSV matrix with first column sample and remaining feature columns
#   (sample x feature orientation).
# features.tsv: columns view, feature_id
#   selected feature order for each view (must be columns of the corresponding matrix).
#
# Outputs (written next to out-prefix):
#   <prefix>_pca_variance.tsv   view, component, singular_value, variance_explained_pct
#   <prefix>_pca_scores.tsv     view, sample, PC1..PC3
#   <prefix>_joint_variance.tsv factor, singular_value, variance_explained_pct, cumulative_pct
#   <prefix>_joint_scores.tsv   sample, joint_factor1..joint_factorK
#   <prefix>_cca.tsv            view_pair, component, canonical_correlation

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
  out <- list(views = NULL, features = NULL, out_prefix = NULL, ncomp = 3L)
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("unexpected argument: ", key)
    if (i + 1L > length(argv)) stop("missing value for ", key)
    value <- argv[[i + 1L]]
    field <- gsub("-", "_", sub("^--", "", key))
    if (field == "ncomp") value <- as.integer(value)
    out[[field]] <- value
    i <- i + 2L
  }
  if (is.null(out$views) || is.null(out$features) || is.null(out$out_prefix)) {
    stop("usage: integration_ref.R --views views.tsv --features features.tsv --out-prefix PREFIX")
  }
  out
}

opts <- parse_args(args)
views_df <- read.delim(opts$views, check.names = FALSE, stringsAsFactors = FALSE)
feat_df <- read.delim(opts$features, check.names = FALSE, stringsAsFactors = FALSE)
views_df$view <- as.character(views_df$view)
views_df$path <- as.character(views_df$path)
feat_df$view <- as.character(feat_df$view)
feat_df$feature_id <- as.character(feat_df$feature_id)

pca_one <- function(mat, ncomp) {
  sv <- svd(mat, nu = min(nrow(mat), ncol(mat)), nv = min(nrow(mat), ncol(mat)))
  k <- min(ncomp, length(sv$d), nrow(mat), ncol(mat))
  U <- sv$u[, seq_len(k), drop = FALSE]
  V <- sv$v[, seq_len(k), drop = FALSE]
  d <- sv$d[seq_len(k)]
  for (c in seq_len(k)) {
    idx <- which.max(abs(V[, c]))
    if (V[idx, c] < 0) {
      V[, c] <- -V[, c]
      U[, c] <- -U[, c]
    }
  }
  total <- sum(sv$d^2)
  var_pct <- if (total > 0) d^2 / total * 100 else rep(0, k)
  scores <- sweep(U, 2, d, "*")
  list(scores = scores, variance = var_pct, singular = d, loadings = V)
}

view_names <- views_df$view
Z_list <- list()
pca_list <- list()
pca_var_rows <- list()
pca_score_rows <- list()
samples_ref <- NULL
for (i in seq_len(nrow(views_df))) {
  v <- views_df$view[i]
  mat_df <- read.delim(views_df$path[i], check.names = FALSE, stringsAsFactors = FALSE)
  sample_ids <- as.character(mat_df[[1]])
  mat <- as.matrix(mat_df[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- sample_ids
  if (is.null(samples_ref)) samples_ref <- sample_ids
  mat <- mat[samples_ref, , drop = FALSE]
  feats <- feat_df$feature_id[feat_df$view == v]
  feats <- feats[feats %in% colnames(mat)]
  if (length(feats) < 1L) next
  X <- mat[, feats, drop = FALSE]
  X[!is.finite(X)] <- 0
  mu <- colMeans(X)
  sdv <- apply(X, 2, stats::sd)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  Z <- scale(X, center = mu, scale = sdv)
  Z_list[[v]] <- Z
  pca <- pca_one(Z, opts$ncomp)
  pca_list[[v]] <- pca
  for (c in seq_along(pca$variance)) {
    pca_var_rows[[length(pca_var_rows) + 1L]] <- data.frame(
      view = v, component = c, singular_value = pca$singular[c],
      variance_explained_pct = pca$variance[c], stringsAsFactors = FALSE
    )
  }
  for (s in seq_along(samples_ref)) {
    row <- data.frame(view = v, sample = samples_ref[s], stringsAsFactors = FALSE)
    for (c in seq_len(opts$ncomp)) {
      row[[paste0("PC", c)]] <- if (c <= ncol(pca$scores)) pca$scores[s, c] else NA_real_
    }
    pca_score_rows[[length(pca_score_rows) + 1L]] <- row
  }
}
used_views <- names(Z_list)

# joint block-scaled SVD: each view weighted by 1/sqrt(n_features)
blocks <- list()
for (v in used_views) {
  Z <- Z_list[[v]]
  blocks[[v]] <- Z / sqrt(ncol(Z))
}
joint_mat <- do.call(cbind, blocks)
joint <- pca_one(joint_mat, opts$ncomp)
cum <- cumsum(joint$variance)
joint_var_df <- data.frame(
  factor = seq_along(joint$variance),
  singular_value = joint$singular,
  variance_explained_pct = joint$variance,
  cumulative_pct = cum
)
joint_score_df <- data.frame(sample = samples_ref, stringsAsFactors = FALSE)
for (c in seq_len(ncol(joint$scores))) {
  joint_score_df[[paste0("joint_factor", c)]] <- joint$scores[, c]
}

# canonical correlations between per-view PCA scores
cca_rows <- list()
if (length(used_views) >= 2L) {
  for (i in seq_len(length(used_views) - 1L)) {
    for (j in (i + 1L):length(used_views)) {
      va <- used_views[i]
      vb <- used_views[j]
      sa <- pca_list[[va]]$scores
      sb <- pca_list[[vb]]$scores
      ka <- min(2L, ncol(sa))
      kb <- min(2L, ncol(sb))
      if (ka < 1L || kb < 1L) next
      cc <- tryCatch(stats::cancor(sa[, seq_len(ka), drop = FALSE],
                                   sb[, seq_len(kb), drop = FALSE]), error = function(e) NULL)
      if (is.null(cc)) next
      corrs <- as.numeric(cc$cor)
      corrs[!is.finite(corrs)] <- NA_real_
      for (component in seq_along(corrs)) {
        cca_rows[[length(cca_rows) + 1L]] <- data.frame(
          view_pair = paste0(va, "|", vb), component = component,
          canonical_correlation = max(-1, min(1, corrs[component])),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

write.table(if (length(pca_var_rows)) do.call(rbind, pca_var_rows) else
  data.frame(view = character(0), component = integer(0), singular_value = numeric(0),
             variance_explained_pct = numeric(0)),
  paste0(opts$out_prefix, "_pca_variance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(if (length(pca_score_rows)) do.call(rbind, pca_score_rows) else
  data.frame(view = character(0), sample = character(0)),
  paste0(opts$out_prefix, "_pca_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(joint_var_df, paste0(opts$out_prefix, "_joint_variance.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA")
write.table(joint_score_df, paste0(opts$out_prefix, "_joint_scores.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA")
write.table(if (length(cca_rows)) do.call(rbind, cca_rows) else
  data.frame(view_pair = character(0), component = integer(0), canonical_correlation = numeric(0)),
  paste0(opts$out_prefix, "_cca.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("integration_ref: views=%s joint_factors=%d\n",
            paste(used_views, collapse = ","), length(joint$variance)))
