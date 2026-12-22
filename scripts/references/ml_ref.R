#!/usr/bin/env Rscript
# Independent R reference for the OmicsFlow machine-learning biomarker module.
#
# This is intentionally an independent code path (glmnet / randomForest / pROC) used to
# cross-check fixed folds and fixed feature sets produced by omicsflow/rnaseq_ml.py:
#   * glmnet::glmnet(family="binomial") for L2 and elastic-net logistic regression
#   * randomForest::randomForest for random-forest OOF probabilities and Gini importance
#   * pROC::auc for AUC on the averaged out-of-fold probabilities
#
# Usage:
#   Rscript scripts/references/ml_ref.R \
#     --expr expr.tsv --labels labels.tsv --folds folds.tsv \
#     --fold-features fold_features.tsv --full-features full_features.txt \
#     --out-prefix /path/prefix [--seed 123] [--alpha 1.0] [--l1-ratio 0.5] [--ntree 100]
#
# expr.tsv: gene x sample, first column gene_id
# labels.tsv: columns sample, y (0/1; 1 = positive class)
# folds.tsv: columns sample, repeat, fold (fold = test fold of that sample in that repeat)
# fold_features.tsv: columns repeat, fold, rank, gene_id (outer-fold selected features)
# full_features.txt: one gene_id per line (fixed feature list for full-data coefficients)
#
# Outputs (written next to out-prefix):
#   <prefix>_oof.tsv        model, sample, prob (averaged across repeats)
#   <prefix>_metrics.tsv    model, auc, n_samples
#   <prefix>_coef.tsv       model, gene_id, coefficient
#   <prefix>_importance.tsv gene_id, rf_gini, rf_accuracy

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
  out <- list(expr = NULL, labels = NULL, folds = NULL, fold_features = NULL,
              full_features = NULL, out_prefix = NULL, seed = 123L,
              alpha = 1.0, alpha_R = 0.5, ntree = 100L)
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("unexpected argument: ", key)
    if (i + 1L > length(argv)) stop("missing value for ", key)
    value <- argv[[i + 1L]]
    field <- gsub("-", "_", sub("^--", "", key))
    if (field %in% c("seed", "ntree")) value <- as.integer(value)
    if (field %in% c("alpha", "alpha_R")) value <- as.numeric(value)
    out[[field]] <- value
    i <- i + 2L
  }
  if (is.null(out$expr) || is.null(out$labels) || is.null(out$folds) ||
      is.null(out$fold_features) || is.null(out$full_features) || is.null(out$out_prefix)) {
    stop("usage: ml_ref.R --expr FILE --labels FILE --folds FILE --fold-features FILE ",
         "--full-features FILE --out-prefix PREFIX [--seed N] [--alpha 1.0] [--l1-ratio 0.5]")
  }
  out
}

opts <- parse_args(args)
if (!requireNamespace("glmnet", quietly = TRUE)) stop("glmnet package is required")
if (!requireNamespace("randomForest", quietly = TRUE)) stop("randomForest package is required")
if (!requireNamespace("pROC", quietly = TRUE)) stop("pROC package is required")

expr_df <- read.delim(opts$expr, check.names = FALSE, stringsAsFactors = FALSE)
genes <- as.character(expr_df[[1]])
mat <- as.matrix(expr_df[, -1, drop = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- genes

labels_df <- read.delim(opts$labels, check.names = FALSE, stringsAsFactors = FALSE)
lab_sample <- as.character(labels_df[[1]])
lab_y <- as.numeric(labels_df[[2]])
names(lab_y) <- lab_sample
samples <- intersect(colnames(mat), lab_sample)
mat <- mat[, samples, drop = FALSE]
y_all <- lab_y[samples]

folds_df <- read.delim(opts$folds, check.names = FALSE, stringsAsFactors = FALSE)
fold_feat_df <- read.delim(opts$fold_features, check.names = FALSE, stringsAsFactors = FALSE)
full_features <- trimws(readLines(opts$full_features, warn = FALSE))
full_features <- unique(full_features[nzchar(full_features)])
full_features <- intersect(full_features, rownames(mat))

glm_predict <- function(Xtr, ytr, Xte, alpha_R, lambda) {
  fit <- tryCatch(
    glmnet::glmnet(Xtr, ytr, family = "binomial", alpha = alpha_R, lambda = lambda,
                   standardize = FALSE, intercept = TRUE),
    error = function(e) NULL
  )
  if (is.null(fit)) return(rep(0.5, nrow(Xte)))
  p <- as.numeric(predict(fit, newx = Xte, s = lambda, type = "response"))
  p[!is.finite(p)] <- 0.5
  p
}

set.seed(opts$seed)
rf_predict <- function(Xtr, ytr, Xte) {
  yfac <- factor(ytr, levels = c(0, 1))
  fit <- randomForest::randomForest(
    x = as.data.frame(Xtr), y = yfac, ntree = opts$ntree, nodesize = 2L,
    mtry = max(1L, floor(sqrt(ncol(Xtr))))
  )
  prob <- predict(fit, newdata = as.data.frame(Xte), type = "prob")
  if (!"1" %in% colnames(prob)) return(rep(0.5, nrow(Xte)))
  as.numeric(prob[, "1"])
}

folds_df$sample <- as.character(folds_df$sample)
fold_feat_df$gene_id <- as.character(fold_feat_df$gene_id)
repeats <- sort(unique(as.integer(folds_df[[2]])))
pred_rows <- list()
for (rep_i in repeats) {
  rep_df <- folds_df[as.integer(folds_df[[2]]) == rep_i, , drop = FALSE]
  fold_col <- folds_df[[3]]
  for (f in sort(unique(as.integer(rep_df[[3]])))) {
    test_samples <- rep_df$sample[as.integer(rep_df[[3]]) == f]
    train_samples <- setdiff(samples, test_samples)
    if (length(test_samples) == 0L || length(train_samples) < 2L) next
    sub_feat <- fold_feat_df[as.integer(fold_feat_df[[1]]) == rep_i &
                               as.integer(fold_feat_df[[2]]) == f, , drop = FALSE]
    if (nrow(sub_feat) == 0L) next
    sub_feat <- sub_feat[order(as.numeric(sub_feat[[3]]), sub_feat$gene_id), , drop = FALSE]
    feats <- unique(intersect(sub_feat$gene_id, rownames(mat)))
    if (length(feats) < 1L) next
    Xtr_raw <- t(mat[feats, train_samples, drop = FALSE])
    Xte_raw <- t(mat[feats, test_samples, drop = FALSE])
    mu <- colMeans(Xtr_raw)
    sdv <- apply(Xtr_raw, 2, stats::sd)
    sdv[!is.finite(sdv) | sdv == 0] <- 1
    Xtr <- scale(Xtr_raw, center = mu, scale = sdv)
    Xte <- scale(Xte_raw, center = mu, scale = sdv)
    ytr <- as.numeric(y_all[train_samples])
    if (length(unique(ytr[is.finite(ytr)])) < 2L) next
    lambda <- opts$alpha / max(1L, length(train_samples))
    p_l2 <- glm_predict(Xtr, ytr, Xte, 0.0, lambda)
    p_en <- glm_predict(Xtr, ytr, Xte, opts$alpha_R, lambda)
    p_rf <- rf_predict(Xtr, ytr, Xte)
    for (j in seq_along(test_samples)) {
      pred_rows[[length(pred_rows) + 1L]] <- data.frame(
        model = c("logistic_l2", "logistic_enet", "random_forest"),
        sample = rep(test_samples[j], 3),
        prob = c(p_l2[j], p_en[j], p_rf[j]),
        stringsAsFactors = FALSE
      )
    }
  }
}
pred_long <- if (length(pred_rows)) do.call(rbind, pred_rows) else
  data.frame(model = character(0), sample = character(0), prob = numeric(0))

model_levels <- c("logistic_l2", "logistic_enet", "random_forest")
oof_rows <- list()
metric_rows <- list()
for (m in model_levels) {
  sub <- pred_long[pred_long$model == m, , drop = FALSE]
  if (nrow(sub) == 0L) next
  agg <- aggregate(prob ~ sample, data = sub, FUN = mean)
  agg$model <- m
  agg <- agg[, c("model", "sample", "prob")]
  oof_rows[[length(oof_rows) + 1L]] <- agg
  merged <- merge(agg, data.frame(sample = samples, y = y_all, stringsAsFactors = FALSE),
                  by = "sample")
  merged <- merged[order(merged$sample), , drop = FALSE]
  auc_val <- NA_real_
  if (length(unique(merged$y[is.finite(merged$y)])) == 2L) {
    auc_val <- tryCatch(
      as.numeric(pROC::auc(pROC::roc(merged$y, merged$prob, levels = c(0, 1),
                                     direction = "<", quiet = TRUE))),
      error = function(e) NA_real_
    )
  }
  metric_rows[[length(metric_rows) + 1L]] <- data.frame(
    model = m, auc = auc_val, n_samples = nrow(merged), stringsAsFactors = FALSE
  )
}
oof <- if (length(oof_rows)) do.call(rbind, oof_rows) else
  data.frame(model = character(0), sample = character(0), prob = numeric(0))
metrics <- if (length(metric_rows)) do.call(rbind, metric_rows) else
  data.frame(model = character(0), auc = numeric(0), n_samples = integer(0))
write.table(oof, paste0(opts$out_prefix, "_oof.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
write.table(metrics, paste0(opts$out_prefix, "_metrics.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")

# ---- full-data coefficients (glmnet) and random-forest importance (fixed feature list)
coef_rows <- list()
imp_rows <- list()
if (length(full_features) >= 2L) {
  Xfull_raw <- t(mat[full_features, samples, drop = FALSE])
  mu <- colMeans(Xfull_raw)
  sdv <- apply(Xfull_raw, 2, stats::sd)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  Xfull <- scale(Xfull_raw, center = mu, scale = sdv)
  lambda <- opts$alpha / max(1L, length(samples))
  for (spec in list(list(name = "logistic_l2", alpha_R = 0.0),
                    list(name = "logistic_enet", alpha_R = opts$alpha_R))) {
    fit <- tryCatch(
      glmnet::glmnet(Xfull, y_all, family = "binomial", alpha = spec$alpha_R,
                     lambda = lambda, standardize = FALSE, intercept = TRUE),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      coefs <- rep(0, length(full_features))
    } else {
      coefs <- as.numeric(stats::coef(fit, s = lambda))[-1]
    }
    coef_rows[[length(coef_rows) + 1L]] <- data.frame(
      model = spec$name, gene_id = full_features, coefficient = coefs,
      stringsAsFactors = FALSE
    )
  }
  set.seed(opts$seed)
  rf_fit <- tryCatch(
    randomForest::randomForest(
      x = as.data.frame(Xfull), y = factor(y_all, levels = c(0, 1)),
      ntree = opts$ntree, nodesize = 2L,
      mtry = max(1L, floor(sqrt(ncol(Xfull)))), importance = TRUE
    ),
    error = function(e) NULL
  )
  if (!is.null(rf_fit)) {
    imp <- randomForest::importance(rf_fit, type = 2)
    acc <- randomForest::importance(rf_fit, type = 1)
    imp_rows[[length(imp_rows) + 1L]] <- data.frame(
      gene_id = full_features,
      rf_gini = as.numeric(imp[full_features, 1]),
      rf_accuracy = if (ncol(acc) >= 1L) as.numeric(acc[full_features, 1]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
coef_df <- if (length(coef_rows)) do.call(rbind, coef_rows) else
  data.frame(model = character(0), gene_id = character(0), coefficient = numeric(0))
imp_df <- if (length(imp_rows)) do.call(rbind, imp_rows) else
  data.frame(gene_id = character(0), rf_gini = numeric(0), rf_accuracy = numeric(0))
write.table(coef_df, paste0(opts$out_prefix, "_coef.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
write.table(imp_df, paste0(opts$out_prefix, "_importance.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
cat(sprintf("ml_ref: models=%s oof_rows=%d\n", paste(model_levels, collapse = ","), nrow(oof)))
