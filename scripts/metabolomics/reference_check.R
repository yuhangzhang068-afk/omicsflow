#!/usr/bin/env Rscript
# 代谢组公开工具对照：limma/base R lm（线性模型）、impute::impute.knn（KNN 插补）、R 手算 PQN 因子。
# 由 scripts/benchmark_metabolomics.py 调用；只做本机独立调用，不并入 OmicsFlow 代码。
parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    if (startsWith(argv[[i]], "--")) { out[[substring(argv[[i]], 3)]] <- argv[[i + 1]]; i <- i + 2 } else i <- i + 1
  }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
mode <- a[["mode"]]
if (mode == "lm") {
  x <- as.matrix(read.delim(a[["x"]], check.names = FALSE))
  y <- as.matrix(read.delim(a[["y"]], check.names = FALSE))
  res <- t(apply(y, 2, function(yy) {
    fit <- lm(yy ~ x - 1)
    cf <- summary(fit)$coefficients
    c(cf["xgroup", "Estimate"], cf["xgroup", "Pr(>|t|)"])
  }))
  write.table(data.frame(feature_id = colnames(y), log2FC = res[, 1], pvalue = res[, 2]),
              file = a[["out"]], sep = "\t", row.names = FALSE, quote = FALSE)
} else if (mode == "knn") {
  suppressPackageStartupMessages(library(impute))
  m <- as.matrix(read.delim(a[["matrix"]], check.names = FALSE, row.names = 1))
  imp <- impute.knn(m, k = 5, rowmax = 1, colmax = 1, rng.seed = 123)$data
  out <- data.frame(feature_id = rownames(imp), imp, check.names = FALSE)
  write.table(out, file = a[["out"]], sep = "\t", row.names = FALSE, quote = FALSE)
} else if (mode == "pqn") {
  m <- as.matrix(read.delim(a[["matrix"]], check.names = FALSE, row.names = 1))
  qc <- readLines(a[["qc"]])
  ref_cols <- if (length(qc) >= 3) qc else colnames(m)
  ref <- apply(m[, ref_cols, drop = FALSE], 1, median)
  keep <- ref > 0
  fac <- sapply(colnames(m), function(s) median(m[keep, s] / ref[keep]))
  write.table(data.frame(sample = names(fac), pqn_factor = as.numeric(fac)),
              file = a[["out"]], sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  stop(paste("unknown mode", mode))
}
