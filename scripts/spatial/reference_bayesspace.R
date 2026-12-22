#!/usr/bin/env Rscript
# Independent R reference for OmicsFlow spatial validation.
# Reads the QC-filtered Matrix Market export prepared by prepare_reference_inputs.py,
# runs BayesSpace::spatialPreprocess + spatialCluster (GPL-3, invoked as an external
# process; no BayesSpace code is copied into the MIT core), and computes an independent
# Moran's I implementation using row-standardised 6-nearest-neighbour spatial weights.
suppressPackageStartupMessages({
  library(Matrix); library(SingleCellExperiment); library(SpatialExperiment); library(BayesSpace)
  library(mclust); library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: reference_bayesspace.R <input_dir> <out_dir> [q] [nrep] [burn.in] [thin] [seed]")
in_dir <- args[1]; out_dir <- args[2]
q <- if (length(args) >= 3) as.integer(args[3]) else 7L
nrep <- if (length(args) >= 4) as.integer(args[4]) else 5000L
burn_in <- if (length(args) >= 5) as.integer(args[5]) else 500L
thin <- if (length(args) >= 6) as.integer(args[6]) else 100L
seed <- if (length(args) >= 7) as.integer(args[7]) else 123L
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)

t0 <- proc.time()[["elapsed"]]
counts <- readMM(file.path(in_dir, "counts_genes_by_spots.mtx"))
barcodes <- readLines(file.path(in_dir, "barcodes.tsv"))
genes <- readLines(file.path(in_dir, "genes.tsv"))
rownames(counts) <- genes; colnames(counts) <- barcodes
counts <- as(counts, "CsparseMatrix")
coords <- read.delim(file.path(in_dir, "coords.tsv"), stringsAsFactors = FALSE)
labels <- read.delim(file.path(in_dir, "labels.tsv"), stringsAsFactors = FALSE)
stopifnot(identical(coords$spot, barcodes), identical(labels$spot, barcodes))
sce <- SpatialExperiment(assays = list(counts = counts),
                        spatialCoords = as.matrix(coords[, c("x", "y")]))
colData(sce)$label <- labels$label
colData(sce)$array_row <- coords$array_row
colData(sce)$array_col <- coords$array_col
sce <- spatialPreprocess(sce, platform = "Visium", skip.PCA = FALSE,
                         n.PCs = 15, n.HVGs = 2000, log.normalize = TRUE)
t_pre <- proc.time()[["elapsed"]]
sce <- spatialCluster(sce, q = q, platform = "Visium", d = 15,
                      init.method = "mclust", model = "t", gamma = 2,
                      nrep = nrep, burn.in = burn_in, thin = thin)
t_clu <- proc.time()[["elapsed"]]
dom <- as.integer(colData(sce)$spatial.cluster)
domains <- data.frame(spot = barcodes, domain = dom, label = labels$label)
write.table(domains, file.path(out_dir, "bayesspace_domains.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

labeled <- domains$label != "None" & !is.na(domains$label)
ari <- mclust::adjustedRandIndex(domains$label[labeled], dom[labeled])
# ---------- independent Moran's I (row-standardised 6-NN weights) ----------
xy <- as.matrix(coords[, c("x", "y")])
n <- nrow(xy)
D <- as.matrix(dist(xy))
W <- matrix(0, n, n)
for (i in seq_len(n)) {
  ord <- order(D[i, ])[2:7]          # 6 nearest neighbours excluding self
  W[i, ord] <- 1
}
rs <- rowSums(W); rs[rs == 0] <- 1
W <- W / rs                           # row-standardised; S0 = n
S0 <- n
S1 <- 0.5 * sum((W + t(W))^2)
S2 <- sum((rowSums(W) + colSums(W))^2)
X <- readMM(file.path(in_dir, "lognorm_hvg_spots_by_genes.mtx"))
hvg <- readLines(file.path(in_dir, "hvg_genes.tsv"))
X <- as.matrix(X)
moran_i <- numeric(ncol(X)); pvals <- numeric(ncol(X))
for (j in seq_len(ncol(X))) {
  x <- X[, j]; z <- x - mean(x); denom <- sum(z * z)
  if (denom <= 0) { moran_i[j] <- 0; pvals[j] <- 1; next }
  I <- (n / S0) * as.numeric(crossprod(z, W %*% z)) / denom
  EI <- -1 / (n - 1)
  VI <- (n^2 * S1 - n * S2 + 3 * S0^2) / ((n^2 - 1) * S0^2) - EI^2
  zscore <- (I - EI) / sqrt(max(VI, 1e-12))
  moran_i[j] <- I
  pvals[j] <- 2 * pnorm(-abs(zscore))
}
padj <- p.adjust(pvals, method = "BH")
svg <- data.frame(gene = hvg, moran_i = moran_i, pvalue = pvals, padj = padj)
svg <- svg[order(-svg$moran_i), ]
write.table(svg, file.path(out_dir, "svg_moran_r.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
metrics <- list(
  engine = "BayesSpace (R) + independent row-standardised 6-NN Moran's I",
  bayesspace_version = as.character(packageVersion("BayesSpace")),
  sve_version = as.character(packageVersion("SpatialExperiment")),
  q = q, nrep = nrep, burn_in = burn_in, thin = thin, seed = seed,
  n_spots = n, n_genes = nrow(counts), n_hvg = length(hvg),
  ari_vs_labels = ari,
  nmi_vs_labels = { tab <- table(domains$label[labeled], dom[labeled]); p <- prop.table(tab); pr <- rowSums(p); pc <- colSums(p); sum(p[p>0]*log(p[p>0]/(outer(pr,pc)[p>0]))) / sqrt(sum(pr[pr>0]*log(pr[pr>0]))*sum(pc[pc>0]*log(pc[pc>0]))) },
  preprocess_seconds = round(t_pre - t0, 2),
  cluster_seconds = round(t_clu - t_pre, 2),
  total_seconds = round(proc.time()[["elapsed"]] - t0, 2)
)
write_json(metrics, file.path(out_dir, "reference_metrics.json"), auto_unbox = TRUE, pretty = TRUE)
cat(toJSON(metrics, auto_unbox = TRUE), "\n")
