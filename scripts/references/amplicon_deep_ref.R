#!/usr/bin/env Rscript
# Independent R/vegan reference for the deep amplicon module.
# Computes alpha indices, five distance matrices and community statistics on a
# (already filtered) feature table so Python results can be checked with tolerances.
# Usage:
#   Rscript scripts/references/amplicon_deep_ref.R --table filtered.tsv \
#     --observations observations.tsv --out out_dir [--group group] [--seed 123] [--permutations 999]

suppressPackageStartupMessages(library(vegan))

parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    if (startsWith(argv[[i]], "--")) {
      out[[substring(argv[[i]], 3)]] <- argv[[i + 1]]
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  out
}

if (!requireNamespace("vegan", quietly = TRUE)) {
  cat("vegan package is not available\n", file = stderr())
  quit(status = 1)
}

a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a[["table"]]) || is.null(a[["observations"]]) || is.null(a[["out"]])) {
  cat("missing --table/--observations/--out\n", file = stderr())
  quit(status = 1)
}
out_dir <- a[["out"]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
seed <- if (!is.null(a[["seed"]])) as.integer(a[["seed"]]) else 123L
perm <- if (!is.null(a[["permutations"]])) as.integer(a[["permutations"]]) else 999L
group_col <- if (!is.null(a[["group"]])) a[["group"]] else "group"
options(digits = 12)

tab <- read.delim(a[["table"]], check.names = FALSE, stringsAsFactors = FALSE)
obs <- read.delim(a[["observations"]], check.names = FALSE, stringsAsFactors = FALSE)
feature_ids <- as.character(tab[[1]])
mat <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- feature_ids
samples <- as.character(obs[[1]])
if (!all(samples %in% colnames(mat))) {
  cat("observations samples missing from table\n", file = stderr())
  quit(status = 1)
}
mat <- mat[, samples, drop = FALSE]
X <- t(mat)  # samples x features (community data for vegan)

# --------------------------------------------------------------------------- alpha
p <- X / rowSums(X)
observed <- rowSums(X > 0)
shannon <- diversity(X, index = "shannon")
dominance <- rowSums(p^2)
simpson <- 1 - dominance
invsimpson <- ifelse(dominance > 0, 1 / dominance, 0)
est <- estimateR(X)
chao1 <- as.numeric(est["S.chao1", ])
ace_raw <- as.numeric(est["S.ACE", ])
ace <- ifelse(is.finite(ace_raw), ace_raw, as.numeric(observed))
fisher <- tryCatch(as.numeric(fisher.alpha(X)), error = function(e) rep(0, nrow(X)))
fisher[!is.finite(fisher)] <- 0
pielou <- ifelse(observed > 1, shannon / log(observed), 0)
goods <- 1 - rowSums(X == 1) / rowSums(X)
alpha_df <- data.frame(
  sample = samples,
  observed = as.numeric(observed),
  shannon = as.numeric(shannon),
  simpson = as.numeric(simpson),
  dominance = as.numeric(dominance),
  invsimpson = as.numeric(invsimpson),
  chao1 = chao1,
  ace = ace,
  fisher_alpha = fisher,
  pielou_e = as.numeric(pielou),
  goods_coverage = as.numeric(goods),
  stringsAsFactors = FALSE
)
write.table(alpha_df, file = file.path(out_dir, "alpha.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

# --------------------------------------------------------------------------- distances
bray <- as.matrix(vegdist(X, method = "bray"))
jaccard <- as.matrix(vegdist(X, method = "jaccard", binary = TRUE))
clr <- log(X + 0.5)
clr <- sweep(clr, 1, rowMeans(clr), "-")
aitchison <- as.matrix(dist(clr))
hell <- sqrt(X / rowSums(X))
hellinger <- as.matrix(dist(hell))
prop <- X / rowSums(X)
cs <- sqrt(colSums(X))
chi_mat <- sweep(prop, 2, cs, "/")
chi_square <- as.matrix(dist(chi_mat))
write_dist <- function(m, name) {
  df <- data.frame(sample = rownames(m), m, check.names = FALSE)
  colnames(df) <- c("sample", rownames(m))
  write.table(df, file = file.path(out_dir, paste0("distance_", name, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
write_dist(bray, "bray_curtis")
write_dist(jaccard, "jaccard")
write_dist(aitchison, "aitchison")
write_dist(hellinger, "hellinger")
write_dist(chi_square, "chi_square")

# --------------------------------------------------------------------------- stats
meta <- data.frame(sample = samples,
                   group = factor(as.character(obs[[group_col]])),
                   stringsAsFactors = FALSE)
dists <- list(bray_curtis = bray, jaccard = jaccard, aitchison = aitchison,
              hellinger = hellinger, chi_square = chi_square)
rows <- list()
for (metric in names(dists)) {
  d <- as.dist(dists[[metric]])
  dmat <- dists[[metric]]
  if (max(dmat) <= 0) {
    rows[[metric]] <- data.frame(
      distance = metric, permanova_f = 0, permanova_r2 = 0, permanova_p = 1,
      permdisp_f = 0, permdisp_p = 1, anosim_r = 0, anosim_p = 1,
      mrpp_delta = 0, mrpp_expected_delta = 0, mrpp_a = 0, mrpp_p = 1,
      stringsAsFactors = FALSE
    )
    next
  }
  set.seed(seed)
  capture.output({
    ad <- adonis2(dmat ~ group, data = meta, permutations = perm)
  })
  set.seed(seed + 1L)
  capture.output({
    bd <- betadisper(d, meta$group, type = "centroid", bias.adjust = FALSE)
    bp <- permutest(bd, permutations = perm)
  })
  set.seed(seed + 2L)
  capture.output({
    an <- anosim(d, meta$group, permutations = perm)
  })
  set.seed(seed + 3L)
  capture.output({
    mp <- mrpp(d, meta$group, permutations = perm)
  })
  rows[[metric]] <- data.frame(
    distance = metric,
    permanova_f = ad$F[1],
    permanova_r2 = ad$R2[1],
    permanova_p = ad$`Pr(>F)`[1],
    permdisp_f = bp$tab$F[1],
    permdisp_p = bp$tab$`Pr(>F)`[1],
    anosim_r = as.numeric(an$statistic),
    anosim_p = an$signif,
    mrpp_delta = as.numeric(mp$delta),
    mrpp_expected_delta = as.numeric(mp$E.delta),
    mrpp_a = as.numeric(mp$A),
    mrpp_p = as.numeric(if (!is.null(mp$signif)) mp$signif else mp$Pvalue),
    stringsAsFactors = FALSE
  )
}
stats_df <- do.call(rbind, rows)
write.table(stats_df, file = file.path(out_dir, "stats.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

# --------------------------------------------------------------------------- eigenvalues
pcoa_rows <- list()
for (metric in names(dists)) {
  cm <- cmdscale(as.dist(dists[[metric]]), k = min(5, nrow(dists[[metric]]) - 1), eig = TRUE)
  eig <- cm$eig
  pos <- eig[eig > 0]
  total <- sum(pos)
  pcoa_rows[[metric]] <- data.frame(
    distance = metric,
    axis = seq_along(eig),
    eigenvalue = eig,
    variance_ratio = ifelse(eig > 0 & total > 0, eig / total, 0),
    stringsAsFactors = FALSE
  )
}
pcoa_df <- do.call(rbind, pcoa_rows)
write.table(pcoa_df, file = file.path(out_dir, "pcoa_eigen.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")
