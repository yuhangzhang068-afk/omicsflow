#!/usr/bin/env Rscript
# 参考实现对照：vegan::adonis2（PERMANOVA）与 vegan::betadisper（PERMDISP）。
# 由 scripts/benchmark_amplicon_vegan.py 调用；只做本机独立工具，不并入 OmicsFlow 代码。
# 用法：Rscript vegan_reference.R --dist d.tsv --obs obs.tsv --out out.tsv [--seed 123] [--permutations 999]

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

a <- parse_args(commandArgs(trailingOnly = TRUE))
d <- as.matrix(read.delim(a[["dist"]], header = FALSE))
meta <- read.delim(a[["obs"]], header = TRUE, stringsAsFactors = FALSE)
meta$group <- factor(meta$group)
seed <- if (!is.null(a[["seed"]])) as.integer(a[["seed"]]) else 123L
perm <- if (!is.null(a[["permutations"]])) as.integer(a[["permutations"]]) else 999L

set.seed(seed)
ad <- adonis2(d ~ group, data = meta, permutations = perm)
set.seed(seed + 1L)
bd <- betadisper(as.dist(d), meta$group, type = "centroid", bias.adjust = FALSE)
bp <- permutest(bd, permutations = perm)

out <- data.frame(
  adonis_f = ad$F[1],
  adonis_r2 = ad$R2[1],
  adonis_p = ad$`Pr(>F)`[1],
  betadisper_f = bp$tab$F[1],
  betadisper_p = bp$tab$`Pr(>F)`[1],
  stringsAsFactors = FALSE
)
write.table(out, file = a[["out"]], sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")