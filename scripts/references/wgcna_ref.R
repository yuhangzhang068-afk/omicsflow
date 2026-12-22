#!/usr/bin/env Rscript
# Independent R reference for the OmicsFlow WGCNA module (Epic V2-B, B5).
#
# This is intentionally a different code path from scripts/figures/rnaseq_wgcna.R:
#   * module eigengenes are recomputed with base R SVD (no WGCNA::moduleEigengenes)
#   * module-trait correlation/p values use stats::cor / stats::cor.test (no corPvalueStudent)
#   * hub ranking is checked with WGCNA::adjacency intramodular connectivity
#
# Usage:
#   Rscript scripts/references/wgcna_ref.R <vst.tsv> <traits.tsv> <module_assignments.tsv> \
#       <out.tsv> [power] [network_type] [cor_type]
#
# vst.tsv: gene x sample, first column gene_id
# traits.tsv: sample x trait, first column sample
# module_assignments.tsv: columns gene_id, module (as written by rnaseq_wgcna.R)
# out.tsv: module, trait, n_samples, cor, p_value, top_gene_id, top_gene_kME,
#          top_gene_kME_p, n_module_genes, adjacency_top_gene

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("usage: wgcna_ref.R <vst.tsv> <traits.tsv> <module_assignments.tsv> <out.tsv> [power] [network_type] [cor_type]")
}
vst_path <- args[[1]]
traits_path <- args[[2]]
assign_path <- args[[3]]
out_path <- args[[4]]
power <- if (length(args) >= 5) as.integer(args[[5]]) else 6L
network_type <- if (length(args) >= 6) as.character(args[[6]]) else "signed"
cor_type <- if (length(args) >= 7) as.character(args[[7]]) else "pearson"

vst <- read.delim(vst_path, check.names = FALSE, stringsAsFactors = FALSE)
mat <- as.matrix(vst[, -1, drop = FALSE])
storage.mode(mat) <- "numeric"
rownames(mat) <- as.character(vst[[1]])
datExpr <- t(mat)  # samples x genes

traits_df <- read.delim(traits_path, check.names = FALSE, stringsAsFactors = FALSE)
traits <- as.data.frame(lapply(traits_df[, -1, drop = FALSE], function(x) suppressWarnings(as.numeric(x))),
                        check.names = FALSE)
rownames(traits) <- as.character(traits_df[[1]])
common <- intersect(rownames(datExpr), rownames(traits))
datExpr <- datExpr[common, , drop = FALSE]
traits <- traits[common, , drop = FALSE]
keep <- vapply(traits, function(x) sum(is.finite(x)) >= 3 && sd(x[is.finite(x)]) > 0, logical(1))
traits <- traits[, keep, drop = FALSE]

assign <- read.delim(assign_path, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- intersect(c("gene_id", "gene", "feature_id"), names(assign))[1]
mod_col <- intersect(c("module", "module_color", "colors"), names(assign))[1]
if (is.na(gene_col) || is.na(mod_col)) stop("module assignment table needs gene_id and module columns")
assign[[gene_col]] <- as.character(assign[[gene_col]])
assign[[mod_col]] <- as.character(assign[[mod_col]])

modules <- setdiff(unique(assign[[mod_col]]), "grey")
modules <- modules[modules %in% unique(assign[[mod_col]])]

adjacency_ok <- requireNamespace("WGCNA", quietly = TRUE)
cor_fnc <- if (identical(cor_type, "bicor") && adjacency_ok) WGCNA::bicor else stats::cor
cor_opts <- if (identical(cor_type, "bicor")) list(maxPOutliers = 0.1, use = "p") else list(use = "p")

rows <- list()
for (m in modules) {
  genes <- assign[[gene_col]][assign[[mod_col]] == m]
  genes <- intersect(genes, colnames(datExpr))
  if (length(genes) == 0) next
  expr_m <- datExpr[, genes, drop = FALSE]  # samples x genes

  # Independent eigengene: base R SVD on genes x samples standardized per gene.
  scaled_expr <- scale(expr_m)  # samples x genes, each gene centered/scaled
  # svd expects features x samples; t(scaled_expr) is genes x samples
  sv <- svd(t(scaled_expr), nu = 0, nv = 1)
  me <- as.numeric(sv$v[, 1])
  # Align sign with average standardized expression (WGCNA "along average").
  aver <- rowMeans(scaled_expr, na.rm = TRUE)
  cor_ave <- suppressWarnings(stats::cor(aver, me, use = "pairwise.complete.obs"))
  if (is.finite(cor_ave) && cor_ave < 0) me <- -me

  # kME per gene via plain Pearson correlation with the independent eigengene.
  kme <- as.numeric(stats::cor(expr_m, me, use = "pairwise.complete.obs"))
  names(kme) <- genes
  top_gene <- names(which.max(kme))
  top_kme <- as.numeric(kme[top_gene])
  n_ok <- sum(is.finite(kme))
  top_p <- if (n_ok >= 3 && stats::sd(me) > 0) {
    unname(suppressWarnings(stats::cor.test(expr_m[, top_gene], me))$p.value)
  } else NA_real_

  adj_top <- NA_character_
  if (adjacency_ok && length(genes) >= 2) {
    adj <- tryCatch(
      WGCNA::adjacency(expr_m, power = power, type = network_type,
                       corFnc = cor_fnc, corOptions = cor_opts),
      error = function(e) NULL
    )
    if (!is.null(adj)) {
      diag(adj) <- 0
      k_in <- rowSums(adj, na.rm = TRUE)
      adj_top <- names(which.max(k_in))
    }
  }

  for (tr in colnames(traits)) {
    y <- traits[[tr]]
    ok <- is.finite(y) & is.finite(me)
    if (sum(ok) < 3 || stats::sd(y[ok]) == 0 || stats::sd(me[ok]) == 0) {
      r_val <- NA_real_
      p_val <- NA_real_
      n_val <- sum(ok)
    } else {
      ct <- suppressWarnings(stats::cor.test(me[ok], y[ok], method = "pearson"))
      r_val <- unname(ct$estimate)
      p_val <- unname(ct$p.value)
      n_val <- sum(ok)
    }
    rows[[length(rows) + 1]] <- data.frame(
      module = m, trait = tr, n_samples = n_val,
      cor = r_val, p_value = p_val,
      top_gene_id = top_gene, top_gene_kME = top_kme, top_gene_kME_p = top_p,
      n_module_genes = length(genes), adjacency_top_gene = adj_top,
      stringsAsFactors = FALSE
    )
  }
}
out <- do.call(rbind, rows)
if (is.null(out)) {
  out <- data.frame(module = character(0), trait = character(0), n_samples = integer(0),
                    cor = numeric(0), p_value = numeric(0), top_gene_id = character(0),
                    top_gene_kME = numeric(0), top_gene_kME_p = numeric(0),
                    n_module_genes = integer(0), adjacency_top_gene = character(0))
}
write.table(out, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("wgcna_ref: %d module-trait rows\n", nrow(out)))
