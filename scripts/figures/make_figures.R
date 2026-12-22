#!/usr/bin/env Rscript
# OmicsFlow 标准图件生成（16S 扩增子、代谢组）
# 用法：Rscript scripts/figures/make_figures.R <amplicon|metabolomics> <run_dir> <out_dir>
#   <run_dir> 含 inputs/（table.tsv, observations.tsv）与 work/<modality>/ 下的分析结果表
# 产物：<out_dir>/*.png（300 dpi）、*.pdf、figures_manifest.json
# 图内文字用英文（与期刊与商业报告惯例一致），中文说明写在 manifest 的 caption_zh 与 how_to_read_zh。

suppressPackageStartupMessages({
  library(ggplot2); library(ggpubr); library(ggrepel); library(pheatmap)
  library(vegan); library(jsonlite); library(dplyr); library(tidyr)
})

# 读取 omicsflow_plate 主题（与 Python 侧同一份 JSON 配置）。
.this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.source_dir <- dirname(normalizePath(.this))
source(file.path(.source_dir, "..", "theme", "omicsflow_plate.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("用法: make_figures.R <amplicon|metabolomics> <run_dir> <out_dir>")
modality <- args[1]; run_dir <- args[2]; out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------- 统一样式（全部来自 omicsflow_plate 主题配置） ----------
PAL <- plate_palette()
BASE <- plate_type_scale()$base
theme_omics <- function() plate_ggplot_theme(BASE)
group_colors <- function(groups) { g <- sort(unique(as.character(groups))); setNames(PAL[seq_along(g)], g) }

manifest <- list()
save_fig <- function(plot, id, title, caption_zh, how_zh, n, test, w = 7, h = 5) {
  png_f <- file.path(out_dir, paste0(id, ".png")); pdf_f <- file.path(out_dir, paste0(id, ".pdf"))
  if (inherits(plot, "pheatmap")) {
    png(png_f, width = w, height = h, units = "in", res = 300); grid::grid.newpage(); grid::grid.draw(plot$gtable); dev.off()
    pdf(pdf_f, width = w, height = h); grid::grid.newpage(); grid::grid.draw(plot$gtable); dev.off()
  } else {
    ggsave(png_f, plot, width = w, height = h, dpi = 300, bg = "white")
    ggsave(pdf_f, plot, width = w, height = h, device = "pdf", bg = "white")
  }
  manifest[[length(manifest) + 1]] <<- list(id = id, file_png = basename(png_f), file_pdf = basename(pdf_f),
    title = title, caption_zh = caption_zh, how_to_read_zh = how_zh, n = n, test = test)
  cat(sprintf("[figure] %s\n", id))
}
finish <- function() {
  write_json(manifest, file.path(out_dir, "figures_manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("[done] %d figures -> %s\n", length(manifest), out_dir))
}
read_tsv_base <- function(p) read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)

# ---------- 公共：读取输入 ----------
obs <- read_tsv_base(file.path(run_dir, "inputs", "observations.tsv"))
if ("sample_type" %in% names(obs)) obs <- obs[obs$sample_type == "sample", , drop = FALSE]
tab <- read_tsv_base(file.path(run_dir, "inputs", "table.tsv"))
feat <- tab[[1]]; mat <- as.matrix(tab[, -1, drop = FALSE]); rownames(mat) <- feat
common <- intersect(obs$sample, colnames(mat)); obs <- obs[match(common, obs$sample), , drop = FALSE]; mat <- mat[, common, drop = FALSE]
grp <- factor(obs$group); gcol <- group_colors(grp); N <- length(common)
ngroups <- nlevels(grp)
stat_name <- if (ngroups == 2) "Wilcoxon rank-sum" else "Kruskal-Wallis"

# ====================================================================
# 16S 扩增子
# ====================================================================
if (modality == "amplicon") {
  wd <- file.path(run_dir, "work", "amplicon")
  rel <- sweep(mat, 2, colSums(mat), "/"); rel[is.na(rel)] <- 0

  # --- A1 物种组成堆叠柱状图（按组均值 + 每个样本）---
  top_n <- 10; ord <- order(rowMeans(rel), decreasing = TRUE); top <- rownames(rel)[ord[seq_len(min(top_n, nrow(rel)))]]
  collapse <- function(r) { o <- rbind(r[top, , drop = FALSE], Other = colSums(r[setdiff(rownames(r), top), , drop = FALSE])); o }
  cr <- collapse(rel); lv <- c(top, "Other")
  long <- as.data.frame(t(cr)) |> mutate(sample = rownames(t(cr)), group = grp[match(rownames(t(cr)), obs$sample)]) |>
    pivot_longer(all_of(lv), names_to = "taxon", values_to = "abund") |> mutate(taxon = factor(taxon, levels = rev(lv)))
  tax_cols <- rep(PAL, length.out = length(lv))
  tax_pal <- setNames(rev(tax_cols), rev(lv))
  gm <- long |> group_by(group, taxon) |> summarise(abund = mean(abund), .groups = "drop")
  p1 <- ggplot(gm, aes(group, abund * 100, fill = taxon)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = tax_pal, name = "Taxon") + labs(x = NULL, y = "Mean relative abundance (%)", title = "Taxonomic composition by group",
      subtitle = sprintf("Top %d taxa plus Other; n = %d samples", length(top), N)) + theme_omics() + scale_y_continuous(expand = c(0, 0))
  save_fig(p1, "A1_composition_by_group", "物种组成（按组平均）", sprintf("各组相对丰度前 %d 的类群及其他（共 %d 个样本）。", length(top), N),
           "每根柱代表一个组，不同颜色是不同类群，高度为该类群在组内的平均相对丰度；比较各组柱子的颜色分布即可看出组成差异。", N, "descriptive", 6.2, 5)
  sample_order <- obs$sample[order(obs$group)]
  long$sample <- factor(long$sample, levels = sample_order)
  p1b <- ggplot(long, aes(sample, abund * 100, fill = taxon)) + geom_col(width = 1) + facet_grid(~group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = tax_pal, name = "Taxon") + labs(x = "Samples", y = "Relative abundance (%)", title = "Taxonomic composition per sample") +
    theme_omics() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing = unit(0.15, "cm")) + scale_y_continuous(expand = c(0, 0))
  save_fig(p1b, "A2_composition_per_sample", "物种组成（逐样本）", "每个样本的相对丰度堆叠图，按分组排列。", "每根细柱是一个样本，可观察组内是否一致、是否存在组成特殊的个体。", N, "descriptive", 9, 4.5)

  # --- A3 聚类热图：丰度前 30 ---
  k <- min(30, nrow(rel)); topk <- rownames(rel)[order(rowMeans(rel), decreasing = TRUE)[seq_len(k)]]
  hm <- log10(rel[topk, , drop = FALSE] * 100 + 0.01); ann <- data.frame(Group = grp, row.names = obs$sample)
  ph <- pheatmap(hm, scale = "row", annotation_col = ann, annotation_colors = list(Group = gcol), show_colnames = FALSE, fontsize_row = 8,
                 color = plate_diverging_ramp(100), border_color = NA, clustering_method = "ward.D2",
                 main = sprintf("Top %d taxa (row z-score of log10 abundance)", k), silent = TRUE)
  save_fig(ph, "A3_top_taxa_heatmap", sprintf("丰度前 %d 类群聚类热图", k), "行为类群、列为样本，颜色为行标准化后的对数丰度，顶部为分组。",
           "红色表示该类群在该样本中相对更高，蓝色相对更低；行与列均按相似性聚类，若同一组的样本聚在一起，说明组间存在整体差异。", N, "ward.D2 clustering", 8, 6.5)

  # --- A4 α 多样性箱线图 ---
  alpha <- read_tsv_base(file.path(wd, "alpha_diversity.tsv")); alpha$group <- grp[match(alpha$sample, obs$sample)]
  al <- alpha |> pivot_longer(c(observed, shannon, simpson), names_to = "metric", values_to = "value") |>
    mutate(metric = factor(metric, levels = c("observed", "shannon", "simpson"), labels = c("Observed features", "Shannon index", "Simpson index")))
  cmp <- if (ngroups == 2) list(levels(grp)) else NULL
  p4 <- ggplot(al, aes(group, value, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55, linewidth = 0.4) +
    geom_jitter(width = 0.13, size = 0.9, alpha = 0.5, colour = plate_color("muted")) + facet_wrap(~metric, scales = "free_y") +
    scale_fill_manual(values = gcol, guide = "none") + labs(x = NULL, y = NULL, title = "Alpha diversity", subtitle = sprintf("%s test; n = %d samples", stat_name, N)) + theme_omics() +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    stat_compare_means(method = if (ngroups == 2) "wilcox.test" else "kruskal.test", label = "p.format", label.x.npc = "center", label.y.npc = "top", vjust = 0.6, size = 3.4)
  save_fig(p4, "A5_alpha_diversity", "α 多样性", sprintf("Observed、Shannon、Simpson 三个指标的组间比较（%s 检验）。", stat_name),
           "箱线为四分位范围，中线为中位数，点为单个样本；图上数字为组间检验的 p 值（未做多重校正，仅作描述）。Observed 反映丰富度，Shannon 与 Simpson 同时反映均匀度。", N, stat_name, 8.5, 4.2)

  # --- A5 β 多样性 PCoA（三种距离，带 95% 椭圆与 PERMANOVA 标注）---
  perm <- read_tsv_base(file.path(wd, "permanova.tsv"))
  clr <- function(m) { x <- m + 0.5; lx <- log(x); sweep(lx, 2, colMeans(lx), "-") }
  dists <- list(bray_curtis = vegdist(t(rel), "bray"), jaccard = vegdist(t(mat > 0) * 1, "jaccard", binary = TRUE),
                aitchison = dist(t(clr(mat))))
  pc_df <- do.call(rbind, lapply(names(dists), function(nm) {
    ord <- cmdscale(dists[[nm]], k = 2, eig = TRUE); ve <- ord$eig[1:2] / sum(abs(ord$eig)) * 100
    row <- perm[perm$distance == nm, ]; ann <- if (nrow(row)) sprintf("PERMANOVA F=%.2f, R2=%.3f, p=%s", row$permanova_pseudo_f, row$permanova_r2, format(row$permanova_p, digits = 3)) else ""
    data.frame(distance = sprintf("%s (PC1 %.1f%%, PC2 %.1f%%)\n%s", c(bray_curtis = "Bray-Curtis", jaccard = "Jaccard", aitchison = "Aitchison")[nm], ve[1], ve[2], ann),
               annot = ann, PC1 = ord$points[, 1], PC2 = ord$points[, 2], group = grp[match(rownames(ord$points), obs$sample)])
  }))
  ann_df <- unique(pc_df[, c("distance", "annot")])
  p5 <- ggplot(pc_df, aes(PC1, PC2, colour = group)) + geom_point(size = 1.8, alpha = 0.75) + stat_ellipse(level = 0.95, linewidth = 0.6, type = "t") +
    facet_wrap(~distance, scales = "free") + scale_colour_manual(values = gcol, name = "Group") +
    labs(title = "Beta diversity (PCoA)", subtitle = "Ellipses: 95% confidence region per group") + theme_omics() + theme(panel.border = element_rect(fill = NA, colour = plate_color("muted")), axis.line = element_blank(), strip.text = element_text(size = BASE - 1.5, face = "bold"))
  save_fig(p5, "A6_beta_pcoa", "β 多样性 PCoA（三种距离）", "Bray-Curtis、Jaccard、Aitchison 距离下的主坐标分析，椭圆为各组 95% 置信区域，图上标注 PERMANOVA 的 F、R² 与 p。",
           "每个点是一个样本，点越靠近组成越相似。两组的椭圆分得越开、PERMANOVA 的 R² 越大，说明组间群落差异越明显；R² 表示分组解释的变异比例。", N, "PERMANOVA (999 perm.)", 10.5, 4.6)

  # --- A6 差异丰度共识矩阵 ---
  da <- read_tsv_base(file.path(wd, "differential_consensus.tsv"))
  meths <- c("ancombc", "maaslin2", "linda", "aldex2"); lab <- c(ancombc = "ANCOM-BC", maaslin2 = "MaAsLin2", linda = "LinDA", aldex2 = "ALDEx2")
  da$best_q <- apply(da[, paste0(meths, "_q")], 1, function(x) suppressWarnings(min(as.numeric(x), na.rm = TRUE)))
  da <- da[is.finite(da$best_q), ]; da <- da[order(-da$n_methods_significant, da$best_q), ][seq_len(min(25, nrow(da))), ]
  dl <- do.call(rbind, lapply(meths, function(m) data.frame(feature = da$feature_id, method = lab[m], effect = as.numeric(da[[paste0(m, "_effect")]]), q = as.numeric(da[[paste0(m, "_q")]]))))
  dl$feature <- factor(dl$feature, levels = rev(da$feature_id)); dl$dir <- ifelse(is.na(dl$effect), NA, ifelse(dl$effect > 0, "Higher in group 2", "Higher in group 1"))
  dl$sig <- !is.na(dl$q) & dl$q < 0.10
  p6 <- ggplot(dl, aes(method, feature)) + geom_point(aes(size = pmin(-log10(q), 6), colour = dir, shape = sig), na.rm = TRUE) +
    scale_colour_manual(values = c("Higher in group 1" = plate_color("down"), "Higher in group 2" = plate_color("up")), na.value = plate_color("neutral"), name = "Direction") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "q < 0.10") + scale_size_continuous(range = c(1.5, 6), name = "-log10(q)") +
    labs(x = NULL, y = NULL, title = "Differential abundance across four methods", subtitle = "Top 25 taxa ordered by number of significant methods") + theme_omics() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  save_fig(p6, "A7_differential_abundance_consensus", "差异丰度（四种方法共识）", "ANCOM-BC、MaAsLin2、LinDA、ALDEx2 四种方法对前 25 个类群的结果；颜色为方向，大小为 -log10(q)，实心点表示 q<0.10。",
           "同一行里多种方法都是实心点且颜色一致，说明该类群的差异结论在不同方法下稳健；若方法之间方向不一致或只有个别方法显著，应谨慎解释。", N, "ANCOM-BC / MaAsLin2 / LinDA / ALDEx2 (BH)", 7, 7.5)
  finish()
}

# ====================================================================
# 代谢组
# ====================================================================
if (modality == "metabolomics") {
  suppressPackageStartupMessages(library(mixOmics))
  wd <- file.path(run_dir, "work", "metabolomics")
  pm <- read_tsv_base(file.path(wd, "processed_matrix.tsv")); pf <- pm[[1]]; X <- t(as.matrix(pm[, -1, drop = FALSE])); colnames(X) <- pf
  X <- X[intersect(obs$sample, rownames(X)), , drop = FALSE]; o2 <- obs[match(rownames(X), obs$sample), ]; g <- factor(o2$group); N <- nrow(X)
  gc2 <- group_colors(g); ngr <- nlevels(g)
  diffs <- read_tsv_base(file.path(wd, "differential_linear.tsv"))

  # --- M1 PCA ---
  pca <- prcomp(X, scale. = TRUE); ve <- pca$sdev^2 / sum(pca$sdev^2) * 100
  d1 <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], group = g)
  p1 <- ggplot(d1, aes(PC1, PC2, colour = group)) + geom_point(size = 2.4) + stat_ellipse(level = 0.95, linewidth = 0.6, type = "t") +
    scale_colour_manual(values = gc2, name = "Group") + labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = "PCA score plot",
      subtitle = sprintf("n = %d samples, %d metabolites; ellipse = 95%% region", N, ncol(X))) + theme_omics()
  save_fig(p1, "M1_pca_scores", "PCA 得分图", sprintf("基于 %d 个代谢物、%d 个样本的主成分分析，椭圆为各组 95%% 区域。", ncol(X), N),
           "每个点是一个样本；两组沿主成分分开越明显，说明整体代谢谱差异越大。PCA 不使用分组信息，是无监督的整体概览。", N, "PCA", 6, 5)

  # --- M2 PLS-DA 得分图 + 置换检验 ---
  ncomp <- 2; pls <- plsda(X, g, ncomp = ncomp, scale = TRUE)
  sc <- data.frame(C1 = pls$variates$X[, 1], C2 = pls$variates$X[, 2], group = g); evx <- pls$prop_expl_var$X * 100
  cvacc <- function(Y) { set.seed(1); folds <- sample(rep(1:5, length.out = N)); pr <- character(N)
    for (f in 1:5) { tr <- folds != f; m <- try(plsda(X[tr, , drop = FALSE], Y[tr], ncomp = ncomp, scale = TRUE), silent = TRUE)
      if (inherits(m, "try-error")) { pr[!tr] <- NA; next }; pr[!tr] <- as.character(predict(m, X[!tr, , drop = FALSE])$class$max.dist[, ncomp]) }
    mean(pr == as.character(Y), na.rm = TRUE) }
  obs_acc <- cvacc(g); set.seed(42); perm_acc <- replicate(100, cvacc(sample(g))); perm_p <- (sum(perm_acc >= obs_acc) + 1) / (length(perm_acc) + 1)
  p2 <- ggplot(sc, aes(C1, C2, colour = group)) + geom_point(size = 2.4) + stat_ellipse(level = 0.95, linewidth = 0.6, type = "norm") +
    scale_colour_manual(values = gc2, name = "Group") + labs(x = sprintf("Component 1 (%.1f%%)", evx[1]), y = sprintf("Component 2 (%.1f%%)", evx[2]), title = "PLS-DA score plot",
      subtitle = sprintf("5-fold CV accuracy = %.2f; permutation p = %.3f (100 permutations)", obs_acc, perm_p)) + theme_omics()
  save_fig(p2, "M2_plsda_scores", "PLS-DA 得分图", sprintf("两个成分的 PLS-DA 得分图；5 折交叉验证准确率 %.2f，置换检验（100 次）p=%.3f。", obs_acc, perm_p),
           "PLS-DA 使用分组信息寻找最能区分组别的方向，容易过拟合，所以必须看交叉验证与置换检验：准确率明显高于置换分布且 p 小，才说明分组可分不是偶然。", N, "PLS-DA, 5-fold CV, permutation", 6, 5)
  pdf_perm <- data.frame(acc = perm_acc)
  p2b <- ggplot(pdf_perm, aes(acc)) + geom_histogram(bins = 20, fill = plate_color("neutral"), colour = "white") + geom_vline(xintercept = obs_acc, colour = plate_color("up"), linewidth = 1) +
    labs(x = "Cross-validated accuracy", y = "Permutations", title = "PLS-DA permutation test", subtitle = sprintf("Observed = %.2f (red line); p = %.3f", obs_acc, perm_p)) + theme_omics()
  save_fig(p2b, "M3_plsda_permutation", "PLS-DA 置换检验", "把分组标签随机打乱 100 次后的交叉验证准确率分布，红线为真实分组的准确率。",
           "灰色柱是「标签随机」时能达到的准确率；红线远在右侧说明真实分组的可分性不是随机造成的。", N, "permutation (n=100)", 5.5, 4)

  # --- M4 VIP ---
  vip_v <- sort(mixOmics::vip(pls)[, ncomp], decreasing = TRUE)[1:min(20, ncol(X))]
  vd <- data.frame(feature = names(vip_v), VIP = as.numeric(vip_v)); vd$log2FC <- diffs$log2FC[match(vd$feature, diffs$feature_id)]
  vd$dir <- ifelse(is.na(vd$log2FC), "NA", ifelse(vd$log2FC > 0, "Up", "Down")); vd$feature <- factor(vd$feature, levels = rev(vd$feature))
  p4 <- ggplot(vd, aes(VIP, feature, fill = dir)) + geom_col(width = 0.7) + geom_vline(xintercept = 1, linetype = "dashed", colour = plate_color("muted")) +
    scale_fill_manual(values = c(Up = plate_color("up"), Down = plate_color("down"), `NA` = plate_color("neutral")), name = "Direction\n(vs reference)") +
    labs(x = "VIP score (component 2)", y = NULL, title = "Top metabolites by VIP", subtitle = "Dashed line: VIP = 1") + theme_omics()
  save_fig(p4, "M4_vip_scores", "VIP 得分排名", "PLS-DA 中对分组贡献最大的前 20 个代谢物，颜色为相对参照组的变化方向。",
           "VIP 越大，该代谢物对区分两组的贡献越大，常以 VIP>1 作为筛选线；颜色表示它在比较组中升高还是降低。", N, "PLS-DA VIP", 6.4, 5.5)

  # --- M5 火山图 ---
  dv <- diffs; dv$sig <- as.logical(dv$significant); dv$nlogp <- -log10(dv$pvalue)
  top <- dv[order(dv$pvalue), ][seq_len(min(10, nrow(dv))), ]
  p5 <- ggplot(dv, aes(log2FC, nlogp, colour = sig)) + geom_point(size = 2.2, alpha = 0.85) + geom_vline(xintercept = 0, colour = plate_color("muted")) +
    geom_text_repel(data = top, aes(label = feature_id), size = 3, max.overlaps = 30, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = plate_color("up"), `FALSE` = plate_color("neutral")), labels = c(`TRUE` = "q < threshold", `FALSE` = "Not significant"), name = NULL) +
    labs(x = "log2 fold change", y = "-log10 (p value)", title = "Volcano plot", subtitle = sprintf("%d of %d metabolites significant after multiple-testing correction (BH q)", sum(dv$sig, na.rm = TRUE), nrow(dv))) + theme_omics()
  save_fig(p5, "M5_volcano", "差异代谢物火山图", sprintf("%d 个代谢物中 %d 个经多重检验校正后显著；标注为 p 值最小的前 10 个。", nrow(dv), sum(dv$sig, na.rm = TRUE)),
           "横轴为倍数变化（对数），纵轴为显著性；越靠两侧、越靠上，差异越大且越显著。颜色按校正后 q 值判定，不是按原始 p 值。", N, "linear model, BH", 6.5, 5)

  # --- M6 聚类热图 ---
  sel <- head(order(diffs$pvalue), min(25, nrow(diffs))); feats <- diffs$feature_id[sel]; feats <- feats[feats %in% colnames(X)]
  H <- t(X[order(g), feats, drop = FALSE]); ann <- data.frame(Group = g[order(g)], row.names = rownames(X)[order(g)])
  ph <- pheatmap(H, scale = "row", annotation_col = ann, annotation_colors = list(Group = gc2), show_colnames = FALSE, cluster_cols = FALSE,
                 color = plate_diverging_ramp(100), border_color = NA, fontsize_row = 8, clustering_method = "ward.D2",
                 main = sprintf("Top %d metabolites by p value (row z-score)", length(feats)), silent = TRUE)
  save_fig(ph, "M6_top_metabolites_heatmap", "差异代谢物聚类热图", sprintf("p 值最小的前 %d 个代谢物，行标准化，列按分组排列。", length(feats)),
           "红色表示该样本中此代谢物相对更高，蓝色相对更低；若两个组的颜色模式明显不同，说明这些代谢物的差异在样本层面是一致的。", N, "ward.D2 clustering", 7.5, 6.2)

  # --- M7 Top 差异代谢物箱线图 ---
  tb <- head(feats, 6); bd <- do.call(rbind, lapply(tb, function(f) data.frame(feature = f, value = X[, f], group = g)))
  p7 <- ggplot(bd, aes(group, value, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55, linewidth = 0.4) + geom_jitter(width = 0.12, size = 1.2, alpha = 0.6) +
    facet_wrap(~feature, scales = "free_y", nrow = 2) + scale_fill_manual(values = gc2, guide = "none") + labs(x = NULL, y = "Processed level", title = "Top 6 metabolites by p value") + theme_omics() +
    stat_compare_means(method = if (ngr == 2) "wilcox.test" else "kruskal.test", label = "p.format", label.x.npc = "center", vjust = -0.2, size = 3)
  save_fig(p7, "M7_top_metabolite_boxplots", "差异代谢物箱线图", "p 值最小的 6 个代谢物在各组中的分布，图上为组间非参数检验的 p 值（描述性，未校正）。",
           "箱线给出分布范围，点为单个样本；可直观看出差异是由整体偏移造成，还是由个别极端值造成。", N, if (ngr == 2) "Wilcoxon" else "Kruskal-Wallis", 8, 5.5)
  finish()
}
