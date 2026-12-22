#!/usr/bin/env Rscript
# OmicsFlow WGCNA downstream module (Epic V2-B, B5).
#
# Usage:
#   Rscript scripts/figures/rnaseq_wgcna.R <vst.tsv> <traits.tsv> <outdir> <seed>
#
# Inputs:
#   <vst.tsv>    gene x sample expression matrix (log-scale / VST), first column gene_id
#   <traits.tsv> sample x trait table, first column sample; numeric traits only
#   <outdir>     output directory; figures -> <outdir>/figures, tables -> <outdir>/tables,
#                manifest -> <outdir>/manifest.json
# Optional sidecars next to <vst.tsv> (written by omicsflow/rnaseq_wgcna.py):
#   gene_names.tsv     gene_id, gene_name
#   groups.tsv         sample, group (for sample ordering / colours)
#   wgcna_params.json  max_genes, min_module_size, merge_cut_height, deep_split, power,
#                      network_type, cor_type, hub_top_n, edge_top_n
#   gene_sets.gmt      gene set GMT for optional module enrichment (clusterProfiler::enricher)
#   deg_genes.tsv      contrast, gene_id, gene_name, log2FC, pvalue, padj (significant DEGs)
#   deg_summary.tsv    contrast, method, n_tested, n_significant, alpha, lfc_threshold
#
# Figure text is English; Chinese titles/captions/how-to-read live in manifest.json.
# All figures use the omicsflow_plate theme (scripts/theme/omicsflow_plate.R) and are
# written as 300 dpi PNG + vector PDF without CreationDate/ModDate timestamps.

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
  library(pheatmap)
  library(igraph)
})

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("usage: rnaseq_wgcna.R <vst.tsv> <traits.tsv> <outdir> <seed>")
}
vst_path <- args[[1]]
traits_path <- args[[2]]
out_dir <- args[[3]]
seed <- as.integer(args[[4]])
if (!is.finite(seed)) seed <- 123L

# Source the R side of the shared omicsflow_plate theme.
.this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (is.na(.this) || !nzchar(.this)) stop("cannot determine script path")
.source_dir <- dirname(normalizePath(.this))
if (!nzchar(Sys.getenv("OMICSFLOW_ROOT", unset = ""))) {
  .cand_root <- dirname(dirname(.source_dir))
  if (file.exists(file.path(.cand_root, "docs", "design", "theme", "omicsflow_plate.json"))) {
    Sys.setenv(OMICSFLOW_ROOT = .cand_root)
  }
}
source(file.path(.source_dir, "..", "theme", "omicsflow_plate.R"))

PAL <- plate_palette()
TS <- plate_type_scale()
BASE <- TS$base
COL_INK <- plate_color("ink")
COL_MUTED <- plate_color("muted")
COL_NEUTRAL <- plate_color("neutral")
COL_UP <- plate_color("up")
COL_DOWN <- plate_color("down")
COL_SPINE <- plate_color("spine")
DIV_RAMP <- plate_diverging_ramp(100)
SEQ_RAMP <- plate_continuous_ramp(100)
theme_omics <- function() {
  plate_ggplot_theme(BASE) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = TS$title, colour = COL_INK),
      plot.subtitle = ggplot2::element_text(colour = COL_MUTED, size = TS$subtitle),
      plot.caption = ggplot2::element_text(colour = COL_MUTED, size = TS$note),
      axis.text = ggplot2::element_text(colour = COL_INK, size = TS$tick),
      axis.title = ggplot2::element_text(colour = COL_INK, size = TS$axis_label),
      legend.title = ggplot2::element_text(face = "bold", size = TS$legend),
      legend.text = ggplot2::element_text(size = TS$legend),
      strip.text = ggplot2::element_text(face = "bold", size = TS$annotation),
      panel.grid.major = ggplot2::element_line(colour = plate_color("grid"), linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank()
    )
}

# ---------------------------------------------------------------------------
# Output / manifest helpers
# ---------------------------------------------------------------------------
FIG_DIR <- file.path(out_dir, "figures")
TAB_DIR <- file.path(out_dir, "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

manifest_figs <- list()
manifest_tabs <- list()
notes <- character(0)

fmt_p <- function(p) {
  if (length(p) == 0 || is.na(p)) return("NA")
  if (!is.finite(p)) return("NA")
  if (p == 0) return("0")
  formatC(p, format = "e", digits = 2)
}

fmt_num <- function(x, digits = 3) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) return("NA")
  formatC(x, format = "f", digits = digits)
}

# Remove wall-clock PDF metadata keys without changing file length (keeps xref intact).
sanitize_pdf <- function(path) {
  size <- file.info(path)$size
  if (is.na(size) || size <= 0) return(invisible(FALSE))
  con <- file(path, "rb")
  bytes <- readBin(con, "raw", n = size)
  close(con)
  blank_token <- function(bytes, key) {
    pat <- charToRaw(key)
    n <- length(bytes)
    for (iter in seq_len(1000)) {
      idx <- grepRaw(pat, bytes, fixed = TRUE, all = FALSE)
      if (length(idx) == 0 || is.na(idx[1]) || idx[1] < 1) break
      j <- idx[1] + length(pat)
      while (j <= n && bytes[j] != as.raw(0x28) && bytes[j] != as.raw(0x0a) && bytes[j] != as.raw(0x0d)) j <- j + 1
      if (j > n || bytes[j] != as.raw(0x28)) {
        bytes[idx[1]:(idx[1] + length(pat) - 1)] <- as.raw(0x20)
        next
      }
      k <- j + 1
      depth <- 1L
      while (k <= n && depth > 0L) {
        b <- bytes[k]
        if (b == as.raw(0x5c)) { k <- k + 2; next }
        if (b == as.raw(0x28)) depth <- depth + 1L
        if (b == as.raw(0x29)) depth <- depth - 1L
        if (depth == 0L) break
        k <- k + 1L
      }
      if (k > n) k <- j
      bytes[idx[1]:k] <- as.raw(0x20)
    }
    bytes
  }
  bytes <- blank_token(bytes, "/CreationDate")
  bytes <- blank_token(bytes, "/ModDate")
  con <- file(path, "wb")
  writeBin(bytes, con)
  close(con)
  invisible(TRUE)
}

add_fig <- function(id, title, caption_zh, how_zh, png_name, pdf_name, method, params, n, test) {
  manifest_figs[[length(manifest_figs) + 1]] <<- list(
    id = id, title = title, caption_zh = caption_zh, how_to_zh = how_zh,
    png = paste0("figures/", png_name), pdf = paste0("figures/", pdf_name),
    n = as.integer(n), test = test, method = method, params = params
  )
}

save_ggplot <- function(p, id, title, caption_zh, how_zh, method, params, n, test, w = 6.4, h = 5, dpi = 300) {
  png_name <- paste0(id, ".png")
  pdf_name <- paste0(id, ".pdf")
  png_f <- file.path(FIG_DIR, png_name)
  pdf_f <- file.path(FIG_DIR, pdf_name)
  suppressMessages(ggplot2::ggsave(png_f, p, width = w, height = h, dpi = dpi, bg = "white", limitsize = FALSE))
  suppressMessages(ggplot2::ggsave(pdf_f, p, width = w, height = h, device = "pdf", bg = "white",
                                   useDingbats = FALSE, limitsize = FALSE))
  sanitize_pdf(pdf_f)
  add_fig(id, title, caption_zh, how_zh, png_name, pdf_name, method, params, n, test)
  cat(sprintf("[figure] %s\n", id))
}

save_base <- function(draw_fun, id, title, caption_zh, how_zh, method, params, n, test, w = 7, h = 5, res = 300) {
  png_name <- paste0(id, ".png")
  pdf_name <- paste0(id, ".pdf")
  png_f <- file.path(FIG_DIR, png_name)
  pdf_f <- file.path(FIG_DIR, pdf_name)
  grDevices::png(png_f, width = w, height = h, units = "in", res = res, bg = "white")
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  grDevices::pdf(pdf_f, width = w, height = h, bg = "white", useDingbats = FALSE)
  tryCatch(draw_fun(), finally = grDevices::dev.off())
  sanitize_pdf(pdf_f)
  add_fig(id, title, caption_zh, how_zh, png_name, pdf_name, method, params, n, test)
  cat(sprintf("[figure] %s\n", id))
}

write_table_tsv <- function(df, filename, id, title, caption, digits = 10) {
  out <- df
  for (nm in names(out)) {
    x <- out[[nm]]
    if (is.numeric(x) && !is.integer(x)) {
      out[[nm]] <- ifelse(is.finite(x), signif(x, digits), x)
    }
  }
  path <- file.path(TAB_DIR, filename)
  utils::write.table(out, file = path, sep = "\t", quote = FALSE, row.names = FALSE,
                     na = "NA", col.names = TRUE)
  manifest_tabs[[length(manifest_tabs) + 1]] <<- list(
    id = id, path = paste0("tables/", filename), title = title, caption = caption,
    rows = nrow(out), columns = ncol(out), column_names = I(names(out))
  )
  cat(sprintf("[table]  %s (%d x %d)\n", id, nrow(out), ncol(out)))
  invisible(out)
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  if (n < 3 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(list(r = NA_real_, p = NA_real_, n = n))
  }
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "pearson"))
  list(r = unname(ct$estimate), p = unname(ct$p.value), n = n)
}

# ---------------------------------------------------------------------------
# Parameters and inputs
# ---------------------------------------------------------------------------
params <- list(
  max_genes = 3000L,
  min_module_size = 30L,
  merge_cut_height = 0.25,
  deep_split = 2L,
  power = NULL,
  network_type = NULL,
  cor_type = NULL,
  rsq_cut = 0.85,
  hub_top_n = 20L,
  edge_top_n = 60L
)
params_path <- file.path(dirname(vst_path), "wgcna_params.json")
if (file.exists(params_path)) {
  user <- jsonlite::fromJSON(params_path, simplifyVector = TRUE)
  if (is.list(user)) {
    for (nm in names(user)) params[[nm]] <- user[[nm]]
  }
}
max_genes <- as.integer(params$max_genes)
if (!is.finite(max_genes) || max_genes < 10L) max_genes <- 3000L
min_module_size <- as.integer(params$min_module_size)
if (!is.finite(min_module_size) || min_module_size < 5L) min_module_size <- 30L
deep_split <- as.integer(params$deep_split)
if (!is.finite(deep_split)) deep_split <- 2L
hub_top_n <- as.integer(params$hub_top_n)
if (!is.finite(hub_top_n) || hub_top_n < 1L) hub_top_n <- 20L
edge_top_n <- as.integer(params$edge_top_n)
if (!is.finite(edge_top_n) || edge_top_n < 5L) edge_top_n <- 60L
merge_cut_height <- as.numeric(params$merge_cut_height)
if (!is.finite(merge_cut_height) || merge_cut_height <= 0) merge_cut_height <- 0.25

vst_df <- utils::read.delim(vst_path, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(vst_df) < 3) stop("vst matrix must contain a gene_id column and at least two samples")
gene_ids <- as.character(vst_df[[1]])
mat <- as.matrix(vst_df[, -1, drop = FALSE])
storage.mode(mat) <- "numeric"
rownames(mat) <- gene_ids

traits_df <- utils::read.delim(traits_path, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(traits_df) < 2) stop("traits table must contain a sample column and at least one trait")
sample_labels <- as.character(traits_df[[1]])
traits <- as.data.frame(lapply(traits_df[, -1, drop = FALSE], function(x) suppressWarnings(as.numeric(x))),
                        check.names = FALSE)
rownames(traits) <- sample_labels

common <- intersect(colnames(mat), rownames(traits))
if (length(common) < 4) stop("not enough overlapping samples between expression and traits")
mat <- mat[, common, drop = FALSE]
traits <- traits[common, , drop = FALSE]

# Drop constant / all-missing traits.
keep_traits <- vapply(traits, function(x) {
  ok <- is.finite(x)
  sum(ok) >= 3 && stats::sd(x[ok]) > 0
}, logical(1))
traits <- traits[, keep_traits, drop = FALSE]
if (ncol(traits) == 0) stop("no variable numeric traits available")
n_samples <- length(common)

# gene names sidecar
gene_names <- stats::setNames(gene_ids, gene_ids)
gn_path <- file.path(dirname(vst_path), "gene_names.tsv")
if (file.exists(gn_path)) {
  gnd <- utils::read.delim(gn_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(gnd) >= 2) {
    ids <- as.character(gnd[[1]])
    nms <- as.character(gnd[[2]])
    nms[is.na(nms) | !nzchar(nms)] <- ids[is.na(nms) | !nzchar(nms)]
    gene_names[ids] <- nms
  }
}

# groups sidecar
groups <- NULL
gp_path <- file.path(dirname(vst_path), "groups.tsv")
if (file.exists(gp_path)) {
  gd <- utils::read.delim(gp_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(gd) >= 2) {
    gv <- as.character(gd[[2]])
    names(gv) <- as.character(gd[[1]])
    groups <- gv[common]
  }
}
if (is.null(groups) || all(is.na(groups))) {
  groups <- stats::setNames(rep("All", length(common)), common)
}
group_levels <- unique(groups[!is.na(groups)])
groups <- factor(ifelse(is.na(groups), "All", groups), levels = group_levels)
names(groups) <- common
gcol <- stats::setNames(rep(PAL, length.out = max(1L, length(group_levels))), group_levels)

# Optional DEG sidecars
deg_path <- file.path(dirname(vst_path), "deg_genes.tsv")
deg_sum_path <- file.path(dirname(vst_path), "deg_summary.tsv")
deg_df <- NULL
deg_summary <- NULL
if (file.exists(deg_path)) {
  deg_df <- tryCatch(utils::read.delim(deg_path, check.names = FALSE, stringsAsFactors = FALSE),
                     error = function(e) NULL)
}
if (file.exists(deg_sum_path)) {
  deg_summary <- tryCatch(utils::read.delim(deg_sum_path, check.names = FALSE, stringsAsFactors = FALSE),
                          error = function(e) NULL)
}

# ---------------------------------------------------------------------------
# Gene preselection (MAD, tie-break variance and gene id)
# ---------------------------------------------------------------------------
finite_row <- apply(mat, 1, function(x) all(is.finite(x)))
n_input_genes <- nrow(mat)
mat <- mat[finite_row, , drop = FALSE]
if (nrow(mat) < 20) stop("not enough finite genes for WGCNA")
var_val <- apply(mat, 1, stats::var)
mad_val <- apply(mat, 1, stats::mad)
ok <- is.finite(var_val) & var_val > 0 & is.finite(mad_val) & mad_val > 0
if (!any(ok)) stop("no genes with positive variance/MAD")
mat <- mat[ok, , drop = FALSE]
mad_val <- mad_val[ok]
var_val <- var_val[ok]
all_ids <- rownames(mat)
n_variable_genes <- length(all_ids)
if (n_variable_genes < 20) stop("not enough variable genes for WGCNA")
ord <- order(-mad_val, -var_val, all_ids)
max_genes <- min(max_genes, n_variable_genes)
sel_idx <- sort(ord[seq_len(max_genes)])
selected_ids <- all_ids[sel_idx]
n_selected <- length(selected_ids)
mad_sel <- mad_val[sel_idx]
var_sel <- var_val[sel_idx]
cutoff_mad <- min(mad_sel)

datExpr <- t(mat[sel_idx, , drop = FALSE])  # samples x genes, WGCNA convention
if (nrow(datExpr) < 6) stop("not enough samples for WGCNA")
if (ncol(datExpr) < 30) stop("not enough selected genes for WGCNA")

network_type <- if (!is.null(params$network_type) && nzchar(as.character(params$network_type))) {
  as.character(params$network_type)
} else if (n_samples < 20) {
  "signed hybrid"
} else {
  "signed"
}
cor_type <- if (!is.null(params$cor_type) && nzchar(as.character(params$cor_type))) {
  as.character(params$cor_type)
} else if (n_samples < 20) {
  "bicor"
} else {
  "pearson"
}
cor_fnc <- if (identical(cor_type, "bicor")) WGCNA::bicor else WGCNA::cor
cor_opts <- if (identical(cor_type, "bicor")) list(maxPOutliers = 0.1, use = "p") else list(use = "p")
tom_type <- if (identical(network_type, "unsigned")) "unsigned" else "signed"

selection_tab <- data.frame(
  rank = seq_len(n_selected),
  gene_id = selected_ids,
  gene_name = unname(gene_names[selected_ids]),
  mad = mad_sel,
  variance = var_sel,
  stringsAsFactors = FALSE
)
selection_tab$gene_name[is.na(selection_tab$gene_name) | !nzchar(selection_tab$gene_name)] <-
  selection_tab$gene_id[is.na(selection_tab$gene_name) | !nzchar(selection_tab$gene_name)]
selection_summary <- data.frame(
  n_input_genes = n_input_genes,
  n_variable_genes = n_variable_genes,
  n_selected = n_selected,
  max_genes = max_genes,
  cutoff_mad = cutoff_mad,
  n_samples = n_samples,
  stringsAsFactors = FALSE
)
write_table_tsv(selection_tab, "selected_genes.tsv", "T1_selected_genes",
  "预筛基因表（按 MAD 排序的前 N 个基因）",
  sprintf("从 %d 个输入基因中保留 %d 个有变异的基因，按 MAD（并列时按方差与基因 ID）取前 %d 个进入 WGCNA；入选 MAD 下界为 %.4g。",
          n_input_genes, n_variable_genes, n_selected, cutoff_mad))
write_table_tsv(selection_summary, "gene_selection_summary.tsv", "T1b_gene_selection_summary",
  "预筛参数与规模汇总",
  sprintf("输入基因 %d 个，其中 %d 个有变异；按 MAD 取前 %d 个（参数 max_genes=%d），样本 %d 个。",
          n_input_genes, n_variable_genes, n_selected, max_genes, n_samples))

# ---------------------------------------------------------------------------
# Soft-threshold selection
# ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(WGCNA))
set.seed(seed)
if (!is.null(params$power) && is.finite(suppressWarnings(as.numeric(params$power)))) {
  override_power <- as.integer(params$power)
} else {
  override_power <- NA_integer_
}
powers <- sort(unique(c(1:10, seq(12, 20, by = 2), if (!is.na(override_power)) override_power)))
sft <- NULL
invisible(utils::capture.output(sft <- suppressWarnings(WGCNA::pickSoftThreshold(
  datExpr, powerVector = powers, networkType = network_type,
  corFnc = cor_fnc, corOptions = cor_opts, verbose = 0, RsquaredCut = as.numeric(params$rsq_cut)
))))
fit <- sft$fitIndices
if (is.null(fit) || nrow(fit) == 0) stop("pickSoftThreshold returned no fit indices")
soft_tab <- data.frame(
  power = as.integer(fit$Power),
  R2 = as.numeric(fit$SFT.R.sq),
  mean_connectivity = as.numeric(fit$mean.k.),
  slope = as.numeric(fit$slope),
  median_connectivity = as.numeric(fit$median.k.),
  max_connectivity = as.numeric(fit$max.k.),
  stringsAsFactors = FALSE
)
power <- NA_integer_
if (!is.na(override_power)) {
  power <- override_power
} else {
  est <- sft$powerEstimate
  if (!is.null(est) && length(est) == 1 && is.finite(est)) {
    power <- as.integer(est)
  } else {
    # Fallback when the synthetic/module-dominated network is not scale-free:
    # use the standard signed-network power 6 (documented in the manifest).
    power <- 6L
  }
}
soft_tab$selected <- soft_tab$power == power
soft_row <- which(soft_tab$power == power)
if (length(soft_row) == 0) {
  r2_pw <- NA_real_
  mean_conn_pw <- NA_real_
} else {
  r2_pw <- soft_tab$R2[soft_row[1]]
  mean_conn_pw <- soft_tab$mean_connectivity[soft_row[1]]
}

write_table_tsv(soft_tab, "soft_threshold.tsv", "T2_soft_threshold",
  "软阈值选择表（SFT R² 与平均连通度）",
  sprintf("对 power 网格（%d 个取值）计算无标度拓扑拟合 R²、斜率与平均连通度；选定 power=%d（R²=%s，平均连通度=%s）。",
          nrow(soft_tab), power, fmt_num(r2_pw, 3), fmt_num(mean_conn_pw, 1)))

soft_long <- rbind(
  data.frame(power = soft_tab$power, panel = "Scale-free topology fit (R^2)", value = soft_tab$R2),
  data.frame(power = soft_tab$power, panel = "Mean connectivity", value = soft_tab$mean_connectivity)
)
panel_levels <- c("Scale-free topology fit (R^2)", "Mean connectivity")
soft_long$panel <- factor(soft_long$panel, levels = panel_levels)
hline_df <- data.frame(panel = factor(panel_levels[1], levels = panel_levels),
                       y = as.numeric(params$rsq_cut))
p1 <- ggplot2::ggplot(soft_long, ggplot2::aes(x = power, y = value)) +
  ggplot2::geom_line(colour = PAL[1], linewidth = 0.7) +
  ggplot2::geom_point(colour = PAL[1], size = 1.8) +
  ggplot2::geom_vline(xintercept = power, linetype = "dashed", colour = COL_MUTED, linewidth = 0.4) +
  ggplot2::geom_hline(data = hline_df, ggplot2::aes(yintercept = y), linetype = "dotted",
                      colour = COL_MUTED, linewidth = 0.4, inherit.aes = FALSE) +
  ggplot2::facet_wrap(~panel, scales = "free_y", nrow = 1) +
  ggplot2::scale_x_continuous(breaks = soft_tab$power) +
  ggplot2::labs(
    x = "Soft-threshold power", y = NULL,
    title = "Soft-threshold selection",
    subtitle = sprintf("Selected power = %d; R^2 = %s; mean k = %s; %s / %s",
                       power, fmt_num(r2_pw, 3), fmt_num(mean_conn_pw, 1), network_type, cor_type)
  ) +
  theme_omics() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = TS$tick - 1.5))
save_ggplot(p1, "W1_soft_threshold", "软阈值选择",
  sprintf("在 %d 个样本、%d 个预筛基因上计算不同 power 的无标度拓扑拟合 R²（左）与平均连通度（右）；虚线为选定 power=%d（R²=%s，平均连通度=%s，网络类型 %s，相关方法 %s）。",
          n_samples, n_selected, power, fmt_num(r2_pw, 3), fmt_num(mean_conn_pw, 1), network_type, cor_type),
  "左图越接近 1 表示网络越接近无标度分布，右图随 power 增大而下降；虚线标出综合两者选定的 power。",
  "WGCNA::pickSoftThreshold + Pearson correlation", list(network_type = network_type, cor_type = cor_type, power = power),
  n_samples, "scale-free topology fit", 9, 4.2)

# ---------------------------------------------------------------------------
# WGCNA network construction and module detection
# ---------------------------------------------------------------------------
set.seed(seed)
net <- suppressWarnings(WGCNA::blockwiseModules(
  datExpr, power = power, networkType = network_type, corType = cor_type,
  maxPOutliers = if (identical(cor_type, "bicor")) 0.1 else 1,
  TOMType = tom_type, minModuleSize = min_module_size, deepSplit = deep_split,
  mergeCutHeight = merge_cut_height, numericLabels = FALSE, pamRespectsDendro = FALSE,
  maxBlockSize = ncol(datExpr), saveTOMs = FALSE, saveTOMFileBase = NULL,
  reassignThreshold = 1e-6, randomSeed = seed, nThreads = 1, verbose = 0
))
if (is.null(net$colors)) stop("blockwiseModules returned no module colors")
module_colors <- as.character(net$colors)
names(module_colors) <- colnames(datExpr)
if (length(module_colors) != ncol(datExpr)) stop("module color vector length mismatch")
hc <- net$dendrograms[[1]]
if (is.null(hc)) stop("blockwiseModules returned no dendrogram")

grey_genes <- names(module_colors)[module_colors == "grey"]
non_grey <- setdiff(unique(module_colors), "grey")
if (length(non_grey) == 0) stop("WGCNA detected no non-grey modules")
mod_df <- data.frame(module = non_grey, size = as.integer(table(factor(module_colors[module_colors != "grey"], levels = non_grey))),
                     stringsAsFactors = FALSE)
mod_df <- mod_df[order(-mod_df$size, mod_df$module), , drop = FALSE]
modules <- mod_df$module
mod_sizes <- stats::setNames(mod_df$size, modules)
mod_label <- sprintf("M%d_%s", seq_along(modules), modules)
mod_colors <- stats::setNames(rep(PAL, length.out = length(modules)), modules)
display_colors <- ifelse(module_colors == "grey", COL_NEUTRAL, unname(mod_colors[module_colors]))

# ---------------------------------------------------------------------------
# Module eigengenes, kME, gene significance, module-trait correlation
# ---------------------------------------------------------------------------
me_res <- WGCNA::moduleEigengenes(datExpr, colors = module_colors, excludeGrey = TRUE,
                                  align = "along average", verbose = 0)
me_all <- me_res$eigengenes
me_cols <- paste0("ME", modules)
if (!all(me_cols %in% colnames(me_all))) {
  # Fallback: match by column names present
  me_cols <- colnames(me_all)[match(modules, sub("^ME", "", colnames(me_all)))]
}
MEs <- as.matrix(me_all[, me_cols, drop = FALSE])
colnames(MEs) <- modules
rownames(MEs) <- rownames(datExpr)

kME_mat <- stats::cor(datExpr, MEs, use = "pairwise.complete.obs")
kME_mat <- as.matrix(kME_mat)
rownames(kME_mat) <- colnames(datExpr)
colnames(kME_mat) <- modules
kME_p <- suppressWarnings(WGCNA::corPvalueStudent(kME_mat, n_samples))
kME_p <- as.matrix(kME_p)

trait_mat <- as.matrix(traits[rownames(datExpr), , drop = FALSE])
primary_trait <- colnames(trait_mat)[1]
GS_mat <- as.matrix(stats::cor(datExpr, trait_mat, use = "pairwise.complete.obs"))
rownames(GS_mat) <- colnames(datExpr)
colnames(GS_mat) <- colnames(trait_mat)
GS_p_mat <- as.matrix(suppressWarnings(WGCNA::corPvalueStudent(GS_mat, n_samples)))

MT_cor <- as.matrix(stats::cor(MEs, trait_mat, use = "pairwise.complete.obs"))
rownames(MT_cor) <- modules
colnames(MT_cor) <- colnames(trait_mat)
MT_p <- as.matrix(suppressWarnings(WGCNA::corPvalueStudent(MT_cor, n_samples)))
ME_cor <- as.matrix(stats::cor(MEs, use = "pairwise.complete.obs"))
rownames(ME_cor) <- modules
colnames(ME_cor) <- modules
ME_p <- as.matrix(suppressWarnings(WGCNA::corPvalueStudent(ME_cor, n_samples)))
diag(ME_p) <- 0

# ---------------------------------------------------------------------------
# W2: gene dendrogram + module colors
# ---------------------------------------------------------------------------
largest_module <- modules[1]
largest_size <- as.integer(mod_sizes[1])
n_grey <- length(grey_genes)
dendro_draw <- function() {
  graphics::par(mar = c(1.5, 4.5, 2.2, 1))
  WGCNA::plotDendroAndColors(
    hc, display_colors, groupLabels = "Module",
    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
    main = "Gene clustering dendrogram and module assignment",
    ylab = "Height",
    marAll = c(1.5, 4.5, 2.2, 1),
    cex.colorLabels = 0.8, cex.main = 0.95, cex.lab = 0.9, cex.axis = 0.8
  )
}
save_base(dendro_draw, "W2_module_dendrogram", "基因聚类树与模块划分",
  sprintf("基于 %d 个预筛基因的相异度层次聚类树；下方色条为 WGCNA 模块分配（共 %d 个非灰模块，最大模块 %s 含 %d 个基因，grey 含 %d 个未分配基因）。",
          n_selected, length(modules), largest_module, largest_size, n_grey),
  "树的高度表示基因间相异度，分支越早分开表示表达模式差异越大；色条中相同颜色的基因被归为同一共表达模块，灰色为未纳入任何模块的基因。",
  sprintf("WGCNA::blockwiseModules (%s, power=%d, minModuleSize=%d, mergeCutHeight=%s)",
          network_type, power, min_module_size, merge_cut_height),
  list(network_type = network_type, power = power, min_module_size = min_module_size,
       merge_cut_height = merge_cut_height, n_modules = length(modules)),
  n_selected, "hierarchical clustering + dynamicTreeCut", 9, 5.2)

# ---------------------------------------------------------------------------
# T3: module assignments (all selected genes, including grey)
# ---------------------------------------------------------------------------
all_assign <- data.frame(
  gene_id = colnames(datExpr),
  gene_name = unname(gene_names[colnames(datExpr)]),
  module = as.character(module_colors),
  stringsAsFactors = FALSE
)
all_assign$gene_name[is.na(all_assign$gene_name) | !nzchar(all_assign$gene_name)] <-
  all_assign$gene_id[is.na(all_assign$gene_name) | !nzchar(all_assign$gene_name)]
all_assign$kME <- NA_real_
all_assign$kME_p <- NA_real_
all_assign$GS <- as.numeric(GS_mat[all_assign$gene_id, primary_trait])
all_assign$GS_p <- as.numeric(GS_p_mat[all_assign$gene_id, primary_trait])
all_assign$trait <- primary_trait
for (m in modules) {
  idx <- all_assign$module == m
  all_assign$kME[idx] <- as.numeric(kME_mat[all_assign$gene_id[idx], m])
  all_assign$kME_p[idx] <- as.numeric(kME_p[all_assign$gene_id[idx], m])
}
all_assign$module_label <- ifelse(all_assign$module == "grey", "grey",
                                  mod_label[match(all_assign$module, modules)])
write_table_tsv(all_assign, "module_assignments.tsv", "T3_module_assignments",
  "全基因模块分配表（含 kME、GS 与性状 p）",
  sprintf("预筛的 %d 个基因中 %d 个归入 %d 个非灰模块，%d 个为 grey；kME 为基因与本模块特征基因的相关，GS 为与主性状 %s 的相关。",
          n_selected, n_selected - n_grey, length(modules), n_grey, primary_trait))

# ---------------------------------------------------------------------------
# T4: module eigengenes table
# ---------------------------------------------------------------------------
me_tab <- data.frame(sample = rownames(MEs), group = as.character(groups[rownames(MEs)]),
                     stringsAsFactors = FALSE)
me_tab <- cbind(me_tab, as.data.frame(MEs, check.names = FALSE))
write_table_tsv(me_tab, "module_eigengenes.tsv", "T4_module_eigengenes",
  "模块特征基因（ME）表达矩阵",
  sprintf("%d 个样本 × %d 个模块特征基因（每列为对应模块的第一主成分得分，已按平均表达对齐符号）；同时给出样本分组。",
          n_samples, length(modules)))

# ---------------------------------------------------------------------------
# T5 / W4: module eigengene correlation
# ---------------------------------------------------------------------------
pair_rows <- list()
for (a in seq_along(modules)) {
  for (b in seq_along(modules)) {
    if (b < a) next
    m1 <- modules[a]; m2 <- modules[b]
    pair_rows[[length(pair_rows) + 1]] <- data.frame(
      module1 = m1, module2 = m2,
      correlation = as.numeric(ME_cor[m1, m2]),
      p_value = if (a == b) 0 else as.numeric(ME_p[m1, m2]),
      stringsAsFactors = FALSE
    )
  }
}
me_cor_tab <- do.call(rbind, pair_rows)
if (is.null(me_cor_tab)) {
  me_cor_tab <- data.frame(module1 = character(0), module2 = character(0),
                           correlation = numeric(0), p_value = numeric(0))
}
write_table_tsv(me_cor_tab, "module_eigengene_correlation.tsv", "T5_me_correlation",
  "模块特征基因（ME）两两相关表",
  sprintf("%d 个模块之间两两 Pearson 相关及 p 值（下三角与对角线上三角均列出，对角线相关为 1）。",
          length(modules)))

me_cor_long <- me_cor_tab
me_cor_long$module1 <- factor(me_cor_long$module1, levels = modules)
me_cor_long$module2 <- factor(me_cor_long$module2, levels = rev(modules))
p4 <- ggplot2::ggplot(me_cor_long, ggplot2::aes(x = module1, y = module2, fill = correlation)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = ifelse(is.na(correlation), "NA", sprintf("%.2f", correlation))),
                     size = 2.9, colour = COL_INK) +
  ggplot2::scale_fill_gradientn(colours = DIV_RAMP, limits = c(-1, 1), name = "Correlation") +
  ggplot2::coord_fixed() +
  ggplot2::labs(x = NULL, y = NULL, title = "Module eigengene correlation",
                subtitle = sprintf("%d module eigengenes; %d samples", length(modules), n_samples)) +
  theme_omics() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_ggplot(p4, "W4_me_correlation_heatmap", "模块特征基因相关性热图",
  sprintf("%d 个模块特征基因两两 Pearson 相关热图（%d 个样本），每格数字为相关系数，颜色由蓝到红表示负到正相关。",
          length(modules), n_samples),
  "对角线为模块自身相关（1）；非对角线越接近红色表示两个模块的样本级表达模式越相似，越接近蓝色表示越相反；高度相关的模块可考虑合并。",
  "Pearson correlation of module eigengenes", list(cor_type = "pearson"),
  n_samples, "Pearson correlation",
  max(4.5, min(11, 0.55 * length(modules) + 2.5)), max(4, min(10, 0.55 * length(modules) + 2.5)))

# ---------------------------------------------------------------------------
# T6 / W5: module-trait correlation
# ---------------------------------------------------------------------------
mt_rows <- list()
for (a in seq_along(modules)) {
  for (tr in colnames(trait_mat)) {
    mt_rows[[length(mt_rows) + 1]] <- data.frame(
      module = modules[a], trait = tr,
      correlation = as.numeric(MT_cor[modules[a], tr]),
      p_value = as.numeric(MT_p[modules[a], tr]),
      n_samples = n_samples, stringsAsFactors = FALSE
    )
  }
}
mt_tab <- do.call(rbind, mt_rows)
write_table_tsv(mt_tab, "module_trait_correlation.tsv", "T6_module_trait_correlation",
  "模块-性状关联表（相关系数与 p 值）",
  sprintf("%d 个模块与 %d 个性状（%s）的 Pearson 相关及 p 值，样本数 %d；p 值未做多重校正（每格独立检验）。",
          length(modules), ncol(trait_mat), paste(colnames(trait_mat), collapse = ", "), n_samples))

if (nrow(mt_tab) > 0) {
  best_row <- mt_tab[which.max(abs(mt_tab$correlation)), , drop = FALSE]
  best_txt <- sprintf("最强关联：模块 %s 与性状 %s，r=%s（p=%s）。",
                      best_row$module, best_row$trait, fmt_num(best_row$correlation, 3), fmt_p(best_row$p_value))
} else {
  best_txt <- ""
}
mt_long <- mt_tab
mt_long$module <- factor(mt_long$module, levels = rev(modules))
mt_long$trait <- factor(mt_long$trait, levels = colnames(trait_mat))
mt_long$label <- sprintf("%.2f\n(%s)", mt_long$correlation,
                         vapply(mt_long$p_value, fmt_p, character(1)))
p5 <- ggplot2::ggplot(mt_long, ggplot2::aes(x = trait, y = module, fill = correlation)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = label), size = 2.8, colour = COL_INK, lineheight = 0.9) +
  ggplot2::scale_fill_gradientn(colours = DIV_RAMP, limits = c(-1, 1), name = "Correlation") +
  ggplot2::labs(x = NULL, y = NULL, title = "Module-trait relationships",
                subtitle = sprintf("Pearson r and p value in each cell; n = %d samples", n_samples)) +
  theme_omics() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
save_ggplot(p5, "W5_module_trait_heatmap", "模块-性状关联热图",
  sprintf("%d 个模块（行）与 %d 个性状（列）的 Pearson 相关热图，每格为 r 与 p 值；样本数 %d。%s",
          length(modules), ncol(trait_mat), n_samples, best_txt),
  "颜色由蓝到红表示负相关到正相关；每格第一行为相关系数 r，括号内为 p 值。关注颜色最深且 p 小的模块-性状组合，该模块的基因可能与该性状相关。",
  "Pearson correlation of module eigengenes with traits; p values via t approximation",
  list(cor_type = "pearson", traits = colnames(trait_mat), n_samples = n_samples),
  n_samples, "Pearson correlation",
  max(5.5, min(16, 0.95 * ncol(trait_mat) + 2.5)), max(3.5, min(12, 0.5 * length(modules) + 2.2)))

# ---------------------------------------------------------------------------
# W6: eigengene profile across samples (faceted by group)
# ---------------------------------------------------------------------------
me_long <- do.call(rbind, lapply(modules, function(m) {
  data.frame(sample = rownames(MEs), group = as.character(groups[rownames(MEs)]),
             module = m, value = as.numeric(MEs[, m]), stringsAsFactors = FALSE)
}))
me_long <- do.call(rbind, lapply(split(me_long, me_long$module), function(d) {
  z <- as.numeric(scale(d$value))
  z[!is.finite(z)] <- 0
  d$z <- z
  d
}))
sample_order <- rownames(MEs)[order(match(as.character(groups[rownames(MEs)]), levels(groups)), rownames(MEs))]
me_long$sample <- factor(me_long$sample, levels = sample_order)
me_long$module <- factor(me_long$module, levels = rev(modules))
me_long$group <- factor(me_long$group, levels = levels(groups))
p6 <- ggplot2::ggplot(me_long, ggplot2::aes(x = sample, y = module, fill = z)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
  ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +
  ggplot2::scale_fill_gradientn(colours = DIV_RAMP, limits = c(-2.5, 2.5),
                                oob = scales::squish, name = "z-score") +
  ggplot2::labs(x = "Samples (ordered by group)", y = NULL,
                title = "Module eigengene profile across samples",
                subtitle = sprintf("%d modules x %d samples; z-score per module", length(modules), n_samples)) +
  theme_omics() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 70, hjust = 1, size = TS$tick - 1.5),
                 panel.spacing.x = grid::unit(0.15, "cm"))
save_ggplot(p6, "W6_eigengene_heatmap", "模块特征基因样本热图",
  sprintf("全部 %d 个模块特征基因在 %d 个样本中的 z 分数热图，列按分组（%s）排列。",
          length(modules), n_samples, paste(levels(groups), collapse = ", ")),
  "每行是一个模块，颜色表示该模块特征基因在样本间的相对高低（按模块标准化）；同一组内颜色一致的模块说明该模块与分组同向变化。",
  "Module eigengene z-score per sample", list(n_samples = n_samples),
  n_samples, "descriptive",
  max(6, min(14, 0.36 * n_samples + 3)), max(3.5, min(10, 0.45 * length(modules) + 2.2)))

# ---------------------------------------------------------------------------
# Per-module analysis
# ---------------------------------------------------------------------------
module_summary_rows <- list()
hub_summary_rows <- list()
module_tables_for_summary <- list()
module_gene_tabs <- list()
module_hub_tabs <- list()
module_edges_tabs <- list()

for (i in seq_along(modules)) {
  m <- modules[i]
  label <- mod_label[i]
  idx_m <- names(module_colors)[module_colors == m]
  kme <- as.numeric(kME_mat[idx_m, m])
  kmep <- as.numeric(kME_p[idx_m, m])
  gs <- as.numeric(GS_mat[idx_m, primary_trait])
  gsp <- as.numeric(GS_p_mat[idx_m, primary_trait])
  ord_m <- order(-kme, idx_m)
  idx_m <- idx_m[ord_m]
  kme <- kme[ord_m]
  kmep <- kmep[ord_m]
  gs <- gs[ord_m]
  gsp <- gsp[ord_m]
  ranks <- seq_along(idx_m)
  gname <- unname(gene_names[idx_m])
  gname[is.na(gname) | !nzchar(gname)] <- idx_m[is.na(gname) | !nzchar(gname)]
  hub_n <- min(hub_top_n, length(idx_m))
  is_hub <- ranks <= hub_n
  genes_tab <- data.frame(
    rank = ranks, gene_id = idx_m, gene_name = gname, module = m, module_label = label,
    kME = kme, kME_p = kmep, GS = gs, GS_p = gsp, trait = primary_trait,
    is_hub = is_hub, stringsAsFactors = FALSE
  )
  hub_tab <- genes_tab[is_hub, c("rank", "gene_id", "gene_name", "module", "kME", "kME_p", "GS", "GS_p", "trait"), drop = FALSE]
  names(hub_tab)[names(hub_tab) == "GS_p"] <- "p_value"
  module_gene_tabs[[label]] <- genes_tab
  module_hub_tabs[[label]] <- hub_tab

  # per-module eigengene table
  me_m <- data.frame(sample = rownames(MEs), group = as.character(groups[rownames(MEs)]),
                     eigengene = as.numeric(MEs[, m]), stringsAsFactors = FALSE)
  write_table_tsv(me_m, sprintf("module_%s_eigengene.tsv", label),
    sprintf("T_%s_eigengene", label), sprintf("%s 模块特征基因表达表", label),
    sprintf("模块 %s（%d 个基因）在 %d 个样本中的特征基因得分及分组。", m, length(idx_m), n_samples))

  write_table_tsv(genes_tab, sprintf("module_%s_genes.tsv", label),
    sprintf("T_%s_genes", label), sprintf("%s 模块全部基因表", label),
    sprintf("模块 %s（%d 个基因）按 kME 降序排列的成员表，含 kME、GS（主性状 %s）及对应 p 值；rank ≤ %d 标为 hub。",
            m, length(idx_m), primary_trait, hub_n))
  write_table_tsv(hub_tab, sprintf("module_%s_hub_genes.tsv", label),
    sprintf("T_%s_hub_genes", label), sprintf("%s 模块 hub 基因表", label),
    sprintf("模块 %s 中 kME 最高的前 %d 个 hub 基因（kME、GS 与 p 值；主性状 %s）。",
            m, nrow(hub_tab), primary_trait))

  # hub network: adjacency among top hub genes
  hub_genes <- idx_m[seq_len(hub_n)]
  if (hub_n >= 2) {
    hub_expr <- datExpr[, hub_genes, drop = FALSE]
    adj <- tryCatch(
      WGCNA::adjacency(hub_expr, power = power, type = network_type,
                       corFnc = cor_fnc, corOptions = cor_opts),
      error = function(e) NULL
    )
    if (!is.null(adj) && all(dim(adj) == c(hub_n, hub_n))) {
      diag(adj) <- 0
      idx_pair <- which(upper.tri(adj), arr.ind = TRUE)
      ed <- data.frame(
        from = colnames(adj)[idx_pair[, 1]],
        to = colnames(adj)[idx_pair[, 2]],
        weight = as.numeric(adj[idx_pair]),
        stringsAsFactors = FALSE
      )
      ed <- ed[is.finite(ed$weight) & ed$weight > 0, , drop = FALSE]
      ed <- ed[order(-ed$weight, ed$from, ed$to), , drop = FALSE]
      if (nrow(ed) > edge_top_n) ed <- ed[seq_len(edge_top_n), , drop = FALSE]
    } else {
      ed <- data.frame(from = character(0), to = character(0), weight = numeric(0), stringsAsFactors = FALSE)
    }
  } else {
    ed <- data.frame(from = character(0), to = character(0), weight = numeric(0), stringsAsFactors = FALSE)
  }
  ed$from_name <- gname[match(ed$from, idx_m)]
  ed$to_name <- gname[match(ed$to, idx_m)]
  ed <- ed[, c("from", "to", "weight", "from_name", "to_name"), drop = FALSE]
  module_edges_tabs[[label]] <- ed
  write_table_tsv(ed, sprintf("module_%s_hub_edgelist.tsv", label),
    sprintf("T_%s_hub_edgelist", label), sprintf("%s 模块 hub 基因网络边表", label),
    sprintf("模块 %s 前 %d 个 hub 基因之间的 %s 邻接权重边表（按权重降序取前 %d 条，共 %d 条边）。",
            m, hub_n, network_type, edge_top_n, nrow(ed)))

  # ---- W: GS vs kME scatter ----
  mm_gs <- safe_cor(kme, gs)
  top_lab <- hub_tab[seq_len(min(5, nrow(hub_tab))), , drop = FALSE]
  top_lab$label <- top_lab$gene_name
  scatter_df <- data.frame(gene_id = idx_m, gene_name = gname, kME = kme, GS = gs, stringsAsFactors = FALSE)
  p_sc <- ggplot2::ggplot(scatter_df, ggplot2::aes(x = kME, y = GS)) +
    ggplot2::geom_point(colour = unname(mod_colors[[m]]), alpha = 0.78, size = 1.7) +
    ggplot2::geom_smooth(method = "lm", se = FALSE, colour = COL_MUTED, linewidth = 0.45, formula = y ~ x) +
    ggplot2::geom_vline(xintercept = 0, colour = plate_color("grid"), linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = 0, colour = plate_color("grid"), linewidth = 0.35) +
    ggrepel::geom_text_repel(data = top_lab, ggplot2::aes(x = kME, y = GS, label = label),
                             size = 2.5, max.overlaps = Inf, min.segment.length = 0,
                             seed = seed + i, colour = COL_INK) +
    ggplot2::labs(
      x = "Module membership (kME)", y = sprintf("Gene significance (GS, %s)", primary_trait),
      title = sprintf("%s module: kME vs GS", m),
      subtitle = sprintf("n = %d genes; r = %s, p = %s; top hub = %s",
                         length(idx_m), fmt_num(mm_gs$r, 2), fmt_p(mm_gs$p), hub_tab$gene_id[1])
    ) +
    theme_omics()
  save_ggplot(p_sc, sprintf("W_%s_gs_mm", label),
    sprintf("%s 模块：模块成员度（kME）与基因显著性（GS）", label),
    sprintf("模块 %s（%d 个基因）中每个基因的模块成员度 kME 与主性状 %s 的基因显著性 GS；标注前 5 个 hub 基因；kME 与 GS 的相关 r=%s（p=%s）。",
            m, length(idx_m), primary_trait, fmt_num(mm_gs$r, 3), fmt_p(mm_gs$p)),
    "每个点是一个基因，横轴为该基因与本模块特征基因的相关（kME，越大越核心），纵轴为与性状的相关（GS）；右上角聚集的点是同时高度连接且与性状强相关的核心基因。",
    "WGCNA kME (Pearson correlation with module eigengene) vs gene significance (Pearson correlation with trait)",
    list(module = m, trait = primary_trait), length(idx_m), "Pearson correlation",
    6.2, 5)

  # ---- W: module eigengene expression by group/sample ----
  me_plot_df <- me_m
  me_plot_df$group <- factor(me_plot_df$group, levels = levels(groups))
  n_groups <- nlevels(me_plot_df$group)
  p_me <- ggplot2::ggplot(me_plot_df, ggplot2::aes(x = group, y = eigengene, fill = group)) +
    (if (n_groups >= 2) ggplot2::geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA,
                                              linewidth = 0.4, colour = COL_SPINE) else NULL) +
    ggplot2::geom_jitter(ggplot2::aes(colour = group), width = 0.12, size = 1.9, alpha = 0.85) +
    ggplot2::scale_fill_manual(values = gcol, guide = "none") +
    ggplot2::scale_colour_manual(values = gcol, guide = "none") +
    ggplot2::labs(
      x = NULL, y = "Module eigengene",
      title = sprintf("%s module eigengene by group", m),
      subtitle = sprintf("%d samples; module size = %d genes", n_samples, length(idx_m))
    ) +
    theme_omics()
  save_ggplot(p_me, sprintf("W_%s_eigengene", label),
    sprintf("%s 模块特征基因表达（按分组）", label),
    sprintf("模块 %s 的特征基因在 %d 个样本中的表达（按分组 %s 展示；每组样本数为 %s）。",
            m, n_samples, paste(levels(groups), collapse = ", "),
            paste(sprintf("%s=%d", names(table(as.character(groups))), as.integer(table(as.character(groups)))), collapse = ", ")),
    "每个点代表一个样本，纵轴为模块特征基因得分（第一主成分），箱线显示各组中位数和四分位范围；两组分布明显分离说明该模块与分组有关。",
    "Module eigengene summary by group", list(module = m, n_samples = n_samples),
    n_samples, "two-group comparison (descriptive)", 5.2, 4.4)

  # ---- W: top genes expression heatmap ----
  top_genes <- idx_m[seq_len(min(20L, length(idx_m)))]
  hm_mat <- t(datExpr[, top_genes, drop = FALSE])  # genes x samples
  hm_mat <- t(scale(t(hm_mat)))
  hm_mat[!is.finite(hm_mat)] <- 0
  rownames(hm_mat) <- make.unique(gname[seq_len(length(top_genes))])
  hm_samples <- rownames(datExpr)[order(match(as.character(groups[rownames(datExpr)]), levels(groups)), rownames(datExpr))]
  hm_mat <- hm_mat[, hm_samples, drop = FALSE]
  ann_col <- data.frame(Group = factor(groups[hm_samples], levels = levels(groups)), row.names = hm_samples)
  gap_idx <- cumsum(as.integer(table(factor(groups[hm_samples], levels = levels(groups)))))
  gap_idx <- gap_idx[gap_idx > 0 & gap_idx < length(hm_samples)]
  hm_main <- sprintf("%s module: top %d genes by kME (row z-score)", m, length(top_genes))
  hm_res <- pheatmap::pheatmap(
    hm_mat, color = DIV_RAMP, cluster_rows = FALSE, cluster_cols = FALSE,
    annotation_col = ann_col, annotation_colors = list(Group = gcol),
    annotation_names_col = FALSE, show_colnames = FALSE, show_rownames = TRUE,
    border_color = NA, gaps_col = gap_idx, fontsize_row = max(5, TS$tick - 1.5),
    fontsize_col = TS$tick, treeheight_row = 0, treeheight_col = 0,
    main = hm_main, silent = TRUE
  )
  hm_draw <- function() { grid::grid.newpage(); grid::grid.draw(hm_res$gtable) }
  save_base(hm_draw, sprintf("W_%s_expression_heatmap", label),
    sprintf("%s 模块高 kME 基因表达热图", label),
    sprintf("模块 %s 前 %d 个 hub 基因在 %d 个样本中的行标准化（z-score）表达热图；列按分组 %s 排列，顶部色条为分组。",
            m, length(top_genes), n_samples, paste(levels(groups), collapse = ", ")),
    "每行是一个基因（按 kME 降序，最上方为最核心的 hub），颜色为基因在各样本间的相对表达（红色高、蓝色低）；同模块基因应呈现一致的表达模式。",
    "Row z-score of top module genes; pheatmap", list(module = m, top_n = length(top_genes)),
    n_samples, "descriptive",
    max(5, min(10, 0.30 * n_samples + 2.4)), max(4, 0.18 * length(top_genes) + 1.6))

  # ---- W: hub network ----
  net_nodes <- data.frame(
    name = hub_genes,
    label = gname[match(hub_genes, idx_m)],
    kME = as.numeric(kME_mat[hub_genes, m]),
    stringsAsFactors = FALSE
  )
  net_nodes$label[is.na(net_nodes$label) | !nzchar(net_nodes$label)] <- net_nodes$name[is.na(net_nodes$label) | !nzchar(net_nodes$label)]
  if (nrow(ed) > 0) {
    edge_df <- data.frame(from = ed$from, to = ed$to, weight = ed$weight, stringsAsFactors = FALSE)
    g <- igraph::graph_from_data_frame(edge_df, directed = FALSE, vertices = net_nodes)
  } else {
    g <- igraph::graph_from_data_frame(data.frame(from = character(0), to = character(0), weight = numeric(0)),
                                      directed = FALSE, vertices = net_nodes)
  }
  set.seed(seed + i)
  if (nrow(ed) > 0) {
    lay <- igraph::layout_with_fr(g, niter = 500)
  } else {
    lay <- igraph::layout_in_circle(g)
  }
  net_draw <- function() {
    graphics::par(mar = c(1, 1, 2.5, 1))
    kme_v <- igraph::vertex_attr(g, "kME")
    kme_v[!is.finite(kme_v)] <- 0
    rng <- range(kme_v)
    vsize <- 6 + 9 * if (diff(rng) > 0) (kme_v - rng[1]) / diff(rng) else 0.5
    ew <- igraph::edge_attr(g, "weight")
    if (is.null(ew) || length(ew) == 0) {
      ewidth <- numeric(0)
    } else {
      mw <- max(ew[is.finite(ew)], na.rm = TRUE)
      ewidth <- 0.4 + 2.6 * if (is.finite(mw) && mw > 0) ew / mw else rep(0.5, length(ew))
    }
    plot(
      g, layout = lay, vertex.size = vsize,
      vertex.color = unname(mod_colors[[m]]), vertex.frame.color = "white",
      vertex.label = igraph::V(g)$label, vertex.label.cex = 0.6,
      vertex.label.color = COL_INK, vertex.label.dist = 0.5,
      edge.width = ewidth, edge.color = grDevices::adjustcolor(COL_MUTED, alpha.f = 0.65),
      main = sprintf("%s module hub network (top %d hubs)", m, hub_n)
    )
    graphics::mtext(sprintf("%d edges (top adjacency weight); fixed seed", nrow(ed)),
                    side = 3, line = 0.2, cex = TS$subtitle / 12, col = COL_MUTED)
  }
  save_base(net_draw, sprintf("W_%s_hub_network", label),
    sprintf("%s 模块 hub 基因调控网络", label),
    sprintf("模块 %s 前 %d 个 hub 基因之间的 %s 邻接网络（保留权重最高的 %d 条边，实际 %d 条边）；节点大小按 kME，边宽按邻接权重。",
            m, hub_n, network_type, edge_top_n, nrow(ed)),
    "每个节点是一个 hub 基因，节点越大 kME 越高，边越粗表示两个基因的邻接权重越高；紧密相连的节点簇是模块内信息传递的核心候选。",
    "Hub gene adjacency network (igraph FR layout, fixed seed)",
    list(module = m, network_type = network_type, power = power, top_n = hub_n),
    hub_n, "fixed-seed layout", 5.6, 5)

  # module summary row
  best_trait_m <- colnames(MT_cor)[which.max(abs(MT_cor[m, ]))]
  if (length(best_trait_m) == 0 || all(!is.finite(MT_cor[m, ]))) {
    best_trait_m <- colnames(MT_cor)[1]
  }
  module_summary_rows[[i]] <- data.frame(
    module = m, module_label = label, size = length(idx_m),
    plot_color = unname(mod_colors[[m]]),
    hub_gene = idx_m[1], hub_gene_name = gname[1],
    hub_kME = kme[1], hub_GS = gs[1], hub_p_value = gsp[1],
    top_trait = best_trait_m,
    top_trait_correlation = as.numeric(MT_cor[m, best_trait_m]),
    top_trait_p_value = as.numeric(MT_p[m, best_trait_m]),
    mean_GS = mean(gs, na.rm = TRUE), median_GS = stats::median(gs, na.rm = TRUE),
    mm_gs_correlation = mm_gs$r, mm_gs_p_value = mm_gs$p, mm_gs_n = mm_gs$n,
    stringsAsFactors = FALSE
  )
  hub_summary_rows[[i]] <- cbind(
    data.frame(module = m, module_label = label, stringsAsFactors = FALSE),
    hub_tab[, c("rank", "gene_id", "gene_name", "kME", "kME_p", "GS", "p_value", "trait"), drop = FALSE]
  )
}

module_summary <- do.call(rbind, module_summary_rows)
hub_summary <- do.call(rbind, hub_summary_rows)
write_table_tsv(module_summary, "module_summary.tsv", "T7_module_summary",
  "模块汇总表（大小、hub、模块-性状相关、kME-GS 相关）",
  sprintf("%d 个模块的大小、plot 颜色、top hub 基因（kME/GS/p）、最强模块-性状相关（top_trait 与 r/p）及模块内 kME-GS 相关；全部数字由逐模块结果汇总。",
          length(modules)))
write_table_tsv(hub_summary, "hub_genes_summary.tsv", "T8_hub_genes_summary",
  "全模块 hub 基因汇总表",
  sprintf("%d 个模块各取 kME 最高的前 %d 个 hub 基因汇总（共 %d 行），含 kME、GS 与 p 值。",
          length(modules), hub_top_n, nrow(hub_summary)))

# ---------------------------------------------------------------------------
# W3: module sizes
# ---------------------------------------------------------------------------
size_df <- data.frame(module = modules, label = mod_label, size = as.integer(mod_sizes), stringsAsFactors = FALSE)
p3 <- ggplot2::ggplot(size_df, ggplot2::aes(x = size, y = factor(module, levels = rev(modules)), fill = module)) +
  ggplot2::geom_col(width = 0.68) +
  ggplot2::geom_text(ggplot2::aes(label = size), hjust = -0.2, size = 2.9, colour = COL_INK) +
  ggplot2::scale_fill_manual(values = mod_colors, guide = "none") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
  ggplot2::labs(x = "Number of genes", y = NULL, title = "Module sizes",
                subtitle = sprintf("%d modules among %d selected genes; grey = %d",
                                   length(modules), n_selected, n_grey)) +
  theme_omics()
save_ggplot(p3, "W3_module_sizes", "模块大小",
  sprintf("%d 个非灰模块的基因数（总计 %d 个预筛基因，其中 %d 个为 grey）；最大模块 %s 含 %d 个基因。",
          length(modules), n_selected, n_grey, largest_module, largest_size),
  "每根柱是一个模块，柱长为该模块包含的基因数；柱旁数字为精确基因数。模块越大通常包含越多的共表达基因。",
  "WGCNA module sizes", list(n_modules = length(modules)), n_selected, "descriptive",
  max(5, min(9, 0.45 * length(modules) + 3)), max(3.5, 0.42 * length(modules) + 1.6))

# ---------------------------------------------------------------------------
# W7: gene significance by module
# ---------------------------------------------------------------------------
gs_plot_df <- all_assign[all_assign$module != "grey", c("gene_id", "gene_name", "module", "GS")]
gs_plot_df$module <- factor(gs_plot_df$module, levels = modules)
p7 <- ggplot2::ggplot(gs_plot_df, ggplot2::aes(x = module, y = GS, fill = module)) +
  ggplot2::geom_hline(yintercept = 0, colour = COL_MUTED, linewidth = 0.4, linetype = "dashed") +
  ggplot2::geom_boxplot(width = 0.6, alpha = 0.72, outlier.shape = NA, linewidth = 0.4, colour = COL_SPINE) +
  ggplot2::scale_fill_manual(values = mod_colors, guide = "none") +
  ggplot2::labs(x = NULL, y = sprintf("Gene significance (GS, %s)", primary_trait),
                title = "Gene significance by module",
                subtitle = sprintf("%d genes in %d modules (grey excluded); trait = %s",
                                   nrow(gs_plot_df), length(modules), primary_trait)) +
  theme_omics() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
save_ggplot(p7, "W7_gene_significance_by_module", "各模块基因显著性（GS）分布",
  sprintf("非灰模块中基因对主性状 %s 的基因显著性 GS 箱线图（共 %d 个基因、%d 个模块）；GS 均值最高的模块为 %s（均值 %s）。",
          primary_trait, nrow(gs_plot_df), length(modules),
          module_summary$module[which.max(module_summary$mean_GS)],
          fmt_num(max(module_summary$mean_GS, na.rm = TRUE), 3)),
  "每个箱线是一个模块内所有基因 GS（基因表达与性状的相关）的分布；中位数越高、分布越偏上，说明该模块整体与性状关系越强。",
  "Gene significance distribution per module", list(trait = primary_trait),
  nrow(gs_plot_df), "descriptive",
  max(5, min(10, 1.0 * length(modules) + 2.5)), 4.6)

# ---------------------------------------------------------------------------
# W8: gene selection MAD distribution
# ---------------------------------------------------------------------------
mad_all <- data.frame(log10_mad = log10(pmax(mad_val, .Machine$double.xmin)))
p8 <- ggplot2::ggplot(mad_all, ggplot2::aes(x = log10_mad)) +
  ggplot2::geom_histogram(bins = 50, fill = PAL[1], colour = "white", linewidth = 0.2, alpha = 0.85) +
  ggplot2::geom_vline(xintercept = log10(max(cutoff_mad, .Machine$double.xmin)),
                      linetype = "dashed", colour = COL_UP, linewidth = 0.6) +
  ggplot2::labs(x = "log10(MAD)", y = "Number of genes",
                title = "Gene selection by MAD",
                subtitle = sprintf("Top %d of %d variable genes selected (cutoff MAD = %.4g)",
                                   n_selected, n_variable_genes, cutoff_mad)) +
  theme_omics()
save_ggplot(p8, "W8_gene_selection", "基因预筛（MAD 分布）",
  sprintf("全部 %d 个有变异基因的 MAD 分布（log10）；虚线为进入 WGCNA 的 MAD 下界 %.4g，共选入 %d 个基因。",
          n_variable_genes, cutoff_mad, n_selected),
  "横轴为基因在样本间的中位绝对偏差（MAD，对数刻度），纵轴为基因数；虚线右侧的高变基因被保留用于共表达网络构建。",
  "MAD-based gene preselection", list(max_genes = max_genes),
  n_selected, "descriptive", 6, 4.2)

# ---------------------------------------------------------------------------
# Module-DEG intersection
# ---------------------------------------------------------------------------
deg_intersection <- data.frame(
  contrast = character(0), module = character(0), module_size = integer(0),
  n_deg = integer(0), n_universe = integer(0), overlap = integer(0),
  expected = numeric(0), fold_enrichment = numeric(0), p_value = numeric(0),
  padj = numeric(0), overlap_genes = character(0), stringsAsFactors = FALSE
)
deg_note <- "未提供差异基因汇总（ctx 无 contrasts/differential），已跳过模块-差异基因交集。"
if (!is.null(deg_summary) && nrow(deg_summary) > 0 && "contrast" %in% names(deg_summary)) {
  universe_ids <- colnames(datExpr)
  universe_size <- length(universe_ids)
  contrast_ids <- unique(as.character(deg_summary$contrast))
  rows_deg <- list()
  for (ct in contrast_ids) {
    deg_ids <- character(0)
    if (!is.null(deg_df) && nrow(deg_df) > 0 && all(c("contrast", "gene_id") %in% names(deg_df))) {
      deg_ids <- unique(as.character(deg_df$gene_id[as.character(deg_df$contrast) == ct]))
    }
    deg_ids <- intersect(deg_ids, universe_ids)
    n_deg <- length(deg_ids)
    rows_ct <- list()
    for (i in seq_along(modules)) {
      m <- modules[i]
      genes_m <- names(module_colors)[module_colors == m]
      genes_m <- intersect(genes_m, universe_ids)
      ms <- length(genes_m)
      ov_ids <- sort(intersect(genes_m, deg_ids))
      ov <- length(ov_ids)
      expected <- if (universe_size > 0) ms * n_deg / universe_size else NA_real_
      pval <- if (n_deg == 0 || ms == 0 || universe_size == 0) 1 else
        stats::phyper(ov - 1, n_deg, universe_size - n_deg, ms, lower.tail = FALSE)
      fold <- if (is.finite(expected) && expected > 0) ov / expected else 0
      rows_ct[[length(rows_ct) + 1]] <- data.frame(
        contrast = ct, module = m, module_size = ms, n_deg = n_deg,
        n_universe = universe_size, overlap = ov, expected = expected,
        fold_enrichment = fold, p_value = pval, padj = NA_real_,
        overlap_genes = paste(ov_ids, collapse = ";"), stringsAsFactors = FALSE
      )
    }
    ct_tab <- do.call(rbind, rows_ct)
    if (!is.null(ct_tab) && nrow(ct_tab) > 0) {
      ct_tab$padj <- stats::p.adjust(ct_tab$p_value, method = "BH")
      rows_deg[[length(rows_deg) + 1]] <- ct_tab
    }
  }
  if (length(rows_deg) > 0) {
    deg_intersection <- do.call(rbind, rows_deg)
    deg_note <- sprintf("按 %d 个对比统计模块基因与差异基因（padj<%s 且 |log2FC|>=%s）的交集，使用超几何检验（背景为 %d 个预筛基因）。",
                        length(contrast_ids), fmt_num(as.numeric(deg_summary$alpha[1]), 3),
                        fmt_num(as.numeric(deg_summary$lfc_threshold[1]), 2), universe_size)
  }
}
write_table_tsv(deg_intersection, "module_deg_intersection.tsv", "T9_module_deg_intersection",
  "模块基因与差异基因交集表",
  sprintf("%s 共 %d 行（%d 个对比 × %d 个模块）；列出每个模块的大小、差异基因数、交集数、期望交集、富集倍数、超几何 p 与 BH 校正 padj 及交集基因。",
          deg_note, nrow(deg_intersection), length(unique(deg_intersection$contrast)), length(modules)))

if (nrow(deg_intersection) > 0) {
  plot_deg <- deg_intersection
  plot_deg$module <- factor(plot_deg$module, levels = rev(modules))
  long_deg <- rbind(
    data.frame(contrast = plot_deg$contrast, module = plot_deg$module,
               type = "Observed overlap", value = plot_deg$overlap),
    data.frame(contrast = plot_deg$contrast, module = plot_deg$module,
               type = "Expected overlap", value = plot_deg$expected)
  )
  p9 <- ggplot2::ggplot(long_deg, ggplot2::aes(x = module, y = value, fill = type)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.68) +
    ggplot2::facet_wrap(~contrast, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c(`Observed overlap` = PAL[2], `Expected overlap` = COL_NEUTRAL),
                               name = NULL) +
    ggplot2::labs(x = NULL, y = "Number of genes",
                  title = "Module genes overlapping differentially expressed genes",
                  subtitle = sprintf("%d contrast(s); hypergeometric expectation shown for comparison",
                                     length(unique(deg_intersection$contrast)))) +
    theme_omics() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
  save_ggplot(p9, "W9_module_deg_overlap", "模块基因与差异基因交集",
    sprintf("各模块基因与差异基因的交集数（观测 vs 期望）按对比展示；共 %d 个对比 × %d 个模块，其中观测交集总数 %d。",
            length(unique(deg_intersection$contrast)), length(modules),
            sum(deg_intersection$overlap)),
    "柱子为模块中显著差异基因的数量（观测与超几何期望并排）；观测柱明显高于期望柱说明该模块富集了差异基因。",
    "Hypergeometric test of module genes vs DEGs", list(n_contrasts = length(unique(deg_intersection$contrast))),
    length(modules), "hypergeometric test",
    max(5, min(12, 1.3 * length(modules) * length(unique(deg_intersection$contrast)) + 3)), 4.4)
} else {
  notes <- c(notes, deg_note)
}

# ---------------------------------------------------------------------------
# Optional module enrichment (ctx gene_sets)
# ---------------------------------------------------------------------------
gmt_path <- file.path(dirname(vst_path), "gene_sets.gmt")
enrichment_ran <- FALSE
enrich_note <- "ctx 未提供 gene_sets，已跳过模块富集。"
if (file.exists(gmt_path) && file.info(gmt_path)$size > 0) {
  gmt_lines <- readLines(gmt_path, warn = FALSE)
  gmt_lines <- gmt_lines[nzchar(trimws(gmt_lines))]
  term_list <- list()
  for (ln in gmt_lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) >= 3) {
      term_list[[length(term_list) + 1]] <- data.frame(term = parts[1], gene = parts[-c(1, 2)], stringsAsFactors = FALSE)
    } else if (length(parts) == 2) {
      term_list[[length(term_list) + 1]] <- data.frame(term = parts[1], gene = parts[2], stringsAsFactors = FALSE)
    }
  }
  term2gene <- do.call(rbind, term_list)
  if (!is.null(term2gene) && nrow(term2gene) > 0) {
    enrichment_ran <- TRUE
    mod_ids <- lapply(modules, function(m) names(module_colors)[module_colors == m])
    names(mod_ids) <- modules
    mod_names <- lapply(mod_ids, function(ids) {
      nm <- unname(gene_names[ids]); nm[is.na(nm) | !nzchar(nm)] <- ids[is.na(nm) | !nzchar(nm)]; nm
    })
    universe_ids <- colnames(datExpr)
    universe_names <- unname(gene_names[universe_ids])
    universe_names[is.na(universe_names) | !nzchar(universe_names)] <- universe_ids[is.na(universe_names) | !nzchar(universe_names)]
    use_names <- mean(universe_names %in% term2gene$gene) >=
      mean(universe_ids %in% term2gene$gene)
    universe_keys <- if (use_names) universe_names else universe_ids
    enr_rows <- list()
    cl_ok <- requireNamespace("clusterProfiler", quietly = TRUE)
    for (i in seq_along(modules)) {
      m <- modules[i]
      keys <- if (use_names) mod_names[[m]] else mod_ids[[m]]
      keys <- unique(keys[!is.na(keys) & nzchar(keys)])
      res_df <- NULL
      if (cl_ok) {
        res <- tryCatch(
          suppressMessages(suppressWarnings(clusterProfiler::enricher(
            gene = keys, universe = unique(universe_keys), TERM2GENE = term2gene,
            pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1, maxGSSize = 1e6
          ))),
          error = function(e) NULL
        )
        if (!is.null(res)) res_df <- as.data.frame(res)
      }
      if (is.null(res_df) || nrow(res_df) == 0) next
      term_sizes <- table(term2gene$term)
      for (r_i in seq_len(nrow(res_df))) {
        term <- as.character(res_df$ID[r_i])
        ov_ids <- strsplit(as.character(res_df$geneID[r_i]), "/", fixed = TRUE)[[1]]
        tsize <- as.integer(term_sizes[term])
        if (length(tsize) == 0 || is.na(tsize)) tsize <- as.integer(round(as.numeric(strsplit(as.character(res_df$BgRatio[r_i]), "/", fixed = TRUE)[[1]][1])))
        enr_rows[[length(enr_rows) + 1]] <- data.frame(
          module = m, module_label = mod_label[i], term = term,
          overlap = as.integer(res_df$Count[r_i]),
          module_size = length(unique(keys)),
          term_size = tsize,
          universe_size = length(unique(universe_keys)),
          gene_ratio = as.character(res_df$GeneRatio[r_i]),
          background_ratio = as.character(res_df$BgRatio[r_i]),
          fold_enrichment = if (tsize > 0 && length(unique(universe_keys)) > 0)
            (as.integer(res_df$Count[r_i]) / length(unique(keys))) / (tsize / length(unique(universe_keys))) else NA_real_,
          p_value = as.numeric(res_df$pvalue[r_i]),
          padj = as.numeric(res_df$p.adjust[r_i]),
          q_value = as.numeric(res_df$qvalue[r_i]),
          overlap_genes = as.character(res_df$geneID[r_i]),
          stringsAsFactors = FALSE
        )
      }
    }
    enrich_tab <- do.call(rbind, enr_rows)
    if (is.null(enrich_tab)) {
      enrich_tab <- data.frame(module = character(0), module_label = character(0), term = character(0),
                               overlap = integer(0), module_size = integer(0), term_size = integer(0),
                               universe_size = integer(0), gene_ratio = character(0),
                               background_ratio = character(0), fold_enrichment = numeric(0),
                               p_value = numeric(0), padj = numeric(0), q_value = numeric(0),
                               overlap_genes = character(0), stringsAsFactors = FALSE)
    }
    write_table_tsv(enrich_tab, "module_enrichment.tsv", "T10_module_enrichment",
      "模块基因富集表（clusterProfiler::enricher）",
      sprintf("使用 ctx 提供的 gene_sets（共 %d 个基因集）对各模块基因做超几何富集（clusterProfiler::enricher，未按显著性过滤，共 %d 行）；使用基因标识：%s。",
              length(unique(term2gene$term)), nrow(enrich_tab), if (use_names) "gene_name" else "gene_id"))
    enrich_note <- sprintf("已用 clusterProfiler::enricher 对 %d 个模块基因集做富集，共 %d 行结果。",
                           length(modules), nrow(enrich_tab))
    if (nrow(enrich_tab) > 0) {
      top_enr <- do.call(rbind, lapply(split(enrich_tab, enrich_tab$module_label), function(d) {
        d <- d[order(d$p_value, d$term), , drop = FALSE]
        head(d, 10)
      }))
      top_enr$neglogp <- -log10(pmax(top_enr$p_value, .Machine$double.xmin))
      top_enr$label <- paste(top_enr$module_label, top_enr$term, sep = ": ")
      top_enr <- top_enr[order(top_enr$neglogp, top_enr$label), , drop = FALSE]
      top_enr$label <- factor(top_enr$label, levels = unique(top_enr$label))
      p10 <- ggplot2::ggplot(top_enr, ggplot2::aes(x = neglogp, y = label, fill = module)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::scale_fill_manual(values = mod_colors, name = "Module") +
        ggplot2::labs(x = "-log10(p value)", y = NULL,
                      title = "Module gene-set enrichment (top terms per module)",
                      subtitle = sprintf("%d terms; clusterProfiler::enricher", nrow(top_enr))) +
        theme_omics()
      save_ggplot(p10, "W10_module_enrichment", "模块基因富集（前通路）",
        sprintf("每个模块 p 值最小的前 10 个基因集富集结果（共展示 %d 条）；数据来自 gene_sets 富集表。", nrow(top_enr)),
        "横轴为 -log10(p)；纵轴每个标签是“模块: 基因集”；柱子越长说明该模块越富集该基因集。",
        "clusterProfiler::enricher (hypergeometric, BH)",
        list(n_terms = nrow(top_enr)), nrow(top_enr), "hypergeometric enrichment",
        max(6, min(12, 0.65 * length(unique(top_enr$label)) + 4)), 5)
    }
  } else {
    enrich_note <- "gene_sets.gmt 为空或无法解析，已跳过模块富集。"
  }
}
notes <- c(notes, enrich_note)

# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------
summary_info <- list(
  n_samples = n_samples,
  n_genes_input = n_input_genes,
  n_variable_genes = n_variable_genes,
  n_genes_selected = n_selected,
  max_genes = max_genes,
  n_modules = length(modules),
  modules = modules,
  module_sizes = as.list(mod_sizes),
  n_grey_genes = n_grey,
  network_type = network_type,
  cor_type = cor_type,
  power = power,
  power_estimated = is.na(override_power) && !is.null(sft$powerEstimate) && is.finite(sft$powerEstimate),
  r2_at_power = r2_pw,
  mean_connectivity_at_power = mean_conn_pw,
  min_module_size = min_module_size,
  merge_cut_height = merge_cut_height,
  deep_split = deep_split,
  traits = colnames(trait_mat),
  primary_trait = primary_trait,
  seed = seed,
  enrichment_ran = enrichment_ran,
  enrichment_note = enrich_note,
  deg_intersection_note = deg_note,
  n_figures = length(manifest_figs),
  n_tables = length(manifest_tabs),
  notes = as.list(notes)
)
manifest <- list(
  family = "wgcna",
  schema = "omicsflow.wgcna/1",
  summary = summary_info,
  figures = manifest_figs,
  tables = manifest_tabs
)
write_json(manifest, file.path(out_dir, "manifest.json"), auto_unbox = TRUE,
           pretty = TRUE, digits = 10, na = "null")
cat(sprintf("[done] WGCNA: %d figures, %d tables -> %s\n",
            length(manifest_figs), length(manifest_tabs), out_dir))
