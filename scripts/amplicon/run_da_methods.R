#!/usr/bin/env Rscript
# 16S 差异丰度：四个方法各自独立跑一遍，输出统一格式的 TSV。
# 由 omicsflow/amplicon.py 调用；阈值与参数见 docs/AMPLICON_RULES.md（预登记）。
# 输出（<out>/）：
#   ancombc.tsv, maaslin2.tsv, linda.tsv, aldex2.tsv
#   统一列：feature_id, effect, pvalue, qvalue, method
#   失败的 method 会写 <method>.error.txt，不中断其它方法。

suppressPackageStartupMessages({
  library(ANCOMBC)
  library(Maaslin2)
  library(MicrobiomeStat)
  library(ALDEx2)
})

parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (startsWith(key, "--")) {
      out[[substring(key, 3)]] <- argv[[i + 1]]
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  out
}

a <- parse_args(commandArgs(trailingOnly = TRUE))
table_path <- a[["table"]]
obs_path <- a[["observations"]]
group_col <- if (!is.null(a[["group-column"]])) a[["group-column"]] else "group"
ref <- a[["reference"]]
target <- a[["target"]]
out_dir <- a[["out"]]
seed <- if (!is.null(a[["seed"]])) as.integer(a[["seed"]]) else 123L
alpha <- if (!is.null(a[["alpha"]])) as.numeric(a[["alpha"]]) else 0.10

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tab <- read.delim(table_path, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(obs_path, check.names = FALSE, stringsAsFactors = FALSE)
sample_col <- if ("sample" %in% names(meta)) "sample" else names(meta)[1]
rownames(meta) <- as.character(meta[[sample_col]])
keep <- meta[[group_col]] %in% c(ref, target)
meta <- meta[keep, , drop = FALSE]
meta$group <- factor(as.character(meta[[group_col]]), levels = c(ref, target))
meta <- meta[!is.na(meta$group), , drop = FALSE]
samples <- rownames(meta)
counts <- as.matrix(tab[, samples, drop = FALSE])
storage.mode(counts) <- "numeric"
rownames(counts) <- as.character(tab$feature_id)
counts[is.na(counts)] <- 0

write_method <- function(name, df) {
  df <- data.frame(
    feature_id = as.character(df$feature_id),
    effect = as.numeric(df$effect),
    pvalue = as.numeric(df$pvalue),
    qvalue = as.numeric(df$qvalue),
    method = name,
    stringsAsFactors = FALSE
  )
  write.table(df, file = file.path(out_dir, paste0(name, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

run_one <- function(name, fn) {
  ok <- tryCatch({
    df <- fn()
    write_method(name, df)
    TRUE
  }, error = function(e) {
    writeLines(conditionMessage(e), file.path(out_dir, paste0(name, ".error.txt")))
    FALSE
  })
  invisible(ok)
}

# 1) ANCOM-BC2 ---------------------------------------------------------------
run_one("ancombc", function() {
  set.seed(seed)
  invisible(capture.output(
    res <- ancombc2(data = counts, taxa_are_rows = TRUE, meta_data = meta,
                    fix_formula = "group", group = "group", p_adj_method = "BH",
                    alpha = alpha, pseudo_sens = FALSE, struc_zero = FALSE,
                    verbose = FALSE)
  ))
  r <- res$res
  data.frame(feature_id = r$taxon,
             effect = r[[paste0("lfc_group", target)]],
             pvalue = r[[paste0("p_group", target)]],
             qvalue = r[[paste0("q_group", target)]],
             stringsAsFactors = FALSE)
})

# 2) MaAsLin2 -----------------------------------------------------------------
run_one("maaslin2", function() {
  set.seed(seed)
  sub <- file.path(out_dir, "maaslin2_tmp")
  dir.create(sub, showWarnings = FALSE, recursive = TRUE)
  md <- data.frame(group = meta$group, row.names = rownames(meta))
  logs <- capture.output(
    invisible(Maaslin2(input_data = as.data.frame(t(counts)),
                       input_metadata = md,
                       output = sub,
                       fixed_effects = "group",
                       reference = paste0("group,", ref),
                       normalization = "CLR",
                       transform = "NONE",
                       analysis_method = "LM",
                       max_significance = alpha,
                       cores = 1,
                       plot_heatmap = FALSE, plot_scatter = FALSE,
                       save_models = FALSE, save_scatter = FALSE))
  )
  writeLines(logs, file.path(out_dir, "maaslin2.log"))
  r <- read.delim(file.path(sub, "all_results.tsv"), stringsAsFactors = FALSE)
  r <- r[r$metadata == "group" & r$value == target, , drop = FALSE]
  data.frame(feature_id = r$feature, effect = r$coef,
             pvalue = r$pval, qvalue = r$qval, stringsAsFactors = FALSE)
})

# 3) LinDA (MicrobiomeStat) ---------------------------------------------------
run_one("linda", function() {
  set.seed(seed)
  md <- data.frame(group = meta$group, row.names = rownames(meta))
  invisible(capture.output(
    res <- linda(feature.dat = counts, meta.dat = md, formula = "~ group",
                 alpha = alpha, prev.filter = 0, mean.abund.filter = 0,
                 n.cores = 1, verbose = FALSE)
  ))
  nm <- grep(paste0("^group", target, "$"), names(res$output), value = TRUE)
  if (length(nm) == 0) nm <- grep("^group", names(res$output), value = TRUE)
  r <- res$output[[nm[[1]]]]
  data.frame(feature_id = rownames(r), effect = r$log2FoldChange,
             pvalue = r$pvalue, qvalue = r$padj, stringsAsFactors = FALSE)
})

# 4) ALDEx2 -------------------------------------------------------------------
run_one("aldex2", function() {
  set.seed(seed)
  invisible(capture.output(
    res <- aldex(counts, conditions = as.character(meta$group), mc.samples = 128,
                 test = "t", effect = TRUE, include.sample.summary = FALSE,
                 denom = "all", verbose = FALSE)
  ))
  # ALDEx2 的 diff.btw = 字母序第二组 - 第一组；本脚本统一约定 effect = target - reference。
  # 字母序第一组若是 reference，则 diff.btw 已是 target - reference；否则符号相反，必须取负。
  # （修复前：reference=AFR、target=AAM 时 ALDEx2 方向与其余三法相反的比例为 91%。）
  aldex_first <- levels(as.factor(as.character(meta$group)))[1]
  aldex_sign <- if (identical(aldex_first, as.character(ref))) 1 else -1
  data.frame(feature_id = rownames(res), effect = aldex_sign * res$diff.btw,
             pvalue = res$we.ep, qvalue = res$we.eBH, stringsAsFactors = FALSE)
})

cat("done\n")