#!/usr/bin/env Rscript
# Independent R reference for the deep enrichment module:
#   * ORA  : clusterProfiler::enricher (hypergeometric, BH)
#   * GSEA : fgsea::fgseaMultilevel (ranked by the Wald statistic)
# Usage:
#   Rscript scripts/references/rnaseq_enrichment_ref.R \
#     --differential diff.tsv --gmt sets.gmt --out ref_dir \
#     [--alpha 0.05] [--lfc 1] [--min-size 10] [--max-size 500] [--seed 123]
# Writes ora_up.tsv, ora_down.tsv, gsea.tsv and meta.json into --out.

suppressWarnings(suppressMessages({
  library(clusterProfiler)
  library(fgsea)
}))

parse_args <- function(argv) {
  opts <- list(differential = NULL, gmt = NULL, out = NULL, alpha = 0.05,
               lfc = 1, min_size = 10, max_size = 500, seed = 123)
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (key == "--differential") { opts$differential <- argv[[i + 1]]; i <- i + 2 }
    else if (key == "--gmt") { opts$gmt <- argv[[i + 1]]; i <- i + 2 }
    else if (key == "--out") { opts$out <- argv[[i + 1]]; i <- i + 2 }
    else if (key == "--alpha") { opts$alpha <- as.numeric(argv[[i + 1]]); i <- i + 2 }
    else if (key == "--lfc") { opts$lfc <- as.numeric(argv[[i + 1]]); i <- i + 2 }
    else if (key == "--min-size") { opts$min_size <- as.integer(argv[[i + 1]]); i <- i + 2 }
    else if (key == "--max-size") { opts$max_size <- as.integer(argv[[i + 1]]); i <- i + 2 }
    else if (key == "--seed") { opts$seed <- as.integer(argv[[i + 1]]); i <- i + 2 }
    else stop(paste("unknown argument:", key))
  }
  if (is.null(opts$differential) || is.null(opts$gmt) || is.null(opts$out)) {
    stop("--differential, --gmt and --out are required")
  }
  opts
}

read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  out <- list()
  for (line in lines) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) next
    genes <- unique(parts[3:length(parts)])
    genes <- genes[nzchar(genes)]
    if (nzchar(parts[1]) && length(genes)) out[[parts[1]]] <- genes
  }
  out
}

write_tsv <- function(df, path, columns) {
  if (is.null(df) || nrow(df) == 0) {
    df <- as.data.frame(setNames(replicate(length(columns), character(0), simplify = FALSE), columns))
  }
  utils::write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

run_ora <- function(query, background, sets, direction, opts) {
  columns <- c("term", "direction", "overlap_count", "query_size", "set_size", "universe_size",
               "gene_ratio", "bg_ratio", "fold_enrichment", "pvalue", "padj", "overlap_genes")
  if (length(query) == 0 || length(background) == 0) {
    return(as.data.frame(setNames(replicate(length(columns), character(0), simplify = FALSE), columns)))
  }
  t2g <- data.frame(
    term = rep(names(sets), lengths(sets)),
    gene = unlist(sets, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  res <- tryCatch(
    clusterProfiler::enricher(
      query, universe = background, TERM2GENE = t2g,
      minGSSize = opts$min_size, maxGSSize = opts$max_size,
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1
    ),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(as.data.frame(setNames(replicate(length(columns), character(0), simplify = FALSE), columns)))
  }
  df <- as.data.frame(res)
  if (nrow(df) == 0) {
    return(as.data.frame(setNames(replicate(length(columns), character(0), simplify = FALSE), columns)))
  }
  parse_ratio <- function(x, index) as.integer(sub(".*/", "", as.character(x[index])))
  out <- data.frame(
    term = as.character(df$ID),
    direction = direction,
    overlap_count = as.integer(df$Count),
    query_size = vapply(as.character(df$GeneRatio), function(s) as.integer(sub("/.*", "", s)), integer(1)),
    set_size = vapply(as.character(df$BgRatio), function(s) as.integer(sub("/.*", "", s)), integer(1)),
    universe_size = vapply(as.character(df$BgRatio), function(s) as.integer(sub(".*/", "", s)), integer(1)),
    gene_ratio = round(as.integer(df$Count) / vapply(as.character(df$GeneRatio), function(s) as.integer(sub("/.*", "", s)), integer(1)), 6),
    bg_ratio = round(vapply(as.character(df$BgRatio), function(s) as.integer(sub("/.*", "", s)), integer(1)) /
                       vapply(as.character(df$BgRatio), function(s) as.integer(sub(".*/", "", s)), integer(1)), 6),
    fold_enrichment = round(as.numeric(df$FoldEnrichment), 6),
    pvalue = as.numeric(df$pvalue),
    padj = as.numeric(df$p.adjust),
    overlap_genes = as.character(df$geneID),
    stringsAsFactors = FALSE
  )
  out[order(out$pvalue, -out$overlap_count, out$term), columns, drop = FALSE]
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)
  table <- utils::read.delim(opts$differential, sep = "\t", stringsAsFactors = FALSE,
                             check.names = FALSE, quote = "")
  required <- c("gene_name", "log2FoldChange", "stat", "padj")
  if (!all(required %in% names(table))) stop("differential table is missing required columns")
  table <- table[!is.na(table$gene_name) & nzchar(as.character(table$gene_name)) &
                   is.finite(table$stat), , drop = FALSE]
  table$gene_name <- as.character(table$gene_name)
  tie_id <- if ("gene_id" %in% names(table)) as.character(table$gene_id) else table$gene_name
  table <- table[order(-abs(table$stat), table$gene_name, tie_id), , drop = FALSE]
  table <- table[!duplicated(table$gene_name), , drop = FALSE]
  background <- unique(table$gene_name)
  ranking_rows <- table[order(-table$stat, table$gene_name), , drop = FALSE]
  ranking <- stats::setNames(as.numeric(ranking_rows$stat), ranking_rows$gene_name)

  valid <- !is.na(table$padj) & !is.na(table$log2FoldChange)
  up <- table$gene_name[valid & table$padj < opts$alpha & table$log2FoldChange >= opts$lfc]
  down <- table$gene_name[valid & table$padj < opts$alpha & table$log2FoldChange <= -opts$lfc]

  sets <- read_gmt(opts$gmt)
  write_tsv(run_ora(up, background, sets, "up", opts), file.path(opts$out, "ora_up.tsv"),
            c("term", "direction", "overlap_count", "query_size", "set_size", "universe_size",
              "gene_ratio", "bg_ratio", "fold_enrichment", "pvalue", "padj", "overlap_genes"))
  write_tsv(run_ora(down, background, sets, "down", opts), file.path(opts$out, "ora_down.tsv"),
            c("term", "direction", "overlap_count", "query_size", "set_size", "universe_size",
              "gene_ratio", "bg_ratio", "fold_enrichment", "pvalue", "padj", "overlap_genes"))

  set.seed(opts$seed)
  gsea <- tryCatch(
    suppressWarnings(suppressMessages(
      fgsea::fgseaMultilevel(
        pathways = sets, stats = ranking,
        minSize = opts$min_size, maxSize = opts$max_size, nproc = 1
      )
    )),
    error = function(e) NULL
  )
  gsea_columns <- c("term", "es", "nes", "pvalue", "padj", "size", "leading_edge")
  if (is.null(gsea) || nrow(gsea) == 0) {
    write_tsv(NULL, file.path(opts$out, "gsea.tsv"), gsea_columns)
  } else {
    gdf <- as.data.frame(gsea)
    out <- data.frame(
      term = as.character(gdf$pathway),
      es = as.numeric(gdf$ES),
      nes = as.numeric(gdf$NES),
      pvalue = as.numeric(gdf$pval),
      padj = as.numeric(gdf$padj),
      size = as.integer(gdf$size),
      leading_edge = vapply(gdf$leadingEdge, function(x) paste(as.character(x), collapse = ";"), character(1)),
      stringsAsFactors = FALSE
    )
    out <- out[order(out$padj, -out$nes, out$term), gsea_columns, drop = FALSE]
    write_tsv(out, file.path(opts$out, "gsea.tsv"), gsea_columns)
  }

  meta <- list(
    method = "clusterProfiler::enricher + fgsea::fgseaMultilevel",
    clusterProfiler = as.character(utils::packageVersion("clusterProfiler")),
    fgsea = as.character(utils::packageVersion("fgsea")),
    alpha = opts$alpha,
    lfc = opts$lfc,
    min_size = opts$min_size,
    max_size = opts$max_size,
    seed = opts$seed,
    n_background = length(background),
    n_up = length(up),
    n_down = length(down),
    n_gene_sets = length(sets)
  )
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(meta, file.path(opts$out, "meta.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  invisible(TRUE)
}

main()
