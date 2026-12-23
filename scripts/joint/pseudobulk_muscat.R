#!/usr/bin/env Rscript
# J2 muscat pseudo-bulk differential expression: E-MTAB-5061 quality-OK major-type cells,
# aggregated by cell type x donor, T2D vs Normal per cell type (edgeR via muscat::pbDS).
# Pre-registered in docs/JOINT_RULES.md §6.5 (written before running).
# Usage: Rscript --vanilla scripts/joint/pseudobulk_muscat.R --raw-dir <raw> --out-dir <pkg> --work-dir <work>

source(file.path("scripts", "joint", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
raw_dir <- parse_arg(args, "--raw-dir")
out_dir <- parse_arg(args, "--out-dir")
work_dir <- parse_arg(args, "--work-dir")
if (is.null(raw_dir) || is.null(out_dir) || is.null(work_dir)) {
  stop("usage: pseudobulk_muscat.R --raw-dir <> --out-dir <> --work-dir <>")
}
reference <- parse_arg(args, "--reference", "Normal")
target <- setdiff(c("Normal", "T2D"), reference)
stopifnot(length(target) == 1)
joint_lib_paths()
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(muscat)
})

level_dir <- file.path(out_dir, "05.PseudobulkDE")
dir.create(level_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()

x <- load_ok_major_counts(raw_dir, work_dir)
mat <- filter_reference_genes(x$counts)
meta <- x$meta
stopifnot(identical(colnames(mat), meta$cell_id))
meta$group_id <- ifelse(grepl("diabetes", meta$disease), "T2D", "Normal")

# donor x cell-type design table (before muscat filtering); each donor belongs to one group
tab <- as.data.frame(table(individual = meta$individual,
                           cell_type = factor(meta$cell_type, levels = CELL_TYPES)),
                     stringsAsFactors = FALSE)
names(tab) <- c("donor", "cell_type", "n_cells")
dg <- unique(meta[, c("individual", "group_id")])
names(dg) <- c("donor", "group")
tab <- merge(tab, dg, by = "donor", all.x = TRUE)
tab <- tab[tab$n_cells > 0, , drop = FALSE]
tab$retained_min_cells_3 <- tab$n_cells >= 3L
tab <- tab[order(tab$cell_type, tab$donor), c("cell_type", "donor", "group", "n_cells", "retained_min_cells_3")]
write_tsv(tab, file.path(level_dir, "pseudobulk_design.tsv"))

sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat))
cd <- data.frame(
  cluster_id = factor(meta$cell_type, levels = CELL_TYPES),
  sample_id = factor(meta$individual),
  group_id = factor(meta$group_id, levels = c(reference, target)),
  row.names = meta$cell_id, stringsAsFactors = FALSE
)
SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
sce <- muscat::prepSCE(sce, kid = "cluster_id", sid = "sample_id", gid = "group_id", drop = FALSE)
cat("cells:", paste(dim(sce), collapse = " x "), "; groups:",
    paste(names(table(cd$group_id)), table(cd$group_id), sep = "=", collapse = ", "), "\n")

pb <- muscat::aggregateData(sce, assay = "counts", by = c("cluster_id", "sample_id"),
                            fun = "sum", verbose = FALSE)
cat("pseudo-bulk sheets:", paste(assayNames(pb), collapse = ","), "\n")
design <- model.matrix(~ group_id, data = as.data.frame(SummarizedExperiment::colData(pb)))
cat("design columns:", paste(colnames(design), collapse = ","), "; rows:", nrow(design), "\n")

t1 <- Sys.time()
res <- muscat::pbDS(pb, method = "edgeR", design = design, coef = 2, min_cells = 3,
                    filter = "both", verbose = FALSE)
ds_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
tab_names <- names(res$table)
cat("pbDS return table contrasts:", paste(tab_names, collapse = ","), "\n")
tabs_by_cluster <- res$table[[1]]
cat("pbDS returned clusters:", paste(names(tabs_by_cluster), collapse = ","), "\n")

# Combine per-cluster DE tables (res$table is contrast -> cluster -> data.frame)
de_rows <- list()
retained_samples <- list()
for (ct in names(tabs_by_cluster)) {
  df <- as.data.frame(tabs_by_cluster[[ct]])
  if (!"gene" %in% names(df)) df$gene <- rownames(df)
  df$cell_type <- ct
  first <- c("cell_type", "gene")
  df <- df[, c(first, setdiff(names(df), first)), drop = FALSE]
  de_rows[[ct]] <- df
  # retained pseudo-bulk samples after muscat filtering (from stored DGEList)
  if (!is.null(res$data[[ct]]) && !is.null(res$data[[ct]]$samples)) {
    samples_ct <- rownames(res$data[[ct]]$samples)
  } else {
    samples_ct <- character(0)
  }
  retained_samples[[ct]] <- samples_ct
  cat(ct, ": genes", nrow(df), "samples", length(samples_ct),
      paste(samples_ct, collapse = ","), "\n")
}
de_all <- do.call(rbind, de_rows)
write_tsv(de_all, file.path(level_dir, "muscat_de_all.tsv"))

# Write post-filter sample design
post <- do.call(rbind, lapply(CELL_TYPES, function(ct) {
  samples_ct <- retained_samples[[ct]]
  if (length(samples_ct) == 0) return(NULL)
  sub <- tab[tab$cell_type == ct & tab$donor %in% samples_ct, c("cell_type", "donor", "group", "n_cells"), drop = FALSE]
  sub$cell_type <- as.character(sub$cell_type)
  sub
}))
write_tsv(post, file.path(level_dir, "pseudobulk_design_retained.tsv"))

adj_cols <- setdiff(grep("adj|fdr|FDR", names(de_all), value = TRUE), character(0))
cat("adjusted p-value columns:", paste(adj_cols, collapse = ","), "\n")
per_type <- list()
for (ct in CELL_TYPES) {
  sub <- de_all[de_all$cell_type == ct, , drop = FALSE]
  adj <- if ("p_adj.loc" %in% names(sub)) sub$p_adj.loc else if ("p_adj" %in% names(sub)) sub$p_adj else NULL
  n_sig <- if (is.null(adj)) NA_integer_ else as.integer(sum(adj < 0.05, na.rm = TRUE))
  n_up <- if (is.null(adj)) NA_integer_ else as.integer(sum(adj < 0.05 & sub$logFC > 0, na.rm = TRUE))
  n_down <- if (is.null(adj)) NA_integer_ else as.integer(sum(adj < 0.05 & sub$logFC < 0, na.rm = TRUE))
  per_type[[ct]] <- list(
    n_genes_tested = nrow(sub), n_significant = n_sig, up = n_up, down = n_down,
    n_samples_retained = length(retained_samples[[ct]]),
    retained_samples = as.character(retained_samples[[ct]])
  )
}
run_info <- list(
  schema = "omicsflow.joint.pseudobulk_run/1",
  contrast = list(reference = reference, target = target),
  input = list(
    cells = ncol(sce), genes = nrow(sce),
    cells_per_type = as.list(table(factor(meta$cell_type, levels = CELL_TYPES))),
    donors = sort(unique(meta$individual)),
    groups = as.list(table(meta$group_id))
  ),
  aggregation = "muscat::aggregateData(assay='counts', by=c('cluster_id','sample_id'), fun='sum')",
  de = list(method = "muscat::pbDS(method='edgeR', design=~group_id, coef=2, min_cells=3, filter='both')",
            min_cells = 3, filter = "both", alpha = 0.05,
            adjusted_p_column = if ("p_adj.loc" %in% names(de_all)) "p_adj.loc" else if ("p_adj" %in% names(de_all)) "p_adj" else NA_character_,
            result_columns = names(de_all)),
  per_cell_type = per_type,
  versions = list(R = paste(R.version$major, R.version$minor, sep = "."),
                  muscat = as.character(packageVersion("muscat")),
                  edgeR = as.character(packageVersion("edgeR"))),
  timing = list(pbds_seconds = round(ds_sec, 2),
                total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))
)
jsonlite::write_json(run_info, file.path(level_dir, "pseudobulk_run.json"),
                     auto_unbox = TRUE, pretty = TRUE, digits = 12)
cat("pseudobulk_muscat.R OK\n")
