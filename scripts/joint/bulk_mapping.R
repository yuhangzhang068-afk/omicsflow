#!/usr/bin/env Rscript
# J2 bulk differential expression + healthy-reference cell-type markers + decoupleR mapping.
# Pre-registered in docs/JOINT_RULES.md §6.2-6.4 (written before running).
# Usage: Rscript --vanilla scripts/joint/bulk_mapping.R --raw-dir <raw> --out-dir <pkg> --work-dir <work>

source(file.path("scripts", "joint", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
raw_dir <- parse_arg(args, "--raw-dir")
out_dir <- parse_arg(args, "--out-dir")
work_dir <- parse_arg(args, "--work-dir")
if (is.null(raw_dir) || is.null(out_dir) || is.null(work_dir)) {
  stop("usage: bulk_mapping.R --raw-dir <> --out-dir <> --work-dir <>")
}
reference <- parse_arg(args, "--reference", "Normal")
target <- setdiff(c("Normal", "T2D"), reference)
stopifnot(length(target) == 1)
contrast_name <- paste0(target, "_vs_", reference)
joint_lib_paths()
suppressPackageStartupMessages({
  library(Biobase)
  library(edgeR)
  library(limma)
  library(SingleCellExperiment)
  library(scuttle)
  library(scran)
  library(decoupleR)
})

level_dir <- file.path(out_dir, "04.BulkCellMapping")
dir.create(level_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()

# ---------------- bulk limma-voom (GSE50244, target vs reference) ----------------
bulk <- readRDS(file.path(raw_dir, "GSE50244bulkeset.rds"))
bulk.mtx <- Biobase::exprs(bulk)
pd <- Biobase::pData(bulk)
group <- ifelse(is.na(pd$hba1c), NA, ifelse(pd$hba1c > 6.5, "T2D", "Normal"))
keep <- !is.na(group)
counts <- bulk.mtx[, keep, drop = FALSE]
grp <- factor(group[keep], levels = c(reference, target))
design <- model.matrix(~ grp)
colnames(design) <- c("Intercept", contrast_name)
cat("bulk DE:", nrow(counts), "genes x", ncol(counts), "samples;",
    paste(names(table(grp)), table(grp), sep = "=", collapse = ", "), "\n")

t1 <- Sys.time()
y <- edgeR::DGEList(counts = counts, group = grp)
keep_expr <- edgeR::filterByExpr(y, design = design)
y <- y[keep_expr, , keep.lib.sizes = FALSE]
y <- edgeR::calcNormFactors(y)
v <- limma::voom(y, design)
fit <- limma::lmFit(v, design)
fit <- limma::eBayes(fit)
tt <- limma::topTable(fit, coef = contrast_name, number = Inf, sort.by = "none")
tt$gene <- rownames(tt)
tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
write_tsv(tt, file.path(level_dir, "bulk_de_limma_voom.tsv"))
bulk_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
n_sig <- sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
n_up <- sum(tt$adj.P.Val < 0.05 & tt$logFC > 0, na.rm = TRUE)
n_down <- sum(tt$adj.P.Val < 0.05 & tt$logFC < 0, na.rm = TRUE)
n_sig_strict <- sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5, na.rm = TRUE)
cat("limma-voom genes tested:", nrow(tt), "significant (BH<0.05):", n_sig,
    "(up", n_up, "down", n_down, "); strict:", n_sig_strict, ";",
    round(bulk_sec, 2), "s\n")

# Deduplicate symbols for decoupleR (keep largest |t|; ties keep first occurrence)
tt_finite <- tt[is.finite(tt$t) & !is.na(tt$gene), , drop = FALSE]
ord <- order(-abs(tt_finite$t))
tt_sorted <- tt_finite[ord, , drop = FALSE]
dup <- duplicated(tt_sorted$gene)
dup_removed <- sum(dup)
tt_map <- tt_sorted[!dup, , drop = FALSE]
mat <- matrix(tt_map$t, ncol = 1,
              dimnames = list(as.character(tt_map$gene), contrast_name))
cat("decoupleR input matrix:", nrow(mat), "unique genes x 1 contrast; duplicate symbols removed:",
    dup_removed, "\n")

# ---------------- cell-type markers from healthy E-MTAB-5061 cells ----------------
t2 <- Sys.time()
x <- load_ok_major_counts(raw_dir, work_dir)
mat_all <- filter_reference_genes(x$counts)
healthy <- x$meta$disease == "normal"
mat_h <- mat_all[, healthy, drop = FALSE]
cid <- x$meta$cell_id[healthy]
colnames(mat_h) <- cid
sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat_h))
cd <- data.frame(cluster_id = factor(x$meta$cell_type[healthy], levels = CELL_TYPES),
                 row.names = cid, stringsAsFactors = FALSE)
SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
sce <- scuttle::logNormCounts(sce)
marker_res <- suppressWarnings(scran::scoreMarkers(sce, groups = SummarizedExperiment::colData(sce)$cluster_id, lfc = 0))
marker_cols <- colnames(as.data.frame(marker_res[[1]]))
cat("scoreMarkers columns:", paste(marker_cols, collapse = ","), "\n")
marker_rows <- lapply(CELL_TYPES, function(ct) {
  df <- as.data.frame(marker_res[[ct]])
  df$gene <- rownames(df)
  df <- df[is.finite(df$mean.logFC.cohen) & df$mean.logFC.cohen > 0, , drop = FALSE]
  df <- df[order(-df$mean.logFC.cohen, df$gene), , drop = FALSE]
  df <- head(df, 100L)
  data.frame(
    cell_type = ct,
    rank = seq_len(nrow(df)),
    gene = df$gene,
    cohen_d = df$mean.logFC.cohen,
    auc = df$mean.AUC,
    self_average = df$self.average,
    other_average = df$other.average,
    self_detected = df$self.detected,
    other_detected = df$other.detected,
    stringsAsFactors = FALSE
  )
})
markers <- do.call(rbind, marker_rows)
write_tsv(markers, file.path(level_dir, "cell_type_markers.tsv"))
markers_per_type <- as.list(as.integer(table(factor(markers$cell_type, levels = CELL_TYPES))))
names(markers_per_type) <- CELL_TYPES
cat("markers:", paste(names(markers_per_type), unlist(markers_per_type), sep = "=", collapse = ", "), "\n")

# ---------------- decoupleR ULM: bulk t -> marker activity ----------------
t3 <- Sys.time()
network <- data.frame(source = markers$cell_type, target = markers$gene, mor = 1,
                      stringsAsFactors = FALSE)
act <- decoupleR::run_ulm(mat, network, .source = "source", .target = "target",
                          .mor = "mor", minsize = 5)
act <- as.data.frame(act)
act <- act[, c("statistic", "source", "condition", "score", "p_value")]
act$source <- factor(act$source, levels = CELL_TYPES)
act <- act[order(act$source), , drop = FALSE]
act$source <- as.character(act$source)
write_tsv(act, file.path(level_dir, "decoupler_celltype_activity.tsv"))
dec_sec <- as.numeric(difftime(Sys.time(), t3, units = "secs"))
marker_sec <- as.numeric(difftime(Sys.time(), t2, units = "secs")) - dec_sec
cat("decoupleR ulm:\n")
print(act)

score_by_type <- as.list(act$score)
names(score_by_type) <- act$source
p_by_type <- as.list(act$p_value)
names(p_by_type) <- act$source

run_info <- list(
  schema = "omicsflow.joint.bulk_mapping_run/1",
  contrast = list(reference = reference, target = target),
  bulk = list(
    input_genes = nrow(counts), input_samples = ncol(counts),
    n_normal = as.integer(sum(grp == "Normal")), n_t2d = as.integer(sum(grp == "T2D")),
    excluded_missing_hba1c = as.integer(sum(is.na(group))),
    genes_tested = nrow(tt),
    significant_bh_0.05 = as.integer(n_sig),
    up = as.integer(n_up), down = as.integer(n_down),
    significant_bh_0.05_abs_logfc_gt_0.5 = as.integer(n_sig_strict),
    duplicate_symbols_removed_for_decoupler = as.integer(dup_removed),
    decoupler_input_genes = nrow(mat)
  ),
  markers = list(
    reference = "E-MTAB-5061 healthy quality-OK major-type cells",
    n_cells = as.integer(ncol(mat_h)), n_genes = as.integer(nrow(mat_h)),
    method = "scuttle::logNormCounts + scran::scoreMarkers (mean.logFC.cohen > 0, top 100 per cell type)",
    score_markers_columns = as.character(marker_cols),
    per_cell_type = markers_per_type
  ),
  decoupler = list(
    statistic = "ulm", network_edges = nrow(network),
    scores = score_by_type, p_values = p_by_type
  ),
  versions = list(
    R = paste(R.version$major, R.version$minor, sep = "."),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR")),
    scran = as.character(packageVersion("scran")),
    scuttle = as.character(packageVersion("scuttle")),
    decoupleR = as.character(packageVersion("decoupleR"))
  ),
  timing = list(bulk_de_seconds = round(bulk_sec, 2),
                marker_seconds = round(max(marker_sec, 0), 2),
                decoupler_seconds = round(dec_sec, 2),
                total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))
)
jsonlite::write_json(run_info, file.path(level_dir, "bulk_mapping_run.json"),
                     auto_unbox = TRUE, pretty = TRUE, digits = 12)
cat("bulk_mapping.R OK\n")
