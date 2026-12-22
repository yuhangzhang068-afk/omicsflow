#!/usr/bin/env Rscript
# J1 known-truth benchmark (pre-registered in docs/JOINT_RULES.md):
#   - test cells: quality-OK T2D cells of the 6 major types (disjoint from healthy reference)
#   - N = 50 pseudo-bulks, seed 123, n_total ~ U{40..80}, p ~ Dirichlet(1..1)
#   - sum raw counts of sampled cells -> pseudo-bulk counts -> MuSiC + BisqueRNA
# Usage: Rscript --vanilla scripts/joint/known_truth.R --raw-dir <raw> --out-dir <pkg> --work-dir <work>

args <- commandArgs(trailingOnly = TRUE)
source(file.path("scripts", "joint", "common.R"))
raw_dir <- parse_arg(args, "--raw-dir")
out_dir <- parse_arg(args, "--out-dir")
work_dir <- parse_arg(args, "--work-dir")
seed <- as.integer(parse_arg(args, "--seed", "123"))
if (is.null(raw_dir) || is.null(out_dir) || is.null(work_dir)) {
  stop("usage: known_truth.R --raw-dir <> --out-dir <> --work-dir <> [--seed 123]")
}
joint_lib_paths()
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(Biobase)
  library(MuSiC)
  library(BisqueRNA)
})

level_dir <- file.path(out_dir, "03.KnownTruth")
dir.create(level_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()

x <- load_ok_major_counts(raw_dir, work_dir)
sce <- readRDS(file.path(work_dir, "reference_sce.rds"))
sc_eset <- readRDS(file.path(work_dir, "reference_eset.rds"))
mat <- filter_reference_genes(x$counts)
stopifnot(identical(rownames(mat), rownames(sce)))

t2d <- grepl("diabetes", x$meta$disease)
mat_t2d <- mat[, t2d, drop = FALSE]
meta_t2d <- x$meta[t2d, , drop = FALSE]
pool_counts <- as.list(table(factor(meta_t2d$cell_type, levels = CELL_TYPES)))
cat("T2D test cell pool:", ncol(mat_t2d), "cells;",
    paste(CELL_TYPES, unlist(pool_counts), sep = "=", collapse = ", "), "\n")

N <- 50L
set.seed(seed)
truth <- matrix(0, nrow = N, ncol = length(CELL_TYPES),
                dimnames = list(sprintf("PB%02d", seq_len(N)), CELL_TYPES))
pb <- matrix(0, nrow = nrow(mat_t2d), ncol = N, dimnames = list(rownames(mat_t2d), rownames(truth)))
n_totals <- integer(N)
type_idx <- lapply(CELL_TYPES, function(ct) which(meta_t2d$cell_type == ct))
names(type_idx) <- CELL_TYPES

for (i in seq_len(N)) {
  n_total <- sample(40:80, 1L)
  p <- rgamma(length(CELL_TYPES), 1, 1)
  p <- p / sum(p)
  nc <- as.vector(rmultinom(1L, n_total, p))
  n_totals[i] <- n_total
  truth[i, ] <- nc / n_total
  sel <- integer(0)
  for (j in seq_along(CELL_TYPES)) {
    if (nc[j] > 0) sel <- c(sel, sample(type_idx[[j]], nc[j], replace = TRUE))
  }
  pb[, i] <- rowSums(mat_t2d[, sel, drop = FALSE])
}
storage.mode(pb) <- "numeric"
cat("generated", N, "pseudo-bulks; total cells range", min(n_totals), "-", max(n_totals),
    "; library size range", paste(range(colSums(pb)), collapse = "-"), "\n")

# --- MuSiC on pseudo-bulks ---
t1 <- Sys.time()
res <- MuSiC::music_prop(bulk.mtx = pb, sc.sce = sce, clusters = "cellType", samples = "sampleID",
                         select.ct = CELL_TYPES, verbose = FALSE)
music_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
music <- res$Est.prop.weighted[rownames(truth), CELL_TYPES, drop = FALSE]
music_nnls <- res$Est.prop.allgene[rownames(truth), CELL_TYPES, drop = FALSE]
cat("MuSiC on pseudo-bulks:", round(music_sec, 2), "s\n")

# --- BisqueRNA on pseudo-bulks ---
t2 <- Sys.time()
pb_eset <- Biobase::ExpressionSet(assayData = pb)
Biobase::pData(pb_eset) <- data.frame(sampleID = colnames(pb), row.names = colnames(pb),
                                      stringsAsFactors = FALSE)
bres <- BisqueRNA::ReferenceBasedDecomposition(
  bulk.eset = pb_eset, sc.eset = sc_eset, cell.types = "cellType",
  subject.names = "SubjectName", use.overlap = FALSE, verbose = FALSE, old.cpm = TRUE
)
bisque_sec <- as.numeric(difftime(Sys.time(), t2, units = "secs"))
bisque <- t(bres$bulk.props)[rownames(truth), CELL_TYPES, drop = FALSE]
cat("BisqueRNA on pseudo-bulks:", round(bisque_sec, 2), "s\n")

long <- do.call(rbind, lapply(rownames(truth), function(s) {
  data.frame(
    pseudo_bulk = s,
    cell_type = CELL_TYPES,
    true_proportion = as.numeric(truth[s, ]),
    music_proportion = as.numeric(music[s, ]),
    music_nnls_proportion = as.numeric(music_nnls[s, ]),
    bisque_proportion = as.numeric(bisque[s, ]),
    stringsAsFactors = FALSE
  )
}))
write_tsv(long, file.path(level_dir, "known_truth_proportions.tsv"))
write_tsv(data.frame(pseudo_bulk = rownames(truth), n_total_cells = n_totals,
                     library_size = as.numeric(colSums(pb))),
          file.path(level_dir, "known_truth_pseudo_bulks.tsv"))

run_info <- list(
  schema = "omicsflow.joint.known_truth_run/1",
  seed = seed, n_pseudo_bulks = N,
  test_cell_pool = list(source = "E-MTAB-5061 T2D quality-OK major-type cells",
                        n_cells = ncol(mat_t2d), per_type = pool_counts),
  n_total_cells_min = min(n_totals), n_total_cells_max = max(n_totals),
  library_size_min = min(colSums(pb)), library_size_max = max(colSums(pb)),
  music_seconds = round(music_sec, 2), bisque_seconds = round(bisque_sec, 2),
  music_version = as.character(packageVersion("MuSiC")),
  bisque_version = as.character(packageVersion("BisqueRNA")),
  total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
)
jsonlite::write_json(run_info, file.path(level_dir, "known_truth_run.json"), auto_unbox = TRUE, pretty = TRUE)
cat("known_truth.R OK\n")
