#!/usr/bin/env Rscript
# J1 deconvolution: build the E-MTAB-5061 healthy reference and run MuSiC (primary) and
# BisqueRNA (secondary) on GSE50244 bulk expression.
# Usage: Rscript --vanilla scripts/joint/deconvolve.R --raw-dir <raw> --out-dir <pkg> --work-dir <work>

source(file.path("scripts", "joint", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
raw_dir <- parse_arg(args, "--raw-dir")
out_dir <- parse_arg(args, "--out-dir")
work_dir <- parse_arg(args, "--work-dir")
if (is.null(raw_dir) || is.null(out_dir) || is.null(work_dir)) {
  stop("usage: deconvolve.R --raw-dir <> --out-dir <> --work-dir <>")
}
joint_lib_paths()
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(Biobase)
  library(MuSiC)
  library(BisqueRNA)
})

level_dir <- file.path(out_dir, "02.Deconvolution")
dir.create(level_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

t0 <- Sys.time()
x <- load_ok_major_counts(raw_dir, work_dir)
sce <- build_reference_sce(x$counts, x$meta)
saveRDS(sce, file.path(work_dir, "reference_sce.rds"))
sc_eset <- build_reference_eset(x$counts, x$meta)
saveRDS(sc_eset, file.path(work_dir, "reference_eset.rds"))

bulk <- readRDS(file.path(raw_dir, "GSE50244bulkeset.rds"))
bulk.mtx <- Biobase::exprs(bulk)
cat("bulk:", paste(dim(bulk.mtx), collapse = "x"), "\n")
pd <- Biobase::pData(bulk)
meta_out <- data.frame(
  sample = colnames(bulk.mtx),
  sampleID = pd$sampleID,
  SubjectName = pd$SubjectName,
  age = pd$age,
  bmi = pd$bmi,
  hba1c = pd$hba1c,
  gender = pd$gender,
  tissue = pd$tissue,
  disease_group = ifelse(is.na(pd$hba1c), NA, ifelse(pd$hba1c > 6.5, "T2D", "Normal")),
  stringsAsFactors = FALSE
)
write_tsv(meta_out, file.path(level_dir, "sample_metadata.tsv"))

# --- MuSiC primary ---
t1 <- Sys.time()
res <- MuSiC::music_prop(
  bulk.mtx = bulk.mtx, sc.sce = sce, clusters = "cellType", samples = "sampleID",
  select.ct = CELL_TYPES, verbose = FALSE
)
music_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
prop <- res$Est.prop.weighted
nnls <- res$Est.prop.allgene
prop_df <- data.frame(sample = rownames(prop), prop, check.names = FALSE)
write_tsv(prop_df, file.path(level_dir, "music_proportions.tsv"))
nnls_df <- data.frame(sample = rownames(nnls), nnls, check.names = FALSE)
write_tsv(nnls_df, file.path(level_dir, "music_proportions_nnls.tsv"))
write_tsv(data.frame(sample = rownames(prop), r_squared = as.numeric(res$r.squared.full)),
          file.path(level_dir, "music_r_squared.tsv"))
varprop <- res$Var.prop
write_tsv(data.frame(sample = rownames(varprop), varprop, check.names = FALSE),
          file.path(level_dir, "music_variance_prop.tsv"))
cat("MuSiC done in", round(music_sec, 2), "s; columns:", paste(colnames(prop), collapse = ","), "\n")

# --- BisqueRNA secondary ---
t2 <- Sys.time()
bres <- BisqueRNA::ReferenceBasedDecomposition(
  bulk.eset = bulk, sc.eset = sc_eset, cell.types = "cellType",
  subject.names = "SubjectName", use.overlap = FALSE, verbose = FALSE, old.cpm = TRUE
)
bisque_sec <- as.numeric(difftime(Sys.time(), t2, units = "secs"))
bp <- t(bres$bulk.props)[colnames(bulk.mtx), CELL_TYPES, drop = FALSE]
write_tsv(data.frame(sample = rownames(bp), bp, check.names = FALSE),
          file.path(level_dir, "bisque_proportions.tsv"))
cat("BisqueRNA done in", round(bisque_sec, 2), "s\n")

run_info <- list(
  schema = "omicsflow.joint.deconvolution_run/1",
  reference_genes = nrow(sce), reference_cells = ncol(sce),
  reference_cell_types = as.list(table(colData(sce)$cellType)),
  bulk_features = nrow(bulk.mtx), bulk_samples = ncol(bulk.mtx),
  music_seconds = round(music_sec, 2), bisque_seconds = round(bisque_sec, 2),
  music_version = as.character(packageVersion("MuSiC")),
  bisque_version = as.character(packageVersion("BisqueRNA")),
  params = list(
    music = list(clusters = "cellType", samples = "sampleID", select.ct = CELL_TYPES,
                 normalize = FALSE, iter.max = 1000, nu = 1e-4, eps = 0.01),
    bisque = list(cell.types = "cellType", subject.names = "SubjectName",
                  use.overlap = FALSE, old.cpm = TRUE)
  ),
  total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
)
jsonlite::write_json(run_info, file.path(level_dir, "deconvolution_run.json"), auto_unbox = TRUE, pretty = TRUE)
cat("deconvolve.R OK\n")
