# Shared helpers for the joint bulk + single-cell analysis R scripts.
# All scripts are invoked as external processes (Rscript --vanilla); no R code is vendored.

joint_lib_paths <- function() {
  lib <- Sys.getenv("OMICSFLOW_R_LIB")
  cache_rlib <- file.path(getwd(), ".cache", "Rlib")
  if (nzchar(lib)) {
    .libPaths(c(lib, cache_rlib, .libPaths()))
  }
}

parse_arg <- function(args, flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[[i + 1]]
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

CELL_TYPES <- c("alpha", "beta", "delta", "gamma", "acinar", "ductal")

# Read the SDRF and load raw counts for quality-OK cells of the 6 major cell types.
# Cache the (26,271 genes x 2,038 cells) integer matrix as an RDS in work_dir.
load_ok_major_counts <- function(raw_dir, work_dir) {
  cache <- file.path(work_dir, "counts_major_ok.rds")
  if (file.exists(cache)) {
    cached <- tryCatch(readRDS(cache), error = function(e) NULL)
    if (is.list(cached) && !is.null(cached$counts) && !is.null(cached$meta) &&
        all(c("cell_id", "cell_type", "disease", "individual") %in% names(cached$meta))) {
      cat("using cached counts:", cache, "\n")
      return(cached)
    }
    cat("ignoring cache with incompatible schema:", cache, "\n")
  }
  sdrf_path <- file.path(raw_dir, "E-MTAB-5061.sdrf.txt")
  sdrf <- read.delim(sdrf_path, check.names = FALSE, stringsAsFactors = FALSE)
  qcol <- "Characteristics [single cell quality]"
  idcol <- "FactorValue [single cell identifier]"
  ctcol <- "Characteristics [inferred cell type]"
  dcol <- "Factor Value [disease]"
  indcol <- "Characteristics [individual]"
  stopifnot(qcol %in% names(sdrf), idcol %in% names(sdrf), ctcol %in% names(sdrf),
            dcol %in% names(sdrf), indcol %in% names(sdrf))
  sdrf[[idcol]] <- trimws(sdrf[[idcol]])
  sdrf[[ctcol]] <- trimws(sdrf[[ctcol]])
  sdrf[[dcol]] <- trimws(sdrf[[dcol]])
  ok <- sdrf[sdrf[[qcol]] == "OK", , drop = FALSE]
  ok$cell_type <- sub(" cell$", "", ok[[ctcol]])
  ok <- ok[ok$cell_type %in% CELL_TYPES, , drop = FALSE]
  cat("SDRF cells:", nrow(sdrf), "quality OK:", sum(sdrf[[qcol]] == "OK"),
      "OK major-type:", nrow(ok), "\n")
  hdr <- strsplit(readLines(file.path(raw_dir, "pancreas_refseq_rpkms_counts_3514sc.txt"), n = 1), "\t")[[1]]
  cell_ids <- hdr[-1]
  stopifnot(all(ok[[idcol]] %in% cell_ids))
  cols <- match(ok[[idcol]], cell_ids)
  counts_path <- file.path(raw_dir, "pancreas_refseq_rpkms_counts_3514sc.txt")
  dt <- data.table::fread(counts_path, skip = 1, header = FALSE,
                          select = c(1, 3516 + cols), data.table = FALSE, showProgress = FALSE)
  genes <- as.character(dt[[1]])
  mat <- as.matrix(dt[, -1, drop = FALSE])
  storage.mode(mat) <- "integer"
  rownames(mat) <- genes
  colnames(mat) <- ok[[idcol]]
  meta <- data.frame(
    cell_id = ok[[idcol]],
    cell_type = ok$cell_type,
    disease = ok[[dcol]],
    individual = ok[[indcol]],
    stringsAsFactors = FALSE
  )
  res <- list(counts = mat, meta = meta)
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, cache, compress = FALSE)
  cat("saved cached counts:", cache, "dim", paste(dim(mat), collapse = "x"), "\n")
  res
}

# Filter genes: drop 92 ERCC spike-ins (symbols start with ERCC_) and eGFP; keep the first
# occurrence of duplicated symbols -> 25,453 unique gene symbols (same as MuSiC tutorial).
filter_reference_genes <- function(counts) {
  sym <- rownames(counts)
  keep <- !(sym == "eGFP" | grepl("^ERCC_", sym))
  mat <- counts[keep, , drop = FALSE]
  sym <- sym[keep]
  uniq <- !duplicated(sym)
  mat <- mat[uniq, , drop = FALSE]
  rownames(mat) <- sym[uniq]
  cat("reference genes:", nrow(mat), "unique symbols\n")
  mat
}

build_reference_sce <- function(counts, meta) {
  mat <- filter_reference_genes(counts)
  healthy <- meta$disease == "normal"
  mat <- mat[, healthy, drop = FALSE]
  ct <- meta$cell_type[healthy]
  ind <- meta$individual[healthy]
  cid <- meta$cell_id[healthy]
  colnames(mat) <- cid
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat))
  df <- data.frame(sampleID = ind, SubjectName = ind, cellType = ct,
                   cellTypeID = as.integer(factor(ct)), row.names = cid, stringsAsFactors = FALSE)
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(df)
  cat("reference SCE:", nrow(sce), "genes x", ncol(sce), "healthy cells;",
      paste(names(table(ct)), table(ct), sep = "=", collapse = ", "), "\n")
  sce
}

build_reference_eset <- function(counts, meta) {
  mat <- filter_reference_genes(counts)
  healthy <- meta$disease == "normal"
  mat <- mat[, healthy, drop = FALSE]
  cid <- meta$cell_id[healthy]
  colnames(mat) <- cid
  eset <- Biobase::ExpressionSet(assayData = mat)
  df <- data.frame(sampleID = cid, SubjectName = meta$individual[healthy],
                   cellType = meta$cell_type[healthy], row.names = cid, stringsAsFactors = FALSE)
  Biobase::pData(eset) <- df
  eset
}
