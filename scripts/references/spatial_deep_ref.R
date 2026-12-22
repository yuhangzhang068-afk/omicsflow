#!/usr/bin/env Rscript
# Independent base-R reference for omicsflow spatial deep outputs.
#
# Inputs are plain TSV matrices:
#   --expr        genes x spots log-normalized expression (first column = gene)
#   --spots       spot, x, y, domain [, pseudotime]
# Optional references:
#   --gene-sets   collection, term, gene   (long table; for ORA)
#   --marker-sets gene_set, gene           (long table; for ORA)
#   --panels      panel_id, gene           (long table; marker-based relative scores)
#   --signatures  signature, gene          (long table; rank-based signature scores)
#   --pairs       ligand, receptor         (long table; domain-pair product score)
#
# Outputs (prefixed by --out-prefix):
#   *_moran.tsv          gene, n_spots, moran_i (6-NN row-standardized W)
#   *_domain_means.tsv   gene, domain, mean_expression, n_spots
#   *_ora.tsv            ORA hypergeometric p-values with BH adjustment per collection
#   *_panels.tsv         per-spot panel score, relative softmax proportion, detection
#   *_signatures.tsv     per-spot rank-based signature score in [-1, 1]
#   *_pairs.tsv          source/target domain ligand-receptor product scores
#   *_trajectory.tsv     gene, spearman_rho, pvalue, padj vs pseudotime
#
# Usage:
#   Rscript spatial_deep_ref.R --expr expr.tsv --spots spots.tsv \
#     --out-prefix /tmp/ref [--alpha 0.05] [--gene-sets ...] [--marker-sets ...] \
#     [--panels ...] [--signatures ...] [--pairs ...]

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL, required = FALSE) {
  i <- match(flag, args)
  if (is.na(i)) {
    if (required) stop(sprintf("missing required argument %s", flag), call. = FALSE)
    return(default)
  }
  if (i >= length(args)) stop(sprintf("missing value for %s", flag), call. = FALSE)
  args[[i + 1]]
}

alpha <- as.numeric(get_arg("--alpha", "0.05"))
expr_path <- get_arg("--expr", required = TRUE)
spots_path <- get_arg("--spots", required = TRUE)
out_prefix <- get_arg("--out-prefix", required = TRUE)
gene_sets_path <- get_arg("--gene-sets", NULL)
marker_sets_path <- get_arg("--marker-sets", NULL)
panels_path <- get_arg("--panels", NULL)
signatures_path <- get_arg("--signatures", NULL)
pairs_path <- get_arg("--pairs", NULL)

write_out <- function(df, suffix) {
  write.table(df, file = paste0(out_prefix, "_", suffix, ".tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---------------------------------------------------------------- read inputs
expr_df <- read.delim(expr_path, check.names = FALSE, stringsAsFactors = FALSE)
genes <- as.character(expr_df[[1]])
mat_df <- expr_df[, -1, drop = FALSE]
mat <- as.matrix(mat_df)
storage.mode(mat) <- "double"
rownames(mat) <- genes

spots <- read.delim(spots_path, check.names = FALSE, stringsAsFactors = FALSE)
need_spots <- c("spot", "x", "y", "domain")
if (!all(need_spots %in% colnames(spots))) {
  stop("spots table must contain columns: spot, x, y, domain", call. = FALSE)
}
spots$spot <- as.character(spots$spot)
if (!all(spots$spot %in% colnames(mat))) {
  stop("expression columns do not cover all spots in spots table", call. = FALSE)
}
mat <- mat[, spots$spot, drop = FALSE]
genes <- rownames(mat)
coords <- as.matrix(spots[, c("x", "y"), drop = FALSE])
storage.mode(coords) <- "double"
domain <- as.character(spots$domain)
n_spots <- nrow(coords)
n_genes <- nrow(mat)

# ---------------------------------------------------------------- 6-NN W
k <- max(1L, min(6L, n_spots - 1L))
knn_idx <- matrix(0L, n_spots, k)
for (i in seq_len(n_spots)) {
  d <- sqrt((coords[, 1] - coords[i, 1])^2 + (coords[, 2] - coords[i, 2])^2)
  d[i] <- Inf
  # order() breaks ties by position, matching stable mergesort on (distance, index)
  # with 1-based positions preserving input order.
  knn_idx[i, ] <- order(d, seq_len(n_spots))[seq_len(k)]
}
W <- matrix(0, n_spots, n_spots)
for (i in seq_len(n_spots)) {
  W[i, knn_idx[i, ]] <- 1.0 / k
}
w_sum <- sum(W)

moran_i <- rep(NA_real_, n_genes)
for (j in seq_len(n_genes)) {
  x <- as.numeric(mat[j, ])
  z <- x - mean(x)
  denom <- sum(z * z)
  if (n_spots <= 1 || denom <= 1e-15) next
  num <- as.numeric(crossprod(z, W %*% z))
  if (w_sum <= 0) next
  moran_i[j] <- (n_spots / w_sum) * num / denom
}
write_out(data.frame(gene = genes, n_spots = n_spots, moran_i = moran_i,
                     stringsAsFactors = FALSE), "moran")

# ---------------------------------------------------------------- domain means
dom_levels <- sort(unique(domain), method = "radix")
dom_rows <- vector("list", length(dom_levels) * n_genes)
pos <- 0L
for (dom in dom_levels) {
  idx <- which(domain == dom)
  if (length(idx) == 0L) next
  mus <- rowMeans(mat[, idx, drop = FALSE])
  for (j in seq_len(n_genes)) {
    pos <- pos + 1L
    dom_rows[[pos]] <- data.frame(
      gene = genes[j], domain = dom, mean_expression = as.numeric(mus[j]),
      n_spots = length(idx), stringsAsFactors = FALSE
    )
  }
}
dom_df <- do.call(rbind, dom_rows[seq_len(pos)])
write_out(dom_df, "domain_means")

# ---------------------------------------------------------------- ORA
if (!is.null(gene_sets_path) && file.exists(gene_sets_path) &&
    !is.null(marker_sets_path) && file.exists(marker_sets_path)) {
  gs <- read.delim(gene_sets_path, check.names = FALSE, stringsAsFactors = FALSE)
  ms <- read.delim(marker_sets_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("collection", "term", "gene") %in% colnames(gs)) &&
      all(c("gene_set", "gene") %in% colnames(ms))) {
    universe <- unique(toupper(genes))
    N <- length(universe)
    ms$gene_set <- as.character(ms$gene_set)
    ms$gene_u <- toupper(as.character(ms$gene))
    ms <- ms[ms$gene_u %in% universe, , drop = FALSE]
    marker_sets <- split(ms$gene_u, ms$gene_set)
    gs$collection <- as.character(gs$collection)
    gs$term <- as.character(gs$term)
    gs$gene_u <- toupper(as.character(gs$gene))
    gs <- gs[gs$gene_u %in% universe, , drop = FALSE]
    gs_key <- paste(gs$collection, gs$term, sep = "\t")
    term_sets <- lapply(split(gs$gene_u, gs_key), unique)
    term_meta <- do.call(rbind, lapply(names(term_sets), function(key) {
      parts <- strsplit(key, "\t", fixed = TRUE)[[1]]
      data.frame(collection = parts[1], term = paste(parts[-1], collapse = "\t"),
                 key = key, stringsAsFactors = FALSE)
    }))
    term_meta$set_size <- vapply(term_sets[term_meta$key], length, integer(1))
    keep_terms <- term_meta$set_size >= 5L & term_meta$set_size <= 500L
    term_meta <- term_meta[keep_terms, , drop = FALSE]
    term_sets <- term_sets[term_meta$key]
    ora_rows <- list()
    rp <- 0L
    if (nrow(term_meta) > 0L && N > 0L) {
      collections <- sort(unique(term_meta$collection), method = "radix")
      gene_sets <- sort(names(marker_sets), method = "radix")
      for (coll in collections) {
        sel <- which(term_meta$collection == coll)
        sizes <- term_meta$set_size[sel]
        members <- term_sets[term_meta$key[sel]]
        for (gsn in gene_sets) {
          cand <- unique(marker_sets[[gsn]])
          K <- length(cand)
          if (K == 0L) next
          hits <- vapply(members, function(m) length(intersect(m, cand)), integer(1))
          pvals <- vapply(seq_along(members), function(t) {
            kk <- hits[t]
            if (kk <= 0L) return(1.0)
            phyper(kk - 1L, sizes[t], N - sizes[t], K, lower.tail = FALSE)
          }, numeric(1))
          padj <- p.adjust(pvals, method = "BH")
          for (t in seq_along(members)) {
            rp <- rp + 1L
            ora_rows[[rp]] <- data.frame(
              gene_set = gsn, collection = coll, term = term_meta$term[sel[t]],
              set_size = as.integer(sizes[t]), n_query_genes = as.integer(K),
              n_hit = as.integer(hits[t]),
              pvalue = as.numeric(pvals[t]), padj = as.numeric(padj[t]),
              significant = as.logical(padj[t] < alpha),
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    if (rp > 0L) {
      write_out(do.call(rbind, ora_rows[seq_len(rp)]), "ora")
    }
  }
}

# ---------------------------------------------------------------- marker panels
if (!is.null(panels_path) && file.exists(panels_path)) {
  pn <- read.delim(panels_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("panel_id", "gene") %in% colnames(pn))) {
    pn$panel_id <- as.character(pn$panel_id)
    pn$gene <- as.character(pn$gene)
    gene_upper <- toupper(genes)
    score_list <- list()
    detect_list <- list()
    panel_ids <- unique(pn$panel_id)
    keep <- character(0)
    for (pid in panel_ids) {
      gs <- unique(pn$gene[pn$panel_id == pid])
      idx <- match(toupper(gs), gene_upper)
      idx <- idx[!is.na(idx)]
      if (length(idx) < 2L) next
      z_mat <- matrix(0, nrow = n_spots, ncol = length(idx))
      d_mat <- matrix(0, nrow = n_spots, ncol = length(idx))
      for (m in seq_along(idx)) {
        x <- as.numeric(mat[idx[m], ])
        mu <- mean(x)
        sd0 <- sqrt(mean((x - mu)^2))
        z_mat[, m] <- if (sd0 > 1e-12) (x - mu) / sd0 else 0
        d_mat[, m] <- as.numeric(x > 0)
      }
      score_list[[pid]] <- rowMeans(z_mat)
      detect_list[[pid]] <- rowMeans(d_mat)
      keep <- c(keep, pid)
    }
    if (length(keep) >= 1L) {
      score_mat <- do.call(cbind, score_list[keep])
      detect_mat <- do.call(cbind, detect_list[keep])
      colnames(score_mat) <- keep
      colnames(detect_mat) <- keep
      mat_clip <- pmin(pmax(score_mat, -10.0), 10.0)
      mat_shift <- mat_clip - apply(mat_clip, 1, max)
      exp_m <- exp(mat_shift)
      prop_mat <- exp_m / pmax(rowSums(exp_m), 1e-12)
      rows <- vector("list", n_spots * length(keep))
      rp <- 0L
      for (i in seq_len(n_spots)) {
        for (pid in keep) {
          rp <- rp + 1L
          rows[[rp]] <- data.frame(
            spot = spots$spot[i], panel_id = pid,
            score = as.numeric(score_mat[i, pid]),
            relative_proportion = as.numeric(prop_mat[i, pid]),
            detect_fraction = as.numeric(detect_mat[i, pid]),
            stringsAsFactors = FALSE
          )
        }
      }
      write_out(do.call(rbind, rows[seq_len(rp)]), "panels")
    }
  }
}

# ---------------------------------------------------------------- signatures
if (!is.null(signatures_path) && file.exists(signatures_path)) {
  sg <- read.delim(signatures_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("signature", "gene") %in% colnames(sg))) {
    sg$signature <- as.character(sg$signature)
    sg$gene <- as.character(sg$gene)
    gene_upper <- toupper(genes)
    # per-spot ranks across genes (1..G, average ties)
    ranks <- apply(mat, 2, function(col) rank(col, ties.method = "average"))
    if (is.null(dim(ranks))) ranks <- matrix(ranks, nrow = n_genes)
    rownames(ranks) <- genes
    G <- n_genes
    sig_rows <- list()
    rp <- 0L
    for (sig in unique(sg$signature)) {
      gs <- unique(sg$gene[sg$signature == sig])
      idx <- match(toupper(gs), gene_upper)
      idx <- sort(unique(idx[!is.na(idx)]))
      if (length(idx) < 2L || G <= 1L) next
      mean_rank <- colMeans(ranks[idx, , drop = FALSE])
      score <- 2.0 * ((mean_rank - 1.0) / max(1.0, G - 1.0) - 0.5)
      for (i in seq_len(n_spots)) {
        rp <- rp + 1L
        sig_rows[[rp]] <- data.frame(
          spot = spots$spot[i], signature = sig, score = as.numeric(score[i]),
          stringsAsFactors = FALSE
        )
      }
    }
    if (rp > 0L) write_out(do.call(rbind, sig_rows[seq_len(rp)]), "signatures")
  }
}

# ---------------------------------------------------------------- ligand-receptor
if (!is.null(pairs_path) && file.exists(pairs_path)) {
  pr <- read.delim(pairs_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("ligand", "receptor") %in% colnames(pr))) {
    pr$ligand <- as.character(pr$ligand)
    pr$receptor <- as.character(pr$receptor)
    gene_upper <- toupper(genes)
    dom_means <- matrix(NA_real_, nrow = n_genes, ncol = length(dom_levels))
    for (di in seq_along(dom_levels)) {
      idx <- which(domain == dom_levels[di])
      dom_means[, di] <- rowMeans(mat[, idx, drop = FALSE])
    }
    rownames(dom_means) <- gene_upper
    lr_rows <- list()
    rp <- 0L
    for (i in seq_len(nrow(pr))) {
      lig <- pr$ligand[i]
      rec <- pr$receptor[i]
      li <- match(toupper(lig), gene_upper)
      ri <- match(toupper(rec), gene_upper)
      if (is.na(li) || is.na(ri)) next
      for (si in seq_along(dom_levels)) {
        for (ti in seq_along(dom_levels)) {
          lval <- max(dom_means[li, si], 0.0)
          rval <- max(dom_means[ri, ti], 0.0)
          rp <- rp + 1L
          lr_rows[[rp]] <- data.frame(
            ligand = lig, receptor = rec,
            source_domain = dom_levels[si], target_domain = dom_levels[ti],
            ligand_mean = as.numeric(dom_means[li, si]),
            receptor_mean = as.numeric(dom_means[ri, ti]),
            score_product = as.numeric(sqrt(lval * rval)),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    if (rp > 0L) write_out(do.call(rbind, lr_rows[seq_len(rp)]), "pairs")
  }
}

# ---------------------------------------------------------------- trajectory
if ("pseudotime" %in% colnames(spots)) {
  pt <- as.numeric(spots$pseudotime)
  if (sum(is.finite(pt)) >= 3L) {
    pt_rank <- rank(pt, ties.method = "average")
    n_use <- sum(is.finite(pt))
    tr_rows <- vector("list", n_genes)
    rp <- 0L
    for (j in seq_len(n_genes)) {
      x <- as.numeric(mat[j, ])
      xr <- rank(x, ties.method = "average")
      if (stats::sd(xr) <= 0) next
      rho <- suppressWarnings(stats::cor(pt_rank, xr, method = "pearson"))
      if (!is.finite(rho)) next
      t_stat <- rho * sqrt((n_use - 2) / max(1e-12, 1 - rho^2))
      pval <- 2.0 * stats::pt(-abs(t_stat), df = max(1, n_use - 2))
      rp <- rp + 1L
      tr_rows[[rp]] <- data.frame(
        gene = genes[j], spearman_rho = as.numeric(rho),
        pvalue = as.numeric(pval), stringsAsFactors = FALSE
      )
    }
    if (rp > 0L) {
      tr <- do.call(rbind, tr_rows[seq_len(rp)])
      tr$padj <- p.adjust(tr$pvalue, method = "BH")
      write_out(tr, "trajectory")
    }
  }
}

cat("spatial_deep_ref done:", out_prefix, "\n")
