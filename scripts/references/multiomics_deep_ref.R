#!/usr/bin/env Rscript
# Independent reference implementation for omicsflow/multiomics_deep.py.
# Modes:
#   --mode gene   --scores FILE --gmt FILE --out-dir DIR [--alpha 0.05]
#   --mode sample --input-dir DIR --out-dir DIR [--seed 123] [--alpha 0.05] [--ncomp 2] [--keepx 10]
# Uses base R only (SVD / CCA via whitened SVD / cor / phyper / p.adjust-equivalent)
# plus optional mixOmics::block.splsda when the package is installed.
# No network access, no absolute paths are written into outputs.

options(stringsAsFactors = FALSE)

parse_args <- function(argv) {
  opts <- list()
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (grepl("^--", a)) {
      key <- sub("^--", "", a)
      if (grepl("=", key, fixed = TRUE)) {
        pos <- regexpr("=", key, fixed = TRUE)
        opts[[substr(key, 1L, pos - 1L)]] <- substr(key, pos + 1L, nchar(key))
        i <- i + 1L
      } else if (i < length(argv) && !grepl("^--", argv[[i + 1L]])) {
        opts[[key]] <- argv[[i + 1L]]
        i <- i + 2L
      } else {
        opts[[key]] <- "TRUE"
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
get_opt <- function(key, default = NULL) {
  if (is.null(opts[[key]])) default else opts[[key]]
}

write_tsv <- function(df, path) {
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

bh <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  m <- sum(ok)
  if (m == 0L) return(out)
  vals <- p[ok]
  ord <- order(vals, seq_along(vals))
  ranked <- vals[ord] * m / seq_len(m)
  ranked <- rev(cummin(rev(ranked)))
  q <- pmin(pmax(ranked, 0), 1)
  tmp <- numeric(m)
  tmp[ord] <- q
  out[ok] <- tmp
  out
}

safe_cor <- function(a, b, method = "pearson") {
  if (length(a) < 2L || length(b) < 2L) return(NA_real_)
  if (!is.finite(sd(a)) || !is.finite(sd(b)) || sd(a) == 0 || sd(b) == 0) return(NA_real_)
  suppressWarnings(cor(a, b, method = method))
}

ols_fit <- function(x, y) {
  if (length(x) < 2L || !is.finite(var(x)) || var(x) <= 0) return(c(NA_real_, NA_real_))
  fit <- lm(y ~ x)
  co <- coef(fit)
  c(unname(co[2]), unname(co[1]))
}

ttest1 <- function(v) {
  n <- length(v)
  s <- sd(v)
  if (n < 2L || !is.finite(s) || s <= 0) return(c(NA_real_, NA_real_))
  t <- mean(v) / (s / sqrt(n))
  c(t, 2 * pt(-abs(t), df = n - 1))
}

parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  sets <- list()
  order_ids <- character(0)
  for (ln in lines) {
    if (!nzchar(trimws(ln)) || substr(ln, 1L, 1L) == "#") next
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3L) next
    genes <- unique(trimws(parts[3:length(parts)]))
    genes <- genes[nzchar(genes)]
    if (length(genes) > 0L) {
      sets[[parts[[1L]]]] <- genes
      order_ids <- c(order_ids, parts[[1L]])
    }
  }
  list(ids = order_ids, sets = sets)
}

# --------------------------------------------------------------------------- gene mode

gene_mode <- function() {
  scores_path <- get_opt("scores")
  gmt_path <- get_opt("gmt")
  out_dir <- get_opt("out-dir")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  raw <- read.csv(scores_path, check.names = FALSE)
  cols <- colnames(raw)
  sym_col <- if ("sym" %in% cols) "sym" else cols[[1L]]
  num_cols <- character(0)
  for (cl in cols) {
    if (identical(cl, sym_col)) next
    vals <- suppressWarnings(as.numeric(raw[[cl]]))
    if (any(is.finite(vals))) num_cols <- c(num_cols, cl)
  }
  if (all(c("z_rnaseq", "score_array") %in% cols)) {
    x_col <- "z_rnaseq"; y_col <- "score_array"
  } else {
    x_col <- num_cols[[1L]]; y_col <- num_cols[[2L]]
  }
  sym_raw <- raw[[sym_col]]
  sym <- trimws(as.character(sym_raw))
  bad <- is.na(sym_raw) | is.na(sym) | sym == ""
  keep <- !bad
  x <- suppressWarnings(as.numeric(raw[[x_col]]))[keep]
  y <- suppressWarnings(as.numeric(raw[[y_col]]))[keep]
  frame <- data.frame(sym = sym[keep], x = x, y = y)
  if (anyDuplicated(frame$sym)) {
    agg <- aggregate(cbind(x, y) ~ sym, data = frame,
                     FUN = function(v) suppressWarnings(mean(v, na.rm = TRUE)))
    frame <- data.frame(sym = agg$sym, x = as.numeric(agg$x), y = as.numeric(agg$y))
  }
  both <- frame[is.finite(frame$x) & is.finite(frame$y), , drop = FALSE]
  n <- nrow(both)
  xv <- both$x; yv <- both$y; sv <- as.character(both$sym)
  if (n < 3L) {
    write_tsv(data.frame(status = "error", reason = "insufficient paired genes"), file.path(out_dir, "ref_status.tsv"))
    quit(status = 0)
  }
  pear <- safe_cor(xv, yv, "pearson")
  spear <- safe_cor(xv, yv, "spearman")
  kend <- if (n > 2L) suppressWarnings(cor(xv, yv, method = "kendall")) else NA_real_
  sxy <- cov(xv, yv); sx2 <- var(xv); sy2 <- var(yv)
  ccc <- if (is.finite(sxy) && is.finite(sx2) && is.finite(sy2)) {
    den <- sx2 + sy2 + (mean(xv) - mean(yv))^2
    if (den > 0) 2 * sxy / den else NA_real_
  } else NA_real_
  ols <- ols_fit(xv, yv)
  gmt <- parse_gmt(gmt_path)
  set_ids <- gmt$ids
  n_sets <- length(set_ids)
  hallmark_rows <- vector("list", n_sets)
  ssgsea_rows <- vector("list", n_sets)
  rx_pct <- (rank(xv, ties.method = "average") - 0.5) / n
  ry_pct <- (rank(yv, ties.method = "average") - 0.5) / n
  mx_all <- mean(xv); my_all <- mean(yv); sx_all <- sd(xv); sy_all <- sd(yv)
  for (i in seq_len(n_sets)) {
    sid <- set_ids[[i]]
    gs <- gmt$sets[[sid]]
    idx <- which(sv %in% gs)
    ns <- length(idx)
    if (ns >= 2L) {
      xs <- xv[idx]; ys <- yv[idx]; ss <- sv[idx]
      rp <- safe_cor(xs, ys, "pearson")
      rs <- safe_cor(xs, ys, "spearman")
      ol <- ols_fit(xs, ys)
      tx <- ttest1(xs); ty <- ttest1(ys)
      abs_sum <- abs(xs) + abs(ys)
      ord <- order(-abs_sum, ss)
      top_genes <- paste(head(ss[ord], 3L), collapse = ",")
      disc <- sign(xs) != sign(ys)
      if (any(disc)) {
        ord_d <- order(-abs_sum[disc], ss[disc])
        top_disc <- paste(head(ss[disc][ord_d], 2L), collapse = ",")
      } else top_disc <- ""
      nz <- xs != 0 & ys != 0
      prop_conc <- if (any(nz)) mean(sign(xs[nz]) == sign(ys[nz])) else NA_real_
      mean_x <- mean(xs); mean_y <- mean(ys)
      mean_d <- mean(ys - xs); med_d <- median(ys - xs)
    } else {
      rp <- rs <- ol[1L] <- ol[2L] <- NA_real_
      tx <- c(NA_real_, NA_real_); ty <- c(NA_real_, NA_real_)
      top_genes <- ""; top_disc <- ""; prop_conc <- NA_real_
      mean_x <- mean_y <- mean_d <- med_d <- NA_real_
    }
    hallmark_rows[[i]] <- data.frame(
      set_id = sid, n_genes = ns, mean_x = mean_x, mean_y = mean_y,
      mean_diff = mean_d, median_diff = med_d, pearson_r = rp, spearman_rho = rs,
      slope = ol[1L], intercept = ol[2L], prop_direction_concordant = prop_conc,
      t_stat_x = tx[1L], p_value_x = tx[2L], t_stat_y = ty[1L], p_value_y = ty[2L],
      top_genes = top_genes, top_discordant_genes = top_disc
    )
    if (ns >= 1L) {
      ssgsea_x <- mean(rx_pct[idx]); ssgsea_y <- mean(ry_pct[idx])
      gsva_x <- (mean(xv[idx]) - mx_all) / sx_all
      gsva_y <- (mean(yv[idx]) - my_all) / sy_all
    } else {
      ssgsea_x <- ssgsea_y <- gsva_x <- gsva_y <- NA_real_
    }
    ssgsea_rows[[i]] <- data.frame(
      set_id = sid, n_genes = ns, ssgsea_x = ssgsea_x, ssgsea_y = ssgsea_y,
      gsva_x = gsva_x, gsva_y = gsva_y
    )
  }
  hallmark_df <- do.call(rbind, hallmark_rows)
  ssgsea_df <- do.call(rbind, ssgsea_rows)
  write_tsv(hallmark_df, file.path(out_dir, "ref_hallmark.tsv"))
  write_tsv(ssgsea_df, file.path(out_dir, "ref_ssgsea.tsv"))
  set_pearson <- if (sum(is.finite(hallmark_df$mean_x) & is.finite(hallmark_df$mean_y)) > 1L) {
    safe_cor(hallmark_df$mean_x, hallmark_df$mean_y, "pearson")
  } else NA_real_
  set_spearman <- if (sum(is.finite(hallmark_df$mean_x) & is.finite(hallmark_df$mean_y)) > 1L) {
    safe_cor(hallmark_df$mean_x, hallmark_df$mean_y, "spearman")
  } else NA_real_
  # ORA (hypergeometric) for top up/down genes
  n_top_ora <- max(20L, min(250L, as.integer(round(0.05 * n))))
  ora_tables <- list()
  for (col_name in c("x", "y")) {
    vals_use <- if (identical(col_name, "x")) xv else yv
    up_syms <- sv[head(order(-vals_use, seq_along(vals_use)), min(n_top_ora, n))]
    down_syms <- sv[head(order(vals_use, seq_along(vals_use)), min(n_top_ora, n))]
    rows <- vector("list", n_sets)
    for (i in seq_len(n_sets)) {
      sid <- set_ids[[i]]; gs <- gmt$sets[[sid]]
      n_set <- sum(sv %in% gs)
      ov_up <- sum(up_syms %in% gs); ov_dn <- sum(down_syms %in% gs)
      p_up <- if (n_set > 0L) phyper(ov_up - 1L, n_set, n - n_set, length(up_syms), lower.tail = FALSE) else NA_real_
      p_dn <- if (n_set > 0L) phyper(ov_dn - 1L, n_set, n - n_set, length(down_syms), lower.tail = FALSE) else NA_real_
      fold_up <- if (n_set > 0L && length(up_syms) > 0L) (ov_up / length(up_syms)) / (n_set / n) else NA_real_
      fold_dn <- if (n_set > 0L && length(down_syms) > 0L) (ov_dn / length(down_syms)) / (n_set / n) else NA_real_
      rows[[i]] <- data.frame(
        set_id = sid, n_set = n_set, n_selected = length(up_syms),
        overlap_up = ov_up, fold_up = fold_up, p_value_up = p_up,
        overlap_down = ov_dn, fold_down = fold_dn, p_value_down = p_dn
      )
    }
    ora <- do.call(rbind, rows)
    ora$q_value_up <- bh(ora$p_value_up)
    ora$q_value_down <- bh(ora$p_value_down)
    ora_tables[[col_name]] <- ora
    write_tsv(ora, file.path(out_dir, paste0("ref_ora_", col_name, ".tsv")))
  }
  summary_df <- data.frame(
    metric = c("gene_pearson", "gene_spearman", "gene_kendall", "gene_ccc",
               "ols_slope", "ols_intercept", "mean_diff", "sd_diff",
               "set_pearson", "set_spearman", "n_both", "n_sets"),
    value = c(pear, spear, kend, ccc, ols[1L], ols[2L],
              mean(yv - xv), sd(yv - xv), set_pearson, set_spearman, n, n_sets)
  )
  write_tsv(summary_df, file.path(out_dir, "ref_gene_summary.tsv"))
  write_tsv(data.frame(status = "ok", reason = ""), file.path(out_dir, "ref_status.tsv"))
}

# --------------------------------------------------------------------------- sample mode

read_sample_matrix <- function(path) {
  d <- read.delim(path, check.names = FALSE)
  sample_ids <- as.character(d[[1L]])
  mat <- as.matrix(d[, -1L, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- sample_ids
  mat
}

sample_mode <- function() {
  input_dir <- get_opt("input-dir")
  out_dir <- get_opt("out-dir")
  seed <- as.integer(get_opt("seed", "123"))
  alpha <- as.numeric(get_opt("alpha", "0.05"))
  ncomp_opt <- as.integer(get_opt("ncomp", "2"))
  keepx_opt <- as.integer(get_opt("keepx", "10"))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  views_manifest <- read.delim(file.path(input_dir, "views.tsv"), check.names = FALSE)
  views <- list()
  for (i in seq_len(nrow(views_manifest))) {
    vname <- as.character(views_manifest$view[[i]])
    fpath <- file.path(input_dir, as.character(views_manifest$file[[i]]))
    views[[vname]] <- read_sample_matrix(fpath)
  }
  if (length(views) == 0L) {
    write_tsv(data.frame(status = "error", reason = "no views"), file.path(out_dir, "ref_status.tsv"))
    quit(status = 0)
  }
  samples <- rownames(views[[1L]])
  for (nm in names(views)) {
    if (!identical(rownames(views[[nm]]), samples)) {
      if (!all(samples %in% rownames(views[[nm]]))) stop("view sample mismatch")
      views[[nm]] <- views[[nm]][samples, , drop = FALSE]
    }
  }
  view_names <- names(views)
  n_samples <- length(samples)
  z_views <- lapply(views, function(mat) {
    z <- scale(mat, center = TRUE, scale = TRUE)
    z[!is.finite(z)] <- 0
    z
  })
  # per-view PCA variance
  pca_rows <- list()
  for (nm in view_names) {
    z <- z_views[[nm]]
    sv <- svd(z)
    d <- sv$d
    total <- sum(d^2)
    k <- min(3L, length(d))
    for (c_idx in seq_len(k)) {
      pca_rows[[length(pca_rows) + 1L]] <- data.frame(
        view = nm, PC = paste0("PC", c_idx),
        variance_pct = if (total > 0) d[c_idx]^2 / total * 100 else 0,
        singular_value = d[c_idx]
      )
    }
  }
  write_tsv(do.call(rbind, pca_rows), file.path(out_dir, "ref_pca_variance.tsv"))
  # pairwise CCA canonical correlations via whitened SVD
  cca_rows <- list()
  if (length(view_names) >= 2L) {
    for (i in seq_len(length(view_names) - 1L)) {
      for (j in seq(i + 1L, length(view_names))) {
        va <- view_names[[i]]; vb <- view_names[[j]]
        za <- z_views[[va]]; zb <- z_views[[vb]]
        sa <- svd(za); sb <- svd(zb)
        tol_a <- max(max(sa$d) * 1e-10, 1e-12)
        tol_b <- max(max(sb$d) * 1e-10, 1e-12)
        ua <- sa$u[, sa$d > tol_a, drop = FALSE]
        ub <- sb$u[, sb$d > tol_b, drop = FALSE]
        if (ncol(ua) == 0L || ncol(ub) == 0L) next
        m <- crossprod(ua, ub)
        sm <- svd(m)$d
        km <- min(5L, length(sm))
        for (c_idx in seq_len(km)) {
          cca_rows[[length(cca_rows) + 1L]] <- data.frame(
            view_a = va, view_b = vb, component = c_idx,
            canonical_correlation = min(max(sm[c_idx], -1), 1)
          )
        }
      }
    }
  }
  if (length(cca_rows) > 0L) {
    write_tsv(do.call(rbind, cca_rows), file.path(out_dir, "ref_cca.tsv"))
  } else {
    write_tsv(data.frame(view_a = character(0), view_b = character(0),
                         component = integer(0), canonical_correlation = numeric(0)),
              file.path(out_dir, "ref_cca.tsv"))
  }
  # joint block-scaled SVD (MOFA2-style)
  blocks <- lapply(view_names, function(nm) {
    z <- z_views[[nm]]
    z / sqrt(ncol(z))
  })
  W <- do.call(cbind, blocks)
  sv_w <- svd(W)
  k_w <- min(5L, nrow(W) - 1L, ncol(W))
  d_w <- sv_w$d[seq_len(k_w)]
  total_w <- sum(sv_w$d^2)
  joint_df <- data.frame(
    factor = seq_len(k_w),
    singular_value = d_w,
    variance_pct = if (total_w > 0) d_w^2 / total_w * 100 else rep(0, k_w)
  )
  write_tsv(joint_df, file.path(out_dir, "ref_joint_svd.tsv"))
  # correlation pairs reference
  corr_path <- file.path(input_dir, "corr_pairs.tsv")
  corr_rows <- list()
  if (file.exists(corr_path)) {
    cp <- read.delim(corr_path, check.names = FALSE)
    if (nrow(cp) > 0L) {
      for (i in seq_len(nrow(cp))) {
        pid <- as.character(cp$pair_id[[i]])
        if (!nzchar(pid)) next
        va <- as.character(cp$view_a[[i]]); vb <- as.character(cp$view_b[[i]])
        fa <- as.character(cp$feature_a[[i]]); fb <- as.character(cp$feature_b[[i]])
        if (!(va %in% names(views)) || !(vb %in% names(views))) next
        if (!(fa %in% colnames(views[[va]])) || !(fb %in% colnames(views[[vb]]))) next
        a <- views[[va]][, fa]; b <- views[[vb]][, fb]
        corr_rows[[length(corr_rows) + 1L]] <- data.frame(
          pair_id = pid, pearson_ref = safe_cor(a, b, "pearson"),
          spearman_ref = safe_cor(a, b, "spearman")
        )
      }
    }
  }
  if (length(corr_rows) > 0L) {
    write_tsv(do.call(rbind, corr_rows), file.path(out_dir, "ref_corr_pairs.tsv"))
  } else {
    write_tsv(data.frame(pair_id = character(0), pearson_ref = numeric(0), spearman_ref = numeric(0)),
              file.path(out_dir, "ref_corr_pairs.tsv"))
  }
  # module-trait correlations
  eig_path <- file.path(input_dir, "eigengenes.tsv")
  trait_path <- file.path(input_dir, "traits.tsv")
  mt_rows <- list()
  if (file.exists(eig_path) && file.exists(trait_path)) {
    eig_d <- read.delim(eig_path, check.names = FALSE)
    tr_d <- read.delim(trait_path, check.names = FALSE)
    if (ncol(eig_d) > 1L && ncol(tr_d) > 1L) {
      eig_samples <- as.character(eig_d[[1L]])
      tr_samples <- as.character(tr_d[[1L]])
      shared <- eig_samples[eig_samples %in% tr_samples]
      if (length(shared) >= 4L) {
        eig_m <- as.matrix(eig_d[match(shared, eig_samples), -1L, drop = FALSE])
        tr_m <- as.matrix(tr_d[match(shared, tr_samples), -1L, drop = FALSE])
        storage.mode(eig_m) <- "double"; storage.mode(tr_m) <- "double"
        for (mi in seq_len(ncol(eig_m))) {
          for (ti in seq_len(ncol(tr_m))) {
            ev <- eig_m[, mi]; tv <- tr_m[, ti]
            rv <- safe_cor(ev, tv, "pearson")
            if (is.finite(rv)) {
              if (abs(rv) >= 1) {
                pv <- 0
              } else {
                tt <- rv * sqrt((length(shared) - 2) / (1 - rv^2))
                pv <- 2 * pt(-abs(tt), df = length(shared) - 2)
              }
            } else pv <- NA_real_
            mt_rows[[length(mt_rows) + 1L]] <- data.frame(
              module = colnames(eig_m)[[mi]], trait = colnames(tr_m)[[ti]],
              r_ref = rv, p_ref = pv
            )
          }
        }
      }
    }
  }
  if (length(mt_rows) > 0L) {
    write_tsv(do.call(rbind, mt_rows), file.path(out_dir, "ref_module_traits.tsv"))
  } else {
    write_tsv(data.frame(module = character(0), trait = character(0), r_ref = numeric(0), p_ref = numeric(0)),
              file.path(out_dir, "ref_module_traits.tsv"))
  }
  # optional mixOmics DIABLO block.splsda
  mix_status <- "not_run"; mix_reason <- ""; mix_version <- ""; mix_ncomp_out <- ""
  labels_path <- file.path(input_dir, "labels.tsv")
  lab <- if (file.exists(labels_path)) read.delim(labels_path, check.names = FALSE) else NULL
  group_vec <- NULL; labeled_samples <- character(0); Y <- NULL
  if (!is.null(lab) && "group" %in% colnames(lab)) {
    lab_sample <- as.character(lab[[1L]])
    grp <- as.character(lab$group)
    keep_lab <- !is.na(grp) & nzchar(trimws(grp)) & lab_sample %in% samples
    if (sum(keep_lab) >= 4L && length(unique(grp[keep_lab])) >= 2L) {
      labeled_samples <- lab_sample[keep_lab]
      Y <- factor(grp[keep_lab])
    }
  }
  if (is.null(Y)) {
    mix_status <- "not_available"; mix_reason <- "no labels with >=2 groups"
  } else if (!requireNamespace("mixOmics", quietly = TRUE)) {
    mix_status <- "not_available"; mix_reason <- "mixOmics package not installed"
  } else {
    mix_version <- as.character(packageVersion("mixOmics"))
    res <- tryCatch({
      suppressMessages(library(mixOmics))
      X_list <- lapply(views, function(mat) {
        sub <- mat[labeled_samples, , drop = FALSE]
        keep <- is.finite(apply(sub, 2, sd)) & apply(sub, 2, sd) > 0
        sub[, keep, drop = FALSE]
      })
      X_list <- X_list[vapply(X_list, function(m) ncol(m) > 0L, logical(1L))]
      if (length(X_list) == 0L) stop("no non-constant features")
      set.seed(seed)
      ncomp_use <- max(1L, min(ncomp_opt, length(labeled_samples) - 1L))
      keepX <- lapply(X_list, function(m) min(keepx_opt, ncol(m)))
      names(keepX) <- names(X_list)
      fit <- block.splsda(X_list, Y, ncomp = ncomp_use, keepX = keepX)
      list(ok = TRUE, fit = fit, X_list = X_list, ncomp = ncomp_use)
    }, error = function(e) {
      list(ok = FALSE, error = conditionMessage(e))
    })
    if (!isTRUE(res$ok)) {
      mix_status <- "error"; mix_reason <- substr(as.character(res$error), 1L, 300)
    } else {
      fit <- res$fit; X_list <- res$X_list; ncomp_use <- res$ncomp
      mix_status <- "ok"; mix_reason <- ""; mix_ncomp_out <- as.character(ncomp_use)
      sel_rows <- list()
      for (vnm in names(fit$loadings)) {
        if (identical(vnm, "Y")) next
        for (cidx in seq_len(ncomp_use)) {
          sv <- tryCatch(selectVar(fit, comp = cidx), error = function(e) NULL)
          if (!is.null(sv) && !is.null(sv[[vnm]])) {
            nmv <- sv[[vnm]]$name
            vals_v <- sv[[vnm]]$value
            if (!is.null(nmv) && length(nmv) > 0L) {
              load_v <- rep(NA_real_, length(nmv))
              if (!is.null(vals_v)) {
                if (is.data.frame(vals_v)) load_v <- as.numeric(vals_v[[1L]]) else load_v <- as.numeric(vals_v)
              }
              sel_rows[[length(sel_rows) + 1L]] <- data.frame(
                view = vnm, feature = as.character(nmv), comp = paste0("comp", cidx),
                loading = load_v
              )
            }
          }
        }
      }
      if (length(sel_rows) > 0L) {
        write_tsv(do.call(rbind, sel_rows), file.path(out_dir, "mixomics_diablo_selected.tsv"))
      } else {
        write_tsv(data.frame(view = character(0), feature = character(0), comp = character(0), loading = numeric(0)),
                  file.path(out_dir, "mixomics_diablo_selected.tsv"))
      }
      var_rows <- list()
      for (vnm in names(fit$variates)) {
        if (identical(vnm, "Y")) next
        vm <- fit$variates[[vnm]]
        if (is.null(vm) || ncol(vm) == 0L) next
        dfv <- data.frame(sample = rownames(vm), view = vnm)
        for (cidx in seq_len(min(ncomp_use, ncol(vm)))) dfv[[paste0("comp", cidx)]] <- vm[, cidx]
        var_rows[[length(var_rows) + 1L]] <- dfv
      }
      if (length(var_rows) > 0L) {
        all_v <- do.call(rbind, var_rows)
        if (!("comp2" %in% colnames(all_v))) all_v$comp2 <- NA_real_
        write_tsv(all_v[, c("sample", "view", "comp1", "comp2"), drop = FALSE],
                  file.path(out_dir, "mixomics_diablo_variates.tsv"))
      } else {
        write_tsv(data.frame(sample = character(0), view = character(0), comp1 = numeric(0), comp2 = numeric(0)),
                  file.path(out_dir, "mixomics_diablo_variates.tsv"))
      }
      pr <- tryCatch(predict(fit, newdata = X_list), error = function(e) NULL)
      if (!is.null(pr) && !is.null(pr$WeightedVote$max.dist)) {
        md <- pr$WeightedVote$max.dist
        if (is.null(dim(md))) md <- matrix(md, ncol = 1L, dimnames = list(rownames(fit$variates[[1L]]), NULL))
        pred_df <- data.frame(sample = rownames(md),
                              predicted_class = as.character(md[, ncol(md), drop = TRUE]))
        wp <- pr$WeightedPredict
        if (!is.null(wp) && length(dim(wp)) == 3L) {
          last_p <- wp[, , dim(wp)[3L], drop = FALSE]
          last_p <- matrix(last_p, nrow = dim(wp)[1L], ncol = dim(wp)[2L])
          cls_names <- dimnames(wp)[[2L]]
          if (!is.null(cls_names)) {
            for (ci in seq_along(cls_names)) {
              pred_df[[paste0("prob_", gsub("[^A-Za-z0-9_.-]", "_", cls_names[[ci]]))]] <- last_p[, ci]
            }
          }
        }
        write_tsv(pred_df, file.path(out_dir, "mixomics_diablo_predictions.tsv"))
      } else {
        write_tsv(data.frame(sample = character(0), predicted_class = character(0)),
                  file.path(out_dir, "mixomics_diablo_predictions.tsv"))
      }
      ave_rows <- list()
      ave_x <- fit$AVE$AVE_X
      if (!is.null(ave_x)) {
        for (vnm in names(ave_x)) {
          vec <- as.numeric(ave_x[[vnm]])
          ave_rows[[length(ave_rows) + 1L]] <- data.frame(view = vnm,
                                                         comp = paste0("comp", seq_along(vec)),
                                                         ave = vec)
        }
      }
      if (length(ave_rows) > 0L) {
        write_tsv(do.call(rbind, ave_rows), file.path(out_dir, "mixomics_diablo_ave.tsv"))
      } else {
        write_tsv(data.frame(view = character(0), comp = character(0), ave = numeric(0)),
                  file.path(out_dir, "mixomics_diablo_ave.tsv"))
      }
    }
  }
  if (!file.exists(file.path(out_dir, "mixomics_diablo_status.tsv"))) {
    write_tsv(data.frame(status = mix_status, reason = mix_reason, version = mix_version,
                         ncomp = mix_ncomp_out, n_samples = n_samples, n_views = length(view_names)),
              file.path(out_dir, "mixomics_diablo_status.tsv"))
  }
  mofa2_installed <- requireNamespace("MOFA2", quietly = TRUE)
  mofa2_status <- if (mofa2_installed) "package_installed_backend_not_run" else "not_available"
  summary_df <- data.frame(
    metric = c("n_samples", "n_views", "n_pairs", "mixomics_status", "mixomics_version",
               "mofa2_status", "alpha", "seed"),
    value = c(n_samples, length(view_names), choose(length(view_names), 2),
              mix_status, mix_version, mofa2_status, alpha, seed)
  )
  write_tsv(summary_df, file.path(out_dir, "ref_summary.tsv"))
  write_tsv(data.frame(status = "ok", reason = ""), file.path(out_dir, "ref_status.tsv"))
}

mode <- as.character(get_opt("mode", "gene"))
if (identical(mode, "gene")) {
  gene_mode()
} else if (identical(mode, "sample")) {
  sample_mode()
} else {
  stop("unknown mode: ", mode)
}
