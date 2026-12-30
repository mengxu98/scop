#' @title Feature-preserving matched-background cis-regulatory link calibration
#'
#' @md
#' @description
#' Reconstruct cis peak-gene regulatory links across all QC-passing cCREs and
#' expressed genes (avoiding HVG or top-peak truncation), calibrated against
#' trans-chromosome background peaks matched jointly in 3D covariate space
#' `(accessibility, GC content, log1p(peak width))` via an exact KD-tree, with
#' leakage-free donor-level K-fold cross-fitting and leave-one-donor-out (LODO)
#' replication statistics.
#'
#' @param atac_mat Sparse peak-by-cell chromatin matrix or `DiskMatrix`.
#'   Disk inputs are read by feature block. Large sparse rows are cached in
#'   temporary storage while matching against the full peak universe.
#'
#' @param rna_mat Sparse gene-by-cell RNA matrix or `DiskMatrix` with
#'   identical unique cell IDs and column order as `atac_mat`.
#' @param candidates Data frame with columns `gene`, `peak`, and `distance`.
#' @param peak_meta Data frame containing `peak`, `chr`, `gc`, `width`, and
#'   optional `acc` (computed as `log1p(rowMeans(atac_mat > 0))` if omitted).
#' @param donor Optional character/factor vector of donor IDs per cell (no `NA`).
#' @param n_folds Number of donor-disjoint cross-fitting folds, default `5L`.
#' @param n_bg Number of 3D-matched trans-chromosome background peaks, default
#'   `200L`.
#' @param min_donor_cells Minimum cells per donor for LODO replication, default
#'   `15L`.
#' @param seed Random seed.
#' @param cores Number of OpenMP threads (`NULL` uses scop default).
#'
#' @return A data frame with observed correlation, 3D-matched background
#'   mean/SD, matched z-score, empirical two-sided/positive p-values, BH-FDR
#'   (`q_emp`), true donor cross-fitted `oof_signed_r` and `oof_sign_agree`,
#'   leakage-free `donor_lodo_concordance`, and 3D covariate balance errors.
#' @export
RunCalibratedCisLinks <- function(
  atac_mat,
  rna_mat,
  candidates,
  peak_meta,
  donor = NULL,
  n_folds = 5L,
  n_bg = 200L,
  min_donor_cells = 15L,
  seed = 11L,
  cores = NULL
) {
  prepare <- function(x) {
    if (is_disk_matrix(x) || inherits(x, "dgCMatrix")) {
      return(x)
    }
    methods::as(x, "dgCMatrix")
  }
  atac_mat <- prepare(atac_mat)
  rna_mat <- prepare(rna_mat)

  acells <- colnames(atac_mat)
  rcells <- colnames(rna_mat)
  if (is.null(acells) || is.null(rcells)) {
    log_message(
      "RunCalibratedCisLinks: both atac_mat and rna_mat must have non-null column (cell) names",
      message_type = "error"
    )
  }
  if (
    anyDuplicated(acells) ||
      anyDuplicated(rcells) ||
      anyNA(acells) ||
      anyNA(rcells)
  ) {
    log_message(
      "RunCalibratedCisLinks: cell names must be unique and non-missing",
      message_type = "error"
    )
  }
  if (!identical(acells, rcells)) {
    log_message(
      "RunCalibratedCisLinks: atac_mat and rna_mat cell IDs must match in identical order",
      message_type = "error"
    )
  }

  n_peaks <- nrow(atac_mat)
  n_genes <- nrow(rna_mat)
  n_cells <- ncol(atac_mat)
  pnames <- rownames(atac_mat)
  gnames <- rownames(rna_mat)
  if (
    is.null(pnames) ||
      is.null(gnames) ||
      anyDuplicated(pnames) ||
      anyDuplicated(gnames)
  ) {
    log_message(
      "RunCalibratedCisLinks: atac_mat and rna_mat must have unique non-null rownames",
      message_type = "error"
    )
  }

  if (!"peak" %in% colnames(peak_meta)) {
    peak_meta$peak <- rownames(peak_meta)
  }
  pm_idx <- match(pnames, peak_meta$peak)
  if (anyNA(pm_idx)) {
    log_message(
      "RunCalibratedCisLinks: peak_meta missing entries for atac_mat peaks",
      message_type = "error"
    )
  }
  pm <- peak_meta[pm_idx, , drop = FALSE]
  chr_chr <- as.character(pm$chr)
  peak_chr <- ifelse(
    is.na(chr_chr) | !nzchar(chr_chr),
    NA_integer_,
    as.integer(factor(chr_chr))
  )
  peak_gc <- as.numeric(pm$gc)
  peak_width <- ifelse(
    is.finite(as.numeric(pm$width)) & as.numeric(pm$width) >= 0,
    log1p(as.numeric(pm$width)),
    NA_real_
  )
  peak_acc <- if ("acc" %in% colnames(pm)) {
    as.numeric(pm$acc)
  } else {
    if (inherits(atac_mat, "dgCMatrix") && !anyNA(atac_mat@x)) {
      log1p(disk_row_nnz(atac_mat) / n_cells)
    } else {
      log1p(disk_row_means(atac_mat > 0))
    }
  }

  cand_g <- match(as.character(candidates$gene), gnames)
  cand_p <- match(as.character(candidates$peak), pnames)
  keep_c <- !is.na(cand_g) & !is.na(cand_p)
  if (!any(keep_c)) {
    log_message(
      "RunCalibratedCisLinks: no valid candidate (gene, peak) pairs matched",
      message_type = "error"
    )
  }
  cand_g <- as.integer(cand_g[keep_c])
  cand_p <- as.integer(cand_p[keep_c])
  cand_d <- as.numeric(candidates$distance[keep_c])

  donor_id <- integer(0)
  fold_id <- integer(0)
  if (!is.null(donor)) {
    if (
      length(donor) != n_cells ||
        anyNA(donor) ||
        any(!nzchar(as.character(donor)))
    ) {
      log_message(
        "RunCalibratedCisLinks: donor must have length n_cells with no NA or empty values",
        message_type = "error"
      )
    }
    dfac <- factor(as.character(donor))
    donor_id <- as.integer(dfac)
    n_don <- nlevels(dfac)
    if (n_don >= 2L && n_folds >= 2L) {
      set.seed(seed)
      k_f <- min(as.integer(n_folds), n_don)
      don_folds <- rep(seq_len(k_f), length.out = n_don)[sample.int(n_don)]
      fold_id <- as.integer(don_folds[donor_id])
    }
  }

  n_threads <- normalize_thread_count(cores)
  gene_map <- NULL
  if (is_disk_matrix(rna_mat)) {
    gene_map <- sort(unique(cand_g))
    rna_mat <- rna_mat[gene_map, , drop = FALSE]
    cand_g <- match(cand_g, gene_map)
    n_genes <- length(gene_map)
  }
  slots <- function(x) {
    if (!is_disk_matrix(x)) {
      return(list(p = x@p, i = x@i, x = x@x))
    }
    cumulative <- NULL
    if (
      !length(x@row_idx) && !length(x@col_idx) && identical(x@transform, "none")
    ) {
      detected <- disk_row_nnz(x)
      if (sum(detected) == x@nnz) {
        cumulative <- c(0, cumsum(as.double(detected)))
      }
    }
    width <- max(1, floor(2^22 / ncol(x)))
    read <- function(first) {
      last <- if (is.null(cumulative)) {
        min(nrow(x), first + width - 1)
      } else {
        max(first, findInterval(cumulative[first] + 2^20, cumulative) - 1L)
      }
      disk_ensure_dgc(x, features = seq.int(first, last))
    }
    list(p = read, i = integer(), x = numeric())
  }
  atac <- slots(atac_mat)
  rna <- slots(rna_mat)
  res <- cis_link_calibrated_cpp(
    atac_p = atac$p,
    atac_i = atac$i,
    atac_x = atac$x,
    n_peaks = n_peaks,
    n_cells = n_cells,
    rna_p = rna$p,
    rna_i = rna$i,
    rna_x = rna$x,
    n_genes = n_genes,
    cand_gene = cand_g,
    cand_peak = cand_p,
    cand_dist = cand_d,
    peak_chr = peak_chr,
    peak_acc = peak_acc,
    peak_gc = peak_gc,
    peak_width = peak_width,
    donor_id = donor_id,
    fold_id = fold_id,
    n_bg = as.integer(n_bg),
    min_donor_cells = as.integer(min_donor_cells),
    seed = as.integer(seed),
    n_threads = n_threads
  )

  if (!is.null(gene_map)) {
    res$gene_idx <- gene_map[res$gene_idx]
  }
  res$gene <- gnames[res$gene_idx]
  res$peak <- pnames[res$peak_idx]
  res$q_emp <- stats::p.adjust(res$p_emp, method = "BH")
  res$q_emp_pos <- stats::p.adjust(res$p_emp_pos, method = "BH")
  res$q_norm <- stats::p.adjust(res$p_norm, method = "BH")
  res
}
