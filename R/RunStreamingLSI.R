lsi_cache_operator <- function(
  mat,
  keep,
  sums,
  idf,
  row_map,
  row_nnz,
  method,
  scale_factor,
  threads,
  path,
  verbose
) {
  cells <- ncol(mat)
  features <- length(keep)
  files <- thismatrix::disk_lsi_cache_build(
    x = mat,
    col_sums = sums,
    idf_full = idf,
    row_map = row_map,
    n_kept = features,
    cache_dir = path,
    method = method,
    scale_factor = scale_factor,
    row_nnz_kept = row_nnz[keep],
    cores = threads
  )
  if (isTRUE(verbose)) {
    message("LSI temporary TF-IDF blocks ready")
  }
  function(vt) {
    thismatrix::disk_lsi_cache_aat(
      band_files = files,
      n_cells = cells,
      qt = vt,
      cores = threads
    )
  }
}

lsi_adaptive_krylov <- function(
  n_cells,
  k,
  width,
  seed,
  tol,
  max_iter,
  multiply,
  project,
  operator,
  verbose
) {
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed())
  set.seed(seed)
  next_q <- qr.Q(qr(matrix(
    stats::rnorm(as.double(n_cells) * width),
    n_cells,
    width
  )))
  basis <- NULL
  h <- NULL
  cached <- !is.null(operator)
  passes <- if (cached) 2L else 1L
  history <- list()
  for (it in seq_len(max_iter)) {
    basis <- cbind(basis, next_q)
    size <- ncol(basis)
    last <- seq.int(size - ncol(next_q) + 1L, size)
    z <- if (cached) {
      t(operator(t(next_q)))
    } else {
      t(project(multiply(t(next_q)))$Bt)
    }
    passes <- passes + if (cached) 1L else 2L
    coeff <- crossprod(basis, z)
    z <- z - basis %*% coeff
    correction <- crossprod(basis, z)
    z <- z - basis %*% correction
    coeff <- coeff + correction
    if (is.null(h)) {
      h <- coeff
    } else {
      h <- cbind(rbind(h, t(coeff[seq_len(nrow(h)), , drop = FALSE])), coeff)
    }
    h[last, last] <- (h[last, last, drop = FALSE] +
      t(h[last, last, drop = FALSE])) /
      2
    eig <- eigen(h, symmetric = TRUE)
    values <- eig$values[seq_len(k)]
    if (
      !all(is.finite(values)) ||
        min(values) <= max(values) * .Machine$double.eps
    ) {
      stop(
        "RunLSI: insufficient numerical rank for adaptive LSI.",
        call. = FALSE
      )
    }
    weights <- eig$vectors[, seq_len(k), drop = FALSE]
    estimate <- max(
      sqrt(colSums((z %*% weights[last, , drop = FALSE])^2)) / values
    )
    left <- right <- NA_real_
    remaining <- n_cells - size
    if (remaining > 0L && it < max_iter) {
      step <- svd(z, nu = min(ncol(z), remaining), nv = 0L)
      rank <- min(
        remaining,
        sum(step$d > eig$values[1L] * .Machine$double.eps * 64)
      )
      if (rank > 0L) next_q <- step$u[, seq_len(rank), drop = FALSE]
    } else {
      rank <- 0L
    }
    if (estimate <= tol || rank == 0L) {
      embeddings <- basis %*% weights
      singular <- sqrt(values)
      av <- multiply(t(embeddings))
      ut <- av / singular
      right <- sqrt(rowSums((av - ut * singular)^2)) / singular
      rm(av)
      check <- project(ut)
      left <- sqrt(rowSums((check$Bt - t(embeddings) * singular)^2)) / singular
      passes <- passes + 2L
    }
    measured <- max(left, right)
    history[[it]] <- c(
      iteration = it,
      basis = size,
      estimate = estimate,
      verified = measured
    )
    if (isTRUE(verbose)) {
      label <- if (is.finite(measured)) {
        sprintf("verified residual %.4g", measured)
      } else {
        sprintf("estimated residual %.4g", estimate)
      }
      message(sprintf("LSI iteration %d, basis %d, %s", it, size, label))
    }
    converged <- is.finite(measured) && measured <= tol
    if (converged || rank == 0L) break
  }
  if (!converged) {
    warning(
      sprintf(
        "Adaptive LSI did not converge in %d iterations (residual %.4g, tolerance %.4g).",
        it,
        measured,
        tol
      ),
      call. = FALSE
    )
  }
  list(
    embeddings = embeddings,
    loadings = t(ut),
    singular = singular,
    left = left,
    right = right,
    frob2 = check$frob2,
    passes = passes,
    basis = size,
    iterations = it,
    converged = converged,
    history = do.call(rbind, history)
  )
}

#' @rdname RunStreamingLSI
#' @name RunLSI
#' @title Latent semantic indexing for in-memory and disk-backed counts
#'
#' @details
#' RunLSI selects the count operator from the input storage. RunStreamingLSI
#' is an alias with the same arguments, defaults, and results.
#'
#' @md
#' @description
#' Reuse normalized peak data and selected features for truncated SVD (Latent Semantic
#' Indexing) via chunk-size-invariant randomized block Krylov iteration directly on
#' in-memory `dgCMatrix` or native 64-bit out-of-core `DiskMatrix` chromatin
#' assays without loading the full TF-IDF matrix in memory or forming a feature-by-feature
#' Gram matrix. Raw counts remain supported for compatibility. Explicit TF-IDF parameters select the counts path. By default the solver verifies both singular equations and stops at a relative residual of 1e-7.
#'
#' @param object A `Seurat` object (or sparse/`DiskMatrix` for direct calls).
#' @param assay Chromatin assay name; defaults to `DefaultAssay(object)`.
#' @param layer Count layer name, default `"counts"`.
#' @param features Optional character vector of features to retain. `NULL`
#'   retains all features with total count at least `min.counts` and detected
#'   cells at least `min.cells`.
#' @param n Number of LSI components to compute, default `50L`.
#' @param method TF-IDF variant matching `Signac::RunTFIDF`:
#'   `1` = log1p(TF * IDF * scale.factor), `2` = TF * log(1 + IDF),
#'   `3` = log(1 + TF * scale.factor) * log(1 + IDF), `4` = IDF only.
#' @param scale.factor Scale factor for methods 1 and 3, default `10000`.
#' @param min.cells Minimum detected cells per feature to retain when
#'   `features = NULL`, default `1L`.
#' @param min.counts Minimum total count per feature to retain when
#'   `features = NULL`, default `1L`.
#' @param n.iter Number of fused subspace power iterations (`A A^T Q`),
#'   default `4L` in fixed mode. Setting `tol` enables adaptive iteration up to `max.iter`.
#' @param oversample Extra subspace columns beyond `n`, default `20L`.
#' @param block.krylov Use a block Krylov basis. Required for adaptive mode.
#' @param tol Positive tolerance on both relative residuals. Verified block Krylov uses 1e-7 when both tol and n.iter are omitted. Explicit NULL or n.iter alone selects fixed iterations.
#' @param max.iter Maximum adaptive iterations. A missed target returns a warning and `converged = FALSE`.
#' @param cache.tfidf Reuse temporary TF-IDF blocks. Defaults to TRUE for adaptive disk runs with multiple iterations.
#' @param chunk.size Cells processed per streaming chunk, default `10000L`.
#' @param verify.residual Verify both residuals against the counts. Required for adaptive mode.
#'   The two relative residuals are
#'   `||A v_r - sigma_r u_r||_2 / sigma_r` and
#'   `||A^T u_r - sigma_r v_r||_2 / sigma_r`, default `TRUE`.
#' @param scale.embeddings Whether to z-score each cell embedding column
#'   (matching `Signac::RunSVD` default `TRUE`).
#' @param scale.max Optional symmetric clipping threshold when
#'   `scale.embeddings = TRUE`.
#' @param reduction.name Reduction slot name, default `"lsi"`.
#' @param reduction.key Reduction key prefix, default `"LSI_"`.
#' @param seed Random seed for the chunk-size-invariant Gaussian sketch.
#' @param cores Number of OpenMP threads (`NULL` uses scop default).
#' @param verbose Whether to log progress messages.
#'
#' @return The input `Seurat` object with the `"lsi"` `DimReduc` attached and
#'   full streaming/residual diagnostics in `Misc(object[[reduction.name]])`.
#'   Matrix input returns a list with embeddings, loadings, singular values and diagnostics.
#' @export
RunLSI <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  n = 50L,
  method = 1L,
  scale.factor = 10000,
  min.cells = 1L,
  min.counts = 1L,
  n.iter = 4L,
  oversample = 20L,
  block.krylov = TRUE,
  chunk.size = 10000L,
  verify.residual = TRUE,
  scale.embeddings = TRUE,
  scale.max = NULL,
  reduction.name = "lsi",
  reduction.key = "LSI_",
  seed = 42L,
  cores = NULL,
  verbose = TRUE,
  tol = NULL,
  max.iter = 40L,
  cache.tfidf = NULL
) {
  if (
    missing(tol) &&
      missing(n.iter) &&
      isTRUE(block.krylov) &&
      isTRUE(verify.residual)
  ) {
    tol <- 1e-7
  }
  if (!is.null(tol)) {
    if (
      !is.numeric(tol) ||
        length(tol) != 1L ||
        !is.finite(tol) ||
        tol <= 0 ||
        !is.numeric(max.iter) ||
        length(max.iter) != 1L ||
        !is.finite(max.iter) ||
        max.iter < 1 ||
        max.iter > .Machine$integer.max ||
        max.iter != floor(max.iter)
    ) {
      stop(
        "Adaptive LSI requires positive finite tol and positive integer max.iter.",
        call. = FALSE
      )
    }
    if (
      !is.null(cache.tfidf) &&
        (!is.logical(cache.tfidf) ||
          length(cache.tfidf) != 1L ||
          is.na(cache.tfidf))
    ) {
      stop("cache.tfidf must be TRUE, FALSE or NULL.", call. = FALSE)
    }
    if (!isTRUE(verify.residual) || !isTRUE(block.krylov)) {
      stop(
        "Adaptive LSI requires verify.residual and block.krylov.",
        call. = FALSE
      )
    }
  }
  custom_tfidf <- !missing(method) || !missing(scale.factor)
  input <- lsi_input(
    object,
    assay,
    layer,
    features,
    scale.factor,
    missing(layer) && !custom_tfidf,
    custom_tfidf
  )
  is_srt <- inherits(object, "Seurat")
  mat <- input$matrix
  assay <- input$assay
  features <- input$features
  scale.factor <- input$scale
  n_feat <- nrow(mat)
  n_cells <- ncol(mat)
  if (n_feat < 2L || n_cells < 2L) {
    log_message("RunLSI: input matrix is too small", message_type = "error")
  }
  method <- as.integer(method)
  if (!method %in% 1:4) {
    log_message("RunLSI: method must be 1, 2, 3, or 4", message_type = "error")
  }
  n_threads <- normalize_thread_count(cores)
  chunk_size <- as.integer(max(1L, min(floor(chunk.size), n_cells)))
  starts <- seq.int(1L, n_cells, by = chunk_size)
  n_chunks <- length(starts)

  is_disk <- inherits(mat, "DiskMatrix")
  if (!is_disk && !inherits(mat, "dgCMatrix")) {
    mat <- methods::as(mat, "dgCMatrix")
  }
  batch_blocks <- max(4L, min(32L, n_threads * 2L))

  get_chunk <- function(s, e) {
    if (n_chunks == 1L) {
      list(p = mat@p, i = mat@i, x = mat@x, ncol = ncol(mat))
    } else {
      sub <- mat[, s:e, drop = FALSE]
      list(p = sub@p, i = sub@i, x = sub@x, ncol = ncol(sub))
    }
  }

  if (is_disk) {
    mres <- thismatrix::disk_lsi_marginals(
      mat,
      use_cached_stats = TRUE,
      cores = n_threads
    )
    col_sums <- as.numeric(mres$col_sums)
    row_sums <- as.numeric(mres$row_sums)
    row_nnz <- as.numeric(mres$row_nnz)
  } else {
    col_sums <- numeric(n_cells)
    row_sums <- numeric(n_feat)
    row_nnz <- numeric(n_feat)
    for (s in starts) {
      e <- min(n_cells, s + chunk_size - 1L)
      sub <- get_chunk(s, e)
      mres <- lsi_marginals_chunk_cpp(sub$p, sub$i, sub$x, n_feat, sub$ncol)
      col_sums[s:e] <- mres$col_sums
      row_sums <- row_sums + mres$row_sums
      row_nnz <- row_nnz + mres$row_nnz
    }
  }

  if (input$prepared && is.null(features)) {
    keep_mask <- row_sums > 0
  } else if (is.null(features)) {
    keep_mask <- (row_sums >= min.counts) & (row_nnz >= min.cells)
  } else {
    rn <- rownames(mat)
    keep_mask <- (rn %in% features) & (row_sums > 0)
  }
  keep_idx <- which(keep_mask)
  n_kept <- length(keep_idx)
  if (n_kept < 2L) {
    log_message(
      "RunLSI: fewer than 2 valid features retained",
      message_type = "error"
    )
  }

  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
    log_message("RunLSI: n must be a positive integer", message_type = "error")
  }
  if (
    !is.numeric(oversample) ||
      length(oversample) != 1L ||
      !is.finite(oversample) ||
      oversample < 0
  ) {
    log_message(
      "RunLSI: oversample must be a non-negative integer",
      message_type = "error"
    )
  }
  k_req <- as.integer(min(floor(n), n_kept - 1L, n_cells - 1L))
  if (k_req < 1L) {
    log_message(
      "RunLSI: insufficient matrix rank for requested n",
      message_type = "error"
    )
  }
  b <- as.integer(min(k_req + floor(oversample), n_kept, n_cells))

  reported_method <- method
  op <- lsi_transform(input, method, row_sums, col_sums)
  method <- op$method
  col_sums <- op$depth
  idf_use <- op$weights
  mres <- sub <- input <- op <- row_sums <- keep_mask <- NULL

  row_map <- rep.int(-1L, n_feat)
  row_map[keep_idx] <- seq_len(n_kept) - 1L

  multiply <- function(vt) {
    out <- matrix(0, nrow(vt), n_kept)
    if (is_disk) {
      thismatrix::disk_lsi_rmul(
        mat,
        col_sums = col_sums,
        idf_full = idf_use,
        row_map = row_map,
        n_kept = n_kept,
        vt = vt,
        yt_acc = out,
        method = method,
        scale_factor = scale.factor,
        batch_blocks = batch_blocks,
        cores = n_threads
      )
    } else {
      for (s in starts) {
        e <- min(n_cells, s + chunk_size - 1L)
        sub <- get_chunk(s, e)
        lsi_tfidf_rmul_chunk_cpp(
          sub$p,
          sub$i,
          sub$x,
          n_feat,
          sub$ncol,
          col_sums[s:e],
          idf_use,
          row_map,
          n_kept,
          method,
          scale.factor,
          vt[, s:e, drop = FALSE],
          out,
          n_threads
        )
      }
    }
    out
  }
  project <- function(qt) {
    if (is_disk) {
      return(thismatrix::disk_lsi_project(
        mat,
        col_sums = col_sums,
        idf_full = idf_use,
        row_map = row_map,
        n_kept = n_kept,
        qt = qt,
        method = method,
        scale_factor = scale.factor,
        cores = n_threads
      ))
    }
    bt <- matrix(0, nrow(qt), n_cells)
    total <- 0
    for (s in starts) {
      e <- min(n_cells, s + chunk_size - 1L)
      sub <- get_chunk(s, e)
      piece <- lsi_tfidf_project_chunk_cpp(
        sub$p,
        sub$i,
        sub$x,
        n_feat,
        sub$ncol,
        col_sums[s:e],
        idf_use,
        row_map,
        n_kept,
        method,
        scale.factor,
        qt,
        n_threads
      )
      bt[, s:e] <- piece$Bt_chunk
      total <- total + piece$frob2
    }
    list(Bt = bt, frob2 = total)
  }
  if (!is.null(tol)) {
    cached <- if (is.null(cache.tfidf)) {
      is_disk && max.iter > 1L
    } else {
      cache.tfidf
    }
    operator <- NULL
    if (cached) {
      path <- tempfile("lsi-")
      if (!dir.create(path)) {
        stop("Cannot create LSI scratch directory.")
      }
      on.exit(unlink(path, recursive = TRUE), add = TRUE)
      operator <- lsi_cache_operator(
        mat,
        keep_idx,
        col_sums,
        idf_use,
        row_map,
        row_nnz,
        method,
        scale.factor,
        n_threads,
        path,
        verbose
      )
    }
    row_nnz <- NULL
    fit <- lsi_adaptive_krylov(
      n_cells,
      k_req,
      b,
      seed,
      tol,
      as.integer(max.iter),
      multiply,
      project,
      operator,
      verbose
    )
    embeddings <- fit$embeddings
    loadings <- fit$loadings
    singular <- fit$singular
    left_residuals <- fit$left
    right_residuals <- fit$right
    n_passes <- fit$passes
    b_proj <- fit$basis
    frob2_total <- fit$frob2
    use_bk <- TRUE
    n.iter <- fit$iterations
    fit$embeddings <- fit$loadings <- NULL
    operator <- NULL
  } else {
    Yt <- matrix(0.0, nrow = b, ncol = n_kept)
    if (is_disk) {
      thismatrix::disk_lsi_sketch(
        mat,
        col_sums = col_sums,
        idf_full = idf_use,
        row_map = row_map,
        n_kept = n_kept,
        yt_acc = Yt,
        method = method,
        scale_factor = as.double(scale.factor),
        seed = as.integer(seed),
        batch_blocks = batch_blocks,
        cores = n_threads
      )
    } else {
      for (s in starts) {
        e <- min(n_cells, s + chunk_size - 1L)
        sub <- get_chunk(s, e)
        lsi_tfidf_random_sketch_chunk_cpp(
          p = sub$p,
          i = sub$i,
          x = sub$x,
          nrow = n_feat,
          ncol_chunk = sub$ncol,
          cell_offset = as.integer(s - 1L),
          col_sums_chunk = col_sums[s:e],
          idf_full = idf_use,
          row_map = row_map,
          n_kept = n_kept,
          method = method,
          scale_factor = as.double(scale.factor),
          seed = as.integer(seed),
          Yt_acc = Yt,
          n_threads = n_threads
        )
      }
    }
    qr_res <- lsi_wide_qr_cpp(Yt, n_threads = n_threads)
    Qt <- qr_res$Qt
    rm(Yt, qr_res)

    use_bk <- isTRUE(block.krylov) && as.integer(n.iter) > 0L
    max_basis <- as.integer(min(n_kept, n_cells))
    max_blocks <- max(1L, as.integer(floor(max_basis / b)))
    krylov_blocks <- if (use_bk) list(Qt) else NULL

    Zt <- matrix(0.0, nrow = b, ncol = n_kept)
    for (it in seq_len(as.integer(n.iter))) {
      Zt[] <- 0.0
      if (is_disk) {
        thismatrix::disk_lsi_fused_aat(
          mat,
          col_sums = col_sums,
          idf_full = idf_use,
          row_map = row_map,
          n_kept = n_kept,
          qt = Qt,
          zt_acc = Zt,
          method = method,
          scale_factor = as.double(scale.factor),
          batch_blocks = batch_blocks,
          cores = n_threads
        )
      } else {
        for (s in starts) {
          e <- min(n_cells, s + chunk_size - 1L)
          sub <- get_chunk(s, e)
          lsi_tfidf_fused_aat_chunk_cpp(
            p = sub$p,
            i = sub$i,
            x = sub$x,
            nrow = n_feat,
            ncol_chunk = sub$ncol,
            col_sums_chunk = col_sums[s:e],
            idf_full = idf_use,
            row_map = row_map,
            n_kept = n_kept,
            method = method,
            scale_factor = as.double(scale.factor),
            Qt = Qt,
            Zt_acc = Zt,
            n_threads = n_threads
          )
        }
      }
      qr_res <- lsi_wide_qr_cpp(Zt, n_threads = n_threads)
      Qt <- qr_res$Qt
      rm(qr_res)
      if (use_bk) {
        krylov_blocks[[length(krylov_blocks) + 1L]] <- Qt
        if (length(krylov_blocks) > max_blocks) {
          krylov_blocks[[1L]] <- NULL
        }
      }
    }
    rm(Zt)

    if (use_bk) {
      Kt_raw <- if (length(krylov_blocks) == 1L) {
        krylov_blocks[[1L]]
      } else {
        do.call(rbind, krylov_blocks)
      }
      rm(krylov_blocks)
      if (nrow(Kt_raw) > max_basis) {
        Kt_raw <- Kt_raw[
          seq.int(nrow(Kt_raw) - max_basis + 1L, nrow(Kt_raw)),
          ,
          drop = FALSE
        ]
      }
      qr_k <- lsi_wide_qr_cpp(Kt_raw, n_threads = n_threads)
      rm(Kt_raw)
      valid <- which(diag(qr_k$R) != 0)
      if (length(valid) < 1L) {
        log_message(
          "RunLSI: Krylov subspace has numerical rank 0",
          message_type = "error"
        )
      }
      Qt <- if (length(valid) == nrow(qr_k$Qt)) {
        qr_k$Qt
      } else {
        qr_k$Qt[valid, , drop = FALSE]
      }
      rm(qr_k)
    }

    b_proj <- nrow(Qt)

    pres <- project(Qt)
    Bt <- pres$Bt
    frob2_total <- pres$frob2
    rm(pres)

    qr_b <- lsi_wide_qr_cpp(Bt, n_threads = n_threads)
    if (qr_b$rank < 1L) {
      log_message(
        "RunLSI: projected matrix has numerical rank 0",
        message_type = "error"
      )
    }
    k_req <- as.integer(min(k_req, qr_b$rank))
    sv <- svd(qr_b$R, nu = k_req, nv = k_req)
    singular <- as.numeric(sv$d[seq_len(k_req)])
    embeddings_t <- crossprod(sv$u, qr_b$Qt) # k_req x n_cells
    embeddings <- t(embeddings_t)
    loadings_t <- crossprod(sv$v, Qt) # k_req x n_kept
    loadings <- t(loadings_t)

    AtU_t <- crossprod(sv$v, Bt) # k_req x n_cells
    left_residuals <- rep(NA_real_, k_req)
    for (r in seq_len(k_req)) {
      if (singular[r] > 0) {
        d_left <- AtU_t[r, ] - singular[r] * embeddings_t[r, ]
        left_residuals[r] <- sqrt(sum(d_left * d_left)) / singular[r]
      }
    }
    rm(Bt, AtU_t, qr_b, Qt)

    right_residuals <- rep(NA_real_, k_req)
    n_passes <- 3L + as.integer(n.iter)
    if (isTRUE(verify.residual)) {
      AVt <- multiply(embeddings_t)
      n_passes <- n_passes + 1L
      for (r in seq_len(k_req)) {
        if (singular[r] > 0) {
          d_right <- AVt[r, ] - singular[r] * loadings[, r]
          right_residuals[r] <- sqrt(sum(d_right * d_right)) / singular[r]
        }
      }
      rm(AVt)
    }
    rm(embeddings_t, loadings_t)
  }

  for (r in seq_len(k_req)) {
    if (loadings[which.max(abs(loadings[, r])), r] < 0) {
      loadings[, r] <- -loadings[, r]
      embeddings[, r] <- -embeddings[, r]
    }
  }
  comp_names <- paste0(reduction.key, seq_len(k_req))
  sdev_signac <- singular / sqrt(max(1.0, as.double(n_kept) - 1.0))

  norm_embeddings <- embeddings
  if (is_srt) {
    embeddings <- NULL
  }
  if (isTRUE(scale.embeddings)) {
    for (r in seq_len(k_req)) {
      col_v <- norm_embeddings[, r]
      mu_r <- mean(col_v)
      sd_r <- stats::sd(col_v)
      if (is.finite(sd_r) && sd_r > 0) {
        norm_embeddings[, r] <- (col_v - mu_r) / sd_r
      } else {
        norm_embeddings[, r] <- 0.0
      }
    }
    if (!is.null(scale.max) && is.finite(scale.max)) {
      norm_embeddings[norm_embeddings > scale.max] <- scale.max
      norm_embeddings[norm_embeddings < -scale.max] <- -scale.max
    }
  }
  rownames(norm_embeddings) <- colnames(mat)
  colnames(norm_embeddings) <- comp_names
  rownames(loadings) <- rownames(mat)[keep_idx]
  colnames(loadings) <- comp_names

  misc_info <- list(
    algorithm = if (use_bk) {
      "randomized_block_krylov"
    } else {
      "randomized_subspace_iteration"
    },
    block_krylov = use_bk,
    krylov_basis_dim = b_proj,
    method = reported_method,
    scale_factor = scale.factor,
    scale_embeddings = isTRUE(scale.embeddings),
    n_features_input = n_feat,
    n_features_retained = n_kept,
    n_cells = n_cells,
    n_iter = as.integer(n.iter),
    oversample = as.integer(oversample),
    streaming_passes = n_passes,
    is_out_of_core = is_disk,
    frobenius_norm_sq = frob2_total,
    variance_captured = if (frob2_total > 0) {
      sum(singular^2) / frob2_total
    } else {
      NA_real_
    },
    singular_values = singular,
    left_relative_residuals = left_residuals,
    right_relative_residuals = right_residuals,
    max_relative_residual = if (all(is.na(right_residuals))) {
      max(left_residuals, na.rm = TRUE)
    } else {
      max(c(left_residuals, right_residuals), na.rm = TRUE)
    }
  )

  if (!is.null(tol)) {
    misc_info$algorithm <- "adaptive_block_krylov"
    misc_info$converged <- fit$converged
    misc_info$cache_tfidf <- cached
    misc_info$input_passes <- if (cached) n_passes - n.iter else n_passes
    misc_info$scratch_passes <- if (cached) n.iter else 0L
    misc_info$tolerance <- tol
    misc_info$max_iter <- as.integer(max.iter)
    misc_info$residual_history <- fit$history
  }

  if (!is_srt) {
    return(list(
      embeddings = norm_embeddings,
      raw_embeddings = embeddings,
      loadings = loadings,
      stdev = sdev_signac,
      d = singular,
      misc = misc_info
    ))
  }

  dr <- SeuratObject::CreateDimReducObject(
    embeddings = norm_embeddings,
    loadings = loadings,
    stdev = sdev_signac,
    key = reduction.key,
    assay = assay,
    misc = misc_info
  )
  if (inherits(object[[assay]], "Assay5")) {
    object@assays[[assay]]@misc[["scop_modality"]] <- "ATAC"
  }
  object[[reduction.name]] <- dr
  if (isTRUE(verbose)) {
    log_message(
      "RunLSI finished: {n_cells} cells x {n_kept} features, {k_req} dims, {n_passes} passes, max rel residual = {signif(misc_info$max_relative_residual, 3)}"
    )
  }
  object
}

#' @rdname RunStreamingLSI
#' @export
RunStreamingLSI <- RunLSI

has_peak_tfidf <- function(a) {
  if (inherits(a, "Assay5")) {
    data <- a@layers[["data"]]
    if (is_disk_matrix(data)) {
      return(
        identical(data@transform, "tfidf") || isTRUE(attr(data, "scop_tfidf"))
      )
    }
    return(
      !is.null(data) &&
        (isTRUE(attr(data, "scop_tfidf")) ||
          !is.null(a@misc[["scop_tfidf_scale"]]))
    )
  }
  inherits(a, "Assay") &&
    (isTRUE(attr(a@data, "scop_tfidf")) ||
      !is.null(a@misc[["scop_tfidf_scale"]]))
}

run_count_lsi <- function(
  object,
  assay,
  features,
  n,
  name,
  key,
  seed,
  cores,
  verbose,
  params,
  layer = NULL
) {
  args <- list(
    object = object,
    assay = assay,
    layer = layer,
    features = features,
    n = n,
    reduction.name = name,
    reduction.key = key,
    seed = seed,
    cores = cores,
    verbose = verbose
  )
  if (is.null(cores)) {
    args$cores <- NULL
  }
  if (
    length(params) &&
      (is.null(names(params)) ||
        anyDuplicated(names(params)) ||
        !all(
          names(params) %in%
            setdiff(
              names(formals(RunLSI)),
              c(names(args), "min.cells", "min.counts")
            )
        ))
  ) {
    stop("Use named RunLSI options in linear_reduction_params.", call. = FALSE)
  }
  if (is.null(layer)) {
    args$layer <- NULL
  }
  do.call(RunLSI, c(args, params))
}

lsi_input <- function(
  object,
  assay,
  layer,
  features,
  scale.factor,
  auto_layer,
  custom_tfidf
) {
  is_srt <- inherits(object, "Seurat")
  if (is_srt) {
    assay <- assay %||% SeuratObject::DefaultAssay(object)
    a <- object[[assay]]
    if (auto_layer && has_peak_tfidf(a)) {
      layer <- "data"
    }
    if (identical(layer, "data") && is.null(features)) {
      selected <- SeuratObject::VariableFeatures(a)
      if (length(selected)) features <- selected
    }
    mat <- GetAssayData5(object, assay = assay, layer = layer)
    if (
      inherits(object[[assay]], "Assay5") &&
        identical(object[[assay]]@misc[["scop_modality"]], "RNA")
    ) {
      stop("LSI conflicts with the recorded RNA modality.", call. = FALSE)
    }
  } else {
    mat <- object
  }

  types <- attr(mat, "feature_type", exact = TRUE)
  if (!is.null(types) && !all(types == "Peaks")) {
    stop("Select only Peaks before running LSI.", call. = FALSE)
  }
  depth <- weights <- NULL
  lazy <- is_disk_matrix(mat) && identical(mat@transform, "tfidf")
  prepared <- lazy ||
    isTRUE(attr(mat, "scop_tfidf")) ||
    (is_srt && identical(layer, "data"))
  if (prepared && custom_tfidf) {
    stop(
      "TFIDF options require raw counts. Select layer = 'counts'.",
      call. = FALSE
    )
  }
  if (
    prepared &&
      !lazy &&
      is_disk_matrix(mat) &&
      !identical(mat@transform, "none")
  ) {
    stop("LSI requires TFIDF data or raw counts.", call. = FALSE)
  }
  if (lazy) {
    depth <- as.numeric(mat@col_scale)
    weights <- attr(mat@col_scale, "idf")
    if (length(weights) != mat@base_dim[1L]) {
      stop("Invalid TFIDF weights.", call. = FALSE)
    }
    if (length(mat@row_idx)) {
      weights <- weights[mat@row_idx]
    }
    scale.factor <- mat@scale_factor
    mat@dtype <- attr(mat, "storage_dtype")
    mat@transform <- "none"
    mat@col_scale <- numeric()
  } else if (prepared) {
    fitted_scale <- if (is_srt) a@misc[["scop_tfidf_scale"]]
    scale.factor <- attr(mat, "tfidf_scale") %||% fitted_scale %||% scale.factor
  }
  list(
    matrix = mat,
    assay = assay,
    features = features,
    prepared = prepared,
    depth = depth,
    weights = weights,
    scale = scale.factor
  )
}

lsi_transform <- function(input, method, totals, depth) {
  if (!is.null(input$weights)) {
    return(list(method = 1L, depth = input$depth, weights = input$weights))
  }
  if (input$prepared) {
    return(list(
      method = 4L,
      depth = rep.int(1, length(depth)),
      weights = rep.int(1, length(totals))
    ))
  }
  weights <- ifelse(totals > 0, length(depth) / totals, 0.0)
  if (method %in% c(2L, 3L)) {
    weights <- log1p(weights)
  }
  list(method = method, depth = depth, weights = weights)
}
