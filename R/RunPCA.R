pca_auto_supported <- function(object, npcs, extra_args) {
  is.matrix(object) &&
    is.numeric(object) &&
    length(extra_args) == 0L &&
    nrow(object) >= 2L &&
    ((nrow(object) <= 3000L && ncol(object) >= 2L * nrow(object)) ||
      (nrow(object) <= 5000L && ncol(object) >= 8L * nrow(object))) &&
    npcs >= 1L &&
    npcs + 1L < min(nrow(object), ncol(object))
}

pca_candidate_acceptable <- function(eigvals, npcs, min_gap = 5e-4) {
  length(eigvals) >= npcs + 1L &&
    all(is.finite(eigvals[seq_len(npcs + 1L)])) &&
    eigvals[[npcs]] > 0 &&
    (eigvals[[npcs]] - eigvals[[npcs + 1L]]) / eigvals[[npcs]] >= min_gap
}

pca_streaming_iterable <- function(
  object,
  assay = NULL,
  npcs = 50L,
  weight.by.var = TRUE,
  reduction.key = "PC_",
  feature.names = rownames(object),
  cell.names = colnames(object),
  do.center = FALSE,
  do.scale = FALSE,
  scale.max = 10,
  chunk_size = 20000L,
  cores = NULL,
  row_perm = NULL
) {
  n_feat <- nrow(object)
  n_cells <- ncol(object)
  if (n_feat < 2L || n_cells < 2L) {
    log_message(
      "pca_streaming_iterable: matrix is too small",
      message_type = "error"
    )
  }
  if (
    !is.numeric(chunk_size) ||
      length(chunk_size) != 1L ||
      !is.finite(chunk_size) ||
      chunk_size < 1
  ) {
    log_message(
      "pca_streaming_iterable: chunk_size must be a positive integer",
      message_type = "error"
    )
  }
  max_chunk <- max(1, floor(.Machine$integer.max / as.double(n_feat)))
  chunk_size <- as.integer(max(1L, min(floor(chunk_size), n_cells, max_chunk)))
  n_threads <- normalize_thread_count(cores)
  starts <- seq.int(1L, n_cells, by = chunk_size)

  if (inherits(object, "DiskMatrix")) {
    mu <- numeric(n_feat)
    sd_vec <- rep(1, n_feat)
    keep_feat <- rep(TRUE, n_feat)
    if (isTRUE(do.center) || isTRUE(do.scale)) {
      mom <- thismatrix::disk_vst_pass1(
        object,
        use_cached_stats = FALSE,
        cores = n_threads
      )
      mu <- as.numeric(mom$mean)
      m2 <- as.numeric(mom$m2)
      if (isTRUE(do.scale)) {
        var_num <- if (isTRUE(do.center)) {
          m2
        } else {
          (m2 + as.double(n_cells) * mu * mu)
        }
        sd_raw <- sqrt(pmax(var_num / max(1.0, as.double(n_cells) - 1.0), 0.0))
        keep_feat <- is.finite(sd_raw) & sd_raw > 0
        sd_vec <- sd_raw
        sd_vec[!keep_feat] <- 1.0
      }
    }
    if (isTRUE(do.scale) && !all(keep_feat)) {
      if (sum(keep_feat) < 2L) {
        log_message(
          "pca_streaming_iterable: fewer than 2 non-constant features remain",
          message_type = "error"
        )
      }
      keep_idx <- which(keep_feat)
      object <- object[keep_idx, , drop = FALSE]
      mu <- mu[keep_idx]
      sd_vec <- sd_vec[keep_idx]
      feature.names <- feature.names[keep_idx]
      if (!is.null(row_perm)) {
        row_perm <- match(row_perm[row_perm %in% keep_idx], keep_idx)
      }
      n_feat <- length(keep_idx)
    }
    npcs <- as.integer(min(npcs, n_feat - 1L, n_cells - 1L))
    if (npcs < 1L) {
      log_message(
        "pca_streaming_iterable: insufficient rank for requested npcs",
        message_type = "error"
      )
    }

    gres <- thismatrix::disk_pca_gram(
      object,
      mu = mu,
      sd = sd_vec,
      do_center = isTRUE(do.center),
      do_scale = isTRUE(do.scale),
      scale_max = as.double(scale.max),
      cores = n_threads
    )
    gram_total <- gres$gram
    row_sum_total <- as.numeric(gres$row_sum)
    rm(gres)

    total_variance <- if (n_cells > 1L) {
      v <- (diag(gram_total) -
        (row_sum_total * row_sum_total) / as.double(n_cells)) /
        (as.double(n_cells) - 1.0)
      sum(pmax(v[is.finite(v)], 0.0))
    } else {
      0.0
    }
    eig <- pca_gram_solve_cpp(
      gram_mat = gram_total,
      npcs = npcs,
      n_cells = n_cells,
      total_variance = total_variance,
      n_threads = n_threads
    )
    rm(gram_total)
    loadings_solve <- eig$loadings
    sdev <- as.numeric(eig$sdev)
    singular <- as.numeric(eig$singular)

    embeddings <- thismatrix::disk_pca_project(
      object,
      mu = mu,
      sd = sd_vec,
      loadings = loadings_solve,
      do_center = isTRUE(do.center),
      do_scale = isTRUE(do.scale),
      scale_max = as.double(scale.max),
      cores = n_threads
    )
    if (!isTRUE(weight.by.var)) {
      tol_s <- max(singular[1L], 1.0) * 1e-12
      for (j in seq_len(npcs)) {
        if (singular[j] > tol_s) {
          embeddings[, j] <- embeddings[, j] / singular[j]
        } else {
          embeddings[, j] <- 0.0
        }
      }
    }
    feature.loadings <- loadings_solve
    if (!is.null(row_perm)) {
      feature.loadings <- feature.loadings[row_perm, , drop = FALSE]
      feature.names <- feature.names[row_perm]
    }
    rownames(feature.loadings) <- feature.names
    colnames(feature.loadings) <- paste0(reduction.key, seq_len(npcs))
    rownames(embeddings) <- cell.names
    colnames(embeddings) <- colnames(feature.loadings)
    return(methods::new(
      "DimReduc",
      cell.embeddings = embeddings,
      feature.loadings = feature.loadings,
      feature.loadings.projected = matrix(nrow = 0L, ncol = 0L),
      assay.used = assay %||% "RNA",
      global = FALSE,
      stdev = sdev,
      jackstraw = methods::new("JackStrawData"),
      misc = list(total.variance = total_variance),
      key = reduction.key
    ))
  }

  # Pass 1: exact cancellation-free Chan parallel variance merge for centering/scaling
  mu <- numeric(n_feat)
  sd_vec <- rep(1, n_feat)
  keep_feat <- rep(TRUE, n_feat)
  if (isTRUE(do.center) || isTRUE(do.scale)) {
    m2 <- numeric(n_feat)
    n_tot <- 0
    for (s in starts) {
      e <- min(n_cells, s + chunk_size - 1L)
      sub <- iterable_chunk_to_csc(object, s, e)
      n_b <- as.double(sub$ncol)
      mom <- sparse_chunk_moments_cpp(sub$i, sub$x, n_feat, sub$ncol)
      if (n_tot == 0) {
        mu <- mom$mean
        m2 <- mom$m2
        n_tot <- n_b
      } else {
        delta <- mom$mean - mu
        n_new <- n_tot + n_b
        scale_b <- n_b / n_new
        mu <- mu + delta * scale_b
        m2 <- m2 + mom$m2 + delta * delta * (n_tot * scale_b)
        n_tot <- n_new
      }
    }
    if (isTRUE(do.scale)) {
      var_num <- if (isTRUE(do.center)) {
        m2
      } else {
        (m2 + as.double(n_cells) * mu * mu)
      }
      sd_raw <- sqrt(pmax(var_num / max(1.0, as.double(n_cells) - 1.0), 0.0))
      keep_feat <- is.finite(sd_raw) & sd_raw > 0
      sd_vec <- sd_raw
      sd_vec[!keep_feat] <- 1.0
    }
  }

  # Match Seurat PrepDR5 zero-variance feature filtering when scaling from raw/data layer
  if (isTRUE(do.scale) && !all(keep_feat)) {
    if (sum(keep_feat) < 2L) {
      log_message(
        "pca_streaming_iterable: fewer than 2 non-constant features remain",
        message_type = "error"
      )
    }
    keep_idx <- which(keep_feat)
    object <- object[keep_idx, , drop = FALSE]
    mu <- mu[keep_idx]
    sd_vec <- sd_vec[keep_idx]
    feature.names <- feature.names[keep_idx]
    if (!is.null(row_perm)) {
      # Preserve original user feature order for kept features
      row_perm <- match(row_perm[row_perm %in% keep_idx], keep_idx)
    }
    n_feat <- length(keep_idx)
  }

  npcs <- as.integer(min(npcs, n_feat - 1L, n_cells - 1L))
  if (npcs < 1L) {
    log_message(
      "pca_streaming_iterable: insufficient rank for requested npcs",
      message_type = "error"
    )
  }

  # Pass 2: exact chunked Gram matrix G = X_scaled %*% t(X_scaled) via cblas_dsyrk
  gram_total <- matrix(0.0, nrow = n_feat, ncol = n_feat)
  row_sum_total <- numeric(n_feat)
  for (s in starts) {
    e <- min(n_cells, s + chunk_size - 1L)
    sub <- iterable_chunk_to_csc(object, s, e)
    res <- pca_streaming_gram_chunk_cpp(
      p = sub$p,
      i = sub$i,
      x = sub$x,
      nrow = n_feat,
      ncol_chunk = sub$ncol,
      mu = mu,
      sd = sd_vec,
      do_center = isTRUE(do.center),
      do_scale = isTRUE(do.scale),
      scale_max = as.double(scale.max),
      n_threads = n_threads
    )
    gram_total <- gram_total + res$gram
    row_sum_total <- row_sum_total + res$row_sum
  }
  rm(sub, res)

  total_variance <- if (n_cells > 1L) {
    v <- (diag(gram_total) -
      (row_sum_total * row_sum_total) / as.double(n_cells)) /
      (as.double(n_cells) - 1.0)
    sum(pmax(v[is.finite(v)], 0.0))
  } else {
    0.0
  }

  # Top-npcs symmetric eigensolve (Spectra -> LAPACK dsyevr -> Armadillo)
  eig <- pca_gram_solve_cpp(
    gram_mat = gram_total,
    npcs = npcs,
    n_cells = n_cells,
    total_variance = total_variance,
    n_threads = n_threads
  )
  rm(gram_total)
  loadings_solve <- eig$loadings
  sdev <- as.numeric(eig$sdev)
  singular <- as.numeric(eig$singular)

  # Pass 3: exact chunked projection U_b = t(X_scaled_b) %*% loadings
  embeddings <- matrix(0.0, nrow = n_cells, ncol = npcs)
  for (s in starts) {
    e <- min(n_cells, s + chunk_size - 1L)
    sub <- iterable_chunk_to_csc(object, s, e)
    embeddings[s:e, ] <- pca_streaming_project_chunk_cpp(
      p = sub$p,
      i = sub$i,
      x = sub$x,
      nrow = n_feat,
      ncol_chunk = sub$ncol,
      mu = mu,
      sd = sd_vec,
      do_center = isTRUE(do.center),
      do_scale = isTRUE(do.scale),
      scale_max = as.double(scale.max),
      loadings_mat = loadings_solve,
      n_threads = n_threads
    )
  }
  if (!isTRUE(weight.by.var)) {
    tol_s <- max(singular[1L], 1.0) * 1e-12
    for (j in seq_len(npcs)) {
      if (singular[j] > tol_s) {
        embeddings[, j] <- embeddings[, j] / singular[j]
      } else {
        embeddings[, j] <- 0.0
      }
    }
  }

  feature.loadings <- loadings_solve
  if (!is.null(row_perm)) {
    feature.loadings <- feature.loadings[row_perm, , drop = FALSE]
    feature.names <- feature.names[row_perm]
  }
  rownames(feature.loadings) <- feature.names
  colnames(feature.loadings) <- paste0(reduction.key, seq_len(npcs))
  rownames(embeddings) <- cell.names
  colnames(embeddings) <- colnames(feature.loadings)
  methods::new(
    "DimReduc",
    cell.embeddings = embeddings,
    feature.loadings = feature.loadings,
    feature.loadings.projected = matrix(nrow = 0L, ncol = 0L),
    assay.used = assay %||% "RNA",
    global = FALSE,
    stdev = sdev,
    jackstraw = methods::new("JackStrawData"),
    misc = list(total.variance = total_variance),
    key = reduction.key
  )
}

#' @export
RunPCA.default <- function(
  object,
  assay = NULL,
  npcs = 50,
  rev.pca = FALSE,
  weight.by.var = TRUE,
  verbose = TRUE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.key = "PC_",
  seed.use = 42,
  approx = TRUE,
  cores = NULL,
  feature.names = rownames(object),
  cell.names = colnames(object),
  ...
) {
  if (!is.matrix(object) && !inherits(object, c("Matrix", "DiskMatrix"))) {
    log_message(
      "RunPCA supports Seurat, assay, matrix, and Matrix objects.",
      message_type = "error"
    )
  }
  dots <- list(...)
  backend <- dots[["backend"]] %||% "auto"
  backend <- match.arg(backend, c("auto", "irlba", "cpp"))
  dots[["backend"]] <- NULL
  row_perm <- dots[[".row_perm"]]
  dots[[".row_perm"]] <- NULL
  seurat_npcs <- npcs
  run_seurat <- function() {
    # Assay5 layers can omit dimnames, which are supplied separately by the
    # assay method. Restore them before calling Seurat's matrix implementation.
    obj_fallback <- if (!is.null(row_perm)) {
      object[row_perm, , drop = FALSE]
    } else {
      object
    }
    fn_fallback <- if (!is.null(row_perm)) {
      feature.names[row_perm]
    } else {
      feature.names
    }
    dimnames(obj_fallback) <- list(fn_fallback, cell.names)
    do.call(
      utils::getFromNamespace("RunPCA.default", "Seurat"),
      c(
        list(
          object = obj_fallback,
          assay = assay %||% "RNA",
          npcs = seurat_npcs,
          rev.pca = rev.pca,
          weight.by.var = weight.by.var,
          verbose = verbose,
          ndims.print = ndims.print,
          nfeatures.print = nfeatures.print,
          reduction.key = reduction.key,
          seed.use = seed.use,
          approx = approx
        ),
        dots
      )
    )
  }
  if (inherits(object, "DiskMatrix")) {
    do_center <- isTRUE(dots[["do.center"]])
    do_scale <- isTRUE(dots[["do.scale"]])
    scale_max <- dots[["scale.max"]] %||% 10
    chunk_size <- dots[["chunk_size"]] %||% 20000L
    extra_unknown <- dots[setdiff(
      names(dots),
      c("do.center", "do.scale", "scale.max", "chunk_size")
    )]
    if (
      backend %in%
        c("auto", "cpp") &&
        length(extra_unknown) == 0L &&
        !isTRUE(rev.pca) &&
        isTRUE(approx) &&
        nrow(object) >= 2L &&
        nrow(object) <= 5000L &&
        ncol(object) >= 2L
    ) {
      return(pca_streaming_iterable(
        object = object,
        assay = assay %||% "RNA",
        npcs = npcs,
        weight.by.var = weight.by.var,
        reduction.key = reduction.key,
        feature.names = feature.names,
        cell.names = cell.names,
        do.center = do_center,
        do.scale = do_scale,
        scale.max = scale_max,
        chunk_size = chunk_size,
        cores = cores,
        row_perm = row_perm
      ))
    }
    stop(
      "Streaming DiskMatrix PCA requires 2 to 5000 features, at least 2 cells, ",
      "approx = TRUE, rev.pca = FALSE and backend = 'auto' or 'cpp' without custom solver arguments. ",
      "Select features first or explicitly materialize a manageable subset.",
      call. = FALSE
    )
  }
  if (isTRUE(dots[["do.center"]]) || isTRUE(dots[["do.scale"]])) {
    if (inherits(object, "sparseMatrix")) {
      stop(
        "Explicit PCA scaling requires a dense matrix or DiskMatrix.",
        call. = FALSE
      )
    }
    force(feature.names)
    if (isTRUE(dots[["do.center"]])) {
      object <- object - rowMeans(object)
    }
    if (isTRUE(dots[["do.scale"]])) {
      scales <- sqrt(rowSums(object^2) / max(1, ncol(object) - 1))
      keep <- is.finite(scales) & scales > 0
      if (sum(keep) < 2L) {
        stop("PCA requires two non-constant features.", call. = FALSE)
      }
      object <- object[keep, , drop = FALSE] / scales[keep]
      feature.names <- feature.names[keep]
      if (!is.null(row_perm)) {
        row_perm <- match(row_perm[keep[row_perm]], which(keep))
      }
      limit <- dots[["scale.max"]] %||% 10
      if (is.finite(limit) && limit > 0) object[object > limit] <- limit
    }
    dots[c("do.center", "do.scale", "scale.max")] <- NULL
  }
  logical_flags <- list(rev.pca, weight.by.var, approx)
  if (
    !all(vapply(
      logical_flags,
      function(x) is.logical(x) && length(x) == 1L && !is.na(x),
      logical(1)
    )) ||
      !is.numeric(npcs) ||
      length(npcs) != 1L ||
      !is.finite(npcs) ||
      npcs < 1 ||
      npcs != as.integer(npcs) ||
      isTRUE(rev.pca) ||
      !isTRUE(approx) ||
      (inherits(object, "Matrix") && !identical(backend, "cpp"))
  ) {
    return(run_seurat())
  }
  if (!is.null(seed.use)) {
    set.seed(seed = seed.use)
  }
  npcs <- min(npcs, nrow(object) - 1)
  if (identical(backend, "auto") && !pca_auto_supported(object, npcs, dots)) {
    return(run_seurat())
  }
  n <- ncol(object)

  obj <- object
  if (!is.matrix(obj)) {
    obj <- as.matrix(obj)
  }
  if (!is.double(obj)) {
    storage.mode(obj) <- "double"
  }
  nv <- NULL
  native_auto <- identical(backend, "auto") &&
    pca_auto_supported(obj, npcs, dots)
  if (identical(backend, "cpp") || native_auto) {
    native_npcs <- if (native_auto) npcs + 1L else npcs
    nv <- tryCatch(
      pca_backend_run(
        obj,
        as.integer(native_npcs),
        isTRUE(weight.by.var),
        n_threads = normalize_thread_count(cores)
      ),
      error = function(e) NULL
    )
    if (
      native_auto &&
        !is.null(nv) &&
        !pca_candidate_acceptable(nv$eigvals, npcs)
    ) {
      nv <- NULL
    }
  }
  if (!is.null(nv)) {
    keep <- seq_len(npcs)
    feature.loadings <- nv$loadings[, keep, drop = FALSE]
    if (!is.null(row_perm)) {
      feature.loadings <- feature.loadings[row_perm, , drop = FALSE]
      feature.names <- feature.names[row_perm]
    }
    cell.embeddings <- nv$embeddings[, keep, drop = FALSE]
    sdev <- as.numeric(nv$sdev[keep])
    total_variance <- if (
      !is.null(nv$total_variance) && is.finite(nv$total_variance)
    ) {
      as.numeric(nv$total_variance)
    } else {
      sum(fast_row_vars(obj), na.rm = TRUE)
    }
  } else {
    if (identical(backend, "auto")) {
      # Seurat can change its default solver (e.g. EigenGramPCA in 5.6).
      # Keep fallback results exact rather than hard-coding an irlba solver.
      return(run_seurat())
    }
    if (!is.null(row_perm)) {
      obj <- obj[row_perm, , drop = FALSE]
      feature.names <- feature.names[row_perm]
    }
    total_variance <- sum(fast_row_vars(obj), na.rm = TRUE)
    pca <- do.call(
      irlba::irlba,
      c(list(A = Matrix::t(obj), nv = npcs), dots)
    )
    feature.loadings <- pca$v
    if (isTRUE(weight.by.var)) {
      cell.embeddings <- pca$u %*% diag(pca$d, nrow = length(pca$d))
    } else {
      cell.embeddings <- pca$u
    }
    sdev <- pca$d / sqrt(max(1, n - 1))
  }
  rownames(feature.loadings) <- feature.names
  colnames(feature.loadings) <- paste0(reduction.key, 1:npcs)
  rownames(cell.embeddings) <- cell.names
  colnames(cell.embeddings) <- colnames(feature.loadings)
  methods::new(
    "DimReduc",
    cell.embeddings = cell.embeddings,
    feature.loadings = feature.loadings,
    feature.loadings.projected = matrix(nrow = 0L, ncol = 0L),
    assay.used = assay %||% "RNA",
    global = FALSE,
    stdev = as.numeric(sdev),
    jackstraw = methods::new("JackStrawData"),
    misc = list(total.variance = total_variance),
    key = reduction.key
  )
}

#' @export
RunPCA.StdAssay <- function(
  object,
  assay = NULL,
  features = NULL,
  layer = "scale.data",
  npcs = 50,
  rev.pca = FALSE,
  weight.by.var = TRUE,
  verbose = TRUE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.key = "PC_",
  seed.use = 42,
  cores = NULL,
  ...
) {
  dots <- list(...)
  if (isFALSE(dots[["approx"]])) {
    log_message(
      "RunPCA.StdAssay supports layer = 'scale.data' and approx = TRUE.",
      message_type = "error"
    )
  }
  stream_from_data <- FALSE
  if (inherits(object, "Assay5")) {
    matched_layers <- suppressWarnings(SeuratObject::Layers(
      object,
      search = layer
    ))
    if (
      length(matched_layers) == 0L &&
        identical(as.character(layer), "scale.data")
    ) {
      data_layers <- suppressWarnings(SeuratObject::Layers(
        object,
        search = "data"
      ))
      if (
        length(data_layers) >= 1L &&
          all(vapply(
            data_layers,
            function(ly) {
              inherits(methods::slot(object, "layers")[[ly]], "DiskMatrix")
            },
            logical(1L)
          ))
      ) {
        matched_layers <- data_layers
        stream_from_data <- TRUE
      }
    } else if (identical(as.character(layer), "data")) {
      if (
        length(matched_layers) >= 1L &&
          all(vapply(
            matched_layers,
            function(ly) {
              inherits(methods::slot(object, "layers")[[ly]], "DiskMatrix")
            },
            logical(1L)
          ))
      ) {
        stream_from_data <- TRUE
      } else {
        log_message(
          "RunPCA.StdAssay supports layer = 'scale.data' and approx = TRUE.",
          message_type = "error"
        )
      }
    } else if (
      !is.null(layer) && !identical(as.character(layer), "scale.data")
    ) {
      log_message(
        "RunPCA.StdAssay supports layer = 'scale.data' and approx = TRUE.",
        message_type = "error"
      )
    }
    if (length(matched_layers) == 1L) {
      data.use <- methods::slot(object, "layers")[[matched_layers]]
      feature.names <- SeuratObject::Features(object, layer = matched_layers)
      cell.names <- SeuratObject::Cells(object, layer = matched_layers)
    } else if (length(matched_layers) > 1L) {
      data.use <- GetAssayData5(
        object,
        layer = if (isTRUE(stream_from_data)) "data" else layer
      )
      feature.names <- rownames(data.use)
      cell.names <- colnames(data.use)
    } else {
      log_message(
        "Layer {.val {layer}} is empty or absent.",
        message_type = "error"
      )
    }
  } else {
    if (!is.null(layer) && !identical(as.character(layer), "scale.data")) {
      log_message(
        "RunPCA.StdAssay supports layer = 'scale.data' and approx = TRUE.",
        message_type = "error"
      )
    }
    data.use <- methods::slot(object, "scale.data")
    feature.names <- rownames(data.use)
    cell.names <- colnames(object)
  }
  if (is.null(features)) {
    features <- SeuratObject::VariableFeatures(object)
  }
  features <- features[!is.na(features)]
  idx <- match(features, feature.names, nomatch = 0L)
  idx <- idx[idx > 0L]
  row_perm <- NULL
  if (identical(idx, seq_len(nrow(data.use)))) {
    # Zero-copy identity order
  } else if (
    is.matrix(data.use) &&
      length(idx) == nrow(data.use) &&
      !anyDuplicated(idx)
  ) {
    # Row permutation leaves X^T X invariant; permute only the tiny loadings matrix.
    row_perm <- idx
  } else if (inherits(data.use, "DiskMatrix") && !anyDuplicated(idx)) {
    # then invert the permutation on the tiny loadings matrix.
    ord <- order(idx)
    idx_sorted <- idx[ord]
    data.use <- data.use[idx_sorted, , drop = FALSE]
    feature.names <- feature.names[idx_sorted]
    row_perm <- match(idx, idx_sorted)
  } else {
    data.use <- data.use[idx, , drop = FALSE]
    feature.names <- feature.names[idx]
  }
  if (isTRUE(stream_from_data)) {
    return(RunPCA.default(
      object = data.use,
      assay = assay,
      npcs = npcs,
      rev.pca = rev.pca,
      weight.by.var = weight.by.var,
      verbose = verbose,
      ndims.print = ndims.print,
      nfeatures.print = nfeatures.print,
      reduction.key = reduction.key,
      seed.use = seed.use,
      cores = cores,
      feature.names = feature.names,
      cell.names = cell.names,
      .row_perm = row_perm,
      do.center = dots[["do.center"]] %||% TRUE,
      do.scale = dots[["do.scale"]] %||% TRUE,
      scale.max = dots[["scale.max"]] %||% 10,
      chunk_size = dots[["chunk_size"]] %||% 20000L,
      backend = dots[["backend"]] %||% "auto"
    ))
  }
  RunPCA.default(
    object = data.use,
    assay = assay,
    npcs = npcs,
    rev.pca = rev.pca,
    weight.by.var = weight.by.var,
    verbose = verbose,
    ndims.print = ndims.print,
    nfeatures.print = nfeatures.print,
    reduction.key = reduction.key,
    seed.use = seed.use,
    cores = cores,
    feature.names = feature.names,
    cell.names = cell.names,
    .row_perm = row_perm,
    ...
  )
}

#' @export
RunPCA.Seurat <- function(
  object,
  assay = NULL,
  features = NULL,
  npcs = 50,
  rev.pca = FALSE,
  weight.by.var = TRUE,
  verbose = TRUE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.name = "pca",
  reduction.key = "PC_",
  seed.use = 42,
  cores = NULL,
  ...
) {
  extra <- list(...)
  run_seurat <- function() {
    seurat_runpca <- get("RunPCA.Seurat", envir = asNamespace("Seurat"))
    seurat_runpca(
      object = object,
      assay = assay,
      features = features,
      npcs = npcs,
      rev.pca = rev.pca,
      weight.by.var = weight.by.var,
      verbose = verbose,
      ndims.print = ndims.print,
      nfeatures.print = nfeatures.print,
      reduction.name = reduction.name,
      reduction.key = reduction.key,
      seed.use = seed.use,
      ...
    )
  }
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  approx <- extra[["approx"]] %||% TRUE
  if (
    !all(vapply(
      list(rev.pca, weight.by.var, approx),
      function(x) is.logical(x) && length(x) == 1L && !is.na(x),
      logical(1)
    )) ||
      isTRUE(rev.pca) ||
      isFALSE(approx) ||
      !assay %in% SeuratObject::Assays(object)
  ) {
    return(run_seurat())
  }
  reduction <- tryCatch(
    RunPCA.StdAssay(
      object = object[[assay]],
      assay = assay,
      features = features,
      npcs = npcs,
      rev.pca = rev.pca,
      weight.by.var = weight.by.var,
      verbose = verbose,
      ndims.print = ndims.print,
      nfeatures.print = nfeatures.print,
      reduction.key = reduction.key,
      seed.use = seed.use,
      cores = cores,
      ...
    ),
    error = function(e) NULL
  )
  if (!is.null(reduction)) {
    object[[reduction.name]] <- reduction
    return(SeuratObject::LogSeuratCommand(object = object))
  }
  run_seurat()
}

#' Run principal component analysis
#'
#' @param object Object containing expression data.
#' @param ... Arguments passed to other functions.
#' @return PCA results or an object containing PCA results.
#' @export
RunPCA <- function(object, ...) {
  UseMethod("RunPCA")
}
