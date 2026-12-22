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
  if (!is.matrix(object) && !inherits(object, c("Matrix", "IterableMatrix"))) {
    log_message("RunPCA supports Seurat, assay, matrix, and Matrix objects.", message_type = "error")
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
  if (inherits(object, "IterableMatrix")) {
    if (identical(backend, "cpp")) log_message("The cpp PCA backend requires an in-memory matrix; use backend = 'auto' for disk layers", message_type = "error")
    return(run_seurat())
  }
  logical_flags <- list(rev.pca, weight.by.var, approx)
  if (
    !all(vapply(
      logical_flags,
      function(x) is.logical(x) && length(x) == 1L && !is.na(x),
      logical(1)
    )) ||
      !is.numeric(npcs) || length(npcs) != 1L || !is.finite(npcs) ||
      npcs < 1 || npcs != as.integer(npcs) ||
      isTRUE(rev.pca) || !isTRUE(approx) ||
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
    total_variance <- if (!is.null(nv$total_variance) && is.finite(nv$total_variance)) {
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
  if (
    (!is.null(layer) && !identical(as.character(layer), "scale.data")) ||
      isFALSE(list(...)[["approx"]])
  ) {
    log_message("RunPCA.StdAssay supports layer = 'scale.data' and approx = TRUE.", message_type = "error")
  }
  if (inherits(object, "Assay5")) {
    matched_layers <- SeuratObject::Layers(object, search = layer)
    if (length(matched_layers) == 1L) {
      data.use <- methods::slot(object, "layers")[[matched_layers]]
      feature.names <- SeuratObject::Features(object, layer = matched_layers)
      cell.names <- SeuratObject::Cells(object, layer = matched_layers)
    } else if (length(matched_layers) > 1L) {
      data.use <- GetAssayData5(object, layer = layer)
      feature.names <- rownames(data.use)
      cell.names <- colnames(data.use)
    } else {
      log_message("Layer {.val {layer}} is empty or absent.", message_type = "error")
    }
  } else {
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
  } else {
    data.use <- data.use[idx, , drop = FALSE]
    feature.names <- feature.names[idx]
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
