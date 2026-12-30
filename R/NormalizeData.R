sct_norm_sparse <- function(
  counts,
  normalization.method,
  scale.factor,
  margin,
  cores = NULL
) {
  if (identical(normalization.method, "RC")) {
    counts@x <- counts@x + 0
    sizes <- Matrix::colSums(counts)
    sizes[sizes == 0] <- 1
    counts@x <- counts@x *
      rep.int(
        scale.factor / as.numeric(sizes),
        diff(counts@p)
      )
    return(counts)
  }
  if (identical(normalization.method, "CLR")) {
    if (as.integer(margin) == 2L) {
      denom <- exp(Matrix::colSums(log1p(counts)) / nrow(counts))
      counts@x <- log1p(counts@x / rep.int(denom, diff(counts@p)))
    } else {
      denom <- exp(Matrix::rowSums(log1p(counts)) / ncol(counts))
      counts@x <- log1p(counts@x / denom[counts@i + 1L])
    }
    return(counts)
  }
  log_normalize_dgc_out(
    counts,
    scale.factor,
    100L,
    normalize_thread_count(cores)
  )
}

#' @export
NormalizeData.Seurat <- function(
  object,
  assay = NULL,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  margin = 1,
  block.size = NULL,
  verbose = TRUE,
  ...
) {
  dots <- list(...)
  n_threads <- dots$cores
  dots$cores <- NULL
  target <- assay %||% SeuratObject::DefaultAssay(object)
  if (
    identical(normalization.method, "TFIDF") ||
      (missing(normalization.method) && is_peak_assay(object, target))
  ) {
    if (length(dots)) {
      stop("Unsupported TFIDF options.", call. = FALSE)
    }
    return(normalize_peak_assay(
      object,
      target,
      scale.factor,
      n_threads,
      verbose
    ))
  }
  if (
    target %in%
      SeuratObject::Assays(object) &&
      !is.null(object[[target]]@misc[["scop_tfidf_scale"]])
  ) {
    object@assays[[target]]@misc[["scop_tfidf_scale"]] <- NULL
  }
  delegate <- function() {
    invoke_fun(
      "NormalizeData.Seurat",
      c(
        list(
          object = object,
          assay = assay,
          normalization.method = normalization.method,
          scale.factor = scale.factor,
          margin = margin,
          block.size = block.size,
          verbose = verbose
        ),
        dots
      ),
      .env = asNamespace("Seurat")
    )
  }
  if (
    length(dots) > 0L && (is.null(names(dots)) || any(!nzchar(names(dots))))
  ) {
    return(delegate())
  }
  if (
    !is.character(normalization.method) ||
      length(normalization.method) != 1L ||
      is.na(normalization.method) ||
      !normalization.method %in% c("LogNormalize", "CLR", "RC") ||
      !is.numeric(scale.factor) ||
      length(scale.factor) != 1L ||
      !is.finite(scale.factor) ||
      scale.factor <= 0 ||
      !is.numeric(margin) ||
      length(margin) != 1L ||
      !is.finite(margin) ||
      !(margin %in% c(1, 2)) ||
      (identical(normalization.method, "LogNormalize") &&
        as.integer(margin) != 1L)
  ) {
    return(delegate())
  }
  if (!is.null(block.size)) {
    return(delegate())
  }

  assay <- if (is.null(assay)) {
    SeuratObject::DefaultAssay(object)
  } else {
    if (!is.character(assay) || length(assay) != 1L || is.na(assay)) {
      log_message(
        "NormalizeData.Seurat requires a single assay name.",
        message_type = "error"
      )
    }
    assay
  }
  assays <- methods::slot(object, "assays")
  if (!assay %in% names(assays)) {
    log_message(
      sprintf("Assay '%s' is not present in object.", assay),
      message_type = "error"
    )
  }
  assay_obj <- assays[[assay]]
  seurat_fallback <- delegate
  layer_arg <- dots[["layer"]] %||% "counts"
  save_arg <- dots[["save"]] %||% "data"
  remaining_dots <- dots[setdiff(names(dots), c("layer", "save"))]
  if (length(remaining_dots) > 0L || inherits(assay_obj, "SCTAssay")) {
    return(seurat_fallback())
  }
  if (inherits(assay_obj, "Assay") && !inherits(assay_obj, "StdAssay")) {
    if (!identical(layer_arg, "counts") || !identical(save_arg, "data")) {
      return(seurat_fallback())
    }
    counts <- methods::slot(assay_obj, "counts")
    if (!inherits(counts, c("matrix", "sparseMatrix"))) {
      return(seurat_fallback())
    }
    if (!inherits(counts, "dgCMatrix")) {
      counts <- tryCatch(
        methods::as(counts, "dgCMatrix"),
        error = function(e) NULL
      )
      if (is.null(counts)) {
        log_message(
          "NormalizeData.Seurat requires counts convertible to dgCMatrix.",
          message_type = "error"
        )
      }
    }
    data_mat <- sct_norm_sparse(
      counts,
      normalization.method,
      scale.factor,
      margin,
      n_threads
    )
    methods::slot(assay_obj, "data") <- data_mat
    methods::slot(object, "assays")[[assay]] <- assay_obj
    return(SeuratObject::LogSeuratCommand(object))
  }
  if (
    inherits(assay_obj, "Assay5") &&
      identical(layer_arg, "counts") &&
      identical(save_arg, "data")
  ) {
    layers <- methods::slot(assay_obj, "layers")
    layer_names <- names(layers)
    if (
      length(layer_names) > 0L &&
        "counts" %in% layer_names &&
        !any(startsWith(layer_names, "counts."))
    ) {
      source_layers <- "counts"
      save_layers <- "data"
    } else {
      source_layers <- NULL
    }
  } else {
    source_layers <- NULL
  }
  if (is.null(source_layers)) {
    assay_slots <- methods::slotNames(assay_obj)
    if (
      !inherits(assay_obj, "StdAssay") ||
        !all(c("layers", "cells", "features") %in% assay_slots)
    ) {
      log_message(
        "NormalizeData.Seurat requires an assay with layers, cells, and features slots.",
        message_type = "error"
      )
    }
    source_patterns <- unique(layer_arg)
    source_layers <- tryCatch(
      SeuratObject::Layers(assay_obj, search = source_patterns),
      error = function(e) NULL
    )
    if (length(source_layers) == 0L || anyNA(source_layers)) {
      return(seurat_fallback())
    }
    save_layers <- save_arg
    if (length(save_layers) != length(source_layers)) {
      save_layers <- make.unique(gsub(
        pattern = source_patterns,
        replacement = save_arg,
        x = source_layers
      ))
    }
    layers <- methods::slot(assay_obj, "layers")
  }
  if (
    any(
      !vapply(
        layers[source_layers],
        inherits,
        logical(1),
        what = c("matrix", "sparseMatrix", "DiskMatrix")
      )
    )
  ) {
    return(seurat_fallback())
  }
  for (i in seq_along(source_layers)) {
    source_layer <- source_layers[[i]]
    save_layer <- save_layers[[i]]
    counts <- layers[[source_layer]]
    if (is.null(counts)) {
      return(seurat_fallback())
    }
    if (inherits(counts, "DiskMatrix")) {
      if (!normalization.method %in% c("LogNormalize", "RC")) {
        log_message(
          "NormalizeData on DiskMatrix supports LogNormalize and RC.",
          message_type = "error"
        )
      }
      layers[[save_layer]] <- thismatrix::normalize_disk_matrix(
        counts,
        method = normalization.method,
        scale_factor = scale.factor,
        cores = normalize_thread_count(n_threads)
      )
      next
    }
    if (!inherits(counts, "dgCMatrix")) {
      counts <- tryCatch(
        methods::as(counts, "dgCMatrix"),
        error = function(e) NULL
      )
      if (is.null(counts)) {
        log_message(
          "NormalizeData.Seurat requires counts convertible to dgCMatrix.",
          message_type = "error"
        )
      }
    }

    data_mat <- sct_norm_sparse(
      counts,
      normalization.method,
      scale.factor,
      margin,
      n_threads
    )
    layers[[save_layer]] <- data_mat
  }
  methods::slot(assay_obj, "layers") <- layers

  cm <- methods::slot(assay_obj, "cells")
  missing_cm_idx <- which(!save_layers %in% colnames(cm))
  if (length(missing_cm_idx) > 0L) {
    cm_data <- methods::slot(cm, ".Data")
    added_cm <- cm_data[, source_layers[missing_cm_idx], drop = FALSE]
    colnames(added_cm) <- save_layers[missing_cm_idx]
    methods::slot(cm, ".Data") <- cbind(cm_data, added_cm)
    methods::slot(assay_obj, "cells") <- cm
  }
  fm <- methods::slot(assay_obj, "features")
  missing_fm_idx <- which(!save_layers %in% colnames(fm))
  if (length(missing_fm_idx) > 0L) {
    fm_data <- methods::slot(fm, ".Data")
    added_fm <- fm_data[, source_layers[missing_fm_idx], drop = FALSE]
    colnames(added_fm) <- save_layers[missing_fm_idx]
    methods::slot(fm, ".Data") <- cbind(fm_data, added_fm)
    methods::slot(assay_obj, "features") <- fm
  }
  methods::slot(object, "assays")[[assay]] <- assay_obj
  SeuratObject::LogSeuratCommand(object)
}

#' Normalize a single-cell object
#'
#' @param object Object to normalize.
#' @param ... Use normalization.method = "TFIDF" for peak counts. This is the default for recognized peak assays. Method 1 uses scale.factor = 10000 by default. DiskMatrix data share the counts store and retain fitted weights on subsetting. Other arguments are passed to the selected method.
#' @return A normalized object of the same class.
#' @export
NormalizeData <- function(object, ...) {
  UseMethod("NormalizeData")
}

#' @export
NormalizeData.default <- function(
  object,
  normalization.method = c("LogNormalize", "CLR", "RC"),
  scale.factor = 10000,
  cmargin = 2L,
  margin = 1L,
  verbose = TRUE,
  ...
) {
  dots <- list(...)
  n_threads <- dots$cores
  dots$cores <- NULL
  method <- normalization.method[[1L]]
  if (identical(method, "TFIDF")) {
    if (length(dots)) {
      stop("Unsupported TFIDF options.", call. = FALSE)
    }
    return(peak_tfidf_matrix(object, scale.factor, n_threads, verbose))
  }
  native <- inherits(object, "dgCMatrix") &&
    method %in% c("LogNormalize", "CLR", "RC") &&
    is.numeric(scale.factor) &&
    length(scale.factor) == 1L &&
    is.finite(scale.factor) &&
    scale.factor > 0 &&
    is.numeric(margin) &&
    length(margin) == 1L &&
    margin %in% c(1, 2) &&
    (!identical(method, "LogNormalize") || identical(as.integer(cmargin), 2L))
  if (inherits(object, "DiskMatrix") && method %in% c("LogNormalize", "RC")) {
    return(thismatrix::normalize_disk_matrix(
      object,
      method = method,
      scale_factor = scale.factor,
      cores = normalize_thread_count(n_threads)
    ))
  }
  if (native) {
    return(sct_norm_sparse(object, method, scale.factor, margin, n_threads))
  }
  do.call(
    utils::getFromNamespace("NormalizeData.default", "Seurat"),
    c(
      list(
        object = object,
        normalization.method = normalization.method,
        scale.factor = scale.factor,
        cmargin = cmargin,
        margin = margin,
        verbose = verbose
      ),
      dots
    )
  )
}

peak_tfidf_matrix <- function(x, scale.factor, cores, verbose) {
  if (
    !is.numeric(scale.factor) ||
      length(scale.factor) != 1L ||
      !is.finite(scale.factor) ||
      scale.factor <= 0
  ) {
    stop("TFIDF requires a positive finite scale.factor.", call. = FALSE)
  }
  types <- attr(x, "feature_type", exact = TRUE)
  if (length(types) && !all(types == "Peaks")) {
    stop("TFIDF requires only Peaks.", call. = FALSE)
  }
  if (is_disk_matrix(x)) {
    data <- thismatrix::normalize_disk_matrix(
      x,
      method = "TFIDF",
      scale_factor = scale.factor,
      cores = normalize_thread_count(cores)
    )
    if (any(data@col_scale <= 0)) {
      stop("Remove empty cells before TFIDF.", call. = FALSE)
    }
  } else {
    if (any(disk_col_sums(x) <= 0)) {
      stop("Remove empty cells before TFIDF.", call. = FALSE)
    }
    data <- get_namespace_fun("Signac", "RunTFIDF")(
      x,
      method = 1,
      scale.factor = scale.factor,
      verbose = verbose
    )
  }
  attr(data, "scop_tfidf") <- TRUE
  attr(data, "tfidf_scale") <- scale.factor
  data
}

normalize_peak_assay <- function(object, assay, scale.factor, cores, verbose) {
  a <- object[[assay]]
  if (identical(a@misc[["scop_modality"]], "RNA")) {
    stop("TFIDF conflicts with the recorded RNA modality.", call. = FALSE)
  }
  if (
    inherits(a, "Assay5") && sum(grepl("^counts([.]|$)", names(a@layers))) > 1L
  ) {
    object <- disk_join_seurat_layers(object, assay)
  }
  if (inherits(a, "ChromatinAssay")) {
    object <- get_namespace_fun("Signac", "RunTFIDF")(
      object,
      assay = assay,
      scale.factor = scale.factor,
      verbose = verbose
    )
    object@assays[[assay]]@misc[["scop_tfidf_scale"]] <- scale.factor
    return(object)
  }
  counts <- GetAssayData5(object, assay = assay, layer = "counts")
  data <- peak_tfidf_matrix(counts, scale.factor, cores, verbose)
  SeuratObject::LayerData(object[[assay]], layer = "data") <- data
  a <- object[[assay]]
  if (inherits(a, "Assay5")) {
    attr(a@layers[["data"]], "scop_tfidf") <- TRUE
    attr(a@layers[["data"]], "tfidf_scale") <- scale.factor
  } else {
    attr(a@data, "scop_tfidf") <- TRUE
    attr(a@data, "tfidf_scale") <- scale.factor
  }
  a@misc[["scop_tfidf_scale"]] <- scale.factor
  a@misc[["scop_modality"]] <- "ATAC"
  object@assays[[assay]] <- a
  object
}
