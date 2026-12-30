prepare_adata_feature_metadata <- function(
  metadata,
  feature_names,
  reserve_features = FALSE
) {
  feature_columns <- which(colnames(metadata) == "features")
  if (length(feature_columns) == 0L) {
    return(metadata)
  }
  generated <- vapply(
    feature_columns,
    function(index) {
      values <- metadata[[index]]
      length(values) == length(feature_names) &&
        identical(as.character(values), as.character(feature_names))
    },
    logical(1)
  )
  if (any(generated)) {
    metadata <- metadata[, -feature_columns[generated], drop = FALSE]
  }
  if (isTRUE(reserve_features) && any(!generated)) {
    remaining <- which(colnames(metadata) == "features")
    used_names <- setdiff(colnames(metadata), "features")
    for (index in remaining) {
      replacement <- make.unique(c(used_names, "features.metadata"))
      replacement <- replacement[[length(replacement)]]
      colnames(metadata)[index] <- replacement
      used_names <- c(used_names, replacement)
    }
  }
  metadata
}

#' @title Convert a Seurat object to an AnnData object
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunStandardWorkflow
#' @param assay_x Assay to convert as the main data matrix in the anndata object.
#' @param layer_x Layer name for assay_x in the Seurat object.
#' @param assay_y Assays, or extra layers of `assay_x`, to convert as layers in
#' the anndata object. Each name is matched against the assays of the object
#' first, then against the layers of `assay_x`, which covers velocity matrices
#' such as `spliced` and `unspliced` stored as layers of a Seurat v5 `RNA`
#' assay.
#' @param layer_y Layer names for the assays in `assay_y`. It is ignored for
#' names that are matched as layers of `assay_x`, where the layer name itself is
#' used.
#' @param reductions Character vector specifying which Seurat reductions to
#' convert into `obsm`. Default is `NULL`, which converts all available
#' reductions.
#' @param graphs Character vector specifying which Seurat graphs to convert into
#' `obsp`. Default is `NULL`, which converts all available graphs.
#' @param neighbors Character vector specifying which Seurat neighbor objects to
#' convert into `obsp`. Default is `NULL`, which converts all available neighbor
#' objects.
#' @param convert_tools Whether to convert the tool-specific data.
#' @param convert_misc Whether to convert the miscellaneous data.
#' @param prepare_env Whether to prepare and validate the Scanpy Python
#' environment before conversion. Wrapper functions that already prepared the
#' environment should pass `FALSE` to keep one reticulate binding.
#' @param features Optional vector of features to include in the anndata object.
#' Default is all features in `assay_x`.
#'
#' @return An `anndata` object. For a disk-backed primary matrix exceeding
#'   the sparse index limit, X is read-only and backed by a session file.
#'   Use [srt_to_h5ad()] for a persistent copy.
#'
#' @seealso [adata_to_srt]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' adata <- srt_to_adata(pancreas_sub)
#' adata
#'
#' # Or save as a h5ad/loom file
#' adata$write_h5ad(
#'   "pancreas_sub.h5ad"
#' )
#' adata$write_loom(
#'   "pancreas_sub.loom",
#'   write_obsm_varm = TRUE
#' )
#' }
srt_to_adata <- function(
  object,
  features = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  reductions = NULL,
  graphs = NULL,
  neighbors = NULL,
  convert_tools = FALSE,
  convert_misc = FALSE,
  prepare_env = TRUE,
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  build_adata(
    srt,
    features,
    assay_x,
    layer_x,
    assay_y,
    layer_y,
    reductions,
    graphs,
    neighbors,
    convert_tools,
    convert_misc,
    prepare_env,
    verbose
  )
}

build_adata <- function(
  srt,
  features,
  assay_x,
  layer_x,
  assay_y,
  layer_y,
  reductions,
  graphs,
  neighbors,
  convert_tools,
  convert_misc,
  prepare_env,
  verbose,
  path = NULL
) {
  if (
    isTRUE(prepare_env) && !isTRUE(getOption("scop_skip_python_prepare", FALSE))
  ) {
    if (!isTRUE(verbose)) {
      thisutils::local_verbose(FALSE)
    }
    PrepareEnv(modules = "scanpy")
    check_python(
      c("anndata", "numpy", "scipy"),
      verbose = FALSE
    )
  }

  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} is not a {.cls Seurat}",
      message_type = "error"
    )
  }
  log_message(
    "Converting {.cls Seurat} to {.cls AnnData} ...",
    verbose = verbose
  )

  if (is.null(features)) {
    features <- rownames(srt[[assay_x]])
  }
  if (length(layer_y) == 1) {
    layer_y <- rep(layer_y, length(assay_y))
    names(layer_y) <- assay_y
  } else if (length(layer_y) != length(assay_y)) {
    log_message(
      "{.arg layer_y} must be one character or the same length of the {.arg assay_y}",
      message_type = "error"
    )
  }
  if (is.null(names(layer_y))) {
    names(layer_y) <- assay_y
  }

  ad <- reticulate::import("anndata", convert = FALSE)
  np <- reticulate::import("numpy", convert = FALSE)
  scipy_sparse <- reticulate::import("scipy.sparse", convert = FALSE)

  primary_disk <- disk_assay_has_disk(srt, assay_x, layer_x)
  big_x <- primary_disk &&
    any(vapply(
      SeuratObject::Layers(srt[[assay_x]], search = layer_x),
      function(layer) {
        x <- assay5_layer_dgc_fast(srt[[assay_x]], layer)
        is_disk_matrix(x) &&
          x@nnz > .Machine$integer.max &&
          as.double(length(features)) * ncol(x) > .Machine$integer.max
      },
      logical(1L)
    ))
  stream_export <- !is.null(path) &&
    (primary_disk ||
      any(vapply(
        assay_y,
        function(key) {
          if (key %in% names(srt@assays)) {
            disk_assay_has_disk(srt, key, layer_y[[key]])
          } else {
            disk_assay_has_disk(srt, assay_x, key)
          }
        },
        logical(1L)
      ))) &&
    isTRUE(check_r("hdf5r", install = FALSE, verbose = FALSE)[["hdf5r"]])
  pending <- if (big_x || stream_export) {
    check_r("hdf5r", install = FALSE, strict = TRUE, verbose = FALSE)
    new.env(parent = emptyenv())
  }

  assay_x_data <- get_adata_sparse_assay_layer(
    srt = srt,
    assay = assay_x,
    layer = layer_x,
    pending = pending,
    features = features,
    scipy_sparse = scipy_sparse,
    np = np
  )
  X <- assay_x_data$X
  cell_order <- assay_x_data$cells

  obs <- srt@meta.data[cell_order, , drop = FALSE]
  if (ncol(obs) > 0) {
    for (i in seq_len(ncol(obs))) {
      if (is.logical(obs[, i])) {
        obs[, i] <- factor(
          as.character(obs[, i]),
          levels = c("TRUE", "FALSE")
        )
      }
    }
  }

  var <- GetFeaturesData(srt, assay = assay_x)[features, , drop = FALSE]
  var <- prepare_adata_feature_metadata(
    metadata = var,
    feature_names = features,
    reserve_features = TRUE
  )
  if (ncol(var) > 0) {
    for (i in seq_len(ncol(var))) {
      if (
        is.logical(var[, i]) && !identical(colnames(var)[i], "highly_variable")
      ) {
        var[, i] <- factor(
          as.character(var[, i]),
          levels = c("TRUE", "FALSE")
        )
      }
    }
  }
  var_features <- SeuratObject::VariableFeatures(
    srt,
    assay = assay_x
  )
  if (length(var_features) > 0) {
    if ("highly_variable" %in% colnames(var)) {
      var <- var[, colnames(var) != "highly_variable"]
    }
    var[["highly_variable"]] <- features %in% var_features
  }

  adata <- ad$AnnData(
    X = X,
    obs = obs,
    var = cbind(
      data.frame(features = features),
      var
    )
  )
  adata$var_names <- as.list(as.character(features))

  layer_list <- list()
  for (assay in names(srt@assays)[names(srt@assays) != assay_x]) {
    if (assay %in% assay_y) {
      layer_list[[assay]] <- get_adata_sparse_layer(
        srt = srt,
        assay = assay,
        layer = layer_y[[assay]],
        pending = pending,
        key = assay,
        assay_x = assay_x,
        features = features,
        cell_order = cell_order,
        scipy_sparse = scipy_sparse,
        np = np,
        verbose = verbose
      )
    } else {
      log_message(
        "{.val {assay}} is in the srt object but not converted",
        message_type = "warning",
        verbose = verbose
      )
    }
  }
  assay_x_layers <- SeuratObject::Layers(srt[[assay_x]])
  requested_layers <- setdiff(assay_y, names(srt@assays))
  missing_layers <- setdiff(requested_layers, assay_x_layers)
  for (layer in setdiff(requested_layers, missing_layers)) {
    layer_list[[layer]] <- get_adata_sparse_layer(
      srt = srt,
      assay = assay_x,
      layer = layer,
      pending = pending,
      key = layer,
      assay_x = assay_x,
      features = features,
      cell_order = cell_order,
      scipy_sparse = scipy_sparse,
      np = np,
      verbose = verbose
    )
  }
  if (length(missing_layers) > 0) {
    log_message(
      "{.val {missing_layers}} cannot be converted: neither an assay in the {.cls Seurat} object nor a layer of the {.val {assay_x}} assay",
      message_type = "warning",
      verbose = verbose
    )
    log_message(
      "Assays in the {.cls Seurat} object: {.val {names(srt@assays)}}. Layers of the {.val {assay_x}} assay: {.val {assay_x_layers}}",
      message_type = "info",
      verbose = verbose
    )
  }
  if (length(layer_list) > 0) {
    for (nm in names(layer_list)) {
      reticulate::py_set_item(adata$layers, nm, layer_list[[nm]])
    }
  }

  reduction_names <- reductions %||% names(srt@reductions)
  reduction_names <- intersect(reduction_names, names(srt@reductions))
  reduction_list <- list()
  for (reduction in reduction_names) {
    embeddings <- srt[[reduction]]@cell.embeddings
    reduction_list[[reduction]] <- embeddings[cell_order, , drop = FALSE]
  }
  if (length(reduction_list) > 0) {
    adata$obsm <- reduction_list
  }

  graph_names <- graphs %||% names(srt@graphs)
  graph_names <- intersect(graph_names, names(srt@graphs))
  neighbor_names <- neighbors %||% names(srt@neighbors)
  neighbor_names <- intersect(neighbor_names, names(srt@neighbors))
  obsp_list <- list()
  for (graph in graph_names) {
    graph_matrix <- srt[[graph]]
    if (
      !is.null(rownames(graph_matrix)) &&
        !is.null(colnames(graph_matrix)) &&
        all(cell_order %in% rownames(graph_matrix)) &&
        all(cell_order %in% colnames(graph_matrix))
    ) {
      graph_matrix <- graph_matrix[cell_order, cell_order, drop = FALSE]
    }
    obsp_list[[graph]] <- scipy_sparse$csr_matrix(
      reticulate::r_to_py(graph_matrix)
    )
  }
  for (neighbor in neighbor_names) {
    obsp_list[[neighbor]] <- srt[[neighbor]]
  }
  if (length(obsp_list) > 0) {
    adata$obsp <- obsp_list
  }

  uns_list <- list()
  if (isTRUE(convert_misc)) {
    for (nm in names(srt@misc)) {
      if (nm != "") {
        uns_list[[nm]] <- srt@misc[[nm]]
      }
    }
  } else {
    log_message(
      "{.val misc} slot is not converted",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (isTRUE(convert_tools)) {
    for (nm in names(srt@tools)) {
      if (nm != "") {
        uns_list[[nm]] <- srt@tools[[nm]]
      }
    }
  } else {
    log_message(
      "{.val tools} slot is not converted",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (all(c("connectivities", "distances") %in% names(obsp_list))) {
    uns_list[["neighbors"]] <- list(
      connectivities_key = "connectivities",
      distances_key = "distances"
    )
  }
  if (length(uns_list) > 0) {
    adata$uns <- uns_list
  }
  log_message(
    "Convert {.cls Seurat} to {.cls AnnData} object completed",
    message_type = "success",
    verbose = verbose
  )

  if (is.null(path) && is.null(pending)) {
    return(adata)
  }
  dest <- path %||% tempfile("scop_backed_", fileext = ".h5ad")
  stage <- tempfile("scop_export_", tmpdir = dirname(dest), fileext = ".h5ad")
  on.exit(unlink(stage), add = TRUE)
  adata$write_h5ad(stage)
  if (!is.null(pending)) {
    disk_fill_adata(stage, pending)
  }
  if (!file.rename(stage, dest)) {
    stop("Cannot finalize AnnData file")
  }
  if (!is.null(path)) {
    return(invisible(path))
  }
  ad$read_h5ad(dest, backed = "r")
}

disk_fill_adata <- function(path, pending) {
  file <- get_namespace_fun("hdf5r", "H5File")$new(path, mode = "r+")
  on.exit(file$close_all(), add = TRUE)
  for (key in ls(pending, all.names = TRUE)) {
    is_x <- identical(key, "X")
    parent <- if (is_x) file else file[["layers"]]
    name <- if (is_x) key else sub("^layers/", "", key)
    parent$link_delete(name)
    disk_write_csr(
      parent,
      name,
      pending[[key]],
      float32 = !is_x || !isTRUE(getOption("scop_adata_float64"))
    )
  }
}

get_adata_sparse_layer <- function(
  srt,
  assay,
  layer,
  assay_x,
  features,
  cell_order,
  scipy_sparse,
  np,
  verbose = TRUE,
  pending = NULL,
  key = layer
) {
  mat <- GetAssayData5(
    srt,
    assay = assay,
    layer = layer
  )
  mat <- align_adata_layer(mat, features, cell_order, assay_x, assay, layer)
  if (!is.null(pending) && is_disk_matrix(mat)) {
    pending[[paste0("layers/", key)]] <- mat
    return(scipy_sparse$csr_matrix(
      reticulate::tuple(ncol(mat), nrow(mat)),
      dtype = np$float32
    ))
  }
  scipy_sparse$csr_matrix(
    reticulate::r_to_py(disk_transpose(mat, sparse = TRUE)),
    dtype = np$float32
  )
}

align_adata_layer <- function(mat, features, cells, assay_x, assay, layer) {
  feature_ids <- rownames(mat)
  cell_ids <- colnames(mat)
  for (ids in list(features, cells, feature_ids, cell_ids)) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      log_message(
        "Cannot align {.val {layer}} in assay {.val {assay}}: feature and cell IDs must be non-missing, non-empty and unique",
        message_type = "error"
      )
    }
  }

  missing_features <- sum(!features %in% feature_ids)
  missing_cells <- sum(!cells %in% cell_ids)
  if (missing_features > 0L || missing_cells > 0L) {
    log_message(
      "Cannot align {.val {layer}} in assay {.val {assay}} to {.val {assay_x}}: missing {missing_features} requested feature ID(s) and {missing_cells} requested cell ID(s)",
      message_type = "error"
    )
  }

  if (!identical(feature_ids, features) || !identical(cell_ids, cells)) {
    mat <- mat[features, cells, drop = FALSE]
  }
  mat
}

get_adata_sparse_assay_layer <- function(
  srt,
  assay,
  layer,
  features,
  scipy_sparse,
  np,
  pending = NULL
) {
  layer_names <- SeuratObject::Layers(srt[[assay]], search = layer)
  if (length(layer_names) == 0L) {
    log_message(
      "No layer matching {.val {layer}} was found in assay {.val {assay}}",
      message_type = "error"
    )
  }

  dtype <- if (isTRUE(getOption("scop_adata_float64"))) {
    np$float64
  } else {
    np$float32
  }
  if (!is.null(pending)) {
    mat <- GetAssayData5(srt, assay = assay, layer = layer)
    mat <- mat[features, , drop = FALSE]
    pending$X <- mat
    return(list(
      X = scipy_sparse$csr_matrix(
        reticulate::tuple(ncol(mat), nrow(mat)),
        dtype = dtype
      ),
      cells = colnames(mat)
    ))
  }
  x_list <- vector("list", length(layer_names))
  cell_list <- vector("list", length(layer_names))
  for (i in seq_along(layer_names)) {
    mat <- assay5_layer_dgc_fast(srt[[assay]], layer_names[i])
    mat <- mat[features, , drop = FALSE]
    cell_list[[i]] <- colnames(mat)
    x_list[[i]] <- scipy_sparse$csr_matrix(
      reticulate::r_to_py(disk_transpose(mat, sparse = TRUE)),
      dtype = dtype
    )
  }

  X <- if (length(x_list) == 1L) {
    x_list[[1]]
  } else {
    scipy_sparse$vstack(x_list, format = "csr")
  }

  list(
    X = X,
    cells = unlist(cell_list, use.names = FALSE)
  )
}

#' @title Convert a Seurat object to an `.h5ad` file
#'
#' @md
#' @inheritParams srt_to_adata
#' @param path Path to the output `.h5ad` file.
#' @param overwrite Whether to overwrite an existing file.
#'
#' @return Invisibly returns the normalized `path` of the written file.
#'
#' @export
#'
#' @seealso [srt_to_adata], [h5ad_to_srt]
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' srt_to_h5ad(pancreas_sub, "pancreas_sub.h5ad")
#' }
srt_to_h5ad <- function(
  object,
  path,
  features = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  reductions = NULL,
  graphs = NULL,
  neighbors = NULL,
  convert_tools = FALSE,
  convert_misc = FALSE,
  overwrite = FALSE,
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  if (!isTRUE(verbose)) {
    thisutils::local_verbose(FALSE)
  }

  path <- normalizePath(path.expand(path), mustWork = FALSE, winslash = "/")
  if (file.exists(path) && !isTRUE(overwrite)) {
    log_message(
      "{.file {path}} already exists. Set {.code overwrite = TRUE} to overwrite",
      message_type = "error"
    )
  }

  log_message(
    "Converting {.cls Seurat} to {.cls AnnData} and writing to {.file {path}} ...",
    verbose = verbose
  )

  build_adata(
    srt,
    features,
    assay_x,
    layer_x,
    assay_y,
    layer_y,
    reductions,
    graphs,
    neighbors,
    convert_tools,
    convert_misc,
    TRUE,
    verbose,
    path = path
  )

  log_message(
    "Successfully written to {.file {path}}",
    message_type = "success",
    verbose = verbose
  )

  invisible(path)
}

#' @title Convert an anndata object to a seurat object
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param adata An AnnData object. Can be a Python AnnData object (from
#' `scanpy`/`reticulate`), an `AnnDataR6` object from the `anndata` package,
#' or an `InMemoryAnnData` object from the `anndataR` package.
#' @param prepare_env Whether to prepare and validate the Scanpy Python
#' environment before conversion. Wrapper functions that already prepared the
#' environment should pass `FALSE` to keep one reticulate binding.
#'
#' @export
#'
#' @seealso [srt_to_adata]
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' adata <- srt_to_adata(pancreas_sub)
#' adata <- RunPAGA(
#'   adata = adata,
#'   group.by = "SubCellType",
#'   linear_reduction = "X_pca",
#'   nonlinear_reduction = "X_umap"
#' )
#' srt <- adata_to_srt(adata)
#' srt
#'
#' # Or convert a h5ad file to Seurat object
#' sc <- reticulate::import("scanpy")
#' adata <- sc$read_h5ad("pancreas.h5ad")
#' srt <- adata_to_srt(adata)
#' srt
#' }
adata_to_srt <- function(
  adata,
  prepare_env = TRUE,
  verbose = TRUE
) {
  if (
    isTRUE(prepare_env) && !isTRUE(getOption("scop_skip_python_prepare", FALSE))
  ) {
    if (!isTRUE(verbose)) {
      thisutils::local_verbose(FALSE)
    }
    PrepareEnv(modules = "scanpy")
  }
  data_types <- c(
    "python.builtin.object",
    "AnnDataR6",
    "InMemoryAnnData",
    "AbstractAnnData"
  )
  if (!inherits(adata, data_types)) {
    log_message(
      "{.val adata} must be one of the following classes: {.val {data_types}}",
      message_type = "error"
    )
  }
  log_message(
    "Converting {.cls {class(adata)}} object to {.cls Seurat}...",
    verbose = verbose
  )

  component_keys <- list(
    X = "RNA",
    layers = get_adata_keys(adata$layers),
    obsm = get_adata_keys(adata$obsm),
    obsp = get_adata_keys(adata$obsp)
  )
  entries <- lapply(component_keys, unique)
  raw_names <- unlist(entries, use.names = FALSE)
  sources <- rep(names(entries), lengths(entries))
  component_names <- make.names(raw_names)
  collisions <- unique(component_names[duplicated(component_names)])
  if (length(collisions) > 0L) {
    conflicts <- vapply(
      collisions,
      function(key) {
        which_keys <- component_names == key
        labels <- paste(sources[which_keys], sQuote(raw_names[which_keys]))
        paste0(sQuote(key), " (", paste(labels, collapse = ", "), ")")
      },
      character(1L)
    )
    stop(
      "Conflicting AnnData keys map to the same Seurat component names: ",
      paste(conflicts, collapse = "; "),
      ". Rename the conflicting keys before import.",
      call. = FALSE
    )
  }

  x <- Matrix::t(adata_matrix_to_r(adata$X))
  if (!inherits(x, "dgCMatrix")) {
    x <- SeuratObject::as.sparse(x)
  }
  rownames(x) <- get_adata_names(adata, "var")
  colnames(x) <- get_adata_names(adata, "obs")
  rownames(x) <- as.character(rownames(x))
  colnames(x) <- as.character(colnames(x))

  metadata <- NULL
  if (length(adata$obs_keys()) > 0) {
    metadata <- as.data.frame(py_to_r2(adata$obs))
    colnames(metadata) <- make.names(colnames(metadata), unique = TRUE)
  }

  srt <- Seurat::CreateSeuratObject(
    counts = x,
    meta.data = metadata
  )

  keys <- component_keys$layers
  skipped_layers <- list()
  if (length(keys) > 0) {
    for (k in keys) {
      k_clean <- as.character(py_to_r2(k))
      err <- tryCatch(
        {
          raw <- get_adata_element(adata$layers, k, missing = "null")
          if (is.null(raw)) {
            log_message("cannot access layer", message_type = "error")
          }
          layer <- adata_matrix_to_r(raw)
          if (!inherits(layer, c("Matrix", "matrix"))) {
            log_message(
              "not a matrix: ",
              paste(class(layer), collapse = ", "),
              message_type = "error"
            )
          }
          layer <- Matrix::t(layer)
          if (!inherits(layer, "dgCMatrix")) {
            layer <- SeuratObject::as.sparse(layer)
          }
          rownames(layer) <- get_adata_names(adata, "var")
          colnames(layer) <- get_adata_names(adata, "obs")
          srt[[k_clean]] <- Seurat::CreateAssayObject(counts = layer)
          NULL
        },
        error = function(e) e
      )
      if (inherits(err, "error")) {
        skipped_layers[[k_clean]] <- conditionMessage(err)
      }
    }
  }

  keys <- component_keys$obsm
  if (length(keys) > 0) {
    processed_reductions <- character(0)
    for (k in keys) {
      k_clean <- as.character(py_to_r2(k))

      if (k_clean %in% processed_reductions) {
        next
      }

      processed_reductions <- c(processed_reductions, k_clean)
      obsm <- tryCatch(
        py_to_r2(get_adata_element(adata$obsm, k)),
        error = identity
      )
      if (inherits(obsm, "error")) {
        log_message(
          "{.val obsm}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      if (!inherits(obsm, "matrix")) {
        obsm <- as_matrix(obsm)
      }
      colnames(obsm) <- paste0(k_clean, "_", seq_len(ncol(obsm)))
      rownames(obsm) <- get_adata_names(adata, "obs")
      srt[[py_to_r2(k)]] <- Seurat::CreateDimReducObject(
        embeddings = obsm,
        assay = "RNA",
        key = paste0(gsub(pattern = "_", replacement = "", x = k_clean), "_")
      )
    }
  }

  keys <- component_keys$obsp
  if (length(keys) > 0) {
    for (k in keys) {
      obsp <- tryCatch(
        adata_matrix_to_r(get_adata_element(adata$obsp, k)),
        error = identity
      )
      if (inherits(obsp, "error")) {
        log_message(
          "{.val obsp}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      if (!inherits(obsp, "dgCMatrix")) {
        obsp <- SeuratObject::as.sparse(obsp)
      }
      colnames(obsp) <- get_adata_names(adata, "obs")
      rownames(obsp) <- get_adata_names(adata, "obs")
      obsp <- SeuratObject::as.Graph(obsp)
      SeuratObject::DefaultAssay(obsp) <- "RNA"
      srt[[py_to_r2(k)]] <- obsp
    }
  }

  if (length(adata$var_keys()) > 0) {
    var_meta <- as.data.frame(py_to_r2(adata$var))
    var_meta <- prepare_adata_feature_metadata(
      metadata = var_meta,
      feature_names = get_adata_names(adata, "var")
    )
    if (ncol(var_meta) > 0) {
      srt[["RNA"]] <- Seurat::AddMetaData(
        srt[["RNA"]],
        metadata = var_meta
      )
    }
  }

  keys <- get_adata_keys(adata$varm)
  if (length(keys) > 0) {
    for (k in keys) {
      varm <- tryCatch(
        py_to_r2(get_adata_element(adata$varm, k)),
        error = identity
      )
      if (inherits(varm, "error")) {
        log_message(
          "{.val varm}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      if (!inherits(varm, "matrix")) {
        varm <- as_matrix(varm)
      }
      colnames(varm) <- paste0(py_to_r2(k), "_", seq_len(ncol(varm)))
      rownames(varm) <- get_adata_names(adata, "var")
      srt[["RNA"]]@misc[["feature.loadings"]][[py_to_r2(k)]] <- varm
    }
  }

  keys <- get_adata_keys(adata$varp)
  if (length(keys) > 0) {
    for (k in keys) {
      varp <- tryCatch(
        py_to_r2(get_adata_element(adata$varp, k)),
        error = identity
      )
      if (inherits(varp, "error")) {
        log_message(
          "{.val varp}: {.val {k}} will not be converted.",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      if (!inherits(varp, "matrix")) {
        varp <- as_matrix(varp)
      }
      colnames(varp) <- get_adata_names(adata, "var")
      rownames(varp) <- get_adata_names(adata, "var")
      srt[["RNA"]]@misc[["feature.graphs"]][[py_to_r2(k)]] <- varp
    }
  }

  keys <- get_adata_keys(adata$uns)
  if (length(keys) > 0) {
    for (k in keys) {
      uns <- tryCatch(
        py_to_r2(get_adata_element(adata$uns, k)),
        error = identity
      )
      if (inherits(uns, "error")) {
        log_message(
          "{.val uns}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      uns <- tryCatch(check_python_element(uns), error = identity)
      if (inherits(uns, "error")) {
        log_message(
          "{.val uns}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
      if (!inherits(uns, "python.builtin.object")) {
        srt@misc[[py_to_r2(k)]] <- uns
      } else {
        log_message(
          "{.val uns}: {.val {k}} will not be converted",
          message_type = "warning",
          verbose = verbose
        )
        next
      }
    }
  }
  log_message(
    "Convert {.cls AnnData} object to {.cls Seurat} completed",
    message_type = "success",
    verbose = verbose
  )
  if (length(skipped_layers) > 0) {
    log_message(
      "Some layers were skipped: {.val {names(skipped_layers)}}",
      message_type = "warning",
      verbose = verbose
    )
  }
  return(srt)
}

#' @title Read an `.h5ad` file and convert to a `Seurat`
#'
#' @md
#' @inheritParams adata_to_srt
#' @param path Path to an `.h5ad` file (passed to `anndata.read_h5ad()`).
#' @param prepare_for_reticulate If `TRUE` (default), coerces `X` and each layer
#'   matrix to CSR `float64` in Python (avoids invalid `dgRMatrix` conversion
#'   via reticulate). Layers that still fail in [adata_to_srt()] are skipped and
#'   reported. Set to `FALSE` for a plain `read_h5ad` then convert.
#'
#' @return A `Seurat` object.
#'
#' @export
#'
#' @seealso [adata_to_srt], [srt_to_adata]
#'
#' @examples
#' \dontrun{
#' srt <- h5ad_to_srt("path/to/data.h5ad")
#' srt
#' }
h5ad_to_srt <- function(
  path,
  verbose = TRUE,
  prepare_for_reticulate = TRUE
) {
  if (!isTRUE(verbose)) {
    thisutils::local_verbose(FALSE)
  }
  PrepareEnv(modules = "scanpy")
  if (isTRUE(prepare_for_reticulate)) {
    check_python(
      c("anndata", "numpy", "scipy"),
      verbose = FALSE
    )
  } else {
    check_python(
      c("anndata", "numpy"),
      verbose = FALSE
    )
  }

  path <- normalizePath(path.expand(path), mustWork = TRUE, winslash = "/")
  if (!length(path) || !nzchar(path[1L])) {
    log_message(
      "{.arg path} must be a non-empty path",
      message_type = "error"
    )
  }

  if (isTRUE(prepare_for_reticulate)) {
    path_py <- gsub("\"", "\\\\\"", path, fixed = TRUE)
    reticulate::py_run_string(paste0(
      "
import numpy as np
import anndata as ad
import __main__
adata = ad.read_h5ad(r\"",
      path_py,
      "\")

def as_csr_f64(x):
    import scipy.sparse as sp
    if sp.issparse(x):
        return x.tocsr().astype(np.float64)
    return np.asarray(x, dtype=np.float64)

adata.X = as_csr_f64(adata.X)
for k in list(adata.layers.keys()):
    adata.layers[k] = as_csr_f64(adata.layers[k])
__main__.adata = adata
"
    ))
    main <- reticulate::import("__main__", convert = FALSE)
    adata <- main$adata
  } else {
    ad <- reticulate::import("anndata", convert = FALSE)
    adata <- ad$read_h5ad(path)
  }

  old_skip_prepare <- getOption("scop_skip_python_prepare", FALSE)
  options(scop_skip_python_prepare = TRUE)
  on.exit(
    options(scop_skip_python_prepare = old_skip_prepare),
    add = TRUE
  )
  adata_to_srt(adata, verbose = verbose)
}

#' @title Read a `.loom` file as an AnnData object
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param path Path to a `.loom` file (passed to `scanpy.read_loom()`).
#' @param ... Arguments passed to other functions.
#' @return A Python `anndata.AnnData` object.
#'
#' @details
#' This is a Python-backed wrapper and requires `reticulate` plus a Python
#' environment with `scanpy` and `loompy` available. It is independent from
#' [loom_to_srt()], which reads loom files directly in R without initializing
#' Python.
#'
#' @export
#'
#' @seealso [loom_to_srt], [adata_to_srt], [srt_to_adata]
#'
#' @examples
#' \dontrun{
#' adata <- loom_to_adata("path/to/data.loom")
#' adata
#' }
loom_to_adata <- function(
  path,
  verbose = TRUE,
  ...
) {
  if (!isTRUE(verbose)) {
    thisutils::local_verbose(FALSE)
  }
  PrepareEnv(modules = "scanpy")
  check_python(
    c("scanpy", "loompy"),
    verbose = FALSE
  )

  path <- normalizePath(path.expand(path), mustWork = TRUE, winslash = "/")
  if (!length(path) || !nzchar(path[1L])) {
    log_message(
      "{.arg path} must be a non-empty path",
      message_type = "error"
    )
  }

  log_message(
    "Reading {.file {path}} as {.cls AnnData} via {.pkg scanpy}",
    verbose = verbose
  )
  sc <- reticulate::import("scanpy", convert = FALSE)
  adata <- sc$read_loom(path, ...)
  log_message(
    "Read {.file {path}} as {.cls AnnData} completed",
    message_type = "success",
    verbose = verbose
  )
  adata
}

#' @title Read a `.loom` file and convert to a `Seurat`
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param path Path to a `.loom` file.
#' @param layers Character vector of loom layers to import as additional Seurat
#' assays. Missing layers are skipped with a warning. Default is
#' `c("spliced", "unspliced")`.
#' @param chunk_rows Number of feature rows to read from each matrix dataset per
#' chunk. Larger values can be faster but use more memory.
#'
#' @return A `Seurat` object.
#'
#' @details
#' This function reads loom/HDF5 files directly in R using `rhdf5`; it does not
#' call `reticulate`, `scanpy`, or [loom_to_adata()]. The loom `/matrix` dataset
#' is imported as the `RNA` assay. Requested `/layers/*` datasets are imported
#' as additional assays, which is useful for velocity-style loom files with
#' `spliced` and `unspliced` layers.
#'
#' @export
#'
#' @seealso [loom_to_adata], [adata_to_srt], [srt_to_adata]
#'
#' @examples
#' \dontrun{
#' srt <- loom_to_srt("path/to/data.loom")
#' srt
#' }
loom_to_srt <- function(
  path,
  layers = c("spliced", "unspliced"),
  verbose = TRUE,
  chunk_rows = 1000
) {
  if (!isTRUE(verbose)) {
    thisutils::local_verbose(FALSE)
  }
  check_r("rhdf5", verbose = FALSE)

  path <- normalizePath(path.expand(path), mustWork = TRUE, winslash = "/")
  if (!length(path) || !nzchar(path[1L])) {
    log_message(
      "{.arg path} must be a non-empty path",
      message_type = "error"
    )
  }
  if (
    !is.numeric(chunk_rows) ||
      length(chunk_rows) != 1 ||
      is.na(chunk_rows) ||
      chunk_rows < 1
  ) {
    log_message(
      "{.arg chunk_rows} must be a positive number",
      message_type = "error"
    )
  }
  chunk_rows <- as.integer(chunk_rows)
  layers <- unique(as.character(layers %||% character(0)))
  layers <- layers[nzchar(layers)]

  log_message(
    "Reading {.file {path}} as {.cls Seurat} directly from loom/HDF5",
    verbose = verbose
  )

  paths <- loom_h5_paths(path)
  if (!loom_h5_exists(paths, "/matrix")) {
    log_message(
      "{.file {path}} does not contain the required {.val /matrix} dataset",
      message_type = "error"
    )
  }

  matrix_dim <- loom_h5_dim(paths, "/matrix")
  if (length(matrix_dim) != 2) {
    log_message(
      "{.val /matrix} must be a two-dimensional dataset",
      message_type = "error"
    )
  }
  n_features <- loom_h5_length(
    paths,
    c("/row_attrs/Gene", "/row_attrs/gene", "/row_attrs/Accession")
  )
  n_cells <- loom_h5_length(
    paths,
    c("/col_attrs/CellID", "/col_attrs/cell_id", "/col_attrs/CellID_1")
  )
  if (is.na(n_features) || is.na(n_cells)) {
    n_features <- matrix_dim[[1]]
    n_cells <- matrix_dim[[2]]
  }
  matrix_orientation <- loom_matrix_orientation(
    matrix_dim = matrix_dim,
    n_features = n_features,
    n_cells = n_cells
  )

  features <- loom_read_names(
    path = path,
    paths = paths,
    candidates = c(
      "/row_attrs/Gene",
      "/row_attrs/gene",
      "/row_attrs/Accession"
    ),
    n = n_features,
    fallback_prefix = "feature"
  )
  cells <- loom_read_names(
    path = path,
    paths = paths,
    candidates = c(
      "/col_attrs/CellID",
      "/col_attrs/cell_id",
      "/col_attrs/CellID_1"
    ),
    n = n_cells,
    fallback_prefix = "cell"
  )

  counts <- loom_read_matrix_sparse(
    path = path,
    paths = paths,
    dataset = "/matrix",
    orientation = matrix_orientation,
    features = features,
    cells = cells,
    chunk_rows = chunk_rows
  )
  col_metadata <- loom_read_attrs_dataframe(
    path = path,
    paths = paths,
    group = "/col_attrs",
    n = n_cells,
    rownames = cells
  )
  feature_metadata <- loom_read_attrs_dataframe(
    path = path,
    paths = paths,
    group = "/row_attrs",
    n = n_features,
    rownames = features
  )

  srt <- Seurat::CreateSeuratObject(
    counts = counts,
    assay = "RNA",
    meta.data = col_metadata
  )
  if (ncol(feature_metadata) > 0) {
    srt[["RNA"]] <- Seurat::AddMetaData(
      object = srt[["RNA"]],
      metadata = feature_metadata
    )
  }

  for (layer in layers) {
    layer_path <- paste0("/layers/", layer)
    if (!loom_h5_exists(paths, layer_path)) {
      log_message(
        "Loom layer {.val {layer}} was not found and will be skipped",
        message_type = "warning",
        verbose = verbose
      )
      next
    }
    layer_dim <- loom_h5_dim(paths, layer_path)
    if (!identical(as.integer(layer_dim), as.integer(matrix_dim))) {
      log_message(
        "Loom layer {.val {layer}} has dimensions {.val {paste(layer_dim, collapse = ' x ')}} and will be skipped",
        message_type = "warning",
        verbose = verbose
      )
      next
    }
    layer_counts <- loom_read_matrix_sparse(
      path = path,
      paths = paths,
      dataset = layer_path,
      orientation = matrix_orientation,
      features = features,
      cells = cells,
      chunk_rows = chunk_rows
    )
    srt[[layer]] <- Seurat::CreateAssayObject(counts = layer_counts)
    if (ncol(feature_metadata) > 0) {
      srt[[layer]] <- Seurat::AddMetaData(
        object = srt[[layer]],
        metadata = feature_metadata
      )
    }
  }

  log_message(
    "Read {.file {path}} as {.cls Seurat} completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

adata_matrix_to_r <- function(x) {
  if (!inherits(x, "python.builtin.object")) {
    return(x)
  }

  scipy_sparse <- tryCatch(
    reticulate::import("scipy.sparse", convert = FALSE),
    error = function(e) NULL
  )
  if (
    !is.null(scipy_sparse) &&
      isTRUE(reticulate::py_to_r(scipy_sparse$issparse(x)))
  ) {
    tocoo <- reticulate::py_get_attr(x, "tocoo")
    x_coo <- reticulate::py_call(tocoo)
    dims <- as.integer(reticulate::py_to_r(reticulate::py_get_attr(
      x_coo,
      "shape"
    )))
    return(Matrix::sparseMatrix(
      i = as.integer(reticulate::py_to_r(reticulate::py_get_attr(
        x_coo,
        "row"
      ))) +
        1L,
      j = as.integer(reticulate::py_to_r(reticulate::py_get_attr(
        x_coo,
        "col"
      ))) +
        1L,
      x = as.numeric(reticulate::py_to_r(reticulate::py_get_attr(
        x_coo,
        "data"
      ))),
      dims = dims
    ))
  }

  py_to_r2(x)
}

py_to_r2 <- function(x) {
  if (inherits(x, "python.builtin.object")) {
    reticulate::py_to_r(x)
  } else {
    x
  }
}

get_adata_keys <- function(container) {
  if (inherits(container, "python.builtin.object")) {
    keys <- reticulate::iterate(container$keys())
  } else if (is.function(container$keys)) {
    keys <- container$keys()
  } else {
    keys <- names(container)
  }

  keys <- unlist(lapply(keys, py_to_r2), use.names = FALSE)
  keys <- as.character(keys)
  keys[!is.na(keys) & nzchar(keys)]
}

get_adata_element <- function(
  container,
  key,
  missing = c("error", "null")
) {
  missing <- match.arg(missing)
  if (inherits(container, "python.builtin.object")) {
    result <- tryCatch(
      reticulate::py_get_item(container, key),
      error = function(e) NULL
    )
    if (!is.null(result)) {
      return(result)
    }
  }
  if (is.function(container$get)) {
    result <- tryCatch(
      {
        container$get(key)
      },
      error = function(e) NULL
    )
    if (!is.null(result)) {
      return(result)
    }
  }
  tryCatch(
    {
      return(container[[key]])
    },
    error = function(e) {
      if (missing == "null") {
        return(NULL)
      }
      log_message(
        "Cannot access element: {.val {key}}",
        message_type = "error"
      )
    }
  )
}

get_adata_names <- function(adata, name_type = c("var", "obs")) {
  name_type <- match.arg(name_type)
  attr_name <- paste0(name_type, "_names")

  names_obj <- adata[[attr_name]]
  if (is.null(names_obj)) {
    log_message(
      "Cannot access element: {.val {attr_name}}",
      message_type = "error"
    )
  }

  names_r <- py_to_r2(names_obj)

  if (is.vector(names_r) || is.character(names_r)) {
    return(names_r)
  }

  if (is.list(names_r) && "values" %in% names(names_r)) {
    return(py_to_r2(names_r$values))
  }

  if (inherits(names_obj, "python.builtin.object")) {
    tryCatch(
      {
        return(py_to_r2(names_obj$values))
      },
      error = function(e) {
        return(names_r)
      }
    )
  }

  return(names_r)
}

check_python_element <- function(
  x,
  depth = max_depth(x)
) {
  if (depth == 0 || !is.list(x) || !inherits(x, "python.builtin.object")) {
    if (inherits(x, "python.builtin.object")) {
      x_r <- tryCatch(
        py_to_r2(x),
        error = identity
      )
      if (inherits(x_r, "error")) {
        return(x)
      } else {
        return(x_r)
      }
    } else {
      return(x)
    }
  } else {
    raw_depth <- max_depth(x)
    x <- lapply(
      x,
      function(element) {
        if (inherits(element, "python.builtin.object")) {
          element_r <- tryCatch(
            py_to_r2(element),
            error = identity
          )
          if (inherits(element_r, "error")) {
            return(element)
          } else {
            return(element_r)
          }
        } else {
          return(element)
        }
      }
    )
    cur_depth <- max_depth(x)
    if (cur_depth > raw_depth) {
      depth <- depth + 1
    }
    x_checked <- lapply(x, check_python_element, depth - 1)
    return(x_checked)
  }
}

loom_h5_paths <- function(path) {
  h5 <- rhdf5::h5ls(path, recursive = TRUE)
  h5[["full_path"]] <- ifelse(
    h5[["group"]] == "/",
    paste0("/", h5[["name"]]),
    paste0(h5[["group"]], "/", h5[["name"]])
  )
  h5[["full_path"]] <- gsub("//+", "/", h5[["full_path"]])
  h5
}

loom_h5_exists <- function(paths, name) {
  name <- gsub("//+", "/", name)
  name %in% paths[["full_path"]]
}

loom_h5_dim <- function(paths, name) {
  name <- gsub("//+", "/", name)
  i <- match(name, paths[["full_path"]])
  if (is.na(i)) {
    return(integer(0))
  }
  dim_raw <- paths[["dim"]][[i]]
  if (is.null(dim_raw) || length(dim_raw) == 0 || anyNA(dim_raw)) {
    return(integer(0))
  }
  if (is.numeric(dim_raw)) {
    return(as.integer(dim_raw))
  }
  dim_raw <- gsub(",", "", as.character(dim_raw))
  dim_raw <- trimws(unlist(strsplit(dim_raw, " x ", fixed = TRUE)))
  as.integer(dim_raw[nzchar(dim_raw)])
}

loom_h5_length <- function(paths, candidates) {
  for (candidate in candidates) {
    dims <- loom_h5_dim(paths, candidate)
    if (length(dims) > 0 && all(!is.na(dims))) {
      return(prod(dims))
    }
  }
  NA_integer_
}

loom_matrix_orientation <- function(
  matrix_dim,
  n_features,
  n_cells
) {
  if (identical(as.integer(matrix_dim), as.integer(c(n_features, n_cells)))) {
    return("features_by_cells")
  }
  if (identical(as.integer(matrix_dim), as.integer(c(n_cells, n_features)))) {
    return("cells_by_features")
  }
  log_message(
    "{.val /matrix} dimensions do not match loom row/column attributes",
    message_type = "error"
  )
}

loom_read_names <- function(
  path,
  paths,
  candidates,
  n,
  fallback_prefix
) {
  for (candidate in candidates) {
    if (!loom_h5_exists(paths, candidate)) {
      next
    }
    values <- tryCatch(
      as.vector(rhdf5::h5read(path, name = candidate)),
      error = function(e) NULL
    )
    if (!is.null(values) && length(values) == n) {
      values <- as.character(values)
      values[is.na(values) | !nzchar(values)] <- paste0(
        fallback_prefix,
        "_",
        which(is.na(values) | !nzchar(values))
      )
      return(make.unique(values))
    }
  }
  make.unique(paste0(fallback_prefix, "_", seq_len(n)))
}

loom_read_attrs_dataframe <- function(
  path,
  paths,
  group,
  n,
  rownames
) {
  group <- sub("/+$", "", group)
  rows <- paths[
    paths[["group"]] == group & paths[["otype"]] == "H5I_DATASET",
    ,
    drop = FALSE
  ]
  if (nrow(rows) == 0) {
    out <- data.frame(row.names = rownames)
    return(out)
  }

  attrs <- list()
  for (i in seq_len(nrow(rows))) {
    attr_path <- rows[["full_path"]][[i]]
    attr_name <- make.names(rows[["name"]][[i]])
    values <- tryCatch(
      as.vector(rhdf5::h5read(path, name = attr_path)),
      error = function(e) NULL
    )
    if (is.null(values) || length(values) != n) {
      next
    }
    if (is.raw(values) || is.list(values)) {
      next
    }
    attrs[[attr_name]] <- values
  }

  if (length(attrs) == 0) {
    out <- data.frame(row.names = rownames)
    return(out)
  }
  out <- as.data.frame(attrs, stringsAsFactors = FALSE, check.names = TRUE)
  rownames(out) <- rownames
  out
}

loom_read_matrix_sparse <- function(
  path,
  paths,
  dataset,
  orientation,
  features,
  cells,
  chunk_rows
) {
  dims <- loom_h5_dim(paths, dataset)
  if (length(dims) != 2) {
    log_message(
      "{.val {dataset}} must be a two-dimensional dataset",
      message_type = "error"
    )
  }
  n_features <- dims[[1]]
  n_cells <- dims[[2]]
  if (identical(orientation, "cells_by_features")) {
    n_features <- dims[[2]]
    n_cells <- dims[[1]]
  }
  if (length(features) != n_features || length(cells) != n_cells) {
    log_message(
      "The supplied dimnames do not match {.val {dataset}}",
      message_type = "error"
    )
  }

  feature_starts <- seq.int(1L, n_features, by = chunk_rows)
  triplet_i <- vector("list", length(feature_starts))
  triplet_j <- vector("list", length(feature_starts))
  triplet_x <- vector("list", length(feature_starts))
  for (chunk in seq_along(feature_starts)) {
    start <- feature_starts[[chunk]]
    end <- min(start + chunk_rows - 1L, n_features)
    if (identical(orientation, "features_by_cells")) {
      block <- rhdf5::h5read(
        file = path,
        name = dataset,
        index = list(start:end, seq_len(n_cells))
      )
      if (!is.matrix(block)) {
        block <- matrix(block, nrow = end - start + 1L, ncol = n_cells)
      }
      sparse_block <- Matrix::Matrix(block, sparse = TRUE)
    } else if (identical(orientation, "cells_by_features")) {
      block <- rhdf5::h5read(
        file = path,
        name = dataset,
        index = list(seq_len(n_cells), start:end)
      )
      if (!is.matrix(block)) {
        block <- matrix(block, nrow = n_cells, ncol = end - start + 1L)
      }
      sparse_block <- Matrix::t(Matrix::Matrix(block, sparse = TRUE))
    } else {
      log_message(
        "{.arg orientation} is invalid",
        message_type = "error"
      )
    }
    sparse_block <- Matrix::drop0(sparse_block)
    if (length(sparse_block@x) == 0) {
      next
    }
    summary_block <- Matrix::summary(sparse_block)
    triplet_i[[chunk]] <- as.integer(summary_block[["i"]]) + start - 1L
    triplet_j[[chunk]] <- as.integer(summary_block[["j"]])
    triplet_x[[chunk]] <- as.numeric(summary_block[["x"]])
  }

  triplet_i <- as.integer(unlist(triplet_i, use.names = FALSE))
  triplet_j <- as.integer(unlist(triplet_j, use.names = FALSE))
  triplet_x <- as.numeric(unlist(triplet_x, use.names = FALSE))

  mat <- Matrix::sparseMatrix(
    i = triplet_i,
    j = triplet_j,
    x = triplet_x,
    dims = c(n_features, n_cells),
    dimnames = list(features, cells)
  )
  methods::as(mat, "dgCMatrix")
}
