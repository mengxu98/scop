#' @title MNN integration function
#'
#' @inheritParams RunIntegration
#' @param mnnCorrect_params A list of parameters for the batchelor::mnnCorrect function. The default variance adjustment needs dense batches of selected features. The
#' default is an empty list.
#' @export
MNN_integrate <- function(
  srt_merge = NULL,
  batch = NULL,
  append = TRUE,
  srt_list = NULL,
  assay = NULL,
  do_normalization = NULL,
  normalization_method = "LogNormalize",
  do_HVF_finding = TRUE,
  HVF_source = "separate",
  HVF_method = "vst",
  nHVF = 2000,
  HVF_min_intersection = 1,
  HVF = NULL,
  do_scaling = TRUE,
  vars_to_regress = NULL,
  regression_model = "linear",
  scale_within_batch = FALSE,
  linear_reduction = "pca",
  linear_reduction_dims = 50,
  linear_reduction_dims_use = NULL,
  linear_reduction_params = list(),
  force_linear_reduction = FALSE,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  mnnCorrect_params = list(),
  verbose = TRUE,
  seed = 11
) {
  linear_reduction <- resolve_integration_linear_reduction(
    linear_reduction,
    srt_merge,
    warning_message = "Only the first method in the 'linear_reduction' will be used."
  )
  linear_reduction_dims <- extend_integration_dims(
    linear_reduction_dims,
    linear_reduction_dims_use
  )
  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  check_r("batchelor", verbose = FALSE)
  set.seed(seed)

  validate_integration_input_cells(srt_list, srt_merge)
  srt_merge_raw <- srt_merge
  if (is.null(srt_list)) {
    srt_list <- Seurat::SplitObject(
      object = srt_merge,
      split.by = batch
    )
  }
  checked <- CheckDataList(
    srt_list = srt_list,
    batch = batch,
    assay = assay,
    do_normalization = do_normalization,
    do_HVF_finding = do_HVF_finding,
    normalization_method = normalization_method,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
    HVF = HVF,
    vars_to_regress = vars_to_regress,
    seed = seed
  )
  srt_list <- checked[["srt_list"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  if (is.null(srt_merge) && !is.null(srt_list)) {
    srt_merge <- Reduce(merge, srt_list)
  }

  if (normalization_method == "TFIDF") {
    log_message(
      "{.arg normalization_method} is {.val TFIDF}. Use {.pkg lsi} workflow..."
    )
    do_scaling <- FALSE
    linear_reduction <- "svd"
  }
  sce_list <- mnn_batches(srt_list, HVF, "MNN", verbose)
  log_message("Perform {.pkg MNN} integration")
  params <- c(
    sce_list,
    list(cos.norm.out = FALSE)
  )
  for (nm in names(mnnCorrect_params)) {
    params[[nm]] <- mnnCorrect_params[[nm]]
  }
  out <- invoke_fun(batchelor::mnnCorrect, params)

  srt_integrated <- srt_merge
  srt_merge <- NULL
  srt_integrated[["MNNcorrected"]] <- CreateAssayObject(
    counts = SummarizedExperiment::assay(out, "corrected")
  )
  SeuratObject::VariableFeatures(srt_integrated[["MNNcorrected"]]) <- HVF
  SeuratObject::DefaultAssay(srt_integrated) <- "MNNcorrected"
  if (should_scale_integration_data(srt_integrated, HVF, do_scaling)) {
    log_message("Perform ScaleData")
    srt_integrated <- ScaleData(
      object = srt_integrated,
      split.by = if (isTRUE(scale_within_batch)) batch else NULL,
      assay = SeuratObject::DefaultAssay(srt_integrated),
      features = HVF,
      vars.to.regress = vars_to_regress,
      model.use = regression_model,
      verbose = FALSE
    )
  }

  log_message(
    "Perform {.val {linear_reduction}} linear dimension reduction",
    verbose = verbose
  )
  srt_integrated <- RunDimsReduction(
    srt_integrated,
    prefix = "MNN",
    features = HVF,
    assay = SeuratObject::DefaultAssay(srt_integrated),
    linear_reduction = linear_reduction,
    linear_reduction_dims = linear_reduction_dims,
    linear_reduction_params = linear_reduction_params,
    force_linear_reduction = force_linear_reduction,
    verbose = verbose,
    seed = seed
  )
  if (is.null(linear_reduction_dims_use)) {
    linear_reduction_dims_use <- resolve_linear_dims_use(
      srt = srt_integrated,
      reduction = paste0("MNN", linear_reduction),
      normalization_method = normalization_method,
      reduction_method = linear_reduction
    )
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "MNN",
    HVF = HVF,
    reduction = paste0("MNN", linear_reduction),
    dims_use = linear_reduction_dims_use,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_algorithm_index = cluster_algorithm_index,
    cluster_resolution = cluster_resolution,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    append = append,
    seed = seed,
    verbose = verbose
  )
}


#' @title FastMNN integration function
#'
#' @inheritParams RunIntegration
#' @param fastMNN_dims_use Dimensions returned by fastMNN that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param fastMNN_params A list of parameters for the batchelor::fastMNN function, default is an empty list. With disk input, selected features are passed as sparse matrices and the reconstructed assay is written in blocks under the scop.disk.dir option.
#'
#' @export
fastMNN_integrate <- function(
  srt_merge = NULL,
  batch = NULL,
  append = TRUE,
  srt_list = NULL,
  assay = NULL,
  do_normalization = NULL,
  normalization_method = "LogNormalize",
  do_HVF_finding = TRUE,
  HVF_source = "separate",
  HVF_method = "vst",
  nHVF = 2000,
  HVF_min_intersection = 1,
  HVF = NULL,
  fastMNN_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  fastMNN_params = list(),
  verbose = TRUE,
  seed = 11
) {
  if (
    any(
      !nonlinear_reduction %in%
        c(
          "umap",
          "umap-naive",
          "tsne",
          "dm",
          "phate",
          "pacmap",
          "trimap",
          "largevis",
          "fr"
        )
    )
  ) {
    log_message(
      "'nonlinear_reduction' must be one of 'umap', 'tsne', 'dm', 'phate', 'pacmap', 'trimap', 'largevis', 'fr'.",
      message_type = "error"
    )
  }
  if (!cluster_algorithm %in% c("louvain", "slm", "leiden")) {
    log_message(
      "'cluster_algorithm' must be one of 'louvain', 'slm', 'leiden'.",
      message_type = "error"
    )
  }
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  check_r("batchelor", verbose = FALSE)
  set.seed(seed)

  validate_integration_input_cells(srt_list, srt_merge)
  srt_merge_raw <- srt_merge
  if (is.null(srt_list)) {
    srt_list <- Seurat::SplitObject(object = srt_merge, split.by = batch)
  }
  checked <- CheckDataList(
    srt_list = srt_list,
    batch = batch,
    assay = assay,
    do_normalization = do_normalization,
    do_HVF_finding = do_HVF_finding,
    normalization_method = normalization_method,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
    HVF = HVF,
    seed = seed
  )
  srt_list <- checked[["srt_list"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  if (is.null(srt_merge) && !is.null(srt_list)) {
    srt_merge <- Reduce(merge, srt_list)
  }

  sce_list <- mnn_batches(srt_list, HVF, "fastMNN", verbose)
  log_message("Perform {.pkg fastMNN} integration")
  params <- c(
    sce_list,
    list()
  )
  for (nm in names(fastMNN_params)) {
    params[[nm]] <- fastMNN_params[[nm]]
  }
  out <- invoke_fun(batchelor::fastMNN, params)

  srt_integrated <- srt_merge
  srt_merge <- NULL
  reconstructed <- SummarizedExperiment::assay(out, "reconstructed")
  srt_integrated[["fastMNNcorrected"]] <- fastmnn_assay(
    reconstructed,
    any(vapply(srt_list, disk_assay_has_disk, logical(1L)))
  )
  SeuratObject::DefaultAssay(srt_integrated) <- "fastMNNcorrected"
  SeuratObject::VariableFeatures(srt_integrated[["fastMNNcorrected"]]) <- HVF
  reduction <- out@int_colData$reducedDims$corrected
  colnames(reduction) <- paste0("fastMNN_", seq_len(ncol(reduction)))
  srt_integrated[["fastMNN"]] <- CreateDimReducObject(
    embeddings = reduction,
    key = "fastMNN_",
    assay = "fastMNNcorrected"
  )

  if (is.null(fastMNN_dims_use)) {
    fastMNN_dims_use <- 1:ncol(srt_integrated[["fastMNN"]]@cell.embeddings)
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "fastMNN",
    HVF = HVF,
    reduction = "fastMNN",
    dims_use = fastMNN_dims_use,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_algorithm_index = cluster_algorithm_index,
    cluster_resolution = cluster_resolution,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    append = append,
    seed = seed,
    verbose = verbose
  )
}

mnn_batches <- function(srt_list, features, method, verbose) {
  warned <- FALSE
  batches <- lapply(srt_list, function(srt) {
    assay <- SeuratObject::DefaultAssay(srt)
    layers <- SeuratObject::Layers(srt[[assay]])
    x <- if (any(grepl("^data($|[.])", layers))) {
      GetAssayData5(srt, layer = "data", assay = assay)
    }
    fallback <- is.null(dim(x)) || any(dim(x) == 0L)
    if (fallback) {
      if (!warned) {
        log_message(
          "Layer {.val data} is empty for {method} input. Fallback to {.val counts} with {.fn log1p} transform.",
          message_type = "warning",
          verbose = verbose
        )
        warned <<- TRUE
      }
      x <- GetAssayData5(srt, layer = "counts", assay = assay)
    }
    x <- x[features, , drop = FALSE]
    if (any(dim(x) == 0L)) {
      stop(
        "No available features/cells for ",
        method,
        " after preparing logcounts."
      )
    }
    if (identical(method, "MNN")) {
      x <- as.matrix(disk_backend_matrix(
        x,
        "batchelor::mnnCorrect",
        dense = TRUE
      ))
    } else if (is_disk_matrix(x)) {
      x <- disk_ensure_dgc(x)
    }
    if (fallback) {
      if (inherits(x, "dgCMatrix")) {
        x@x <- log1p(x@x)
      } else {
        x <- log1p(x)
      }
    }
    SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = x))
  })
  if (is.null(names(batches))) {
    names(batches) <- paste0("sce_", seq_along(batches))
  }
  batches
}

fastmnn_assay <- function(x, disk) {
  if (!disk) {
    return(CreateAssayObject(
      counts = Matrix::Matrix(as.matrix(x), sparse = TRUE)
    ))
  }
  path <- disk_layer_path("fastMNN_")
  width <- 2^floor(log2(max(1, 2^21 / nrow(x))))
  blocks <- disk_analysis_blocks(ncol(x), nrow(x), cap = min(256L, width))
  output <- disk_write_columns(
    path,
    rownames(x),
    colnames(x),
    blocks,
    function(index) {
      methods::as(as.matrix(x[, index, drop = FALSE]), "dgCMatrix")
    }
  )
  container <- SeuratObject::CreateSeuratObject(
    counts = output,
    assay = "fastMNNcorrected"
  )
  assay <- container[["fastMNNcorrected"]]
  SeuratObject::LayerData(assay, layer = "data") <- output
  assay
}
