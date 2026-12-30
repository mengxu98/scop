#' @title LIGER integration function
#'
#' @md
#' @inheritParams RunIntegration
#' @param liger_dims_use Dimensions returned by LIGER that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param optimizeALS_params A list of parameters for the [rliger::runIntegration] function.
#' @param quantilenorm_params A list of parameters for the [rliger::quantileNorm] function.
#'
#' @export
#'
#' @examples
#' data(panc8_sub)
#' panc8_sub <- LIGER_integrate(
#'   panc8_sub,
#'   batch = "tech"
#' )
#' CellDimPlot(
#'   panc8_sub,
#'   group.by = c("tech", "celltype")
#' )
LIGER_integrate <- function(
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
  liger_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  optimizeALS_params = list(),
  quantilenorm_params = list(),
  verbose = TRUE,
  seed = 11
) {
  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  check_r(c("rliger", "RcppPlanc"), verbose = FALSE, strict = TRUE)
  set.seed(seed)

  validate_integration_input_cells(srt_list, srt_merge)
  srt_merge_raw <- srt_merge
  checked <- prepare_integration_data(
    srt_list,
    srt_merge,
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
    verbose = verbose,
    seed = seed,
    list_verbose = TRUE
  )
  srt_merge <- checked[["srt_merge"]]
  srt_list <- checked[["srt_list"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  if (min(sapply(srt_list, ncol)) < 30) {
    log_message(
      "The cell count in some batches is lower than 30, which may not be suitable for the current integration method",
      message_type = "warning",
      verbose = verbose
    )
    answer <- log_message(
      "Are you sure to continue?",
      message_type = "ask"
    )
    if (isFALSE(answer)) {
      return(srt_merge)
    }
  }

  checked <- srt_list <- NULL
  SeuratObject::VariableFeatures(srt_merge) <- HVF
  active <- SeuratObject::DefaultAssay(srt_merge)
  source_assay <- srt_merge[[active]]
  liger_scale_features <- character()
  if (
    !isTRUE(do_scaling) &&
      any(grepl("^ligerScaleData($|[.])", SeuratObject::Layers(source_assay)))
  ) {
    liger_scale_features <- rownames(GetAssayData5(
      srt_merge,
      layer = "ligerScaleData",
      assay = active
    ))
  }
  if (isFALSE(do_scaling) && length(liger_scale_features) == 0) {
    log_message(
      "When {.arg do_scaling} is FALSE, the layer {.val ligerScaleData} must already exist",
      message_type = "error"
    )
  }
  if (
    isTRUE(do_scaling) ||
      (is.null(do_scaling) && any(!HVF %in% liger_scale_features))
  ) {
    log_message(
      "Prepare {.pkg rliger} layer {.val ligerScaleData} ...",
      verbose = verbose
    )
    disk_data <- disk_assay_has_disk(source_assay, layers = "data")
    scaled <- if (disk_data) liger_scale_disk(srt_merge, active, HVF, batch)
    if (!is.null(scaled)) {
      srt_merge <- scaled
      scaled <- NULL
    } else {
      if (disk_data) {
        srt_merge <- integration_feature_input(srt_merge, active, HVF)
      }
      srt_merge <- invoke_fun(
        rliger::scaleNotCenter,
        list(
          object = srt_merge,
          assay = SeuratObject::DefaultAssay(srt_merge),
          layer = "data",
          save = "ligerScaleData",
          datasetVar = batch,
          features = HVF
        )
      )
      if (disk_data) {
        source_assay$ligerScaleData <- srt_merge[[active]]$ligerScaleData
        srt_merge <- integration_replace_assay(srt_merge, active, source_assay)
      }
    }
  }

  source_assay <- NULL
  log_message(
    "Perform {.pkg LIGER} integration",
    verbose = verbose
  )
  params1 <- list(
    object = srt_merge,
    k = 20,
    method = "iNMF",
    datasetVar = batch,
    useLayer = "ligerScaleData",
    assay = SeuratObject::DefaultAssay(srt_merge),
    seed = seed,
    verbose = FALSE
  )
  for (nm in names(optimizeALS_params)) {
    params1[[nm]] <- optimizeALS_params[[nm]]
  }
  srt_merge <- invoke_fun(rliger::runIntegration, params1)

  params1 <- NULL
  reduction1 <- Embeddings(object = srt_merge[["inmf"]])
  colnames(reduction1) <- paste0("riNMF_", seq_len(ncol(reduction1)))
  loadings1 <- SeuratObject::Loadings(object = srt_merge[["inmf"]])
  if (ncol(loadings1) == ncol(reduction1)) {
    colnames(loadings1) <- colnames(reduction1)
  }
  srt_merge[["iNMF_raw"]] <- CreateDimReducObject(
    embeddings = reduction1,
    loadings = loadings1,
    assay = SeuratObject::DefaultAssay(srt_merge),
    key = "riNMF_"
  )

  ref_dataset <- names(
    sort(table(srt_merge[[batch]][, 1]), decreasing = TRUE)
  )[1]
  params2 <- list(
    object = srt_merge,
    reduction = "inmf",
    reference = ref_dataset,
    useDims = seq_len(ncol(reduction1)),
    verbose = FALSE
  )
  for (nm in names(quantilenorm_params)) {
    params2[[nm]] <- quantilenorm_params[[nm]]
  }
  srt_merge <- invoke_fun(rliger::quantileNorm, params2)
  params2 <- reduction1 <- loadings1 <- NULL
  srt_merge[["LIGER"]] <- CreateDimReducObject(
    embeddings = Embeddings(object = srt_merge[["inmfNorm"]]),
    assay = SeuratObject::DefaultAssay(srt_merge),
    key = "LIGER_"
  )
  srt_integrated <- srt_merge
  srt_merge <- NULL
  if (is.null(liger_dims_use)) {
    liger_dims_use <- seq_len(
      ncol(srt_integrated[["LIGER"]]@cell.embeddings)
    )
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "LIGER",
    HVF = HVF,
    reduction = "LIGER",
    dims_use = liger_dims_use,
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

liger_scale_disk <- function(object, assay, features, batch) {
  if (
    !identical(SeuratObject::Layers(object[[assay]], search = "data"), "data")
  ) {
    return(NULL)
  }
  scale <- get0(
    "scaleNotCenter_byRow_perDataset_rcpp",
    envir = asNamespace("rliger"),
    mode = "function",
    inherits = FALSE
  )
  if (is.null(scale) || length(formals(scale)) != 3L) {
    return(NULL)
  }
  layer <- SeuratObject::LayerData(object, assay = assay, layer = "data")
  if (
    !is_disk_matrix(layer) ||
      !identical(colnames(layer), colnames(object)) ||
      anyDuplicated(features) ||
      !all(features %in% rownames(layer))
  ) {
    return(NULL)
  }
  groups <- object[[batch, drop = TRUE]]
  if (!is.factor(groups)) {
    groups <- factor(groups)
  }
  groups <- droplevels(groups)
  if (anyNA(groups) || length(groups) != ncol(layer)) {
    return(NULL)
  }
  data <- disk_ensure_dgc(layer, features = features)
  if (!identical(rownames(data), features)) {
    return(NULL)
  }
  scaled <- scale(data, as.integer(groups) - 1L, nlevels(groups))
  scaled@x[is.na(scaled@x)] <- 0
  dimnames(scaled) <- dimnames(data)
  source <- object[[assay]]
  source$ligerScaleData <- scaled
  integration_replace_assay(object, assay, source)
}
