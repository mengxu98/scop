#' @title Harmony integration function
#'
#' @inheritParams RunIntegration
#' @param harmony_dims_use Dimensions returned by RunHarmony that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param RunHarmony_params A list of parameters for [harmony::RunHarmony], default is an empty list.
#'
#' @export
Harmony_integrate <- function(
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
  harmony_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  RunHarmony_params = list(),
  verbose = TRUE,
  seed = 11
) {
  linear_reduction <- resolve_integration_linear_reduction(
    linear_reduction,
    srt_merge,
    verbose = verbose,
    warning_message = "Only the first of {.val {linear_reduction}} will be used"
  )
  linear_reduction_dims <- extend_integration_dims(
    linear_reduction_dims,
    linear_reduction_dims_use
  )
  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  set.seed(seed)

  validate_integration_input_cells(srt_list, srt_merge)
  assay_source <- if (is.null(srt_list)) srt_merge else srt_list[[1L]]
  assay_use <- assay %||% SeuratObject::DefaultAssay(assay_source)
  if (inherits(assay_source[[assay_use]], "Assay5")) {
    if (is.null(srt_list)) {
      srt_merge <- disk_join_seurat_layers(srt_merge, assay = assay_use)
    } else if (
      !any(vapply(
        srt_list,
        disk_assay_has_disk,
        logical(1L),
        assay = assay_use
      ))
    ) {
      joined_assay <- Reduce(
        merge,
        lapply(srt_list, function(srt) srt[[assay_use]])
      )
      joined_assay <- SeuratObject::JoinLayers(joined_assay)
      srt_list <- lapply(srt_list, function(srt) {
        variable_features <- SeuratObject::VariableFeatures(srt[[assay_use]])
        srt[[assay_use]] <- subset(
          joined_assay,
          cells = colnames(srt[[assay_use]])
        )
        SeuratObject::VariableFeatures(srt[[assay_use]]) <- variable_features
        srt
      })
    }
  }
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
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  if (normalization_method == "TFIDF") {
    log_message(
      "{.arg normalization_method} is {.val TFIDF}. Use {.pkg lsi} workflow..."
    )
    do_scaling <- FALSE
    linear_reduction <- "svd"
  }
  if (
    should_scale_integration_data(
      srt_merge,
      HVF,
      do_scaling,
      linear_reduction = linear_reduction,
      vars_to_regress = vars_to_regress,
      scale_within_batch = scale_within_batch
    )
  ) {
    log_message("Perform {.fn Seurat::ScaleData}")
    srt_merge <- scale_integrated_assay_data(
      srt_merge,
      HVF,
      batch,
      scale_within_batch,
      vars_to_regress,
      regression_model,
      scale_fun = ScaleData
    )
  }

  log_message(
    "Perform linear dimension reduction({.val {linear_reduction}})"
  )
  srt_merge <- RunDimsReduction(
    srt_merge,
    prefix = "Harmony",
    features = HVF,
    assay = SeuratObject::DefaultAssay(srt_merge),
    linear_reduction = linear_reduction,
    linear_reduction_dims = linear_reduction_dims,
    linear_reduction_params = linear_reduction_params,
    force_linear_reduction = force_linear_reduction,
    verbose = verbose,
    seed = seed
  )
  if (is.null(linear_reduction_dims_use)) {
    linear_reduction_dims_use <- resolve_linear_dims_use(
      srt = srt_merge,
      reduction = paste0("Harmony", linear_reduction),
      normalization_method = normalization_method,
      reduction_method = linear_reduction
    )
  }

  log_message(
    "Perform {.pkg Harmony} integration",
    verbose = verbose
  )
  log_message(
    "Using {.val {paste0('Harmony', linear_reduction)}} ({.val {min(linear_reduction_dims_use)}}:{.val {max(linear_reduction_dims_use)}}) as input",
    verbose = verbose
  )
  params <- list(
    object = srt_merge,
    group.by.vars = batch,
    assay = SeuratObject::DefaultAssay(srt_merge),
    reduction = paste0("Harmony", linear_reduction),
    dims.use = linear_reduction_dims_use,
    reduction.name = "Harmony",
    reduction.key = "Harmony_",
    verbose = FALSE
  )
  default_assay <- SeuratObject::DefaultAssay(srt_merge)
  has_scale_layer <- !inherits(srt_merge[[default_assay]], "Assay5") ||
    "scale.data" %in% SeuratObject::Layers(srt_merge[[default_assay]])
  feature_num <- if (has_scale_layer) {
    nrow(
      suppressWarnings(
        GetAssayData5(
          srt_merge,
          layer = "scale.data",
          assay = default_assay
        )
      )
    )
  } else {
    0L
  }
  if (feature_num == 0) {
    params[["project.dim"]] <- FALSE
  }
  if (!is.null(RunHarmony_params[["reduction.save"]])) {
    RunHarmony_params[["reduction.name"]] <- RunHarmony_params[[
      "reduction.name"
    ]] %||%
      RunHarmony_params[["reduction.save"]]
    RunHarmony_params[["reduction.save"]] <- NULL
  }
  for (nm in names(RunHarmony_params)) {
    params[[nm]] <- RunHarmony_params[[nm]]
  }
  params[["seed.use"]] <- params[["seed.use"]] %||% seed
  srt_integrated <- invoke_fun(RunHarmony2, params)
  harmony_reduction <- params[["reduction.name"]] %||% "Harmony"

  if (is.null(harmony_dims_use)) {
    harmony_dims_use <- seq_len(
      ncol(
        srt_integrated[[harmony_reduction]]@cell.embeddings
      )
    )
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "Harmony",
    HVF = HVF,
    reduction = harmony_reduction,
    dims_use = harmony_dims_use,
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
