#' @title CSS integration function
#'
#' @inheritParams RunIntegration
#' @param CSS_dims_use Dimensions returned by CSS that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param CSS_params A list of parameters for the [simspec::cluster_sim_spectrum](https://github.com/quadbio/simspec) function.
#'
#' @export
CSS_integrate <- function(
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
  CSS_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  CSS_params = list(),
  verbose = TRUE,
  seed = 11
) {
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
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  linear_reduction <- resolve_integration_linear_reduction(
    linear_reduction,
    srt_merge
  )
  linear_reduction_dims <- extend_integration_dims(
    linear_reduction_dims,
    linear_reduction_dims_use
  )
  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  check_r("quadbio/simspec", verbose = FALSE)
  set.seed(seed)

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
    log_message("Perform ScaleData")
    assay_merge <- SeuratObject::DefaultAssay(srt_merge)
    if (inherits(srt_merge[[assay_merge]], "Assay5")) {
      srt_merge <- disk_join_seurat_layers(srt_merge, assay = assay_merge)
    }
    srt_merge <- ScaleData(
      object = srt_merge,
      split.by = if (isTRUE(scale_within_batch)) batch else NULL,
      assay = SeuratObject::DefaultAssay(srt_merge),
      features = HVF,
      vars.to.regress = vars_to_regress,
      model.use = regression_model,
      verbose = FALSE
    )
  }

  log_message(
    "Perform {.val {linear_reduction}} linear dimension reduction"
  )
  srt_merge <- RunDimsReduction(
    srt_merge,
    prefix = "CSS",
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
      reduction = paste0("CSS", linear_reduction),
      normalization_method = normalization_method,
      reduction_method = linear_reduction
    )
  }

  log_message(
    "Perform {.pkg CSS} integration",
    verbose = verbose
  )
  log_message(
    "Using {.val {paste0('CSS', linear_reduction)}} ({.val {min(linear_reduction_dims_use)}}:{.val {max(linear_reduction_dims_use)}}) as input",
    verbose = verbose
  )
  srt_css <- srt_merge
  if (
    inherits(
      Seurat::GetAssay(srt_css, assay = SeuratObject::DefaultAssay(srt_css)),
      "Assay5"
    )
  ) {
    srt_css <- disk_join_seurat_layers(
      srt_css,
      assay = SeuratObject::DefaultAssay(srt_css)
    )
  }
  params <- list(
    object = srt_css,
    use_dr = paste0("CSS", linear_reduction),
    dims_use = linear_reduction_dims_use,
    var_genes = HVF,
    label_tag = batch,
    reduction.name = "CSS",
    reduction.key = "CSS_",
    verbose = FALSE
  )
  for (nm in names(CSS_params)) {
    params[[nm]] <- CSS_params[[nm]]
  }
  srt_integrated <- invoke_fun(css_simspec_method(), params)

  if (any(is.na(srt_integrated@reductions[["CSS"]]@cell.embeddings))) {
    log_message(
      "NA detected in the CSS embeddings. You can try to use a lower resolution value in the {.arg CSS_params}.",
      message_type = "error"
    )
  }
  if (is.null(CSS_dims_use)) {
    CSS_dims_use <- seq_len(
      ncol(srt_integrated[["CSS"]]@cell.embeddings)
    )
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "CSS",
    HVF = HVF,
    reduction = "CSS",
    dims_use = CSS_dims_use,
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

css_simspec_method <- function() {
  scope <- new.env(parent = getNamespace("simspec"))
  for (name in c(
    "cluster_sim_spectrum.Seurat",
    "cluster_sim_spectrum.default",
    "build_knn_graph"
  )) {
    fun <- get_namespace_fun("simspec", name)
    environment(fun) <- scope
    scope[[name]] <- fun
  }
  compute <- scope$cluster_sim_spectrum.default
  scope$cluster_sim_spectrum.default <- function(object, ..., dr_input = NULL) {
    if (is_disk_matrix(object)) {
      object <- disk_ensure_dgc(object)
    }
    if (is_disk_matrix(dr_input)) {
      dr_input <- disk_ensure_dgc(dr_input)
    }
    compute(object = object, ..., dr_input = dr_input)
  }
  scope$rank_input_matrix <- local({
    rank <- get_namespace_fun("simspec", "rank_input_matrix")
    input <- values <- NULL
    function(mat) {
      if (!identical(mat, input)) {
        values <<- rank(mat)
        input <<- mat
      }
      values
    }
  })
  scope$.Call <- function(.NAME, ..., PACKAGE) {
    if (
      identical(.NAME, "_Seurat_ComputeSNN") && identical(PACKAGE, "Seurat")
    ) {
      symbol <- getNativeSymbolInfo(.NAME, PACKAGE = PACKAGE)
      args <- list(...)
      if (symbol$numParameters == 3L && length(args) == 2L) {
        args[[3L]] <- 1L
      }
      return(do.call(base::.Call, c(list(symbol), args)))
    }
    do.call(base::.Call, c(list(.NAME), list(...), list(PACKAGE = PACKAGE)))
  }
  scope$cluster_sim_spectrum.Seurat
}
