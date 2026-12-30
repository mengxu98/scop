#' @title Standard single-cell and spatial workflow
#'
#' @description
#' Normalize, find variable features, scale, reduce dimensions, and cluster a
#' `Seurat` object. `workflow = "spatial"` adds spot QC, spatial variable
#' features, optional spatial clustering, and optional deconvolution. It is
#' not a multi-slice integration orchestrator.
#'
#' Objects that also contain a `ChromatinAssay` are preprocessed sequentially
#' (default assay, then chromatin). In-memory and disk-backed Assay5 peak counts use NormalizeData, FindVariableFeatures and RunLSI. Counts-only input keeps no extra data layer. Explicitly normalized input reuses its TFIDF layer by default. Both lsi and svd select this path. For other assay names without modality metadata, select TFIDF explicitly. Split disk RNA layers are joined after feature selection. Cross-store joins write under the scop.disk.dir option or the user data directory. RunLSI defaults to an adaptive residual tolerance of 1e-7. Supply named RunLSI options via linear_reduction_params, including n.iter for fixed iterations.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams scop-params
#' @param prefix Prefix for intermediate object names.
#' @param workflow `"single_cell"` or `"spatial"` (one explicitly selected spatial context).
#' @param do_spot_qc,spot_qc_params Run [RunSpotQC()] and extra arguments.
#' @param do_spatial_variable_features,spatial_variable_features_params
#' Run [RunSpatialVariableFeatures()]. The workflow defaults
#' `set_variable_features = FALSE` so expression HVFs are kept.
#' @param do_spatial_cluster,spatial_cluster_method,spatial_q,bayesspace_params
#' Spatial clustering with `"BayesSpace"`, `"BANKSY"`, or `"SmoothClust"`.
#' `spatial_q = NULL` uses ordinary clusters for BayesSpace/SmoothClust.
#' BANKSY uses its resolution parameter and rejects a supplied `spatial_q`.
#' @param spatial_cluster_params Named method-specific arguments. For BayesSpace,
#' use either this list or the retained `bayesspace_params`, not both.
#' @param do_spatial_qc,spatial_qc_params Run spatially aware [RunSpotSweeper()]
#' before preprocessing. Filtering is disabled; inspect its QC labels first.
#' @param spanorm_params Arguments for [RunSpaNorm()] when
#' `normalization_method = "SpaNorm"`. Creates a separate normalized assay;
#' count-based methods continue to use the original assay.
#' @param qc_params Named arguments passed to [RunCellQC()] for a single-cell
#' RNA workflow. `NULL` skips QC; `list()` runs doublet detection followed
#' by decontX and preprocesses the corrected assay. Use uncorrected RNA counts.
#' A doublet-only workflow filters called doublets unless explicitly requested otherwise.
#' If selecting decontX, its corrected counts must cover all retained cells.
#' @param spatial_data_type Observation type: `"auto"`, `"spot"`, `"bin"`, or
#' `"cell"`. Auto uses import provenance or image evidence, otherwise unknown.
#' Cell observations cannot use BayesSpace or spot deconvolution in this workflow.
#' @param reference,reference_label,reference_assay Optional single-cell reference
#' for deconvolution.
#' @param do_deconvolution,deconvolution_method,deconvolution_params
#' Deconvolution (`"RCTD"`, `"SPOTlight"`, or `"Cell2location"`). `NULL` runs
#' when `reference` or cell2location signatures are provided.
#' @param do_normalization,normalization_method Normalize if the assay has no
#' scaled data (`NULL`). One of `"LogNormalize"`, `"SCT"`, `"TFIDF"`, `"scran"`.
#' `"SCT"` switches downstream steps to the `"SCT"` assay.
#' @param do_HVF_finding,HVF_method,nHVF,HVF Highly variable features.
#' `HVF_method` is `"vst"`, `"mvp"`, `"disp"`, or `"scran"`.
#' @param do_scaling Force scaling via ScaleData.
#' @param vars_to_regress Regressors used in scaling. `NULL` uses none.
#' @param regression_model `"linear"`, `"poisson"`, or `"negativebinomial"`.
#' @param linear_reduction,linear_reduction_dims,linear_reduction_dims_use,linear_reduction_params,force_linear_reduction
#' Linear reduction (`"pca"`, `"svd"`, `"ica"`, `"nmf"`, `"mds"`, `"glmpca"`).
#' `linear_reduction_dims_use = NULL` uses estimated dimensions unless the method
#' specifies a different default; explicit values select computed components.
#' @param nonlinear_reduction,nonlinear_reduction_dims,nonlinear_reduction_params,force_nonlinear_reduction
#' Nonlinear reduction (`"umap"`, `"umap-naive"`, `"tsne"`, `"dm"`, `"phate"`,
#' `"pacmap"`, `"trimap"`, `"largevis"`, `"fr"`).
#' @param neighbor_metric,neighbor_k Neighbor graph (`"euclidean"`, `"cosine"`,
#' `"manhattan"`, `"hamming"`).
#' @param cluster_algorithm,cluster_resolution Clustering (`"louvain"`, `"slm"`,
#' `"leiden"`). Larger `cluster_resolution` yields fewer clusters.
#' @param ... Arguments passed to other functions.
#' @return A `Seurat` object. Spatial workflows store per-stage execution and
#' result-storage state in `srt@tools[["run_standard_spatial_workflow"]]`,
#' including the effective `set_variable_features` value, `result_stored`, and
#' `result_location`. A failed stage signals an error with the same table in
#' attribute `standard_spatial_stages`.
#'
#' @details
#' ATAC defaults select the available dimensions from 2:30. Explicit ATAC
#' dimensions must exist in the computed reduction.
#' ATAC workflows record selected dimensions, cells, features and Pearson
#' correlations with raw library depth in
#' `Misc(reduction, "scop_atac_representation")`. Undefined correlations remain
#' NA. A requested ATAC graph, clustering or nonlinear-reduction failure stops
#' the workflow; a partially processed object is not returned as successful.
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "SubCellType"
#' )
#'
#' # Use a combination of different linear
#' # or nonlinear dimension reduction methods
#' linear_reductions <- c(
#'   "pca", "nmf", "mds"
#' )
#' pancreas_sub <- RunStandardWorkflow(
#'   pancreas_sub,
#'   linear_reduction = linear_reductions,
#'   nonlinear_reduction = "umap"
#' )
#' plist1 <- lapply(
#'   linear_reductions, function(lr) {
#'     CellDimPlot(
#'       pancreas_sub,
#'       group.by = "SubCellType",
#'       reduction = paste0(
#'         "Standard", lr, "UMAP2D"
#'       ),
#'       xlab = "", ylab = "",
#'       title = paste0(lr, "_umap"),
#'       legend.position = "none",
#'       theme_use = "theme_blank"
#'     )
#'   }
#' )
#' patchwork::wrap_plots(plist1)
#'
#' nonlinear_reductions <- c(
#'   "umap", "tsne", "fr"
#' )
#' pancreas_sub <- RunStandardWorkflow(
#'   pancreas_sub,
#'   linear_reduction = "pca",
#'   nonlinear_reduction = nonlinear_reductions
#' )
#' plist2 <- lapply(
#'   nonlinear_reductions, function(nr) {
#'     CellDimPlot(
#'       pancreas_sub,
#'       group.by = "SubCellType",
#'       reduction = paste0(
#'         "Standardpca", nr, "2D"
#'       ),
#'       xlab = "", ylab = "",
#'       title = paste0("pca_", nr),
#'       legend.position = "none",
#'       theme_use = "theme_blank"
#'     )
#'   }
#' )
#' patchwork::wrap_plots(plist2)
#'
#' data(visium_human_pancreas_sub)
#' spatial <- RunStandardWorkflow(
#'   visium_human_pancreas_sub,
#'   workflow = "spatial",
#'   assay = "Spatial",
#'   do_spatial_cluster = FALSE,
#'   spatial_cluster_method = "BayesSpace",
#'   do_deconvolution = FALSE,
#'   deconvolution_method = "RCTD",
#'   linear_reduction_dims = 10,
#'   linear_reduction_dims_use = 1:5,
#'   nonlinear_reduction_dims = 2,
#'   spatial_variable_features_params = list(nfeatures = 50)
#' )
#' SpatialSpotPlot(spatial, group.by = "SpotQC")
#' SpatialSpotPlot(
#'   spatial,
#'   features = spatial@tools[["SpatialVariableFeatures"]]$summary$top_features[1:2]
#' )
#'
#' spatial_bayes <- RunStandardWorkflow(
#'   visium_human_pancreas_sub,
#'   workflow = "spatial",
#'   assay = "Spatial",
#'   do_spatial_cluster = TRUE,
#'   spatial_cluster_method = "BayesSpace",
#'   spatial_q = 3,
#'   do_deconvolution = FALSE,
#'   deconvolution_method = "RCTD",
#'   bayesspace_params = list(
#'     n.PCs = 5,
#'     n.HVGs = 200,
#'     store_sce = FALSE,
#'     spatial_cluster_params = list(
#'       nrep = 200,
#'       burn.in = 50,
#'       thin = 10,
#'       save.chain = FALSE
#'     )
#'   )
#' )
#' SpatialSpotPlot(spatial_bayes, group.by = "BayesSpace_cluster")
RunStandardWorkflow <- function(
  object,
  prefix = "Standard",
  workflow = c("single_cell", "spatial"),
  assay = NULL,
  image = NULL,
  coord.cols = c("x", "y"),
  do_spot_qc = TRUE,
  spot_qc_params = list(),
  do_spatial_variable_features = TRUE,
  spatial_variable_features_params = list(),
  do_spatial_cluster = FALSE,
  spatial_cluster_method = "BayesSpace",
  spatial_q = NULL,
  bayesspace_params = list(),
  reference = NULL,
  reference_label = NULL,
  reference_assay = NULL,
  do_deconvolution = !is.null(reference),
  deconvolution_method = "RCTD",
  deconvolution_params = list(),
  do_normalization = NULL,
  normalization_method = "LogNormalize",
  do_HVF_finding = TRUE,
  HVF_method = "vst",
  nHVF = 2000,
  HVF = NULL,
  do_scaling = TRUE,
  vars_to_regress = NULL,
  regression_model = "linear",
  linear_reduction = "pca",
  linear_reduction_dims = 50,
  linear_reduction_dims_use = NULL,
  linear_reduction_params = list(),
  force_linear_reduction = FALSE,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = 2,
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  cores = 1L,
  verbose = TRUE,
  seed = 11,
  spatial_cluster_params = list(),
  do_spatial_qc = FALSE,
  spatial_qc_params = list(),
  spanorm_params = list(),
  spatial_data_type = "auto",
  srt = NULL,
  qc_params = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  do_scaling_missing <- missing(do_scaling)
  workflow <- match.arg(workflow)
  if (identical(workflow, "spatial")) {
    if (!is.null(qc_params)) {
      log_message(
        "{.arg qc_params} is only for uncorrected single-cell RNA, not spatial data.",
        message_type = "error"
      )
    }
    return(run_standard_spatial_workflow(
      srt = srt,
      prefix = prefix,
      assay = assay,
      image = image,
      coord.cols = coord.cols,
      do_spot_qc = do_spot_qc,
      spot_qc_params = spot_qc_params,
      do_spatial_variable_features = do_spatial_variable_features,
      spatial_variable_features_params = spatial_variable_features_params,
      do_spatial_cluster = do_spatial_cluster,
      spatial_cluster_method = spatial_cluster_method,
      spatial_q = spatial_q,
      bayesspace_params = bayesspace_params,
      spatial_cluster_params = spatial_cluster_params,
      do_spatial_qc = do_spatial_qc,
      spatial_qc_params = spatial_qc_params,
      spanorm_params = spanorm_params,
      spatial_data_type = spatial_data_type,
      reference = reference,
      reference_label = reference_label,
      reference_assay = reference_assay,
      do_deconvolution = do_deconvolution,
      deconvolution_method = deconvolution_method,
      deconvolution_params = deconvolution_params,
      do_normalization = do_normalization,
      normalization_method = normalization_method,
      do_HVF_finding = do_HVF_finding,
      HVF_method = HVF_method,
      nHVF = nHVF,
      HVF = HVF,
      do_scaling = if (do_scaling_missing && disk_assay_has_disk(srt, assay)) {
        NULL
      } else {
        do_scaling
      },
      vars_to_regress = vars_to_regress,
      regression_model = regression_model,
      linear_reduction = linear_reduction,
      linear_reduction_dims = linear_reduction_dims,
      linear_reduction_dims_use = linear_reduction_dims_use,
      linear_reduction_params = linear_reduction_params,
      force_linear_reduction = force_linear_reduction,
      nonlinear_reduction = nonlinear_reduction,
      nonlinear_reduction_dims = nonlinear_reduction_dims,
      nonlinear_reduction_params = nonlinear_reduction_params,
      force_nonlinear_reduction = force_nonlinear_reduction,
      neighbor_metric = neighbor_metric,
      neighbor_k = neighbor_k,
      cluster_algorithm = cluster_algorithm,
      cluster_resolution = cluster_resolution,
      cores = cores,
      verbose = verbose,
      seed = seed,
      ...
    ))
  }

  log_message(
    "Start standard processing workflow...",
    text_color = "blue",
    verbose = verbose
  )

  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} is not a {.cls Seurat}",
      message_type = "error"
    )
  }

  if (!is.null(qc_params)) {
    if (
      !is.list(qc_params) ||
        (length(qc_params) &&
          (is.null(names(qc_params)) ||
            anyNA(names(qc_params)) ||
            any(!nzchar(names(qc_params))) ||
            anyDuplicated(names(qc_params))))
    ) {
      log_message(
        "{.arg qc_params} must be a named list.",
        message_type = "error"
      )
    }
    if (length(intersect(names(qc_params), c("object", "srt", "assay")))) {
      log_message(
        "Select the RNA assay with {.arg assay} in {.fun RunStandardWorkflow}.",
        message_type = "error"
      )
    }
    qc_record <- srt@tools[["cell_qc"]]
    assay <- assay %||%
      qc_record[["assay"]] %||%
      SeuratObject::DefaultAssay(srt)
    if (
      length(assay) != 1L ||
        !assay %in% SeuratObject::Assays(srt) ||
        is_peak_assay(srt, assay) ||
        length(SeuratObject::Images(srt))
    ) {
      log_message(
        "{.arg qc_params} is only supported for a single uncorrected RNA assay.",
        message_type = "error"
      )
    }
    qc_args <- utils::modifyList(
      list(
        qc_metrics = c("doublets", "decontX"),
        seed = seed,
        verbose = verbose
      ),
      qc_params,
      keep.null = TRUE
    )
    if (
      identical(qc_args[["qc_metrics"]], "doublets") &&
        !"return_filtered" %in% names(qc_params)
    ) {
      qc_args[["return_filtered"]] <- TRUE
    }
    if ("decontX" %in% qc_args[["qc_metrics"]]) {
      qc_args[["decontX_store_assay"]] <- TRUE
    }
    qc_key <- rlang::hash(qc_args[setdiff(names(qc_args), "verbose")])
    reuse_qc <- identical(qc_record[["assay"]], assay) &&
      identical(qc_record[["cells"]], colnames(srt))
    if (
      reuse_qc &&
        (!all(qc_args[["qc_metrics"]] %in% qc_record[["metrics"]]) ||
          (!is.null(qc_record[["workflow_key"]]) &&
            !identical(qc_record[["workflow_key"]], qc_key)))
    ) {
      log_message(
        "This RNA assay has already been processed with different QC settings. Start from the unfiltered input to change QC.",
        message_type = "error"
      )
    }
    current_cells <- colnames(srt)
    if (!reuse_qc) {
      srt <- do.call(RunCellQC, c(list(object = srt, assay = assay), qc_args))
      qc_record <- srt@tools[["cell_qc"]]
      if (!is.null(qc_record)) {
        srt@tools[["cell_qc"]][["workflow_key"]] <- qc_key
      }
    }
    if ("decontX" %in% qc_args[["qc_metrics"]]) {
      clean_assay <- qc_record[["decontX_assay"]]
      if (
        is.null(clean_assay) ||
          !clean_assay %in% SeuratObject::Assays(srt) ||
          !identical(colnames(srt[[clean_assay]]), colnames(srt))
      ) {
        log_message(
          "decontX corrected counts must cover every retained cell. Enable filtering or run {.fun RunCellQC} separately to retain uncorrected doublets.",
          message_type = "error"
        )
      }
      assay <- clean_assay
      SeuratObject::DefaultAssay(srt) <- assay
    }
    if (
      !identical(colnames(srt), current_cells) ||
        "decontX" %in% qc_args[["qc_metrics"]]
    ) {
      force_linear_reduction <- TRUE
    }
  }

  assays_to_run <- resolve_standard_assays(
    srt = srt,
    assay = assay
  )
  if (length(assays_to_run) > 1) {
    assay_default <- SeuratObject::DefaultAssay(srt)
    log_message(
      "Auto preprocess assays: {.val {assays_to_run}}",
      verbose = verbose
    )
    for (i in seq_along(assays_to_run)) {
      assay_i <- assays_to_run[[i]]
      prefix_i <- resolve_standard_prefix(
        srt = srt,
        assay = assay_i,
        prefix = prefix,
        multi_assay = TRUE,
        primary_assay = assays_to_run[[1]]
      )
      srt <- RunStandardWorkflow(
        object = srt,
        prefix = prefix_i,
        assay = assay_i,
        do_normalization = do_normalization,
        normalization_method = normalization_method,
        do_HVF_finding = do_HVF_finding,
        HVF_method = HVF_method,
        nHVF = nHVF,
        HVF = HVF,
        do_scaling = if (
          do_scaling_missing && disk_assay_has_disk(srt, assay_i)
        ) {
          NULL
        } else {
          do_scaling
        },
        vars_to_regress = vars_to_regress,
        regression_model = regression_model,
        linear_reduction = linear_reduction,
        linear_reduction_dims = linear_reduction_dims,
        linear_reduction_dims_use = linear_reduction_dims_use,
        linear_reduction_params = linear_reduction_params,
        force_linear_reduction = force_linear_reduction,
        nonlinear_reduction = nonlinear_reduction,
        nonlinear_reduction_dims = nonlinear_reduction_dims,
        nonlinear_reduction_params = nonlinear_reduction_params,
        force_nonlinear_reduction = force_nonlinear_reduction,
        neighbor_metric = neighbor_metric,
        neighbor_k = neighbor_k,
        cluster_algorithm = cluster_algorithm,
        cluster_resolution = cluster_resolution,
        verbose = verbose,
        cores = cores,
        seed = seed
      )
    }
    SeuratObject::DefaultAssay(srt) <- assay_default
    return(srt)
  }
  assay <- assays_to_run[[1]]
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (
    inherits(srt[[assay]], "Assay5") &&
      identical(normalization_method, "TFIDF") &&
      identical(srt[[assay]]@misc[["scop_modality"]], "RNA")
  ) {
    stop("TFIDF conflicts with the recorded RNA modality.", call. = FALSE)
  }
  count_atac <- is_peak_counts(srt, assay) ||
    (identical(normalization_method, "TFIDF") &&
      inherits(srt[[assay]], "Assay5"))
  is_atac_assay <- count_atac || inherits(srt[[assay]], "ChromatinAssay")

  if (is_atac_assay && identical(linear_reduction, "lsi")) {
    linear_reduction <- "svd"
  }
  if (
    count_atac &&
      is.null(do_normalization) &&
      has_peak_tfidf(srt[[assay]]) &&
      !any(c("method", "scale.factor") %in% names(linear_reduction_params))
  ) {
    do_normalization <- FALSE
  }
  atac_auto_dims <- is_atac_assay && is.null(linear_reduction_dims_use)
  if (is_atac_assay) {
    if (
      !is.null(linear_reduction_dims_use) &&
        (!is.numeric(linear_reduction_dims_use) ||
          !length(linear_reduction_dims_use) ||
          anyNA(linear_reduction_dims_use) ||
          any(!is.finite(linear_reduction_dims_use)) ||
          any(
            linear_reduction_dims_use < 1 | linear_reduction_dims_use %% 1 != 0
          ) ||
          anyDuplicated(linear_reduction_dims_use))
    ) {
      log_message(
        "ATAC linear_reduction_dims_use must contain unique positive integer dimensions.",
        message_type = "error"
      )
    }
    atac_args <- atac_defaults(
      prefix = prefix,
      do_normalization = do_normalization,
      normalization_method = normalization_method,
      do_HVF_finding = do_HVF_finding,
      nHVF = nHVF,
      do_scaling = do_scaling,
      linear_reduction = linear_reduction,
      linear_reduction_dims_use = linear_reduction_dims_use,
      neighbor_metric = neighbor_metric
    )
    prefix <- atac_args$prefix
    do_normalization <- atac_args$do_normalization
    normalization_method <- atac_args$normalization_method
    do_HVF_finding <- atac_args$do_HVF_finding
    nHVF <- atac_args$nHVF
    do_scaling <- atac_args$do_scaling
    linear_reduction <- atac_args$linear_reduction
    linear_reduction_dims_use <- atac_args$linear_reduction_dims_use
    neighbor_metric <- atac_args$neighbor_metric
  }

  linear_reductions <- c(
    "pca",
    "svd",
    "ica",
    "nmf",
    "mds",
    "glmpca"
  )
  if (
    any(
      !linear_reduction %in% c(linear_reductions, SeuratObject::Reductions(srt))
    )
  ) {
    log_message(
      "{.arg linear_reduction} must be one of: {.val {linear_reductions}}",
      message_type = "error"
    )
  }
  if (
    !is.null(linear_reduction_dims_use) &&
      !(count_atac && atac_auto_dims) &&
      max(linear_reduction_dims_use) > linear_reduction_dims
  ) {
    linear_reduction_dims <- max(linear_reduction_dims_use)
  }
  nonlinear_reductions <- c(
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
  if (any(!nonlinear_reduction %in% nonlinear_reductions)) {
    log_message(
      "{.arg nonlinear_reduction} must be one of: {.val {nonlinear_reductions}}",
      message_type = "error"
    )
  }
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  set.seed(seed)

  transient_tfidf <- FALSE
  if (count_atac) {
    if (
      !identical(normalization_method, "TFIDF") ||
        !identical(linear_reduction, "svd") ||
        !is.null(vars_to_regress)
    ) {
      stop(
        "Peak counts require TFIDF and svd without regression.",
        call. = FALSE
      )
    }
    SeuratObject::DefaultAssay(srt) <- assay
    if (sum(grepl("^counts([.]|$)", names(srt[[assay]]@layers))) > 1L) {
      srt <- disk_join_seurat_layers(srt, assay)
    }
    if (!isTRUE(do_normalization)) {
      if (
        !has_peak_tfidf(srt[[assay]]) ||
          any(c("method", "scale.factor") %in% names(linear_reduction_params))
      ) {
        stop(
          "Supply verified TFIDF data before disabling normalization.",
          call. = FALSE
        )
      }
    } else if (
      !any(c("method", "scale.factor") %in% names(linear_reduction_params))
    ) {
      transient_tfidf <- !"data" %in% names(srt[[assay]]@layers)
      srt <- NormalizeData(
        srt,
        assay = assay,
        normalization.method = "TFIDF",
        cores = cores,
        verbose = verbose
      )
    }
    if (is.null(HVF) && isTRUE(do_HVF_finding)) {
      srt <- FindVariableFeatures(
        srt,
        assay = assay,
        selection.method = "peaks",
        nfeatures = nHVF,
        verbose = verbose
      )
      HVF <- SeuratObject::VariableFeatures(srt[[assay]])
    } else {
      totals <- disk_row_sums(GetAssayData5(
        srt,
        assay = assay,
        layer = "counts"
      ))
      positive <- names(totals)[totals > 0]
      HVF <- HVF %||% SeuratObject::VariableFeatures(srt[[assay]])
      HVF <- if (length(HVF)) intersect(HVF, positive) else positive
    }
    if (!length(HVF)) {
      stop("No valid peaks available for LSI.", call. = FALSE)
    }
    type <- "Chromatin"
  } else {
    checked <- CheckDataList(
      srt_list = list(srt),
      batch = "",
      assay = assay,
      do_normalization = do_normalization,
      do_HVF_finding = do_HVF_finding,
      normalization_method = normalization_method,
      HVF_source = "separate",
      HVF_method = HVF_method,
      nHVF = nHVF,
      HVF = HVF,
      vars_to_regress = vars_to_regress,
      seed = seed,
      verbose = verbose
    )
    srt <- checked[["srt_list"]][[1]]
    HVF <- checked[["HVF"]]
    assay <- checked[["assay"]]
    type <- checked[["type"]]
    rm(checked)
  }

  if (
    !count_atac &&
      disk_assay_has_disk(srt, assay, "data") &&
      length(SeuratObject::Layers(srt[[assay]], search = "data")) > 1L
  ) {
    srt <- disk_join_seurat_layers(srt, assay)
  }

  if (normalization_method == "SCT" && type == "RNA") {
    assay <- "SCT"
    SeuratObject::DefaultAssay(srt) <- assay
  }

  if (normalization_method == "TFIDF") {
    log_message(
      "{.arg normalization_method} is {.pkg TFIDF}. Use {.pkg lsi} workflow",
      verbose = verbose
    )
    do_scaling <- FALSE
    linear_reduction <- "svd"
  }
  assay_obj <- srt[[assay]]
  scale_features <- character()
  has_scale_layer <- "scale.data" %in%
    SeuratObject::Layers(assay_obj, search = NA)
  if (is.null(do_scaling) && has_scale_layer) {
    scale_features <- rownames(GetAssayData5(assay_obj, layer = "scale.data"))
  }
  disk_streaming_pca <- !count_atac &&
    (is.null(do_scaling) || isTRUE(do_scaling_missing)) &&
    !has_scale_layer &&
    is.null(vars_to_regress) &&
    normalization_method != "SCT" &&
    all(linear_reduction %in% c("pca", "svd")) &&
    length(HVF) >= 2L &&
    length(HVF) <= 5000L &&
    inherits(assay_obj, "Assay5") &&
    methods::.hasSlot(assay_obj, "layers") &&
    length(SeuratObject::Layers(assay_obj, search = "data")) == 1L &&
    inherits(
      methods::slot(assay_obj, "layers")[[
        SeuratObject::Layers(assay_obj, search = "data")
      ]],
      "DiskMatrix"
    )
  if (
    !count_atac &&
      (do_scaling_missing || is.null(do_scaling)) &&
      !has_scale_layer &&
      length(HVF) > 5000L &&
      disk_assay_has_disk(srt, assay, "data") &&
      "pca" %in% linear_reduction
  ) {
    stop(
      "Select at most 5000 features for streaming PCA or explicitly request scaling in memory.",
      call. = FALSE
    )
  }
  if (isTRUE(disk_streaming_pca)) {
    log_message(
      "Skip {.fn ScaleData}; stream {.pkg pca} directly from {.cls DiskMatrix} {.val data} layer",
      verbose = verbose
    )
  } else if (
    isTRUE(do_scaling) || (is.null(do_scaling) && any(!HVF %in% scale_features))
  ) {
    if (normalization_method != "SCT") {
      log_message(
        "Perform {.fn ScaleData}",
        verbose = verbose
      )
      srt <- suppressWarnings(
        ScaleData(
          object = srt,
          assay = assay,
          features = HVF,
          vars.to.regress = vars_to_regress,
          model.use = regression_model,
          verbose = FALSE
        )
      )
    }
  }

  atac_dimensions <- list()
  for (lr in linear_reduction) {
    log_message(
      "Perform {.pkg {lr}} linear dimension reduction",
      verbose = verbose
    )
    if (
      count_atac ||
        (is_atac_assay &&
          identical(lr, "svd") &&
          isTRUE(do_normalization) &&
          all(names(linear_reduction_params) %in% names(formals(RunLSI))))
    ) {
      srt <- run_count_lsi(
        srt,
        assay,
        HVF,
        linear_reduction_dims,
        paste0(prefix, lr),
        paste0(prefix, "SVD_"),
        seed,
        cores,
        verbose,
        linear_reduction_params
      )
      if (transient_tfidf) {
        SeuratObject::LayerData(srt[[assay]], layer = "data") <- NULL
        srt@assays[[assay]]@misc[["scop_tfidf_scale"]] <- NULL
      }
      srt@misc[["Default_reduction"]] <- paste0(prefix, lr)
    } else if (
      identical(lr, "pca") &&
        isTRUE(force_linear_reduction) &&
        length(linear_reduction_params) == 0L
    ) {
      srt <- RunPCA(
        object = srt,
        assay = assay,
        features = HVF,
        npcs = linear_reduction_dims,
        reduction.name = paste0(prefix, lr),
        reduction.key = paste0(prefix, "PC_"),
        verbose = FALSE,
        seed.use = seed,
        cores = cores
      )
      srt@misc[["Default_reduction"]] <- paste0(prefix, lr)
    } else {
      srt <- RunDimsReduction(
        srt,
        prefix = prefix,
        features = HVF,
        assay = assay,
        linear_reduction = lr,
        linear_reduction_dims = linear_reduction_dims,
        linear_reduction_params = linear_reduction_params,
        force_linear_reduction = force_linear_reduction,
        verbose = verbose,
        seed = seed
      )
    }

    if (is.null(linear_reduction_dims_use)) {
      linear_reduction_dims_use_current <- RunDimsEstimate(
        object = srt,
        reduction = paste0(prefix, lr),
        reduction_method = lr,
        skip_first = normalization_method == "TFIDF",
        use_stored = TRUE,
        verbose = verbose,
        ...
      )
    } else {
      linear_reduction_dims_use_current <- linear_reduction_dims_use
    }

    if (is_atac_assay) {
      available <- seq_len(ncol(SeuratObject::Embeddings(srt[[paste0(
        prefix,
        lr
      )]])))
      if (atac_auto_dims) {
        linear_reduction_dims_use_current <- intersect(
          linear_reduction_dims_use_current,
          available
        )
      }
      if (
        !length(linear_reduction_dims_use_current) ||
          !all(linear_reduction_dims_use_current %in% available)
      ) {
        log_message(
          "Requested ATAC dimensions are unavailable in {.val {paste0(prefix, lr)}}; available dimensions are {.val {available}}. Select valid dimensions or compute a larger reduction.",
          message_type = "error"
        )
      }
      atac_dimensions[[lr]] <- as.integer(linear_reduction_dims_use_current)
    }

    srt <- tryCatch(
      {
        srt <- FindNeighbors(
          object = srt,
          reduction = paste0(prefix, lr),
          dims = linear_reduction_dims_use_current,
          annoy.metric = neighbor_metric,
          k.param = neighbor_k,
          graph.name = paste0(prefix, lr, "_", c("KNN", "SNN")),
          verbose = FALSE
        )

        log_message(
          "Perform {.fn Seurat::FindClusters} with {.arg cluster_algorithm = '{cluster_algorithm}'} and {.arg cluster_resolution = {cluster_resolution}}",
          verbose = verbose
        )
        find_clusters_method <- utils::getS3method(
          "FindClusters",
          "Seurat",
          envir = asNamespace("Seurat")
        )
        if (
          identical(tolower(cluster_algorithm), "leiden") &&
            "leiden_method" %in% names(formals(find_clusters_method))
        ) {
          srt <- FindClusters(
            object = srt,
            resolution = cluster_resolution,
            algorithm = cluster_algorithm_index,
            graph.name = paste0(prefix, lr, "_SNN"),
            verbose = FALSE,
            leiden_method = "igraph"
          )
        } else {
          srt <- FindClusters(
            object = srt,
            resolution = cluster_resolution,
            algorithm = cluster_algorithm_index,
            graph.name = paste0(prefix, lr, "_SNN"),
            verbose = FALSE
          )
        }
        log_message("Reorder clusters...", verbose = verbose)
        srt <- srt_reorder(
          srt,
          features = HVF,
          reorder_by = "seurat_clusters",
          layer = if (count_atac) "counts" else "data",
          verbose = verbose
        )
        srt[["seurat_clusters"]] <- NULL
        srt[[paste0(prefix, lr, "clusters")]] <- Idents(srt)
        srt
      },
      error = function(error) {
        if (is_atac_assay) {
          stop(error)
        }
        err_msg <- conditionMessage(error)
        err_msg <- gsub("{", "{{", err_msg, fixed = TRUE)
        err_msg <- gsub("}", "}}", err_msg, fixed = TRUE)
        log_message(err_msg, message_type = "warning", verbose = verbose)
        log_message(
          "Error when performing {.fn Seurat::FindClusters}. Skip it",
          message_type = "warning",
          verbose = verbose
        )
        srt
      }
    )

    srt <- tryCatch(
      {
        for (nr in nonlinear_reduction) {
          log_message(
            "Perform {.pkg {nr}} nonlinear dimension reduction",
            verbose = verbose
          )
          for (n in nonlinear_reduction_dims) {
            if (
              identical(nr, "umap") &&
                isTRUE(force_nonlinear_reduction) &&
                !is.null(linear_reduction_dims_use_current) &&
                identical(as.integer(n), 2L)
            ) {
              params <- c(
                list(
                  object = srt,
                  reduction = paste0(prefix, lr),
                  dims = linear_reduction_dims_use_current,
                  n.components = n,
                  reduction.name = paste0(prefix, lr, "UMAP", n, "D"),
                  reduction.key = paste0(prefix, lr, "UMAP", n, "D_"),
                  verbose = FALSE,
                  seed.use = seed
                ),
                nonlinear_reduction_params
              )
              if (is.null(params[["cores"]])) {
                params[["cores"]] <- cores
              }
              srt <- do.call(RunUMAP, params)
              srt@misc[["Default_reduction"]] <- paste0(prefix, lr, "UMAP")
            } else {
              srt <- RunDimsReduction(
                srt,
                prefix = paste0(prefix, lr),
                reduction_use = paste0(prefix, lr),
                reduction_dims = linear_reduction_dims_use_current,
                graph_use = paste0(prefix, lr, "_SNN"),
                nonlinear_reduction = nr,
                nonlinear_reduction_dims = n,
                nonlinear_reduction_params = nonlinear_reduction_params,
                force_nonlinear_reduction = force_nonlinear_reduction,
                verbose = verbose,
                seed = seed
              )
            }
          }
        }
        srt
      },
      error = function(error) {
        if (is_atac_assay) {
          stop(error)
        }
        err_msg <- conditionMessage(error)
        err_msg <- gsub("{", "{{", err_msg, fixed = TRUE)
        err_msg <- gsub("}", "}}", err_msg, fixed = TRUE)
        log_message(err_msg, message_type = "warning", verbose = verbose)
        log_message(
          "Error when performing {.pkg {nr}} nonlinear dimension reduction. Skip it",
          message_type = "warning",
          verbose = verbose
        )
        srt
      }
    )
  }

  if (is_atac_assay) {
    for (lr in linear_reduction) {
      reduction <- paste0(prefix, lr)
      embeddings <- SeuratObject::Embeddings(srt[[reduction]])
      depth <- disk_col_sums(GetAssayData5(
        srt,
        assay = assay,
        layer = "counts"
      ))[rownames(embeddings)]
      correlations <- vapply(
        seq_len(ncol(embeddings)),
        function(i) {
          if (stats::sd(depth) == 0 || stats::sd(embeddings[, i]) == 0) {
            return(NA_real_)
          }
          stats::cor(embeddings[, i], depth)
        },
        numeric(1)
      )
      SeuratObject::Misc(srt[[reduction]], "scop_atac_representation") <- list(
        assay = assay,
        cells = rownames(embeddings),
        features = rownames(SeuratObject::Loadings(srt[[reduction]])),
        dimensions = atac_dimensions[[lr]],
        depth_correlation = stats::setNames(correlations, colnames(embeddings)),
        depth = depth,
        correlation_method = "Pearson, raw count library totals",
        seed = seed
      )
    }
  }
  cluster_name <- paste0(prefix, linear_reduction[1], "clusters")
  if (cluster_name %in% colnames(srt@meta.data)) {
    srt[[paste0(prefix, "clusters")]] <- srt[[cluster_name]]
  }
  for (nr in nonlinear_reduction) {
    for (n in nonlinear_reduction_dims) {
      reductions_name <- paste0(
        prefix,
        linear_reduction[1],
        toupper(nr),
        n,
        "D"
      )
      if (reductions_name %in% names(srt@reductions)) {
        reduc <- srt@reductions[[reductions_name]]
        alias <- paste0(prefix, toupper(nr), n, "D")
        SeuratObject::Key(reduc) <- paste0(gsub("[^[:alnum:]]", "", alias), "_")
        srt@reductions[[alias]] <- reduc
      }
    }
    srt@misc[["Default_reduction"]] <- paste0(prefix, toupper(nr))
  }

  SeuratObject::DefaultAssay(srt) <- assay
  SeuratObject::VariableFeatures(srt) <- srt@misc[["Standard_HVF"]] <- HVF

  if (is_atac_assay) {
    srt <- standardize_atac(
      srt = srt,
      prefix = prefix
    )
  }

  log_message(
    "Standard processing workflow completed",
    message_type = "success",
    text_color = "green",
    verbose = verbose
  )

  return(srt)
}

run_standard_spatial_workflow <- function(
  srt,
  prefix = "Standard",
  assay = NULL,
  image = NULL,
  coord.cols = c("x", "y"),
  do_spot_qc = TRUE,
  spot_qc_params = list(),
  do_spatial_variable_features = TRUE,
  spatial_variable_features_params = list(),
  do_spatial_cluster = FALSE,
  spatial_cluster_method = "BayesSpace",
  spatial_q = NULL,
  bayesspace_params = list(),
  reference = NULL,
  reference_label = NULL,
  reference_assay = NULL,
  do_deconvolution = !is.null(reference),
  deconvolution_method = "RCTD",
  deconvolution_params = list(),
  do_normalization = NULL,
  normalization_method = "LogNormalize",
  do_HVF_finding = TRUE,
  HVF_method = "vst",
  nHVF = 2000,
  HVF = NULL,
  do_scaling = TRUE,
  vars_to_regress = NULL,
  regression_model = "linear",
  linear_reduction = "pca",
  linear_reduction_dims = 50,
  linear_reduction_dims_use = NULL,
  linear_reduction_params = list(),
  force_linear_reduction = FALSE,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = 2,
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  cores = 1L,
  verbose = TRUE,
  seed = 11,
  spatial_cluster_params = list(),
  do_spatial_qc = FALSE,
  spatial_qc_params = list(),
  spanorm_params = list(),
  spatial_data_type = "auto",
  ...
) {
  log_message(
    "Start standard spatial workflow...",
    text_color = "blue",
    verbose = verbose
  )

  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} is not a {.cls Seurat}",
      message_type = "error"
    )
  }
  if (is.null(assay)) {
    assay <- spatial_input_info(
      srt,
      image = image,
      coord.cols = coord.cols
    )$assay
  }
  if (length(assay) != 1L || is.na(assay)) {
    log_message(
      "{.arg assay} must resolve to one assay for {.arg workflow = 'spatial'}",
      message_type = "error"
    )
  }
  if (!assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "{.arg assay} {.val {assay}} is not present in {.cls Seurat}",
      message_type = "error"
    )
  }
  prefix <- standard_spatial_normalize_prefix(prefix)
  is_atac_assay <- inherits(srt[[assay]], "ChromatinAssay")
  if (is_atac_assay) {
    atac_args <- atac_defaults(
      prefix = prefix,
      do_normalization = do_normalization,
      normalization_method = normalization_method,
      do_HVF_finding = do_HVF_finding,
      nHVF = nHVF,
      do_scaling = do_scaling,
      linear_reduction = linear_reduction,
      linear_reduction_dims_use = linear_reduction_dims_use,
      neighbor_metric = neighbor_metric
    )
    prefix <- atac_args$prefix
    do_normalization <- atac_args$do_normalization
    normalization_method <- atac_args$normalization_method
    do_HVF_finding <- atac_args$do_HVF_finding
    nHVF <- atac_args$nHVF
    do_scaling <- atac_args$do_scaling
    linear_reduction <- atac_args$linear_reduction
    linear_reduction_dims_use <- atac_args$linear_reduction_dims_use
    neighbor_metric <- atac_args$neighbor_metric
  }
  cores <- validate_scalar_integer(cores, "cores")
  validate_scalar_flag(do_spot_qc, "do_spot_qc")
  validate_scalar_flag(do_spatial_qc, "do_spatial_qc")
  validate_scalar_flag(
    do_spatial_variable_features,
    "do_spatial_variable_features"
  )
  validate_scalar_flag(do_spatial_cluster, "do_spatial_cluster")
  if (!is.null(do_deconvolution)) {
    validate_scalar_flag(do_deconvolution, "do_deconvolution")
  }

  spatial_cluster_method_label <- if (
    is.character(spatial_cluster_method) &&
      length(spatial_cluster_method) == 1L &&
      !is.na(spatial_cluster_method) &&
      nzchar(spatial_cluster_method)
  ) {
    spatial_cluster_method
  } else {
    "BayesSpace"
  }
  deconvolution_method_label <- if (
    is.character(deconvolution_method) &&
      length(deconvolution_method) == 1L &&
      !is.na(deconvolution_method) &&
      nzchar(deconvolution_method)
  ) {
    deconvolution_method
  } else {
    "RCTD"
  }
  deconvolution_requested <- isTRUE(do_deconvolution) ||
    is.null(do_deconvolution)
  stages <- data.frame(
    stage = c(
      "quality_control",
      "spatial_variable_features",
      "spatial_clustering",
      "deconvolution"
    ),
    requested = c(
      isTRUE(do_spot_qc),
      isTRUE(do_spatial_variable_features),
      isTRUE(do_spatial_cluster),
      deconvolution_requested
    ),
    status = ifelse(
      c(
        isTRUE(do_spot_qc),
        isTRUE(do_spatial_variable_features),
        isTRUE(do_spatial_cluster),
        deconvolution_requested
      ),
      "requested",
      "skipped"
    ),
    requested_method = c(
      "RunSpotQC",
      "RunSpatialVariableFeatures",
      spatial_cluster_method_label,
      deconvolution_method_label
    ),
    actual_method = NA_character_,
    result_tool_key = NA_character_,
    result_metadata_key = NA_character_,
    result_stored = FALSE,
    result_location = NA_character_,
    variable_features_before = NA_integer_,
    variable_features_after = NA_integer_,
    set_variable_features = NA,
    reason = ifelse(
      c(
        isTRUE(do_spot_qc),
        isTRUE(do_spatial_variable_features),
        isTRUE(do_spatial_cluster),
        deconvolution_requested
      ),
      NA_character_,
      "not requested"
    ),
    stringsAsFactors = FALSE
  )
  for (stage_name in c(
    if (do_spatial_qc) "spatial_quality_control",
    if (identical(normalization_method, "SpaNorm")) "spatial_normalization"
  )) {
    row <- stages[1L, , drop = FALSE]
    row$stage <- stage_name
    row$requested <- TRUE
    row$status <- "requested"
    row$reason <- NA_character_
    row$requested_method <- if (stage_name == "spatial_quality_control") {
      "RunSpotSweeper"
    } else {
      "RunSpaNorm"
    }
    stages <- rbind(stages, row)
  }
  update_stage <- function(
    stage,
    status = NULL,
    actual_method = NULL,
    result_tool_key = NULL,
    result_metadata_key = NULL,
    result_stored = NULL,
    result_location = NULL,
    variable_features_before = NULL,
    variable_features_after = NULL,
    set_variable_features = NULL,
    reason = NULL
  ) {
    updates <- as.list(environment())
    updates$stage <- NULL
    updates <- Filter(Negate(is.null), updates)
    if ("result_stored" %in% names(updates)) {
      updates$result_stored <- isTRUE(updates$result_stored)
    }
    i <- match(stage, stages$stage)
    for (field in names(updates)) {
      stages[[field]][[i]] <<- updates[[field]]
    }
    invisible(NULL)
  }
  fail_stage <- function(stage, actual_method, error) {
    i <- match(stage, stages$stage)
    if (!identical(stages$status[[i]], "failed")) {
      update_stage(
        stage = stage,
        status = "failed",
        actual_method = actual_method,
        result_tool_key = NA_character_,
        result_metadata_key = NA_character_,
        result_stored = FALSE,
        result_location = NA_character_,
        reason = conditionMessage(error)
      )
    }
    attr(error, "standard_spatial_stages") <- stages
    stop(error)
  }
  run_stage_setup <- function(stage, expr, actual_method) {
    tryCatch(
      force(expr),
      error = function(e) fail_stage(stage, actual_method, e)
    )
  }
  run_stage <- function(stage, expr, actual_method, result_probe) {
    tryCatch(
      {
        value <- force(expr)
        probe <- result_probe(value)
        if (!is.list(probe)) {
          log_message(
            "Spatial stage result probe must return a list",
            message_type = "error"
          )
        }
        update_stage(
          stage = stage,
          status = if (isTRUE(probe$result_complete)) "completed" else "failed",
          actual_method = actual_method,
          result_tool_key = probe$result_tool_key %||% NA_character_,
          result_metadata_key = probe$result_metadata_key %||% NA_character_,
          result_stored = isTRUE(probe$result_stored),
          result_location = probe$result_location %||% NA_character_,
          reason = if (isTRUE(probe$result_complete)) {
            NA_character_
          } else {
            probe$reason %||% "expected result is missing"
          }
        )
        if (!isTRUE(probe$result_complete)) {
          log_message(
            paste0(
              "Spatial stage {.val {stage}} completed without ",
              "the expected result"
            ),
            message_type = "error"
          )
        }
        value
      },
      error = function(e) fail_stage(stage, actual_method, e)
    )
  }

  spatial_cluster_method <- if (do_spatial_cluster) {
    run_stage_setup(
      stage = "spatial_clustering",
      actual_method = "RunBayesSpace",
      expr = match.arg(
        spatial_cluster_method,
        c("BayesSpace", "BANKSY", "SmoothClust")
      )
    )
  } else {
    "BayesSpace"
  }
  cluster_producer <- paste0("Run", spatial_cluster_method)
  if (do_spatial_cluster) {
    run_stage_setup(
      "spatial_clustering",
      {
        validate_named_list(spatial_cluster_params, "spatial_cluster_params")
        validate_named_list(bayesspace_params, "bayesspace_params")
        if (
          length(bayesspace_params) &&
            (spatial_cluster_method != "BayesSpace" ||
              length(spatial_cluster_params))
        ) {
          log_message(
            "Use bayesspace_params only for BayesSpace and do not combine it with spatial_cluster_params",
            message_type = "error"
          )
        }
        if (spatial_cluster_method == "BANKSY" && !is.null(spatial_q)) {
          log_message(
            "BANKSY uses spatial_cluster_params$resolution; spatial_q is not supported",
            message_type = "error"
          )
        }
        standard_spatial_fixed_args(
          if (length(spatial_cluster_params)) {
            spatial_cluster_params
          } else {
            bayesspace_params
          },
          c("srt", "object", "image", "coord.cols")
        )
      },
      cluster_producer
    )
    if (length(spatial_cluster_params)) {
      bayesspace_params <- spatial_cluster_params
    }
  }
  spatial_clustering_row <- match("spatial_clustering", stages$stage)
  stages$requested_method[[spatial_clustering_row]] <- spatial_cluster_method

  deconvolution_method <- if (deconvolution_requested) {
    run_stage_setup(
      stage = "deconvolution",
      actual_method = "deconvolution_method validation",
      expr = match.arg(
        deconvolution_method,
        c("RCTD", "SPOTlight", "Cell2location")
      )
    )
  } else {
    "RCTD"
  }
  deconvolution_row <- match("deconvolution", stages$stage)
  stages$requested_method[[deconvolution_row]] <- deconvolution_method
  deconv_default_name <- deconvolution_method
  deconv_producer <- paste0("Run", deconvolution_method)
  deconv_fun <- switch(
    deconvolution_method,
    RCTD = RunRCTD,
    SPOTlight = RunSPOTlight,
    Cell2location = RunCell2location
  )

  input_info <- spatial_input_info(
    srt,
    assay = assay,
    image = image,
    coord.cols = if (
      identical(coord.cols, c("x", "y")) &&
        !all(coord.cols %in% names(srt[[]]))
    ) {
      NULL
    } else {
      coord.cols
    },
    data_type = spatial_data_type
  )
  if (
    input_info$data_type == "cell" &&
      do_spatial_cluster &&
      spatial_cluster_method == "BayesSpace"
  ) {
    run_stage_setup(
      "spatial_clustering",
      log_message(
        "BayesSpace requires a spot/bin array; use BANKSY or SmoothClust for cells",
        message_type = "error"
      ),
      cluster_producer
    )
  }
  if (input_info$data_type == "cell" && isTRUE(do_deconvolution)) {
    run_stage_setup(
      "deconvolution",
      log_message(
        "Cell observations use annotation, not spot deconvolution in this workflow",
        message_type = "error"
      ),
      deconv_producer
    )
  }
  if (do_spatial_qc) {
    run_stage_setup(
      "spatial_quality_control",
      {
        validate_named_list(spatial_qc_params, "spatial_qc_params")
        standard_spatial_fixed_args(
          spatial_qc_params,
          c(
            "srt",
            "object",
            "assay",
            "image",
            "coord.cols",
            "return_filtered",
            "store_results"
          )
        )
        if (input_info$data_type == "cell") {
          log_message(
            "SpotSweeper is a spot/bin QC stage; use segmentation QC for cells",
            message_type = "error"
          )
        }
      },
      "RunSpotSweeper"
    )
  }
  use_spanorm <- identical(normalization_method, "SpaNorm")
  if (use_spanorm) {
    run_stage_setup(
      "spatial_normalization",
      {
        validate_named_list(spanorm_params, "spanorm_params")
        standard_spatial_fixed_args(
          spanorm_params,
          c(
            "srt",
            "object",
            "assay",
            "image",
            "coord.cols",
            "layer",
            "store_results"
          )
        )
        if (identical(do_normalization, FALSE)) {
          log_message(
            "SpaNorm requested with do_normalization = FALSE",
            message_type = "error"
          )
        }
        if (is_atac_assay) {
          log_message(
            "SpaNorm workflow requires RNA counts",
            message_type = "error"
          )
        }
        if (
          (spanorm_params$new_assay %||% "SpaNorm") %in%
            SeuratObject::Assays(srt)
        ) {
          log_message(
            "SpaNorm new_assay already exists; choose a new assay name",
            message_type = "error"
          )
        }
      },
      "RunSpaNorm"
    )
  }

  stage_params <- function(params, name, stage, producer, requested) {
    if (!isTRUE(requested)) {
      return(list())
    }
    run_stage_setup(
      stage,
      {
        validate_named_list(params, name)
        params
      },
      producer
    )
  }
  spot_qc_params <- stage_params(
    spot_qc_params,
    "spot_qc_params",
    "quality_control",
    "RunSpotQC",
    do_spot_qc
  )
  spatial_variable_features_params <- stage_params(
    spatial_variable_features_params,
    "spatial_variable_features_params",
    "spatial_variable_features",
    "RunSpatialVariableFeatures",
    do_spatial_variable_features
  )
  if (!do_spatial_cluster) {
    bayesspace_params <- list()
  }
  deconvolution_params <- stage_params(
    deconvolution_params,
    "deconvolution_params",
    "deconvolution",
    deconv_producer,
    deconvolution_requested
  )
  if (is.null(do_deconvolution)) {
    do_deconvolution <- !is.null(reference) ||
      (identical(deconvolution_method, "Cell2location") &&
        !is.null(deconvolution_params[["reference_signatures"]]))
  }
  stages$requested[[deconvolution_row]] <- isTRUE(do_deconvolution)
  stages$status[[deconvolution_row]] <- if (isTRUE(do_deconvolution)) {
    "requested"
  } else {
    "skipped"
  }
  stages$reason[[deconvolution_row]] <- if (isTRUE(do_deconvolution)) {
    NA_character_
  } else {
    "not requested"
  }
  has_cell2location_signatures <- identical(
    deconvolution_method,
    "Cell2location"
  ) &&
    !is.null(deconvolution_params[["reference_signatures"]])
  deconv_will_run <- isTRUE(do_deconvolution) &&
    (!is.null(reference) || has_cell2location_signatures)
  planned_deconv_prefix <- deconvolution_params[["prefix"]] %||%
    deconv_default_name
  planned_deconv_tool_name <- deconvolution_params[["tool_name"]] %||%
    deconv_default_name
  planned_deconv_store_results <-
    deconvolution_params[["store_results"]] %||% TRUE
  planned_bayesspace_cluster_colname <-
    bayesspace_params[["cluster_colname"]] %||%
    paste0(spatial_cluster_method, "_cluster")
  planned_bayesspace_init_colname <- if (
    spatial_cluster_method != "BayesSpace"
  ) {
    NULL
  } else if ("init_colname" %in% names(bayesspace_params)) {
    bayesspace_params[["init_colname"]]
  } else {
    "BayesSpace_init"
  }
  cluster_col <- paste0(prefix, "clusters")
  preprocessing_cluster_cols <- standard_spatial_preprocessing_metadata_targets(
    prefix = prefix,
    linear_reduction = linear_reduction,
    normalization_method = normalization_method,
    is_atac_assay = is_atac_assay,
    cluster_resolution = cluster_resolution
  )
  spot_qc_args <- NULL
  spot_qc_metadata_targets <- character()
  if (isTRUE(do_spot_qc)) {
    spot_qc_args <- merge_call_args(
      list(
        object = srt,
        assay = assay,
        qc_metrics = c("outlier", "umi", "gene", "mito"),
        outlier_threshold = c(
          "log10_nCount:lower:3",
          "log10_nFeature:lower:3",
          "spot_featurecount_dist:lower:3"
        ),
        verbose = verbose
      ),
      spot_qc_params
    )
    spot_qc_args$assay <- spot_qc_args$assay %||%
      SeuratObject::DefaultAssay(srt)
    spot_qc_args$qc_metrics <- spot_qc_args$qc_metrics %||%
      c("outlier", "umi", "gene", "mito")
    spot_qc_args$outlier_threshold <- spot_qc_args$outlier_threshold %||%
      c(
        "log10_nCount:lower:3",
        "log10_nFeature:lower:3",
        "spot_featurecount_dist:lower:3"
      )
    spot_qc_metadata_targets <- standard_spatial_spot_qc_metadata_targets(
      srt = srt,
      assay = spot_qc_args$assay,
      qc_metrics = spot_qc_args$qc_metrics,
      outlier_threshold = spot_qc_args$outlier_threshold
    )
  }

  metadata_output_plan <- if (isTRUE(do_spot_qc)) {
    run_stage_setup(
      stage = "quality_control",
      actual_method = "RunSpotQC",
      expr = standard_spatial_validate_metadata_output_plan(
        preprocessing_cluster_cols = preprocessing_cluster_cols,
        do_spot_qc = TRUE,
        spot_qc_metadata_targets = spot_qc_metadata_targets
      )
    )
  } else {
    standard_spatial_validate_metadata_output_plan(
      preprocessing_cluster_cols = preprocessing_cluster_cols,
      do_spot_qc = FALSE,
      spot_qc_metadata_targets = spot_qc_metadata_targets
    )
  }
  if (isTRUE(do_spatial_cluster)) {
    metadata_output_plan <- run_stage_setup(
      stage = "spatial_clustering",
      actual_method = cluster_producer,
      expr = standard_spatial_add_clustering_output_plan(
        metadata_targets = metadata_output_plan$targets,
        metadata_owners = metadata_output_plan$owners,
        cluster_colname = planned_bayesspace_cluster_colname,
        init_colname = planned_bayesspace_init_colname
      )
    )
  }
  deconv_plan <- NULL
  if (deconv_will_run) {
    deconv_plan <- run_stage_setup(
      stage = "deconvolution",
      actual_method = deconv_producer,
      expr = {
        validate_scalar_string(
          planned_deconv_prefix,
          "deconvolution_params$prefix"
        )
        validate_scalar_flag(
          planned_deconv_store_results,
          "deconvolution_params$store_results"
        )
        standard_spatial_validate_deconvolution_tool_name(
          planned_deconv_tool_name,
          check_reserved = planned_deconv_store_results
        )
        standard_spatial_validate_deconvolution_output_plan(
          metadata_targets = metadata_output_plan$targets,
          metadata_owners = metadata_output_plan$owners,
          prefix = planned_deconv_prefix,
          method = deconvolution_method
        )
        if (is.null(reference_label) && !has_cell2location_signatures) {
          log_message(
            "{.arg reference_label} must be provided when running deconvolution",
            message_type = "error"
          )
        }
        params <- if (identical(deconvolution_method, "RCTD")) {
          standard_spatial_prepare_rctd_params(
            deconvolution_params = deconvolution_params,
            verbose = verbose
          )
        } else {
          deconvolution_params
        }
        defaults <- list(
          object = srt,
          reference = reference,
          reference_label = reference_label,
          assay = assay,
          reference_assay = reference_assay,
          prefix = deconv_default_name,
          tool_name = deconv_default_name,
          store_results = TRUE,
          verbose = verbose
        )
        if (identical(deconvolution_method, "RCTD")) {
          defaults$image <- image
          defaults$coord.cols <- coord.cols
          defaults$coordinate_space <- "raw"
        }
        args <- merge_call_args(defaults, params)
        args$prefix <- planned_deconv_prefix
        args$tool_name <- planned_deconv_tool_name
        args$store_results <- planned_deconv_store_results
        list(
          args = args,
          prefix = planned_deconv_prefix,
          tool_name = planned_deconv_tool_name,
          store_results = planned_deconv_store_results
        )
      }
    )
  }

  if (isTRUE(do_spot_qc)) {
    spot_qc_args <- run_stage_setup(
      stage = "quality_control",
      actual_method = "RunSpotQC",
      expr = {
        standard_spatial_validate_spot_qc_effective_args(
          srt = srt,
          assay = spot_qc_args$assay,
          qc_metrics = spot_qc_args$qc_metrics,
          outlier_threshold = spot_qc_args$outlier_threshold
        )
        spot_qc_args
      }
    )
    spot_qc_args$object <- standard_spatial_clear_outputs(
      srt,
      metadata_keys = "SpotQC"
    )
    srt <- run_stage(
      stage = "quality_control",
      expr = do.call(RunSpotQC, spot_qc_args),
      actual_method = "RunSpotQC",
      result_probe = function(result) {
        standard_spatial_result_probe(
          srt = result,
          metadata_keys = "SpotQC",
          metadata_required = TRUE,
          metadata_expected = 'meta.data[["SpotQC"]]'
        )
      }
    )
  }

  if (do_spatial_qc) {
    qc_tool <- spatial_qc_params$tool_name %||% "SpotSweeper"
    qc_args <- merge_call_args(
      list(
        object = standard_spatial_clear_outputs(srt, tool_keys = qc_tool),
        assay = assay,
        image = image,
        coord.cols = coord.cols,
        return_filtered = FALSE,
        store_results = TRUE,
        cores = cores,
        verbose = verbose
      ),
      spatial_qc_params
    )
    srt <- run_stage(
      "spatial_quality_control",
      do.call(RunSpotSweeper, qc_args),
      "RunSpotSweeper",
      function(result) {
        probe <- standard_spatial_result_probe(
          result,
          tool_key = qc_tool,
          tool_required = TRUE
        )
        if (!identical(result@tools[[qc_tool]]$status, "completed")) {
          probe$result_complete <- FALSE
          probe$reason <- "SpotSweeper did not complete every requested QC operation"
        }
        probe
      }
    )
  }
  analysis_assay <- assay
  preprocessing_normalization <- normalization_method
  preprocessing_do_normalization <- do_normalization
  if (use_spanorm) {
    analysis_assay <- spanorm_params$new_assay %||% "SpaNorm"
    norm_tool <- spanorm_params$tool_name %||% "SpaNorm"
    norm_args <- merge_call_args(
      list(
        object = standard_spatial_clear_outputs(srt, tool_keys = norm_tool),
        assay = assay,
        layer = "counts",
        image = image,
        coord.cols = coord.cols,
        store_results = TRUE,
        verbose = verbose
      ),
      spanorm_params
    )
    srt <- run_stage(
      "spatial_normalization",
      do.call(RunSpaNorm, norm_args),
      "RunSpaNorm",
      function(result) {
        probe <- standard_spatial_result_probe(
          result,
          tool_key = norm_tool,
          tool_required = TRUE
        )
        probe$result_complete <- probe$result_complete &&
          analysis_assay %in% SeuratObject::Assays(result)
        probe
      }
    )
    normalized_assay <- srt[[analysis_assay]]
    original_counts <- GetAssayData5(
      srt,
      assay = assay,
      layer = "counts",
      features = rownames(normalized_assay),
      cells = colnames(normalized_assay)
    )
    if (
      !identical(rownames(original_counts), rownames(normalized_assay)) ||
        !identical(colnames(original_counts), colnames(normalized_assay))
    ) {
      run_stage_setup(
        "spatial_normalization",
        log_message(
          "SpaNorm output does not align with original counts",
          message_type = "error"
        ),
        "RunSpaNorm"
      )
    }
    normalized_assay <- SeuratObject::SetAssayData(
      normalized_assay,
      layer = "counts",
      new.data = original_counts
    )
    srt[[analysis_assay]] <- normalized_assay
    if (isTRUE(do_HVF_finding) && identical(HVF_method, "vst")) {
      HVF_method <- "mvp"
    }
    preprocessing_normalization <- "LogNormalize"
    preprocessing_do_normalization <- FALSE
  }

  srt <- RunStandardWorkflow(
    object = srt,
    prefix = prefix,
    workflow = "single_cell",
    assay = analysis_assay,
    do_normalization = preprocessing_do_normalization,
    normalization_method = preprocessing_normalization,
    do_HVF_finding = do_HVF_finding,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF = HVF,
    do_scaling = do_scaling,
    vars_to_regress = vars_to_regress,
    regression_model = regression_model,
    linear_reduction = linear_reduction,
    linear_reduction_dims = linear_reduction_dims,
    linear_reduction_dims_use = linear_reduction_dims_use,
    linear_reduction_params = linear_reduction_params,
    force_linear_reduction = force_linear_reduction,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_resolution = cluster_resolution,
    cores = cores,
    verbose = verbose,
    seed = seed,
    ...
  )

  if (isTRUE(do_spatial_variable_features)) {
    svf_setup <- run_stage_setup(
      stage = "spatial_variable_features",
      actual_method = "RunSpatialVariableFeatures",
      expr = {
        svf_args <- merge_call_args(
          list(
            object = srt,
            assay = analysis_assay,
            image = image,
            coord.cols = coord.cols,
            coordinate_space = "raw",
            set_variable_features = FALSE,
            store_results = TRUE,
            verbose = verbose,
            seed = seed
          ),
          spatial_variable_features_params
        )
        svf_assay <- svf_args$assay %||% SeuratObject::DefaultAssay(srt)
        validate_scalar_string(
          svf_assay,
          "spatial_variable_features_params$assay"
        )
        if (!svf_assay %in% SeuratObject::Assays(srt)) {
          log_message(
            "Effective spatial variable feature assay {.val {svf_assay}} is not present in {.cls Seurat}",
            message_type = "error"
          )
        }
        svf_args$assay <- svf_assay
        svf_args$set_variable_features <-
          svf_args$set_variable_features %||% TRUE
        svf_args$store_results <- svf_args$store_results %||% TRUE
        validate_scalar_flag(
          svf_args$set_variable_features,
          "spatial_variable_features_params$set_variable_features"
        )
        validate_scalar_flag(
          svf_args$store_results,
          "spatial_variable_features_params$store_results"
        )
        svf_store_results <- isTRUE(svf_args$store_results)
        svf_set_variable_features <- isTRUE(svf_args$set_variable_features)
        variable_features_before <- length(
          standard_spatial_variable_features(srt, assay = svf_assay)
        )
        if (is.null(svf_args$features)) {
          input_features <- standard_spatial_variable_features(
            srt,
            assay = svf_assay
          )
          if (length(input_features) > 0L) {
            svf_args$features <- input_features
          }
        }
        svf_input <- if (svf_set_variable_features) {
          standard_spatial_suspend_variable_features(srt, assay = svf_assay)
        } else {
          list(srt = srt, restore_metadata = NULL)
        }
        svf_args$object <- standard_spatial_clear_outputs(
          svf_input$srt,
          tool_keys = if (svf_store_results) {
            "SpatialVariableFeatures"
          } else {
            character()
          }
        )
        list(
          args = svf_args,
          assay = svf_assay,
          store_results = svf_store_results,
          set_variable_features = svf_set_variable_features,
          variable_features_before = variable_features_before,
          restore_metadata = svf_input$restore_metadata,
          selection_marker = svf_input$selection_marker %||% NULL
        )
      }
    )
    svf_args <- svf_setup$args
    svf_assay <- svf_setup$assay
    svf_store_results <- svf_setup$store_results
    svf_set_variable_features <- svf_setup$set_variable_features
    variable_features_before <- svf_setup$variable_features_before
    svf_restore_metadata <- svf_setup$restore_metadata
    svf_selection_marker <- svf_setup$selection_marker
    srt <- run_stage(
      stage = "spatial_variable_features",
      expr = do.call(RunSpatialVariableFeatures, svf_args),
      actual_method = "RunSpatialVariableFeatures",
      result_probe = function(result) {
        variable_features <- if (svf_set_variable_features) {
          standard_spatial_variable_features(result, assay = svf_assay)
        } else {
          character()
        }
        explicit_empty_selection <- svf_set_variable_features &&
          length(variable_features) == 0L &&
          spatial_has_explicit_empty_variable_features(
            result,
            assay = svf_assay,
            expected_token = svf_selection_marker$token %||% NULL
          )
        valid_empty_selection <- explicit_empty_selection &&
          (!svf_store_results ||
            standard_spatial_svf_has_valid_empty_selection(result))
        variable_features_stored <- length(variable_features) > 0L ||
          valid_empty_selection
        standard_spatial_result_probe(
          srt = result,
          tool_key = if (svf_store_results) {
            "SpatialVariableFeatures"
          } else {
            NULL
          },
          tool_required = svf_store_results,
          extra_locations = if (
            svf_set_variable_features && variable_features_stored
          ) {
            sprintf('VariableFeatures("%s")', svf_assay)
          } else {
            character()
          },
          extra_required = svf_set_variable_features &&
            !valid_empty_selection,
          extra_expected = sprintf('VariableFeatures("%s")', svf_assay)
        )
      }
    )
    if (svf_set_variable_features) {
      preserve_empty_selection <-
        length(standard_spatial_variable_features(srt, assay = svf_assay)) ==
          0L &&
        spatial_has_explicit_empty_variable_features(
          srt,
          assay = svf_assay,
          expected_token = svf_selection_marker$token %||% NULL
        ) &&
        (!svf_store_results ||
          standard_spatial_svf_has_valid_empty_selection(srt))
      srt <- standard_spatial_restore_variable_feature_info(
        srt,
        assay = svf_assay,
        metadata = svf_restore_metadata,
        preserve_empty_selection = preserve_empty_selection,
        selection_marker = svf_selection_marker
      )
    }
    update_stage(
      stage = "spatial_variable_features",
      variable_features_before = variable_features_before,
      variable_features_after = length(
        standard_spatial_variable_features(srt, assay = svf_assay)
      ),
      set_variable_features = svf_set_variable_features
    )
  }

  if (isTRUE(do_spatial_cluster) && spatial_cluster_method == "BayesSpace") {
    bayesspace_setup <- run_stage_setup(
      stage = "spatial_clustering",
      actual_method = "RunBayesSpace",
      expr = {
        if (!identical(spatial_cluster_method, "BayesSpace")) {
          log_message(
            "{.arg spatial_cluster_method} only supports {.val BayesSpace}",
            message_type = "error"
          )
        }
        spatial_q_use <- spatial_q
        if (is.null(spatial_q_use)) {
          if (!cluster_col %in% colnames(srt@meta.data)) {
            log_message(
              "Unable to infer {.arg spatial_q}; metadata column {.val {cluster_col}} was not found",
              message_type = "error"
            )
          }
          clusters <- as.character(srt[[cluster_col, drop = TRUE]])
          spatial_q_use <- length(unique(stats::na.omit(clusters)))
          if (spatial_q_use < 2L) {
            log_message(
              "Unable to infer {.arg spatial_q}; {.val {cluster_col}} contains fewer than 2 clusters",
              message_type = "error"
            )
          }
        }
        bayesspace_args <- list(
          object = srt,
          q = spatial_q_use,
          assay = assay,
          image = image,
          coord.cols = coord.cols,
          platform = if (input_info$data_type == "bin") {
            "VisiumHD"
          } else {
            "Visium"
          },
          verbose = verbose
        )
        linear_reduction_use <- if (
          identical(
            normalization_method,
            "TFIDF"
          )
        ) {
          "svd"
        } else {
          linear_reduction[[1L]]
        }
        reduction_use <- paste0(prefix, linear_reduction_use)
        if (
          reduction_use %in%
            SeuratObject::Reductions(srt) &&
            is.null(bayesspace_params[["use_reduction"]])
        ) {
          bayesspace_args[["use_reduction"]] <- reduction_use
          if (is.null(bayesspace_params[["dims"]])) {
            emb <- SeuratObject::Embeddings(srt, reduction = reduction_use)
            if (!is.null(linear_reduction_dims_use)) {
              dims_use <- linear_reduction_dims_use
            } else {
              dims_use <- seq_len(min(15L, ncol(emb)))
            }
            bayesspace_args[["dims"]] <- dims_use[dims_use <= ncol(emb)]
          }
        }
        bayesspace_args <- merge_call_args(
          bayesspace_args,
          bayesspace_params
        )
        bayesspace_args$cluster_colname <-
          planned_bayesspace_cluster_colname
        bayesspace_args["init_colname"] <- list(
          planned_bayesspace_init_colname
        )
        bayesspace_cluster_colname <- planned_bayesspace_cluster_colname
        bayesspace_init_colname <- planned_bayesspace_init_colname
        bayesspace_metadata_keys <- c(
          bayesspace_cluster_colname,
          if (!is.null(bayesspace_init_colname)) bayesspace_init_colname
        )
        bayesspace_args$object <- standard_spatial_clear_outputs(
          srt,
          tool_keys = "BayesSpace",
          metadata_keys = bayesspace_metadata_keys
        )
        list(
          args = bayesspace_args,
          cluster_colname = bayesspace_cluster_colname,
          metadata_keys = bayesspace_metadata_keys
        )
      }
    )
    bayesspace_args <- bayesspace_setup$args
    bayesspace_cluster_colname <- bayesspace_setup$cluster_colname
    bayesspace_metadata_keys <- bayesspace_setup$metadata_keys
    srt <- run_stage(
      stage = "spatial_clustering",
      expr = do.call(RunBayesSpace, bayesspace_args),
      actual_method = "RunBayesSpace",
      result_probe = function(result) {
        standard_spatial_result_probe(
          srt = result,
          tool_key = "BayesSpace",
          tool_required = TRUE,
          metadata_keys = bayesspace_metadata_keys,
          metadata_required = TRUE,
          metadata_complete = bayesspace_cluster_colname %in%
            colnames(result@meta.data),
          metadata_expected = sprintf(
            'meta.data[["%s"]]',
            bayesspace_cluster_colname
          )
        )
      }
    )
  }

  if (isTRUE(do_spatial_cluster) && spatial_cluster_method != "BayesSpace") {
    cluster_setup <- run_stage_setup(
      "spatial_clustering",
      {
        args <- merge_call_args(
          list(
            object = srt,
            assay = analysis_assay,
            image = image,
            coord.cols = coord.cols,
            coordinate_space = "raw",
            seed = seed,
            verbose = verbose
          ),
          bayesspace_params
        )
        if (spatial_cluster_method == "SmoothClust") {
          args$cores <- args$cores %||% cores
          args$n_clusters <- args$n_clusters %||% spatial_q
          if (is.null(args$n_clusters)) {
            if (!cluster_col %in% names(srt[[]])) {
              log_message(
                "Supply spatial_q or spatial_cluster_params$n_clusters",
                message_type = "error"
              )
            }
            args$n_clusters <- length(unique(stats::na.omit(srt[[]][[
              cluster_col
            ]])))
          }
        }
        args$cluster_colname <- planned_bayesspace_cluster_colname
        key <- args$tool_name %||% spatial_cluster_method
        args$object <- standard_spatial_clear_outputs(
          srt,
          tool_keys = key,
          metadata_keys = args$cluster_colname
        )
        list(args = args, tool = key, stored = args$store_results %||% TRUE)
      },
      cluster_producer
    )
    fun <- switch(
      spatial_cluster_method,
      BANKSY = RunBANKSY,
      SmoothClust = RunSmoothClust
    )
    srt <- run_stage(
      "spatial_clustering",
      do.call(fun, cluster_setup$args),
      cluster_producer,
      function(result) {
        labels <- result[[]][
          input_info$cells,
          planned_bayesspace_cluster_colname,
          drop = TRUE
        ]
        standard_spatial_result_probe(
          result,
          tool_key = cluster_setup$tool,
          tool_required = cluster_setup$stored,
          metadata_keys = planned_bayesspace_cluster_colname,
          metadata_required = TRUE,
          metadata_complete = length(labels) == length(input_info$cells) &&
            all(!is.na(labels) & nzchar(as.character(labels)))
        )
      }
    )
  }

  if (isTRUE(do_deconvolution)) {
    if (is.null(reference) && !has_cell2location_signatures) {
      update_stage(
        stage = "deconvolution",
        status = "skipped",
        reason = "reference and reference_signatures are unavailable"
      )
      log_message(
        "Skip deconvolution because {.arg reference} is {.val NULL}",
        message_type = "warning",
        verbose = verbose
      )
    } else {
      deconv_runtime <- run_stage_setup(
        stage = "deconvolution",
        actual_method = deconv_producer,
        expr = {
          deconv_args <- deconv_plan$args
          deconv_args$object <- standard_spatial_clear_outputs(
            srt,
            tool_keys = if (deconv_plan$store_results) {
              deconv_plan$tool_name
            } else {
              character()
            },
            metadata_keys = standard_spatial_deconv_metadata_keys(
              srt,
              prefix = deconv_plan$prefix,
              method = deconvolution_method
            )
          )
          list(args = deconv_args)
        }
      )
      deconv_args <- deconv_runtime$args
      deconv_prefix <- deconv_plan$prefix
      deconv_tool_name <- deconv_plan$tool_name
      deconv_store_results <- deconv_plan$store_results
      srt <- run_stage(
        stage = "deconvolution",
        actual_method = deconv_producer,
        expr = do.call(deconv_fun, deconv_args),
        result_probe = function(result) {
          metadata_keys <- standard_spatial_deconv_metadata_keys(
            result,
            prefix = deconv_prefix,
            method = deconvolution_method
          )
          standard_spatial_result_probe(
            srt = result,
            tool_key = if (deconv_store_results) {
              deconv_tool_name
            } else {
              NULL
            },
            tool_required = deconv_store_results,
            metadata_keys = metadata_keys,
            metadata_required = TRUE,
            metadata_complete = standard_spatial_deconv_metadata_complete(
              metadata_keys,
              prefix = deconv_prefix,
              method = deconvolution_method
            ),
            metadata_expected = if (
              identical(
                deconvolution_method,
                "Cell2location"
              )
            ) {
              sprintf(
                paste0(
                  'meta.data columns "%s_abundance_*", "%s_prop_*", ',
                  '"%s_dominant_type", and "%s_max_prop"'
                ),
                deconv_prefix,
                deconv_prefix,
                deconv_prefix,
                deconv_prefix
              )
            } else {
              sprintf(
                paste0(
                  'meta.data columns "%s_prop_*", ',
                  '"%s_dominant_type", and "%s_max_prop"'
                ),
                deconv_prefix,
                deconv_prefix,
                deconv_prefix
              )
            }
          )
        }
      )
    }
  }

  incomplete_requested <- stages$requested & stages$status != "completed"
  workflow_status <- if (any(stages$status == "failed")) {
    "failed"
  } else if (any(incomplete_requested)) {
    "partial"
  } else {
    "completed"
  }
  srt@tools[["run_standard_spatial_workflow"]] <- list(
    status = workflow_status,
    stages = stages,
    input = input_info,
    parameters = list(
      analysis_assay = analysis_assay,
      count_assay = assay,
      normalization_method = normalization_method,
      spatial_data_type = input_info$data_type,
      spatial_cluster_params = spatial_cluster_params,
      do_spatial_qc = do_spatial_qc,
      spatial_qc_params = spatial_qc_params,
      spanorm_params = spanorm_params,
      prefix = prefix,
      assay = assay,
      image = image,
      coord.cols = coord.cols,
      do_spot_qc = do_spot_qc,
      do_spatial_variable_features = do_spatial_variable_features,
      spatial_variable_features_params = spatial_variable_features_params,
      do_spatial_cluster = do_spatial_cluster,
      spatial_cluster_method = spatial_cluster_method,
      spatial_q = spatial_q,
      do_deconvolution = do_deconvolution,
      deconvolution_method = deconvolution_method,
      cores = cores
    ),
    cluster_col = if (cluster_col %in% colnames(srt@meta.data)) {
      cluster_col
    } else {
      NULL
    }
  )

  if (identical(workflow_status, "completed")) {
    log_message(
      "Standard spatial workflow completed",
      message_type = "success",
      text_color = "green",
      verbose = verbose
    )
  } else {
    log_message(
      "Standard spatial workflow finished with skipped requested stages",
      message_type = "warning",
      verbose = verbose
    )
  }
  srt
}

standard_spatial_variable_features <- function(srt, assay) {
  variable_features <- suppressWarnings(
    SeuratObject::VariableFeatures(srt, assay = assay)
  )
  variable_features <- as.character(variable_features)
  variable_features[
    !is.na(variable_features) & nzchar(variable_features)
  ]
}

standard_spatial_suspend_variable_features <- function(srt, assay) {
  assay_object <- srt[[assay]]
  if (!inherits(assay_object, "StdAssay")) {
    SeuratObject::VariableFeatures(assay_object) <- character()
    srt[[assay]] <- assay_object
    marker <- spatial_begin_svf_selection(srt, assay = assay)
    return(list(
      srt = marker$srt,
      restore_metadata = NULL,
      selection_marker = marker$state
    ))
  }

  feature_metadata <- assay_object[[]]
  clear_columns <- variable_feature_columns(feature_metadata)
  restore_columns <- setdiff(
    clear_columns,
    c("var.features", "var.features.rank")
  )
  restore_metadata <- feature_metadata[, restore_columns, drop = FALSE]
  for (column in clear_columns) {
    assay_object[[column]] <- NULL
  }
  srt[[assay]] <- assay_object
  list(
    srt = srt,
    restore_metadata = restore_metadata,
    selection_marker = NULL
  )
}

standard_spatial_restore_variable_feature_info <- function(
  srt,
  assay,
  metadata,
  preserve_empty_selection = FALSE,
  selection_marker = NULL
) {
  if (
    (is.null(metadata) || ncol(metadata) == 0L) &&
      !isTRUE(preserve_empty_selection) &&
      is.null(selection_marker)
  ) {
    return(srt)
  }
  assay_object <- srt[[assay]]
  if (!is.null(metadata) && ncol(metadata) > 0L) {
    for (column in colnames(metadata)) {
      values <- metadata[[column]]
      names(values) <- rownames(metadata)
      assay_object[[column]] <- values[rownames(assay_object)]
    }
  }
  srt[[assay]] <- assay_object
  if (isTRUE(preserve_empty_selection)) {
    srt <- spatial_set_active_variable_features(
      srt,
      assay = assay,
      features = character()
    )
  }
  srt <- spatial_restore_svf_selection_marker(
    srt,
    assay = assay,
    state = selection_marker
  )
  srt
}

standard_spatial_svf_has_valid_empty_selection <- function(srt) {
  tool <- srt@tools[["SpatialVariableFeatures"]]
  required_result_columns <- c(
    "feature",
    "rank",
    "method",
    "statistic",
    "score",
    "p_value",
    "q_value",
    "mean",
    "variance",
    "n_spots"
  )
  required_summary_fields <- c(
    "n_features",
    "top_features",
    "top_feature_summary"
  )
  if (
    !is.list(tool) ||
      !is.data.frame(tool$result) ||
      nrow(tool$result) == 0L ||
      !all(required_result_columns %in% colnames(tool$result)) ||
      !is.character(tool$result$feature) ||
      !is.null(dim(tool$result$feature)) ||
      length(tool$result$feature) != nrow(tool$result) ||
      anyNA(tool$result$feature) ||
      any(!nzchar(tool$result$feature)) ||
      anyDuplicated(tool$result$feature) > 0L ||
      !is.numeric(tool$result$score) ||
      !is.null(dim(tool$result$score)) ||
      length(tool$result$score) != nrow(tool$result) ||
      !is.list(tool$summary) ||
      !all(required_summary_fields %in% names(tool$summary)) ||
      !is.numeric(tool$summary$n_features) ||
      length(tool$summary$n_features) != 1L ||
      is.na(tool$summary$n_features) ||
      tool$summary$n_features != nrow(tool$result) ||
      !identical(tool$summary$top_features, character()) ||
      !is.data.frame(tool$summary$top_feature_summary) ||
      nrow(tool$summary$top_feature_summary) != 0L ||
      !all(
        c("feature", "rank", "score") %in%
          colnames(tool$summary$top_feature_summary)
      ) ||
      !is.character(tool$summary$top_feature_summary$feature) ||
      !is.integer(tool$summary$top_feature_summary$rank) ||
      !is.numeric(tool$summary$top_feature_summary$score) ||
      !is.list(tool$parameters) ||
      !isTRUE(tool$parameters$set_variable_features)
  ) {
    return(FALSE)
  }

  all(!is.finite(tool$result$score))
}

standard_spatial_validate_deconvolution_tool_name <- function(
  tool_name,
  check_reserved = TRUE
) {
  validate_scalar_string(tool_name, "deconvolution_params$tool_name")
  workflow_owned_keys <- c(
    "run_standard_spatial_workflow",
    "SpotQC",
    "SpatialVariableFeatures",
    "BayesSpace"
  )
  if (isTRUE(check_reserved) && tool_name %in% workflow_owned_keys) {
    log_message(
      paste0(
        "{.arg deconvolution_params$tool_name} {.val {tool_name}} is ",
        "reserved for output owned by the spatial workflow"
      ),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

standard_spatial_normalize_prefix <- function(prefix) {
  prefix <- prefix %||% ""
  if (
    !is.character(prefix) ||
      length(prefix) != 1L ||
      is.na(prefix)
  ) {
    log_message(
      "{.arg prefix} must be a single character string",
      message_type = "error"
    )
  }
  prefix
}

standard_spatial_preprocessing_metadata_targets <- function(
  prefix,
  linear_reduction,
  normalization_method,
  is_atac_assay = FALSE,
  cluster_resolution = 0.6
) {
  prefix <- standard_spatial_normalize_prefix(prefix)
  valid_linear_reduction <- is.character(linear_reduction) &&
    length(linear_reduction) > 0L &&
    !anyNA(linear_reduction) &&
    all(nzchar(linear_reduction))
  if (!isTRUE(valid_linear_reduction)) {
    log_message(
      "{.arg linear_reduction} must be a non-empty character vector",
      message_type = "error"
    )
  }
  validate_scalar_string(normalization_method, "normalization_method")
  validate_scalar_flag(is_atac_assay, "is_atac_assay")
  effective_linear_reduction <- if (
    identical(
      normalization_method,
      "TFIDF"
    )
  ) {
    "svd"
  } else {
    linear_reduction
  }
  resolution_cluster_cols <- unlist(
    lapply(
      effective_linear_reduction,
      function(reduction) {
        paste0(
          prefix,
          reduction,
          "_SNN_res.",
          cluster_resolution
        )
      }
    ),
    use.names = FALSE
  )
  unique(c(
    paste0(prefix, effective_linear_reduction, "clusters"),
    paste0(prefix, "clusters"),
    if (is_atac_assay) paste0(prefix, "lsiclusters"),
    resolution_cluster_cols,
    "ident"
  ))
}

standard_spatial_spot_qc_metadata_targets <- function(
  srt,
  assay,
  qc_metrics,
  outlier_threshold
) {
  qc_metrics_available <- c("outlier", "umi", "gene", "mito")
  valid_assay <- is.character(assay) &&
    length(assay) == 1L &&
    !is.na(assay) &&
    nzchar(assay) &&
    assay %in% SeuratObject::Assays(srt)
  valid_qc_metrics <- is.character(qc_metrics) &&
    !anyNA(qc_metrics) &&
    all(nzchar(qc_metrics)) &&
    all(qc_metrics %in% qc_metrics_available)
  targets <- c(
    "percent.mito",
    "spot_featurecount_dist",
    "SpotQC",
    "spot_umi_qc",
    "spot_gene_qc",
    "spot_mito_qc",
    "spot_outlier_qc"
  )
  if (isTRUE(valid_assay)) {
    targets <- c(
      paste0("nCount_", assay),
      paste0("nFeature_", assay),
      paste0("log10_nCount_", assay),
      paste0("log10_nFeature_", assay),
      targets
    )
  }
  valid_outlier_threshold <- is.character(outlier_threshold) &&
    length(outlier_threshold) > 0L &&
    !anyNA(outlier_threshold) &&
    all(nzchar(outlier_threshold))
  if (
    isTRUE(valid_qc_metrics) &&
      "outlier" %in% qc_metrics &&
      isTRUE(valid_outlier_threshold)
  ) {
    targets <- c(
      targets,
      make.names(paste0("spot_", unique(outlier_threshold)))
    )
  }
  targets
}

standard_spatial_validate_spot_qc_effective_args <- function(
  srt,
  assay,
  qc_metrics,
  outlier_threshold
) {
  validate_scalar_string(assay, "spot_qc_params$assay")
  if (!assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "Effective spot QC assay {.val {assay}} is not present in {.cls Seurat}",
      message_type = "error"
    )
  }
  qc_metrics_available <- c("outlier", "umi", "gene", "mito")
  valid_qc_metrics <- is.character(qc_metrics) &&
    !anyNA(qc_metrics) &&
    all(nzchar(qc_metrics)) &&
    all(qc_metrics %in% qc_metrics_available)
  if (!isTRUE(valid_qc_metrics)) {
    log_message(
      "{.arg spot_qc_params$qc_metrics} must contain only {.val {qc_metrics_available}}",
      message_type = "error"
    )
  }
  if ("outlier" %in% qc_metrics) {
    valid_outlier_threshold <- is.character(outlier_threshold) &&
      length(outlier_threshold) > 0L &&
      !anyNA(outlier_threshold) &&
      all(nzchar(outlier_threshold))
    if (!isTRUE(valid_outlier_threshold)) {
      log_message(
        paste0(
          "{.arg spot_qc_params$outlier_threshold} must be a non-empty ",
          "character vector of {.val metric:direction:nmads} rules"
        ),
        message_type = "error"
      )
    }
  }
  invisible(TRUE)
}

standard_spatial_validate_metadata_output_plan <- function(
  preprocessing_cluster_cols,
  do_spot_qc,
  spot_qc_metadata_targets
) {
  valid_preprocessing_targets <- is.character(preprocessing_cluster_cols) &&
    length(preprocessing_cluster_cols) > 0L &&
    !anyNA(preprocessing_cluster_cols) &&
    all(nzchar(preprocessing_cluster_cols))
  if (!isTRUE(valid_preprocessing_targets)) {
    log_message(
      "Planned preprocessing cluster outputs must be non-empty strings",
      message_type = "error"
    )
  }
  preprocessing_cluster_cols <- unique(preprocessing_cluster_cols)
  metadata_targets <- preprocessing_cluster_cols
  metadata_owners <- rep(
    "single_cell_preprocessing cluster_col",
    length(preprocessing_cluster_cols)
  )
  if (isTRUE(do_spot_qc)) {
    metadata_targets <- c(metadata_targets, spot_qc_metadata_targets)
    metadata_owners <- c(
      metadata_owners,
      rep("quality_control", length(spot_qc_metadata_targets))
    )
  }
  duplicated_targets <- unique(metadata_targets[
    duplicated(metadata_targets) |
      duplicated(metadata_targets, fromLast = TRUE)
  ])
  if (length(duplicated_targets) > 0L) {
    log_message(
      paste0(
        "Planned spatial workflow metadata outputs collide at {.val ",
        "{duplicated_targets}}; choose distinct output names"
      ),
      message_type = "error"
    )
  }

  list(targets = metadata_targets, owners = metadata_owners)
}

standard_spatial_add_clustering_output_plan <- function(
  metadata_targets,
  metadata_owners,
  cluster_colname,
  init_colname
) {
  validate_scalar_string(
    cluster_colname,
    "bayesspace_params$cluster_colname"
  )
  metadata_targets <- c(metadata_targets, as.character(cluster_colname))
  metadata_owners <- c(metadata_owners, "spatial_clustering cluster_colname")
  if (!is.null(init_colname)) {
    validate_scalar_string(
      init_colname,
      "bayesspace_params$init_colname"
    )
    metadata_targets <- c(metadata_targets, as.character(init_colname))
    metadata_owners <- c(metadata_owners, "spatial_clustering init_colname")
  }

  duplicated_targets <- unique(metadata_targets[
    duplicated(metadata_targets) |
      duplicated(metadata_targets, fromLast = TRUE)
  ])
  if (length(duplicated_targets) > 0L) {
    log_message(
      paste0(
        "Planned spatial workflow metadata outputs collide at {.val ",
        "{duplicated_targets}}; choose distinct output names"
      ),
      message_type = "error"
    )
  }

  list(targets = metadata_targets, owners = metadata_owners)
}

standard_spatial_validate_deconvolution_output_plan <- function(
  metadata_targets,
  metadata_owners,
  prefix,
  method
) {
  deconvolution_collisions <- metadata_targets[
    standard_spatial_is_deconv_metadata_key(
      metadata_targets,
      prefix = as.character(prefix),
      method = method
    )
  ]
  if (length(deconvolution_collisions) > 0L) {
    collision_owners <- metadata_owners[
      metadata_targets %in% deconvolution_collisions
    ]
    log_message(
      paste0(
        "Planned deconvolution metadata with prefix {.val ",
        "{prefix}} collides with {.val ",
        "{deconvolution_collisions}} from spatial workflow stage(s) ",
        "{.val {collision_owners}}; choose a distinct prefix or output name"
      ),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

standard_spatial_result_probe <- function(
  srt,
  tool_key = NULL,
  tool_required = FALSE,
  metadata_keys = character(),
  metadata_required = FALSE,
  metadata_complete = NULL,
  metadata_expected = NULL,
  extra_locations = character(),
  extra_required = FALSE,
  extra_expected = NULL
) {
  if (!inherits(srt, "Seurat")) {
    log_message(
      "Spatial stage result probe requires a {.cls Seurat} object",
      message_type = "error"
    )
  }

  tool_key <- if (
    is.character(tool_key) &&
      length(tool_key) == 1L &&
      !is.na(tool_key) &&
      nzchar(tool_key)
  ) {
    tool_key
  } else {
    NULL
  }
  tool_stored <- !is.null(tool_key) && !is.null(srt@tools[[tool_key]])

  metadata_keys <- unique(as.character(metadata_keys))
  metadata_keys <- metadata_keys[
    !is.na(metadata_keys) &
      nzchar(metadata_keys) &
      metadata_keys %in% colnames(srt@meta.data)
  ]
  metadata_stored <- length(metadata_keys) > 0L
  metadata_complete <- if (is.null(metadata_complete)) {
    metadata_stored
  } else {
    isTRUE(metadata_complete)
  }

  extra_locations <- unique(as.character(extra_locations))
  extra_locations <- extra_locations[
    !is.na(extra_locations) & nzchar(extra_locations)
  ]
  extra_stored <- length(extra_locations) > 0L

  locations <- character()
  if (tool_stored) {
    locations <- c(locations, sprintf('tools[["%s"]]', tool_key))
  }
  if (metadata_stored) {
    locations <- c(
      locations,
      paste0("meta.data: ", paste(metadata_keys, collapse = ", "))
    )
  }
  if (extra_stored) {
    locations <- c(locations, extra_locations)
  }

  missing <- character()
  if (isTRUE(tool_required) && !tool_stored) {
    tool_expected <- if (is.null(tool_key)) {
      "required tools output"
    } else {
      sprintf('tools[["%s"]]', tool_key)
    }
    missing <- c(
      missing,
      tool_expected
    )
  }
  if (isTRUE(metadata_required) && !metadata_complete) {
    missing <- c(
      missing,
      metadata_expected %||% "required metadata output"
    )
  }
  if (isTRUE(extra_required) && !extra_stored) {
    missing <- c(
      missing,
      extra_expected %||% "required additional output"
    )
  }

  list(
    result_stored = length(locations) > 0L,
    result_complete = length(missing) == 0L,
    result_location = if (length(locations) > 0L) {
      paste(locations, collapse = "; ")
    } else {
      NA_character_
    },
    result_tool_key = if (tool_stored) tool_key else NA_character_,
    result_metadata_key = if (metadata_stored) {
      paste(metadata_keys, collapse = "; ")
    } else {
      NA_character_
    },
    reason = if (length(missing) > 0L) {
      paste0("missing expected output: ", paste(missing, collapse = ", "))
    } else {
      NA_character_
    }
  )
}

standard_spatial_clear_outputs <- function(
  srt,
  tool_keys = character(),
  metadata_keys = character()
) {
  tool_keys <- unique(as.character(tool_keys))
  tool_keys <- tool_keys[!is.na(tool_keys) & nzchar(tool_keys)]
  for (tool_key in tool_keys) {
    srt@tools[[tool_key]] <- NULL
  }

  metadata_keys <- unique(as.character(metadata_keys))
  metadata_keys <- metadata_keys[
    !is.na(metadata_keys) &
      nzchar(metadata_keys) &
      metadata_keys %in% colnames(srt@meta.data)
  ]
  for (metadata_key in metadata_keys) {
    srt[[metadata_key]] <- NULL
  }
  srt
}

standard_spatial_deconv_metadata_keys <- function(srt, prefix, method) {
  metadata_keys <- colnames(srt@meta.data)
  metadata_keys[
    standard_spatial_is_deconv_metadata_key(metadata_keys, prefix, method)
  ]
}

standard_spatial_is_deconv_metadata_key <- function(
  metadata_keys,
  prefix,
  method
) {
  summary_key <- metadata_keys %in%
    paste0(
      prefix,
      c("_dominant_type", "_max_prop")
    )
  proportion_key <- startsWith(metadata_keys, paste0(prefix, "_prop_"))
  abundance_key <- if (identical(method, "Cell2location")) {
    startsWith(metadata_keys, paste0(prefix, "_abundance_"))
  } else {
    rep(FALSE, length(metadata_keys))
  }
  proportion_key | summary_key | abundance_key
}

standard_spatial_deconv_metadata_complete <- function(
  metadata_keys,
  prefix,
  method
) {
  core_complete <- any(
    startsWith(metadata_keys, paste0(prefix, "_prop_"))
  ) &&
    all(
      paste0(prefix, c("_dominant_type", "_max_prop")) %in% metadata_keys
    )
  if (identical(method, "Cell2location")) {
    return(
      core_complete &&
        any(startsWith(metadata_keys, paste0(prefix, "_abundance_")))
    )
  }
  core_complete
}

merge_call_args <- function(defaults, extra) {
  if (length(extra) == 0L) {
    return(defaults)
  }
  for (nm in names(extra)) {
    defaults[[nm]] <- extra[[nm]]
  }
  defaults
}

standard_spatial_prepare_rctd_params <- function(
  deconvolution_params,
  verbose = TRUE
) {
  min_cells <- deconvolution_params[["min_cells"]] %||% 25
  if (
    is.numeric(min_cells) &&
      length(min_cells) == 1L &&
      !is.na(min_cells) &&
      min_cells < 25
  ) {
    log_message(
      "{.pkg spacexr} RCTD requires at least 25 reference cells per cell type; set {.arg min_cells} from {.val {min_cells}} to {.val 25}",
      message_type = "warning",
      verbose = verbose
    )
    deconvolution_params[["min_cells"]] <- 25
  }
  deconvolution_params
}

resolve_standard_assays <- function(srt, assay = NULL) {
  assays_available <- SeuratObject::Assays(srt)
  if (is.null(assay)) {
    assay_default <- SeuratObject::DefaultAssay(srt)
    chrom_assays <- assays_available[vapply(
      assays_available,
      function(x) is_peak_assay(srt, x),
      logical(1)
    )]
    return(unique(c(assay_default, setdiff(chrom_assays, assay_default))))
  }
  assay <- unique(assay)
  if (any(!assay %in% assays_available)) {
    log_message(
      "{.arg assay} must be present in {.cls Seurat}: {.val {setdiff(assay, assays_available)}}",
      message_type = "error"
    )
  }
  assay
}

resolve_assay_prefix <- function(srt, assay) {
  if (is_peak_assay(srt, assay)) {
    if (identical(tolower(assay), "peaks")) {
      return("ATAC")
    }
    return(assay)
  }
  assay
}

resolve_standard_prefix <- function(
  srt,
  assay,
  prefix = "Standard",
  multi_assay = FALSE,
  primary_assay = NULL
) {
  if (!multi_assay) {
    return(prefix)
  }
  if (identical(prefix, "Standard")) {
    return(resolve_assay_prefix(srt = srt, assay = assay))
  }
  if (!is.null(primary_assay) && identical(assay, primary_assay)) {
    return(prefix)
  }
  resolve_assay_prefix(srt = srt, assay = assay)
}

atac_defaults <- function(
  prefix,
  do_normalization,
  normalization_method,
  do_HVF_finding,
  nHVF,
  do_scaling,
  linear_reduction,
  linear_reduction_dims_use,
  neighbor_metric
) {
  list(
    prefix = if (identical(prefix, "Standard")) "ATAC" else prefix,
    do_normalization = if (is.null(do_normalization)) {
      TRUE
    } else {
      do_normalization
    },
    normalization_method = if (
      identical(normalization_method, "LogNormalize")
    ) {
      "TFIDF"
    } else {
      normalization_method
    },
    do_HVF_finding = if (is.null(do_HVF_finding)) TRUE else do_HVF_finding,
    nHVF = if (identical(nHVF, 2000)) 20000 else nHVF,
    do_scaling = if (isTRUE(do_scaling)) FALSE else do_scaling,
    linear_reduction = if (identical(linear_reduction, "pca")) {
      "svd"
    } else {
      linear_reduction
    },
    linear_reduction_dims_use = if (is.null(linear_reduction_dims_use)) {
      2:30
    } else {
      linear_reduction_dims_use
    },
    neighbor_metric = if (identical(neighbor_metric, "euclidean")) {
      "cosine"
    } else {
      neighbor_metric
    }
  )
}

standardize_atac <- function(srt, prefix = "ATAC") {
  if (!inherits(srt, "Seurat")) {
    return(srt)
  }
  assay <- SeuratObject::DefaultAssay(srt)
  if (!is_peak_assay(srt, assay)) {
    return(srt)
  }

  prefix <- prefix %||% ""
  svd_name <- paste0(prefix, "svd")
  lsi_name <- paste0(prefix, "lsi")
  if (svd_name %in% names(srt@reductions)) {
    reduc <- srt@reductions[[svd_name]]
    SeuratObject::Key(reduc) <- paste0(lsi_name, "_")
    srt@reductions[[lsi_name]] <- reduc
  }

  svd_cluster <- paste0(prefix, "svdclusters")
  lsi_cluster <- paste0(prefix, "lsiclusters")
  if (svd_cluster %in% colnames(srt@meta.data)) {
    srt[[lsi_cluster]] <- srt[[svd_cluster]]
  } else {
    prefix_cluster <- paste0(prefix, "clusters")
    if (prefix_cluster %in% colnames(srt@meta.data)) {
      srt[[lsi_cluster]] <- srt[[prefix_cluster]]
    }
  }

  default_reduction <- srt@misc[["Default_reduction"]] %||% NULL
  if (is.character(default_reduction) && length(default_reduction) == 1) {
    default_reduction <- sub(
      paste0("^", prefix, "svd"),
      paste0(prefix, "lsi"),
      default_reduction
    )
    srt@misc[["Default_reduction"]] <- default_reduction
  }

  srt@misc[["ATAC_default_linear_reduction"]] <- lsi_name
  srt@misc[["ATAC_default_cluster_col"]] <- if (
    lsi_cluster %in% colnames(srt@meta.data)
  ) {
    lsi_cluster
  } else {
    NULL
  }
  srt
}
