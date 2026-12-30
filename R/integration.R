#' @title Integration workflow
#'
#' @description
#' Integrate single-cell data with one or more methods. For `ChromatinAssay`,
#' the workflow uses TFIDF + SVD/LSI; `Uncorrected` is supported directly,
#' `Harmony5` is redirected to `Harmony`, and `Seurat`/`RPCA` are not supported.
#'
#' @md
#' @inheritParams CheckDataList
#' @inheritParams CheckDataMerge
#' @inheritParams RunStandardWorkflow
#' @inheritParams thisutils::log_message
#' @inheritParams scop-params
#' @param scale_within_batch Scale within each batch. Only used by
#' `"Uncorrected"`, `"Seurat"`, `"MNN"`, `"Harmony"`, `"BBKNN"`, `"CSS"`, `"ComBat"`.
#' @param integration_methods Method(s) to run. Multiple methods require
#' `append = TRUE` and are applied sequentially. For `ChromatinAssay`, prefer
#' `"Uncorrected"` or `"Harmony5"`.
#' @param object Optional canonical alias for `srt_merge` (or `srt_list` when
#'   passed a list of `Seurat` objects). Supply at most one of `object` and
#'   `srt_merge` / `srt_list`.
#' @param methods Optional canonical alias for `integration_methods`. Supply at
#'   most one of `methods` and `integration_methods`.
#' @param compute_lisi,lisi_label_colnames,lisi_reduction,lisi_dims,lisi_prefix,lisi_tool_name,lisi_perplexity,lisi_tol,lisi_max_iter,lisi_knn_algorithm,lisi_cores,lisi_max_dense_bytes
#' LISI scores. `lisi_label_colnames = NULL` uses `batch` when it is a single
#' metadata column; `lisi_reduction = NULL` uses [DefaultReduction()].
#' @param compute_metrics,metrics_batch_col,metrics_celltype_col,metrics_reduction,metrics_cluster_col,metrics_tool_name,metrics_k_graph
#' Integration summary metrics on the selected reduction.
#' @param nonlinear_reduction_dims Number(s) of nonlinear dimensions to compute.
#' @param force_nonlinear_reduction Recompute nonlinear reductions even when stored results exist.
#' @param nonlinear_reduction_params Shared parameters, optionally overridden by
#' lists named after individual nonlinear reduction methods.
#' @param append Append integrated results to `srt_merge`.
#' @param ... Arguments passed to other functions.
#' @return A `Seurat` object. For `ChromatinAssay`, names follow the ATAC
#' convention (`*lsi`, `*UMAP2D`, cluster aliases, `ATAC_default_*`).
#'
#' @seealso
#' [Seurat_integrate],
#' [scVI_integrate],
#' [MultiMAP_integrate],
#' [WNN_integrate],
#' [GLUE_integrate],
#' [MNN_integrate],
#' [fastMNN_integrate],
#' [Harmony_integrate],
#' [Scanorama_integrate],
#' [BBKNN_integrate],
#' [CSS_integrate],
#' [Coralysis_integrate],
#' [LIGER_integrate],
#' [Conos_integrate],
#' [ComBat_integrate],
#' [RunBenchmark],
#' [BenchmarkPlot]
#'
#' @export
#' @examples
#' data(panc8_sub)
#' integration_methods <- c("Uncorrected", "Harmony5", "CCA", "RPCA")
#' panc8_sub <- RunIntegration(
#'   panc8_sub,
#'   batch = "tech",
#'   integration_methods = integration_methods,
#'   linear_reduction_dims_use = 1:50,
#'   nonlinear_reduction_dims = 2
#' )
#'
#' for (method in integration_methods) {
#'   print(CellDimPlot(
#'     panc8_sub,
#'     group.by = c("tech", "celltype"),
#'     reduction = paste0(method, "UMAP2D"),
#'     title = method,
#'     xlab = "UMAP 1", ylab = "UMAP 2",
#'     show_stat = FALSE,
#'     theme_args = list(base_size = 10),
#'     ncol = 2
#'   ))
#' }
#'
#' panc8_sub <- RunLISI(
#'   panc8_sub,
#'   reductions = c("Uncorrectedpca", "Harmony5", "CCA", "RPCA"),
#'   label_colnames = c("tech", "celltype"),
#'   prefix = integration_methods,
#'   cores = 1
#' )
#' BenchmarkPlot(panc8_sub, plot_type = "box")
#'
#' data(pbmcmultiome_sub)
#' pbmcmultiome_sub$batch <- rep(c("batch1", "batch2"), length.out = ncol(pbmcmultiome_sub))
#' pbmcmultiome_sub <- RunIntegration(
#'   pbmcmultiome_sub,
#'   batch = "batch",
#'   assay = "peaks",
#'   integration_methods = "Harmony5",
#'   normalization_method = "TFIDF"
#' )
RunIntegration <- function(
  srt_merge = NULL,
  batch,
  append = TRUE,
  srt_list = NULL,
  assay = NULL,
  integration_methods = c(
    "Uncorrected",
    "Seurat",
    "CCA",
    "RPCA",
    "scVI",
    "PeakVI",
    "PoissonVI",
    "WNN",
    "MultiMAP",
    "GLUE",
    "scVI5",
    "MNN",
    "fastMNN",
    "fastMNN5",
    "Harmony",
    "Harmony5",
    "Scanorama",
    "BBKNN",
    "CSS",
    "Coralysis",
    "LIGER",
    "Conos",
    "ComBat"
  ),
  compute_lisi = FALSE,
  lisi_label_colnames = NULL,
  lisi_reduction = NULL,
  lisi_dims = NULL,
  lisi_prefix = NULL,
  lisi_tool_name = NULL,
  lisi_perplexity = 30,
  lisi_tol = 1e-5,
  lisi_max_iter = 50,
  lisi_knn_algorithm = c("auto", "brute_force", "clustered"),
  lisi_cores = NULL,
  lisi_max_dense_bytes = Inf,
  compute_metrics = FALSE,
  metrics_batch_col = NULL,
  metrics_celltype_col = NULL,
  metrics_reduction = NULL,
  metrics_cluster_col = NULL,
  metrics_tool_name = NULL,
  metrics_k_graph = 15,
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
  seed = 11,
  verbose = TRUE,
  object = NULL,
  methods = NULL,
  ...
) {
  check_named_tail("object", c(integration_method = "integration_methods"))
  integration_methods_missing <- missing(integration_methods)
  methods_missing <- missing(methods) || is.null(methods)

  if (!is.null(object)) {
    if (!is.null(srt_merge) || !is.null(srt_list)) {
      log_message(
        "Supply only one of {.arg object} and {.arg srt_merge} / {.arg srt_list}",
        message_type = "error"
      )
    }
    if (is.list(object) && !inherits(object, "Seurat")) {
      srt_list <- object
    } else {
      srt_merge <- object
    }
  }

  if (!isTRUE(methods_missing)) {
    if (!isTRUE(integration_methods_missing)) {
      log_message(
        "Supply only one of {.arg methods} and {.arg integration_methods}",
        message_type = "error"
      )
    }
    integration_methods <- methods
    integration_methods_missing <- FALSE
  }

  log_message(
    "Run integration workflow...",
    message_type = "running",
    text_color = "blue",
    verbose = verbose
  )

  if (is.null(srt_list) && is.null(srt_merge)) {
    log_message(
      "{.arg srt_list}, {.arg srt_merge}, or {.arg object} must be provided",
      message_type = "error"
    )
  }

  args <- mget(
    setdiff(names(formals(RunIntegration)), "..."),
    envir = environment(),
    inherits = FALSE
  )
  extra <- list(...)
  validate_method_arguments(extra)
  args <- c(args, extra)
  args[["srt_merge"]] <- srt_merge
  args[["srt_list"]] <- srt_list
  args[["object"]] <- NULL
  args[["methods"]] <- NULL

  integration_method_choices <- eval(
    base::formals(RunIntegration)[["integration_methods"]]
  )
  integration_methods <- if (isTRUE(integration_methods_missing)) {
    integration_method_choices[[1]]
  } else {
    match.arg(
      vapply(
        integration_methods,
        integration_resolve_method,
        character(1),
        USE.NAMES = FALSE
      ),
      choices = integration_method_choices,
      several.ok = TRUE
    )
  }
  integration_methods <- unique(integration_methods)
  args[["integration_methods"]] <- integration_methods

  if (length(integration_methods) > 1L) {
    if (!isTRUE(args[["append"]])) {
      log_message(
        "Multiple {.arg integration_methods} values require {.arg append = TRUE}",
        message_type = "error"
      )
    }
    return(run_integration_methods(args, integration_methods))
  }

  integration_method <- integration_methods[[1]]
  args[["integration_methods"]] <- NULL
  args[["integration_method"]] <- integration_method

  assay_requested <- args[["assay"]] %||% NULL
  assay_source <- args[["srt_merge"]] %||% NULL
  if (
    is.null(assay_source) &&
      !is.null(args[["srt_list"]]) &&
      length(args[["srt_list"]]) > 0
  ) {
    assay_source <- args[["srt_list"]][[1]]
  }
  if (
    identical(integration_method, "Seurat") &&
      inherits(assay_source, "Seurat")
  ) {
    assay_use <- assay_requested %||% SeuratObject::DefaultAssay(assay_source)
    if (inherits(assay_source[[assay_use]], "ChromatinAssay")) {
      log_message(
        "`integration_methods = 'Seurat'` is not supported for `ChromatinAssay` in the current TFIDF/rlsi workflow. Please use `Uncorrected` or `Harmony5` (auto-switches to `Harmony`).",
        message_type = "error"
      )
    }
  }
  if (
    identical(integration_method, "RPCA") &&
      inherits(assay_source, "Seurat")
  ) {
    assay_use <- assay_requested %||% SeuratObject::DefaultAssay(assay_source)
    if (inherits(assay_source[[assay_use]], "ChromatinAssay")) {
      log_message(
        "`integration_methods = 'RPCA'` is not supported for `ChromatinAssay` in the current implementation.",
        message_type = "error"
      )
    }
  }
  if (
    identical(integration_method, "PeakVI") &&
      inherits(assay_source, "Seurat")
  ) {
    assay_use <- assay_requested %||% SeuratObject::DefaultAssay(assay_source)
    if (!inherits(assay_source[[assay_use]], "ChromatinAssay")) {
      log_message(
        "`integration_methods = 'PeakVI'` requires a `ChromatinAssay`.",
        message_type = "error"
      )
    }
  }
  if (
    identical(integration_method, "PoissonVI") &&
      inherits(assay_source, "Seurat")
  ) {
    assay_use <- assay_requested %||% SeuratObject::DefaultAssay(assay_source)
    if (!inherits(assay_source[[assay_use]], "ChromatinAssay")) {
      log_message(
        "`integration_methods = 'PoissonVI'` requires a `ChromatinAssay`.",
        message_type = "error"
      )
    }
  }
  if (integration_method == "GLUE") {
    args$seed <- seed <- glue_random_seed(args[["GLUE_params"]], seed)
  }
  paired <- integration_method %in% c("WNN", "MultiMAP", "GLUE")
  if (paired && inherits(assay_source, "Seurat")) {
    assays_available <- SeuratObject::Assays(assay_source)
    chromatin <- vapply(
      assays_available,
      function(x) inherits(assay_source[[x]], "ChromatinAssay"),
      logical(1)
    )
    if (!any(chromatin) || all(chromatin)) {
      log_message(
        "{.arg integration_methods = '{integration_method}'} requires both an RNA assay and a {.cls ChromatinAssay} in the same Seurat object.",
        message_type = "error"
      )
    }
  }
  if (
    identical(integration_method, "Harmony5") &&
      inherits(assay_source, "Seurat")
  ) {
    assay_use <- assay_requested %||% SeuratObject::DefaultAssay(assay_source)
    if (inherits(assay_source[[assay_use]], "ChromatinAssay")) {
      log_message(
        "{.arg integration_methods = 'Harmony5'} is not compatible with {.cls ChromatinAssay} in current Seurat v5 workflow. Automatically switch to {.val Harmony}",
        message_type = "warning",
        verbose = verbose
      )
      integration_method <- "Harmony"
      args[["integration_method"]] <- "Harmony"
    }
  }

  integrate_fun <- switch(
    integration_method,
    Uncorrected = Uncorrected_integrate,
    Seurat = Seurat_integrate,
    CCA = CCA_integrate,
    RPCA = RPCA_integrate,
    scVI = scVI_integrate,
    PeakVI = scVI_integrate,
    PoissonVI = scVI_integrate,
    WNN = WNN_integrate,
    MultiMAP = MultiMAP_integrate,
    GLUE = GLUE_integrate,
    scVI5 = scVI5_integrate,
    MNN = MNN_integrate,
    fastMNN = fastMNN_integrate,
    fastMNN5 = fastMNN5_integrate,
    Harmony = Harmony_integrate,
    Harmony5 = Harmony5_integrate,
    Scanorama = Scanorama_integrate,
    BBKNN = BBKNN_integrate,
    CSS = CSS_integrate,
    Coralysis = Coralysis_integrate,
    LIGER = LIGER_integrate,
    Conos = Conos_integrate,
    ComBat = ComBat_integrate
  )

  assay_use <- args[["assay"]] %||%
    (if (!is.null(args[["srt_merge"]])) {
      SeuratObject::DefaultAssay(args[["srt_merge"]])
    } else if (!is.null(args[["srt_list"]]) && length(args[["srt_list"]]) > 0) {
      SeuratObject::DefaultAssay(args[["srt_list"]][[1]])
    })
  is_assay5 <- length(assay_use) == 1L &&
    inherits(assay_source, "Seurat") &&
    inherits(Seurat::GetAssay(assay_source, assay = assay_use), "Assay5")
  v5_only_methods <- c("CCA", "RPCA", "fastMNN5", "Harmony5", "scVI5")
  if (integration_method %in% v5_only_methods && !isTRUE(is_assay5)) {
    log_message(
      "{.arg integration_methods = '{integration_method}'} requires an {.cls Assay5} (Seurat v5) assay, but the assay {.val {assay_use}} is not Assay5. Please upgrade to Seurat v5 or use an alternative integration method.",
      message_type = "error"
    )
  }

  append_requested <- isTRUE(args[["append"]])
  srt_merge_raw <- args[["srt_merge"]] %||% NULL
  if (
    append_requested &&
      !is.null(srt_merge_raw) &&
      inherits(srt_merge_raw, "Seurat") &&
      !integration_method %in% c("WNN", "MultiMAP", "GLUE")
  ) {
    canonical_linear_reductions <- c(
      "pca",
      "svd",
      "ica",
      "nmf",
      "mds",
      "glmpca"
    )
    linear_reduction_arg <- args[["linear_reduction"]] %||% "pca"
    can_drop_reductions <- all(
      linear_reduction_arg %in% canonical_linear_reductions
    )
    assay_keep <- args[["assay"]] %||% SeuratObject::DefaultAssay(srt_merge_raw)
    if (
      length(assay_keep) == 1L &&
        assay_keep %in% SeuratObject::Assays(srt_merge_raw)
    ) {
      SeuratObject::DefaultAssay(srt_merge_raw) <- assay_keep
      args[["srt_merge"]] <- Seurat::DietSeurat(
        object = srt_merge_raw,
        assays = assay_keep,
        dimreducs = if (isTRUE(can_drop_reductions)) {
          NULL
        } else {
          SeuratObject::Reductions(srt_merge_raw)
        },
        graphs = NULL,
        misc = FALSE
      )
      SeuratObject::DefaultAssay(args[["srt_merge"]]) <- assay_keep
    }
  }
  if (identical(integration_method, "PeakVI")) {
    args[["model"]] <- "PEAKVI"
  }
  if (identical(integration_method, "PoissonVI")) {
    args[["model"]] <- "POISSONVI"
  }
  if (
    "append" %in% names(args) && "append" %in% names(formals(integrate_fun))
  ) {
    args[["append"]] <- FALSE
  }
  reuse_uncorrected_umap <- identical(integration_method, "Uncorrected") &&
    append_requested &&
    inherits(srt_merge_raw, "Seurat") &&
    length(assay_use) == 1L &&
    assay_use %in% SeuratObject::Assays(srt_merge_raw) &&
    class(srt_merge_raw[[assay_use]])[[1L]] %in% c("Assay", "Assay5") &&
    !isTRUE(normalization_method == "TFIDF") &&
    identical(linear_reduction, "pca") &&
    identical(nonlinear_reduction, "umap") &&
    isTRUE(force_nonlinear_reduction) &&
    length(nonlinear_reduction_params) == 0L &&
    is.numeric(linear_reduction_dims_use) &&
    length(linear_reduction_dims_use) >= 2L &&
    all(is.finite(linear_reduction_dims_use)) &&
    (identical(as.numeric(nonlinear_reduction_dims), 2) ||
      identical(as.numeric(nonlinear_reduction_dims), c(2, 3)))
  if (reuse_uncorrected_umap) {
    args[["nonlinear_reduction_dims"]] <- nonlinear_reduction_dims[
      nonlinear_reduction_dims != 2L
    ]
  }
  unsupported <- setdiff(names(extra), names(formals(integrate_fun)))
  if (length(unsupported)) {
    stop(
      "Unsupported arguments for ",
      integration_method,
      ": ",
      paste(unsupported, collapse = ", "),
      call. = FALSE
    )
  }
  srt_integrated <- invoke_fun(
    integrate_fun,
    args[names(args) %in% names(formals(integrate_fun))]
  )
  if (length(batch) == 1 && batch %in% colnames(srt_integrated@meta.data)) {
    srt_integrated@misc[["integration_batch"]] <- batch
  }
  if (
    inherits(
      srt_integrated[[SeuratObject::DefaultAssay(srt_integrated)]],
      "ChromatinAssay"
    )
  ) {
    srt_integrated <- standardize_atac(
      srt = srt_integrated,
      prefix = integration_method
    )
    reduction_linear_name <- tryCatch(
      DefaultReduction(
        srt_integrated,
        pattern = paste0("^", integration_method, "(lsi|svd|Harmony|Harmony5)$")
      ),
      error = function(...) character(0)
    )
    expected_umap <- paste0(integration_method, "UMAP2D")
    if (
      length(reduction_linear_name) == 1 &&
        nzchar(reduction_linear_name) &&
        !expected_umap %in% names(srt_integrated@reductions)
    ) {
      dims_fallback <- tryCatch(
        resolve_linear_dims_use(
          srt = srt_integrated,
          reduction = reduction_linear_name,
          linear_reduction_dims_use = linear_reduction_dims_use,
          normalization_method = normalization_method,
          reduction_method = "svd",
          verbose = FALSE
        ),
        error = function(...) {
          seq_len(min(
            10L,
            ncol(Seurat::Embeddings(
              srt_integrated,
              reduction = reduction_linear_name
            ))
          ))
        }
      )
      srt_integrated <- run_nonlinear_reduction(
        srt = srt_integrated,
        prefix = integration_method,
        reduction_use = reduction_linear_name,
        reduction_dims = dims_fallback,
        graph_use = NULL,
        nonlinear_reduction = "umap",
        nonlinear_reduction_dims = 2L,
        nonlinear_reduction_params = nonlinear_reduction_params,
        force_nonlinear_reduction = FALSE,
        seed = seed,
        verbose = verbose
      )
      srt_integrated <- standardize_atac(
        srt = srt_integrated,
        prefix = integration_method
      )
    }
  }

  integrated_default_reduction <- tryCatch(
    DefaultReduction(srt_integrated),
    error = function(...) character(0)
  )
  baseline_reduction <- character(0)
  pca_reduction <- tryCatch(
    DefaultReduction(srt_integrated, pattern = "pca"),
    error = function(...) character(0)
  )
  if (
    length(nonlinear_reduction) > 0 &&
      length(pca_reduction) == 1 &&
      nzchar(pca_reduction)
  ) {
    pca_dims_use <- tryCatch(
      resolve_linear_dims_use(
        srt = srt_integrated,
        reduction = pca_reduction,
        linear_reduction_dims_use = linear_reduction_dims_use,
        normalization_method = normalization_method,
        reduction_method = "pca",
        verbose = FALSE
      ),
      error = function(...) {
        seq_len(min(
          30L,
          ncol(Seurat::Embeddings(
            srt_integrated,
            reduction = pca_reduction
          ))
        ))
      }
    )
    baseline_nr <- nonlinear_reduction[[1]] %||% "umap"
    baseline_nr_dim <- 2L
    baseline_prefix <- pca_reduction
    srt_integrated <- RunDimsReduction(
      object = srt_integrated,
      prefix = baseline_prefix,
      reduction_use = pca_reduction,
      reduction_dims = pca_dims_use,
      nonlinear_reduction = baseline_nr,
      nonlinear_reduction_dims = baseline_nr_dim,
      nonlinear_reduction_params = nonlinear_reduction_params,
      force_nonlinear_reduction = FALSE,
      verbose = verbose,
      seed = seed
    )
    baseline_reduction <- paste0(
      baseline_prefix,
      toupper(gsub("-.*", "", baseline_nr)),
      baseline_nr_dim,
      "D"
    )
    if (reuse_uncorrected_umap) {
      result_name <- "UncorrectedUMAP2D"
      reduction <- srt_integrated[[baseline_reduction]]
      SeuratObject::Key(reduction) <- paste0(result_name, "_")
      reduction@misc[["reduction_dims"]] <- intersect(
        linear_reduction_dims_use,
        seq_len(ncol(Seurat::Embeddings(
          srt_integrated,
          reduction = pca_reduction
        )))
      )
      srt_integrated[[result_name]] <- reduction
      reduction_names <- setdiff(
        SeuratObject::Reductions(srt_integrated),
        result_name
      )
      after <- match(pca_reduction, reduction_names)
      srt_integrated@reductions <- srt_integrated@reductions[
        append(reduction_names, result_name, after = after)
      ]
      integrated_default_reduction <- result_name
    }
  }

  lisi_tool_name_use <- NULL
  lisi_prefix_map <- NULL
  if (isTRUE(compute_lisi)) {
    if (is.null(lisi_label_colnames)) {
      if (length(batch) == 1 && batch %in% colnames(srt_integrated@meta.data)) {
        lisi_label_colnames <- batch
      } else {
        log_message(
          "{.arg lisi_label_colnames} must be provided when {.arg batch} is not a single metadata column name",
          message_type = "error"
        )
      }
    }

    if (is.null(lisi_reduction)) {
      lisi_reductions <- unique(c(
        baseline_reduction,
        integrated_default_reduction
      ))
    } else {
      lisi_reductions <- unique(as.character(lisi_reduction))
    }
    lisi_reductions <- lisi_reductions[nzchar(lisi_reductions)]
    lisi_prefix_use <- lisi_prefix %||% lisi_reductions
    if (length(lisi_prefix_use) == 1 && length(lisi_reductions) > 1) {
      lisi_prefix_use <- rep(lisi_prefix_use, length(lisi_reductions))
    }
    lisi_tool_name_use <- lisi_tool_name %||%
      if (length(lisi_reductions) > 1) {
        "LISI"
      } else {
        paste0(lisi_prefix_use[[1]], "_LISI")
      }
    lisi_prefix_map <- stats::setNames(lisi_prefix_use, lisi_reductions)

    srt_integrated <- RunLISI(
      object = srt_integrated,
      reductions = lisi_reductions,
      dims = lisi_dims,
      label_colnames = lisi_label_colnames,
      prefix = lisi_prefix_use,
      tool_name = lisi_tool_name_use,
      perplexity = lisi_perplexity,
      tol = lisi_tol,
      max_iter = lisi_max_iter,
      knn_algorithm = lisi_knn_algorithm,
      cores = lisi_cores,
      max_dense_bytes = lisi_max_dense_bytes,
      verbose = verbose
    )
  }

  if (isTRUE(compute_metrics)) {
    metrics_batch_col <- metrics_batch_col %||%
      if (length(batch) == 1 && batch %in% colnames(srt_integrated@meta.data)) {
        batch
      } else {
        NULL
      }
    if (
      is.null(metrics_batch_col) &&
        is.null(metrics_celltype_col)
    ) {
      log_message(
        "At least one of {.arg metrics_batch_col} or {.arg metrics_celltype_col} must be available when {.arg compute_metrics = TRUE}",
        message_type = "error"
      )
    }
    if (
      !is.null(metrics_batch_col) &&
        !metrics_batch_col %in% colnames(srt_integrated@meta.data)
    ) {
      log_message(
        "{.arg metrics_batch_col} must be present in {.arg srt_integrated@meta.data}",
        message_type = "error"
      )
    }
    if (
      !is.null(metrics_celltype_col) &&
        !metrics_celltype_col %in% colnames(srt_integrated@meta.data)
    ) {
      log_message(
        "{.arg metrics_celltype_col} must be present in {.arg srt_integrated@meta.data}",
        message_type = "error"
      )
    }
    metrics_reduction_use <- metrics_reduction %||% integrated_default_reduction
    if (
      is.null(metrics_reduction_use) ||
        !metrics_reduction_use %in% SeuratObject::Reductions(srt_integrated)
    ) {
      log_message(
        "{.arg metrics_reduction} must refer to an existing reduction in the integrated object",
        message_type = "error"
      )
    }
    if (is.null(metrics_cluster_col)) {
      cluster_candidates <- unique(c(
        srt_integrated@misc[["ATAC_default_cluster_col"]] %||% NULL,
        paste0(integration_method, "clusters"),
        paste0(integration_method, linear_reduction, "clusters"),
        sub("UMAP2D$", "clusters", metrics_reduction_use),
        sub("UMAP3D$", "clusters", metrics_reduction_use),
        sub("TSNE2D$", "clusters", metrics_reduction_use),
        sub("DM2D$", "clusters", metrics_reduction_use),
        sub("PHATE2D$", "clusters", metrics_reduction_use),
        sub("PACMAP2D$", "clusters", metrics_reduction_use),
        sub("TRIMAP2D$", "clusters", metrics_reduction_use),
        sub("LARGEVIS2D$", "clusters", metrics_reduction_use),
        sub("FR2D$", "clusters", metrics_reduction_use)
      ))
      cluster_candidates <- cluster_candidates[
        cluster_candidates %in% colnames(srt_integrated@meta.data)
      ]
      metrics_cluster_col <- cluster_candidates[[1]] %||% NULL
    }
    metrics_tool_name <- metrics_tool_name %||%
      paste0(integration_method, "_metrics")
    metrics_lisi_prefix <- NULL
    if (
      !is.null(lisi_prefix_map) &&
        metrics_reduction_use %in% names(lisi_prefix_map)
    ) {
      metrics_lisi_prefix <- lisi_prefix_map[[metrics_reduction_use]]
    }
    metrics_summary <- collect_integration_metrics(
      srt = srt_integrated,
      reduction = metrics_reduction_use,
      batch_col = metrics_batch_col,
      celltype_col = metrics_celltype_col,
      cluster_col = metrics_cluster_col,
      lisi_tool_name = lisi_tool_name_use,
      lisi_prefix = metrics_lisi_prefix,
      k_graph = metrics_k_graph
    )
    srt_integrated@tools[[metrics_tool_name]] <- list(
      summary = metrics_summary,
      reduction = metrics_reduction_use,
      batch_col = metrics_batch_col,
      celltype_col = metrics_celltype_col,
      cluster_col = metrics_cluster_col,
      k_graph = metrics_k_graph,
      integration_method = integration_method,
      lisi_tool_name = lisi_tool_name_use,
      lisi_prefix = metrics_lisi_prefix
    )
  }

  latent <- resolve_integration_latent_reduction(
    srt_integrated,
    integration_method,
    linear_reduction
  )
  graph <- resolve_integration_graph(srt_integrated, integration_method)
  umap <- resolve_integration_umap_reduction(srt_integrated, integration_method)
  cluster <- resolve_integration_cluster_col(
    srt_integrated,
    integration_method,
    linear_reduction
  )

  output_assays <- setdiff(
    SeuratObject::Assays(srt_integrated),
    if (inherits(args$srt_merge, "Seurat")) {
      SeuratObject::Assays(args$srt_merge)
    } else {
      assay_use
    }
  )
  if (isTRUE(append_requested) && !is.null(srt_merge_raw)) {
    assay_use <- assay %||% SeuratObject::DefaultAssay(srt_integrated)
    if (
      identical(integration_method, "Harmony") &&
        inherits(srt_integrated[[assay_use]], "Assay5")
    ) {
      srt_merge_raw[[assay_use]] <- srt_integrated[[assay_use]]
    }
    append_slots <- methods::slotNames(srt_integrated)
    if (paired) {
      input_reductions <- srt_integrated@misc[[paste0(
        integration_method,
        "_reduction_list"
      )]]
      modality_assays <- vapply(
        input_reductions,
        function(reduction) {
          SeuratObject::DefaultAssay(srt_integrated[[reduction]])
        },
        character(1)
      )
      # SCT can change the assay while retaining the original RNA output prefix.
      modality_prefixes <- sub(
        "(pca|lsi)$",
        "",
        input_reductions
      )
      for (name in union(modality_assays, output_assays)) {
        srt_merge_raw[[name]] <- srt_integrated[[name]]
      }
      SeuratObject::DefaultAssay(srt_merge_raw) <- SeuratObject::DefaultAssay(
        srt_integrated
      )
      append_slots <- setdiff(append_slots, "assays")
      append_pattern <- paste0(
        "^(",
        paste(
          gsub(
            ".",
            "[.]",
            unique(c(modality_assays, modality_prefixes)),
            fixed = TRUE
          ),
          collapse = "|"
        ),
        "|",
        integration_method,
        "|Default_reduction|LISI|integration_batch)"
      )
    } else if (inherits(srt_integrated[[assay_use]], "ChromatinAssay")) {
      append_pattern <- paste0(
        integration_method,
        "|pca|PCA|svd|SVD|lsi|LSI|UMAP2D|clusters|Default_reduction|LISI|integration_batch|ATAC_default_linear_reduction|ATAC_default_cluster_col"
      )
      append_slots <- intersect(
        append_slots,
        c("reductions", "meta.data", "misc", "tools")
      )
    } else {
      append_pattern <- paste0(
        assay_use,
        "|",
        integration_method,
        "|pca|PCA|svd|SVD|lsi|LSI|UMAP2D|clusters|Default_reduction|LISI|integration_batch|ATAC_default_linear_reduction|ATAC_default_cluster_col"
      )
    }
    srt_integrated <- srt_append_slots(
      replace_assays = output_assays,
      srt_raw = srt_merge_raw,
      srt_append = srt_integrated,
      slots = append_slots,
      pattern = append_pattern,
      overwrite = TRUE,
      verbose = FALSE
    )
  }

  log_message(
    "{.pkg {integration_method}} integration completed",
    message_type = "success",
    text_color = "green",
    verbose = verbose
  )

  key <- paste0("Integration_", integration_method)
  sources <- if (integration_method == "WNN") {
    srt_integrated@misc$WNN_reduction_list
  }
  wnn <- integration_method == "WNN"
  weights <- if (wnn) paste0(sub("(pca|lsi)$", "", sources), ".weight")
  outputs <- list(
    reductions = intersect(
      c(latent, umap, sources),
      SeuratObject::Reductions(srt_integrated)
    ),
    graphs = intersect(
      c(graph, if (wnn) c("WNNKNN", "WNNSNN")),
      SeuratObject::Graphs(srt_integrated)
    ),
    neighbors = intersect(
      if (wnn) "WNN",
      SeuratObject::Neighbors(srt_integrated)
    ),
    assays = intersect(output_assays, SeuratObject::Assays(srt_integrated)),
    meta.data = intersect(
      c(cluster, weights),
      colnames(srt_integrated@meta.data)
    )
  )
  if (length(unlist(outputs, use.names = FALSE))) {
    srt_integrated@tools[[key]] <- list(
      task = if (integration_method %in% c("WNN", "MultiMAP", "GLUE")) {
        "multiome"
      } else {
        "integration"
      },
      method = integration_method,
      tool_name = key,
      outputs = outputs,
      parameters = result_parameters(
        args,
        exclude = c("srt_merge", "srt_list", "object")
      ),
      provenance = list(
        producer = "RunIntegration",
        output_hash = integration_output_hash(srt_integrated, outputs),
        assay_hash = integration_assay_hash(srt_integrated, outputs$assays),
        cell_hash = rlang::hash(sort(
          colnames(srt_integrated),
          method = "radix"
        ))
      )
    )
  }
  return(srt_integrated)
}


should_scale_integration_data <- function(
  srt,
  features,
  do_scaling,
  linear_reduction = "pca",
  vars_to_regress = NULL,
  scale_within_batch = FALSE
) {
  assay_use <- SeuratObject::DefaultAssay(srt)
  if (
    disk_assay_has_disk(srt, assay = assay_use, layers = "data") &&
      identical(linear_reduction, "pca") &&
      is.null(vars_to_regress) &&
      !isTRUE(scale_within_batch) &&
      length(features) >= 2L &&
      length(features) <= 5000L
  ) {
    return(FALSE)
  }
  scale_features <- tryCatch(
    suppressWarnings(rownames(
      GetAssayData5(
        srt,
        layer = "scale.data",
        assay = assay_use
      )
    )),
    error = function(e) character(0L)
  )
  isTRUE(do_scaling) ||
    (is.null(do_scaling) && any(!features %in% scale_features))
}

scale_integrated_assay_data <- function(
  srt_merge,
  HVF,
  batch,
  scale_within_batch,
  vars_to_regress,
  regression_model,
  scale_fun = NULL
) {
  assay_merge <- SeuratObject::DefaultAssay(srt_merge)
  if (inherits(srt_merge[[assay_merge]], "Assay5")) {
    srt_merge <- disk_join_seurat_layers(srt_merge, assay = assay_merge)
  }
  scale_fun <- scale_fun %||% ScaleData
  scale_fun(
    object = srt_merge,
    split.by = if (isTRUE(scale_within_batch)) batch else NULL,
    assay = SeuratObject::DefaultAssay(srt_merge),
    features = HVF,
    vars.to.regress = vars_to_regress,
    model.use = regression_model,
    verbose = FALSE
  )
}

extend_integration_dims <- function(dims, dims_use) {
  if (!is.null(dims_use) && max(dims_use) > dims) {
    return(max(dims_use))
  }
  dims
}

resolve_integration_linear_reduction <- function(
  linear_reduction,
  srt_merge,
  verbose = TRUE,
  reduc_test = c("pca", "svd", "ica", "nmf", "mds", "glmpca"),
  warning_message = "Only the first method in the {.arg linear_reduction} will be used"
) {
  if (length(linear_reduction) > 1) {
    log_message(warning_message, message_type = "warning", verbose = verbose)
    linear_reduction <- linear_reduction[1]
  }
  if (!is.null(srt_merge)) {
    reduc_test <- c(reduc_test, SeuratObject::Reductions(srt_merge))
  }
  if (any(!linear_reduction %in% reduc_test)) {
    log_message(
      "{.arg linear_reduction} must be one of {.val {reduc_test}}",
      message_type = "error"
    )
  }
  linear_reduction
}

integration_feature_input <- function(object, assay, features) {
  source <- object[[assay]]
  if (!disk_assay_has_disk(source)) {
    return(object)
  }
  integration_replace_assay(
    object,
    assay,
    integration_feature_assay(source, features)
  )
}

integration_replace_assay <- function(object, assay, selected) {
  source <- object[[assay]]
  if (
    inherits(selected, "Assay5") &&
      identical(class(selected), class(source)) &&
      identical(SeuratObject::Key(selected), SeuratObject::Key(source)) &&
      identical(colnames(selected), colnames(source))
  ) {
    object@assays[[assay]] <- selected
    methods::validObject(object)
  } else {
    object[[assay]] <- selected
  }
  object
}

integration_reuse_counts <- function(x, raw, counts) {
  if (
    !is_disk_matrix(raw) ||
      !inherits(counts, "dgCMatrix") ||
      raw@transform != "none" ||
      !x@transform %in% c("log1p_norm", "rc_norm") ||
      !identical(x@path, raw@path) ||
      !identical(x@row_idx, raw@row_idx) ||
      !identical(x@col_idx, raw@col_idx) ||
      !identical(dim(x), dim(raw)) ||
      !identical(dimnames(x), dimnames(raw))
  ) {
    return(NULL)
  }
  if (length(x@col_scale) != ncol(counts) || any(!is.finite(x@col_scale))) {
    return(NULL)
  }
  scale <- rep.int(x@col_scale, diff(counts@p))
  values <- counts@x * scale
  if (any(x@col_scale == 0)) {
    values[scale == 0] <- 0
  }
  if (x@transform == "log1p_norm") {
    values <- log1p(values)
  }
  counts@x <- values
  counts
}

integration_feature_assay <- function(assay, features) {
  if (!disk_assay_has_disk(assay)) {
    return(assay)
  }
  keep <- which(rownames(assay) %in% features)
  if (!length(keep)) {
    stop("No integration features are present in the assay.")
  }
  if (inherits(assay, "Assay5")) {
    membership <- as.matrix(assay@features)
    selected <- membership[keep, , drop = FALSE]
    empty <- colnames(selected)[colSums(selected) == 0L]
    if (!length(empty) || !any(empty %in% SeuratObject::DefaultLayer(assay))) {
      if (length(empty)) {
        for (name in empty) {
          SeuratObject::LayerData(assay, layer = name) <- NULL
        }
        selected <- selected[, names(assay@layers), drop = FALSE]
      }
      sources <- assay@layers
      for (name in names(sources)) {
        x <- sources[[name]]
        if (is_disk_matrix(x) && grepl("^data($|[.])", name)) {
          key <- sub("^data", "counts", name)
          if (
            key %in%
              names(sources) &&
              identical(selected[, name], selected[, key]) &&
              identical(membership[, name], membership[, key])
          ) {
            reused <- integration_reuse_counts(
              x,
              sources[[key]],
              assay@layers[[key]]
            )
            if (!is.null(reused)) {
              assay@layers[[name]] <- reused
              next
            }
          }
        }
        index <- if (nrow(x) == nrow(assay)) {
          keep
        } else {
          match(keep[selected[, name]], which(membership[, name]))
        }
        part <- x[index, , drop = FALSE]
        assay@layers[[name]] <- if (is_disk_matrix(part)) {
          disk_ensure_dgc(part)
        } else {
          part
        }
      }
      assay@features <- methods::as(selected, "LogMap")
      assay@meta.data <- assay@meta.data[keep, , drop = FALSE]
      methods::validObject(assay)
      return(assay)
    }
  }
  selected <- subset(assay, features = rownames(assay)[keep])
  for (name in SeuratObject::Layers(selected)) {
    x <- SeuratObject::LayerData(selected, layer = name)
    if (is_disk_matrix(x)) {
      SeuratObject::LayerData(selected, layer = name) <- disk_ensure_dgc(x)
    }
  }
  selected
}

prepare_integration_data <- function(
  srt_list,
  srt_merge,
  ...,
  verbose = TRUE,
  list_verbose = verbose,
  merge_list = TRUE
) {
  if (is.null(srt_list)) {
    res <- CheckDataMerge(srt_merge = srt_merge, ..., verbose = verbose)
    if (
      !is.null(res[["srt_merge"]]) &&
        disk_assay_has_disk(res[["srt_merge"]], assay = res[["assay"]])
    ) {
      res[["srt_merge"]] <- disk_join_seurat_layers(
        res[["srt_merge"]],
        assay = res[["assay"]]
      )
    }
    return(res)
  }

  checked <- CheckDataList(srt_list = srt_list, ..., verbose = list_verbose)
  if (merge_list) {
    srt_merge <- Reduce(merge, checked[["srt_list"]])
    if (disk_assay_has_disk(srt_merge, assay = checked[["assay"]])) {
      srt_merge <- disk_join_seurat_layers(
        srt_merge,
        assay = checked[["assay"]]
      )
    }
    SeuratObject::VariableFeatures(srt_merge) <- checked[["HVF"]]
  }
  checked["srt_merge"] <- list(srt_merge)
  checked
}

#' @title Uncorrected integration function
#'
#' @inheritParams RunIntegration
#'
#' @export
Uncorrected_integrate <- function(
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
  verbose = TRUE,
  seed = 11
) {
  linear_reduction <- resolve_integration_linear_reduction(
    linear_reduction,
    srt_merge,
    verbose = verbose,
    reduc_test = c("pca", "ica", "nmf", "mds", "glmpca")
  )
  linear_reduction_dims <- extend_integration_dims(
    linear_reduction_dims,
    linear_reduction_dims_use
  )

  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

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
    seed = seed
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

  log_message(
    "Perform {.pkg Uncorrected} integration"
  )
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
    if (normalization_method != "SCT") {
      log_message(
        "Perform {.fn Seurat::ScaleData}",
        verbose = verbose
      )
      srt_merge <- scale_integrated_assay_data(
        srt_merge,
        HVF,
        batch,
        scale_within_batch,
        vars_to_regress,
        regression_model
      )
    }
  }

  log_message(
    "Perform {.val {linear_reduction}} linear dimension reduction",
    verbose = verbose
  )
  srt_merge <- RunDimsReduction(
    srt_merge,
    prefix = "Uncorrected",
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
      reduction = paste0("Uncorrected", linear_reduction),
      normalization_method = normalization_method,
      reduction_method = linear_reduction
    )
  }

  srt_merge <- find_neighbors_and_clusters(
    srt = srt_merge,
    reduction = paste0("Uncorrected", linear_reduction),
    dims_use = linear_reduction_dims_use,
    graph_prefix = "Uncorrected_",
    graph_snn = "Uncorrected_SNN",
    cluster_colname = paste0("Uncorrected", linear_reduction, "clusters"),
    HVF = HVF,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_algorithm_index = cluster_algorithm_index,
    cluster_resolution = cluster_resolution,
    seed = seed,
    verbose = verbose
  )

  srt_merge <- run_nonlinear_reduction(
    srt = srt_merge,
    prefix = "Uncorrected",
    reduction_use = paste0("Uncorrected", linear_reduction),
    reduction_dims = linear_reduction_dims_use,
    graph_use = "Uncorrected_SNN",
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    seed = seed,
    verbose = verbose
  )

  SeuratObject::DefaultAssay(srt_merge) <- assay
  SeuratObject::VariableFeatures(srt_merge) <- srt_merge@misc[[
    "Uncorrected_HVF"
  ]] <- HVF

  if (isTRUE(append) && !is.null(srt_merge_raw)) {
    srt_merge_raw <- srt_append(
      srt_raw = srt_merge_raw,
      srt_append = srt_merge,
      pattern = paste0(assay, "|Uncorrected|Default_reduction"),
      overwrite = TRUE,
      verbose = FALSE
    )
    return(srt_merge_raw)
  } else {
    return(srt_merge)
  }
}

integration_resolve_method <- function(method) {
  validate_scalar_string(method, "method")
  choices <- eval(
    formals(RunIntegration)$integration_methods,
    envir = baseenv()
  )
  idx <- match(tolower(trimws(method)), tolower(choices))
  if (is.na(idx)) {
    stop(
      "Unknown integration method: ",
      method,
      ". Choose from ",
      paste(choices, collapse = ", "),
      call. = FALSE
    )
  }
  choices[[idx]]
}

integration_assay_hash <- function(object, assays) {
  if (!length(assays)) {
    return(NULL)
  }
  rlang::hash(lapply(assays, function(key) {
    assay <- object[[key]]
    layers <- SeuratObject::Layers(assay)
    list(
      key,
      layers,
      lapply(layers, function(layer) {
        SeuratObject::LayerData(assay, layer = layer)
      })
    )
  }))
}

integration_output_hash <- function(object, outputs) {
  rlang::hash(list(
    reductions = lapply(outputs$reductions, function(key) {
      SeuratObject::Embeddings(object[[key]])
    }),
    graphs = lapply(outputs$graphs, function(key) {
      graph <- object@graphs[[key]]
      list(dimnames(graph), graph@i, graph@p, graph@x)
    }),
    neighbors = lapply(outputs$neighbors, function(key) {
      nn <- object@neighbors[[key]]
      list(nn@nn.idx, nn@nn.dist, nn@cell.names)
    }),
    metadata = if (length(outputs$meta.data)) {
      result_column_hash(object, outputs$meta.data)
    }
  ))
}
