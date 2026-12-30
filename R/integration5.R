#' @title Seurat v5 CCA integration
#'
#' @inheritParams RunIntegration
#' @param IntegrateLayers_params A list of parameters passed to [Seurat::IntegrateLayers].
#'
#' @export
CCA_integrate <- function(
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
  IntegrateLayers_params = list(),
  verbose = TRUE,
  seed = 11
) {
  run_integration5(
    method_fun = get_namespace_fun("Seurat", "CCAIntegration"),
    method_label = "CCAIntegration",
    reduction_name = "CCA",
    graph_prefix = "CCA_",
    graph_snn = "CCA_SNN",
    cluster_colname = "CCAclusters",
    misc_hvf_key = "CCA_HVF",
    append_tag = "CCA",
    srt_merge = srt_merge,
    batch = batch,
    append = append,
    srt_list = srt_list,
    assay = assay,
    do_normalization = do_normalization,
    normalization_method = normalization_method,
    do_HVF_finding = do_HVF_finding,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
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
    IntegrateLayers_params = IntegrateLayers_params,
    verbose = verbose,
    seed = seed
  )
}

#' @title Seurat v5 RPCA integration
#'
#' @inheritParams RunIntegration
#' @inheritParams CCA_integrate
#'
#' @export
RPCA_integrate <- function(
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
  IntegrateLayers_params = list(),
  verbose = TRUE,
  seed = 11
) {
  run_integration5(
    method_fun = get_namespace_fun("Seurat", "RPCAIntegration"),
    method_label = "RPCAIntegration",
    reduction_name = "RPCA",
    graph_prefix = "RPCA_",
    graph_snn = "RPCA_SNN",
    cluster_colname = "RPCAclusters",
    misc_hvf_key = "RPCA_HVF",
    append_tag = "RPCA",
    srt_merge = srt_merge,
    batch = batch,
    append = append,
    srt_list = srt_list,
    assay = assay,
    do_normalization = do_normalization,
    normalization_method = normalization_method,
    do_HVF_finding = do_HVF_finding,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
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
    IntegrateLayers_params = IntegrateLayers_params,
    verbose = verbose,
    seed = seed
  )
}

#' @title Seurat v5 fastMNN integration
#'
#' @inheritParams RunIntegration
#' @inheritParams CCA_integrate
#' @param fastMNN_dims_use Integrated dimensions used for downstream clustering and nonlinear reduction.
#'
#' @export
fastMNN5_integrate <- function(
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
  IntegrateLayers_params = list(),
  verbose = TRUE,
  seed = 11
) {
  check_seurat_wrappers()
  integration <- get_namespace_fun("SeuratWrappers", "FastMNNIntegration")
  environment(integration) <- list2env(
    list(
      Layers = SeuratObject::Layers,
      LayerData = SeuratObject::LayerData,
      SelectIntegrationFeatures5 = get_namespace_fun(
        "Seurat",
        "SelectIntegrationFeatures5"
      )
    ),
    parent = environment(integration)
  )
  run_integration5(
    method_fun = integration,
    method_label = "FastMNNIntegration",
    reduction_name = "fastMNN5",
    graph_prefix = "fastMNN5_",
    graph_snn = "fastMNN5_SNN",
    cluster_colname = "fastMNN5clusters",
    misc_hvf_key = "fastMNN5_HVF",
    append_tag = "fastMNN5",
    srt_merge = srt_merge,
    batch = batch,
    append = append,
    srt_list = srt_list,
    assay = assay,
    do_normalization = do_normalization,
    normalization_method = normalization_method,
    do_HVF_finding = do_HVF_finding,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
    HVF = HVF,
    do_scaling = TRUE,
    vars_to_regress = NULL,
    regression_model = "linear",
    linear_reduction = "pca",
    linear_reduction_dims = 50L,
    linear_reduction_dims_use = NULL,
    linear_reduction_params = list(),
    force_linear_reduction = TRUE,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_resolution = cluster_resolution,
    IntegrateLayers_params = IntegrateLayers_params,
    dims_use_override = fastMNN_dims_use,
    verbose = verbose,
    seed = seed
  )
}

#' @title Seurat v5 Harmony integration
#'
#' @inheritParams RunIntegration
#' @inheritParams CCA_integrate
#' @param harmony_dims_use Integrated dimensions used for downstream clustering and nonlinear reduction.
#'
#' @export
Harmony5_integrate <- function(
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
  IntegrateLayers_params = list(),
  verbose = TRUE,
  seed = 11
) {
  run_integration5(
    method_fun = get_namespace_fun("Seurat", "HarmonyIntegration"),
    method_label = "HarmonyIntegration",
    reduction_name = "Harmony5",
    graph_prefix = "Harmony5_",
    graph_snn = "Harmony5_SNN",
    cluster_colname = "Harmony5clusters",
    misc_hvf_key = "Harmony5_HVF",
    append_tag = "Harmony5",
    srt_merge = srt_merge,
    batch = batch,
    append = append,
    srt_list = srt_list,
    assay = assay,
    do_normalization = do_normalization,
    normalization_method = normalization_method,
    do_HVF_finding = do_HVF_finding,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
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
    IntegrateLayers_params = IntegrateLayers_params,
    dims_use_override = harmony_dims_use,
    verbose = verbose,
    seed = seed
  )
}

#' @title Seurat v5 scVI integration
#'
#' @md
#' @inheritParams RunIntegration
#' @inheritParams CCA_integrate
#' @param scVI_dims_use Integrated dimensions used for downstream clustering and nonlinear reduction.
#' @param cores Number of DataLoader worker processes for `scVI` training.
#' `NULL` (default) uses the PyTorch default (0, single-process).
#' Increase to speed up data loading on multi-core machines.
#'
#' @export
scVI5_integrate <- function(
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
  scVI_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  cores = NULL,
  IntegrateLayers_params = list(),
  verbose = TRUE,
  seed = 11
) {
  envname <- runner_prepare_env(
    "scvi",
    scvi_runtime_requirements(),
    envname = IntegrateLayers_params[["conda_env"]],
    verbose = verbose
  )

  scvi_method_fun <- function(
    object,
    assay,
    features = NULL,
    layers = "counts",
    conda_env = NULL,
    new.reduction = "integrated.dr",
    ndims = 30,
    nlayers = 2,
    gene_likelihood = "nb",
    max_epochs = NULL,
    ...
  ) {
    counts <- GetAssayData5(object, layer = "counts", features = features)
    batches <- scvi_layer_batches(object, layers, colnames(counts))
    model_params <- list(
      n_latent = validate_scalar_integer(ndims, "ndims"),
      n_layers = validate_scalar_integer(nlayers, "nlayers"),
      gene_likelihood = gene_likelihood
    )
    train_params <- list()
    if (!is.null(max_epochs)) {
      train_params$max_epochs <- validate_scalar_integer(
        max_epochs,
        "max_epochs"
      )
    }
    if (!is.null(cores)) {
      workers <- validate_scalar_integer(
        cores,
        "cores",
        minimum = 0L,
        message = "must be a non-negative integer"
      )
      train_params$datasplitter_kwargs <- list(
        num_workers = workers,
        persistent_workers = workers > 0
      )
    }
    latent <- scvi_fit(
      counts,
      batches,
      "SCVI",
      model_params,
      train_params,
      seed = seed,
      envname = conda_env
    )$latent
    colnames(latent) <- paste0(new.reduction, "_", seq_len(ncol(latent)))
    reduction <- SeuratObject::CreateDimReducObject(
      embeddings = latent,
      assay = assay,
      key = paste0(new.reduction, "_")
    )
    stats::setNames(list(reduction), new.reduction)
  }

  ilp <- IntegrateLayers_params
  ilp[["conda_env"]] <- envname
  run_integration5(
    method_fun = scvi_method_fun,
    method_label = "scVIIntegration",
    reduction_name = "scVI5",
    graph_prefix = "scVI5_",
    graph_snn = "scVI5_SNN",
    cluster_colname = "scVI5clusters",
    misc_hvf_key = "scVI5_HVF",
    append_tag = "scVI5",
    srt_merge = srt_merge,
    batch = batch,
    append = append,
    srt_list = srt_list,
    assay = assay,
    do_normalization = do_normalization,
    normalization_method = normalization_method,
    do_HVF_finding = do_HVF_finding,
    HVF_source = HVF_source,
    HVF_method = HVF_method,
    nHVF = nHVF,
    HVF_min_intersection = HVF_min_intersection,
    HVF = HVF,
    do_scaling = TRUE,
    vars_to_regress = NULL,
    regression_model = "linear",
    linear_reduction = "pca",
    linear_reduction_dims = 50L,
    linear_reduction_dims_use = NULL,
    linear_reduction_params = list(),
    force_linear_reduction = TRUE,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_resolution = cluster_resolution,
    IntegrateLayers_params = ilp,
    dims_use_override = scVI_dims_use,
    verbose = verbose,
    seed = seed
  )
}

run_integration5 <- function(
  method_fun,
  method_label,
  reduction_name,
  graph_prefix,
  graph_snn,
  cluster_colname,
  misc_hvf_key,
  append_tag,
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
  IntegrateLayers_params = list(),
  dims_use_override = NULL,
  verbose = TRUE,
  seed = 11
) {
  if (length(linear_reduction) > 1) {
    log_message(
      "Only the first method in the {.arg linear_reduction} will be used",
      message_type = "warning",
      verbose = verbose
    )
    linear_reduction <- linear_reduction[1]
  }
  if (!identical(tolower(linear_reduction), "pca")) {
    log_message(
      "{.pkg {method_label}} require {.arg linear_reduction = 'pca'}",
      message_type = "error"
    )
  }
  if (!normalization_method %in% c("LogNormalize", "SCT")) {
    log_message(
      "{.pkg {method_label}} require {.arg normalization_method} to be one of {.val {c('LogNormalize', 'SCT')}}",
      message_type = "error"
    )
  }

  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  set.seed(seed)
  validate_integration_input_cells(srt_list, srt_merge)

  srt_merge_raw <- srt_merge
  if (!is.null(srt_list)) {
    if (
      !inherits(srt_list, "list") ||
        any(sapply(srt_list, function(x) !inherits(x, "Seurat")))
    ) {
      log_message(
        "{.arg srt_list} is not a list of {.cls Seurat}",
        message_type = "error"
      )
    }
    which_less_2 <- which(sapply(srt_list, ncol) < 2)
    if (length(which_less_2) > 0) {
      log_message(
        "{.cls Seurat} in {.arg srt_list} contain less than 2 cells. Index: {.val {which_less_2}}",
        message_type = "error"
      )
    }
    default_assays <- unique(sapply(srt_list, SeuratObject::DefaultAssay))
    if (is.null(assay)) {
      if (length(default_assays) != 1) {
        log_message(
          "Default assay of {.cls Seurat} objects in {.arg srt_list} is inconsistent",
          message_type = "error"
        )
      }
      assay <- default_assays[[1]]
    }
    if (length(batch) == length(srt_list)) {
      srt_list_tmp <- list()
      for (bat in unique(batch)) {
        srt_list_tmp[[bat]] <- Reduce(merge, srt_list[batch == bat])
      }
      srt_list <- srt_list_tmp
      batch_colname <- ".seurat5_batch"
      for (i in seq_along(srt_list)) {
        srt_list[[i]][[batch_colname]] <- names(srt_list)[i]
      }
      batch <- batch_colname
    }
    log_message(
      "Merge {.arg srt_list} into a single {.cls Seurat} object",
      verbose = verbose
    )
    srt_merge <- Reduce(merge, srt_list)
  } else {
    assay <- assay %||% SeuratObject::DefaultAssay(srt_merge)
  }

  if (length(batch) != 1 || !batch %in% colnames(srt_merge@meta.data)) {
    log_message(
      "{.arg batch} must be a single column name present in meta.data",
      message_type = "error"
    )
  }
  if (!is.factor(srt_merge[[batch, drop = TRUE]])) {
    srt_merge[[batch]] <- factor(
      srt_merge[[batch, drop = TRUE]],
      levels = unique(srt_merge[[batch, drop = TRUE]])
    )
  }

  if (!inherits(Seurat::GetAssay(srt_merge, assay = assay), "Assay5")) {
    log_message(
      "{.pkg {method_label}} requires an {.cls Assay5} (RNA) assay",
      message_type = "error"
    )
  }

  srt_integrated <- srt_merge

  if (identical(normalization_method, "LogNormalize")) {
    SeuratObject::DefaultAssay(srt_integrated) <- assay
    assay_use <- assay

    srt_integrated <- disk_join_seurat_layers(srt_integrated, assay = assay)
    if ("scale.data" %in% SeuratObject::Layers(srt_integrated[[assay]])) {
      srt_integrated[[assay]]$scale.data <- NULL
    }
    srt_integrated[[assay]] <- split(
      x = srt_integrated[[assay]],
      f = srt_integrated[[batch, drop = TRUE]]
    )

    data_layers <- SeuratObject::Layers(
      srt_integrated[[assay]],
      search = "data"
    )
    if (is.null(do_normalization)) {
      if (length(data_layers) == 0) {
        do_normalization <- TRUE
      } else {
        status <- suppressWarnings(
          CheckDataType(
            srt_integrated,
            layer = data_layers[[1]],
            assay = assay,
            verbose = FALSE
          )
        )
        if (identical(status, "log_normalized_counts")) {
          log_message(
            "Data appears already log-normalized. Skipping {.fn Seurat::NormalizeData}",
            verbose = verbose
          )
          do_normalization <- FALSE
        } else {
          log_message(
            "Data is {.val {status}}. Will perform {.fn Seurat::NormalizeData}",
            message_type = "warning",
            verbose = verbose
          )
          do_normalization <- TRUE
        }
      }
    }
    if (isTRUE(do_normalization)) {
      log_message(
        "Perform {.fn Seurat::NormalizeData} on split layers for Seurat v5 integration",
        verbose = verbose
      )
      srt_integrated <- NormalizeData(
        object = srt_integrated,
        assay = assay,
        normalization.method = "LogNormalize",
        verbose = FALSE
      )
    }

    if (is.null(HVF)) {
      if (
        isTRUE(do_HVF_finding) ||
          is.null(do_HVF_finding) ||
          length(SeuratObject::VariableFeatures(
            srt_integrated,
            assay = assay
          )) ==
            0
      ) {
        if (identical(HVF_source, "separate")) {
          log_message(
            "Perform {.fn Seurat::FindVariableFeatures} per batch ({.arg HVF_source = 'separate'})",
            verbose = verbose
          )
          srt_integrated <- FindVariableFeatures(
            object = srt_integrated,
            assay = assay,
            nfeatures = nHVF,
            selection.method = HVF_method,
            verbose = FALSE
          )
          HVF <- SeuratObject::VariableFeatures(
            srt_integrated,
            assay = assay,
            nfeatures = nHVF
          )
          if (HVF_min_intersection > 1) {
            hvf_layer_search <- if (identical(HVF_method, "vst")) {
              "counts"
            } else {
              "data"
            }
            per_layer_hvf <- lapply(
              SeuratObject::Layers(
                srt_integrated[[assay]],
                search = hvf_layer_search
              ),
              function(lyr) {
                SeuratObject::VariableFeatures(
                  srt_integrated[[assay]],
                  layer = lyr,
                  nfeatures = nHVF
                )
              }
            )
            hvf_freq <- table(unlist(per_layer_hvf))
            HVF <- HVF[
              HVF %in% names(hvf_freq[hvf_freq >= HVF_min_intersection])
            ]
          }
        } else {
          log_message(
            "Use global HVF from merged dataset ({.arg HVF_source = 'global'})",
            verbose = verbose
          )
          srt_global <- disk_join_seurat_layers(srt_integrated, assay = assay)
          srt_global <- FindVariableFeatures(
            object = srt_global,
            assay = assay,
            nfeatures = nHVF,
            selection.method = HVF_method,
            verbose = FALSE
          )
          HVF <- SeuratObject::VariableFeatures(srt_global, assay = assay)
          rm(srt_global)
        }
      } else {
        HVF <- SeuratObject::VariableFeatures(srt_integrated, assay = assay)
      }
    } else {
      cf <- rownames(Seurat::GetAssay(srt_integrated, assay = assay))
      HVF <- HVF[HVF %in% cf]
    }

    if (length(HVF) == 0) {
      log_message("No HVF available", message_type = "error")
    }
    log_message(
      "Number of available HVF: {.val {length(HVF)}}",
      verbose = verbose
    )

    hvf_counts <- tryCatch(
      Matrix::colSums(
        GetAssayData5(srt_integrated, layer = "counts", assay = assay)[
          HVF,
          ,
          drop = FALSE
        ]
      ),
      error = function(e) NULL
    )
    if (!is.null(hvf_counts)) {
      cell_abnormal <- names(hvf_counts)[hvf_counts == 0]
      if (length(cell_abnormal) > 0) {
        log_message(
          "Some cells do not express any HVF: {.val {cell_abnormal}}",
          message_type = "warning",
          verbose = verbose
        )
      }
    }

    scale_features <- tryCatch(
      rownames(GetAssayData5(
        srt_integrated,
        layer = "scale.data",
        assay = assay
      )),
      error = function(e) character(0)
    )
    split_assay <- if (disk_assay_has_disk(srt_integrated, assay, "data")) {
      srt_integrated[[assay]]
    }
    small_harmony <- identical(method_label, "HarmonyIntegration") &&
      !is.null(split_assay) &&
      is.null(vars_to_regress) &&
      length(HVF) * as.double(ncol(srt_integrated)) <= 2^20 &&
      !isFALSE(do_scaling)
    if (small_harmony) {
      srt_integrated <- integration_feature_input(srt_integrated, assay, HVF)
    }
    disk_skip_scale5 <- identical(method_label, "HarmonyIntegration") &&
      !is.null(split_assay) &&
      !small_harmony &&
      is.null(vars_to_regress) &&
      length(HVF) >= 2L &&
      length(HVF) <= 5000L
    if (
      !disk_skip_scale5 &&
        (isTRUE(do_scaling) ||
          (is.null(do_scaling) && any(!HVF %in% scale_features)))
    ) {
      log_message(
        "Perform {.fn Seurat::ScaleData} on split layers for Seurat v5 integration",
        verbose = verbose
      )
      srt_integrated <- ScaleData(
        object = srt_integrated,
        assay = assay,
        features = HVF,
        vars.to.regress = vars_to_regress,
        model.use = regression_model,
        verbose = FALSE
      )
    }
  } else {
    assay_use <- "SCT"
    if (
      isTRUE(do_normalization) ||
        is.null(do_normalization) ||
        !"SCT" %in% SeuratObject::Assays(srt_integrated)
    ) {
      check_r("glmGamPoi", verbose = FALSE)
      srt_integrated <- disk_join_seurat_layers(srt_integrated, assay = assay)
      srt_integrated[[assay]] <- split(
        x = srt_integrated[[assay]],
        f = srt_integrated[[batch, drop = TRUE]]
      )
      log_message(
        "Perform {.fn Seurat::SCTransform} per batch for Seurat v5 integration",
        verbose = verbose
      )
      srt_integrated <- Seurat::SCTransform(
        object = srt_integrated,
        assay = assay,
        variable.features.n = nHVF,
        vars.to.regress = vars_to_regress,
        new.assay.name = "SCT",
        verbose = FALSE
      )
    } else {
      SeuratObject::DefaultAssay(srt_integrated) <- "SCT"
    }

    if (is.null(HVF)) {
      HVF <- SeuratObject::VariableFeatures(
        srt_integrated,
        assay = "SCT",
        nfeatures = nHVF
      )
      if (HVF_min_intersection > 1) {
        sct_models <- srt_integrated[["SCT"]]@SCTModel.list
        if (length(sct_models) > 1) {
          per_batch_hvf <- lapply(sct_models, function(model) {
            fa <- Seurat::SCTResults(model, slot = "feature.attributes")
            nf <- min(nHVF, nrow(fa))
            rownames(fa)[utils::head(
              order(fa$residual_variance, decreasing = TRUE),
              nf
            )]
          })
          hvf_freq <- table(unlist(per_batch_hvf))
          HVF <- HVF[HVF %in% names(hvf_freq[hvf_freq >= HVF_min_intersection])]
        }
      }
    } else {
      cf <- rownames(Seurat::GetAssay(srt_integrated, assay = "SCT"))
      HVF <- HVF[HVF %in% cf]
    }

    model_features <- lapply(
      srt_integrated[["SCT"]]@SCTModel.list,
      function(model) {
        rownames(Seurat::SCTResults(model, slot = "feature.attributes"))
      }
    )
    HVF <- intersect(HVF, Reduce(intersect, model_features))

    scale_features <- tryCatch(
      rownames(GetAssayData5(
        srt_integrated,
        layer = "scale.data",
        assay = "SCT"
      )),
      error = function(e) character(0)
    )
    if (length(scale_features) > 0) {
      hvf_missing <- setdiff(HVF, scale_features)
      if (length(hvf_missing) > 0) {
        log_message(
          "Some HVF are absent from SCT scale.data and will be dropped: {.val {hvf_missing}}",
          message_type = "warning",
          verbose = verbose
        )
        HVF <- intersect(HVF, scale_features)
      }
    }

    if (length(HVF) == 0) {
      log_message("No HVF available", message_type = "error")
    }
    log_message(
      "Number of available HVF: {.val {length(HVF)}}",
      verbose = verbose
    )

    SeuratObject::DefaultAssay(srt_integrated) <- "SCT"
  }

  SeuratObject::VariableFeatures(
    object = srt_integrated,
    assay = assay_use
  ) <- HVF

  pca_layer <- if (
    isFALSE(do_scaling) && identical(normalization_method, "LogNormalize")
  ) {
    "data"
  } else {
    "scale.data"
  }
  log_message(
    "Perform {.pkg PCA} on split layers before {.fn Seurat::IntegrateLayers}",
    verbose = verbose
  )
  srt_integrated <- RunDimsReduction(
    srt_integrated,
    prefix = "",
    features = HVF,
    assay = assay_use,
    layer = pca_layer,
    linear_reduction = "pca",
    linear_reduction_dims = linear_reduction_dims,
    linear_reduction_params = linear_reduction_params,
    force_linear_reduction = TRUE,
    verbose = verbose,
    seed = seed
  )

  original_assay <- NULL
  if (
    identical(normalization_method, "LogNormalize") && !is.null(split_assay)
  ) {
    if ("scale.data" %in% SeuratObject::Layers(srt_integrated[[assay_use]])) {
      split_assay$scale.data <- srt_integrated[[assay_use]]$scale.data
    }
    SeuratObject::VariableFeatures(split_assay) <- HVF
    srt_integrated <- integration_replace_assay(
      srt_integrated,
      assay_use,
      split_assay
    )
    if (
      method_label %in%
        c("CCAIntegration", "RPCAIntegration", "FastMNNIntegration")
    ) {
      original_assay <- split_assay
      selected <- IntegrateLayers_params$features %||% HVF
      srt_integrated <- integration_feature_input(
        srt_integrated,
        assay_use,
        selected
      )
    }
  }
  params <- list(
    object = srt_integrated,
    method = method_fun,
    orig.reduction = "pca",
    assay = assay_use,
    features = HVF,
    new.reduction = reduction_name,
    normalization.method = normalization_method,
    verbose = FALSE
  )
  for (nm in names(IntegrateLayers_params)) {
    params[[nm]] <- IntegrateLayers_params[[nm]]
  }

  if (method_label %in% c("CCAIntegration", "RPCAIntegration")) {
    assay_obj <- Seurat::GetAssay(
      object = params[["object"]],
      assay = params[["assay"]]
    )
    if (identical(normalization_method, "SCT")) {
      group_names <- levels(assay_obj)
      group_ncells <- vapply(
        group_names,
        function(group_name) {
          length(SeuratObject::Cells(x = assay_obj, layer = group_name))
        },
        integer(1)
      )
    } else {
      group_names <- SeuratObject::Layers(
        object = params[["object"]],
        assay = params[["assay"]],
        search = "data"
      )
      group_ncells <- vapply(
        group_names,
        function(layer_name) {
          ncol(assay_obj[layer_name])
        },
        integer(1)
      )
    }
    if (length(group_ncells) == 0L) {
      log_message(
        "No integration groups available for Seurat v5 workflow",
        message_type = "error"
      )
    }

    max_dims <- min(group_ncells)
    if (identical(method_label, "CCAIntegration")) {
      max_dims <- max_dims - 1L
    }
    if (max_dims < 2L) {
      log_message(
        "At least one batch has too few cells for the selected Seurat v5 integration method",
        message_type = "error"
      )
    }

    dims_use <- params[["dims"]] %||%
      seq_len(min(30L, linear_reduction_dims, max_dims))
    dims_use <- sort(unique(as.integer(dims_use)))
    dims_use <- dims_use[!is.na(dims_use) & dims_use >= 1L]
    if (length(dims_use) == 0L) {
      log_message(
        "{.arg IntegrateLayers_params$dims} must contain positive integers",
        message_type = "error"
      )
    }
    if (max(dims_use) > max_dims) {
      log_message(
        paste(
          "{.arg IntegrateLayers_params$dims} exceeds the supported maximum",
          "{.val {max_dims}} for {.fn {method_label}}"
        ),
        message_type = "error"
      )
    }
    params[["dims"]] <- dims_use

    dims_to_integrate <- params[["dims.to.integrate"]]
    if (!is.null(dims_to_integrate)) {
      dims_to_integrate <- sort(unique(as.integer(dims_to_integrate)))
      dims_to_integrate <- dims_to_integrate[!is.na(dims_to_integrate)]
      if (!all(dims_to_integrate %in% dims_use)) {
        log_message(
          "{.arg IntegrateLayers_params$dims.to.integrate} must be a subset of {.arg IntegrateLayers_params$dims}",
          message_type = "error"
        )
      }
      params[["dims.to.integrate"]] <- dims_to_integrate
    }

    min_group_cells <- min(group_ncells)
    if (
      !is.null(params[["k.weight"]]) &&
        as.integer(params[["k.weight"]]) > min_group_cells
    ) {
      log_message(
        "{.arg IntegrateLayers_params$k.weight} exceeds the size of the smallest batch",
        message_type = "error"
      )
    }
    if (
      !is.null(params[["k.filter"]]) &&
        as.integer(params[["k.filter"]]) >= min_group_cells
    ) {
      log_message(
        "{.arg IntegrateLayers_params$k.filter} must be smaller than the smallest batch size",
        message_type = "error"
      )
    }
  } else {
    params[["normalization.method"]] <- NULL
  }

  log_message(
    "Perform {.pkg Seurat v5} integration with {.fn {method_label}}",
    verbose = verbose
  )
  if (method_label %in% c("CCAIntegration", "RPCAIntegration")) {
    check_r("future", verbose = FALSE)
    old_future_plan <- future::plan()
    old_future_max_size <- getOption("future.globals.maxSize")
    on.exit(future::plan(old_future_plan), add = TRUE)
    on.exit(options(future.globals.maxSize = old_future_max_size), add = TRUE)
    future::plan(future::sequential)
    options(future.globals.maxSize = Inf)
  }
  srt_integrated <- invoke_fun(Seurat::IntegrateLayers, params)
  if (!is.null(original_assay)) {
    srt_integrated <- integration_replace_assay(
      srt_integrated,
      assay_use,
      original_assay
    )
  }

  if (identical(normalization_method, "LogNormalize")) {
    srt_integrated <- disk_join_seurat_layers(
      srt_integrated,
      assay = assay_use
    )
  }

  dims_for_downstream <- if (!is.null(dims_use_override)) {
    dims_use_override
  } else if (method_label %in% c("FastMNNIntegration", "scVIIntegration")) {
    seq_len(ncol(SeuratObject::Embeddings(srt_integrated, reduction_name)))
  } else {
    resolve_linear_dims_use(
      srt = srt_integrated,
      reduction = reduction_name,
      linear_reduction_dims_use = linear_reduction_dims_use,
      normalization_method = normalization_method,
      reduction_method = "pca",
      verbose = verbose
    )
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = gsub("_$", "", graph_prefix),
    HVF = HVF,
    reduction = reduction_name,
    dims_use = dims_for_downstream,
    graph_prefix = graph_prefix,
    graph_snn = graph_snn,
    cluster_colname = cluster_colname,
    hvf_key = misc_hvf_key,
    append_pattern = paste0(assay, "|", append_tag, "|Default_reduction"),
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
    join_raw_assay5 = TRUE,
    restore_after_append = TRUE,
    seed = seed,
    verbose = verbose
  )
}
