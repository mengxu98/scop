#' @title Seurat integration function
#'
#' @inheritParams RunIntegration
#' @param FindIntegrationAnchors_params A list of parameters for the Seurat::FindIntegrationAnchors function.
#' @param IntegrateData_params A list of parameters for the Seurat::IntegrateData function.
#' @param IntegrateEmbeddings_params A list of parameters for the Seurat::IntegrateEmbeddings function.
#' @export
Seurat_integrate <- function(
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
  FindIntegrationAnchors_params = list(),
  IntegrateData_params = list(),
  IntegrateEmbeddings_params = list(),
  verbose = TRUE,
  seed = 11
) {
  if (normalization_method == "TFIDF") {
    check_r("Signac", verbose = FALSE)
  }

  linear_reduction <- resolve_integration_linear_reduction(
    linear_reduction,
    srt_merge,
    verbose = verbose,
    reduc_test = c("pca", "ica", "svd", "nmf", "mds", "glmpca")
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
    seed = seed,
    list_verbose = TRUE,
    merge_list = normalization_method == "TFIDF"
  )
  srt_merge <- checked[["srt_merge"]]
  srt_list <- checked[["srt_list"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]

  reduction_key <- FindIntegrationAnchors_params[["reduction"]]
  if (!is.null(reduction_key) && normalization_method != "TFIDF") {
    reduction_key <- tolower(
      gsub("[^a-z]", "", as.character(reduction_key)[1L], perl = TRUE)
    )
    if (reduction_key %in% c("cca", "ccaintegration")) {
      FindIntegrationAnchors_params[["reduction"]] <- "cca"
    } else if (reduction_key %in% c("rpca", "rpcaintegration")) {
      FindIntegrationAnchors_params[["reduction"]] <- "rpca"
    }
  }

  if (min(sapply(srt_list, ncol)) < 50) {
    log_message(
      "The cell count in some batches is lower than 50, which may not be suitable for the current integration method",
      message_type = "warning"
    )
    if (interactive()) {
      answer <- utils::askYesNo("Are you sure to continue?", default = FALSE)
      if (isFALSE(answer)) {
        return(srt_merge)
      }
    } else {
      log_message(
        "Non-interactive session detected. Continue integration after warning",
        message_type = "warning"
      )
    }
  }

  if (normalization_method == "TFIDF") {
    log_message(
      "{.arg normalization_method} is {.val TFIDF}. Use {.pkg rlsi} integration workflow..."
    )
    do_scaling <- FALSE
    linear_reduction <- "svd"
    FindIntegrationAnchors_params[["reduction"]] <- "rlsi"
    if (is.null(FindIntegrationAnchors_params[["dims"]])) {
      max_anchor_dim <- min(
        linear_reduction_dims,
        30,
        min(sapply(srt_list, ncol)) - 1L
      )
      FindIntegrationAnchors_params[["dims"]] <- if (max_anchor_dim >= 2) {
        2:max_anchor_dim
      } else {
        1L
      }
    }
    srt_merge <- NormalizeData(
      normalization.method = "TFIDF",
      object = srt_merge,
      assay = SeuratObject::DefaultAssay(srt_merge),
      verbose = FALSE
    )
    srt_merge <- RunDimsReduction(
      srt_merge,
      prefix = "",
      features = HVF,
      assay = SeuratObject::DefaultAssay(srt_merge),
      linear_reduction = "svd",
      linear_reduction_dims = linear_reduction_dims,
      linear_reduction_params = linear_reduction_params,
      force_linear_reduction = force_linear_reduction,
      verbose = verbose,
      seed = seed
    )
    srt_merge[["lsi"]] <- srt_merge[["svd"]]
    for (i in seq_along(srt_list)) {
      srt <- srt_list[[i]]
      log_message(
        "Perform {.pkg svd} linear dimension reduction on {.val {i}} of {.arg srt_list}"
      )
      srt <- RunDimsReduction(
        srt,
        prefix = "",
        features = HVF,
        assay = SeuratObject::DefaultAssay(srt),
        linear_reduction = "svd",
        linear_reduction_dims = linear_reduction_dims,
        linear_reduction_params = linear_reduction_params,
        force_linear_reduction = force_linear_reduction,
        verbose = verbose,
        seed = seed
      )
      srt[["lsi"]] <- srt[["svd"]]
      srt_list[[i]] <- srt
    }
  }

  if (isTRUE(FindIntegrationAnchors_params[["reduction"]] == "rpca")) {
    log_message("Use {.pkg rpca} integration workflow...")
    for (i in seq_along(srt_list)) {
      srt <- srt_list[[i]]
      if (
        should_scale_integration_data(
          srt,
          HVF,
          do_scaling,
          linear_reduction = "pca",
          vars_to_regress = vars_to_regress
        )
      ) {
        log_message(
          "Perform {.fn Seurat::ScaleData} on {.arg srt}"
        )
        srt <- ScaleData(
          object = srt,
          assay = SeuratObject::DefaultAssay(srt),
          features = HVF,
          vars.to.regress = vars_to_regress,
          model.use = regression_model,
          verbose = FALSE
        )
      }
      log_message(
        "Perform {.pkg pca} linear dimension reduction on {.val {i}} of {.arg srt_list}"
      )
      srt <- RunDimsReduction(
        srt,
        prefix = "",
        features = HVF,
        assay = SeuratObject::DefaultAssay(srt),
        linear_reduction = "pca",
        linear_reduction_dims = linear_reduction_dims,
        linear_reduction_params = linear_reduction_params,
        force_linear_reduction = force_linear_reduction,
        verbose = verbose,
        seed = seed
      )
      srt_list[[i]] <- srt
    }
  }

  if (is.null(names(srt_list))) {
    names(srt_list) <- paste0("srt_", seq_along(srt_list))
  }

  if (normalization_method %in% c("LogNormalize", "SCT")) {
    log_message("Perform FindIntegrationAnchors")
    params1 <- list(
      object.list = srt_list,
      normalization.method = normalization_method,
      anchor.features = HVF,
      verbose = FALSE
    )
    for (nm in names(FindIntegrationAnchors_params)) {
      params1[[nm]] <- FindIntegrationAnchors_params[[nm]]
    }
    disk_source <- NULL
    if (
      identical(normalization_method, "LogNormalize") &&
        any(vapply(params1$object.list, disk_assay_has_disk, logical(1L)))
    ) {
      active <- SeuratObject::DefaultAssay(params1$object.list[[1L]])
      disk_source <- srt_merge %||% Reduce(merge, params1$object.list)
      selected <- union(
        params1$anchor.features,
        IntegrateData_params$features.to.integrate %||% HVF
      )
      if (is.numeric(params1$anchor.features)) {
        selected <- rownames(disk_source[[active]])
      }
      params1$object.list <- lapply(
        params1$object.list,
        integration_feature_input,
        assay = active,
        features = selected
      )
    }
    srt_anchors <- invoke_fun(
      "FindIntegrationAnchors",
      params1,
      .env = asNamespace("Seurat")
    )

    log_message("Perform {.pkg Seurat} integration")
    params2 <- list(
      anchorset = srt_anchors,
      new.assay.name = "Seuratcorrected",
      normalization.method = normalization_method,
      features.to.integrate = HVF,
      verbose = FALSE
    )
    for (nm in names(IntegrateData_params)) {
      params2[[nm]] <- IntegrateData_params[[nm]]
    }
    source_merged <- NULL
    restore_assays <- character()
    if (identical(params2$normalization.method, "SCT")) {
      sct_names <- vapply(
        params2$anchorset@object.list,
        SeuratObject::DefaultAssay,
        character(1)
      )
      models <- lapply(seq_along(sct_names), function(i) {
        params2$anchorset@object.list[[i]][[sct_names[[i]]]]@SCTModel.list
      })
      if (any(lengths(models) > 1L)) {
        model_features <- lapply(models, function(model_list) {
          Reduce(
            intersect,
            lapply(model_list, function(model) {
              rownames(Seurat::SCTResults(model, slot = "feature.attributes"))
            })
          )
        })
        integration_features <- params2$features.to.integrate %||%
          params2$features %||%
          params2$anchorset@anchor.features
        params2$features.to.integrate <- intersect(
          integration_features,
          Reduce(intersect, model_features)
        )
        if (length(params2$features.to.integrate) == 0L) {
          log_message(
            "No integration features available in every SCT model",
            message_type = "error"
          )
        }
        sources <- params2$anchorset@object.list
        needed <- union(
          params2$features.to.integrate,
          union(params2$features, params2$anchorset@anchor.features)
        )
        restore_assays <- unique(sct_names)
        for (i in seq_along(sct_names)) {
          object <- params2$anchorset@object.list[[i]]
          umi_names <- unique(unlist(
            Seurat::SCTResults(object[[sct_names[[i]]]], slot = "umi.assay"),
            use.names = FALSE
          ))
          restore_assays <- union(restore_assays, umi_names)
          for (umi_assay in umi_names) {
            object <- sct_umi_input(object, umi_assay, needed)
          }
          object <- get_sct_residuals(
            object,
            features = params2$features.to.integrate,
            assay = sct_names[[i]]
          )
          sources[[i]][[sct_names[[i]]]] <- object[[sct_names[[i]]]]
          model_sizes <- vapply(
            models[[i]],
            function(model) nrow(model@cell.attributes),
            integer(1)
          )
          object[[sct_names[[i]]]]@SCTModel.list <- models[[i]][which.max(
            model_sizes
          )]
          params2$anchorset@object.list[[i]] <- object
        }
        source_merged <- merge(sources[[1L]], y = sources[-1L])
        rm(sources)
      }
    }
    integration_started <- Sys.time()
    srt_integrated <- invoke_fun(
      "IntegrateData",
      params2,
      .env = asNamespace("Seurat")
    )
    integration_command <- srt_integrated@commands[["withCallingHandlers"]]
    if (
      !is.null(integration_command) &&
        isTRUE(integration_command@time.stamp >= integration_started) &&
        identical(
          integration_command@params$new.assay.name,
          params2$new.assay.name
        )
    ) {
      integration_command@name <- "IntegrateData"
      command_args <- stats::setNames(
        lapply(names(params2), as.name),
        names(params2)
      )
      integration_command@call.string <- deparse(as.call(c(
        list(as.name("IntegrateData")),
        command_args
      )))
      srt_integrated@commands[["withCallingHandlers"]] <- NULL
      srt_integrated[["IntegrateData"]] <- integration_command
    }
    if (!is.null(disk_source)) {
      srt_integrated[[active]] <- disk_source[[active]]
    }
    if (!is.null(source_merged)) {
      for (assay_name in restore_assays) {
        srt_integrated[[assay_name]] <- source_merged[[assay_name]]
      }
    }

    SeuratObject::DefaultAssay(srt_integrated) <- "Seuratcorrected"
    SeuratObject::VariableFeatures(srt_integrated[["Seuratcorrected"]]) <- HVF

    if (should_scale_integration_data(srt_integrated, HVF, do_scaling)) {
      log_message("Perform ScaleData on {.arg srt_integrated}")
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
      "Perform {.val {linear_reduction}} linear dimension reduction"
    )
    srt_integrated <- RunDimsReduction(
      srt_integrated,
      prefix = "Seurat",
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
      linear_reduction_dims_use <- srt_integrated@reductions[[paste0(
        "Seurat",
        linear_reduction
      )]]@misc[["dims_estimate"]] %||%
        1:linear_reduction_dims
    }
  } else if (normalization_method == "TFIDF") {
    log_message(
      "Perform {.fn FindIntegrationAnchors} with {.arg reduction = rlsi}"
    )
    params1 <- list(
      object.list = srt_list,
      normalization.method = "LogNormalize",
      anchor.features = HVF,
      reduction = "rlsi",
      verbose = FALSE
    )
    for (nm in names(FindIntegrationAnchors_params)) {
      params1[[nm]] <- FindIntegrationAnchors_params[[nm]]
    }
    srt_anchors <- invoke_fun(
      "FindIntegrationAnchors",
      params1,
      .env = asNamespace("Seurat")
    )

    log_message("Perform {.pkg Seurat} integration")
    params2 <- list(
      anchorset = srt_anchors,
      reductions = srt_merge[["lsi"]],
      new.reduction.name = "Seuratlsi",
      verbose = FALSE
    )
    for (nm in names(IntegrateEmbeddings_params)) {
      params2[[nm]] <- IntegrateEmbeddings_params[[nm]]
    }
    srt_integrated <- invoke_fun(Seurat::IntegrateEmbeddings, params2)

    if (is.null(linear_reduction_dims_use)) {
      linear_reduction_dims_use <- 2:max(srt_integrated@reductions[[paste0(
        "Seurat",
        linear_reduction
      )]]@misc[["dims_estimate"]]) %||%
        2:linear_reduction_dims
    }
    linear_reduction <- "lsi"
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "Seurat",
    HVF = HVF,
    reduction = paste0("Seurat", linear_reduction),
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
