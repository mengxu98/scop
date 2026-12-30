#' @title Scanorama integration function
#'
#' @inheritParams RunIntegration
#' @param Scanorama_dims_use Dimensions returned by Scanorama that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param return_corrected Whether to return the corrected data.
#' @param Scanorama_params Named arguments for Scanorama integration or
#' correction. Its seed defaults to the workflow seed. Input matrices and
#' output format are set by the workflow.
#'
#' @export
Scanorama_integrate <- function(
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
  Scanorama_dims_use = NULL,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  return_corrected = FALSE,
  Scanorama_params = list(),
  verbose = TRUE,
  seed = 11
) {
  validate_named_param_list(
    Scanorama_params,
    "Scanorama_params",
    require_list = TRUE
  )
  reserved <- intersect(
    names(Scanorama_params),
    c("datasets_full", "genes_list", "return_dimred", "return_dense")
  )
  if (length(reserved)) {
    stop(
      "Reserved Scanorama arguments: ",
      paste(reserved, collapse = ", "),
      call. = FALSE
    )
  }
  Scanorama_params$seed <- validate_scalar_integer(
    Scanorama_params[["seed"]] %||% seed,
    "seed",
    minimum = 0L,
    message = "must be a non-negative integer"
  )
  for (key in intersect(
    c("dimred", "knn", "batch_size", "sketch_max", "hvg"),
    names(Scanorama_params)
  )) {
    if (!is.null(Scanorama_params[[key]])) {
      Scanorama_params[[key]] <- validate_scalar_integer(
        Scanorama_params[[key]],
        key
      )
    }
  }
  PrepareEnv(modules = "scanorama")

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
      "'nonlinear_reduction' must be one of ",
      paste(nonlinear_reductions, collapse = ", "),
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

  check_python(c("scanorama", "scipy"), verbose = verbose)
  scanorama <- reticulate::import("scanorama")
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
    vars_to_regress = vars_to_regress,
    verbose = verbose,
    seed = seed
  )
  srt_list <- checked[["srt_list"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]
  srt_integrated <- Reduce(merge, srt_list)

  log_message("Perform {.pkg Scanorama} integration", verbose = verbose)
  csr <- reticulate::import("scipy.sparse", convert = FALSE)$csr_matrix
  cells <- unlist(lapply(srt_list, colnames), use.names = FALSE)
  datasets <- lapply(unname(srt_list), function(x) {
    expression <- GetAssayData5(
      object = x,
      layer = "data",
      assay = SeuratObject::DefaultAssay(x)
    )
    csr(python_cells_by_features(expression[HVF, colnames(x), drop = FALSE]))
  })
  params <- utils::modifyList(
    list(
      datasets_full = datasets,
      genes_list = rep(list(HVF), length(datasets)),
      verbose = FALSE
    ),
    Scanorama_params
  )
  if (isTRUE(return_corrected)) {
    params$return_dimred <- TRUE
    params$return_dense <- FALSE
    integrated <- invoke_fun(scanorama$correct, params)
    corrected <- methods::as(
      Matrix::t(do.call(rbind, integrated[[2]])),
      "CsparseMatrix"
    )
    genes <- as.character(integrated[[3]])
    if (anyDuplicated(genes) || !length(genes) || !all(genes %in% HVF)) {
      stop("Scanorama returned unknown or duplicated features.", call. = FALSE)
    }
    dimnames(corrected) <- list(genes, cells)
    srt_integrated[["Scanoramacorrected"]] <- CreateAssayObject(
      data = corrected
    )
    SeuratObject::VariableFeatures(srt_integrated[[
      "Scanoramacorrected"
    ]]) <- genes
  } else {
    integrated <- invoke_fun(scanorama$integrate, params)
  }
  dim_reduction <- do.call(rbind, integrated[[1]])
  dimnames(dim_reduction) <- list(
    cells,
    paste0("Scanorama_", seq_len(ncol(dim_reduction)))
  )
  srt_integrated[["Scanorama"]] <- CreateDimReducObject(
    embeddings = dim_reduction,
    key = "Scanorama_",
    assay = SeuratObject::DefaultAssay(srt_integrated)
  )

  if (is.null(Scanorama_dims_use)) {
    Scanorama_dims_use <- 1:ncol(srt_integrated[["Scanorama"]]@cell.embeddings)
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = "Scanorama",
    HVF = HVF,
    reduction = "Scanorama",
    dims_use = Scanorama_dims_use,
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
