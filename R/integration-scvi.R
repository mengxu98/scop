#' @title ScVI integration function
#'
#' @inheritParams RunIntegration
#' @param scVI_dims_use Dimensions returned by scVI that will be utilized for downstream cell cluster finding and nonlinear reduction.
#' If set to NULL, all the returned dimensions will be used by default.
#' @param model A string indicating the scVI model to be used.
#' Options are "SCVI", "PEAKVI", and "POISSONVI".
#' @param SCVI_params A list of parameters for the SCVI model.
#' @param PEAKVI_params A list of parameters for the PEAKVI model.
#' @param POISSONVI_params A list of parameters for the POISSONVI model.
#' @param train_params A named list of arguments for the model training method.
#'   Supply JSON-compatible model and training parameters. Training runs in a
#'   separate Python process and takes counts in the original cell order.
#' @param cores An integer setting the number of threads for `scVI`.
#' @export
#' @examples
#' \dontrun{
#' data("pbmcmultiome_sub", package = "scop")
#' pbmcmultiome_sub$batch <- rep(c("batch1", "batch2"), length.out = ncol(pbmcmultiome_sub))
#' pbmcmultiome_sub <- scVI_integrate(
#'   srt_merge = pbmcmultiome_sub,
#'   batch = "batch",
#'   assay = "peaks",
#'   model = "PEAKVI",
#'   train_params = list(max_epochs = 2L)
#' )
#' pbmcmultiome_sub <- scVI_integrate(
#'   srt_merge = pbmcmultiome_sub,
#'   batch = "batch",
#'   assay = "peaks",
#'   model = "POISSONVI",
#'   train_params = list(max_epochs = 2L)
#' )
#' }
scVI_integrate <- function(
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
  model = "SCVI",
  SCVI_params = list(),
  PEAKVI_params = list(),
  POISSONVI_params = list(),
  train_params = list(),
  cores = 1,
  verbose = TRUE,
  seed = 11
) {
  model <- toupper(model)
  if (!model %in% c("SCVI", "PEAKVI", "POISSONVI")) {
    log_message(
      "{.arg model} must be one of {.val {c('SCVI', 'PEAKVI', 'POISSONVI')}}",
      message_type = "error"
    )
  }
  validate_nonlinear_reductions(nonlinear_reduction)
  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  envname <- runner_prepare_env(
    "scvi",
    scvi_runtime_requirements(),
    verbose = verbose
  )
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
    verbose = verbose,
    seed = seed,
    list_verbose = TRUE
  )
  srt_merge <- checked[["srt_merge"]]
  HVF <- checked[["HVF"]]
  assay <- checked[["assay"]]
  if (
    identical(model, "PEAKVI") &&
      !inherits(srt_merge[[assay]], "ChromatinAssay")
  ) {
    log_message(
      "{.arg model = 'PEAKVI'} requires {.cls ChromatinAssay}",
      message_type = "error"
    )
  }
  if (
    identical(model, "POISSONVI") &&
      !inherits(srt_merge[[assay]], "ChromatinAssay")
  ) {
    log_message(
      "{.arg model = 'POISSONVI'} requires {.cls ChromatinAssay}",
      message_type = "error"
    )
  }

  reduction_name <- switch(
    model,
    SCVI = "scVI",
    PEAKVI = "PeakVI",
    POISSONVI = "PoissonVI"
  )
  reduction_key <- paste0(reduction_name, "_")
  graph_prefix <- reduction_key
  graph_snn <- paste0(reduction_name, "_SNN")
  cluster_colname <- paste0(reduction_name, "clusters")
  hvf_key <- paste0(reduction_name, "_HVF")
  append_tag <- reduction_name

  counts <- GetAssayData5(
    srt_merge,
    assay = assay,
    layer = "counts",
    features = HVF
  )
  if (!setequal(colnames(counts), colnames(srt_merge))) {
    stop("scVI requires counts for every input cell.", call. = FALSE)
  }
  model_params <- switch(
    model,
    SCVI = SCVI_params,
    PEAKVI = PEAKVI_params,
    POISSONVI = POISSONVI_params
  )
  cells <- colnames(counts)
  batches <- if (!is.null(srt_list) && length(batch) == length(srt_list)) {
    scvi_batch_frame(lapply(srt_list, colnames), as.character(batch), cells)
  } else {
    data.frame(batch = srt_merge[[]][cells, batch], row.names = cells)
  }
  result <- scvi_fit(
    counts,
    batches,
    model,
    model_params,
    train_params,
    seed = seed,
    cores = cores,
    corrected = model == "SCVI",
    envname = envname
  )
  srt_integrated <- srt_merge
  srt_merge <- NULL
  if (model == "SCVI") {
    srt_integrated[["scVIcorrected"]] <- SeuratObject::CreateAssayObject(
      data = result$corrected[HVF, colnames(srt_integrated), drop = FALSE]
    )
    SeuratObject::VariableFeatures(srt_integrated[["scVIcorrected"]]) <- HVF
  }
  latent <- result$latent[colnames(srt_integrated), , drop = FALSE]
  colnames(latent) <- paste0(reduction_key, seq_len(ncol(latent)))
  srt_integrated[[reduction_name]] <- CreateDimReducObject(
    embeddings = latent,
    key = reduction_key,
    assay = assay
  )
  if (is.null(scVI_dims_use)) {
    scVI_dims_use <- 1:ncol(srt_integrated[[reduction_name]]@cell.embeddings)
  }

  finalize_integration_workflow(
    srt_integrated = srt_integrated,
    srt_merge_raw = srt_merge_raw,
    assay = assay,
    prefix = reduction_name,
    HVF = HVF,
    reduction = reduction_name,
    dims_use = scVI_dims_use,
    graph_prefix = graph_prefix,
    graph_snn = graph_snn,
    cluster_colname = cluster_colname,
    hvf_key = hvf_key,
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
    seed = seed,
    verbose = verbose
  )
}

scvi_layer_batches <- function(object, layers, cells) {
  if (inherits(object, "SCTAssay")) {
    layers <- levels(object)
  }
  members <- lapply(layers, function(layer) {
    SeuratObject::Cells(object, layer = layer)
  })
  scvi_batch_frame(members, layers, cells)
}

scvi_batch_frame <- function(members, labels, cells) {
  ids <- unlist(members, use.names = FALSE)
  if (
    length(labels) != length(members) ||
      length(unique(labels)) < 2L ||
      anyNA(labels) ||
      any(!nzchar(labels)) ||
      any(!lengths(members)) ||
      anyDuplicated(ids) ||
      anyDuplicated(cells) ||
      anyNA(cells) ||
      any(!nzchar(cells)) ||
      !setequal(ids, cells)
  ) {
    stop(
      "scVI requires each count column to belong to exactly one integration layer.",
      call. = FALSE
    )
  }
  data.frame(
    batch = rep(labels, lengths(members))[match(cells, ids)],
    row.names = cells
  )
}

scvi_request <- function(
  model,
  model_params,
  train_params,
  seed,
  cores,
  corrected = FALSE
) {
  validate_named_param_list(model_params, "model_params", require_list = TRUE)
  validate_named_param_list(train_params, "train_params", require_list = TRUE)
  if ("adata" %in% names(model_params)) {
    stop("scVI reserves adata for input counts.", call. = FALSE)
  }
  list(
    model = model,
    model_params = model_params,
    train_params = train_params,
    seed = validate_scalar_integer(
      seed,
      "seed",
      minimum = 0L,
      message = "must be a non-negative integer"
    ),
    cores = if (!is.null(cores)) validate_scalar_integer(cores, "cores"),
    corrected = corrected
  )
}

scvi_fit <- function(
  counts,
  batches,
  model,
  model_params,
  train_params,
  seed,
  cores = NULL,
  corrected = FALSE,
  envname = NULL
) {
  settings <- scvi_request(
    model,
    model_params,
    train_params,
    seed,
    cores,
    corrected
  )
  if (
    is.null(colnames(counts)) ||
      anyNA(colnames(counts)) ||
      anyDuplicated(colnames(counts)) ||
      is.null(rownames(counts)) ||
      anyNA(rownames(counts)) ||
      anyDuplicated(rownames(counts)) ||
      any(!nzchar(colnames(counts))) ||
      any(!nzchar(rownames(counts))) ||
      !is.data.frame(batches) ||
      !identical(names(batches), "batch") ||
      !identical(rownames(batches), colnames(counts)) ||
      anyNA(batches$batch) ||
      any(!nzchar(as.character(batches$batch)))
  ) {
    stop(
      "scVI requires distinct features and cells with aligned batch labels.",
      call. = FALSE
    )
  }
  workdir <- tempfile("scvi_")
  dir.create(workdir, mode = "0700")
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  disk_write_h5ad_from_disk(
    counts,
    file.path(workdir, "counts.h5ad"),
    obs_df = batches
  )
  runner_write_json(settings, file.path(workdir, "request.json"))
  runner_run_process(
    conda_python(envname = envname),
    c(runner_script_path("runner_io.py", "scVI"), "scVI"),
    workdir,
    env = runner_python_env(workdir, settings$seed)
  )
  latent <- runner_read_numeric_csv(
    file.path(workdir, "latent.csv"),
    "latent representation",
    "scVI"
  )
  if (
    any(!is.finite(latent)) ||
      !setequal(rownames(latent), colnames(counts)) ||
      (!is.null(model_params[["n_latent"]]) &&
        ncol(latent) != model_params[["n_latent"]])
  ) {
    stop("scVI returned a misaligned latent representation.", call. = FALSE)
  }
  result <- list(latent = latent[colnames(counts), , drop = FALSE])
  if (corrected) {
    handle <- get_namespace_fun("hdf5r", "H5File")$new(
      file.path(workdir, "expression.h5"),
      mode = "r"
    )
    on.exit(handle$close_all(), add = TRUE, after = FALSE)
    expression <- handle[["expression"]]$read(drop = FALSE)
    if (
      !identical(dim(expression), dim(counts)) ||
        any(!is.finite(expression)) ||
        any(expression < 0)
    ) {
      stop("scVI returned invalid normalized expression.", call. = FALSE)
    }
    dimnames(expression) <- dimnames(counts)
    result$corrected <- expression
  }
  result
}
