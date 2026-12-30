#' @title MultiMAP integration function
#'
#' @inheritParams RunIntegration
#' @param gene_activity_assay Name of the gene activity assay used to provide
#' a shared feature space for RNA-ATAC integration. If it is absent,
#'   Signac needs indexed fragments and an annotation. Supply a separate
#'   measured or computed activity assay for data without fragments.
#'   The hdf5r package writes sparse inputs for a separate Python process.
#' @param MultiMAP_params A list of parameters passed to `MultiMAP::Integration`.
#' The following keys are managed internally and should not be supplied:
#' `"adatas"`, `"use_reps"`, `"embedding"`, and `"seed"`.
#'
#' @export
#' @examples
#' \dontrun{
#' data("pbmcmultiome_sub", package = "scop")
#' pbmcmultiome_sub$batch <- rep(c("batch1", "batch2"), length.out = ncol(pbmcmultiome_sub))
#' pbmcmultiome_sub <- MultiMAP_integrate(
#'   srt_merge = pbmcmultiome_sub,
#'   batch = "batch",
#'   linear_reduction_dims = 20,
#'   linear_reduction_dims_use = 1:10
#' )
#' }
MultiMAP_integrate <- function(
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
  gene_activity_assay = "ACTIVITY",
  MultiMAP_params = list(),
  verbose = TRUE,
  seed = 11
) {
  if (!is.list(MultiMAP_params)) {
    log_message(
      "{.arg MultiMAP_params} must be a list",
      message_type = "error"
    )
  }
  reserved_multimap_params <- c("adatas", "use_reps", "embedding", "seed")
  invalid_multimap_params <- intersect(
    names(MultiMAP_params),
    reserved_multimap_params
  )
  if (length(invalid_multimap_params) > 0) {
    log_message(
      "{.arg MultiMAP_params} contains reserved keys managed by {.fn MultiMAP_integrate}: {.val {invalid_multimap_params}}",
      message_type = "error"
    )
  }

  cluster_algorithm_index <- resolve_cluster_algorithm_index(cluster_algorithm)

  seed <- validate_scalar_integer(
    seed,
    "seed",
    minimum = 0L,
    message = "must be a non-negative integer"
  )
  set.seed(seed)
  if (is.null(srt_merge) && is.null(srt_list)) {
    log_message(
      "{.arg srt_list} or {.arg srt_merge} must be provided",
      message_type = "error"
    )
  }
  if (!is.null(srt_list)) {
    srt_merge <- Reduce(merge, srt_list)
  }
  srt_merge_raw <- srt_merge

  assay_pair <- wnn_assays(
    srt = srt_merge,
    assay = assay
  )
  rna_assay <- assay_pair[["rna"]]
  atac_assay <- assay_pair[["atac"]]
  rna_prefix <- resolve_assay_prefix(srt = srt_merge, assay = rna_assay)
  atac_prefix <- resolve_assay_prefix(srt = srt_merge, assay = atac_assay)

  check_r("hdf5r", install = FALSE, strict = TRUE, verbose = FALSE)
  envname <- runner_prepare_env(
    "multimap",
    c("multimap", "scanpy"),
    verbose = verbose
  )

  srt_merge <- atac_add_activity(
    srt = srt_merge,
    assay = atac_assay,
    gene_activity_assay = gene_activity_assay,
    verbose = verbose
  )

  srt_merge <- RunStandardWorkflow(
    object = srt_merge,
    prefix = "Standard",
    assay = c(rna_assay, atac_assay),
    do_normalization = do_normalization,
    normalization_method = normalization_method,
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
    verbose = verbose,
    seed = seed
  )

  rna_reduction <- paste0(rna_prefix, "pca")
  atac_reduction <- paste0(atac_prefix, "lsi")
  if (
    !all(
      c(rna_reduction, atac_reduction) %in% SeuratObject::Reductions(srt_merge)
    )
  ) {
    log_message(
      "MultiMAP requires reductions {.val {c(rna_reduction, atac_reduction)}}",
      message_type = "error"
    )
  }

  rna_hvf <- SeuratObject::VariableFeatures(srt_merge, assay = rna_assay)
  if (length(rna_hvf) == 0) {
    rna_hvf <- SeuratObject::VariableFeatures(srt_merge[[rna_assay]])
  }
  shared_features <- intersect(
    rna_hvf,
    rownames(srt_merge[[gene_activity_assay]])
  )
  if (length(shared_features) < 50) {
    shared_features <- intersect(
      rownames(srt_merge[[rna_assay]]),
      rownames(srt_merge[[gene_activity_assay]])
    )
  }
  if (length(shared_features) < 50) {
    log_message(
      "Need at least 50 shared RNA/gene-activity features for {.pkg MultiMAP}",
      message_type = "error"
    )
  }

  rna <- paired_integration_input(
    srt_merge,
    rna_assay,
    rna_reduction,
    "RNA",
    shared_features
  )
  atac <- paired_integration_input(
    srt_merge,
    gene_activity_assay,
    atac_reduction,
    "ATAC",
    shared_features
  )
  multimap_params <- MultiMAP_params
  multimap_params[["seed"]] <- as.integer(seed)
  multimap_params[["n_components"]] <- multimap_params[["n_components"]] %||%
    as.integer(max(10L, nonlinear_reduction_dims))
  embed_mean <- paired_integration_run(
    "MultiMAP",
    rna,
    atac,
    multimap_params,
    envname
  )$embedding

  srt_merge[["MultiMAP"]] <- CreateDimReducObject(
    embeddings = embed_mean,
    key = "MultiMAP_",
    assay = rna_assay
  )
  dims_use <- seq_len(ncol(embed_mean))
  SeuratObject::DefaultAssay(srt_merge) <- rna_assay

  hvf_use <- SeuratObject::VariableFeatures(srt_merge, assay = rna_assay)
  if (length(hvf_use) == 0) {
    hvf_use <- SeuratObject::VariableFeatures(srt_merge[[rna_assay]])
  }
  if (length(hvf_use) == 0) {
    hvf_use <- shared_features
  }
  srt_merge <- find_neighbors_and_clusters(
    srt = srt_merge,
    reduction = "MultiMAP",
    dims_use = dims_use,
    graph_prefix = "MultiMAP_",
    graph_snn = "MultiMAP_SNN",
    cluster_colname = "MultiMAPclusters",
    HVF = hvf_use,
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
    prefix = "MultiMAP",
    reduction_use = "MultiMAP",
    reduction_dims = dims_use,
    graph_use = "MultiMAP_SNN",
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    seed = seed,
    verbose = verbose
  )

  srt_merge@misc[["Default_reduction"]] <- if (
    "MultiMAPUMAP2D" %in% names(srt_merge@reductions)
  ) {
    "MultiMAPUMAP"
  } else {
    "MultiMAP"
  }
  srt_merge@misc[["MultiMAP_reduction_list"]] <- c(
    rna_reduction,
    atac_reduction
  )
  srt_merge@misc[["MultiMAP_shared_features"]] <- shared_features
  SeuratObject::DefaultAssay(srt_merge) <- rna_assay

  if (isTRUE(append) && !is.null(srt_merge_raw)) {
    srt_merge_raw <- srt_append(
      srt_raw = srt_merge_raw,
      srt_append = srt_merge,
      pattern = paste0(
        rna_assay,
        "|",
        atac_assay,
        "|",
        gene_activity_assay,
        "|MultiMAP|Default_reduction"
      ),
      overwrite = TRUE,
      verbose = FALSE
    )
    return(srt_merge_raw)
  }

  srt_merge
}
