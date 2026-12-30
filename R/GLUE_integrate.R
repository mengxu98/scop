#' @title GLUE integration function
#'
#' @description
#' Integrate paired RNA and ATAC data using `scglue`.
#' The current implementation supports one `Seurat` object containing one RNA
#' assay and one `ChromatinAssay`, and folds the modality embeddings back to the
#' original cells by averaging the paired RNA/ATAC embeddings.
#' When supplied, `GLUE_params$init_kws$random_seed` controls both
#' preprocessing and model fitting. The same value initializes Python hashing.
#' The hdf5r package writes sparse inputs for a separate Python process.
#' Supplied chromStart and chromEnd columns use BED coordinates. Ranges from
#' Signac are converted from one-based closed intervals to BED coordinates.
#'
#' @md
#' @inheritParams RunIntegration
#' @param gene_annotation_by How RNA feature names are matched to gene
#' annotation. One of `"auto"`, `"gene_name"`, or `"gene_id"`.
#' @param GLUE_params A list of parameters passed to
#' `scglue.models.fit_SCGLUE()`.
#' Reserved keys are `"adatas"` and `"graph"`.
#'
#' @return A `Seurat` object.
#'
#' @seealso [RunIntegration]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data("pbmcmultiome_sub", package = "scop")
#' pbmcmultiome_sub$batch <- rep(c("batch1", "batch2"), length.out = ncol(pbmcmultiome_sub))
#' pbmcmultiome_sub <- GLUE_integrate(
#'   srt_merge = pbmcmultiome_sub,
#'   batch = "batch",
#'   GLUE_params = list(
#'     skip_balance = TRUE,
#'     init_kws = list(latent_dim = 20L),
#'     fit_kws = list(max_epochs = 10L, patience = 2L, reduce_lr_patience = 1L)
#'   )
#' )
#' }
GLUE_integrate <- function(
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
  gene_annotation_by = c("auto", "gene_name", "gene_id"),
  GLUE_params = list(),
  verbose = TRUE,
  seed = 11
) {
  if (!is.list(GLUE_params)) {
    log_message(
      "{.arg GLUE_params} must be a list",
      message_type = "error"
    )
  }
  invalid_glue_params <- intersect(names(GLUE_params), c("adatas", "graph"))
  if (length(invalid_glue_params) > 0) {
    log_message(
      "{.arg GLUE_params} contains reserved keys managed by {.fn GLUE_integrate}: {.val {invalid_glue_params}}",
      message_type = "error"
    )
  }

  seed <- glue_random_seed(GLUE_params, seed)
  gene_annotation_by <- match.arg(gene_annotation_by)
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
    "glue",
    c("scglue", "scanpy"),
    verbose = verbose
  )

  t_standard <- Sys.time()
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
  log_message(
    "GLUE RunStandardWorkflow completed in {round(as.numeric(difftime(Sys.time(), t_standard, units = 'secs')), 1)}s",
    verbose = verbose
  )

  rna_reduction <- paste0(rna_prefix, "pca")
  atac_reduction <- paste0(atac_prefix, "lsi")
  if (
    !all(
      c(rna_reduction, atac_reduction) %in% SeuratObject::Reductions(srt_merge)
    )
  ) {
    log_message(
      "GLUE requires reductions {.val {c(rna_reduction, atac_reduction)}}",
      message_type = "error"
    )
  }

  t_coords <- Sys.time()
  coordinates <- glue_feature_coords(
    srt = srt_merge,
    rna_assay = rna_assay,
    atac_assay = atac_assay,
    gene_annotation_by = gene_annotation_by
  )
  rna_feature_data <- coordinates$rna
  rna_features_use <- rownames(rna_feature_data)[
    !is.na(rna_feature_data[["chrom"]]) &
      nzchar(as.character(rna_feature_data[["chrom"]])) &
      !is.na(rna_feature_data[["chromStart"]]) &
      !is.na(rna_feature_data[["chromEnd"]]) &
      !is.na(rna_feature_data[["strand"]]) &
      as.character(rna_feature_data[["strand"]]) %in% c("+", "-")
  ]
  if (length(rna_features_use) < 100L) {
    log_message(
      "Need at least 100 RNA features with genomic coordinates for {.pkg GLUE}",
      message_type = "error"
    )
  }
  log_message(
    "GLUE feature coordinates prepared in {round(as.numeric(difftime(Sys.time(), t_coords, units = 'secs')), 1)}s; RNA features with coords: {length(rna_features_use)}",
    verbose = verbose
  )

  rna <- paired_integration_input(
    srt_merge,
    rna_assay,
    rna_reduction,
    "RNA",
    features = rna_features_use,
    annotation = coordinates$rna,
    batch = batch
  )
  atac <- paired_integration_input(
    srt_merge,
    atac_assay,
    atac_reduction,
    "ATAC",
    annotation = coordinates$atac,
    batch = batch
  )
  glue_params <- GLUE_params
  glue_params[["init_kws"]] <- glue_params[["init_kws"]] %||% list()
  glue_params[["fit_kws"]] <- glue_params[["fit_kws"]] %||% list()
  if (!is.list(glue_params[["fit_kws"]])) {
    log_message(
      "{.arg GLUE_params[['fit_kws']]} must be a list",
      message_type = "error"
    )
  }
  glue_params[["init_kws"]][["random_seed"]] <- seed
  glue_params[["fit_kws"]][["directory"]] <- glue_params[["fit_kws"]][[
    "directory"
  ]] %||%
    tempfile(pattern = "glue_")

  glue_params[["fit_kws"]][["directory"]] <- normalizePath(
    path.expand(
      glue_params[["fit_kws"]][["directory"]]
    ),
    winslash = "/",
    mustWork = FALSE
  )
  glue_embed <- paired_integration_run("GLUE", rna, atac, glue_params, envname)
  embed_mean <- glue_embed$embedding
  srt_merge[["GLUE"]] <- CreateDimReducObject(
    embeddings = embed_mean,
    key = "GLUE_",
    assay = rna_assay
  )
  dims_use <- seq_len(ncol(embed_mean))
  SeuratObject::DefaultAssay(srt_merge) <- rna_assay

  hvf_use <- SeuratObject::VariableFeatures(srt_merge, assay = rna_assay)
  if (length(hvf_use) == 0) {
    hvf_use <- SeuratObject::VariableFeatures(srt_merge[[rna_assay]])
  }
  if (length(hvf_use) == 0) {
    hvf_use <- rownames(srt_merge[[rna_assay]])
  }

  srt_merge <- find_neighbors_and_clusters(
    srt = srt_merge,
    reduction = "GLUE",
    dims_use = dims_use,
    graph_prefix = "GLUE_",
    graph_snn = "GLUE_SNN",
    cluster_colname = "GLUEclusters",
    HVF = hvf_use,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_algorithm_index = resolve_cluster_algorithm_index(
      cluster_algorithm
    ),
    cluster_resolution = cluster_resolution,
    seed = seed,
    verbose = verbose
  )

  srt_merge <- run_nonlinear_reduction(
    srt = srt_merge,
    prefix = "GLUE",
    reduction_use = "GLUE",
    reduction_dims = dims_use,
    graph_use = "GLUE_SNN",
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    seed = seed,
    verbose = verbose
  )

  srt_merge@misc[["Default_reduction"]] <- if (
    "GLUEUMAP2D" %in% names(srt_merge@reductions)
  ) {
    "GLUEUMAP"
  } else {
    "GLUE"
  }
  srt_merge@misc[["GLUE_reduction_list"]] <- c(rna_reduction, atac_reduction)
  srt_merge@misc[["GLUE_graph_vertices"]] <- glue_embed$graph_vertices
  SeuratObject::DefaultAssay(srt_merge) <- rna_assay

  if (isTRUE(append) && !is.null(srt_merge_raw)) {
    srt_merge_raw <- srt_append(
      srt_raw = srt_merge_raw,
      srt_append = srt_merge,
      pattern = "GLUE|Default_reduction",
      overwrite = TRUE,
      verbose = FALSE
    )
    return(srt_merge_raw)
  }

  srt_merge
}

glue_feature_coords <- function(
  srt,
  rna_assay,
  atac_assay,
  gene_annotation_by = c("auto", "gene_name", "gene_id")
) {
  check_r("Signac", verbose = FALSE)

  gene_annotation_by <- match.arg(gene_annotation_by)

  rna_features <- GetFeaturesData(srt, assay = rna_assay)
  rna_features <- glue_add_gene_coords(
    features = rna_features,
    feature_names = glue_feature_names(srt, assay = rna_assay),
    annotation = get_namespace_fun("Signac", "Annotation")(srt[[atac_assay]]),
    gene_annotation_by = gene_annotation_by
  )
  ranges <- getExportedValue("Signac", "granges")(srt[[atac_assay]])
  atac_features <- glue_peak_coords(
    ranges,
    glue_feature_names(srt, assay = atac_assay)
  )
  list(rna = rna_features, atac = atac_features)
}

glue_add_gene_coords <- function(
  features,
  feature_names,
  annotation,
  gene_annotation_by = c("auto", "gene_name", "gene_id")
) {
  gene_annotation_by <- match.arg(gene_annotation_by)
  features <- as.data.frame(features)
  if (nrow(features) == 0 && length(feature_names) > 0) {
    features <- data.frame(row.names = feature_names)
  } else if (is.null(rownames(features))) {
    rownames(features) <- feature_names
  }
  annotation_df <- as.data.frame(annotation)
  required_cols <- c("seqnames", "start", "end")
  if (!all(required_cols %in% colnames(annotation_df))) {
    log_message(
      "ATAC gene annotation must contain {.val {required_cols}}",
      message_type = "error"
    )
  }

  coords_existing <- glue_existing_coords(features)
  coords_missing <- is.na(coords_existing[["chrom"]]) |
    is.na(coords_existing[["chromStart"]]) |
    is.na(coords_existing[["chromEnd"]]) |
    is.na(coords_existing[["strand"]])

  gene_tables <- list()
  gene_matches <- c(gene_name = 0L, gene_id = 0L)
  for (field in c("gene_name", "gene_id")) {
    if (!field %in% colnames(annotation_df)) {
      next
    }
    coord_table <- glue_gene_coord_table(
      annotation_df = annotation_df,
      field = field
    )
    gene_tables[[field]] <- coord_table
    gene_matches[[field]] <- sum(rownames(features) %in% rownames(coord_table))
  }

  field_order <- switch(
    gene_annotation_by,
    auto = names(sort(gene_matches, decreasing = TRUE)),
    gene_name = c("gene_name", "gene_id"),
    gene_id = c("gene_id", "gene_name")
  )
  field_order <- field_order[field_order %in% names(gene_tables)]

  coords_fill <- coords_existing
  for (field in field_order) {
    coord_table <- gene_tables[[field]]
    matched <- coord_table[
      rownames(features),
      c("chrom", "chromStart", "chromEnd", "strand"),
      drop = FALSE
    ]
    keep <- coords_missing & !is.na(matched[["chrom"]])
    if (any(keep)) {
      coords_fill[
        keep,
        c("chrom", "chromStart", "chromEnd", "strand")
      ] <- matched[keep, , drop = FALSE]
      coords_missing <- is.na(coords_fill[["chrom"]]) |
        is.na(coords_fill[["chromStart"]]) |
        is.na(coords_fill[["chromEnd"]]) |
        is.na(coords_fill[["strand"]])
    }
    if (!any(coords_missing)) {
      break
    }
  }

  if (sum(!coords_missing) < max(50L, ceiling(length(feature_names) * 0.1))) {
    log_message(
      "Unable to derive enough RNA gene coordinates for {.pkg GLUE} from {.cls ChromatinAssay} annotation",
      message_type = "error"
    )
  }

  features[, c("chrom", "chromStart", "chromEnd", "strand")] <- coords_fill[,
    c("chrom", "chromStart", "chromEnd", "strand"),
    drop = FALSE
  ]
  features
}

glue_peak_coords <- function(ranges, feature_names) {
  ids <- atac_range_ids(ranges)
  keys <- sub(":([[:digit:]]+)-([[:digit:]]+)$", "-\\1-\\2", feature_names)
  if (anyDuplicated(ids) || anyDuplicated(keys) || !setequal(keys, ids)) {
    stop(
      "ATAC features must identify unique peaks with matching genomic ranges.",
      call. = FALSE
    )
  }
  ranges <- ranges[match(keys, ids)]
  data.frame(
    chrom = as.character(GenomicRanges::seqnames(ranges)),
    chromStart = GenomicRanges::start(ranges) - 1L,
    chromEnd = GenomicRanges::end(ranges),
    row.names = feature_names
  )
}

glue_existing_coords <- function(features) {
  feature_names <- rownames(features)
  if (is.null(feature_names)) {
    feature_names <- seq_len(nrow(features))
  }
  n_features <- length(feature_names)
  coords <- data.frame(
    chrom = rep(NA_character_, n_features),
    chromStart = rep(NA_integer_, n_features),
    chromEnd = rep(NA_integer_, n_features),
    strand = rep(NA_character_, n_features),
    row.names = feature_names
  )
  if ("chrom" %in% colnames(features)) {
    coords[["chrom"]] <- as.character(features[["chrom"]])
  }
  if ("chromStart" %in% colnames(features)) {
    coords[["chromStart"]] <- suppressWarnings(as.integer(features[[
      "chromStart"
    ]]))
  }
  if ("chromEnd" %in% colnames(features)) {
    coords[["chromEnd"]] <- suppressWarnings(as.integer(features[["chromEnd"]]))
  }
  if ("strand" %in% colnames(features)) {
    coords[["strand"]] <- as.character(features[["strand"]])
  }
  coords
}

glue_gene_coord_table <- function(
  annotation_df,
  field = c("gene_name", "gene_id")
) {
  field <- match.arg(field)
  annotation_df <- annotation_df[
    !is.na(annotation_df[[field]]) &
      nzchar(annotation_df[[field]]) &
      !is.na(annotation_df[["seqnames"]]) &
      !is.na(annotation_df[["start"]]) &
      !is.na(annotation_df[["end"]]),
    ,
    drop = FALSE
  ]
  keys <- as.character(annotation_df[[field]])
  loci <- unique(data.frame(
    key = keys,
    chrom = as.character(annotation_df$seqnames),
    strand = as.character(annotation_df$strand)
  ))
  ambiguous <- loci$key[duplicated(loci$key)]
  keep <- !duplicated(keys) & !keys %in% ambiguous
  chrom <- as.character(annotation_df[["seqnames"]][keep])
  strand <- as.character(annotation_df[["strand"]][keep])
  chrom_start <- as.numeric(stats::ave(
    annotation_df[["start"]],
    keys,
    FUN = min
  ))[keep]
  chrom_end <- as.numeric(stats::ave(annotation_df[["end"]], keys, FUN = max))[
    keep
  ]
  data.frame(
    chrom = chrom,
    chromStart = as.integer(chrom_start) - 1L,
    chromEnd = as.integer(chrom_end),
    strand = strand,
    row.names = keys[keep]
  )
}

glue_feature_names <- function(srt, assay = NULL) {
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  feature_names <- tryCatch(
    rownames(GetAssayData5(srt, assay = assay, layer = "counts")),
    error = function(...) NULL
  )
  if (is.null(feature_names) || length(feature_names) == 0) {
    feature_names <- tryCatch(
      rownames(GetAssayData5(srt, assay = assay, layer = "data")),
      error = function(...) NULL
    )
  }
  if (is.null(feature_names) || length(feature_names) == 0) {
    feature_names <- rownames(GetFeaturesData(srt, assay = assay))
  }
  if (is.null(feature_names) || length(feature_names) == 0) {
    log_message(
      "Unable to resolve feature names for assay {.val {assay}}",
      message_type = "error"
    )
  }
  feature_names
}
