#' @title Run SPOTlight spatial deconvolution
#'
#' @description
#' Estimate spot-level cell-type proportions using SPOTlight and an
#' annotated single-cell reference.
#'
#' @md
#' @inheritParams RunRCTD
#' @param features Features used for SPOTlight. If `NULL`, shared features are used.
#' @param mgs Optional marker-gene table passed to `SPOTlight`. It must contain
#' columns named by `gene_id`, `group_id`, and `weight_id`. If `NULL`, a simple
#' group-vs-rest marker table is generated from the reference expression matrix.
#' @param marker_top_n Number of automatically generated marker genes retained
#' per reference cell type.
#' @param marker_min_logfc Minimum group-vs-rest log2 fold-change used when
#' generating markers automatically.
#' @param gene_id,group_id,weight_id Column names in `mgs` for gene IDs, cell
#' type labels, and marker weights.
#' @param min_prop Minimum cell-type proportion passed to `SPOTlight`.
#' @param scale Whether `SPOTlight` scales expression internally.
#' @param tool_name Name used to store detailed results in `srt@tools`.
#' @param ... Arguments passed to other functions.
#' @return A `Seurat` object with `SPOTlight` proportion columns in metadata and
#' dominant cell type summaries. When `store_results = TRUE`, detailed results
#' are stored in `srt@tools[[tool_name]]`.
#' @export
#'
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' data(panc8_sub)
#' keep_spots <- unique(round(seq(
#'   1,
#'   ncol(visium_human_pancreas_sub),
#'   length.out = 120
#' )))
#' spatial <- visium_human_pancreas_sub[, keep_spots]
#' # Results are conditional on the three reference cell types used here.
#' reference <- panc8_sub[, panc8_sub@meta.data[["celltype"]] %in%
#'   c("ductal", "alpha", "beta")]
#' reference <- Seurat::FindVariableFeatures(reference, nfeatures = 300, verbose = FALSE)
#' features_use <- head(intersect(
#'   SeuratObject::VariableFeatures(reference),
#'   rownames(spatial)
#' ), 300)
#' spatial <- RunSPOTlight(
#'   object = spatial,
#'   reference = reference,
#'   reference_label = "celltype",
#'   assay = "Spatial",
#'   reference_assay = "RNA",
#'   features = features_use,
#'   marker_top_n = 20,
#'   verbose = FALSE
#' )
#' SpatialDeconvolutionPlot(
#'   spatial,
#'   tool_name = "SPOTlight",
#'   plot_type = "dominant",
#'   overlay_image = FALSE,
#'   coord.cols = c("x", "y")
#' )
#' }
RunSPOTlight <- function(
  object,
  reference,
  reference_label = "celltype",
  assay = NULL,
  reference_assay = NULL,
  layer = "counts",
  reference_layer = "counts",
  features = NULL,
  mgs = NULL,
  marker_top_n = 100,
  marker_min_logfc = 0,
  gene_id = "gene",
  group_id = "cluster",
  weight_id = "weight",
  min_prop = 0.01,
  scale = TRUE,
  prefix = "SPOTlight",
  tool_name = "SPOTlight",
  store_results = TRUE,
  verbose = TRUE,
  ...
) {
  check_removed_arguments(...names())
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (!inherits(reference, "Seurat")) {
    log_message(
      "{.arg reference} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  validate_scalar_string(prefix, "prefix")
  validate_scalar_string(tool_name, "tool_name")
  validate_scalar_flag(store_results, "store_results")

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  reference_assay <- reference_assay %||% SeuratObject::DefaultAssay(reference)

  features_use <- resolve_common_features(
    srt = srt,
    reference = reference,
    assay = assay,
    reference_assay = reference_assay,
    features = features
  )
  if (length(features_use) == 0L) {
    log_message(
      "No shared features are available for {.fn RunSPOTlight}",
      message_type = "error"
    )
  }

  st_counts <- spotlight_get_matrix(
    srt,
    assay = assay,
    layer = layer,
    features = features_use,
    data_label = "Spatial"
  )
  ref_counts <- spotlight_get_matrix(
    reference,
    assay = reference_assay,
    layer = reference_layer,
    features = features_use,
    data_label = "Reference"
  )
  reference_input <- deconv_align_reference(
    ref_counts,
    reference,
    reference_label,
    verbose = verbose
  )
  ref_counts <- reference_input$counts
  labels <- reference_input$labels
  keep_features <- deconv_shared_features(st_counts, ref_counts)
  if (!any(keep_features)) {
    log_message(
      "No shared features have non-zero expression in both spatial and reference data",
      message_type = "error"
    )
  }
  if (sum(keep_features) < length(features_use)) {
    log_message(
      "Use {.val {sum(keep_features)}} shared non-zero features for SPOTlight",
      verbose = verbose
    )
  }
  features_use <- rownames(st_counts)[keep_features]
  st_counts <- st_counts[features_use, , drop = FALSE]
  ref_counts <- ref_counts[features_use, , drop = FALSE]

  keep_spots <- disk_col_sums(st_counts) > 0
  keep_ref_cells <- disk_col_sums(ref_counts) > 0
  st_counts <- st_counts[, keep_spots, drop = FALSE]
  ref_counts <- ref_counts[, keep_ref_cells, drop = FALSE]
  labels <- droplevels(labels[colnames(ref_counts)])
  if (ncol(st_counts) == 0L || ncol(ref_counts) == 0L) {
    log_message(
      "No spatial spots or reference cells remain after zero-count filtering",
      message_type = "error"
    )
  }
  deconv_check_cell_order(ref_counts, names(labels), "Reference labels")

  mgs <- spotlight_prepare_mgs(
    mgs = mgs,
    ref_counts = ref_counts,
    labels = labels,
    gene_id = gene_id,
    group_id = group_id,
    weight_id = weight_id,
    marker_top_n = marker_top_n,
    marker_min_logfc = marker_min_logfc
  )

  check_r("SPOTlight", verbose = FALSE)

  log_message(
    "Run {.pkg SPOTlight} with {.val {nrow(ref_counts)}} features, {.val {ncol(st_counts)}} spatial spots, and {.val {ncol(ref_counts)}} reference cells",
    verbose = verbose
  )
  result <- spotlight_run_model(
    ref_counts = ref_counts,
    st_counts = st_counts,
    labels = labels,
    mgs = mgs,
    gene_id = gene_id,
    group_id = group_id,
    weight_id = weight_id,
    min_prop = min_prop,
    scale = scale,
    verbose = verbose,
    ...
  )

  weights <- spotlight_extract_weights(result, spot_ids = colnames(st_counts))
  weight_summary <- spatial_finalize_weights(
    weights = weights,
    all_spots = colnames(srt)
  )
  weights <- weight_summary$weights
  srt <- spatial_add_deconv_metadata(
    srt,
    weights = weights,
    prefix = prefix,
    metadata = weight_summary
  )

  if (isTRUE(store_results)) {
    srt@tools[[tool_name]] <- list(
      task = "deconvolution",
      method = "SPOTlight",
      tool_name = tool_name,
      provenance = list(producer = "RunSPOTlight"),
      weights = weights,
      proportions = weight_summary$full_weights,
      cells = colnames(srt),
      residual = if (is.list(result)) result$res_ss %||% NULL else NULL,
      marker_genes = mgs,
      features = features_use,
      result = result,
      summary = spatial_weight_summary(weights, finalized = weight_summary),
      parameters = list(
        assay = assay,
        reference_assay = reference_assay,
        layer = layer,
        reference_layer = reference_layer,
        reference_label = reference_label,
        marker_top_n = marker_top_n,
        marker_min_logfc = marker_min_logfc,
        gene_id = gene_id,
        group_id = group_id,
        weight_id = weight_id,
        min_prop = min_prop,
        scale = scale,
        prefix = prefix,
        tool_name = tool_name
      )
    )
  }

  log_message(
    "{.pkg SPOTlight} proportions stored in metadata columns with prefix {.val {prefix}_prop_}",
    verbose = verbose
  )
  srt
}

spotlight_get_matrix <- function(
  srt,
  assay,
  layer,
  features,
  data_label = "Input"
) {
  mat <- GetAssayData5(srt, assay = assay, layer = layer)
  if (!identical(features, rownames(mat))) {
    mat <- mat[features, , drop = FALSE]
  }
  deconv_validate_cell_ids(colnames(mat), paste(data_label, "expression"))
  if (nrow(mat) == 0L || ncol(mat) == 0L) {
    log_message(
      "{.val {data_label}} matrix is empty after feature filtering",
      message_type = "error"
    )
  }
  correct <- function(block) {
    if (all(is.finite(block@x)) && all(block@x > 0)) {
      return(block)
    }
    block@x[!is.finite(block@x) | block@x < 0] <- 0
    Matrix::drop0(block)
  }
  if (!is_disk_matrix(mat)) {
    return(correct(disk_ensure_dgc(mat)))
  }
  folder <- withr::local_tempdir(.local_envir = parent.frame())
  if (prod(dim(mat)) <= 2^19 || disk_sparse_bytes(mat) <= 12 * 1024^2) {
    block <- disk_ensure_dgc(mat)
    if (all(is.finite(block@x)) && all(block@x >= 0)) {
      return(Matrix::drop0(block))
    }
    return(thismatrix::write_disk_matrix(
      correct(block),
      file.path(folder, "corrected"),
      dtype = "float64"
    ))
  }
  if (matrix_value_issue(mat) == 0L) {
    return(mat)
  }
  disk_transform_columns(mat, correct, path = file.path(folder, "corrected"))
}

spotlight_prepare_mgs <- function(
  mgs,
  ref_counts,
  labels,
  gene_id,
  group_id,
  weight_id,
  marker_top_n,
  marker_min_logfc
) {
  if (is.null(mgs)) {
    return(spotlight_auto_mgs(
      ref_counts = ref_counts,
      labels = labels,
      marker_top_n = marker_top_n,
      marker_min_logfc = marker_min_logfc,
      gene_id = gene_id,
      group_id = group_id,
      weight_id = weight_id
    ))
  }
  mgs <- as.data.frame(mgs, check.names = FALSE)
  required <- c(gene_id, group_id, weight_id)
  missing <- setdiff(required, colnames(mgs))
  if (length(missing) > 0L) {
    log_message(
      "{.arg mgs} is missing required column{?s}: {.val {missing}}",
      message_type = "error"
    )
  }
  mgs[[gene_id]] <- as.character(mgs[[gene_id]])
  mgs[[group_id]] <- as.character(mgs[[group_id]])
  mgs[[weight_id]] <- suppressWarnings(as.numeric(mgs[[weight_id]]))
  keep <- mgs[[gene_id]] %in%
    rownames(ref_counts) &
    mgs[[group_id]] %in% levels(labels) &
    is.finite(mgs[[weight_id]]) &
    mgs[[weight_id]] > 0
  mgs <- mgs[keep, , drop = FALSE]
  spotlight_validate_mgs_groups(mgs, labels, gene_id, group_id)
  mgs
}

spotlight_auto_mgs <- function(
  ref_counts,
  labels,
  marker_top_n = 100,
  marker_min_logfc = 0,
  gene_id = "gene",
  group_id = "cluster",
  weight_id = "weight"
) {
  if (
    length(marker_top_n) != 1L ||
      !is.numeric(marker_top_n) ||
      is.na(marker_top_n) ||
      marker_top_n < 1
  ) {
    log_message(
      "{.arg marker_top_n} must be a single positive number",
      message_type = "error"
    )
  }
  marker_top_n <- as.integer(marker_top_n)
  marker_min_logfc <- as.numeric(marker_min_logfc)
  if (
    length(marker_min_logfc) != 1L ||
      is.na(marker_min_logfc)
  ) {
    log_message(
      "{.arg marker_min_logfc} must be a single number",
      message_type = "error"
    )
  }
  labels_chr <- as.character(labels)
  groups <- levels(labels)
  pcs <- 1e-6
  group_sum <- group_n <- total <- means <- NULL
  if (is_disk_matrix(ref_counts)) {
    if (
      identical(ref_counts@dtype, "uint32") &&
        identical(ref_counts@transform, "none") &&
        ncol(ref_counts) <= 2^21
    ) {
      group_sum <- disk_grouped_expression(ref_counts, labels, 0, FALSE)$values
      dimnames(group_sum) <- list(rownames(ref_counts), groups)
    } else {
      means <- deconv_marker_means(ref_counts, labels)
    }
  } else if (
    length(groups) > 1L &&
      inherits(ref_counts, "dgCMatrix") &&
      all(!is.na(labels_chr) & nzchar(labels_chr)) &&
      !anyNA(ref_counts@x) &&
      !any(ref_counts@x < 0 | ref_counts@x != trunc(ref_counts@x)) &&
      max(ref_counts@x, 0) * ncol(ref_counts) < 2^53
  ) {
    group_sum <- thisutils::sum_columns_by_group(ref_counts, labels_chr)
  } else if (
    inherits(ref_counts, "dgCMatrix") &&
      prod(dim(ref_counts)) > 2^17 &&
      all(is.finite(ref_counts@x)) &&
      all(ref_counts@x >= 0)
  ) {
    means <- deconv_marker_means(ref_counts, labels)
  }
  if (!is.null(group_sum)) {
    group_n <- tabulate(labels, nbins = length(groups))
    total <- Matrix::rowSums(group_sum)
  }
  markers <- lapply(groups, function(group) {
    in_group <- labels_chr == group
    if (!any(in_group)) {
      return(NULL)
    }
    if (!is.null(means)) {
      j <- match(group, groups)
      group_mean <- means[, j]
      rest_mean <- means[, length(groups) + j]
    } else if (is.null(group_sum)) {
      group_mean <- Matrix::rowMeans(ref_counts[, in_group, drop = FALSE])
      rest_mean <- if (all(in_group)) {
        rep(0, length(group_mean))
      } else {
        Matrix::rowMeans(ref_counts[, !in_group, drop = FALSE])
      }
    } else {
      n <- group_n[match(group, groups)]
      group_total <- group_sum[, group, drop = TRUE]
      group_mean <- group_total / n
      rest_mean <- if (n == ncol(ref_counts)) {
        rep(0, length(group_mean))
      } else {
        (total - group_total) / (ncol(ref_counts) - n)
      }
    }
    logfc <- log2((group_mean + pcs) / (rest_mean + pcs))
    expressed <- group_mean > 0
    keep <- expressed & is.finite(logfc) & logfc >= marker_min_logfc
    if (!any(keep)) {
      keep <- expressed & is.finite(logfc)
    }
    if (!any(keep)) {
      return(NULL)
    }
    score <- logfc
    score[!is.finite(score)] <- 0
    score <- pmax(score, pcs)
    idx <- which(keep)
    idx <- idx[order(score[idx], group_mean[idx], decreasing = TRUE)]
    idx <- utils::head(idx, marker_top_n)
    data.frame(
      gene = rownames(ref_counts)[idx],
      cluster = group,
      weight = score[idx],
      stringsAsFactors = FALSE
    )
  })
  markers <- markers[!vapply(markers, is.null, logical(1))]
  if (length(markers) == 0L) {
    log_message(
      "Unable to generate marker genes for {.fn RunSPOTlight}",
      message_type = "error"
    )
  }
  mgs <- do.call(rbind, markers)
  rownames(mgs) <- NULL
  colnames(mgs) <- c(gene_id, group_id, weight_id)
  spotlight_validate_mgs_groups(mgs, labels, gene_id, group_id)
  mgs
}

spotlight_validate_mgs_groups <- function(mgs, labels, gene_id, group_id) {
  if (nrow(mgs) == 0L) {
    log_message(
      "{.arg mgs} must contain at least one valid marker gene",
      message_type = "error"
    )
  }
  missing_groups <- setdiff(
    levels(labels),
    unique(as.character(mgs[[group_id]]))
  )
  if (length(missing_groups) > 0L) {
    log_message(
      "{.arg mgs} must contain marker genes for every reference cell type. Missing: {.val {missing_groups}}",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

spotlight_run_model <- function(
  ref_counts,
  st_counts,
  labels,
  mgs,
  gene_id,
  group_id,
  weight_id,
  min_prop,
  scale,
  verbose,
  ...
) {
  spotlight_fun <- get_namespace_fun("SPOTlight", "SPOTlight")
  if (is_disk_matrix(ref_counts) || is_disk_matrix(st_counts)) {
    dots <- list(...)
    genes <- union(as.character(mgs[[gene_id]]), dots[["hvg"]])
    if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))))) {
      genes <- rownames(ref_counts)
    }
    restrict <- function(x) {
      if (!is_disk_matrix(x)) {
        return(x)
      }
      keep <- which(rownames(x) %in% genes)
      Matrix::drop0(disk_ensure_dgc(x, features = keep))
    }
    ref_counts <- restrict(ref_counts)
    st_counts <- restrict(st_counts)
  }
  spotlight_fun(
    x = ref_counts,
    y = st_counts,
    groups = as.character(labels),
    mgs = mgs,
    gene_id = gene_id,
    group_id = group_id,
    weight_id = weight_id,
    min_prop = min_prop,
    scale = scale,
    verbose = verbose,
    ...
  )
}


spotlight_extract_weights <- function(result, spot_ids) {
  weights <- if (is.list(result) && !is.null(result$mat)) {
    result$mat
  } else {
    result
  }
  if (is.data.frame(weights)) {
    weights <- as.matrix(weights)
  }
  if (!is.matrix(weights)) {
    log_message(
      "{.pkg SPOTlight} did not return a valid proportion matrix",
      message_type = "error"
    )
  }
  rn_match <- if (is.null(rownames(weights))) {
    0L
  } else {
    sum(rownames(weights) %in% spot_ids)
  }
  cn_match <- if (is.null(colnames(weights))) {
    0L
  } else {
    sum(colnames(weights) %in% spot_ids)
  }
  if (cn_match > rn_match) {
    weights <- t(weights)
  }
  if (is.null(rownames(weights))) {
    log_message(
      "{.pkg SPOTlight} proportion matrix must contain spatial spot names",
      message_type = "error"
    )
  }
  spots_use <- spot_ids[spot_ids %in% rownames(weights)]
  if (length(spots_use) == 0L) {
    log_message(
      "{.pkg SPOTlight} proportion matrix could not be matched to spatial spot names",
      message_type = "error"
    )
  }
  weights <- weights[spots_use, , drop = FALSE]
  if (is.null(colnames(weights)) || any(!nzchar(colnames(weights)))) {
    colnames(weights) <- paste0("CellType", seq_len(ncol(weights)))
  }
  colnames(weights) <- make.unique(as.character(colnames(weights)), sep = "_")
  weights
}
