#' @title Annotate single cells using scmap
#'
#' @md
#' @inheritParams RunKNNPredict
#' @inheritParams thisutils::log_message
#' @param method The method to be used for scmap analysis.
#' Can be any of `"scmapCluster"` or `"scmapCell"`.
#' @param nfeatures The number of top features to be selected. For disk-backed references, dropout and expression statistics are computed in blocks. Selected genes are passed to scmap in memory.
#' @param threshold The threshold value on similarity to determine if a cell is assigned to a cluster.
#' This should be a value between `0` and `1`.
#' @param k Number of clusters per group for k-means clustering when `method` is `"scmapCell"`.
#'
#' @seealso
#' [RunKNNPredict], [RunKNNMap]
#'
#' @export
#'
#' @examples
#' data(panc8_sub)
#' keep <- panc8_sub$celltype %in% c("ductal", "alpha", "beta")
#' panc8_sub <- Seurat::NormalizeData(panc8_sub[, keep], verbose = FALSE)
#' reference <- panc8_sub[, panc8_sub$tech != "fluidigmc1"]
#' query <- panc8_sub[, panc8_sub$tech == "fluidigmc1"]
#' query <- RunScmap(
#'   srt_query = query, srt_ref = reference,
#'   ref_group = "celltype", method = "scmapCluster", nfeatures = 200,
#'   verbose = FALSE
#' )
#' query <- RunStandardWorkflow(query, verbose = FALSE, linear_reduction_dims = 10)
#' CellDimPlot(
#'   query,
#'   group.by = "scmap_annotation",
#'   label = TRUE, legend.position = "bottom"
#' )
RunScmap <- function(
  srt_query,
  srt_ref,
  ref_group = NULL,
  query_assay = "RNA",
  ref_assay = "RNA",
  method = "scmapCluster",
  nfeatures = 500,
  threshold = 0.5,
  k = 10,
  verbose = TRUE
) {
  check_r("scmap", verbose = FALSE)
  if (!is.null(ref_group)) {
    srt_ref <- prepare_mapping_reference(srt_ref, ref_group)
    ref_group <- "ref_group"
  } else {
    log_message(
      "{.arg ref_group} must be provided",
      message_type = "error"
    )
  }

  query_logcounts <- GetAssayData5(
    srt_query,
    layer = "data",
    assay = query_assay
  )
  ref_logcounts <- GetAssayData5(srt_ref, layer = "data", assay = ref_assay)
  status_query <- CheckDataType(object = query_logcounts)
  log_message(
    "Detected {.arg srt_query} data type: {.val {status_query}}",
    verbose = verbose
  )
  status_ref <- CheckDataType(object = ref_logcounts)
  log_message(
    "Detected {.arg srt_ref} data type: {.val {status_ref}}",
    verbose = verbose
  )
  if (
    status_ref != status_query ||
      any(status_query == "unknown", status_ref == "unknown")
  ) {
    log_message(
      "Data type is unknown or different between query and ref.",
      message_type = "warning",
      verbose = verbose
    )
  }

  common_genes_sm <- intersect(
    rownames(query_logcounts),
    rownames(ref_logcounts)
  )
  query_counts <- if (!is_disk_matrix(query_logcounts)) {
    GetAssayData5(object = srt_query, assay = query_assay, layer = "counts")
  }
  ref_counts <- GetAssayData5(
    object = srt_ref,
    assay = ref_assay,
    layer = "counts"
  )
  ref_counts <- disk_slice_view(ref_counts, features = common_genes_sm)
  ref_logcounts <- disk_slice_view(ref_logcounts, features = common_genes_sm)
  log_message("Perform selectFeatures", verbose = verbose)
  if (is_disk_matrix(ref_counts) || is_disk_matrix(ref_logcounts)) {
    features <- scmap_disk_features(ref_counts, ref_logcounts, nfeatures)
    sce_ref <- scmap_expression(ref_logcounts, features)
    SummarizedExperiment::rowData(sce_ref)$scmap_features <- rep(
      TRUE,
      length(features)
    )
  } else {
    sce_ref <- scmap_expression(ref_logcounts, common_genes_sm)
    SummarizedExperiment::assay(sce_ref, "counts") <- disk_ensure_dgc(
      ref_counts
    )
    sce_ref <- scmap::selectFeatures(
      sce_ref,
      n_features = nfeatures,
      suppress_plot = TRUE
    )
    features <- if (is_disk_matrix(query_logcounts)) {
      rownames(sce_ref)[SummarizedExperiment::rowData(sce_ref)$scmap_features]
    } else {
      common_genes_sm
    }
  }
  sce_query <- scmap_expression(query_logcounts, features)
  if (!is.null(query_counts) && !is_disk_matrix(query_counts)) {
    SummarizedExperiment::assay(sce_query, "counts") <- disk_ensure_dgc(
      query_counts,
      features = features
    )
  }
  SummarizedExperiment::colData(
    sce_query
  ) <- S4Vectors::DataFrame(srt_query[[]])
  metadata_ref <- srt_ref[[]]
  reference_labels <- as.character(metadata_ref[[ref_group]])
  reserved <- "unassigned"
  replacement <- make.unique(c(unique(reference_labels), reserved))[[
    length(unique(reference_labels)) + 1L
  ]]
  if (reserved %in% reference_labels) {
    reference_labels[reference_labels %in% reserved] <- replacement
    metadata_ref[[ref_group]] <- reference_labels
  }
  SummarizedExperiment::colData(x = sce_ref) <- S4Vectors::DataFrame(
    metadata_ref
  )

  key <- paste0(method, "_results")
  srt_query <- annotation_prepare_output(
    srt_query,
    "Scmap",
    key,
    c("scmap_annotation", "scmap_score")
  )
  if (method == "scmapCluster") {
    log_message("Perform indexCluster", verbose = verbose)
    sce_ref <- scmap::indexCluster(sce_ref, cluster_col = ref_group)
    log_message("Perform scmapCluster", verbose = verbose)
    scmapCluster_results <- scmap::scmapCluster(
      projection = sce_query,
      index_list = list(S4Vectors::metadata(sce_ref)$scmap_cluster_index),
      threshold = threshold
    )
    if (!"scmap_cluster_labs" %in% names(scmapCluster_results)) {
      log_message(
        "scmap failed to run. Please check the warning message.",
        message_type = "error"
      )
    }
    srt_query@tools[["scmapCluster_results"]] <- scmapCluster_results
    srt_query$scmap_annotation <- scmapCluster_results$scmap_cluster_labs[, 1]
    srt_query$scmap_score <- scmapCluster_results$scmap_cluster_siml[, 1]
  } else if (method == "scmapCell") {
    log_message("Perform indexCell", verbose = verbose)
    sce_ref <- scmap::indexCell(
      sce_ref,
      M = ifelse(nfeatures <= 1000, nfeatures / 10, 100),
      k = sqrt(ncol(sce_ref))
    )
    log_message("Perform scmapCell", verbose = verbose)
    scmapCell_results <- scmap::scmapCell(
      projection = sce_query,
      index_list = list(S4Vectors::metadata(sce_ref)$scmap_cell_index),
      w = k
    )
    if (!"cells" %in% names(scmapCell_results[[1]])) {
      log_message(
        "scmap failed to run. Please check the warning message.",
        message_type = "error"
      )
    }
    srt_query@tools[["scmapCell_results"]] <- scmapCell_results[[1]]
    log_message("Perform scmapCell2Cluster", verbose = verbose)
    scmapCell_clusters <- scmap::scmapCell2Cluster(
      scmapCell_results = scmapCell_results,
      cluster_list = list(
        as.character(SummarizedExperiment::colData(sce_ref)[[ref_group]])
      ),
      w = k,
      threshold = threshold
    )
    srt_query@tools[["scmapCell_results"]][[
      "scmapCell2Cluster"
    ]] <- scmapCell_clusters
    srt_query$scmap_annotation <- scmapCell_clusters$scmap_cluster_labs[, 1]
    srt_query$scmap_score <- scmapCell_clusters$scmap_cluster_siml[, 1]
  }
  labels <- as.character(srt_query$scmap_annotation)
  assigned <- annotation_assigned(labels) & !labels %in% reserved
  if (!identical(replacement, reserved)) {
    labels[labels %in% replacement] <- reserved
    srt_query$scmap_annotation <- labels
  }
  srt_query@tools[[key]] <- annotation_native_result(
    srt_query,
    "Scmap",
    key,
    "scmap_annotation",
    "scmap_score",
    "similarity",
    srt_query@tools[[key]],
    assigned = assigned
  )
  return(srt_query)
}

scmap_expression <- function(x, features) {
  expression <- disk_ensure_dgc(x, features = features)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = expression)
  )
  SummarizedExperiment::rowData(sce)$feature_symbol <- rownames(expression)
  sce
}

scmap_disk_features <- function(counts, expression, nfeatures) {
  if (!identical(dimnames(counts), dimnames(expression))) {
    stop(
      "Reference counts and logcounts must have the same genes and cells in order."
    )
  }
  n <- ncol(counts)
  drop <- (n - thisutils::row_nnz(counts)) / n * 100
  keep <- which(drop != 0 & drop != 100)
  if (length(keep) < 2L) {
    stop("Insufficient variable genes for scmap.")
  }
  totals <- ordered_group_rows(expression, totals = TRUE)$means[, 1L]
  y <- log2(drop[keep])
  x <- totals[keep] / n
  residual <- stats::lm(y ~ x)$residuals
  selected <- utils::head(order(residual, decreasing = TRUE), nfeatures)
  rownames(counts)[sort(keep[selected])]
}
