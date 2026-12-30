#' @title Run KNN prediction
#'
#' @description
#' Performs KNN prediction to annotate cell types based on reference scRNA-seq or bulk RNA-seq data.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param srt_query An object of class Seurat to be annotated with cell types.
#'   Expression-based distances require a normalized `data` layer for both query
#'   and single-cell reference. Use [Seurat::NormalizeData()] on count-only inputs.
#' @param srt_ref An object of class Seurat storing the reference cells.
#' @param bulk_ref A cell atlas matrix, where cell types are represented by columns and genes are represented by rows.
#' Either `srt_ref` or `bulk_ref` must be provided.
#' @param query_group Column name in the `srt_query` metadata that represents the cell grouping.
#' @param ref_group Column name in the `srt_ref` metadata that represents the cell grouping.
#' @param query_assay Assay to be used for the query data.
#' Default is the default assay of the `srt_query` object.
#' @param ref_assay Assay to be used for the reference data.
#' Default is the default assay of the `srt_ref` object.
#' @param query_reduction Dimensionality reduction method used for the query data.
#' If NULL, the function will use the default reduction method specified in the `srt_query` object.
#' @param ref_reduction Dimensionality reduction method used for the reference data.
#' If NULL, the function will use the default reduction method specified in the `srt_ref` object.
#' @param query_dims Dimensions to be used for the query data.
#' Default is the first `30` dimensions.
#' @param ref_dims Dimensions to be used for the reference data.
#' Default is the first `30` dimensions.
#' @param query_collapsing A boolean value indicating whether the query data should be collapsed to group-level average expression values.
#' If TRUE, the function will calculate the average expression values for each group in the query data and the annotation will be performed separately for each group. Otherwise it will use the raw expression values for each cell.
#' @param ref_collapsing A boolean value indicating whether the reference data should be collapsed to group-level average expression values.
#' If TRUE, the function will calculate the average expression values for each group in the reference data and the annotation will be performed separately for each group.
#' Otherwise it will use the raw expression values for each cell.
#' @param return_full_distance_matrix A boolean value indicating whether the full distance matrix should be returned.
#' If TRUE, the function will return the distance matrix used for the KNN prediction, otherwise it will only return the annotated cell types.
#' @param features Features to be used for the KNN prediction.
#' If `NULL`, features are selected according to `features_type` and `feature_source`.
#' @param features_type Type of features to be used for the KNN prediction.
#' Must be one of "HVF" (highly variable features) or "DE" (differentially expressed features).
#' @param feature_source The source of the features to be used.
#' Must be one of "both", "query", or "ref".
#' @param nfeatures Number of features to select. Existing variable features are
#'   reused when this argument is omitted. An explicit value repeats HVF selection
#'   on the requested source. Supplying `features` bypasses selection.
#' @param DEtest_param A list of parameters to be passed to the differential expression test function if `features_type` is set to "DE". Default is `list(max.cells.per.ident = 200, test.use = "wilcox")`.
#' @param DE_threshold Threshold used to filter the DE features.
#' If using "roc" test, `DE_threshold` should be needs to be reassigned. e.g. "power > 0.5".
#' @param nn_method Nearest neighbor search method to use.
#' Options are "raw", "annoy", and "rann".
#' If "raw" is selected, the function will use the brute-force method to find the nearest neighbors.
#' If "annoy" is selected, the function will use the Annoy library for approximate nearest neighbor search.
#' If "rann" is selected, the function will use the RANN library for approximate nearest neighbor search.
#' If not provided, the function will choose the search method based on the size of the query and reference datasets.
#' For finite dense inputs using cosine or Euclidean distance, the raw path
#' uses a bounded-memory compiled top-k kernel unless the full distance
#' matrix is requested. Other metrics and sparse inputs retain the existing
#' proxyC path.
#' @param distance_metric Distance metric to be used for calculating similarity between cells.
#' Must be one of "cosine", "euclidean", "manhattan", or "hamming".
#' @param k A number of nearest neighbors to be considered for the KNN prediction.
#' @param filter_lowfreq Threshold for filtering low-frequency cell types from the predicted results.
#' Cell types with a frequency at or below `filter_lowfreq` will be labelled as "unreliable".
#' Default is `0`, which means no filtering will be performed.
#' @param prefix Prefix to be added to the resulting annotations.
#'
#' @seealso
#' [RunKNNMap], [RunSingleR], [CellCorHeatmap]
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' data(ref_scMCA)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#'
#' pancreas_sub <- RunKNNPredict(
#'   srt_query = pancreas_sub,
#'   bulk_ref = ref_scMCA
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "KNNPredict_classification",
#'   label = TRUE
#' )
#'
#' pancreas_sub <- RunKNNPredict(
#'   srt_query = pancreas_sub,
#'   bulk_ref = ref_scMCA,
#'   filter_lowfreq = 30
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "KNNPredict_classification",
#'   label = TRUE
#' )
#'
#' pancreas_sub <- RunKNNPredict(
#'   srt_query = pancreas_sub,
#'   query_group = "SubCellType",
#'   bulk_ref = ref_scMCA
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "KNNPredict_classification",
#'   label = TRUE
#' )
#'
#' data(panc8_sub)
#' keep <- panc8_sub$celltype %in% c("ductal", "alpha", "beta")
#' reference <- Seurat::NormalizeData(
#'   panc8_sub[, keep & panc8_sub$tech != "fluidigmc1"],
#'   verbose = FALSE
#' )
#' query <- Seurat::NormalizeData(
#'   panc8_sub[, keep & panc8_sub$tech == "fluidigmc1"],
#'   verbose = FALSE
#' )
#' genes <- head(intersect(rownames(reference), rownames(query)), 200)
#' query <- RunKNNPredict(
#'   query,
#'   srt_ref = reference, ref_group = "celltype",
#'   features = genes, nfeatures = length(genes),
#'   ref_collapsing = FALSE, k = 10, verbose = FALSE
#' )
#' query <- RunStandardWorkflow(query, verbose = FALSE, linear_reduction_dims = 10)
#' CellDimPlot(
#'   query,
#'   group.by = "KNNPredict_classification",
#'   label = TRUE, legend.position = "bottom"
#' )
#' FeatureStatPlot(
#'   query,
#'   stat.by = "KNNPredict_prob",
#'   group.by = "KNNPredict_classification",
#'   plot_type = "box"
#' )
RunKNNPredict <- function(
  srt_query,
  srt_ref = NULL,
  bulk_ref = NULL,
  query_group = NULL,
  ref_group = NULL,
  query_assay = NULL,
  ref_assay = NULL,
  query_reduction = NULL,
  ref_reduction = NULL,
  query_dims = 1:30,
  ref_dims = 1:30,
  query_collapsing = !is.null(query_group),
  ref_collapsing = TRUE,
  return_full_distance_matrix = FALSE,
  features = NULL,
  features_type = c("HVF", "DE"),
  feature_source = "both",
  nfeatures = 2000,
  DEtest_param = list(
    max.cells.per.ident = 200,
    test.use = "wilcox"
  ),
  DE_threshold = "p_val_adj < 0.05",
  nn_method = NULL,
  distance_metric = "cosine",
  k = 30,
  filter_lowfreq = 0,
  prefix = "KNNPredict",
  verbose = TRUE
) {
  validate_scalar_string(prefix, "prefix")
  key <- paste0(prefix, "_classification")
  existing <- srt_query@tools[[key]]
  query_assay <- query_assay %||% SeuratObject::DefaultAssay(srt_query)
  features_type <- match.arg(features_type)
  feature_source <- match.arg(feature_source, c("both", "query", "ref"))
  select_hvf <- !missing(nfeatures)
  if (is.null(query_reduction) + is.null(ref_reduction) == 1) {
    log_message(
      "query_reduction and ref_reduction must be both provided",
      message_type = "error"
    )
  }
  if (is.null(query_reduction) + is.null(ref_reduction) == 2) {
    use_reduction <- FALSE
  } else {
    use_reduction <- TRUE
  }
  if (isFALSE(use_reduction)) {
    check_layer <- function(x, assay) {
      layers <- SeuratObject::Layers(x[[assay]])
      if (!any(layers == "data" | startsWith(layers, "data."))) {
        stop(
          "Expression-based KNN prediction requires a normalized data layer. Run NormalizeData() on count-only inputs.",
          call. = FALSE
        )
      }
    }
    check_layer(srt_query, query_assay)
    if (!is.null(srt_ref) && is.null(bulk_ref)) {
      check_layer(srt_ref, ref_assay %||% SeuratObject::DefaultAssay(srt_ref))
    }
    if (length(features) == 0) {
      if (features_type == "HVF" && feature_source %in% c("both", "query")) {
        if (
          select_hvf ||
            !length(SeuratObject::VariableFeatures(
              srt_query,
              assay = query_assay
            ))
        ) {
          log_message(
            "Perform {.fn Seurat::FindVariableFeatures} on the query data...",
            verbose = verbose
          )
          srt_query <- FindVariableFeatures(
            srt_query,
            nfeatures = nfeatures,
            assay = query_assay,
            verbose = FALSE
          )
        }
        features_query <- SeuratObject::VariableFeatures(
          srt_query,
          assay = query_assay
        )
      } else if (
        features_type == "DE" && feature_source %in% c("both", "query")
      ) {
        if (is.null(query_group)) {
          log_message(
            "'query_group' must be provided when 'features_type' is 'DE' and 'feature_source' is 'both' or 'query'",
            message_type = "error"
          )
        } else {
          layer <- paste0("DEtest_", query_group)
          DEtest_param[["force"]] <- TRUE
          if (
            !layer %in% names(srt_query@tools) ||
              length(grep(
                pattern = "AllMarkers",
                names(srt_query@tools[[layer]])
              )) ==
                0
          ) {
            srt_query <- do.call(
              RunDEtest,
              c(
                list(object = srt_query, group.by = query_group),
                DEtest_param
              )
            )
          }
          if ("test.use" %in% names(DEtest_param)) {
            test.use <- DEtest_param[["test.use"]]
          } else {
            test.use <- "wilcox"
          }
          index <- grep(
            pattern = paste0("AllMarkers_", test.use),
            names(srt_query@tools[[layer]])
          )[1]
          de <- names(srt_query@tools[[layer]])[index]
          log_message(
            "Use the DE features from ",
            de,
            " to calculate distance metric.",
            verbose = verbose
          )
          selected <- knn_select_de_features(
            srt_query@tools[[layer]][[de]],
            DE_threshold,
            nfeatures,
            test.use
          )
          features_query <- selected$features
          nfeatures <- selected$nfeatures
          log_message(
            "DE features number of the query data: ",
            length(features_query),
            verbose = verbose
          )
        }
      } else {
        features_query <- rownames(srt_query[[query_assay]])
      }
    }
  }

  group_average <- function(object, features, assay, group, labels = NULL) {
    labels <- labels %||% object[[group, drop = TRUE]]
    layers <- SeuratObject::Layers(object[[assay]])
    if (
      length(features) &&
        sum(layers == "data" | startsWith(layers, "data.")) == 1L
    ) {
      values <- GetAssayData5(
        object,
        assay = assay,
        layer = "data",
        features = features
      )
      if (
        (inherits(values, "dgCMatrix") || is.matrix(values)) &&
          nrow(values) &&
          identical(colnames(values), colnames(object)) &&
          !anyNA(labels) &&
          all(nzchar(trimws(as.character(labels))))
      ) {
        groups <- droplevels(as.factor(labels))
        avg <- grouped_column_means(expm1(values), groups)
        return(Matrix::t(log1p(avg[, levels(groups), drop = FALSE])))
      }
    }
    object[[group]] <- labels
    avg <- AverageExpression(
      object = object,
      features = features,
      layer = "data",
      assays = assay,
      group.by = group,
      verbose = FALSE
    )[[1]]
    avg <- Matrix::t(log1p(avg))
    labels <- levels(droplevels(as.factor(labels)))
    if (length(labels) == nrow(avg)) {
      rownames(avg) <- labels
    }
    avg
  }
  ref_average <- NULL
  if (!is.null(bulk_ref)) {
    if (length(features) == 0) {
      features <- features_query
    }
    features_common <- intersect(features, rownames(bulk_ref))
    log_message(
      "Use ",
      length(features_common),
      " features to calculate distance.",
      verbose = verbose
    )
    ref <- Matrix::t(bulk_ref[features_common, , drop = FALSE])
  } else if (!is.null(srt_ref)) {
    ref_assay <- ref_assay %||% SeuratObject::DefaultAssay(srt_ref)
    if (!is.null(ref_group)) {
      srt_ref <- prepare_mapping_reference(
        srt_ref,
        ref_group,
        column_error = "ref_group must be one of the column names in the meta.data",
        length_error = "Length of ref_group must be one or length of srt_ref."
      )
    } else {
      log_message(
        "ref_group must be provided.",
        message_type = "error"
      )
    }

    drop_cell <- colnames(srt_ref)[is.na(srt_ref[["ref_group", drop = TRUE]])]
    if (length(drop_cell) > 0) {
      log_message(
        "Drop ",
        length(drop_cell),
        " cells with NA in the ref_group",
        verbose = verbose
      )
      srt_ref <- srt_ref[, setdiff(colnames(srt_ref), drop_cell)]
    }
    if (isTRUE(use_reduction)) {
      log_message(
        "Use the reduction to calculate distance metric.",
        verbose = verbose
      )
      if (
        !is.null(query_dims) &&
          !is.null(ref_dims) &&
          length(query_dims) == length(ref_dims)
      ) {
        query <- Embeddings(srt_query, reduction = query_reduction)[,
          query_dims,
          drop = FALSE
        ]
        ref <- Embeddings(srt_ref, reduction = ref_reduction)[,
          ref_dims,
          drop = FALSE
        ]
      } else {
        log_message(
          "query_dims and ref_dims must be provided with the same length.",
          message_type = "error"
        )
      }
    } else {
      if (length(features) == 0) {
        if (features_type == "HVF" && feature_source %in% c("both", "ref")) {
          log_message(
            "Use the HVF to calculate distance metric",
            verbose = verbose
          )
          if (
            select_hvf ||
              !length(SeuratObject::VariableFeatures(
                srt_ref,
                assay = ref_assay
              ))
          ) {
            srt_ref <- FindVariableFeatures(
              srt_ref,
              nfeatures = nfeatures,
              assay = ref_assay
            )
          }
          features_ref <- SeuratObject::VariableFeatures(
            srt_ref,
            assay = ref_assay
          )
        } else if (
          features_type == "DE" && feature_source %in% c("both", "ref")
        ) {
          layer <- paste0("DEtest_", ref_group)
          DEtest_param[["force"]] <- TRUE
          if (
            !layer %in% names(srt_ref@tools) ||
              length(grep(
                pattern = "AllMarkers",
                names(srt_ref@tools[[layer]])
              )) ==
                0
          ) {
            srt_ref <- do.call(
              RunDEtest,
              c(list(object = srt_ref, group.by = ref_group), DEtest_param)
            )
          }
          if ("test.use" %in% names(DEtest_param)) {
            test.use <- DEtest_param[["test.use"]]
          } else {
            test.use <- "wilcox"
          }
          index <- grep(
            pattern = paste0("AllMarkers_", test.use),
            names(srt_ref@tools[[layer]])
          )[1]
          de <- names(srt_ref@tools[[layer]])[index]
          log_message(
            "Use the DE features from ",
            de,
            " to calculate distance metric.",
            verbose = verbose
          )
          selected <- knn_select_de_features(
            srt_ref@tools[[layer]][[de]],
            DE_threshold,
            nfeatures,
            test.use
          )
          features_ref <- selected$features
          nfeatures <- selected$nfeatures
          log_message(
            "DE features number of the ref data: ",
            length(features_ref),
            verbose = verbose
          )
        } else {
          features_ref <- rownames(srt_ref[[ref_assay]])
        }
        features <- intersect(features_ref, features_query)
      }
      features_common <- Reduce(
        intersect,
        list(
          features,
          rownames(srt_query[[query_assay]]),
          rownames(srt_ref[[ref_assay]])
        )
      )
      log_message(
        "Use ",
        length(features_common),
        " features to calculate distance.",
        verbose = verbose
      )
      if (isTRUE(ref_collapsing)) {
        ordered <- intersect(rownames(srt_ref[[ref_assay]]), features_common)
        ref <- group_average(srt_ref, ordered, ref_assay, "ref_group")
        if (
          isTRUE(query_collapsing) &&
            nrow(ref) > 1L &&
            identical(class(srt_query)[1L], "Seurat") &&
            identical(class(srt_ref)[1L], "Seurat") &&
            identical(query_assay, ref_assay) &&
            identical(colnames(srt_query), colnames(srt_ref)) &&
            identical(srt_query[[query_assay]], srt_ref[[ref_assay]])
        ) {
          ref_average <- ref
        }
      } else {
        ref <- disk_transpose(
          GetAssayData5(
            srt_ref,
            layer = "data",
            assay = ref_assay
          ),
          sparse = FALSE,
          features = features_common
        )
      }
    }
  } else {
    log_message(
      "srt_ref or bulk_ref must be provided at least one",
      message_type = "error"
    )
  }

  if (!inherits(ref, "matrix")) {
    ref <- as_matrix(ref)
  }
  k <- min(c(k, nrow(ref)))

  if (!is.null(query_group)) {
    if (length(query_group) == ncol(srt_query)) {
      query_labels <- query_group
      if (!is.null(names(query_labels))) {
        if (
          anyDuplicated(names(query_labels)) ||
            !setequal(names(query_labels), colnames(srt_query))
        ) {
          stop(
            "Named query_group values must identify every query cell exactly once.",
            call. = FALSE
          )
        }
        query_labels <- query_labels[colnames(srt_query)]
      }
    } else if (length(query_group) == 1) {
      if (!query_group %in% colnames(srt_query@meta.data)) {
        log_message(
          "query_group must be one of the column names in the meta.data",
          message_type = "error"
        )
      } else {
        query_labels <- srt_query[[query_group, drop = TRUE]]
      }
    } else {
      log_message(
        "Length of query_group must be one or length of srt_query.",
        message_type = "error"
      )
    }
  }
  if (isFALSE(use_reduction)) {
    query_assay <- query_assay %||% SeuratObject::DefaultAssay(srt_query)
    if (isTRUE(query_collapsing)) {
      if (is.null(query_group)) {
        log_message(
          "{.arg query_group} must be provided when query_collapsing is TRUE",
          message_type = "error"
        )
      }
      query <- if (
        !is.null(ref_average) &&
          identical(
            query_labels,
            srt_ref[["ref_group", drop = TRUE]]
          )
      ) {
        ref_average
      } else {
        average <- group_average(
          srt_query,
          colnames(ref),
          query_assay,
          "query_group",
          query_labels
        )
        average[, colnames(ref), drop = FALSE]
      }
    } else {
      query <- disk_transpose(
        GetAssayData5(
          srt_query,
          layer = "data",
          assay = query_assay
        ),
        sparse = FALSE,
        features = colnames(ref)
      )
    }
  }

  if (isFALSE(use_reduction)) {
    status_dat <- CheckDataType(query, verbose = FALSE)
    log_message(
      "Detected query data type: {.val {status_dat}}",
      verbose = verbose
    )
    status_ref <- CheckDataType(ref, verbose = FALSE)
    log_message(
      "Detected reference data type: {.val {status_ref}}",
      verbose = verbose
    )
    if (
      status_ref != status_dat ||
        any(status_dat == "unknown", status_ref == "unknown")
    ) {
      log_message(
        "Data type is unknown or different between query and reference",
        message_type = "warning",
        verbose = verbose
      )
    }
  }

  log_message("Calculate similarity...", verbose = verbose)

  if (is.null(nn_method)) {
    if (as.numeric(nrow(query)) * as.numeric(nrow(ref)) >= 1e8) {
      nn_method <- "annoy"
    } else {
      nn_method <- "raw"
    }
  }
  log_message(
    "Use {.pkg {nn_method}} method to find neighbors",
    verbose = verbose
  )
  if (!nn_method %in% c("raw", "annoy", "rann")) {
    log_message(
      "nn_method must be one of raw, rann, and annoy",
      message_type = "error"
    )
  }
  if (
    nn_method == "annoy" &&
      !distance_metric %in% c("euclidean", "cosine", "manhattan", "hamming")
  ) {
    log_message(
      "distance_metric must be one of euclidean, cosine, manhattan, and hamming when nn_method='annoy'",
      message_type = "error"
    )
  }
  if (isTRUE(return_full_distance_matrix) && nn_method != "raw") {
    log_message(
      "Distance matrix will not be returned besause nn_method is not 'raw'",
      message_type = "warning",
      verbose = verbose
    )
    return_full_distance_matrix <- FALSE
  }
  simil_methods <- knn_similarity_metrics()
  dist_methods <- knn_distance_metrics()
  if (!(distance_metric %in% c(simil_methods, dist_methods))) {
    log_message(
      "{.val {distance_metric}} method is invalid",
      message_type = "error"
    )
  }

  native_knn <- if (
    identical(nn_method, "raw") &&
      !isTRUE(return_full_distance_matrix)
  ) {
    knn_cross_topk(
      reference = ref,
      query = query,
      k = k,
      distance_metric = distance_metric
    )
  } else {
    NULL
  }
  if (!is.null(native_knn)) {
    match_k <- native_knn[["idx"]]
    rownames(match_k) <- rownames(query)
    match_k_cell <- matrix(
      rownames(ref)[match_k],
      nrow = nrow(match_k),
      ncol = ncol(match_k),
      dimnames = list(rownames(query), NULL)
    )
    match_k_distance <- native_knn[["distance"]]
    rownames(match_k_distance) <- rownames(query)
  } else if (nn_method %in% c("annoy", "rann")) {
    if (nn_method == "rann" && !distance_metric %in% c("euclidean", "cosine")) {
      stop("RANN supports euclidean or cosine distances.", call. = FALSE)
    }
    if (nn_method == "rann" && distance_metric == "cosine") {
      normalize <- function(x) {
        norm <- sqrt(Matrix::rowSums(x^2))
        if (any(!is.finite(norm) | norm <= 0)) {
          stop(
            "RANN cosine distance requires finite vectors with positive norms.",
            call. = FALSE
          )
        }
        x / norm
      }
      query <- normalize(query)
      ref <- normalize(ref)
    }
    query.neighbor <- FindNeighbors(
      query = query,
      object = ref,
      k.param = k,
      nn.method = nn_method,
      annoy.metric = distance_metric,
      return.neighbor = TRUE
    )
    match_k <- query.neighbor@nn.idx
    rownames(match_k) <- rownames(query)
    match_k_cell <- knn_indices_to_names(match_k, rownames(ref))
    match_k_distance <- query.neighbor@nn.dist
    if (nn_method == "rann" && distance_metric == "cosine") {
      match_k_distance <- match_k_distance^2 / 2
    }
    rownames(match_k_distance) <- rownames(query)
  } else {
    if (distance_metric %in% simil_methods) {
      if (distance_metric %in% c("pearson", "spearman")) {
        if (distance_metric == "spearman") {
          ref <- knn_rank_rows(ref)
          query <- knn_rank_rows(query)
        }
        distance_metric <- "correlation"
      }
      d <- 1 -
        proxyC::simil(
          x = SeuratObject::as.sparse(ref),
          y = SeuratObject::as.sparse(query),
          method = distance_metric,
          use_nan = TRUE,
          sparse = FALSE
        )
    } else if (distance_metric %in% dist_methods) {
      d <- proxyC::dist(
        x = SeuratObject::as.sparse(ref),
        y = SeuratObject::as.sparse(query),
        method = distance_metric,
        use_nan = TRUE
      )
    }
    knn_topk <- dense_topk(
      x = d,
      k = k,
      by = "col",
      decreasing = FALSE
    )
    match_k_cell <- matrix(
      rownames(d)[knn_topk[["idx"]]],
      nrow = nrow(knn_topk[["idx"]]),
      ncol = ncol(knn_topk[["idx"]]),
      dimnames = list(colnames(d), NULL)
    )
    match_k_distance <- knn_topk[["value"]]
    rownames(match_k_distance) <- colnames(d)
  }

  log_message("Predict cell type...", verbose = verbose)
  match_prob <- NULL
  if (!is.null(srt_ref) && (isFALSE(ref_collapsing) || isTRUE(use_reduction))) {
    level <- as.character(unique(srt_ref[["ref_group", drop = TRUE]]))
    if (k == 1) {
      match_best <- srt_ref[["ref_group", drop = TRUE]][match_k_cell[, 1]]
      names(match_best) <- names(match_k_cell[, 1])
    } else {
      rn <- rownames(match_k_cell)
      match_k_cell <- matrix(
        srt_ref[["ref_group", drop = TRUE]][match_k_cell],
        nrow = nrow(match_k_cell),
        ncol = ncol(match_k_cell)
      )
      rownames(match_k_cell) <- rn
      vote <- knn_vote_labels(match_k_cell, levels = level)
      match_prob <- vote$probability
      rownames(match_prob) <- rn
      match_best <- vote$best
      match_prob_max <- vote$maximum
    }
  } else {
    match_best <- match_k_cell[, 1]
  }

  result <- list(
    features = features,
    nn_method = nn_method,
    distance_metric = distance_metric,
    k = k,
    other_params = list(
      query_group = query_group,
      query_reduction = query_reduction,
      query_assay = query_assay,
      query_dims = query_dims,
      query_collapsing = query_collapsing,
      ref_group = ref_group,
      ref_reduction = ref_reduction,
      ref_assay = ref_assay,
      ref_dims = ref_dims,
      ref_collapsing = ref_collapsing,
      feature_source = feature_source,
      features_type = features_type,
      filter_lowfreq = filter_lowfreq
    )
  )
  result[["match_best"]] <- match_best
  if (!is.null(match_prob)) {
    result[["match_prob"]] <- match_prob
  }
  result[["match_k_cell"]] <- match_k_cell
  result[["match_k_distance"]] <- match_k_distance
  if (isTRUE(return_full_distance_matrix)) {
    result[["distance_matrix"]] <- d[seq_len(nrow(d)), , drop = FALSE]
  }

  cells <- colnames(srt_query)
  query_index <- if (isTRUE(query_collapsing)) {
    as.character(query_labels)
  } else {
    cells
  }

  if (!is.null(match_prob)) {
    score <- match_prob_max
    score_type <- "_prob"
  } else {
    score <- match_k_distance[, 1L]
    score_type <- "_dist"
    if (distance_metric %in% simil_methods) {
      score <- 1 - score
      score_type <- "_simil"
    }
  }
  score_name <- paste0(prefix, score_type)
  srt_query <- annotation_prepare_output(
    srt_query,
    "KNNPredict",
    key,
    c(key, score_name)
  )
  owned <- existing[["provenance"]][["owned_columns"]]
  srt_query[[key]] <- stats::setNames(match_best[query_index], cells)
  srt_query[[score_name]] <- stats::setNames(
    score[query_index],
    cells
  )

  current <- as.character(srt_query[[key, drop = TRUE]])
  assigned <- annotation_assigned(current)
  if (is.numeric(filter_lowfreq) && filter_lowfreq > 0) {
    counts <- table(current)
    rejected <- current %in% names(counts)[counts <= filter_lowfreq]
    assigned[rejected] <- FALSE
    current[rejected] <- "unreliable"
    srt_query[[key]] <- stats::setNames(current, cells)
  }

  result <- annotation_native_result(
    srt_query,
    "KNNPredict",
    key,
    key,
    score_name,
    switch(
      score_type,
      "_prob" = "probability",
      "_simil" = "similarity",
      "_dist" = "distance"
    ),
    result,
    owned,
    assigned = assigned
  )
  if (!is.null(match_prob)) {
    result$outputs$probabilities <- "match_prob"
    result$provenance$probability_hash <- rlang::hash(match_prob)
  }
  result$provenance$filter_lowfreq <- filter_lowfreq
  srt_query@tools[[key]] <- result
  return(srt_query)
}

knn_similarity_metrics <- function() {
  c(
    "pearson",
    "spearman",
    "cosine",
    "correlation",
    "jaccard",
    "ejaccard",
    "dice",
    "edice",
    "hamman",
    "simple matching",
    "faith"
  )
}

knn_distance_metrics <- function() {
  c(
    "euclidean",
    "chisquared",
    "kullback",
    "manhattan",
    "maximum",
    "canberra",
    "minkowski",
    "hamming"
  )
}

knn_vote_labels <- function(
  labels,
  levels = unique(as.character(labels)),
  keep_probability = TRUE
) {
  labels <- as.matrix(labels)
  levels <- as.character(levels)
  codes <- matrix(
    match(as.character(labels), levels),
    nrow = nrow(labels),
    ncol = ncol(labels),
    dimnames = dimnames(labels)
  )
  out <- knn_vote_labels_cpp(codes, length(levels), keep_probability)
  best <- rep(NA_character_, nrow(labels))
  keep <- !is.na(out$best)
  best[keep] <- levels[out$best[keep]]
  names(best) <- rownames(labels)
  if (!keep_probability) {
    return(list(probability = NULL, best = best))
  }
  probability <- out$probability
  dimnames(probability) <- list(rownames(labels), levels)
  maximum <- probability[cbind(seq_len(nrow(probability)), out$best)]
  names(maximum) <- rownames(labels)
  list(probability = probability, best = best, maximum = maximum)
}

knn_select_de_features <- function(de, threshold, nfeatures, test.use) {
  de <- de[with(de, eval(rlang::parse_expr(threshold))), , drop = FALSE]
  rownames(de) <- seq_len(nrow(de))
  de <- de[order(de[["avg_log2FC"]], decreasing = TRUE), , drop = FALSE]
  top <- de[!duplicated(de[["gene"]]), , drop = FALSE]
  sizes <- table(top$group1)
  sizes <- sizes[sizes > 0]
  counts <- rev(cumsum(rev(tabulate(sizes, nbins = max(sizes)))))
  nfeatures <- sum(cumsum(counts) <= nfeatures)
  roc <- test.use == "roc"
  field <- if (roc) "power" else "p_val"
  features <- unlist(by(top, list(top[["group1"]]), function(x) {
    utils::head(x[["gene"]][order(x[[field]], decreasing = roc)], nfeatures)
  }))
  list(features = features, nfeatures = nfeatures)
}
