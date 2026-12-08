#' @title Run spatial variable feature detection
#'
#' @description
#' Score genes by spot-level spatial autocorrelation. The package `"moran"` and
#' `"geary"` methods use a lightweight coordinate KNN graph. `"SPARKX"` and
#' `"nnSVG"` use optional external packages when installed.
#'
#' @md
#' @inheritParams RunStandardWorkflow
#' @inheritParams thisutils::log_message
#' @inheritParams scop-params
#' @param layer Assay layer used for expression values.
#' @param features Features to score. If `NULL`, current variable features are
#' used; if no variable features are present, all assay features are used.
#' @param method Spatial variable feature detection method.
#' @param coordinate_space Coordinate system used for distance-sensitive
#' analysis. The default is raw, unscaled acquisition coordinates. Use
#' `"legacy_display"` explicitly to reproduce the display-scaled coordinates
#' used before scop 0.9.0. Distance thresholds and weights use the selected
#' coordinate units; `k` is a unitless neighbor count.
#' @param k Number of nearest spatial neighbors per spot.
#' @param nfeatures Number of top spatial features stored in
#' `srt@tools[["SpatialVariableFeatures"]]`.
#' @param min_spots Minimum number of spots with non-zero expression required
#' for a feature to be tested.
#' @param nperm Number of label permutations used for empirical p values. The
#' default `0` skips p-value calculation.
#' @param set_variable_features Whether to set the top spatial features as
#' variable features for `assay`.
#' @param store_results Whether to store the full result in `srt@tools`.
#' @param seed Random seed used for permutation tests.
#' @param backend Backend used by the package `"moran"` and `"geary"` methods.
#' `"cpp"` is the default; use `"r"` for the reference implementation.
#' @param cores Number of OpenMP threads for C++ Moran/Geary scoring. `NULL`
#' uses the process OpenMP default.
#' @param max_dense_gb Maximum estimated GB for an expression matrix conversion
#'   in the R-reference or nnSVG path. The C++ and SPARK-X paths retain sparse
#'   input. This guard bounds one conversion, not total memory.
#' @param object A `Seurat` object.
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param ... Arguments passed to other functions.
#' @return A `Seurat` object with spatial variable feature results stored in
#' `srt@tools[["SpatialVariableFeatures"]]`. Top feature names are available
#' at `srt@tools[["SpatialVariableFeatures"]]$summary$top_features`.
#' @export
#'
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- Seurat::NormalizeData(
#'   visium_human_pancreas_sub,
#'   assay = "Spatial",
#'   verbose = FALSE
#' )
#' spatial <- Seurat::FindVariableFeatures(
#'   spatial,
#'   assay = "Spatial",
#'   nfeatures = 100,
#'   verbose = FALSE
#' )
#'
#' SpatialSpotPlot(
#'   object = spatial,
#'   features = Seurat::VariableFeatures(spatial, assay = "Spatial")[1:2]
#' )
#'
#' spatial <- RunSpatialVariableFeatures(
#'   object = spatial,
#'   assay = "Spatial",
#'   nfeatures = 50
#' )
#' SpatialVariableFeaturePlot(object = spatial, plot_type = "combined", nfeatures = 2)
RunSpatialVariableFeatures <- function(
  object = NULL,
  assay = NULL,
  layer = "data",
  features = NULL,
  method = c("moran", "geary", "SPARKX", "nnSVG"),
  image = NULL,
  coord.cols = c("x", "y"),
  k = 6,
  nfeatures = 2000,
  min_spots = 5,
  nperm = 0,
  set_variable_features = TRUE,
  store_results = TRUE,
  verbose = TRUE,
  seed = 11,
  coordinate_space = c("raw", "legacy_display"),
  backend = c("cpp", "r"),
  cores = NULL,
  max_dense_gb = 2,
  srt = NULL,
  ...
) {
  srt <- spatial_resolve_object(
    object = object,
    srt = srt,
    object_missing = missing(object)
  )
  backend_missing <- missing(backend)
  coordinate_space <- match.arg(coordinate_space)
  log_message(
    "Running spatial variable feature detection",
    message_type = "running",
    verbose = verbose
  )
  validate_scalar_flag(set_variable_features, "set_variable_features")
  validate_scalar_flag(store_results, "store_results")
  assay <- spatial_input_info(srt, assay = assay, image = image, coord.cols = coord.cols)$assay
  if (!assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "{.arg assay} {.val {assay}} is not present in {.cls Seurat}",
      message_type = "error"
    )
  }
  method <- match.arg(method)
  backend <- match.arg(backend)
  if (!is.numeric(max_dense_gb) || length(max_dense_gb) != 1L ||
    !is.finite(max_dense_gb) || max_dense_gb <= 0) {
    log_message("{.emph max_dense_gb} must be positive and finite", message_type = "error")
  }
  native_method <- method %in% c("moran", "geary")
  backend_name <- if (isTRUE(native_method)) {
    backend
  } else if (identical(method, "SPARKX")) {
    "SPARK"
  } else {
    "nnSVG"
  }
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k < 1) {
    log_message(
      "{.arg k} must be a positive number",
      message_type = "error"
    )
  }
  if (!is.numeric(nfeatures) || length(nfeatures) != 1L || is.na(nfeatures) || nfeatures < 1) {
    log_message(
      "{.arg nfeatures} must be a positive number",
      message_type = "error"
    )
  }
  if (!is.numeric(min_spots) || length(min_spots) != 1L || is.na(min_spots) || min_spots < 1) {
    log_message(
      "{.arg min_spots} must be a positive number",
      message_type = "error"
    )
  }
  if (!is.numeric(nperm) || length(nperm) != 1L || is.na(nperm) || nperm < 0) {
    log_message(
      "{.arg nperm} must be a non-negative number",
      message_type = "error"
    )
  }
  k <- as.integer(k)
  nfeatures <- as.integer(nfeatures)
  min_spots <- as.integer(min_spots)
  nperm <- as.integer(nperm)
  if (!native_method) {
    if (!backend_missing && identical(backend, "cpp")) {
      log_message(
        "{.arg backend = \"cpp\"} is only available for {.val moran} and {.val geary}",
        message_type = "error"
      )
    }
    backend <- "r"
  }
  set.seed(seed)

  coordinate_input <- spatial_analysis_coords(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space
  )
  coords <- coordinate_input$data
  spots <- intersect(colnames(srt[[assay]]), rownames(coords))
  if (length(spots) == 0L) {
    log_message(
      "No spatial coordinates match spots in {.arg srt}",
      message_type = "error"
    )
  }
  coords <- coords[spots, , drop = FALSE]
  keep_coords <- is.finite(coords$x) & is.finite(coords$y)
  coords <- coords[keep_coords, , drop = FALSE]
  spots <- rownames(coords)
  if (length(spots) < 3L) {
    log_message(
      "At least three spots with finite coordinates are required",
      message_type = "error"
    )
  }
  if (k >= length(spots)) {
    k <- length(spots) - 1L
  }

  if (is.null(features)) {
    features <- suppressWarnings(
      SeuratObject::VariableFeatures(srt, assay = assay)
    )
    features <- as.character(features)
    features <- features[!is.na(features) & nzchar(features)]
    if (length(features) == 0L) {
      features <- rownames(srt[[assay]])
    }
  }
  features <- unique(features)
  features <- intersect(features, rownames(srt[[assay]]))
  if (length(features) == 0L) {
    log_message(
      "No requested {.arg features} are present in assay {.val {assay}}",
      message_type = "error"
    )
  }

  expr <- GetAssayData5(srt, assay = assay, layer = layer, features = features, cells = spots)
  if (inherits(expr, "IterableMatrix")) {
    log_message("Materializing selected features and observations for spatial feature statistics", verbose = verbose)
    expr <- methods::as(expr, "dgCMatrix")
  }
  expressed_spots <- if (native_method && inherits(expr, "dgCMatrix")) {
    stats::setNames(spatial_variable_expressed_spots_cpp(expr@i, expr@x, nrow(expr)), rownames(expr))
  } else if (native_method) {
    Matrix::rowSums(expr != 0, na.rm = TRUE) - Matrix::rowSums(is.infinite(expr))
  } else {
    Matrix::rowSums(expr > 0)
  }
  keep_features <- expressed_spots >= min_spots
  if (!any(keep_features)) {
    log_message(
      "No features are expressed in at least {.val {min_spots}} spots",
      message_type = "error"
    )
  }
  expr <- expr[keep_features, , drop = FALSE]
  expressed_spots <- expressed_spots[keep_features]

  expr_input <- if ((native_method && identical(backend, "cpp")) || identical(method, "SPARKX")) {
    if (inherits(expr, "sparseMatrix") && !inherits(expr, "dgCMatrix")) {
      methods::as(expr, "dgCMatrix")
    } else {
      expr
    }
  } else {
    if (8 * as.double(nrow(expr)) * ncol(expr) / 1024^3 > max_dense_gb) {
      log_message("Expression conversion exceeds max_dense_gb; select fewer features or a sparse backend", message_type = "error")
    }
    as.matrix(expr)
  }
  edges <- NULL
  if (native_method) {
    edges <- spatial_variable_knn_edges(coords, k = k)
    result <- spatial_variable_run_knn(
      expr = expr_input,
      edges = edges,
      method = method,
      nperm = nperm,
      backend = backend,
      cores = cores
    )
  } else if (identical(method, "SPARKX")) {
    result <- spatial_variable_run_sparkx(
      expr = expr_input,
      coords = coords,
      ...
    )
  } else {
    result <- spatial_variable_run_nnsvg(
      expr = expr_input,
      coords = coords,
      assay = assay,
      ...
    )
  }
  result <- spatial_variable_finalize_result(
    result = result,
    expr = expr_input,
    expressed_spots = expressed_spots,
    method = method
  )
  top_features <- utils::head(result$feature[is.finite(result$score)], nfeatures)
  if (isTRUE(set_variable_features)) {
    srt <- spatial_set_active_variable_features(
      srt,
      assay = assay,
      features = top_features
    )
  }
  if (isTRUE(store_results)) {
    score_lookup <- stats::setNames(result$score, result$feature)
    srt@tools[["SpatialVariableFeatures"]] <- list(
      result = result,
      coords = coords,
      edges = edges,
      summary = list(
        n_features = nrow(result),
        top_features = top_features,
        top_feature_summary = spatial_feature_summary(top_features, scores = score_lookup)
      ),
      parameters = list(
        assay = assay,
        layer = layer,
        method = method,
        image = coordinate_input$source$image,
        coord.cols = coordinate_input$source$coord.cols,
        coordinate_space = coordinate_space,
        k = k,
        nfeatures = nfeatures,
        min_spots = min_spots,
        nperm = nperm,
        seed = seed,
        backend = backend_name,
        set_variable_features = set_variable_features
      )
    )
    srt@tools[["SpatialVariableFeatures"]] <- spatial_tag_coordinate_contract(
      srt@tools[["SpatialVariableFeatures"]]
    )
  }
  n_top <- length(top_features)
  variable_features_set <- isTRUE(set_variable_features)
  saved <- character()
  if (isTRUE(variable_features_set)) {
    saved <- c(
      saved,
      "{.val {n_top}} top features as assay {.var VariableFeatures}"
    )
  }
  if (isTRUE(store_results)) {
    saved <- c(
      saved,
      "full result in returned object tool bundle {.var SpatialVariableFeatures}"
    )
  }
  done <- paste0(
    "Spatial variable features completed: {.val {nrow(result)}} tested, ",
    "{.val {n_top}} ranked in the top set"
  )
  if (length(saved) == 0L) {
    done <- paste0(done, "; results not retained")
  }
  plot_image <- coordinate_input$source$image
  has_plot_image <- is.character(plot_image) && length(plot_image) == 1L &&
    !is.na(plot_image) && nzchar(plot_image)
  plot_coord_cols <- coordinate_input$source$coord.cols %||% coord.cols
  receipt_verbose <- thisutils::get_verbose(verbose)
  display_scale <- if (
    isTRUE(store_results) &&
      isTRUE(has_plot_image) &&
      isTRUE(receipt_verbose)
  ) {
    spatial_run_receipt_display_scale(srt, plot_image)
  } else {
    NULL
  }
  can_plot_spatially <- !isTRUE(has_plot_image) || !is.null(display_scale)
  can_combine <- isTRUE(store_results) &&
    isTRUE(receipt_verbose) &&
    isTRUE(can_plot_spatially) &&
    spatial_run_receipt_package_available("patchwork")
  plot_call <- if (isTRUE(store_results)) {
    plot_args <- c(
      paste0(
        "plot_type = ",
        if (isTRUE(can_combine)) "\"combined\"" else "\"summary\""
      ),
      paste0("assay = ", spatial_run_receipt_quote(assay, "assay"))
    )
    if (isTRUE(can_combine) && isTRUE(has_plot_image)) {
      plot_args <- c(
        plot_args,
        paste0("image = ", spatial_run_receipt_quote(plot_image, "image"))
      )
      if (identical(display_scale, "hires")) {
        plot_args <- c(
          plot_args,
          paste0(
            "image.scale = ",
            spatial_run_receipt_quote(display_scale, "image.scale")
          )
        )
      }
    }
    if (isTRUE(can_combine)) {
      plot_args <- c(
        plot_args,
        paste0(
          "coord.cols = ",
          deparse1(unname(as.character(plot_coord_cols)), width.cutoff = 500L)
        )
      )
    }
    paste0(
      "SpatialVariableFeaturePlot(<returned_object>, ",
      paste(plot_args, collapse = ", "),
      ")"
    )
  } else {
    NULL
  }
  inspect_call <- if (!isTRUE(store_results) && isTRUE(variable_features_set)) {
    variable_features_call <- paste0(
      "SeuratObject::VariableFeatures(<returned_object>, assay = ",
      spatial_run_receipt_quote(assay, "assay"),
      ")"
    )
    if (n_top == 0L) {
      paste0("as.character(stats::na.omit(", variable_features_call, "))")
    } else {
      variable_features_call
    }
  } else {
    NULL
  }
  spatial_run_receipt(
    done = done,
    scope = paste0(
      "method {.val {method}} ({.val {backend_name}} backend); ",
      "assay {.val {assay}}, layer {.val {layer}}; ",
      "{.val {length(spots)}} spots; coordinates {.val {coordinate_space}}"
    ),
    saved = if (length(saved) > 0L) paste(saved, collapse = "; ") else NULL,
    plot = plot_call,
    inspect = inspect_call,
    verbose = verbose,
    .envir = environment()
  )
  srt
}

spatial_variable_run_knn <- function(
  expr,
  edges,
  method,
  nperm = 0,
  backend = c("cpp", "r"),
  cores = NULL
) {
  backend <- match.arg(backend)
  scores <- if (identical(backend, "cpp")) {
    spatial_variable_score_cpp(
      expr = expr,
      edge_from = as.integer(edges$from) - 1L,
      edge_to = as.integer(edges$to) - 1L,
      method = match(method, c("moran", "geary")),
      n_permutations = as.integer(nperm),
      n_threads = normalize_thread_count(cores)
    )
  } else {
    spatial_variable_score_matrix(
      expr = expr,
      edges = edges,
      method = method,
      nperm = nperm
    )
  }
  data.frame(
    feature = rownames(expr),
    statistic = scores$statistic,
    score = scores$score,
    p_value = scores$p_value,
    q_value = if (all(is.na(scores$p_value))) {
      NA_real_
    } else {
      stats::p.adjust(scores$p_value, method = "BH")
    },
    stringsAsFactors = FALSE
  )
}

spatial_variable_run_sparkx <- function(expr, coords, ...) {
  check_r("xzhoulab/SPARK", verbose = FALSE)
  sparkx <- get_namespace_fun("SPARK", "sparkx")
  out <- sparkx(
    count_in = expr,
    locus_in = as.matrix(coords[, c("x", "y"), drop = FALSE]),
    ...
  )
  res <- if (is.data.frame(out)) {
    out
  } else if (is.list(out) && is.data.frame(out$res_mtest)) {
    out$res_mtest
  } else if (is.list(out) && is.data.frame(out$result)) {
    out$result
  } else {
    log_message(
      "{.pkg SPARK} returned an unsupported SPARK-X result format",
      message_type = "error"
    )
  }
  res <- as.data.frame(res, stringsAsFactors = FALSE, check.names = FALSE)
  features <- spatial_variable_result_features(res, rownames(expr))
  p_value <- pick_numeric_column(res, c("combinedPval", "combined_pvalue", "p_value", "pvalue", "pval"))
  q_value <- pick_numeric_column(res, c("adjustedPval", "adjusted_pvalue", "q_value", "qvalue", "padj", "fdr"))
  statistic <- pick_numeric_column(res, c("statistic", "score", "combinedStat", "combined_stat"))
  data.frame(
    feature = features,
    statistic = statistic,
    p_value = p_value,
    q_value = q_value,
    stringsAsFactors = FALSE
  )
}

spatial_variable_run_nnsvg <- function(expr, coords, assay, ...) {
  check_r("SpatialExperiment", verbose = FALSE)
  check_r("nnSVG", verbose = FALSE)
  spe <- spatial_variable_make_spe(expr = expr, coords = coords, assay = assay)
  extra_args <- list(...)
  args <- c(list(spe), extra_args)
  if (!"assay_name" %in% names(extra_args)) {
    args$assay_name <- "counts"
  }
  out <- do.call(get_namespace_fun("nnSVG", "nnSVG"), args)
  res <- spatial_variable_row_data(out)
  features <- spatial_variable_result_features(res, rownames(expr))
  statistic <- pick_numeric_column(res, c("LR_stat", "LR.stat", "statistic", "score", "prop_sv", "prop.sv"))
  p_value <- pick_numeric_column(res, c("pval", "p_value", "p.value"))
  q_value <- pick_numeric_column(res, c("padj", "q_value", "q.value", "fdr"))
  rank <- pick_numeric_column(res, c("rank", "Rank"))
  data.frame(
    feature = features,
    statistic = statistic,
    p_value = p_value,
    q_value = q_value,
    rank = rank,
    stringsAsFactors = FALSE
  )
}

spatial_variable_make_spe <- function(expr, coords, assay = NULL) {
  check_r("SpatialExperiment", verbose = FALSE)
  SpatialExperiment <- get_namespace_fun("SpatialExperiment", "SpatialExperiment")
  spe <- SpatialExperiment(
    assays = list(counts = expr),
    spatialCoords = as.matrix(coords[, c("x", "y"), drop = FALSE])
  )
  if (!is.null(assay)) {
    SummarizedExperiment::rowData(spe)$feature <- rownames(expr)
  }
  spe
}

spatial_variable_row_data <- function(x) {
  as.data.frame(SummarizedExperiment::rowData(x), stringsAsFactors = FALSE, check.names = FALSE)
}

spatial_variable_finalize_result <- function(result, expr, expressed_spots, method) {
  result <- as.data.frame(result, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"feature" %in% colnames(result)) {
    log_message(
      "Spatial variable feature result is missing a {.field feature} column",
      message_type = "error"
    )
  }
  result$feature <- as.character(result$feature)
  if (anyNA(result$feature) || any(!nzchar(result$feature)) ||
    anyDuplicated(result$feature) || any(!result$feature %in% rownames(expr))) {
    log_message("Spatial variable feature result must contain unique known feature IDs", message_type = "error")
  }
  if (nrow(result) == 0L) {
    log_message(
      "Spatial variable feature backend returned no tested features",
      message_type = "error"
    )
  }
  for (col in c("statistic", "score", "p_value", "q_value", "rank")) {
    if (!col %in% colnames(result)) {
      result[[col]] <- NA_real_
    }
    original <- result[[col]]
    value <- if (is.numeric(original)) original else suppressWarnings(as.numeric(as.character(original)))
    if (any(!is.na(original) & is.na(value))) {
      log_message(paste("Spatial variable feature result has non-numeric", col), message_type = "error")
    }
    result[[col]] <- value
  }
  for (col in c("p_value", "q_value")) {
    value <- result[[col]]
    if (any(!is.na(value) & (!is.finite(value) | value < 0 | value > 1))) {
      log_message(paste("Spatial variable feature", col, "must be NA or in [0, 1]"), message_type = "error")
    }
  }
  missing_q <- is.na(result$q_value) & is.finite(result$p_value)
  if (any(missing_q)) {
    adjusted <- stats::p.adjust(result$p_value, method = "BH")
    result$q_value[missing_q] <- adjusted[missing_q]
  }
  if (all(!is.finite(result$score))) {
    result$score <- spatial_variable_score_from_significance(
      q_value = result$q_value,
      p_value = result$p_value,
      statistic = result$statistic,
      rank = result$rank
    )
  }
  if (!identical(result$feature, rownames(expr))) {
    expr <- expr[result$feature, , drop = FALSE]
  }
  result$mean <- Matrix::rowMeans(expr)
  result$variance <- fast_row_vars(expr)
  result$n_spots <- as.integer(expressed_spots[result$feature])
  result$method <- method
  score_order <- ifelse(is.finite(result$score), result$score, -Inf)
  p_order <- ifelse(is.finite(result$p_value), result$p_value, Inf)
  q_order <- ifelse(is.finite(result$q_value), result$q_value, Inf)
  result <- result[order(-score_order, p_order, q_order), , drop = FALSE]
  result$rank <- seq_len(nrow(result))
  rownames(result) <- NULL
  reorder_first_columns(
    result,
    c("feature", "rank", "method", "statistic", "score", "p_value", "q_value", "mean", "variance", "n_spots")
  )
}

spatial_variable_score_from_significance <- function(q_value, p_value, statistic, rank) {
  sig <- q_value
  sig[!is.finite(sig)] <- p_value[!is.finite(sig)]
  if (any(is.finite(sig))) {
    positive <- sig[is.finite(sig) & sig > 0]
    floor_value <- if (length(positive) > 0L) min(positive) * 0.1 else .Machine$double.xmin
    sig[is.finite(sig) & sig <= 0] <- floor_value
    return(-log10(sig))
  }
  if (any(is.finite(rank))) {
    return(-rank)
  }
  statistic
}

spatial_variable_result_features <- function(df, fallback) {
  feature_col <- intersect(c("feature", "features", "gene", "genes", "gene_id", "geneid"), colnames(df))
  if (length(feature_col) > 0L) {
    return(as.character(df[[feature_col[[1L]]]]))
  }
  rn <- rownames(df)
  if (!is.null(rn) && length(rn) == nrow(df) &&
    (!identical(rn, as.character(seq_len(nrow(df)))) || all(rn %in% fallback))) {
    return(as.character(rn))
  }
  log_message("Spatial variable feature backend must return explicit feature IDs", message_type = "error")
}


#' @title Plot spatial variable feature results
#'
#' @description
#' Visualize normalized results produced by [RunSpatialVariableFeatures()]. The
#' summary view shows feature ranks and, when finite p- or q-values are stored,
#' significance. Results without permutation statistics are shown without a
#' significance size mapping or legend. The surface view reuses
#' [SpatialSpotPlot()] to draw spatial expression for selected features. Unless
#' explicitly overridden, surfaces inherit the saved assay, layer, image and
#' coordinate columns, even if the object's default assay has changed.
#' By default, summary plots use the standard theme and surfaces use the spatial
#' theme without axes or panel borders. An explicit `theme_use` applies to both.
#' By default, the summary uses the categorical Chinese palette and the surface
#' uses the continuous Spectral palette. An explicit `palette` applies to both.
#'
#' @md
#' @inheritParams SpatialSpotPlot
#' @param object A `Seurat` object.
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param plot_type Plot type: `"summary"`, `"surface"`, or `"combined"`.
#' @param features Features to plot. If `NULL`, top features from the stored
#' spatial variable feature result are used.
#' @param nfeatures Number of top features used when `features = NULL`.
#' @param score_col Result column used for the summary x-axis.
#' @param assay,layer Expression assay and layer for surfaces. When `NULL`, use
#' the saved analysis settings; explicit values override them.
#' @param image Image for surfaces. When `NULL`, use the saved analysis image.
#' @param coord.cols Metadata coordinate columns for surfaces. When omitted,
#' use the saved analysis columns.
#' @param legend.position Legend position for surface plots.
#'
#' @return A `ggplot` or `patchwork` object.
#' @export
#'
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- Seurat::NormalizeData(
#'   visium_human_pancreas_sub,
#'   assay = "Spatial",
#'   verbose = FALSE
#' )
#' spatial <- RunSpatialVariableFeatures(
#'   object = spatial,
#'   assay = "Spatial",
#'   nfeatures = 10,
#'   verbose = FALSE
#' )
#' SpatialVariableFeaturePlot(object = spatial, plot_type = "summary")
SpatialVariableFeaturePlot <- function(
  object = NULL,
  plot_type = c("summary", "surface", "combined"),
  features = NULL,
  nfeatures = 10,
  score_col = "score",
  assay = NULL,
  layer = NULL,
  image = NULL,
  overlay_image = TRUE,
  image.alpha = 1,
  coord.cols = c("col", "row"),
  flip.y = TRUE,
  pt.size = NULL,
  pt.alpha = 0.9,
  stroke = 0.1,
  palette = "Spectral",
  palcolor = NULL,
  legend.position = "right",
  theme_use = "theme_scop",
  theme_args = list(),
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  srt = NULL,
  image.scale = c("lowres", "hires")
) {
  srt <- spatial_resolve_object(
    object = object,
    srt = srt,
    object_missing = missing(object)
  )
  plot_type <- match.arg(plot_type)
  summary_palette <- if (missing(palette)) "Chinese" else palette
  image.scale <- match.arg(image.scale)
  stored <- spatial_variable_get_stored_result(srt)
  spatial_require_coordinate_contract(stored, "RunSpatialVariableFeatures()")
  assay <- assay %||% stored$parameters$assay
  image <- image %||% stored$parameters$image
  if (missing(coord.cols)) coord.cols <- stored$parameters$coord.cols %||% coord.cols
  result <- stored$result
  features <- spatial_variable_plot_features(result, features = features, nfeatures = nfeatures)
  if (identical(plot_type, "summary")) {
    return(spatial_variable_summary_plot(
      result = result,
      features = features,
      score_col = score_col,
      palette = summary_palette,
      palcolor = palcolor,
      legend.position = legend.position,
      theme_use = theme_use,
      theme_args = theme_args
    ))
  }
  if (is.null(layer)) {
    layer <- stored$parameters$layer %||% "data"
  }
  surface_theme <- if (missing(theme_use)) "theme_spatial" else theme_use
  if (identical(plot_type, "surface")) {
    return(spatial_variable_surface_plot(
      srt = srt,
      features = features,
      assay = assay,
      layer = layer,
      image = image,
      image.scale = image.scale,
      overlay_image = overlay_image,
      image.alpha = image.alpha,
      coord.cols = coord.cols,
      flip.y = flip.y,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      stroke = stroke,
      palette = palette,
      palcolor = palcolor,
      legend.position = legend.position,
      theme_use = surface_theme,
      theme_args = theme_args,
      combine = combine,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow
    ))
  }
  check_r("patchwork", verbose = FALSE)
  summary_plot <- spatial_variable_summary_plot(
    result = result,
    features = features,
    score_col = score_col,
    palette = summary_palette,
    palcolor = palcolor,
    legend.position = legend.position,
    theme_use = theme_use,
    theme_args = theme_args
  )
  surface_plot <- spatial_variable_surface_plot(
    srt = srt,
    features = features,
    assay = assay,
    layer = layer,
    image = image,
    image.scale = image.scale,
    overlay_image = overlay_image,
    image.alpha = image.alpha,
    coord.cols = coord.cols,
    flip.y = flip.y,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    stroke = stroke,
    palette = palette,
    palcolor = palcolor,
    legend.position = legend.position,
    theme_use = surface_theme,
    theme_args = theme_args,
    combine = TRUE,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
  wrap_plots <- get_namespace_fun("patchwork", "wrap_plots")
  wrap_plots(summary_plot, surface_plot, ncol = 1)
}

spatial_variable_get_stored_result <- function(srt) {
  stored <- srt@tools[["SpatialVariableFeatures"]]
  if (is.null(stored) || !is.list(stored) || is.null(stored$result)) {
    log_message(
      "No spatial variable feature result is stored in {.code srt@tools[['SpatialVariableFeatures']]}",
      message_type = "error"
    )
  }
  if (!is.data.frame(stored$result) || nrow(stored$result) == 0L) {
    log_message(
      "Stored spatial variable feature result is empty",
      message_type = "error"
    )
  }
  stored
}

spatial_variable_plot_features <- function(result, features = NULL, nfeatures = 10) {
  if (is.null(features)) {
    features <- utils::head(result$feature, nfeatures)
  }
  features <- unique(as.character(features))
  features <- features[!is.na(features) & nzchar(features)]
  if (length(features) == 0L) {
    log_message("No {.arg features} are available for plotting", message_type = "error")
  }
  missing <- setdiff(features, result$feature)
  if (length(missing) > 0L) {
    log_message(
      "Requested feature(s) are not present in stored spatial variable feature results: {.val {missing}}",
      message_type = "error"
    )
  }
  features
}

spatial_variable_summary_plot <- function(
  result,
  features,
  score_col,
  palette,
  palcolor,
  legend.position,
  theme_use,
  theme_args
) {
  if (!score_col %in% colnames(result)) {
    log_message(
      "{.arg score_col} {.val {score_col}} is not present in the stored result",
      message_type = "error"
    )
  }
  df <- result[result$feature %in% features, , drop = FALSE]
  df$feature <- factor(df$feature, levels = rev(features))
  df[[".score"]] <- suppressWarnings(as.numeric(df[[score_col]]))
  has_significance <- ("q_value" %in% colnames(df) && any(is.finite(df$q_value))) ||
    ("p_value" %in% colnames(df) && any(is.finite(df$p_value)))
  df[[".significance"]] <- if ("q_value" %in% colnames(df) && any(is.finite(df$q_value))) {
    -log10(pmax(df$q_value, .Machine$double.xmin))
  } else if ("p_value" %in% colnames(df) && any(is.finite(df$p_value))) {
    -log10(pmax(df$p_value, .Machine$double.xmin))
  } else {
    NA_real_
  }
  cols <- spatial_palette_colors(as.character(features), palette = palette, palcolor = palcolor)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[".score"]], y = .data[["feature"]], color = .data[["feature"]])) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = .data[[".score"]], yend = .data[["feature"]]),
      linewidth = 0.35,
      alpha = 0.5,
      na.rm = TRUE
    ) +
    ggplot2::scale_color_manual(values = cols, drop = FALSE, guide = "none") +
    ggplot2::labs(
      x = score_col,
      y = NULL,
      color = NULL
    ) +
    apply_plot_theme(theme_use = theme_use, theme_args = theme_args, fallback = ggplot2::theme_minimal) +
    ggplot2::theme(legend.position = legend.position)
  if (isTRUE(has_significance)) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(size = .data[[".significance"]]),
        na.rm = TRUE
      ) +
      ggplot2::labs(size = "-log10(q/p)")
  } else {
    p <- p + ggplot2::geom_point(na.rm = TRUE)
  }
  p
}

spatial_variable_surface_plot <- function(
  srt,
  features,
  assay,
  layer,
  image,
  image.scale,
  overlay_image,
  image.alpha,
  coord.cols,
  flip.y,
  pt.size,
  pt.alpha,
  stroke,
  palette,
  palcolor,
  legend.position,
  theme_use,
  theme_args,
  combine,
  nrow,
  ncol,
  byrow
) {
  if (is.null(theme_use)) {
    theme_use <- ggplot2::theme_minimal
  }
  SpatialSpotPlot(
    object = srt,
    features = features,
    assay = assay,
    layer = layer,
    image = image,
    image.scale = image.scale,
    overlay_image = overlay_image,
    image.alpha = image.alpha,
    coord.cols = coord.cols,
    flip.y = flip.y,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    stroke = stroke,
    palette = palette,
    palcolor = palcolor,
    legend.position = legend.position,
    theme_use = theme_use,
    theme_args = theme_args,
    combine = combine,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

spatial_variable_knn_edges <- function(coords, k = 6) {
  k <- min(as.integer(k), nrow(coords) - 1L)
  graph <- spatial_graph_compute(
    coords = coords,
    method = "knn",
    k = k,
    directed = TRUE,
    weight = "binary"
  )
  graph$edges[, c("from", "to"), drop = FALSE]
}

spatial_variable_score_matrix <- function(
  expr,
  edges,
  method = c("moran", "geary"),
  nperm = 0
) {
  method <- match.arg(method)
  from <- edges$from
  to <- edges$to
  statistic <- rep(NA_real_, nrow(expr))
  p_value <- rep(NA_real_, nrow(expr))
  for (i in seq_len(nrow(expr))) {
    x <- as.numeric(expr[i, ])
    statistic[[i]] <- spatial_variable_score_vector(
      x = x,
      from = from,
      to = to,
      method = method
    )
    if (nperm > 0L && is.finite(statistic[[i]])) {
      perm_scores <- replicate(
        nperm,
        spatial_variable_score_vector(
          x = sample(x),
          from = from,
          to = to,
          method = method
        )
      )
      perm_scores <- perm_scores[is.finite(perm_scores)]
      if (length(perm_scores) > 0L) {
        if (identical(method, "moran")) {
          p_value[[i]] <- (sum(perm_scores >= statistic[[i]]) + 1) /
            (length(perm_scores) + 1)
        } else {
          p_value[[i]] <- (sum(perm_scores <= statistic[[i]]) + 1) /
            (length(perm_scores) + 1)
        }
      }
    }
  }
  score <- if (identical(method, "moran")) {
    statistic
  } else {
    1 - statistic
  }
  list(
    statistic = statistic,
    score = score,
    p_value = p_value
  )
}

spatial_variable_score_vector <- function(x, from, to, method) {
  keep <- is.finite(x)
  x_keep <- x
  if (!all(keep)) {
    x_keep <- x[keep]
    keep_edge <- keep[from] & keep[to]
    from <- from[keep_edge]
    to <- to[keep_edge]
  }
  n <- length(x_keep)
  w <- length(from)
  if (n < 3L || w == 0L) {
    return(NA_real_)
  }
  centered <- x - mean(x_keep)
  denom <- sum((if (n == length(x)) centered else centered[keep])^2)
  if (!is.finite(denom) || denom <= 0) {
    return(NA_real_)
  }
  if (identical(method, "moran")) {
    n / w * sum(centered[from] * centered[to]) / denom
  } else {
    (n - 1) / (2 * w) * sum((x[from] - x[to])^2) / denom
  }
}
