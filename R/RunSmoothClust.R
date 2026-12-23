#' @title Run smoothclust spatial domain clustering
#'
#' @description
#' Smooth expression across spatial neighborhoods with the optional
#' `smoothclust` package, then cluster the smoothed profiles into spatial
#' domains with PCA and k-means.
#'
#' @md
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` object.
#' @param assay Assay used for expression. If `NULL`, the default assay is used.
#' @param layer Assay layer used for expression values.
#' @param image Name of the Seurat spatial image. Required when multiple images
#' are present; a single image is selected automatically when `NULL`.
#' @param coord.cols Metadata coordinate columns used when no Seurat image is
#' available.
#' @param features Features to use. If `NULL`, current variable features are
#' used; if no variable features are present, the top `nfeatures` by variance
#' are used.
#' @param nfeatures Number of variance-ranked features to use when
#' `features = NULL` and no variable features are present.
#' @param min_spots Minimum number of spots with non-zero expression required
#' for a feature to be used.
#' @param smooth_method Smoothing method passed to `smoothclust::smoothclust()`.
#' @param bandwidth,k,truncate Smoothing parameters passed to
#' `smoothclust::smoothclust()`. `bandwidth` is a fraction of the larger
#' x or y coordinate span. For uniform smoothing, it defines the radius
#' after scaling by that span. `truncate` is a dimensionless kernel cutoff;
#' `k` counts neighbors other than the focal spot.
#' @param cores Number of workers passed to `smoothclust::smoothclust()`.
#' @param n_clusters Number of spatial domains for k-means clustering. This
#' must be supplied explicitly.
#' @param n_pcs Number of principal components used for k-means.
#' @param center,scale Whether to center and scale features before PCA.
#' @param nstart,iter.max,algorithm Parameters passed to `stats::kmeans()`.
#' @param cluster_colname Metadata column used for smoothclust clusters.
#' @param tool_name Name used to store detailed results in `srt@tools`.
#' @param store_results Whether to store detailed results in `srt@tools`.
#' @param store_smoothed Whether to store the smoothed expression matrix in
#' `srt@tools[[tool_name]]`. This can be large.
#' @param seed Random seed used for k-means.
#' @param verbose Whether to print progress messages.
#' @param coordinate_space Coordinate system used for distance-sensitive
#' smoothing and smoothness calculations. The default is raw acquisition
#' coordinates. Use `"legacy_display"` explicitly to reproduce the
#' display-scaled behavior used before scop 0.9.0.
#' @param ... Additional arguments passed to `smoothclust::smoothclust()`.
#' @details
#' With smoothclust 1.10.0, the upstream defaults normalize before smoothing
#' and apply log2 afterward. When `layer` already contains log-normalized
#' expression, pass `normalize = FALSE, log = FALSE`. To use upstream
#' preprocessing, pass `layer = "counts"`; supply `size_factors` calculated
#' before selecting features so normalization does not depend on that selection.
#' In [RunStandardWorkflow()], pass these settings via `spatial_cluster_params`.
#'
#' Stored results retain a private per-cell identity metadata column for
#' [GetSpatialResult()]. Preserve this column when subsetting or renaming cells.
#' The accessor returns current-cell assignments; stored results and
#' fit parameters remain unchanged.
#'
#' @return A `Seurat` object with smoothclust clusters in metadata. When
#' `store_results = TRUE`, detailed outputs are stored in
#' `srt@tools[[tool_name]]`.
#' @export
#'
#' @examples
#' data(visium_human_pancreas_sub)
#' keep_spots <- unique(round(seq(1, ncol(visium_human_pancreas_sub), length.out = 400)))
#' spatial <- visium_human_pancreas_sub[, keep_spots]
#' spatial <- Seurat::NormalizeData(spatial, assay = "Spatial", verbose = FALSE)
#' spatial <- RunSmoothClust(
#'   spatial,
#'   assay = "Spatial",
#'   n_clusters = 3,
#'   smooth_method = "knn",
#'   coord.cols = c("x", "y"),
#'   k = 6,
#'   nfeatures = 200,
#'   cores = 1,
#'   normalize = FALSE,
#'   log = FALSE,
#'   verbose = FALSE
#' )
#' SpatialSpotPlot(
#'   spatial,
#'   group.by = "SmoothClust_cluster",
#'   overlay_image = FALSE,
#'   coord.cols = c("x", "y"),
#'   pt.size = 1.5
#' )
RunSmoothClust <- function(
  object,
  assay = NULL,
  layer = "data",
  image = NULL,
  coord.cols = c("col", "row"),
  features = NULL,
  nfeatures = 2000,
  min_spots = 5,
  smooth_method = c("uniform", "kernel", "knn"),
  bandwidth = 0.05,
  k = 18,
  truncate = 0.05,
  cores = 1,
  n_clusters,
  n_pcs = 15,
  center = TRUE,
  scale = TRUE,
  nstart = 10,
  iter.max = 100,
  algorithm = "Hartigan-Wong",
  cluster_colname = "SmoothClust_cluster",
  tool_name = "SmoothClust",
  store_results = TRUE,
  store_smoothed = FALSE,
  seed = 11,
  verbose = TRUE,
  coordinate_space = c("raw", "legacy_display"),
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  coordinate_space <- match.arg(coordinate_space)
  log_message(
    "Running smoothclust spatial domain clustering",
    message_type = "running",
    verbose = verbose
  )
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  smooth_method <- match.arg(smooth_method)
  validate_scalar_string(
    cluster_colname,
    "cluster_colname",
    message = "must be a non-empty character string"
  )
  validate_scalar_string(
    tool_name,
    "tool_name",
    message = "must be a non-empty character string"
  )
  nfeatures <- smoothclust_assert_positive_integer(nfeatures, "nfeatures")
  min_spots <- smoothclust_assert_positive_integer(min_spots, "min_spots")
  k <- smoothclust_assert_positive_integer(k, "k")
  cores <- smoothclust_assert_positive_integer(cores, "cores")
  if (missing(n_clusters)) {
    log_message(
      "{.arg n_clusters} must be supplied explicitly",
      message_type = "error"
    )
  }
  n_clusters <- smoothclust_assert_positive_integer(
    n_clusters,
    "n_clusters",
    allow_null = FALSE
  )
  n_pcs <- smoothclust_assert_positive_integer(n_pcs, "n_pcs")
  nstart <- smoothclust_assert_positive_integer(nstart, "nstart")
  iter.max <- smoothclust_assert_positive_integer(iter.max, "iter.max")
  validate_scalar_flag(center, "center")
  validate_scalar_flag(scale, "scale")
  validate_scalar_flag(store_results, "store_results")
  validate_scalar_flag(store_smoothed, "store_smoothed")
  smoothclust_assert_positive_number(bandwidth, "bandwidth")
  smoothclust_assert_positive_number(truncate, "truncate")
  if (truncate >= 1) {
    log_message(
      "{.arg truncate} must be less than 1",
      message_type = "error"
    )
  }

  previous_index <- srt@tools[[tool_name]]$result_index
  spatial_check_identity_columns(srt, tool_name, cluster_colname)

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (!assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "{.arg assay} {.val {assay}} is not present in {.cls Seurat}",
      message_type = "error"
    )
  }

  coords <- spatial_analysis_coords(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space
  )$data
  spots <- intersect(colnames(srt), rownames(coords))
  if (length(spots) == 0L) {
    log_message(
      "No spatial coordinates match cells or spots in {.arg srt}",
      message_type = "error"
    )
  }
  coords <- coords[spots, , drop = FALSE]
  keep_coords <- is.finite(coords$x) & is.finite(coords$y)
  if (!all(keep_coords)) {
    log_message(
      "Drop {.val {sum(!keep_coords)}} spots with missing or non-finite spatial coordinates",
      verbose = verbose
    )
  }
  coords <- coords[keep_coords, , drop = FALSE]
  spots <- rownames(coords)
  if (length(spots) < 3L) {
    log_message(
      "At least three spots with finite coordinates are required",
      message_type = "error"
    )
  }
  if (identical(smooth_method, "knn") && k >= length(spots)) {
    log_message(
      "{.arg k} must be smaller than the number of spots for {.arg smooth_method = 'knn'}",
      message_type = "error"
    )
  }
  if (n_clusters > length(spots)) {
    log_message(
      "{.arg n_clusters} must be no larger than the number of clustered spots",
      message_type = "error"
    )
  }

  expr <- GetAssayData5(srt, assay = assay, layer = layer)
  selected <- smoothclust_select_features(
    srt = srt,
    expr = expr,
    assay = assay,
    spots = spots,
    features = features,
    nfeatures = nfeatures,
    min_spots = min_spots
  )
  expr_use <- as.matrix(expr[selected$features, spots, drop = FALSE])
  expr_use[!is.finite(expr_use)] <- 0

  check_r("lmweber/smoothclust", verbose = FALSE)
  smooth_fun <- get_namespace_fun("smoothclust", "smoothclust")
  smooth_args <- c(
    list(
      input = expr_use,
      spatial_coords = as.matrix(coords[, c("x", "y"), drop = FALSE]),
      method = smooth_method,
      bandwidth = bandwidth,
      k = k,
      truncate = truncate,
      n_threads = cores
    ),
    list(...)
  )
  smooth_args <- smoothclust_filter_args(
    fun = smooth_fun,
    args = smooth_args
  )
  log_message(
    "Run {.pkg smoothclust} with {.val {nrow(expr_use)}} features and {.val {ncol(expr_use)}} spots",
    verbose = verbose
  )
  smoothed <- do.call(smooth_fun, smooth_args)
  smoothed <- smoothclust_normalize_smoothed(
    smoothed = smoothed,
    features = rownames(expr_use),
    spots = colnames(expr_use)
  )

  pca <- smoothclust_run_pca(
    smoothed = smoothed,
    n_pcs = n_pcs,
    center = center,
    scale = scale,
    verbose = verbose
  )
  set.seed(seed)
  km <- stats::kmeans(
    x = pca$embedding,
    centers = n_clusters,
    nstart = nstart,
    iter.max = iter.max,
    algorithm = algorithm
  )
  clusters <- factor(
    paste0("SmoothClust", km$cluster),
    levels = paste0("SmoothClust", sort(unique(km$cluster)))
  )
  names(clusters) <- rownames(pca$embedding)

  cluster_full <- rep(NA_character_, ncol(srt))
  names(cluster_full) <- colnames(srt)
  cluster_full[names(clusters)] <- as.character(clusters)
  cluster_df <- data.frame(
    SmoothClust_cluster = factor(cluster_full, levels = levels(clusters)),
    row.names = colnames(srt)
  )
  colnames(cluster_df) <- cluster_colname
  srt <- Seurat::AddMetaData(srt, metadata = cluster_df)

  smoothness <- smoothclust_smoothness_metric(
    coords = coords[names(clusters), , drop = FALSE],
    labels = as.integer(clusters),
    k = min(6L, length(clusters) - 1L)
  )

  if (isTRUE(store_results)) {
    srt@tools[[tool_name]] <- list(
      clusters = data.frame(
        cell = names(clusters),
        cluster = as.character(clusters),
        stringsAsFactors = FALSE
      ),
      coords = coords,
      features = selected$features,
      feature_selection = selected$summary,
      pca = pca,
      kmeans = km,
      smoothness = smoothness,
      parameters = list(
        assay = assay,
        layer = layer,
        image = image,
        coord.cols = coord.cols,
        coordinate_space = coordinate_space,
        nfeatures = nfeatures,
        min_spots = min_spots,
        smooth_method = smooth_method,
        bandwidth = bandwidth,
        k = k,
        truncate = truncate,
        cores = cores,
        n_clusters = n_clusters,
        n_pcs = pca$n_pcs,
        center = center,
        scale = scale,
        nstart = nstart,
        iter.max = iter.max,
        algorithm = algorithm,
        cluster_colname = cluster_colname,
        tool_name = tool_name,
        store_smoothed = store_smoothed,
        seed = seed
      )
    )
    srt@tools[[tool_name]]$result_index <- list(
      method = "SmoothClust",
      cluster_colname = cluster_colname,
      cells = names(clusters)
    )
    srt <- spatial_record_cell_identity(srt, tool_name, previous_index)
    srt@tools[[tool_name]] <- spatial_tag_coordinate_contract(srt@tools[[
      tool_name
    ]])
    if (isTRUE(store_smoothed)) {
      srt@tools[[tool_name]][["smoothed"]] <- smoothed
    }
  }

  log_message(
    "{.pkg smoothclust} clusters stored in metadata column {.val {cluster_colname}}",
    message_type = "success",
    verbose = verbose
  )
  srt
}

smoothclust_select_features <- function(
  srt,
  expr,
  assay,
  spots,
  features = NULL,
  nfeatures = 2000,
  min_spots = 5
) {
  source <- "features"
  if (is.null(features)) {
    features <- SeuratObject::VariableFeatures(srt, assay = assay)
    source <- "variable_features"
    if (length(features) == 0L) {
      expr_spots <- expr[, spots, drop = FALSE]
      feature_vars <- fast_row_vars(expr_spots)
      feature_vars[!is.finite(feature_vars)] <- -Inf
      ordered <- order(feature_vars, decreasing = TRUE)
      features <- rownames(expr_spots)[utils::head(ordered, nfeatures)]
      source <- "variance"
    }
  }
  features <- unique(as.character(features))
  features <- features[!is.na(features) & nzchar(features)]
  features <- intersect(features, rownames(expr))
  if (length(features) == 0L) {
    log_message(
      "No requested {.arg features} are present in assay {.val {assay}}",
      message_type = "error"
    )
  }
  if (length(features) > nfeatures) {
    features <- utils::head(features, nfeatures)
  }

  expr_use <- expr[features, spots, drop = FALSE]
  expressed_spots <- Matrix::rowSums(expr_use > 0)
  keep <- expressed_spots >= min_spots
  if (!any(keep)) {
    log_message(
      "No features are expressed in at least {.val {min_spots}} spots",
      message_type = "error"
    )
  }
  features <- features[keep]
  list(
    features = features,
    summary = data.frame(
      feature = features,
      source = source,
      n_spots = as.integer(expressed_spots[keep]),
      stringsAsFactors = FALSE
    )
  )
}

smoothclust_normalize_smoothed <- function(smoothed, features, spots) {
  if (inherits(smoothed, "SpatialExperiment")) {
    log_message(
      "{.pkg smoothclust} returned a SpatialExperiment for matrix input",
      message_type = "error"
    )
  }
  smoothed <- as.matrix(smoothed)
  if (nrow(smoothed) != length(features) || ncol(smoothed) != length(spots)) {
    log_message(
      "{.pkg smoothclust} returned a smoothed matrix with unexpected dimensions",
      message_type = "error"
    )
  }
  rownames(smoothed) <- features
  colnames(smoothed) <- spots
  smoothed[!is.finite(smoothed)] <- 0
  smoothed
}

smoothclust_run_pca <- function(
  smoothed,
  n_pcs = 15,
  center = TRUE,
  scale = TRUE,
  verbose = TRUE
) {
  vars <- fast_row_vars(smoothed)
  keep <- is.finite(vars) & vars > 0
  if (!any(keep)) {
    log_message(
      "Smoothed expression has no variable features for PCA",
      message_type = "error"
    )
  }
  if (!all(keep)) {
    log_message(
      "Drop {.val {sum(!keep)}} features with zero variance after smoothing",
      verbose = verbose
    )
  }
  mat <- t(smoothed[keep, , drop = FALSE])
  max_pcs <- min(nrow(mat), ncol(mat))
  if (max_pcs < 1L) {
    log_message(
      "At least one feature and one spot are required for PCA",
      message_type = "error"
    )
  }
  n_pcs_use <- min(n_pcs, max_pcs)
  pca <- stats::prcomp(
    mat,
    center = center,
    scale. = scale,
    rank. = n_pcs_use
  )
  list(
    embedding = pca$x,
    rotation = pca$rotation,
    sdev = pca$sdev[seq_len(n_pcs_use)],
    center = pca$center,
    scale = pca$scale,
    features = colnames(mat),
    n_pcs = n_pcs_use
  )
}

smoothclust_smoothness_metric <- function(coords, labels, k = 6L) {
  if (length(labels) < 2L || k < 1L) {
    return(list(
      n_discordant = rep(NA_real_, length(labels)),
      mean_discordant = NA_real_
    ))
  }
  smooth_metric <- tryCatch(
    get_namespace_fun("smoothclust", "smoothness_metric"),
    error = function(e) NULL
  )
  if (!is.null(smooth_metric)) {
    return(tryCatch(
      smooth_metric(
        spatial_coords = as.matrix(coords[, c("x", "y"), drop = FALSE]),
        labels = labels,
        k = k
      ),
      error = function(e) smoothclust_calc_smoothness(coords, labels, k)
    ))
  }
  smoothclust_calc_smoothness(coords, labels, k)
}

smoothclust_calc_smoothness <- function(coords, labels, k = 6L) {
  k <- min(as.integer(k), nrow(coords) - 1L)
  graph <- spatial_graph_compute(
    coords = coords,
    method = "knn",
    k = k,
    directed = TRUE,
    weight = "binary"
  )
  discordant <- as.integer(labels[graph$edges$to] != labels[graph$edges$from])
  totals <- rowsum(discordant, graph$edges$from, reorder = FALSE)
  n_discordant <- integer(nrow(coords))
  n_discordant[as.integer(rownames(totals))] <- totals[, 1L]
  list(
    n_discordant = as.integer(n_discordant),
    mean_discordant = mean(n_discordant)
  )
}

smoothclust_filter_args <- function(fun, args) {
  formals_use <- tryCatch(names(formals(fun)), error = function(e) NULL)
  if (is.null(formals_use) || "..." %in% formals_use) {
    return(args)
  }
  args[names(args) %in% formals_use]
}


smoothclust_assert_positive_integer <- function(
  x,
  arg,
  allow_null = FALSE
) {
  if (is.null(x) && isTRUE(allow_null)) {
    return(NULL)
  }
  if (
    is.null(x) ||
      length(x) != 1L ||
      !is.numeric(x) ||
      is.na(x) ||
      x < 1 ||
      x != floor(x)
  ) {
    log_message(
      "{.arg {arg}} must be a single positive integer",
      message_type = "error"
    )
  }
  as.integer(x)
}

smoothclust_assert_positive_number <- function(x, arg) {
  if (
    length(x) != 1L ||
      !is.numeric(x) ||
      is.na(x) ||
      !is.finite(x) ||
      x <= 0
  ) {
    log_message(
      "{.arg {arg}} must be a single positive number",
      message_type = "error"
    )
  }
  invisible(TRUE)
}
