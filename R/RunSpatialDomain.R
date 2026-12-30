#' @title Identify spatial tissue domains
#'
#' @description
#' Unified single-method entry point for spatial domain clustering on a spatial
#' `Seurat` object. Dispatches to [RunBayesSpace()], [RunBANKSY()], or
#' [RunSmoothClust()] while preserving each backend's native result storage and
#' [GetSpatialResult()] compatibility. To compare multiple spatial domain
#' methods against a gold standard, use [RunBenchmark()] with
#' `task = "spatial_domain"`.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param object A spatial `Seurat` object.
#' @param method Spatial domain clustering method. One of `"BayesSpace"`,
#'   `"BANKSY"`, or `"SmoothClust"` (case insensitive).
#' @param n_clusters Number of spatial domains for `"BayesSpace"` (forwarded as
#'   `q` unless `q` is supplied in `...`) and `"SmoothClust"`. `"BANKSY"`
#'   determines cluster granularity via `resolution` and rejects `n_clusters`.
#' @param assay Assay name to use. `NULL` uses the backend default.
#' @param image Spatial image name. `NULL` uses the backend default.
#' @param coord.cols Metadata coordinate columns used when no spatial image is
#'   selected.
#' @param cluster_colname Optional metadata column name for predicted domain
#'   labels. `NULL` keeps the selected method's default column name.
#' @param ... Method-specific arguments forwarded to [RunBayesSpace()],
#'   [RunBANKSY()], or [RunSmoothClust()].
#'
#' @return A `Seurat` object with spatial domain assignments and method-specific
#'   results stored in metadata and `object@tools`.
#'
#' @seealso [RunBayesSpace], [RunBANKSY], [RunSmoothClust], [GetSpatialResult],
#'   [RunBenchmark], [BenchmarkPlot], [SpatialSpotPlot]
#' @export
#'
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' spatial <- RunSpatialDomain(
#'   visium_human_pancreas_sub,
#'   method = "BANKSY",
#'   layer = "counts",
#'   resolution = 0.5
#' )
#' SpatialSpotPlot(spatial, group.by = "BANKSY_cluster")
#' }
RunSpatialDomain <- function(
  object,
  method = c("BayesSpace", "BANKSY", "SmoothClust"),
  n_clusters = NULL,
  assay = NULL,
  image = NULL,
  coord.cols = c("col", "row"),
  cluster_colname = NULL,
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
  if (!missing(method)) {
    validate_scalar_string(method, "method")
  }
  method_use <- spatial_domain_resolve_method(method)
  dots <- list(...)
  validate_method_arguments(dots)

  common_args <- list(
    object = srt,
    assay = assay,
    image = image,
    coord.cols = coord.cols,
    verbose = verbose
  )
  if (!is.null(cluster_colname)) {
    validate_scalar_string(cluster_colname, "cluster_colname")
    common_args$cluster_colname <- cluster_colname
  }

  if (identical(method_use, "BayesSpace")) {
    if (!"q" %in% names(dots)) {
      if (is.null(n_clusters)) {
        log_message(
          "{.arg n_clusters} (or {.arg q}) is required when {.arg method = 'BayesSpace'}",
          message_type = "error"
        )
      }
      dots$q <- n_clusters
    } else if (!is.null(n_clusters)) {
      log_message(
        "Supply either {.arg n_clusters} or {.arg q} for {.val BayesSpace}, not both",
        message_type = "error"
      )
    }
    args <- c(common_args, dots)
    return(do.call(RunBayesSpace, args))
  }

  if (identical(method_use, "BANKSY")) {
    if (!is.null(n_clusters)) {
      log_message(
        "{.val BANKSY} controls cluster granularity via {.arg resolution} and does not accept {.arg n_clusters}",
        message_type = "error"
      )
    }
    args <- c(common_args, dots)
    return(do.call(RunBANKSY, args))
  }

  if (is.null(n_clusters)) {
    log_message(
      "{.arg n_clusters} is required when {.arg method = 'SmoothClust'}",
      message_type = "error"
    )
  }
  args <- c(common_args, list(n_clusters = n_clusters), dots)
  do.call(RunSmoothClust, args)
}

spatial_domain_resolve_method <- function(method) {
  if (!is.character(method) || length(method) == 0L || is.na(method[[1L]])) {
    log_message(
      "{.arg method} must be one of {.val {c('BayesSpace', 'BANKSY', 'SmoothClust')}}",
      message_type = "error"
    )
  }
  aliases <- c(
    bayesspace = "BayesSpace",
    runbayesspace = "BayesSpace",
    banksy = "BANKSY",
    runbanksy = "BANKSY",
    smoothclust = "SmoothClust",
    runsmoothclust = "SmoothClust"
  )
  key <- tolower(trimws(method[[1L]]))
  if (!key %in% names(aliases)) {
    log_message(
      "Unknown spatial domain method {.val {method[[1L]]}}. Supported methods are {.val {c('BayesSpace', 'BANKSY', 'SmoothClust')}}",
      message_type = "error"
    )
  }
  unname(aliases[[key]])
}
