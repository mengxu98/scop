#' @title Run spatial spot deconvolution
#'
#' @description
#' Unified single-method entry point for spot-level spatial transcriptomics
#' deconvolution on a spatial `Seurat` object. Dispatches to [RunRCTD()],
#' [RunCARD()], [RunSPOTlight()], [RunCell2location()], or [RunSTdeconvolve()],
#' pairing symmetrically with [SpatialDeconvolutionPlot()]. For bulk
#' `SummarizedExperiment` deconvolution, use [RunDeconvolution()] and
#' [DeconvolutionPlot()].
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param object A spatial `Seurat` object.
#' @param method Spatial deconvolution method. One of `"RCTD"`, `"CARD"`,
#'   `"SPOTlight"`, `"Cell2location"`, or `"STdeconvolve"` (case insensitive).
#' @param reference Single-cell reference `Seurat` object. Required for
#'   `"RCTD"`, `"CARD"`, and `"SPOTlight"`, optional for `"Cell2location"`
#'   (when `reference_signatures` is provided), and not used by reference-free
#'   `"STdeconvolve"`.
#' @param reference_label Metadata column in `reference` defining reference cell
#'   types.
#' @param assay Spatial assay name. `NULL` uses the backend default.
#' @param layer Assay layer used for spatial expression counts.
#' @param features Optional subset of features used for deconvolution.
#' @param tool_name Optional `object@tools` key for storing the deconvolution
#'   result. `NULL` uses the selected method's default tool name.
#' @param ... Method-specific arguments forwarded to the selected backend.
#'
#' @return A `Seurat` object with spot-level cell-type proportions stored in
#'   metadata and `object@tools[[tool_name]]`, ready for
#'   [SpatialDeconvolutionPlot()].
#'
#' @seealso [SpatialDeconvolutionPlot], [RunDeconvolution], [RunRCTD],
#'   [RunCARD], [RunSPOTlight], [RunCell2location], [RunSTdeconvolve]
#' @export
#'
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' data(panc8_sub)
#' spatial <- RunSpatialDeconvolution(
#'   visium_human_pancreas_sub,
#'   method = "RCTD",
#'   reference = panc8_sub,
#'   reference_label = "celltype",
#'   assay = "Spatial",
#'   reference_assay = "RNA"
#' )
#' SpatialDeconvolutionPlot(spatial, tool_name = "RCTD", plot_type = "dominant")
#' }
RunSpatialDeconvolution <- function(
  object,
  method = c("RCTD", "CARD", "SPOTlight", "Cell2location", "STdeconvolve"),
  reference = NULL,
  reference_label = "celltype",
  assay = NULL,
  layer = "counts",
  features = NULL,
  tool_name = NULL,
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
  method_use <- spatial_deconvolution_resolve_method(method)
  dots <- list(...)
  validate_method_arguments(dots)

  common_args <- list(
    object = srt,
    assay = assay,
    layer = layer,
    features = features,
    verbose = verbose
  )
  if (!is.null(tool_name)) {
    validate_scalar_string(tool_name, "tool_name")
    common_args$tool_name <- tool_name
  }

  if (identical(method_use, "STdeconvolve")) {
    if (!is.null(reference)) {
      log_message(
        "{.val STdeconvolve} is reference-free and does not accept {.arg reference}",
        message_type = "error"
      )
    }
    args <- c(common_args, dots)
    return(do.call(RunSTdeconvolve, args))
  }

  if (identical(method_use, "Cell2location")) {
    has_sig <- "reference_signatures" %in%
      names(dots) &&
      !is.null(dots$reference_signatures)
    if (is.null(reference) && !has_sig) {
      log_message(
        "{.val Cell2location} requires either {.arg reference} or {.arg reference_signatures}",
        message_type = "error"
      )
    }
    args <- c(
      common_args,
      list(reference = reference, reference_label = reference_label),
      dots
    )
    return(do.call(RunCell2location, args))
  }

  if (is.null(reference)) {
    log_message(
      "{.arg reference} is required when {.arg method = {.val {method_use}}}",
      message_type = "error"
    )
  }

  runner <- switch(
    method_use,
    RCTD = RunRCTD,
    CARD = RunCARD,
    SPOTlight = RunSPOTlight
  )
  args <- c(
    common_args,
    list(reference = reference, reference_label = reference_label),
    dots
  )
  do.call(runner, args)
}

spatial_deconvolution_resolve_method <- function(method) {
  supported <- c("RCTD", "CARD", "SPOTlight", "Cell2location", "STdeconvolve")
  if (!is.character(method) || length(method) == 0L || is.na(method[[1L]])) {
    log_message(
      "{.arg method} must be one of {.val {supported}}",
      message_type = "error"
    )
  }
  aliases <- c(
    rctd = "RCTD",
    runrctd = "RCTD",
    card = "CARD",
    runcard = "CARD",
    spotlight = "SPOTlight",
    runspotlight = "SPOTlight",
    cell2location = "Cell2location",
    runcell2location = "Cell2location",
    stdeconvolve = "STdeconvolve",
    runstdeconvolve = "STdeconvolve"
  )
  key <- tolower(trimws(method[[1L]]))
  if (!key %in% names(aliases)) {
    log_message(
      "Unknown spatial deconvolution method {.val {method[[1L]]}}. Supported methods are {.val {supported}}",
      message_type = "error"
    )
  }
  unname(aliases[[key]])
}
