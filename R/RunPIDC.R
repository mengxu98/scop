#' @rdname RunGRN-methods
#' @export
RunPIDC <- function(object, ...) {
  RunGRN(object, methods = "pidc", ...)
}

infer_pidc <- function(expression, regulators, targets, arguments, config) {
  source <- config$external_sources[["entry"]]
  if (is.null(source)) {
    check_r("PIDC", strict = TRUE, install = FALSE, verbose = FALSE)
    pidc <- get_namespace_fun("PIDC", "PIDC")
    implementation <- "PIDC::PIDC"
    versions <- c(PIDC = as.character(utils::packageVersion("PIDC")))
  } else {
    upstream <- new.env(parent = baseenv())
    upstream$is <- methods::is
    upstream$as <- methods::as
    upstream$ecdf <- stats::ecdf
    sys.source(source, envir = upstream)
    pidc <- upstream$PIDC
    if (!is.function(pidc)) {
      stop("The selected PIDC.R does not define PIDC().", call. = FALSE)
    }
    implementation <- "PIDC.R"
    versions <- c(PIDC_source_md5 = unname(tools::md5sum(source)))
  }
  nonconstant <- fast_row_sds(expression) > 0
  expression <- expression[nonconstant, , drop = FALSE]
  regulators <- intersect(regulators, rownames(expression))
  targets <- intersect(targets, rownames(expression))
  if (length(regulators) < 2L || !length(targets)) {
    stop(
      "PIDC needs at least two nonconstant regulators and one target.",
      call. = FALSE
    )
  }
  log_scale <- arguments$log_scale %||% FALSE
  if (!is.logical(log_scale) || length(log_scale) != 1L || is.na(log_scale)) {
    stop("PIDC log_scale must be TRUE or FALSE.", call. = FALSE)
  }
  fit <- pidc(
    expression,
    regulators = regulators,
    targets = targets,
    logScale = log_scale,
    ncores = config$cores,
    diag = "auto",
    verbose = config$verbose
  )
  list(
    edges = grn_rna_matrix_edges(fit),
    parameters = list(log_scale = log_scale),
    implementation = implementation,
    package_versions = versions
  )
}
