#' @rdname RunGRN-methods
#' @export
RunPPCOR <- function(object, ...) {
  RunGRN(object, methods = "ppcor", ...)
}

infer_ppcor <- function(
  expression,
  arguments,
  regulators,
  targets,
  backend = NULL
) {
  check_r("ppcor", strict = TRUE, verbose = FALSE)
  method <- arguments$method %||% "spearman"
  if (!method %in% c("spearman", "pearson", "kendall")) {
    stop("Invalid ppcor method.", call. = FALSE)
  }
  expression <- expression[fast_row_sds(expression) > 0, , drop = FALSE]
  if (nrow(expression) < 2L) {
    stop("PPCOR needs at least two nonconstant genes.", call. = FALSE)
  }
  n <- ncol(expression)
  p <- nrow(expression)
  fit <- NULL
  if (
    identical(backend, "native") &&
      method == "spearman" &&
      n > p &&
      n <= 200000L
  ) {
    covariance <- ppcor_rank_covariance(
      t(matrixStats::rowRanks(
        expression,
        ties.method = "average",
        useNames = TRUE
      )) -
        (n + 1) / 2,
      isTRUE(.Machine$longdouble.digits > .Machine$double.digits)
    )
    precision <- if (det(covariance) >= .Machine$double.eps) {
      tryCatch(solve(covariance), error = function(e) NULL)
    } else {
      NULL
    }
    rm(covariance)
    diagonal <- if (is.null(precision)) NA_real_ else diag(precision)
    if (all(is.finite(diagonal) & diagonal > 0)) {
      association <- -stats::cov2cor(precision)
      rm(precision)
      diag(association) <- 1
      if (all(is.finite(association)) && !any(abs(association) > 1)) {
        fit <- list(estimate = association, n = n, gp = p - 2, method = method)
      }
      rm(association)
    }
  }
  native <- !is.null(fit)
  if (!native) {
    fit <- get_namespace_fun("ppcor", "pcor")(t(expression), method = method)
  }
  genes <- rownames(expression)
  rows <- which(genes %in% regulators)
  cols <- which(genes %in% targets)
  estimate <- if (
    length(rows) == length(genes) && length(cols) == length(genes)
  ) {
    fit$estimate
  } else {
    fit$estimate[rows, cols, drop = FALSE]
  }
  index <- which(!is.na(estimate), arr.ind = TRUE)
  row <- rows[index[, 1L]]
  col <- cols[index[, 2L]]
  keep <- row != col
  index <- cbind(row[keep], col[keep])
  weight <- as.numeric(fit$estimate[index])
  if (native) {
    statistic <- weight * sqrt((n - p) / (1 - weight^2))
    p_value <- 2 * stats::pt(-abs(statistic), n - p)
  } else {
    statistic <- as.numeric(fit$statistic[index])
    p_value <- as.numeric(fit$p.value[index])
  }
  edges <- data.frame(
    regulator = genes[index[, 1L]],
    target = genes[index[, 2L]],
    weight = weight,
    p_value = p_value,
    statistic = statistic,
    stringsAsFactors = FALSE
  )
  list(
    edges = edges,
    extra = list(sample_size = fit$n, variables = fit$gp, method = fit$method),
    parameters = list(method = method),
    implementation = if (native) "scop::ppcor/native" else "ppcor::pcor",
    package_versions = c(ppcor = as.character(utils::packageVersion("ppcor")))
  )
}
