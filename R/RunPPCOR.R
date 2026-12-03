#' @rdname RunGRN-methods
#' @export
RunPPCOR <- function(object, ...) {
  RunGRN(object, methods = "ppcor", ...)
}

infer_ppcor <- function(expression, arguments, regulators, targets) {
  check_r("ppcor", strict = TRUE, verbose = FALSE)
  method <- arguments$method %||% "spearman"
  if (!method %in% c("spearman", "pearson", "kendall")) {
    stop("Invalid ppcor method.", call. = FALSE)
  }
  expression <- expression[apply(expression, 1L, stats::sd) > 0, , drop = FALSE]
  if (nrow(expression) < 2L) {
    stop("PPCOR needs at least two nonconstant genes.", call. = FALSE)
  }
  fit <- get_namespace_fun("ppcor", "pcor")(t(expression), method = method)
  genes <- rownames(expression)
  rows <- which(genes %in% regulators)
  cols <- which(genes %in% targets)
  estimate <- if (length(rows) == length(genes) && length(cols) == length(genes)) {
    fit$estimate
  } else {
    fit$estimate[rows, cols, drop = FALSE]
  }
  index <- which(!is.na(estimate), arr.ind = TRUE)
  row <- rows[index[, 1L]]
  col <- cols[index[, 2L]]
  keep <- row != col
  index <- cbind(row[keep], col[keep])
  edges <- data.frame(
    regulator = genes[index[, 1L]], target = genes[index[, 2L]],
    weight = as.numeric(fit$estimate[index]), p_value = as.numeric(fit$p.value[index]),
    statistic = as.numeric(fit$statistic[index]), stringsAsFactors = FALSE
  )
  list(
    edges = edges,
    extra = list(sample_size = fit$n, variables = fit$gp, method = fit$method),
    parameters = list(method = method),
    implementation = "ppcor::pcor",
    package_versions = c(ppcor = as.character(utils::packageVersion("ppcor")))
  )
}
