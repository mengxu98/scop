#' @rdname RunGRN-methods
#' @export
RunLEAP <- function(object, pseudotime, ...) {
  RunGRN(object, methods = "leap", pseudotime = pseudotime, ...)
}

infer_leap <- function(expression, pseudotime, max_lag_prop = 1 / 3, MAC_cutoff = 0) {
  check_r("mengxu98/LEAP@f18632462be4bdcb521ed9c8e0deac5f9fc50824", strict = TRUE, verbose = FALSE)
  mac_counter <- get_namespace_fun("LEAP", "MAC_counter")
  if (length(max_lag_prop) != 1L || !is.finite(max_lag_prop) ||
    max_lag_prop <= 0 || max_lag_prop >= 1 ||
    length(MAC_cutoff) != 1L || !is.finite(MAC_cutoff) || MAC_cutoff < 0) {
    stop("LEAP requires 0 < max_lag_prop < 1 and a nonnegative MAC_cutoff.", call. = FALSE)
  }

  branches <- lapply(seq_len(ncol(pseudotime)), function(branch) {
    cells <- which(is.finite(pseudotime[, branch]))
    cells[order(pseudotime[cells, branch], colnames(expression)[cells], method = "radix")]
  })
  branches <- unique(branches[lengths(branches) >= 3L])
  if (!length(branches)) {
    stop("LEAP needs a trajectory with at least three finite-time cells.", call. = FALSE)
  }

  fits <- lapply(branches, function(cells) {
    input <- expression[, cells, drop = FALSE]
    window <- length(cells) - floor(length(cells) * max_lag_prop)
    n_genes <- nrow(input)
    run <- mac_counter
    if (is.matrix(input) && is.double(input) && n_genes >= 64L &&
        window > n_genes && window < length(cells) &&
        getOption("matprod", "default") %in% c("default", "blas") &&
        isTRUE(max(abs(input)) < sqrt(.Machine$double.xmax / (4 * window)))) {
      e <- new.env(parent = environment(mac_counter))
      mac_lags <- get_namespace_fun("LEAP", "MAC_lags")
      environment(run) <- environment(mac_lags) <- e
      e$MAC_lags <- mac_lags
      cached <- transposed <- NULL
      e$t <- function(x) {
        if (is.matrix(x) && nrow(x) == window && ncol(x) == n_genes) {
          if (!identical(x, cached)) {
            cached <<- x
            transposed <<- base::t(x)
          }
          return(transposed)
        }
        base::t(x)
      }
      available <- TRUE
      e$`%*%` <- function(x, y) {
        if (available && is.matrix(x) && is.matrix(y) &&
            nrow(x) == n_genes && ncol(x) == window &&
            nrow(y) == window && ncol(y) == n_genes) {
          out <- leap_ordered_product(x, y)
          if (!is.null(out)) {
            if (!is.null(rownames(x)) || !is.null(colnames(y))) {
              dimnames(out) <- list(rownames(x), colnames(y))
            }
            return(out)
          }
          available <<- FALSE
        }
        base::`%*%`(x, y)
      }
    }
    run(
      input,
      max_lag_prop = max_lag_prop,
      MAC_cutoff = MAC_cutoff,
      lag_matrix = FALSE,
      symmetric = FALSE
    )
  })
  ordered_cells <- lapply(branches, function(cells) colnames(expression)[cells])
  tables <- lapply(fits, function(fit) {
    fit <- as.matrix(fit)
    if (!nrow(fit)) {
      return(data.frame(
        regulator = character(), target = character(), weight = numeric(),
        lag = numeric(), signed_weight = numeric()
      ))
    }
    data.frame(
      regulator = rownames(expression)[fit[, "Row gene index"]],
      target = rownames(expression)[fit[, "Column gene index"]],
      weight = as.numeric(fit[, "Correlation"]),
      lag = as.numeric(fit[, "Lag"]),
      signed_weight = as.numeric(fit[, "Correlation"])
    )
  })
  edges <- do.call(rbind, tables)
  edges <- edges[is.finite(edges$weight), , drop = FALSE]
  edges <- edges[order(-abs(edges$weight), method = "radix"), , drop = FALSE]
  edges <- edges[!duplicated(edges[c("regulator", "target")]), , drop = FALSE]

  list(
    branches = fits,
    ordered_cells = ordered_cells,
    implementation = "LEAP::MAC_counter",
    package_versions = c(LEAP = as.character(utils::packageVersion("LEAP"))),
    edges = edges,
    parameters = list(max_lag_prop = max_lag_prop, MAC_cutoff = MAC_cutoff, branches = ordered_cells),
    genes = rownames(expression),
    cells = colnames(expression)
  )
}
