#' @rdname RunGRN-methods
#' @export
RunLEAP <- function(object, pseudotime, ...) {
  RunGRN(object, methods = "leap", pseudotime = pseudotime, ...)
}

infer_leap <- function(
  expression,
  pseudotime,
  max_lag_prop = 1 / 3,
  MAC_cutoff = 0,
  method = c("exact", "fft")
) {
  check_r(
    "mengxu98/LEAP@f18632462be4bdcb521ed9c8e0deac5f9fc50824",
    strict = TRUE,
    verbose = FALSE
  )
  mac_counter <- get_namespace_fun("LEAP", "MAC_counter")
  method <- match.arg(method)
  if (
    length(max_lag_prop) != 1L ||
      !is.finite(max_lag_prop) ||
      max_lag_prop <= 0 ||
      max_lag_prop >= 1 ||
      length(MAC_cutoff) != 1L ||
      !is.finite(MAC_cutoff) ||
      MAC_cutoff < 0
  ) {
    stop(
      "LEAP requires 0 < max_lag_prop < 1 and a nonnegative MAC_cutoff.",
      call. = FALSE
    )
  }

  branches <- lapply(seq_len(ncol(pseudotime)), function(branch) {
    cells <- which(is.finite(pseudotime[, branch]))
    cells[order(
      pseudotime[cells, branch],
      colnames(expression)[cells],
      method = "radix"
    )]
  })
  branches <- unique(branches[lengths(branches) >= 3L])
  if (!length(branches)) {
    stop(
      "LEAP needs a trajectory with at least three finite-time cells.",
      call. = FALSE
    )
  }

  fits <- lapply(branches, function(cells) {
    input <- expression[, cells, drop = FALSE]
    n_time <- ncol(input)
    max_lag <- as.integer(floor(n_time * max_lag_prop))
    window <- n_time - max_lag
    n_genes <- nrow(input)
    run <- mac_counter
    if (
      is.matrix(input) &&
        is.double(input) &&
        n_genes >= 2L &&
        max_lag >= 1L &&
        window >= 2L &&
        getOption("matprod", "default") %in% c("default", "blas") &&
        isTRUE(max(abs(input)) < sqrt(.Machine$double.xmax / (4 * window)))
    ) {
      e <- new.env(parent = environment(mac_counter))
      environment(run) <- e
      e$MAC_lags <- function(data, max_lag_prop = 1 / 3, symmetric = FALSE) {
        n_t <- ncol(data)
        ml <- as.integer(floor(n_t * max_lag_prop))
        w <- n_t - ml
        data_0 <- data[, seq_len(w), drop = FALSE]
        means_0 <- rowMeans(data_0)
        cent_0_t <- data_0 - means_0
        cent_0 <- base::t(cent_0_t)
        cor_0 <- as.matrix(stats::cor(cent_0))
        if (identical(method, "fft")) {
          rm(data_0, cent_0_t, cent_0)
          res <- leap_mac_lags_fft_cpp(
            data = data,
            cor0 = cor_0,
            max_lag = ml,
            symmetric = isTRUE(symmetric)
          )
          rownames(res) <- rownames(cor_0)
          return(res)
        }
        group <- rep(1, w)
        rsx_0 <- as.numeric(rowsum(cent_0, group))
        rsx2_0 <- as.numeric(rowsum(cent_0^2, group))
        res <- leap_mac_lags_exact_cpp(
          data = data,
          cor0 = cor_0,
          cent0_t = cent_0_t,
          rsx0 = rsx_0,
          rsx2_0 = rsx2_0,
          max_lag = ml,
          symmetric = isTRUE(symmetric)
        )
        rownames(res) <- rownames(cor_0)
        res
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
        regulator = character(),
        target = character(),
        weight = numeric(),
        lag = numeric(),
        signed_weight = numeric()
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
    parameters = list(
      max_lag_prop = max_lag_prop,
      MAC_cutoff = MAC_cutoff,
      method = method,
      branches = ordered_cells
    ),
    genes = rownames(expression),
    cells = colnames(expression)
  )
}
