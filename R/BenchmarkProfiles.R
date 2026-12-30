benchmark_mean_defined <- function(x) {
  if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
}

benchmark_top_weights <- function(x, k) {
  if (!length(x)) {
    return(numeric())
  }
  k <- min(k, length(x))
  bound <- sort(x, decreasing = TRUE)[k]
  (x > bound) + (x == bound) * ((k - sum(x > bound)) / sum(x == bound))
}

benchmark_profile_average <- function(matrix, sample_map) {
  if (is.null(sample_map)) {
    return(matrix)
  }
  grouped_column_means(
    matrix,
    benchmark_unit_vector(sample_map, colnames(matrix), "sample_map")
  )
}

benchmark_profile_align <- function(
  predicted,
  truth,
  sample_map = NULL,
  feature_map = NULL
) {
  y <- benchmark_numeric_matrix(truth, "reference matrix", TRUE)
  x <- benchmark_numeric_matrix(predicted, "prediction matrix", TRUE)
  if (!is.null(feature_map)) {
    if (
      !is.character(feature_map) ||
        !length(feature_map) ||
        is.null(names(feature_map)) ||
        anyNA(names(feature_map)) ||
        any(!nzchar(trimws(names(feature_map)))) ||
        anyDuplicated(names(feature_map)) ||
        anyNA(feature_map) ||
        any(!nzchar(trimws(feature_map))) ||
        anyDuplicated(feature_map)
    ) {
      stop(
        "Supply a one-to-one named feature_map from predictions to reference identifiers.",
        call. = FALSE
      )
    }
    idx <- intersect(rownames(x), names(feature_map))
    x <- x[idx, , drop = FALSE]
    rownames(x) <- unname(feature_map[idx])
  }
  x <- benchmark_profile_average(x, sample_map)
  features <- intersect(rownames(y), rownames(x))
  units <- intersect(colnames(y), colnames(x))
  if (!length(features) || !length(units)) {
    stop("No common feature or sample identifiers.", call. = FALSE)
  }
  list(
    x = x[features, units, drop = FALSE],
    y = y[features, units, drop = FALSE],
    support_hash = rlang::hash(list(
      sort(features, method = "radix"),
      sort(units, method = "radix")
    )),
    full_truth = y,
    features = features,
    units = units,
    all_features = rownames(y),
    all_units = colnames(y),
    coverage = benchmark_observations(
      c(
        feature_coverage = length(features) / nrow(y),
        sample_coverage = length(units) / ncol(y)
      ),
      dim(y),
      category = "completeness",
      ranking = FALSE
    )
  )
}

benchmark_profile_stats <- function(x, y, binary = FALSE) {
  if (binary) {
    if (inherits(y, "Matrix")) {
      y <- as.numeric(y)
    }
    if (any(!y %in% c(0, 1))) {
      stop("Binary reference values must be zero or one.", call. = FALSE)
    }
    return(benchmark_binary_ranking(as.numeric(x), as.logical(y)))
  }
  x <- as.numeric(x)
  y <- as.numeric(y)
  c(
    Pearson = benchmark_pair_correlation(x, y),
    Spearman = benchmark_pair_correlation(x, y, "spearman"),
    RMSE = sqrt(mean((x - y)^2)),
    MAE = mean(abs(x - y))
  )
}

benchmark_profile_tables <- function(aligned, binary = FALSE, strata = NULL) {
  x <- aligned$x
  y <- aligned$y
  features <- aligned$features
  units <- aligned$units
  labels <- if (!is.null(strata)) {
    as.character(benchmark_unit_vector(strata, units, "strata"))
  } else {
    rep("all", length(units))
  }
  table <- function(ids, compare) {
    out <- t(vapply(seq_along(ids), compare, numeric(if (binary) 2L else 4L)))
    colnames(out) <- if (binary) {
      c("AUROC", "AUPRC")
    } else {
      c("Pearson", "Spearman", "RMSE", "MAE")
    }
    as.data.frame(out)
  }
  feature <- data.frame(
    feature = features,
    table(features, function(i) benchmark_profile_stats(x[i, ], y[i, ], binary))
  )
  unit <- data.frame(
    unit = units,
    stratum = labels,
    table(units, function(i) benchmark_profile_stats(x[, i], y[, i], binary))
  )
  groups <- split(seq_along(units), labels)
  by_group <- data.frame(
    stratum = names(groups),
    n = lengths(groups),
    table(groups, function(i) {
      benchmark_profile_stats(
        x[, groups[[i]], drop = FALSE],
        y[, groups[[i]], drop = FALSE],
        binary
      )
    }),
    row.names = NULL
  )
  list(feature = feature, unit = unit, by_group = by_group)
}

benchmark_profile_pairs <- function(pairs, ids, keys = c("first", "second")) {
  if (!is.data.frame(pairs) || !nrow(pairs) || !all(keys %in% names(pairs))) {
    stop(
      "Supply a non-empty pair table with ",
      paste(keys, collapse = " and "),
      ".",
      call. = FALSE
    )
  }
  pairs <- as.data.frame(
    lapply(pairs[, keys, drop = FALSE], as.character),
    stringsAsFactors = FALSE
  )
  if (
    any(!unlist(pairs, use.names = FALSE) %in% ids) ||
      any(pairs[[1L]] == pairs[[2L]]) ||
      anyDuplicated(pairs)
  ) {
    stop("Invalid, repeated or unknown sample pair.", call. = FALSE)
  }
  pairs
}

benchmark_profile_replicates <- function(x, pairs, ids) {
  pairs <- benchmark_profile_pairs(pairs, ids)
  if (
    anyDuplicated(data.frame(
      a = pmin(pairs$first, pairs$second),
      b = pmax(pairs$first, pairs$second)
    ))
  ) {
    stop("Repeated replicate pair.", call. = FALSE)
  }
  pairs$correlation <- vapply(
    seq_len(nrow(pairs)),
    function(i) {
      a <- pairs$first[i]
      b <- pairs$second[i]
      if (!all(c(a, b) %in% colnames(x))) {
        return(NA_real_)
      }
      benchmark_pair_correlation(x[, a], x[, b])
    },
    numeric(1)
  )
  pairs
}
