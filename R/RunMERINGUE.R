#' @title Run MERINGUE spatial autocorrelation analysis
#'
#' @description
#' Run `MERINGUE` spatial autocorrelation, spatial cross-correlation, and
#' spatial module analysis for a spatial `Seurat` object.
#'
#' @md
#' @inheritParams RunSpatialVariableFeatures
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` object.
#' @param mode MERINGUE analysis modes to run. `"autocorrelation"` computes
#' spatial autocorrelation, `"cross_correlation"` computes pairwise spatial
#' cross-correlation, and `"modules"` detects spatial gene modules.
#' @param filterDist Euclidean distance cutoff passed to
#' `MERINGUE::getSpatialNeighbors()`, expressed in the selected coordinate
#' units.
#' @param coordinate_space Coordinate system used for MERINGUE distances. The
#' default is raw acquisition coordinates; `"legacy_display"` remains an
#' explicit compatibility option.
#' @param binary Whether to binarize the MERINGUE spatial neighbor matrix.
#' @param alternative Alternative hypothesis passed to MERINGUE Moran tests.
#' @param cores Number of cores passed to MERINGUE permutation tests.
#' Mapped to `ncores` for the R backend and `n_threads` for the C++ backend.
#' @param pairwise_features Features used for spatial cross-correlation. If
#' `NULL`, top spatially autocorrelated features are used.
#' @param neighbor_params,moran_params,cross_cor_params,module_params Named
#' lists of additional arguments passed to the corresponding MERINGUE steps.
#' @param backend Implementation used for the Moran autocorrelation tests.
#' `"cpp"` uses a scop-compiled kernel that is numerically equivalent to
#' `MERINGUE::moranTest()` and `MERINGUE::moranPermutationTest()` and is
#' substantially faster for permutation tests; `"r"` calls the original
#' MERINGUE functions directly. When `"cpp"` is selected, `moran_params` are
#' ignored with a warning because the compiled kernel has no extra arguments.
#'
#' @return A `Seurat` object with MERINGUE results stored in
#' `srt@tools[["MERINGUE"]]`. Top autocorrelated features are available at
#' `srt@tools[["MERINGUE"]]$summary$top_features`.
#' @export
#'
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' visium_human_pancreas_sub <- Seurat::NormalizeData(
#'   visium_human_pancreas_sub,
#'   assay = "Spatial", verbose = FALSE
#' )
#' spatial <- RunMERINGUE(
#'   visium_human_pancreas_sub,
#'   assay = "Spatial", coord.cols = c("x", "y"),
#'   mode = "autocorrelation", nfeatures = 20, verbose = FALSE
#' )
#' spatial@tools$MERINGUE$summary
#' }
RunMERINGUE <- function(
  object,
  assay = NULL,
  layer = "data",
  image = NULL,
  coord.cols = c("col", "row"),
  features = NULL,
  mode = c("autocorrelation", "cross_correlation", "modules"),
  nfeatures = 2000,
  min_spots = 5,
  filterDist = NA_real_,
  binary = TRUE,
  alternative = "greater",
  nperm = 0,
  cores = 1,
  pairwise_features = NULL,
  set_variable_features = FALSE,
  store_results = TRUE,
  verbose = TRUE,
  seed = 11,
  neighbor_params = list(),
  moran_params = list(),
  cross_cor_params = list(),
  module_params = list(),
  coordinate_space = c("raw", "legacy_display"),
  backend = c("cpp", "r"),
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  coordinate_space <- match.arg(coordinate_space)
  backend <- match.arg(backend)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (!assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "{.arg assay} {.val {assay}} is not present in {.cls Seurat}",
      message_type = "error"
    )
  }
  mode <- match.arg(
    mode,
    choices = c("autocorrelation", "cross_correlation", "modules"),
    several.ok = TRUE
  )
  nfeatures <- meringue_check_bound_integer(
    nfeatures,
    "nfeatures",
    minimum = 1,
    label = "positive"
  )
  min_spots <- meringue_check_bound_integer(
    min_spots,
    "min_spots",
    minimum = 1,
    label = "positive"
  )
  nperm <- meringue_check_bound_integer(
    nperm,
    "nperm",
    minimum = 0,
    label = "non-negative"
  )
  cores <- meringue_check_bound_integer(
    cores,
    "cores",
    minimum = 1,
    label = "positive"
  )
  validate_scalar_flag(binary, "binary")
  validate_scalar_flag(set_variable_features, "set_variable_features")
  validate_scalar_flag(store_results, "store_results")
  if (
    length(filterDist) != 1L || (!is.numeric(filterDist) && !is.na(filterDist))
  ) {
    log_message(
      "{.arg filterDist} must be a single numeric value",
      message_type = "error"
    )
  }
  filterDist <- as.numeric(filterDist)
  meringue_validate_named_param_list(neighbor_params, "neighbor_params")
  meringue_validate_named_param_list(moran_params, "moran_params")
  meringue_validate_named_param_list(cross_cor_params, "cross_cor_params")
  meringue_validate_named_param_list(module_params, "module_params")

  log_message(
    "Running MERINGUE spatial analysis",
    message_type = "running",
    verbose = verbose
  )
  meringue_status <- check_r("JEFworks-Lab/MERINGUE", verbose = FALSE)
  if (!isTRUE(unname(unlist(meringue_status))[1L])) {
    log_message(
      "RunMERINGUE requires the optional {.pkg MERINGUE} package. Install it with {.code thisutils::check_r('JEFworks-Lab/MERINGUE')}.",
      message_type = "error"
    )
  }
  set.seed(seed)

  inputs <- meringue_prepare_inputs(
    srt = srt,
    assay = assay,
    layer = layer,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space,
    features = features,
    min_spots = min_spots
  )
  expr <- inputs$expr
  coords <- inputs$coords
  expressed_spots <- inputs$expressed_spots

  weight <- meringue_run_neighbors(
    coords = coords,
    filterDist = filterDist,
    binary = binary,
    verbose = verbose,
    neighbor_params = neighbor_params,
    backend = backend,
    sparse = identical(backend, "cpp") && !isTRUE(cross_cor_params$test)
  )

  need_autocorrelation <- any(mode %in% c("autocorrelation", "modules")) ||
    (is.null(pairwise_features) && "cross_correlation" %in% mode)
  autocorrelation <- meringue_empty_autocorrelation()
  if (isTRUE(need_autocorrelation)) {
    autocorrelation <- meringue_run_autocorrelation(
      expr = expr,
      weight = weight,
      expressed_spots = expressed_spots,
      alternative = alternative,
      nperm = nperm,
      cores = cores,
      seed = seed,
      moran_params = moran_params,
      backend = backend
    )
  }

  pairwise_features <- meringue_resolve_pairwise_features(
    pairwise_features = pairwise_features,
    autocorrelation = autocorrelation,
    expr = expr,
    nfeatures = nfeatures
  )
  cross_correlation <- meringue_empty_cross_correlation()
  cross_correlation_matrix <- NULL
  if ("cross_correlation" %in% mode) {
    cross_out <- meringue_run_cross_correlation(
      expr = expr,
      weight = weight,
      features = pairwise_features,
      cores = cores,
      cross_cor_params = cross_cor_params,
      backend = backend
    )
    cross_correlation <- cross_out$result
    cross_correlation_matrix <- cross_out$matrix
  }

  modules <- meringue_empty_modules()
  if ("modules" %in% mode) {
    module_features <- meringue_resolve_module_features(
      autocorrelation = autocorrelation,
      expr = expr,
      nfeatures = nfeatures
    )
    module_cross <- cross_correlation_matrix
    if (
      is.null(module_cross) || !all(module_features %in% rownames(module_cross))
    ) {
      module_cross <- meringue_run_cross_correlation_matrix(
        expr = expr,
        weight = weight,
        features = module_features,
        backend = backend
      )
    } else {
      module_cross <- module_cross[
        module_features,
        module_features,
        drop = FALSE
      ]
    }
    modules <- meringue_run_modules(
      coords = coords,
      expr = expr,
      features = module_features,
      scc = module_cross,
      verbose = verbose,
      module_params = module_params
    )
  }

  top_features <- utils::head(
    autocorrelation$feature[is.finite(autocorrelation$score)],
    nfeatures
  )
  if (length(top_features) > 0L && isTRUE(set_variable_features)) {
    SeuratObject::VariableFeatures(srt, assay = assay) <- top_features
  }

  parameters <- parameters_summary_df(
    list(
      assay = assay,
      layer = layer,
      image = image,
      coord.cols = coord.cols,
      mode = mode,
      nfeatures = nfeatures,
      min_spots = min_spots,
      filterDist = filterDist,
      binary = binary,
      alternative = alternative,
      nperm = nperm,
      cores = cores,
      pairwise_features = pairwise_features,
      set_variable_features = set_variable_features,
      store_results = store_results,
      seed = seed,
      backend = backend
    ),
    version_pkgs = c(MERINGUE_version = "MERINGUE")
  )
  if (isTRUE(store_results)) {
    srt@tools[["MERINGUE"]] <- list(
      autocorrelation = autocorrelation,
      cross_correlation = cross_correlation,
      modules = modules,
      coords = coords,
      weight = weight,
      features = rownames(expr),
      pairwise_features = pairwise_features,
      parameters = parameters,
      summary = list(top_features = top_features)
    )
    srt@tools[["MERINGUE"]] <- spatial_tag_coordinate_contract(srt@tools[[
      "MERINGUE"
    ]])
  }
  log_message(
    "Stored {.val {length(top_features)}} MERINGUE spatial features",
    message_type = "success",
    verbose = verbose
  )
  srt
}

meringue_prepare_inputs <- function(
  srt,
  assay,
  layer,
  image,
  coord.cols,
  coordinate_space,
  features = NULL,
  min_spots = 5
) {
  coords <- spatial_analysis_coords(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space
  )$data
  spots <- intersect(colnames(srt), rownames(coords))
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

  expr <- GetAssayData5(srt, assay = assay, layer = layer)
  if (is.null(features)) {
    features <- SeuratObject::VariableFeatures(srt, assay = assay)
    if (length(features) == 0L) {
      features <- rownames(expr)
    }
  }
  features <- unique(as.character(features))
  features <- intersect(features, rownames(expr))
  if (length(features) == 0L) {
    log_message(
      "No requested {.arg features} are present in assay {.val {assay}}",
      message_type = "error"
    )
  }
  expr <- expr[features, spots, drop = FALSE]
  expressed_spots <- disk_row_nnz(expr)
  keep_features <- expressed_spots >= min_spots
  if (!any(keep_features)) {
    log_message(
      "No features are expressed in at least {.val {min_spots}} spots",
      message_type = "error"
    )
  }
  expr <- expr[keep_features, , drop = FALSE]
  expressed_spots <- expressed_spots[keep_features]
  if (!is_disk_matrix(expr)) {
    expr <- spatial_dense_rows(expr)
  }
  list(
    expr = expr,
    coords = coords,
    expressed_spots = expressed_spots
  )
}

meringue_run_neighbors <- function(
  coords,
  filterDist = NA,
  binary = TRUE,
  verbose = TRUE,
  neighbor_params = list(),
  backend = "r",
  sparse = FALSE
) {
  args <- utils::modifyList(
    list(
      pos = as.matrix(coords[, c("x", "y"), drop = FALSE]),
      filterDist = filterDist,
      binary = binary,
      verbose = verbose
    ),
    neighbor_params
  )
  if (
    !identical(backend, "cpp") ||
      length(neighbor_params) ||
      length(filterDist) != 1L ||
      !(is.numeric(filterDist) || is.na(filterDist)) ||
      !is.logical(binary) ||
      length(binary) != 1L ||
      is.na(binary)
  ) {
    return(do.call(get_namespace_fun("MERINGUE", "getSpatialNeighbors"), args))
  }
  triangulate <- get_namespace_fun("geometry", "delaunayn")
  if (is.null(triangulate)) {
    return(do.call(get_namespace_fun("MERINGUE", "getSpatialNeighbors"), args))
  }
  pos <- args$pos
  if (is.null(rownames(pos))) {
    rownames(pos) <- seq_len(nrow(pos))
  }
  duplicates <- duplicated(pos)
  if (any(duplicates)) {
    pos[duplicates, ] <- pos[duplicates, ] + 1e-6
  }
  triangle <- triangulate(pos, output.options = FALSE)
  first <- c(triangle[, 2L], triangle[, 1L], triangle[, 1L])
  second <- c(triangle[, 3L], triangle[, 3L], triangle[, 2L])
  dx <- as.double(pos[first, 1L]) - pos[second, 1L]
  dy <- as.double(pos[first, 2L]) - pos[second, 2L]
  distances <- sqrt(dx * dx + dy * dy)
  if (
    !binary ||
      (is.finite(filterDist) &&
        any(
          abs(distances - filterDist) <= .Machine$double.eps * abs(filterDist)
        ))
  ) {
    probe <- stats::dist(rbind(c(0, 0), c(0.1, 0.4)))
    fused <- as.numeric(probe) != sqrt(0.1 * 0.1 + 0.4 * 0.4)
    if (fused) {
      distances <- Rcpp::Module("edge_metrics", PACKAGE = "scop")$edge_lengths(
        dx,
        dy
      )
    }
  }
  if (!is.na(filterDist)) {
    distances[distances > filterDist] <- 0
  }
  if (binary) {
    distances[distances > 0] <- 1
  }
  n <- nrow(pos)
  if (isTRUE(sparse)) {
    keep <- is.finite(distances) & distances > 0
    u <- pmin(first[keep], second[keep])
    v <- pmax(first[keep], second[keep])
    d <- distances[keep]
    if (length(u) > 0L) {
      # Match dense assignment overwrite semantics by deduplicating shared triangle edges
      dup <- duplicated(u + (v - 1) * as.numeric(n))
      if (any(dup)) {
        u <- u[!dup]
        v <- v[!dup]
        d <- d[!dup]
      }
      return(Matrix::sparseMatrix(
        i = c(u, v),
        j = c(v, u),
        x = c(d, d),
        dims = c(n, n),
        dimnames = list(rownames(pos), rownames(pos))
      ))
    }
    return(Matrix::sparseMatrix(
      i = integer(0),
      j = integer(0),
      x = numeric(0),
      dims = c(n, n),
      dimnames = list(rownames(pos), rownames(pos))
    ))
  }
  weight <- matrix(0, n, n, dimnames = list(rownames(pos), rownames(pos)))
  weight[cbind(first, second)] <- distances
  weight[cbind(second, first)] <- distances
  weight
}

meringue_moran_block <- function(
  expr,
  weight,
  alternative,
  nperm,
  cores,
  seed,
  moran_params,
  native
) {
  if (native) {
    alternative <- match.arg(alternative, c("two.sided", "less", "greater"))
    expr_mat <- if (
      is.matrix(expr) && identical(colnames(expr), rownames(weight))
    ) {
      expr
    } else {
      as.matrix(expr[, rownames(weight), drop = FALSE])
    }
    rounding_sample <- tryCatch(
      identical(RNGkind()[3], "Rounding"),
      error = function(e) FALSE
    )
    if (nperm > 0L) {
      set.seed(seed)
    }
    batch <- meringue_moran_matrix_cpp(
      expr = expr_mat,
      weight = weight,
      alternative = alternative,
      rounding_sample = rounding_sample,
      n_perm = as.integer(nperm),
      n_threads = as.integer(cores)
    )
    features <- rownames(expr)
    index <- match(features, rownames(batch))
    result <- data.frame(
      feature = features,
      statistic = as.numeric(batch[index, 1L]),
      expected = as.numeric(batch[index, 2L]),
      sd = as.numeric(batch[index, 3L]),
      p_value = as.numeric(batch[index, 4L]),
      stringsAsFactors = FALSE
    )
  } else {
    rows <- lapply(seq_len(nrow(expr)), function(i) {
      feature <- rownames(expr)[[i]]
      out <- if (nperm > 0L) {
        args <- utils::modifyList(
          list(
            z = expr[i, ],
            w = weight,
            alternative = alternative,
            N = nperm,
            seed = seed,
            ncores = cores,
            plot = FALSE
          ),
          moran_params
        )
        do.call(get_namespace_fun("MERINGUE", "moranPermutationTest"), args)
      } else {
        args <- utils::modifyList(
          list(
            x = expr[i, ],
            weight = weight,
            alternative = alternative
          ),
          moran_params
        )
        do.call(get_namespace_fun("MERINGUE", "moranTest"), args)
      }
      meringue_normalize_moran_result(out, feature = feature)
    })
    result <- do.call(rbind, rows)
  }
  if (!identical(result$feature, rownames(expr))) {
    expr <- expr[result$feature, , drop = FALSE]
  }
  result$mean <- rowMeans(expr)
  result$variance <- fast_row_vars(expr)
  result
}

meringue_run_autocorrelation <- function(
  expr,
  weight,
  expressed_spots,
  alternative = "greater",
  nperm = 0,
  cores = 1,
  seed = 11,
  moran_params = list(),
  backend = c("cpp", "r")
) {
  backend <- match.arg(backend)
  if (identical(backend, "cpp") && length(moran_params) > 0L) {
    log_message(
      "{.arg moran_params} are ignored by the cpp backend; they are only passed through to {.pkg MERINGUE} by the r backend",
      message_type = "warning"
    )
  }
  native <- identical(backend, "cpp") && nrow(expr) > 0L
  chunks <- spatial_stat_blocks(expr)
  parts <- lapply(chunks, function(rows) {
    block <- if (is_disk_matrix(expr)) spatial_dense_rows(expr, rows) else expr
    meringue_moran_block(
      block,
      weight,
      alternative,
      nperm,
      cores,
      seed,
      moran_params,
      native
    )
  })
  result <- do.call(rbind, parts)
  if (nperm == 0L) {
    result$p_value <- NA_real_
  }
  result$q_value <- if (all(is.na(result$p_value))) {
    NA_real_
  } else {
    stats::p.adjust(result$p_value, method = "BH")
  }
  result$score <- result$statistic
  if (
    !native && !any(is.finite(result$score)) && any(is.finite(result$p_value))
  ) {
    result$score <- -log10(pmax(result$p_value, .Machine$double.xmin))
  }
  result$n_spots <- as.integer(expressed_spots[result$feature])
  score_order <- ifelse(is.finite(result$score), result$score, -Inf)
  p_order <- ifelse(is.finite(result$p_value), result$p_value, Inf)
  q_order <- ifelse(is.finite(result$q_value), result$q_value, Inf)
  result <- result[order(-score_order, p_order, q_order), , drop = FALSE]
  result$rank <- seq_len(nrow(result))
  rownames(result) <- NULL
  reorder_first_columns(
    result,
    c(
      "feature",
      "rank",
      "statistic",
      "expected",
      "sd",
      "p_value",
      "q_value",
      "score",
      "mean",
      "variance",
      "n_spots"
    )
  )
}

meringue_normalize_moran_result <- function(out, feature) {
  values <- meringue_flatten_numeric(out)
  names_lower <- tolower(names(values) %||% character(length(values)))
  statistic <- meringue_pick_named_numeric(
    values,
    names_lower,
    c("observed", "statistic", "moran.i", "morani", "i"),
    fallback_index = 1L
  )
  expected <- meringue_pick_named_numeric(
    values,
    names_lower,
    c("expected", "expectation", "null", "ei"),
    fallback_index = 2L
  )
  sd <- meringue_pick_named_numeric(
    values,
    names_lower,
    c("sd", "standard.deviation", "standard_deviation", "se", "std"),
    fallback_index = 3L
  )
  p_value <- meringue_pick_named_numeric(
    values,
    names_lower,
    c("p.value", "p_value", "pval", "pv", "p"),
    fallback_index = 4L
  )
  data.frame(
    feature = feature,
    statistic = statistic,
    expected = expected,
    sd = sd,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

meringue_flatten_numeric <- function(x) {
  if (is.data.frame(x)) {
    x <- as.list(x[1L, , drop = TRUE])
  }
  if (is.list(x)) {
    values <- unlist(x, recursive = TRUE, use.names = TRUE)
  } else {
    values <- x
  }
  suppressWarnings(as.numeric(values))
}

meringue_pick_named_numeric <- function(
  values,
  names_lower,
  candidates,
  fallback_index
) {
  hit <- which(names_lower %in% tolower(candidates))
  if (length(hit) > 0L) {
    return(values[[hit[[1L]]]])
  }
  if (length(values) >= fallback_index) {
    return(values[[fallback_index]])
  }
  NA_real_
}

meringue_resolve_pairwise_features <- function(
  pairwise_features,
  autocorrelation,
  expr,
  nfeatures
) {
  if (is.null(pairwise_features)) {
    if (is.data.frame(autocorrelation) && nrow(autocorrelation) > 0L) {
      pairwise_features <- utils::head(autocorrelation$feature, nfeatures)
    } else {
      pairwise_features <- utils::head(rownames(expr), nfeatures)
    }
  }
  pairwise_features <- unique(as.character(pairwise_features))
  pairwise_features <- intersect(pairwise_features, rownames(expr))
  if (length(pairwise_features) < 2L) {
    log_message(
      "{.arg pairwise_features} must contain at least two assay features",
      message_type = "error"
    )
  }
  pairwise_features
}

meringue_run_cross_correlation <- function(
  expr,
  weight,
  features,
  cores = 1,
  cross_cor_params = list(),
  backend = "r"
) {
  scc <- meringue_run_cross_correlation_matrix(
    expr = expr,
    weight = weight,
    features = features,
    backend = backend
  )
  result <- meringue_cross_matrix_to_df(scc)
  if (isTRUE(cross_cor_params$test)) {
    test_params <- cross_cor_params[setdiff(names(cross_cor_params), "test")]
    result$p_value <- meringue_run_cross_correlation_tests(
      expr = expr,
      weight = weight,
      result = result,
      cores = cores,
      test_params = test_params
    )
  } else {
    result$p_value <- NA_real_
  }
  list(result = result, matrix = scc)
}

meringue_run_cross_correlation_matrix <- function(
  expr,
  weight,
  features,
  backend = "r"
) {
  features <- intersect(features, rownames(expr))
  if (length(features) < 2L) {
    log_message(
      "At least two features are required for MERINGUE spatial cross-correlation",
      message_type = "error"
    )
  }
  mat <- spatial_dense_rows(expr, features)
  scc <- NULL
  if (
    backend %in%
      c("cpp", "cpp_exact") &&
      (is.matrix(weight) || inherits(weight, "dgCMatrix")) &&
      ncol(mat) == nrow(weight) &&
      !is.null(rownames(weight))
  ) {
    aligned <- if (
      is.matrix(mat) && identical(colnames(mat), rownames(weight))
    ) {
      mat
    } else {
      cols <- match(rownames(weight), colnames(mat))
      if (anyNA(cols)) NULL else as.matrix(mat[, cols, drop = FALSE])
    }
    if (!is.null(aligned)) {
      if (identical(backend, "cpp_exact")) {
        d <- nrow(aligned)
        if (d <= 2048L) {
          pairs <- which(
            upper.tri(matrix(FALSE, d, d), diag = TRUE),
            arr.ind = TRUE
          )
          values <- meringue_cross_exact_pairs(aligned, weight, pairs)
          if (!is.null(values)) {
            scc <- matrix(NA_real_, d, d)
            scc[pairs] <- scc[pairs[, 2:1, drop = FALSE]] <- values
          }
        }
      } else {
        native <- meringue_spatial_cross_cpp(aligned, weight)
        if (!is.null(native)) {
          scc <- meringue_cross_order_check(
            native$scores,
            native$margin,
            aligned,
            weight
          )
        }
      }
    }
  }
  if (is.null(scc)) {
    spatial_cross_cor <- get_namespace_fun("MERINGUE", "spatialCrossCorMatrix")
    scc <- spatial_cross_cor(mat = mat, weight = weight)
  }
  scc <- as.matrix(scc)
  rownames(scc) <- rownames(scc) %||% features
  colnames(scc) <- colnames(scc) %||% features
  scc
}

meringue_cross_order_check <- function(scores, margin, mat, weight) {
  upper <- which(upper.tri(scores))
  upper <- upper[is.finite(scores[upper])]
  ordered <- upper[order(abs(scores[upper]))]
  close <- which(diff(abs(scores[ordered])) <= margin)
  uncertain <- unique(c(
    ordered[close],
    ordered[close + 1L],
    upper[abs(scores[upper]) <= margin]
  ))
  if (!length(uncertain)) {
    return(scores)
  }
  if (length(uncertain) > 32768L) {
    return(NULL)
  }
  pairs <- arrayInd(uncertain, dim(scores))
  values <- meringue_cross_exact_pairs(mat, weight, pairs)
  if (is.null(values)) {
    return(NULL)
  }
  scores[pairs] <- scores[pairs[, 2:1, drop = FALSE]] <- values
  scores
}

meringue_cross_exact_pairs <- function(mat, weight, pairs) {
  values <- meringue_spatial_cross_cpp(mat, weight, pairs = pairs)
  if (inherits(weight, "dgCMatrix")) {
    return(values)
  }
  exact <- get_namespace_fun("MERINGUE", "spatialCrossCor_C")
  if (is.null(exact)) {
    return(NULL)
  }
  verify <- unique(c(1L, max(1L, nrow(pairs) %/% 2L), nrow(pairs)))
  reference <- function(k) {
    exact(mat[pairs[k, 1L], ], mat[pairs[k, 2L], ], weight)
  }
  if (
    is.null(values) ||
      !identical(values[verify], vapply(verify, reference, numeric(1)))
  ) {
    if (nrow(pairs) > 256L) {
      return(NULL)
    }
    values <- vapply(seq_len(nrow(pairs)), reference, numeric(1))
  }
  values
}

meringue_cross_matrix_to_df <- function(scc) {
  if (nrow(scc) < 2L || ncol(scc) < 2L) {
    return(meringue_empty_cross_correlation())
  }
  idx <- which(upper.tri(scc), arr.ind = TRUE)
  result <- data.frame(
    feature1 = rownames(scc)[idx[, "row"]],
    feature2 = colnames(scc)[idx[, "col"]],
    correlation = as.numeric(scc[idx]),
    stringsAsFactors = FALSE
  )
  score_order <- ifelse(
    is.finite(result$correlation),
    abs(result$correlation),
    -Inf
  )
  result <- result[order(-score_order), , drop = FALSE]
  result$rank <- seq_len(nrow(result))
  rownames(result) <- NULL
  reorder_first_columns(
    result,
    c("feature1", "feature2", "rank", "correlation")
  )
}

meringue_run_cross_correlation_tests <- function(
  expr,
  weight,
  result,
  cores = 1,
  test_params = list()
) {
  if (is_disk_matrix(expr)) {
    expr <- spatial_dense_rows(expr, union(result$feature1, result$feature2))
  }
  cross_test <- get_namespace_fun("MERINGUE", "spatialCrossCorTest")
  vapply(
    seq_len(nrow(result)),
    function(i) {
      args <- utils::modifyList(
        list(
          x = expr[result$feature1[[i]], ],
          y = expr[result$feature2[[i]], ],
          w = weight,
          ncores = cores,
          plot = FALSE
        ),
        test_params
      )
      out <- do.call(cross_test, args)
      val <- meringue_flatten_numeric(out)
      if (length(val) == 0L) {
        NA_real_
      } else {
        val[[1L]]
      }
    },
    numeric(1)
  )
}

meringue_resolve_module_features <- function(autocorrelation, expr, nfeatures) {
  features <- if (
    is.data.frame(autocorrelation) && nrow(autocorrelation) > 0L
  ) {
    autocorrelation$feature[is.finite(autocorrelation$score)]
  } else {
    rownames(expr)
  }
  features <- utils::head(unique(features), nfeatures)
  features <- intersect(features, rownames(expr))
  if (length(features) < 2L) {
    log_message(
      "At least two features are required for MERINGUE module analysis",
      message_type = "error"
    )
  }
  features
}

meringue_run_modules <- function(
  coords,
  expr,
  features,
  scc,
  verbose = TRUE,
  module_params = list()
) {
  args <- utils::modifyList(
    list(
      pos = as.matrix(coords[, c("x", "y"), drop = FALSE]),
      mat = spatial_dense_rows(expr, features),
      scc = scc,
      plot = FALSE,
      verbose = verbose
    ),
    module_params
  )
  out <- tryCatch(
    do.call(get_namespace_fun("MERINGUE", "groupSigSpatialPatterns"), args),
    error = function(e) {
      log_message(
        "{.pkg MERINGUE} module analysis failed: {.val {conditionMessage(e)}}",
        message_type = "error"
      )
    }
  )
  meringue_normalize_modules(out, features = features)
}

meringue_normalize_modules <- function(out, features) {
  if (is.data.frame(out)) {
    df <- as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
    df <- rename_first_column(
      df,
      "feature",
      c("feature", "features", "gene", "genes")
    )
    df <- rename_first_column(
      df,
      "module",
      c("module", "cluster", "clusters", "pattern", "group")
    )
  } else if (
    is.list(out) &&
      any(
        c("groups", "clusters", "cluster", "modules", "module") %in% names(out)
      )
  ) {
    nm <- intersect(
      c("groups", "clusters", "cluster", "modules", "module"),
      names(out)
    )[[1L]]
    df <- meringue_module_vector_to_df(out[[nm]], features = features)
  } else {
    df <- meringue_module_vector_to_df(out, features = features)
  }
  if (!"feature" %in% colnames(df)) {
    df$feature <- features[seq_len(nrow(df))]
  }
  if (!"module" %in% colnames(df)) {
    df$module <- NA
  }
  df$feature <- as.character(df$feature)
  df <- df[df$feature %in% features, , drop = FALSE]
  df$module <- as.character(df$module)
  module_size <- table(df$module)
  df$module_size <- as.integer(module_size[df$module])
  df$rank <- seq_len(nrow(df))
  rownames(df) <- NULL
  reorder_first_columns(df, c("feature", "module", "module_size", "rank"))
}

meringue_module_vector_to_df <- function(x, features) {
  x <- unlist(x, recursive = TRUE, use.names = TRUE)
  if (length(x) == 0L) {
    return(meringue_empty_modules())
  }
  feature <- names(x)
  if (is.null(feature) || all(!nzchar(feature))) {
    feature <- utils::head(features, length(x))
  }
  data.frame(
    feature = feature,
    module = as.character(x),
    stringsAsFactors = FALSE
  )
}

meringue_empty_autocorrelation <- function() {
  data.frame(
    feature = character(),
    rank = integer(),
    statistic = numeric(),
    expected = numeric(),
    sd = numeric(),
    p_value = numeric(),
    q_value = numeric(),
    score = numeric(),
    mean = numeric(),
    variance = numeric(),
    n_spots = integer(),
    stringsAsFactors = FALSE
  )
}

meringue_empty_cross_correlation <- function() {
  data.frame(
    feature1 = character(),
    feature2 = character(),
    rank = integer(),
    correlation = numeric(),
    p_value = numeric(),
    stringsAsFactors = FALSE
  )
}

meringue_empty_modules <- function() {
  data.frame(
    feature = character(),
    module = character(),
    module_size = integer(),
    rank = integer(),
    stringsAsFactors = FALSE
  )
}


meringue_check_bound_integer <- function(
  x,
  arg_name,
  minimum = 1,
  label = "positive"
) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < minimum) {
    log_message(
      "{.arg {arg_name}} must be a {label} number",
      message_type = "error"
    )
  }
  as.integer(x)
}

meringue_validate_named_param_list <- function(x, arg_name) {
  validate_named_param_list(
    x,
    arg_name,
    require_list = TRUE,
    type_message = "must be a named list"
  )
}
