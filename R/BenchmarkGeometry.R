benchmark_unit_vector <- function(
  x,
  ids,
  field,
  object = NULL,
  missing = FALSE
) {
  if (
    is.character(x) && length(x) == 1L && is.null(names(x)) && !is.null(object)
  ) {
    meta <- if (inherits(object, "Seurat")) {
      object[[]]
    } else if (methods::is(object, "SummarizedExperiment")) {
      as.data.frame(SummarizedExperiment::colData(object))
    } else {
      object
    }
    if (x %in% names(meta)) x <- stats::setNames(meta[[x]], rownames(meta))
  }
  if (
    !is.atomic(x) ||
      !is.null(dim(x)) ||
      is.null(names(x)) ||
      anyNA(names(x)) ||
      any(!nzchar(names(x))) ||
      anyDuplicated(names(x)) ||
      !all(ids %in% names(x))
  ) {
    stop("Supply ", field, " with a unique name for every unit.", call. = FALSE)
  }
  x <- x[ids]
  if (!missing && (anyNA(x) || any(!nzchar(trimws(as.character(x)))))) {
    stop("Missing ", field, " values.", call. = FALSE)
  }
  x
}

benchmark_numeric_matrix <- function(x, field, columns = FALSE) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  if (
    length(dim(x)) != 2L ||
      !all(dim(x) > 0L) ||
      (if (is_disk_matrix(x)) {
        matrix_value_issue(x, nonnegative = FALSE) != 0L
      } else {
        !is.numeric(matrix_values(x)) || any(!is.finite(matrix_values(x)))
      })
  ) {
    stop("Expected a finite numeric matrix for ", field, ".", call. = FALSE)
  }
  for (d in seq_len(if (columns) 2L else 1L)) {
    ids <- dimnames(x)[[d]]
    if (
      is.null(ids) ||
        anyNA(ids) ||
        any(!nzchar(trimws(ids))) ||
        anyDuplicated(ids)
    ) {
      stop(
        "Expected unique non-empty ",
        if (d == 1L) "row" else "column",
        " identifiers for ",
        field,
        ".",
        call. = FALSE
      )
    }
  }
  x
}

benchmark_neighbors <- function(x, k, query = NULL) {
  self <- is.null(query)
  query <- query %||% x
  k <- min(k, nrow(x) - as.integer(self))
  if (k < 1L) {
    stop("Too few units to determine neighbors.", call. = FALSE)
  }
  sorted <- if (is.null(rownames(x))) {
    seq_len(nrow(x))
  } else {
    order(rownames(x), method = "radix")
  }
  ref <- as.matrix(x[sorted, , drop = FALSE])
  size <- k + as.integer(self)
  if (isTRUE(check_r("RANN", install = FALSE, verbose = FALSE)[["RANN"]])) {
    nn2 <- get_namespace_fun("RANN", "nn2")
    found <- nn2(ref, as.matrix(query), k = size, eps = 0)
    idx <- found$nn.idx
    dist <- found$nn.dists
  } else {
    idx <- dist <- matrix(0, nrow(query), size)
    for (i in seq_len(nrow(query))) {
      d2 <- rowSums((sweep(ref, 2L, as.numeric(query[i, ]), "-"))^2)
      idx[i, ] <- order(d2, method = "radix")[seq_len(size)]
      dist[i, ] <- sqrt(d2[idx[i, ]])
    }
  }
  idx[] <- sorted[idx]
  if (self) {
    keep <- idx != row(idx)
    keep[rowSums(keep) > k, size] <- FALSE
    idx <- matrix(t(idx)[t(keep)], nrow(x), k, byrow = TRUE)
    dist <- matrix(t(dist)[t(keep)], nrow(x), k, byrow = TRUE)
  }
  rownames(idx) <- rownames(dist) <- rownames(query)
  list(index = idx, distance = dist)
}

benchmark_radius_pairs <- function(x, radius) {
  bins <- floor(x / radius)
  keys <- paste(bins[, 1L], bins[, 2L])
  blocks <- split(seq_len(nrow(x)), keys)
  shifts <- rbind(c(0, 0), c(0, 1), c(1, -1), c(1, 0), c(1, 1))
  pieces <- lapply(blocks, function(left) {
    adjacent <- sweep(shifts, 2L, bins[left[[1L]], ], "+")
    right <- unlist(
      blocks[paste(adjacent[, 1L], adjacent[, 2L])],
      use.names = FALSE
    )
    do.call(
      rbind,
      lapply(left, function(i) {
        j <- right[keys[right] != keys[i] | right > i]
        if (!length(j)) {
          return(NULL)
        }
        d <- sqrt((x[j, 1L] - x[i, 1L])^2 + (x[j, 2L] - x[i, 2L])^2)
        use <- d <= radius
        if (!any(use)) {
          return(NULL)
        }
        data.frame(i = i, j = j[use], distance = d[use])
      })
    )
  })
  do.call(rbind, pieces)
}

benchmark_spatial_geometry <- function(spatial, ids, object = NULL) {
  if (is.null(spatial) || isFALSE(spatial)) {
    return(NULL)
  }
  if (isTRUE(spatial)) {
    spatial <- list()
  }
  if (is.matrix(spatial) || is.data.frame(spatial)) {
    spatial <- list(coordinates = spatial)
  }
  fields <- c(
    "coordinates",
    "slice",
    "k",
    "radius",
    "unit",
    "resolution",
    "boundary_tolerance",
    "edge_type",
    "alignment",
    "adjacency",
    "image"
  )
  if (
    !is.list(spatial) ||
      anyDuplicated(names(spatial)) ||
      (length(spatial) && is.null(names(spatial))) ||
      !all(names(spatial) %in% fields)
  ) {
    stop("Invalid spatial evaluation options.", call. = FALSE)
  }
  coords <- spatial$coordinates
  if (is.null(coords) || is.character(coords)) {
    if (!inherits(object, "Seurat")) {
      stop(
        "Supply spatial coordinates or a native Seurat object.",
        call. = FALSE
      )
    }
    coords <- resolve_spatial_spot_coords(
      object,
      ids,
      image = spatial$image,
      coord.cols = coords %||% c("x", "y")
    )
  }
  coords <- as.matrix(benchmark_numeric_matrix(coords, "spatial coordinates"))
  if (!all(ids %in% rownames(coords)) || ncol(coords) != 2L) {
    stop("Coordinates must cover all units in two dimensions.", call. = FALSE)
  }
  coords <- coords[ids, , drop = FALSE]
  attr(coords, "spatial_source") <- attr(coords, "spatial_transform") <- NULL
  colnames(coords) <- c("x", "y")
  get <- function(field, default = NULL) {
    if (is.null(spatial[[field]])) {
      return(default)
    }
    as.character(benchmark_unit_vector(spatial[[field]], ids, field, object))
  }
  slice <- get("slice", rep("sample", length(ids)))
  edge_type <- get("edge_type", rep("unspecified", length(ids)))
  alignment <- get("alignment")
  if (!is.null(alignment) && anyDuplicated(data.frame(slice, alignment))) {
    stop(
      "Each alignment identifier must be unique within a slice.",
      call. = FALSE
    )
  }
  tol <- spatial$boundary_tolerance %||% 0
  benchmark_assert_number(tol, "boundary_tolerance", lower = 0)
  mode <- c(
    !is.null(spatial$k),
    !is.null(spatial$radius),
    !is.null(spatial$adjacency)
  )
  if (sum(mode) > 1L) {
    stop("Choose only one of k, radius and adjacency.", call. = FALSE)
  }
  if (!is.null(spatial$radius) || tol > 0) {
    validate_scalar_string(spatial$unit, "unit")
    benchmark_assert_number(
      spatial$resolution,
      "resolution",
      lower = 0,
      strict = TRUE
    )
  }
  if (!is.null(spatial$radius)) {
    benchmark_assert_number(spatial$radius, "radius", lower = 0, strict = TRUE)
  }
  k <- if (!any(mode)) 6L else spatial$k
  if (!is.null(k)) {
    benchmark_assert_number(k, "k", lower = 1, integer = TRUE)
  }
  if (!is.null(spatial$adjacency)) {
    graph <- benchmark_numeric_matrix(
      spatial$adjacency,
      "spatial adjacency",
      TRUE
    )
    if (
      !setequal(ids, rownames(graph)) ||
        !setequal(ids, colnames(graph)) ||
        any(matrix_values(graph) < 0)
    ) {
      stop(
        "Spatial adjacency must be non-negative and cover exactly the requested units.",
        call. = FALSE
      )
    }
    graph <- Matrix::Matrix(graph[ids, ids], sparse = TRUE)
    indices <- Matrix::which((graph > 0) | Matrix::t(graph > 0), arr.ind = TRUE)
    indices <- indices[indices[, 1L] < indices[, 2L], , drop = FALSE]
    i <- indices[, 1L]
    j <- indices[, 2L]
    if (any(slice[i] != slice[j])) {
      stop("Spatial adjacency cannot link different slices.", call. = FALSE)
    }
    edges <- data.frame(
      i,
      j,
      distance = sqrt(rowSums(
        (coords[i, , drop = FALSE] - coords[j, , drop = FALSE])^2
      ))
    )
  } else {
    edges <- do.call(
      rbind,
      lapply(split(seq_along(slice), slice), function(idx) {
        if (length(idx) < 2L) {
          return(NULL)
        }
        x <- coords[idx, , drop = FALSE]
        if (!is.null(k)) {
          nn <- benchmark_neighbors(x, k)
          part <- data.frame(
            i = as.vector(row(nn$index)),
            j = as.vector(nn$index),
            distance = as.vector(nn$distance)
          )
        } else {
          part <- benchmark_radius_pairs(x, spatial$radius)
        }
        if (is.null(part)) {
          return(NULL)
        }
        data.frame(i = idx[part$i], j = idx[part$j], distance = part$distance)
      })
    )
  }
  if (is.null(edges) || !nrow(edges)) {
    stop("No spatial edges meet the requested criteria.", call. = FALSE)
  }
  i <- pmin(edges$i, edges$j)
  j <- pmax(edges$i, edges$j)
  edges <- unique(data.frame(i, j, distance = edges$distance))
  edges <- edges[order(edges$i, edges$j), , drop = FALSE]
  rownames(edges) <- NULL
  edges$slice <- slice[edges$i]
  design <- list(
    coordinates = coords,
    slice = slice,
    edge_type = edge_type,
    alignment = alignment,
    edges = edges,
    k = k,
    radius = spatial$radius,
    boundary_tolerance = tol,
    unit = spatial$unit %||% "coordinate",
    resolution = spatial$resolution
  )
  design$hash <- rlang::hash(design)
  design
}

benchmark_saved_geometry <- function(previous, ids) {
  design <- previous$artifacts$spatial_graph
  if (is.null(design)) {
    return(NULL)
  }
  key <- design$hash
  design$hash <- NULL
  if (
    !identical(key, previous$provenance$evaluation_policy$spatial$hash) ||
      !identical(rlang::hash(design), key) ||
      !setequal(rownames(design$coordinates), ids)
  ) {
    stop(
      "Saved spatial geometry or unit identifiers have changed.",
      call. = FALSE
    )
  }
  design$hash <- key
  design
}

benchmark_boundary_score <- function(
  actual,
  detected,
  edges,
  coords,
  tolerance
) {
  count <- c(predicted = sum(detected), truth = sum(actual))
  if (tolerance > 0 && all(count > 0)) {
    mid <- (coords[edges$i, , drop = FALSE] + coords[edges$j, , drop = FALSE]) /
      2
    rownames(mid) <- NULL
    hits <- vapply(
      split(seq_along(actual), edges$slice),
      function(idx) {
        predicted <- idx[detected[idx]]
        reference <- idx[actual[idx]]
        if (!length(predicted) || !length(reference)) {
          return(c(0, 0))
        }
        covered <- function(a, b) {
          sum(
            benchmark_neighbors(
              mid[a, , drop = FALSE],
              1L,
              mid[b, , drop = FALSE]
            )$distance <=
              tolerance
          )
        }
        c(covered(reference, predicted), covered(predicted, reference))
      },
      numeric(2)
    )
    numerator <- rowSums(hits)
  } else {
    numerator <- rep(sum(detected & actual), 2L)
  }
  rate <- ifelse(count > 0, numerator / count, 0)
  f1 <- if (!sum(count)) {
    NA_real_
  } else if (!sum(rate)) {
    0
  } else {
    2 * prod(rate) / sum(rate)
  }
  list(
    value = c(
      precision = if (sum(count)) unname(rate[1]) else NA_real_,
      recall = if (sum(count)) unname(rate[2]) else NA_real_,
      F1 = f1
    ),
    support = c(unname(count), sum(count))
  )
}

benchmark_domain_structure <- function(
  prediction,
  truth,
  geometry,
  replicates = NULL
) {
  ids <- rownames(geometry$coordinates)
  p <- prediction[ids]
  y <- truth[ids]
  slice <- geometry$slice
  e <- geometry$edges
  e$prediction <- p[e$i] != p[e$j]
  e$truth <- y[e$i] != y[e$j]
  e$spot_a <- ids[e$i]
  e$spot_b <- ids[e$j]
  e$region_a <- geometry$edge_type[e$i]
  e$region_b <- geometry$edge_type[e$j]
  usable <- !is.na(e$prediction)
  scored <- usable & !is.na(e$truth)
  same <- which(usable & !e$prediction)
  graph <- igraph::make_empty_graph(length(p), directed = FALSE)
  if (length(same)) {
    graph <- igraph::add_edges(graph, as.vector(rbind(e$i[same], e$j[same])))
  }
  components <- igraph::components(graph)
  valid <- !is.na(p)
  idx <- which(valid & !duplicated(components$membership))
  parts <- data.frame(
    slice = slice[idx],
    domain = unname(p[idx]),
    component = components$membership[idx],
    size = components$csize[components$membership[idx]]
  )
  n <- sum(valid)
  group <- if (n) interaction(parts$slice, parts$domain, drop = TRUE)
  largest <- if (n) vapply(split(parts$size, group), max, numeric(1))
  fragmentation <- if (n > length(largest)) {
    (nrow(parts) - length(largest)) / (n - length(largest))
  } else {
    NA_real_
  }
  value <- c(
    continuity = if (n) sum(largest) / n else NA_real_,
    same_domain_fraction = if (any(usable)) {
      mean(!e$prediction[usable])
    } else {
      NA_real_
    },
    fragmentation = fragmentation,
    n_components = if (n) nrow(parts) else NA_integer_,
    boundary_accuracy = if (any(scored)) {
      mean(e$truth[scored] == e$prediction[scored])
    } else {
      NA_real_
    },
    spatial_edge_coverage = mean(usable)
  )
  support <- c(
    continuity = n,
    same_domain_fraction = sum(usable),
    fragmentation = n,
    n_components = n,
    boundary_accuracy = sum(scored),
    spatial_edge_coverage = nrow(e)
  )
  for (tol in unique(c(0, geometry$boundary_tolerance))) {
    z <- benchmark_boundary_score(
      e$truth[scored],
      e$prediction[scored],
      e[scored, , drop = FALSE],
      geometry$coordinates,
      tol
    )
    fields <- paste0(
      if (tol == 0) "boundary_" else "tolerant_boundary_",
      names(z$value)
    )
    value[fields] <- z$value
    support[fields] <- z$support
  }
  compare <- function(x, y) {
    ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 2L) {
      return(NA_real_)
    }
    unname(benchmark_sparse_ari_nmi(x[ok], y[ok])[["ari"]])
  }
  agreement <- stability <- NULL
  if (!is.null(geometry$alignment) && length(unique(slice)) > 1L) {
    pairs <- utils::combn(unique(slice), 2, simplify = FALSE)
    agreement <- do.call(
      rbind,
      lapply(pairs, function(pair) {
        a <- which(slice == pair[1L])
        b <- which(slice == pair[2L])
        j <- b[match(geometry$alignment[a], geometry$alignment[b])]
        data.frame(
          slice_a = pair[1L],
          slice_b = pair[2L],
          n = sum(!is.na(p[a]) & !is.na(p[j])),
          ARI = compare(p[a], p[j])
        )
      })
    )
    support["slice_consistency"] <- sum(is.finite(agreement$ARI))
    value["slice_consistency"] <- if (support["slice_consistency"]) {
      mean(agreement$ARI, na.rm = TRUE)
    } else {
      NA_real_
    }
  }
  if (!is.null(replicates)) {
    if (!is.list(replicates) || !length(replicates)) {
      stop("Supply a list of replicate partitions.", call. = FALSE)
    }
    replicate_ids <- names(replicates) %||% as.character(seq_along(replicates))
    if (
      anyNA(replicate_ids) ||
        anyDuplicated(replicate_ids) ||
        any(!nzchar(trimws(replicate_ids)))
    ) {
      stop(
        "Use unique, non-empty spatial replicate identifiers.",
        call. = FALSE
      )
    }
    stability <- data.frame(
      replicate_id = replicate_ids,
      ARI = vapply(
        replicates,
        function(x) compare(p, benchmark_align_prediction(x, ids)),
        numeric(1)
      )
    )
    support["replicate_stability"] <- sum(is.finite(stability$ARI))
    value["replicate_stability"] <- if (support["replicate_stability"]) {
      mean(stability$ARI, na.rm = TRUE)
    } else {
      NA_real_
    }
  }
  list(
    summary = value,
    support = support,
    boundaries = e,
    components = parts,
    slice_pairs = agreement,
    stability = stability
  )
}
