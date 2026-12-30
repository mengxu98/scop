benchmark_integration_reference <- function(
  original,
  trajectory,
  trajectory_root,
  object,
  ids,
  k,
  hvg_n
) {
  if (!is.null(original)) {
    if (
      is.character(original) &&
        length(original) == 1L &&
        inherits(object, "Seurat")
    ) {
      if (!original %in% SeuratObject::Reductions(object)) {
        stop("Unknown reference reduction.", call. = FALSE)
      }
      original <- SeuratObject::Embeddings(object[[original]])
    }
    original <- benchmark_numeric_matrix(original, "original representation")
    if (!setequal(ids, rownames(original))) {
      stop("Original and integrated cells do not match.", call. = FALSE)
    }
    original <- original[ids, , drop = FALSE]
  }
  benchmark_assert_number(hvg_n, "hvg_n", lower = 1, integer = TRUE)
  root_source <- if (is.null(trajectory_root)) "automatic" else "user"
  if (!is.null(trajectory)) {
    trajectory <- benchmark_unit_vector(
      trajectory,
      ids,
      "trajectory",
      object,
      missing = TRUE
    )
    if (
      !is.numeric(trajectory) ||
        any(is.infinite(trajectory)) ||
        sum(is.finite(trajectory)) < 3L ||
        length(unique(trajectory[is.finite(trajectory)])) < 2L
    ) {
      stop("Use at least three informative trajectory values.", call. = FALSE)
    }
    if (is.null(trajectory_root)) {
      trajectory_root <- sort(
        ids[which(trajectory == min(trajectory, na.rm = TRUE))],
        method = "radix"
      )[1L]
    }
    if (
      length(trajectory_root) != 1L ||
        !trajectory_root %in% ids ||
        !is.finite(trajectory[[trajectory_root]])
    ) {
      stop("The trajectory root must be a labeled cell.", call. = FALSE)
    }
  } else if (!is.null(trajectory_root)) {
    stop("A trajectory root requires trajectory truth.", call. = FALSE)
  }
  list(
    original = original,
    trajectory = trajectory,
    root = trajectory_root,
    root_source = root_source,
    hvg_n = hvg_n,
    neighbors = if (!is.null(original)) benchmark_neighbors(original, k)$index
  )
}

benchmark_graph_neighbors <- function(graph, ids, k) {
  g <- Matrix::Matrix(graph[ids, ids, drop = FALSE], sparse = TRUE)
  g <- methods::as(g, "generalMatrix")
  entries <- Matrix::summary(g)
  edges <- entries[entries$i != entries$j & entries$x > 0, , drop = FALSE]
  edges <- edges[
    order(edges$i, -edges$x, ids[edges$j], method = "radix"),
    ,
    drop = FALSE
  ]
  index <- matrix(
    NA_integer_,
    length(ids),
    min(k, length(ids) - 1L),
    dimnames = list(ids, NULL)
  )
  if (nrow(edges)) {
    rank <- sequence(rle(edges$i)$lengths)
    use <- rank <= ncol(index)
    index[cbind(edges$i[use], rank[use])] <- edges$j[use]
  }
  index
}

benchmark_integration_evidence <- function(
  reference,
  ids,
  batch,
  celltype,
  embedding,
  graph,
  features,
  k
) {
  isolated <- character()
  if (!is.null(celltype)) {
    counts <- rowSums(table(celltype, batch) > 0L)
    if (length(unique(batch)) > 1L) isolated <- names(counts)[counts == 1L]
  }
  if (
    !length(isolated) &&
      is.null(reference$original) &&
      is.null(reference$trajectory)
  ) {
    return(list())
  }
  index <- if (!is.null(graph)) {
    benchmark_graph_neighbors(graph, ids, k)
  } else {
    benchmark_neighbors(embedding, k)$index
  }
  cells <- data.frame(cell_id = ids, n_neighbors = rowSums(!is.na(index)))
  measurements <- list()
  add <- function(metric, value, n, category = "preservation") {
    measurements[[metric]] <<- data.frame(
      metric = metric,
      category = category,
      value = value,
      scaled = value,
      direction = "higher",
      n_evaluated = n
    )
  }
  if (length(isolated)) {
    hits <- matrix(as.character(celltype)[index], nrow(index)) ==
      as.character(celltype)
    cells$isolated_recall <- ifelse(
      celltype %in% isolated,
      rowSums(hits, na.rm = TRUE) / ncol(index),
      NA_real_
    )
    use <- which(celltype %in% isolated)
    by_label <- tapply(
      cells$isolated_recall[use],
      as.character(celltype[use]),
      mean
    )
    add("isolated_label_recall", mean(by_label), length(use), "rare")
  }
  if (!is.null(reference$neighbors)) {
    orig <- reference$neighbors
    cells$neighbor_overlap <- vapply(
      seq_len(nrow(index)),
      function(i) {
        sum(orig[i, ] %in% index[i, ]) / ncol(orig)
      },
      numeric(1)
    )
    add("neighborhood_preservation", mean(cells$neighbor_overlap), nrow(index))
  }
  if (!is.null(reference$original) && !is.null(features)) {
    x <- benchmark_numeric_matrix(reference$original, "original features", TRUE)
    y <- benchmark_numeric_matrix(features, "corrected features", TRUE)
    common <- sort(intersect(colnames(x), colnames(y)), method = "radix")
    if (length(common) < 2L) {
      stop("At least two matching features are required.", call. = FALSE)
    }
    x <- x[ids, common, drop = FALSE]
    y <- y[ids, common, drop = FALSE]
    top <- function(v) {
      variance <- Matrix::colMeans(v^2) - Matrix::colMeans(v)^2
      order(-variance, common, method = "radix")[seq_len(min(
        reference$hvg_n,
        length(common)
      ))]
    }
    a <- top(x)
    b <- top(y)
    add("HVG_conservation", mean(a %in% b), length(a))
    n <- length(common)
    vx <- Matrix::rowSums(x^2) - Matrix::rowSums(x)^2 / n
    vy <- Matrix::rowSums(y^2) - Matrix::rowSums(y)^2 / n
    xy <- Matrix::rowSums(x * y) - Matrix::rowSums(x) * Matrix::rowSums(y) / n
    valid <- vx > 0 & vy > 0
    cells$expression_correlation <- NA_real_
    cells$expression_correlation[valid] <- pmax(
      -1,
      pmin(1, xy[valid] / sqrt(vx[valid] * vy[valid]))
    )
    add(
      "expression_conservation",
      if (any(valid)) mean(cells$expression_correlation[valid]) else NA_real_,
      sum(valid)
    )
    add(
      "feature_coverage",
      length(common) / ncol(reference$original),
      ncol(reference$original),
      "completeness"
    )
  }
  if (!is.null(reference$trajectory)) {
    valid <- !is.na(index)
    g <- igraph::make_empty_graph(length(ids), directed = FALSE)
    if (any(valid)) {
      g <- igraph::add_edges(
        g,
        as.vector(rbind(row(index)[valid], index[valid]))
      )
    }
    d <- as.numeric(igraph::distances(
      g,
      v = match(reference$root, ids),
      weights = NA
    ))
    labeled <- is.finite(reference$trajectory)
    keep <- is.finite(d) & labeled
    cells$distance_from_root <- ifelse(is.finite(d), d, NA_real_)
    rho <- if (
      sum(keep) >= 3 &&
        length(unique(d[keep])) > 1L &&
        length(unique(reference$trajectory[keep])) > 1L
    ) {
      stats::cor(d[keep], reference$trajectory[keep], method = "spearman")
    } else {
      NA_real_
    }
    add("trajectory_conservation", rho, sum(keep), "trajectory")
    add(
      "trajectory_coverage",
      sum(keep) / sum(labeled),
      sum(labeled),
      "completeness"
    )
  }
  list(
    metrics = do.call(rbind, measurements),
    per_cell = cells,
    isolated = isolated
  )
}
