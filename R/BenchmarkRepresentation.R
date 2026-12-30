benchmark_representation_truth <- function(
  gold_standard,
  object = NULL,
  batch = NULL,
  original = NULL,
  donor = NULL,
  modality = NULL
) {
  if (is.data.frame(gold_standard)) {
    meta <- gold_standard
    if ("cell_id" %in% names(meta)) {
      rownames(meta) <- meta$cell_id
    }
    if (
      is.null(rownames(meta)) ||
        anyNA(rownames(meta)) ||
        anyDuplicated(rownames(meta))
    ) {
      stop("Use unique cell IDs for representation metadata.", call. = FALSE)
    }
    gold_standard <- lapply(meta, function(x) {
      stats::setNames(x, rownames(meta))
    })
  }
  if (!is.list(gold_standard) || is.null(gold_standard)) {
    gold_standard <- list(celltype = gold_standard)
  }
  values <- list(
    celltype = gold_standard[["celltype"]] %||% gold_standard[["labels"]],
    batch = batch %||% gold_standard[["batch"]],
    donor = donor %||% gold_standard[["donor"]],
    modality = modality %||% gold_standard[["modality"]]
  )
  original <- original %||% gold_standard[["original"]]
  if (!is.null(original)) {
    original <- benchmark_numeric_matrix(
      original,
      "original cell representation"
    )
  }
  named <- Filter(function(x) !is.null(names(x)), values)
  ids <- if (length(named)) {
    names(named[[1L]])
  } else {
    rownames(original) %||% colnames(object)
  }
  if (length(ids) < 2L) {
    stop(
      "Provide cell IDs and biological labels, batches or a reference embedding.",
      call. = FALSE
    )
  }
  out <- data.frame(row.names = ids)
  for (key in names(values)) {
    if (!is.null(values[[key]])) {
      out[[key]] <- as.character(benchmark_unit_vector(
        values[[key]],
        ids,
        key,
        object
      ))
    }
  }
  if (!ncol(out) && is.null(original)) {
    stop(
      "No evaluation metadata or reference embedding supplied.",
      call. = FALSE
    )
  }
  if (!is.null(original)) {
    if (!setequal(ids, rownames(original))) {
      stop("Unaligned original cell representation.", call. = FALSE)
    }
    original <- original[ids, , drop = FALSE]
  }
  list(meta = out, original = original)
}

benchmark_evaluate_representation <- function(
  value,
  truth,
  k_graph,
  rare_threshold
) {
  benchmark_assert_number(k_graph, "k_graph", lower = 1L, integer = TRUE)
  benchmark_assert_number(
    rare_threshold,
    "rare_threshold",
    lower = 0,
    upper = 1
  )
  ids <- rownames(truth$meta)
  meta <- truth$meta
  x <- if (is.list(value) && !is.data.frame(value)) {
    value
  } else {
    list(embedding = value)
  }
  graph <- x[["graph"]]
  if (!is.null(x[["embedding"]]) && !is.null(graph)) {
    stop("Choose a single graph or embedding.", call. = FALSE)
  }
  k <- min(k_graph, length(ids) - 1L)
  if (!is.null(graph)) {
    g <- benchmark_numeric_matrix(graph, "cell graph", TRUE)
    if (
      !setequal(rownames(g), ids) ||
        !setequal(colnames(g), ids) ||
        any(matrix_values(g) < 0)
    ) {
      stop("Unaligned or negative graph.", call. = FALSE)
    }
    index <- benchmark_graph_neighbors(g, ids, k)
    kind <- "graph"
  } else {
    emb <- x[["embedding"]]
    if (inherits(emb, "DimReduc")) {
      emb <- SeuratObject::Embeddings(emb)
    }
    emb <- benchmark_numeric_matrix(emb, "cell embedding")
    if (!setequal(rownames(emb), ids)) {
      stop("Unaligned embedding cell IDs.", call. = FALSE)
    }
    index <- benchmark_neighbors(emb[ids, , drop = FALSE], k)$index
    kind <- "embedding"
  }
  n <- rowSums(!is.na(index))
  if (!any(n > 0L)) {
    stop("No non-self neighbors are available for evaluation.", call. = FALSE)
  }
  cells <- data.frame(cell_id = ids, n_neighbors = n, representation = kind)
  rows <- list()
  collect <- function(key, v, category, rank = TRUE) {
    cells[[key]] <<- v
    rows[[key]] <<- benchmark_observations(
      stats::setNames(benchmark_mean_defined(v), key),
      sum(is.finite(v)),
      category = category,
      ranking = rank
    )
  }
  label <- meta[["celltype"]]
  summary <- NULL
  if (!is.null(label) && length(unique(label)) > 1L) {
    purity <- rowSums(
      matrix(label[index], nrow(index)) == label,
      na.rm = TRUE
    ) /
      ncol(index)
    collect("celltype_purity", purity, "bio")
    group <- split(purity, label)
    summary <- data.frame(
      celltype = names(group),
      n = lengths(group),
      purity = vapply(group, mean, numeric(1)),
      row.names = NULL
    )
    rare <- summary$n <= rare_threshold * length(ids)
    if (any(rare)) {
      rows$rare <- benchmark_observations(
        c(rare_group_purity = mean(summary$purity[rare])),
        sum(summary$n[rare]),
        category = "rare"
      )
    }
    cells$celltype <- label
  }
  for (key in intersect(c("batch", "modality", "donor"), names(meta))) {
    v <- meta[[key]]
    lev <- unique(v)
    if (length(lev) < 2L) {
      next
    }
    error <- numeric(length(ids))
    for (g in lev) {
      expected <- (sum(v == g) - (v == g)) / (length(ids) - 1)
      frequency <- rowSums(matrix(v[index], nrow(index)) == g, na.rm = TRUE) /
        pmax(n, 1L)
      error <- error + abs(frequency - expected)
    }
    mixing <- ifelse(n > 0L, 1 - pmin(1, error / 2), NA_real_)
    collect(
      paste0(key, "_mixing"),
      mixing,
      if (key == "donor") "diagnostic" else "batch",
      key != "donor"
    )
  }
  if (!is.null(truth$original)) {
    before <- benchmark_neighbors(truth$original, k)$index
    overlap <- vapply(
      seq_along(ids),
      function(i) mean(before[i, ] %in% index[i, ]),
      numeric(1)
    )
    collect("neighborhood_preservation", overlap, "preservation")
  }
  rows$coverage <- benchmark_observations(
    c(neighbor_coverage = sum(n) / (as.numeric(k) * length(ids))),
    length(ids),
    category = "completeness",
    ranking = FALSE
  )
  list(
    observations = dplyr::bind_rows(rows),
    per_cell = cells,
    per_celltype = summary,
    n_expected = length(ids),
    n_evaluated = sum(n > 0L),
    representation = kind
  )
}

benchmark_evaluate_profiles <- function(
  x,
  truth,
  binary = FALSE,
  feature_map = NULL,
  sample_map = NULL,
  strata = NULL,
  counts = FALSE
) {
  a <- benchmark_profile_align(x, truth, sample_map, feature_map)
  if (counts) {
    for (m in list(x, truth)) {
      values <- matrix_values(m)
      if (any(values < 0 | values != floor(values))) {
        stop("Peak counts must be non-negative integers.", call. = FALSE)
      }
    }
  }
  tab <- benchmark_profile_tables(a, binary, strata)
  columns <- if (binary) c("AUROC", "AUPRC") else c("Pearson", "Spearman")
  metric <- function(df, prefix) {
    both <- vapply(
      df[, columns, drop = FALSE],
      benchmark_mean_defined,
      numeric(1)
    )
    n <- vapply(
      df[, columns, drop = FALSE],
      function(z) sum(is.finite(z)),
      numeric(1)
    )
    benchmark_observations(
      stats::setNames(both, paste0(prefix, columns)),
      n,
      category = "recovery"
    )
  }
  rows <- list(
    a$coverage,
    metric(tab$feature, "feature_"),
    metric(tab$unit, "sample_")
  )
  if (!binary) {
    rows$error <- benchmark_observations(
      c(RMSE = sqrt(mean(tab$feature$RMSE^2)), MAE = mean(tab$feature$MAE)),
      length(a$x),
      "lower",
      "error"
    )
  }
  if (counts) {
    exact <- length(a$x) - Matrix::nnzero(a$x - a$y)
    rows$recount <- benchmark_observations(
      c(recount_agreement = exact / length(truth)),
      length(truth),
      category = "recovery"
    )
  }
  list(
    observations = dplyr::bind_rows(rows),
    support_hash = a$support_hash,
    per_feature = tab$feature,
    per_sample = tab$unit,
    per_stratum = tab$by_group,
    n_expected = ncol(truth),
    n_evaluated = ncol(a$y)
  )
}
