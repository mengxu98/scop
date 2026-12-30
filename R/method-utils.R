resolve_expression_input <- function(object, assay = NULL, layer = "data") {
  if (inherits(object, "Seurat")) {
    assay <- assay %||% SeuratObject::DefaultAssay(object)
    return(list(
      matrix = GetAssayData5(object, assay = assay, layer = layer),
      assay = assay
    ))
  }
  if (
    is_disk_matrix(object) ||
      inherits(object, c("matrix", "data.frame", "Matrix"))
  ) {
    return(list(matrix = object, assay = assay))
  }
  log_message(
    "{.arg object} must be a Seurat object or expression matrix.",
    message_type = "error"
  )
}

validate_named_param_list <- function(
  x,
  arg,
  require_list = FALSE,
  type_message = "must be a list",
  names_message = "must contain named arguments only"
) {
  if (isTRUE(require_list) && !is.list(x)) {
    log_message(
      paste("{.arg {arg}}", type_message),
      message_type = "error"
    )
  }
  if (length(x) == 0L) {
    return(invisible(TRUE))
  }
  nms <- names(x)
  if (is.null(nms) || any(is.na(nms) | !nzchar(nms))) {
    log_message(
      paste("{.arg {arg}}", names_message),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

validate_named_list <- function(x, arg) {
  validate_named_param_list(
    x,
    arg,
    require_list = TRUE,
    type_message = "must be a named list",
    names_message = "must be a named list"
  )
}

validate_scalar_string <- function(
  x,
  arg,
  require_character = TRUE,
  message = "must be a single non-empty string"
) {
  if (
    (isTRUE(require_character) && !is.character(x)) ||
      is.null(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !nzchar(x)
  ) {
    log_message(
      paste("{.arg {arg}}", message),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

validate_scalar_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    log_message(
      "{.arg {arg}} must be TRUE or FALSE",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

validate_scalar_integer <- function(
  x,
  arg,
  minimum = 1L,
  message = "must be a positive integer"
) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x) ||
      x < minimum ||
      x > .Machine$integer.max ||
      x != as.integer(x)
  ) {
    log_message(
      paste("{.arg {arg}}", message),
      message_type = "error"
    )
  }
  as.integer(x)
}

validate_positive_integer <- function(x, arg) {
  validate_scalar_integer(x, arg, minimum = 1L)
}

prepare_mapping_reference <- function(
  reference,
  ref_group,
  column_error = "{.arg ref_group} must be one of the column names in the meta.data",
  length_error = "Length of {.arg ref_group} must be one or length of {.arg srt_ref}"
) {
  if (length(ref_group) == ncol(reference)) {
    reference[["ref_group"]] <- ref_group
  } else if (length(ref_group) == 1) {
    if (!ref_group %in% colnames(reference@meta.data)) {
      log_message(column_error, message_type = "error")
    } else {
      reference[["ref_group"]] <- reference[[ref_group]]
    }
  } else {
    log_message(length_error, message_type = "error")
  }
  reference
}

mapping_default_umap <- function(reference) {
  reductions <- SeuratObject::Reductions(reference)
  sort(grep("umap", reductions, ignore.case = TRUE, value = TRUE))[1L]
}

mapping_projection_method <- function(
  reference,
  ref_umap,
  projection_method,
  distance_metric,
  verbose
) {
  projection_method <- match.arg(projection_method, c("model", "knn"))
  if (
    projection_method == "model" &&
      !"model" %in% names(reference[[ref_umap]]@misc)
  ) {
    log_message(
      "No UMAP model detected. Set the projection_method to 'knn'",
      message_type = "warning",
      verbose = verbose
    )
    projection_method <- "knn"
  }
  if (
    projection_method == "model" &&
      !distance_metric %in% c("euclidean", "cosine", "manhattan", "hamming")
  ) {
    log_message(
      "distance_metric must be one of euclidean, cosine, manhattan, and hamming when projection_method='model'",
      message_type = "error"
    )
  }
  projection_method
}

resolve_reference_labels <- function(reference, reference_label) {
  if (
    missing(reference_label) ||
      is.null(reference_label) ||
      length(reference_label) != 1L
  ) {
    log_message(
      "{.arg reference_label} must be a single reference metadata column",
      message_type = "error"
    )
  }
  if (!reference_label %in% colnames(reference[[]])) {
    log_message(
      "{.arg reference_label} {.val {reference_label}} is not present in {.arg reference}",
      message_type = "error"
    )
  }
  reference[[reference_label, drop = TRUE]]
}

deconv_validate_cell_ids <- function(ids, data_label) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    log_message(
      "{.val {data_label}} must have unique, non-missing cell IDs",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

deconv_align_reference <- function(
  ref_counts,
  reference,
  reference_label,
  verbose = TRUE
) {
  resolve_reference_labels(reference, reference_label)
  meta <- reference[[]]
  cells <- colnames(ref_counts)
  deconv_validate_cell_ids(cells, "Reference counts")
  deconv_validate_cell_ids(rownames(meta), "Reference metadata")
  matched <- match(cells, rownames(meta))
  if (anyNA(matched)) {
    log_message(
      "Reference metadata is missing cell IDs present in the selected assay",
      message_type = "error"
    )
  }
  labels <- meta[[reference_label]][matched]
  keep <- !is.na(labels) & nzchar(as.character(labels))
  if (!all(keep)) {
    log_message(
      "Drop {.val {sum(!keep)}} reference cells with missing {.arg reference_label}",
      verbose = verbose
    )
  }
  if (!any(keep)) {
    log_message(
      "{.arg reference_label} must contain at least one non-missing class in the selected assay",
      message_type = "error"
    )
  }
  labels <- as.character(labels[keep])
  labels <- stats::setNames(
    factor(labels, levels = unique(labels)),
    cells[keep]
  )
  list(counts = ref_counts[, cells[keep], drop = FALSE], labels = labels)
}

deconv_check_cell_order <- function(counts, cell_ids, data_label) {
  deconv_validate_cell_ids(colnames(counts), "Deconvolution counts")
  if (!identical(colnames(counts), cell_ids)) {
    log_message(
      "{.val {data_label}} cell IDs and order must exactly match the count matrix",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

resolve_common_features <- function(
  srt,
  reference,
  assay,
  reference_assay,
  features = NULL
) {
  common <- intersect(
    rownames(srt[[assay]]),
    rownames(reference[[reference_assay]])
  )
  if (!is.null(features)) {
    common <- intersect(features, common)
  }
  common
}

resolve_spatial_spot_coords <- function(
  srt,
  spot_ids,
  image = NULL,
  coord.cols = c("x", "y"),
  coordinate_space = c("raw", "legacy_display")
) {
  coordinate_space <- match.arg(coordinate_space)
  resolved <- spatial_analysis_coords(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space,
    image_policy = "strict"
  )
  matched <- match(spot_ids, resolved$data$cell_id)
  if (anyNA(matched)) {
    log_message(
      "Spatial coordinates are missing for one or more requested spots",
      message_type = "error"
    )
  }
  coords <- resolved$data[matched, c("x", "y"), drop = FALSE]
  rownames(coords) <- spot_ids
  attr(coords, "spatial_source") <- resolved$source
  attr(coords, "spatial_transform") <- resolved$transform
  coords
}

collapse_parameter_value <- function(x) {
  if (is.null(x)) {
    return(NA_character_)
  }
  if (length(x) == 0L) {
    return("")
  }
  paste(as.character(x), collapse = ",")
}

pick_case_insensitive_column <- function(x, candidates) {
  nm <- colnames(x)
  hit <- candidates[tolower(candidates) %in% tolower(nm)][1]
  if (is.na(hit)) {
    return(NULL)
  }
  nm[match(tolower(hit), tolower(nm))]
}

pick_numeric_column <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0L) {
    return(rep(NA_real_, nrow(df)))
  }
  suppressWarnings(as.numeric(df[[hit[[1L]]]]))
}

resource_ref <- function(base, path) {
  path <- gsub("^/+", "", path)
  if (dir.exists(base)) {
    return(file.path(base, path))
  }
  paste0(sub("/+$", "", base), "/", path)
}

resolve_method_features <- function(mat, features = NULL, nfeatures = 2000) {
  if (!is.null(features)) {
    features <- intersect(features, rownames(mat))
    if (length(features) == 0L) {
      log_message(
        "No requested {.arg features} are present in the expression matrix.",
        message_type = "error"
      )
    }
    return(features)
  }
  vars <- disk_feature_variances(mat, unbiased = FALSE)
  head(
    names(sort(vars, decreasing = TRUE)),
    min(length(vars), as.integer(nfeatures))
  )
}

fitdevo_score <- function(
  mat,
  bgw,
  nfeatures,
  normalize,
  sample.specific,
  pc.num,
  max.cells,
  seed,
  backend,
  verbose
) {
  if (
    !is.numeric(bgw) ||
      is.null(names(bgw)) ||
      anyNA(names(bgw)) ||
      any(!nzchar(names(bgw))) ||
      anyDuplicated(names(bgw)) ||
      any(!bgw %in% c(0, 1))
  ) {
    log_message(
      "{.arg bgw} must be the author-provided gene-named binary weight vector.",
      message_type = "error"
    )
  }
  bgw_names <- toupper(names(bgw))
  if (anyDuplicated(bgw_names)) {
    log_message(
      "{.arg bgw} must contain unique gene names ignoring case.",
      message_type = "error"
    )
  }
  names(bgw) <- bgw_names
  if (
    is.null(rownames(mat)) ||
      is.null(colnames(mat)) ||
      anyDuplicated(colnames(mat)) ||
      ncol(mat) < 2L
  ) {
    log_message(
      "FitDevo requires gene names and at least two uniquely named cells.",
      message_type = "error"
    )
  }
  mat <- disk_ensure_dgc(mat)
  if (any(!is.finite(mat@x)) || any(mat@x < 0)) {
    log_message(
      "FitDevo requires finite nonnegative expression.",
      message_type = "error"
    )
  }
  labels <- toupper(rownames(mat))
  retain <- which(
    !is.na(labels) &
      nzchar(labels) &
      !duplicated(labels) &
      !duplicated(labels, fromLast = TRUE)
  )
  mat <- mat[retain, , drop = FALSE]
  rownames(mat) <- labels[retain]
  if (length(retain) < 2L) {
    log_message(
      "FitDevo requires at least two usable genes.",
      message_type = "error"
    )
  }
  for (value in list(nfeatures, pc.num, max.cells)) {
    if (
      length(value) != 1L ||
        !is.finite(value) ||
        value < 1L ||
        value > .Machine$integer.max ||
        value != floor(value)
    ) {
      log_message(
        "{.arg nfeatures}, {.arg pc.num}, and {.arg max.cells} must be positive integers.",
        message_type = "error"
      )
    }
  }
  validate_scalar_flag(normalize, "normalize")
  validate_scalar_flag(sample.specific, "sample.specific")
  if (sample.specific && max.cells < 2L) {
    log_message(
      "Sample-specific FitDevo requires at least two training cells.",
      message_type = "error"
    )
  }

  work <- SeuratObject::CreateSeuratObject(
    mat,
    project = "ALL",
    min.cells = 0L,
    min.features = 0L
  )
  if (normalize) {
    norm <- get_namespace_fun("Seurat", "NormalizeData.Seurat")
    work <- norm(
      work,
      normalization.method = "LogNormalize",
      scale.factor = 1e4,
      verbose = verbose
    )
  } else {
    SeuratObject::LayerData(
      work[["RNA"]],
      layer = "data"
    ) <- SeuratObject::LayerData(work[["RNA"]], layer = "counts")
  }
  expression <- SeuratObject::LayerData(work, assay = "RNA", layer = "data")
  weights <- bgw[names(bgw) %in% rownames(expression)]
  if (length(unique(weights)) < 2L) {
    log_message(
      "FitDevo needs both binary weight values among measured genes.",
      message_type = "error"
    )
  }
  pearson <- if (backend == "cpp") {
    function(x, y) {
      as.matrix(thisutils::sparse_cor(
        x,
        y,
        remove_na = FALSE,
        remove_inf = FALSE
      ))
    }
  } else {
    function(x, y) suppressWarnings(stats::cor(as.matrix(x), as.matrix(y)))
  }
  if (sample.specific) {
    check_r("withr", verbose = FALSE)
    withr::local_preserve_seed()
    if (ncol(work) > max.cells) {
      set.seed(seed)
      training_cells <- colnames(work)[sample.int(ncol(work), max.cells)]
      work <- subset(work, cells = training_cells)
    }
    find <- get_namespace_fun("Seurat", "FindVariableFeatures.Seurat")
    scale <- get_namespace_fun("Seurat", "ScaleData.Seurat")
    pca <- get_namespace_fun("Seurat", "RunPCA.Seurat")
    work <- find(
      work,
      selection.method = "vst",
      nfeatures = nfeatures,
      verbose = verbose
    )
    vars <- SeuratObject::VariableFeatures(work)
    work <- scale(work, features = vars, verbose = verbose)
    work <- pca(
      work,
      features = vars,
      npcs = min(pc.num, ncol(work) - 1L),
      seed.use = seed,
      verbose = verbose
    )
    pc <- SeuratObject::Embeddings(work, "pca")
    genes <- sort(names(weights))
    train <- SeuratObject::LayerData(work, assay = "RNA", layer = "data")
    coefficients <- pearson(Matrix::t(train[genes, , drop = FALSE]), pc)
    coefficients[is.na(coefficients)] <- 0
    design <- as.data.frame(coefficients)
    design$background <- unname(weights[genes])
    model <- stats::glm(
      background ~ .,
      data = design,
      family = stats::binomial()
    )
    weights <- weights[genes] +
      as.integer(stats::predict(model, type = "link") > 0)
  }
  scores <- as.numeric(pearson(
    expression[names(weights), , drop = FALSE],
    matrix(weights, ncol = 1L)
  ))
  names(scores) <- colnames(expression)
  relative <- rank(scores, ties.method = "average", na.last = "keep") /
    length(scores)
  names(relative) <- names(scores)
  list(
    scores = scores,
    relative = relative,
    weights = weights,
    status = "success"
  )
}

vector_rank_components <- function(pca) {
  if (!length(pca) || nrow(pca) < 2L || any(!is.finite(pca))) {
    log_message(
      "VECTOR requires finite principal components and at least two cells.",
      message_type = "error"
    )
  }
  ranked <- apply(pca, 2L, rank, ties.method = "average")
  bounds <- apply(ranked, 2L, range)
  span <- bounds[2L, ] - bounds[1L, ]
  if (any(span == 0)) {
    log_message(
      "VECTOR is undefined for constant principal components.",
      message_type = "error"
    )
  }
  list(ranked = ranked, minimum = bounds[1L, ], span = span)
}

vector_quantile_polarization <- function(pca) {
  ranks <- vector_rank_components(pca)
  percentiles <- sweep(
    sweep(ranks$ranked, 2L, ranks$minimum, "-"),
    2L,
    ranks$span,
    "/"
  )
  stats::setNames(rowMeans(abs(percentiles - 0.5)), rownames(pca))
}

vector_field <- function(
  emb,
  pca,
  grid.n = 30L,
  arrow.p = 0.9,
  arrow.ol = 1.5,
  backend = c("cpp", "r"),
  grid.cut = 1L,
  summit.quantile = 0.9
) {
  backend <- match.arg(backend)
  if (
    is.null(rownames(emb)) ||
      is.null(rownames(pca)) ||
      ncol(emb) != 2L ||
      anyDuplicated(rownames(emb)) ||
      anyDuplicated(rownames(pca)) ||
      any(!is.finite(emb))
  ) {
    log_message(
      "VECTOR requires two finite coordinate columns and unique cell IDs.",
      message_type = "error"
    )
  }
  ids <- intersect(rownames(emb), rownames(pca))
  emb <- as.matrix(emb[ids, , drop = FALSE])
  pca <- as.matrix(pca[ids, , drop = FALSE])
  colnames(emb) <- c("Dim1", "Dim2")
  value <- vector_quantile_polarization(pca)
  for (arg in list(grid.n, grid.cut)) {
    if (length(arg) != 1L || !is.finite(arg) || arg < 1L || arg != floor(arg)) {
      log_message(
        "VECTOR grid size and minimum occupancy must be positive integers.",
        message_type = "error"
      )
    }
  }
  if (
    length(arrow.p) != 1L ||
      !is.finite(arrow.p) ||
      arrow.p <= 0 ||
      arrow.p > 1 ||
      length(arrow.ol) != 1L ||
      !is.finite(arrow.ol) ||
      arrow.ol <= 0 ||
      length(summit.quantile) != 1L ||
      !is.finite(summit.quantile) ||
      summit.quantile < 0 ||
      summit.quantile > 1
  ) {
    log_message(
      "Invalid VECTOR arrow or summit settings.",
      message_type = "error"
    )
  }
  bounds <- apply(emb, 2L, range)
  delta <- (bounds[2L, ] - bounds[1L, ] - 1e-6) / grid.n
  if (any(!is.finite(delta) | delta <= 0)) {
    log_message(
      "VECTOR embedding axes must span more than 1e-6.",
      message_type = "error"
    )
  }

  edges <- lapply(seq_len(2L), function(j) {
    knots <- bounds[1L, j]
    while (knots[length(knots)] < bounds[2L, j]) {
      next_knot <- knots[length(knots)] + delta[j]
      if (next_knot <= knots[length(knots)]) {
        log_message(
          "VECTOR grid steps are smaller than coordinate precision.",
          message_type = "error"
        )
      }
      knots <- c(knots, next_knot)
    }
    knots
  })
  bins <- cbind(
    findInterval(emb[, 1L], edges[[1L]]),
    findInterval(emb[, 2L], edges[[2L]])
  )
  width <- length(edges[[2L]])
  kept <- which(bins[, 1L] < length(edges[[1L]]) & bins[, 2L] < width)
  key <- (bins[kept, 1L] - 1L) * width + bins[kept, 2L]
  occupied <- sort(unique(key))
  members <- split(kept, match(key, occupied))
  xy <- cbind(
    edges[[1L]][(occupied - 1L) %/% width + 1L],
    edges[[2L]][(occupied - 1L) %% width + 1L]
  )
  centers <- sweep(xy, 2L, delta / 2, "+")
  nodes <- paste0("P", seq_along(members))
  active <- which(lengths(members) >= grid.cut)
  links <- lapply(active, function(i) {
    d <- abs(sweep(centers[active, , drop = FALSE], 2L, centers[i, ], "-"))
    target <- active[d[, 1L] <= delta[1L] + 1e-5 & d[, 2L] <= delta[2L] + 1e-5]
    target <- target[target != i]
    cbind(pmin(nodes[i], nodes[target]), pmax(nodes[i], nodes[target]))
  })
  pairs <- unique(do.call(rbind, links))
  if (is.null(pairs) || !nrow(pairs)) {
    log_message("VECTOR has no connected grid edges.", message_type = "error")
  }
  graph <- igraph::graph_from_edgelist(pairs, directed = FALSE)
  extra <- setdiff(nodes, igraph::as_ids(igraph::V(graph)))
  if (length(extra)) {
    graph <- igraph::add_vertices(graph, length(extra), name = extra)
  }
  membership <- igraph::components(graph)
  main <- which.max(membership$csize)
  retained <- unname(which(membership$membership[nodes] == main))
  selected <- nodes[retained]
  hops <- igraph::distances(graph, v = selected, to = selected)
  qp <- vapply(members, function(cells) mean(value[cells]), numeric(1L))
  upper <- retained[
    qp[retained] >= stats::quantile(qp[retained], summit.quantile)
  ]
  high <- igraph::components(igraph::induced_subgraph(graph, nodes[upper]))
  clusters <- unname(lapply(
    split(names(high$membership), high$membership),
    function(group) match(group, nodes)
  ))
  association <- vapply(
    clusters,
    function(group) {
      stats::cor(
        rowMeans(hops[, nodes[group], drop = FALSE]),
        qp[retained],
        method = "spearman"
      )
    },
    numeric(1L)
  )
  arm <- 10^lengths(clusters) - association
  if (anyNA(arm)) {
    log_message(
      "VECTOR summit selection is undefined for these distances and scores.",
      message_type = "error"
    )
  }
  summit <- clusters[[which.max(arm)]]
  time <- apply(hops[, nodes[summit], drop = FALSE], 1L, min)
  direction <- max(time) - time
  if (diff(range(direction)) == 0) {
    log_message(
      "VECTOR arrows are undefined for constant graph distances.",
      message_type = "error"
    )
  }
  cell_grid <- stats::setNames(rep(NA_character_, length(ids)), ids)
  cell_time <- stats::setNames(rep(NA_real_, length(ids)), ids)
  cell_direction <- stats::setNames(numeric(length(ids)), ids)
  for (i in seq_along(members)) {
    cell_grid[members[[i]]] <- nodes[i]
  }
  for (i in seq_along(retained)) {
    cells <- members[[retained[i]]]
    cell_time[cells] <- time[i]
    cell_direction[cells] <- direction[i]
  }
  grid <- data.frame(
    grid = nodes,
    x = centers[, 1L],
    y = centers[, 2L],
    score = qp,
    n = lengths(members),
    component = unname(membership$membership[nodes]),
    retained = seq_along(nodes) %in% retained,
    pseudotime = unname(time[match(nodes, selected)])
  )
  list(
    score = value,
    pseudotime = cell_time,
    trajectory_score = cell_direction,
    embedding = emb,
    grid = grid,
    arrows = vector_weighted_arrows(
      centers[retained, , drop = FALSE],
      hops,
      direction,
      selected,
      p = arrow.p,
      ol = arrow.ol
    ),
    cell_grid = cell_grid,
    graph = graph,
    distances = hops,
    used = retained,
    summit = summit,
    summit_candidates = clusters,
    summit_correlations = association,
    grid_index = members,
    grid_steps = delta,
    pca = pca,
    fidelity = list(
      score = "official_quantile_polarization",
      upstream = "jumphone/Vector@c262ddbdeba9b7a94ff21ed6b80f0206078596f9",
      field = "official_README_autoCenter"
    ),
    status = "success"
  )
}

vector_weighted_arrows <- function(
  centers,
  distances,
  scores,
  ids,
  p = 0.9,
  ol = 1.5
) {
  unit <- min(stats::dist(centers)) * ol
  move <- lapply(seq_along(ids), function(i) {
    offset <- sweep(centers, 2L, centers[i, ], "-")
    rotate <- offset[, 1L] != offset[, 2L]
    norm <- sqrt(rowSums(offset[rotate, , drop = FALSE]^2))
    offset[rotate, ] <- offset[rotate, , drop = FALSE] / norm * unit
    d_rank <- rank(distances[i, ], ties.method = "average")
    mass <- (scores[i] - scores) * (1 / p)^(1 - d_rank)
    as.numeric(crossprod(offset, mass / sum(abs(mass))))
  })
  delta <- do.call(rbind, move)
  end <- centers + delta
  data.frame(
    grid = ids,
    x = centers[, 1L],
    y = centers[, 2L],
    dx = delta[, 1L],
    dy = delta[, 2L],
    xend = end[, 1L],
    yend = end[, 2L],
    length = sqrt(rowSums(delta^2))
  )
}

fwp_score <- function(mat, y = NULL, weights = NULL, npcs = 2L) {
  if (
    is.null(rownames(mat)) ||
      is.null(colnames(mat)) ||
      anyDuplicated(rownames(mat)) ||
      anyDuplicated(colnames(mat))
  ) {
    log_message(
      "FWP requires unique gene and sample names.",
      message_type = "error"
    )
  }
  mat <- as.matrix(mat)
  if (any(!is.finite(mat))) {
    log_message(
      "FWP requires finite normalized expression.",
      message_type = "error"
    )
  }
  if (is.null(weights)) {
    if (length(y) != ncol(mat) || anyNA(y) || length(unique(y)) != 2L) {
      log_message(
        "Provide a binary phenotype with both groups to train FWP weights.",
        message_type = "error"
      )
    }
    weights <- as.numeric(suppressWarnings(stats::cor(t(mat), y)))
    weights[is.na(weights)] <- 0
    distribution <- stats::density(weights)
    weights <- stats::setNames(
      weights - distribution$x[which.max(distribution$y)],
      rownames(mat)
    )
  } else if (!is.numeric(weights) || is.null(names(weights))) {
    log_message(
      "{.arg weights} must be a gene-named numeric vector.",
      message_type = "error"
    )
  }
  genes <- intersect(rownames(mat), names(weights))
  if (!identical(genes, rownames(mat))) {
    mat <- mat[genes, , drop = FALSE]
  }
  genes <- genes[disk_feature_variances(mat, unbiased = TRUE) > 0]
  if (!identical(genes, rownames(mat))) {
    mat <- mat[genes, , drop = FALSE]
  }
  weights <- weights[genes]
  if (any(!is.finite(weights))) {
    log_message(
      "FWP weights must be finite for the retained genes.",
      message_type = "error"
    )
  }
  if (
    length(npcs) != 1L ||
      !is.finite(npcs) ||
      npcs < 1L ||
      npcs != floor(npcs) ||
      npcs >= min(dim(mat)) ||
      length(unique(weights)) < 2L
  ) {
    log_message(
      "FWP needs nonconstant overlapping weights and at least one dimension more than {.arg npcs}.",
      message_type = "error"
    )
  }

  baseline <- as.numeric(stats::cor(mat, weights))
  if (any(!is.finite(baseline))) {
    log_message(
      "FWP baseline correlation is undefined for constant samples.",
      message_type = "error"
    )
  }
  check_r("irlba", verbose = FALSE)
  pca_fun <- get_namespace_fun("irlba", "prcomp_irlba")
  check_r("withr", verbose = FALSE)
  withr::local_preserve_seed()
  global_pcs <- pca_fun(
    t(mat * weights),
    n = npcs,
    center = TRUE,
    scale. = FALSE
  )$x
  global <- stats::lm.fit(cbind(1, global_pcs), baseline)$fitted.values

  centered_weights <- weights - mean(weights)
  weight_ss <- sum(centered_weights^2)
  strongest <- fwp_peak_change_cpp(
    mat,
    centered_weights,
    weight_ss,
    capabilities("long.double")
  )
  adjusted <- strongest * sign(weights)
  keep <- which(adjusted != 0)
  if (
    length(keep) < 2L ||
      length(unique(adjusted[keep])) < 2L ||
      any(!is.finite(adjusted[keep]))
  ) {
    log_message(
      "The FWP sample-specific weight adjustment is undefined.",
      message_type = "error"
    )
  }
  local <- as.numeric(stats::cor(mat[keep, , drop = FALSE], adjusted[keep]))
  if (any(!is.finite(local))) {
    log_message(
      "The FWP local correlation is undefined for constant samples.",
      message_type = "error"
    )
  }
  final <- stats::lm.fit(cbind(1, global, local), baseline)$fitted.values
  list(
    score = stats::setNames(final, colnames(mat)),
    weights = weights,
    original = stats::setNames(baseline, colnames(mat)),
    global = stats::setNames(global, colnames(mat)),
    local = stats::setNames(local, colnames(mat)),
    adjusted_weights = stats::setNames(adjusted[keep], genes[keep]),
    status = "success"
  )
}

binary_numeric <- function(x, positive = NULL) {
  if (is.logical(x)) {
    return(as.integer(x))
  }
  if (!is.null(positive)) {
    if (!positive %in% x) {
      log_message(
        "{.arg positive} must be present in {.arg phenotype.by}.",
        message_type = "error"
      )
    }
    return(as.integer(x == positive))
  }
  vals <- unique(x[!is.na(x)])
  if (length(vals) != 2L) {
    log_message(
      "{.arg phenotype.by} must contain exactly two non-missing classes.",
      message_type = "error"
    )
  }
  as.integer(x == vals[2])
}

resolve_reduction_name <- function(object, reduction) {
  reductions <- names(object@reductions)
  if (reduction %in% reductions) {
    return(reduction)
  }
  hit <- reductions[tolower(reductions) == tolower(reduction)]
  if (length(hit) > 0L) {
    return(hit[1])
  }
  hit <- grep(reduction, reductions, ignore.case = TRUE, value = TRUE)
  if (length(hit) > 0L) {
    return(hit[1])
  }
  NULL
}

tool_bundle_get_result <- function(object, tool, result.name = NULL) {
  if (!inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  bundle <- object@tools[[tool]]
  if (is.null(bundle)) {
    log_message("{.val {tool}} results are absent", message_type = "error")
  }
  if (is.null(result.name) && length(bundle$results) > 1L) {
    log_message(
      "Multiple {.val {tool}} results are stored; select {.arg result.name}",
      message_type = "error"
    )
  }
  result.name <- result.name %||% bundle$active_result
  result <- bundle$results[[result.name]]
  if (is.null(result)) {
    log_message(
      "Unknown {.val {tool}} result {.val {result.name}}",
      message_type = "error"
    )
  }
  list(bundle = bundle, result = result, result.name = result.name)
}

reorder_first_columns <- function(df, first_cols) {
  first_cols <- intersect(first_cols, colnames(df))
  df[, c(first_cols, setdiff(colnames(df), first_cols)), drop = FALSE]
}

matrix_values <- function(x) {
  if (methods::is(x, "sparseMatrix")) {
    methods::slot(x, "x")
  } else {
    as.numeric(x)
  }
}

read_runner_output_table <- function(path, sep, id.cols, first.id = FALSE) {
  out <- utils::read.table(
    path,
    header = TRUE,
    sep = sep,
    quote = '"',
    comment.char = "",
    fill = identical(sep, ","),
    check.names = FALSE,
    colClasses = "character",
    na.strings = NULL
  )
  if (first.id) {
    names(out) <- scan(
      path,
      what = character(),
      sep = sep,
      quote = '"',
      comment.char = "",
      nlines = 1L,
      quiet = TRUE,
      na.strings = NULL,
      strip.white = FALSE
    )
  }
  missing <- c("", "NA", "NaN", "nan")
  for (j in seq_along(out)) {
    value <- out[[j]]
    if ((first.id && j == 1L) || names(out)[j] %in% id.cols) {
      value[value == ""] <- NA_character_
    } else {
      value <- utils::type.convert(value, na.strings = missing, as.is = TRUE)
    }
    out[[j]] <- value
  }
  out
}

write_tsv <- function(x, path) {
  utils::write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
  invisible(path)
}

pkg_version_safe <- function(pkg) {
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) {
    NA_character_
  })
}

rename_first_column <- function(df, target, candidates) {
  hit <- intersect(candidates, colnames(df))
  hit <- setdiff(hit, target)
  if (length(hit) > 0L && !target %in% colnames(df)) {
    colnames(df)[match(hit[1L], colnames(df))] <- target
  }
  df
}

set_continuous_color_scale <- function(
  plot,
  limits,
  title,
  context = "proportion"
) {
  scale_index <- which(vapply(
    plot$scales$scales,
    function(scale) {
      any(
        scale$aesthetics %in%
          c("colour", "color")
      )
    },
    logical(1)
  ))
  if (length(scale_index) != 1L) {
    log_message(
      paste0("Unable to identify the continuous ", context, " color scale"),
      message_type = "error"
    )
  }
  plot$scales$scales[[scale_index]]$limits <- limits
  plot$scales$scales[[scale_index]]$name <- title
  plot$labels$colour <- title
  plot
}

parameters_summary_df <- function(parameters, version_pkgs = character(0)) {
  parameters$scop_version <- pkg_version_safe("scop")
  for (nm in names(version_pkgs)) {
    parameters[[nm]] <- pkg_version_safe(version_pkgs[[nm]])
  }
  data.frame(
    key = names(parameters),
    value = vapply(parameters, collapse_parameter_value, character(1)),
    stringsAsFactors = FALSE
  )
}

validate_result_bundle <- function(
  bundle,
  label = "CCC",
  empty_message = NULL
) {
  required <- c(
    "method",
    "results",
    "active_result",
    "long_table",
    "primary_table",
    "cells",
    "coordinates",
    "parameters",
    "summary",
    "provenance"
  )
  if (!is.list(bundle) || !all(required %in% names(bundle))) {
    log_message(
      paste0(label, " result bundle is incomplete"),
      message_type = "error"
    )
  }
  if (!is.data.frame(bundle$long_table) || nrow(bundle$long_table) == 0L) {
    log_message(
      empty_message %||% paste0(label, " result bundle is incomplete"),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

numeric_matrix_result <- function(
  x,
  row_label = "matrix",
  col_prefix = "score_",
  check_null = FALSE
) {
  if (isTRUE(check_null) && is.null(x)) {
    log_message(
      "{.arg {row_label}} is empty.",
      message_type = "error"
    )
  }
  mat <- as.matrix(x)
  dim_names <- dimnames(mat)
  if (
    !is.double(mat) ||
      is.object(mat) ||
      !all(names(attributes(mat)) %in% c("dim", "dimnames"))
  ) {
    mat <- suppressWarnings(matrix(
      as.numeric(mat),
      nrow = nrow(mat),
      ncol = ncol(mat),
      dimnames = dim_names
    ))
  }
  if (is.null(rownames(mat))) {
    log_message(
      "{.arg {row_label}} must have rownames for sample alignment.",
      message_type = "error"
    )
  }
  if (is.null(colnames(mat))) {
    colnames(mat) <- paste0(col_prefix, seq_len(ncol(mat)))
  }
  nonfinite <- !is.finite(mat)
  if (any(nonfinite)) {
    mat[nonfinite] <- NA_real_
  }
  mat
}

rng_seed_restorer <- function() {
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  seed <- if (seed_exists) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  function() {
    if (seed_exists) {
      assign(".Random.seed", seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
}

resolve_trajectory_reduction <- function(srt, reduction) {
  reduction <- if (is.null(reduction)) {
    DefaultReduction(srt)
  } else {
    DefaultReduction(srt, pattern = reduction)
  }
  if (!reduction %in% names(srt@reductions)) {
    log_message(
      "{.val {reduction}} is not in the srt reduction names",
      message_type = "error"
    )
  }
  reduction
}

fast_row_mins <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::rowMins(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 1L, min, na.rm = na.rm)
}

fast_row_maxs <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::rowMaxs(x, na.rm = na.rm, useNames = TRUE))
  }
  if (inherits(x, c("sparseMatrix", "DiskMatrix"))) {
    return(thisutils::row_maxs(x, na_rm = na.rm))
  }
  apply(x, 1L, max, na.rm = na.rm)
}

fast_row_sds <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::rowSds(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 1L, stats::sd, na.rm = na.rm)
}

fast_col_mins <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::colMins(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 2L, min, na.rm = na.rm)
}

fast_col_maxs <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::colMaxs(x, na.rm = na.rm, useNames = TRUE))
  }
  if (inherits(x, c("sparseMatrix", "DiskMatrix"))) {
    return(thisutils::col_maxs(x, na_rm = na.rm))
  }
  apply(x, 2L, max, na.rm = na.rm)
}

fast_col_sds <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::colSds(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 2L, stats::sd, na.rm = na.rm)
}

fast_col_medians <- function(x, na.rm = FALSE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::colMedians(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 2L, stats::median, na.rm = na.rm)
}

fast_row_vars_na <- function(x, na.rm = TRUE) {
  if (
    is.matrix(x) &&
      is.numeric(x) &&
      requireNamespace("matrixStats", quietly = TRUE)
  ) {
    return(matrixStats::rowVars(x, na.rm = na.rm, useNames = TRUE))
  }
  apply(x, 1L, stats::var, na.rm = na.rm)
}

iterable_chunk_to_csc <- function(mat, s, e) {
  sub <- mat[, s:e, drop = FALSE]
  if (inherits(sub, "DiskMatrix")) {
    sp <- methods::as(sub, "dgCMatrix")
    return(list(
      p = sp@p,
      i = sp@i,
      x = sp@x,
      ncol = ncol(sp),
      fast_path = TRUE
    ))
  }
  sp <- methods::as(sub, "dgCMatrix")
  list(p = sp@p, i = sp@i, x = sp@x, ncol = ncol(sp), fast_path = FALSE)
}

normalize_method_params <- function(
  method_params,
  methods,
  resolve = spatial_domain_resolve_method,
  defaults = list()
) {
  if (!is.list(method_params) || is.data.frame(method_params)) {
    log_message(
      "{.arg method_params} must be a named list",
      message_type = "error"
    )
  }
  out <- stats::setNames(rep(list(list()), length(methods)), methods)
  if (length(defaults)) {
    validate_method_arguments(defaults)
    keys <- unique(vapply(
      names(defaults),
      resolve,
      character(1),
      USE.NAMES = FALSE
    ))
    presets <- normalize_method_params(defaults, keys, resolve)
    keep <- intersect(names(presets), methods)
    out[keep] <- presets[keep]
  }
  if (length(method_params) == 0L) {
    return(out)
  }
  nms <- names(method_params)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
    log_message(
      "{.arg method_params} must be named by method",
      message_type = "error"
    )
  }
  resolved <- vapply(
    nms,
    function(nm) tryCatch(resolve(nm), error = function(e) NA_character_),
    character(1),
    USE.NAMES = FALSE
  )
  if (anyNA(resolved)) {
    log_message(
      "Unknown methods in {.arg method_params}: {.val {nms[is.na(resolved)]}}",
      message_type = "error"
    )
  }
  if (anyDuplicated(resolved)) {
    log_message(
      "{.arg method_params} contains duplicated method aliases",
      message_type = "error"
    )
  }
  outside <- setdiff(resolved, methods)
  if (length(outside) > 0L) {
    log_message(
      "{.arg method_params} includes methods not selected by {.arg methods}: {.val {outside}}",
      message_type = "error"
    )
  }
  for (i in seq_along(method_params)) {
    value <- method_params[[i]]
    if (
      !is.list(value) ||
        is.data.frame(value) ||
        (length(value) > 0L &&
          (is.null(names(value)) ||
            anyNA(names(value)) ||
            any(!nzchar(names(value))) ||
            anyDuplicated(names(value))))
    ) {
      log_message(
        "Parameters for {.val {nms[[i]]}} must be a uniquely named list",
        message_type = "error"
      )
    }
    if ("seed" %in% names(value)) {
      benchmark_assert_number(
        value[["seed"]],
        "seed",
        lower = 0,
        upper = .Machine$integer.max,
        integer = TRUE
      )
    }
    if (any(c("srt", "object", "srt_merge", "srt_list") %in% names(value))) {
      log_message(
        "{.arg method_params} cannot replace the benchmark input {.arg object}",
        message_type = "error"
      )
    }
    key <- resolved[[i]]
    base <- out[[key]]
    out[[key]] <- if (length(base)) {
      c(base[setdiff(names(base), names(value))], value)
    } else {
      value
    }
  }
  out
}

check_named_tail <- function(first, removed = NULL) {
  caller <- sys.parent()
  signature <- sys.function(caller)
  keys <- names(formals(signature))
  boundary <- match(first, keys)
  supplied <- match.call(
    definition = function(...) NULL,
    call = sys.call(caller),
    expand.dots = FALSE,
    envir = parent.frame(2L)
  )[["..."]]
  tags <- names(supplied) %||% rep.int("", length(supplied))
  if (!is.null(removed)) {
    check_removed_arguments(tags, removed)
  }
  if (length(supplied) < boundary || all(nzchar(tags))) {
    return(invisible(NULL))
  }
  markers <- stats::setNames(as.list(nzchar(tags)), tags)
  matched <- match.call(signature, as.call(c(list(quote(f)), markers)))
  positional <- keys[seq_len(boundary - 1L)]
  args <- as.list(matched)[-1L]
  if (
    FALSE %in% unlist(args[!names(args) %in% positional], use.names = FALSE)
  ) {
    stop(
      "Supply `",
      first,
      "` and all following arguments by name.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

check_removed_arguments <- function(
  supplied,
  replacements = c(srt = "object")
) {
  old <- intersect(names(replacements), supplied)
  if (length(old)) {
    stop(
      "Removed argument `",
      old[1L],
      "`. Use `",
      replacements[[old[1L]]],
      "`.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

validate_method_arguments <- function(args, fun = NULL) {
  if (
    length(args) &&
      (is.null(names(args)) ||
        anyNA(names(args)) ||
        any(!nzchar(names(args))) ||
        anyDuplicated(names(args)))
  ) {
    stop("Method arguments must be uniquely named.", call. = FALSE)
  }
  if (!is.null(fun) && !"..." %in% names(formals(fun))) {
    unknown <- setdiff(names(args), names(formals(fun)))
    if (length(unknown)) {
      stop(
        "Unsupported method arguments: ",
        paste(unknown, collapse = ", "),
        call. = FALSE
      )
    }
  }
  invisible(args)
}

result_parameters <- function(args, exclude = character()) {
  args <- args[setdiff(names(args), exclude)]
  private <- grepl(
    "(^|[._-])(password|passphrase|secret|token|api[._-]?key|credential|authorization|private[._-]?key)([._-]|$)",
    names(args),
    ignore.case = TRUE
  )
  args[private] <- rep(list("<redacted>"), sum(private))
  lapply(args, function(value) {
    if (
      is.null(value) ||
        (is.atomic(value) && is.null(dim(value)) && length(value) <= 100L)
    ) {
      return(value)
    }
    if (
      is.list(value) &&
        !is.object(value) &&
        length(value) <= 20L &&
        !is.null(names(value))
    ) {
      return(result_parameters(value))
    }
    list(
      class = class(value)[[1L]],
      dimensions = dim(value),
      length = length(value),
      fingerprint = if (is.atomic(value) || inherits(value, "Matrix")) {
        rlang::hash(value)
      }
    )
  })
}

result_column_hash <- function(object, columns) {
  data <- if (is.data.frame(object)) {
    object[, columns, drop = FALSE]
  } else {
    object@meta.data[, columns, drop = FALSE]
  }
  rlang::hash(data[order(rownames(data), method = "radix"), , drop = FALSE])
}

grouped_column_means <- function(x, group) {
  group <- as.character(group)
  if (length(group) != ncol(x) || anyNA(group) || any(!nzchar(trimws(group)))) {
    stop("Provide a non-empty group for each column.", call. = FALSE)
  }
  thisutils::mean_columns_by_group(x, group)
}
