#' @title Run PHATE
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunUMAP2
#' @inheritParams RunDM
#' @param n_components The number of PHATE components.
#' @param knn A number of nearest neighbors on which to build kernel.
#' @param decay The sets decay rate of kernel tails.
#' @param n_landmark A number of landmarks to use in fast PHATE.
#' @param t The power to which the diffusion operator is powered.
#' This sets the level of diffusion.
#' If `"auto"`, `t` is selected according to the knee point in the Von Neumann Entropy of the diffusion operator.
#' @param gamma The informational distance constant between `-1` and `1`.
#' `gamma=1` gives the PHATE log potential, `gamma=0` gives a square root potential.
#' @param n_pca A number of principal components to use for calculating neighborhoods.
#' For extremely large datasets, using `n_pca < 20` allows neighborhoods to be calculated in roughly `log(n_samples)` time.
#' @param knn_dist The distance metric for k-nearest neighbors.
#' Recommended values: `"euclidean"`, `"cosine"`, `"precomputed"`.
#' @param knn_max The maximum number of neighbors for which alpha decaying kernel is computed for each point.
#' For very large datasets, setting `knn_max` to a small multiple of `knn` can speed up computation significantly.
#' @param t_max The maximum `t` to test.
#' @param do_cluster Whether to perform clustering on the PHATE embeddings.
#' @param backend PHATE backend. `"python"` calls the upstream `phate` Python
#' package and `"cpp"` uses the C++ helper path.
#' The selected backend is stable; C++ arguments never trigger an implicit
#' Python workflow. When another Python environment is already initialized,
#' run the Python backend in a separate process without changing the active interpreter.
#' @param mds MDS algorithm passed to PHATE. The C++ backend uses its C++
#' classical MDS or R's metric MDS implementation.
#' @param mds_solver Metric MDS solver; recorded by the C++ backend and
#' passed through to Python when that backend is selected.
#' @param n_clusters A number of clusters to be identified.
#' @param max_clusters The maximum number of clusters to test.
#' @param reduction.name Reduction to be stored in the Seurat object.
#' @param reduction.key The prefix for the column names of the PHATE embeddings.
#' @param ... Arguments passed to other functions.
#' @rdname RunPHATE
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunPHATE(
#'   object = pancreas_sub,
#'   features = SeuratObject::VariableFeatures(pancreas_sub)
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   reduction = "phate"
#' )
#' }
RunPHATE <- function(object, ...) {
  UseMethod(generic = "RunPHATE", object = object)
}
#' @rdname RunPHATE
#' @method RunPHATE Seurat
#' @export
RunPHATE.Seurat <- function(
  object,
  reduction = "pca",
  dims = NULL,
  features = NULL,
  assay = NULL,
  layer = "data",
  n_components = 2,
  knn = 5,
  decay = 40,
  n_landmark = 2000,
  t = "auto",
  gamma = 1,
  n_pca = 100,
  knn_dist = "euclidean",
  knn_max = NULL,
  t_max = 100,
  do_cluster = FALSE,
  backend = c("python", "cpp"),
  mds = "metric",
  mds_solver = "sgd",
  n_clusters = "auto",
  max_clusters = 100,
  reduction.name = "phate",
  reduction.key = "PHATE_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  if (sum(c(is.null(dims), is.null(features))) == 2) {
    log_message(
      "Please specify only one of the following arguments: dims, features",
      message_type = "error"
    )
  }
  if (!is.null(features)) {
    assay <- assay %||% DefaultAssay(object = object)
    data_use <- disk_transpose(
      GetAssayData5(
        object = object,
        layer = layer,
        assay = assay
      ),
      sparse = FALSE,
      features = features
    )
    if (ncol(data_use) < n_components) {
      log_message(
        "Please provide as many or more features than n_components: ",
        length(features),
        " features provided, ",
        n_components,
        " PHATE components requested",
        message_type = "error"
      )
    }
  } else if (!is.null(dims)) {
    data_use <- Embeddings(object[[reduction]])[, dims]
    assay <- DefaultAssay(object = object[[reduction]])
    if (length(dims) < n_components) {
      log_message(
        "Please provide as many or more dims than n_components: ",
        length(dims),
        " dims provided, ",
        n_components,
        " PHATE components requested",
        message_type = "error"
      )
    }
  } else {
    log_message(
      "Please specify one of dims or features",
      message_type = "error"
    )
  }
  backend <- match.arg(backend)
  if (identical(backend, "cpp") && missing(mds)) {
    mds <- "classic"
  }
  object[[reduction.name]] <- RunPHATE(
    object = data_use,
    assay = assay,
    n_components = n_components,
    knn = knn,
    decay = decay,
    n_landmark = n_landmark,
    t = t,
    gamma = gamma,
    n_pca = n_pca,
    knn_dist = knn_dist,
    knn_max = knn_max,
    t_max = t_max,
    do_cluster = do_cluster,
    backend = backend,
    mds = mds,
    mds_solver = mds_solver,
    n_clusters = n_clusters,
    max_clusters = max_clusters,
    reduction.key = reduction.key,
    verbose = verbose,
    seed.use = seed.use,
    ...
  )
  object <- Seurat::LogSeuratCommand(object = object)
  return(object)
}

#' @rdname RunPHATE
#' @method RunPHATE default
#' @export
RunPHATE.default <- function(
  object,
  assay = NULL,
  n_components = 2,
  knn = 5,
  decay = 40,
  n_landmark = 2000,
  t = "auto",
  gamma = 1,
  n_pca = 100,
  knn_dist = "euclidean",
  knn_max = NULL,
  t_max = 100,
  do_cluster = FALSE,
  backend = c("python", "cpp"),
  mds = "metric",
  mds_solver = "sgd",
  n_clusters = "auto",
  max_clusters = 100,
  reduction.key = "PHATE_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  set.seed(seed = seed.use)
  backend <- match.arg(backend)
  if (identical(backend, "cpp") && missing(mds)) {
    mds <- "classic"
  }
  if (identical(backend, "cpp")) {
    return(run_phate_cpp_reduction(
      object = object,
      assay = assay,
      n_components = n_components,
      knn = knn,
      decay = decay,
      n_landmark = n_landmark,
      t = t,
      gamma = gamma,
      n_pca = n_pca,
      knn_dist = knn_dist,
      knn_max = knn_max,
      t_max = t_max,
      do_cluster = do_cluster,
      mds = mds,
      mds_solver = mds_solver,
      n_clusters = n_clusters,
      max_clusters = max_clusters,
      reduction.key = reduction.key,
      native_options = list(...)
    ))
  }

  active_python <- active_python_runtime()
  if (!is.null(active_python)) {
    conda <- resolve_conda()
    target_python <- tryCatch(
      conda_python(envname = env_module_environment("phate"), conda = conda),
      error = function(e) NULL
    )
    if (!same_python_runtime(active_python, target_python)) {
      check_r("callr", verbose = FALSE)
      args <- lapply(as.list(match.call())[-1L], eval, envir = parent.frame())
      result <- get_namespace_fun("callr", "r")(
        function(args, conda) {
          old_conda <- Sys.getenv("RETICULATE_CONDA", unset = NA_character_)
          on.exit(
            {
              if (is.na(old_conda)) {
                Sys.unsetenv("RETICULATE_CONDA")
              } else {
                Sys.setenv(RETICULATE_CONDA = old_conda)
              }
            },
            add = TRUE,
            after = FALSE
          )
          Sys.setenv(RETICULATE_CONDA = conda)
          warnings <- list()
          value <- withCallingHandlers(
            do.call(scop::RunPHATE, args),
            warning = function(w) {
              warnings[[length(warnings) + 1L]] <<- w
              invokeRestart("muffleWarning")
            }
          )
          list(value = value, warnings = warnings)
        },
        args = list(args = args, conda = conda),
        show = TRUE,
        user_profile = FALSE
      )
      for (w in result$warnings) {
        warning(w)
      }
      return(result$value)
    }
  }

  PrepareEnv(modules = "phate", verbose = verbose)
  check_python("phate", verbose = verbose)
  phate <- reticulate::import("phate")

  if (is.numeric(knn_max) && length(knn_max) > 0) {
    knn_max <- as.integer(knn_max)
  } else {
    knn_max <- NULL
  }
  n_pca_arg <- if (is.null(n_pca)) NULL else as.integer(n_pca)
  operator <- do.call(
    phate$PHATE,
    c(
      list(
        n_components = as.integer(n_components),
        knn = as.integer(knn),
        decay = as.integer(decay),
        n_landmark = as.integer(n_landmark),
        t = if (identical(t, "auto")) "auto" else as.integer(t),
        gamma = as.numeric(gamma),
        n_pca = n_pca_arg,
        knn_dist = as.character(knn_dist),
        knn_max = knn_max,
        mds = as.character(mds),
        mds_solver = as.character(mds_solver),
        random_state = as.integer(seed.use),
        verbose = as.integer(verbose)
      ),
      list(...)
    )
  )
  embedding <- operator$fit_transform(object, t_max = as.integer(t_max))
  colnames(embedding) <- paste0(reduction.key, seq_len(ncol(embedding)))
  rownames(embedding) <- rownames(object)

  reduction <- Seurat::CreateDimReducObject(
    embeddings = embedding,
    key = reduction.key,
    assay = assay,
    global = TRUE
  )
  if (isTRUE(do_cluster)) {
    if (is.numeric(n_clusters)) {
      n_clusters <- as.integer(n_clusters)
    }
    if (is.numeric(max_clusters)) {
      max_clusters <- as.integer(max_clusters)
    }
    clusters <- phate$cluster$kmeans(
      operator,
      n_clusters = n_clusters,
      max_clusters = max_clusters,
      random_state = as.integer(seed.use)
    )
    clusters <- clusters + 1
    clusters <- factor(clusters, levels = sort(unique(clusters)))
    names(clusters) <- rownames(embedding)
    SeuratObject::Misc(reduction, slot = "clusters") <- clusters
  }
  return(reduction)
}

run_phate_cpp_reduction <- function(
  object,
  assay = NULL,
  n_components = 2,
  knn = 5,
  decay = 40,
  n_landmark = 2000,
  t = "auto",
  gamma = 1,
  n_pca = 100,
  knn_dist = "euclidean",
  knn_max = NULL,
  t_max = 100,
  do_cluster = FALSE,
  mds = "classic",
  mds_solver = "sgd",
  n_clusters = "auto",
  max_clusters = 100,
  native_options = list(),
  reduction.key = "PHATE_"
) {
  data_use <- as.matrix(object)
  if (!is.numeric(data_use)) {
    storage.mode(data_use) <- "double"
  }
  if (is.null(rownames(data_use))) {
    rownames(data_use) <- paste0("cell_", seq_len(nrow(data_use)))
  }
  cell_names <- rownames(data_use)
  n_pca_used <- NULL
  if (identical(tolower(knn_dist), "precomputed")) {
    if (nrow(data_use) != ncol(data_use)) {
      log_message(
        "Precomputed PHATE distances must be square",
        message_type = "error"
      )
    }
    n_pca <- NULL
  }
  if (!is.null(n_pca)) {
    n_pca <- max(
      1L,
      min(as.integer(n_pca), ncol(data_use), nrow(data_use) - 1L)
    )
    if (n_pca < ncol(data_use) && nrow(data_use) > 1L) {
      check_r("irlba", verbose = FALSE)
      data_use <- irlba::prcomp_irlba(
        data_use,
        n = n_pca,
        center = TRUE,
        scale. = FALSE
      )$x
      rownames(data_use) <- cell_names
      n_pca_used <- n_pca
      invisible(gc(full = TRUE))
    }
  }
  n_cells <- nrow(data_use)
  if (n_cells < 1) {
    log_message(
      "PHATE input must contain at least one cell",
      message_type = "error"
    )
  }
  n_components <- as.integer(n_components)
  knn <- min(as.integer(knn), max(1L, n_cells - 1L))
  knn_search <- if (is.null(knn_max)) {
    knn
  } else {
    min(max(knn, as.integer(knn_max)), max(1L, n_cells - 1L))
  }
  t_max <- as.integer(t_max)
  minimum_landmarks <- if (n_cells > 1L) 2L else 1L
  n_landmark <- max(
    minimum_landmarks,
    min(as.integer(n_landmark), n_cells)
  )
  if (!identical(tolower(knn_dist), "euclidean")) {
    n_landmark <- n_cells
  }

  if (n_cells > n_landmark) {
    landmark_index <- sort(sample.int(n_cells, n_landmark, replace = FALSE))
    landmark_reduction <- run_phate_cpp_reduction(
      object = data_use[landmark_index, , drop = FALSE],
      assay = assay,
      n_components = n_components,
      knn = min(knn, n_landmark - 1L),
      decay = decay,
      n_landmark = n_landmark,
      t = t,
      gamma = gamma,
      n_pca = NULL,
      knn_dist = knn_dist,
      knn_max = knn_max,
      t_max = t_max,
      do_cluster = FALSE,
      mds = mds,
      mds_solver = mds_solver,
      native_options = native_options,
      reduction.key = reduction.key
    )
    landmark_embedding <- SeuratObject::Embeddings(landmark_reduction)
    projection_k <- max(1L, min(knn_search, n_landmark))
    check_r("BiocNeighbors", verbose = FALSE)
    projection <- BiocNeighbors::queryKNN(
      X = data_use[landmark_index, , drop = FALSE],
      query = data_use,
      k = projection_k,
      BNPARAM = BiocNeighbors::HnswParam(
        ef.search = max(50L, 3L * projection_k),
        distance = "Euclidean"
      ),
      num.threads = 1L
    )
    bandwidth_column <- min(knn, ncol(projection$distance))
    bandwidth <- pmax(
      projection$distance[, bandwidth_column],
      .Machine$double.eps
    )
    weights <- exp(-(projection$distance / bandwidth)^as.numeric(decay))
    weights[!is.finite(weights)] <- 0
    weight_totals <- rowSums(weights)
    zero_weight <- weight_totals <= 0
    if (any(zero_weight)) {
      weights[zero_weight, ] <- 0
      weights[cbind(which(zero_weight), 1L)] <- 1
      weight_totals[zero_weight] <- 1
    }
    weights <- weights / weight_totals
    embedding <- matrix(0, n_cells, n_components)
    for (neighbor in seq_len(ncol(projection$index))) {
      embedding <- embedding +
        landmark_embedding[projection$index[, neighbor], , drop = FALSE] *
          weights[, neighbor]
    }
    embedding[landmark_index, ] <- landmark_embedding
    colnames(embedding) <- paste0(reduction.key, seq_len(ncol(embedding)))
    rownames(embedding) <- cell_names
    reduction <- Seurat::CreateDimReducObject(
      embeddings = embedding,
      key = reduction.key,
      assay = assay,
      global = TRUE,
      misc = list(
        backend = "cpp",
        t = SeuratObject::Misc(landmark_reduction, slot = "t"),
        landmark = TRUE,
        n_landmarks = n_landmark,
        landmark_cells = cell_names[landmark_index],
        projection_k = projection_k,
        n_pca = n_pca_used
      )
    )
    if (isTRUE(do_cluster)) {
      cluster_count <- if (is.numeric(n_clusters)) {
        as.integer(n_clusters)
      } else {
        min(as.integer(max_clusters), max(2L, round(sqrt(n_cells / 2))))
      }
      clusters <- factor(
        stats::kmeans(
          embedding,
          centers = min(max(1L, cluster_count), n_cells)
        )$cluster
      )
      names(clusters) <- rownames(embedding)
      SeuratObject::Misc(reduction, slot = "clusters") <- clusters
    }
    return(reduction)
  }

  affinity <- if (identical(tolower(knn_dist), "euclidean")) {
    phate_graphtools_affinity_data_cpp(
      data = data_use,
      knn = knn,
      decay = as.numeric(decay),
      thresh = native_options$thresh %||% 1e-4,
      knn_max = if (is.null(knn_max)) -1L else as.integer(knn_max)
    )
  } else {
    phate_calc_affinity(data_use, knn_search, decay, knn_dist)
  }
  diffusion_t <- if (identical(t, "auto")) {
    phate_find_optimal_t_cpp(
      rows = affinity$affinity_rows,
      cols = affinity$affinity_cols,
      vals = affinity$affinity_vals,
      n_cells = affinity$n_cells,
      t_max = t_max
    )
  } else {
    as.integer(t)
  }
  log_transition <- phate_diffusion_operator_cpp(
    rows = affinity$affinity_rows,
    cols = affinity$affinity_cols,
    vals = affinity$affinity_vals,
    n_cells = affinity$n_cells,
    t_max = diffusion_t
  )
  if (!identical(as.numeric(gamma), 1)) {
    log_transition <- exp(log_transition * ((1 - as.numeric(gamma)) / 2))
  }
  distance <- phate_potential_distance_cpp(
    log_transition = log_transition,
    n_landmarks = as.integer(n_landmark)
  )
  embedding <- if (identical(mds, "classic")) {
    phate_metric_mds_cpp(D = distance, n_components = n_components)
  } else {
    check_r("MASS", verbose = FALSE)
    MASS::isoMDS(
      stats::as.dist(distance),
      k = n_components,
      trace = FALSE
    )$points
  }
  colnames(embedding) <- paste0(reduction.key, seq_len(ncol(embedding)))
  rownames(embedding) <- rownames(data_use)

  reduction <- Seurat::CreateDimReducObject(
    embeddings = embedding,
    key = reduction.key,
    assay = assay,
    global = TRUE,
    misc = list(
      backend = "cpp",
      t = diffusion_t,
      landmark = FALSE,
      n_landmarks = n_cells,
      n_pca = n_pca_used,
      gamma = gamma,
      knn_dist = knn_dist,
      mds = mds,
      mds_solver = mds_solver,
      native_options = native_options
    )
  )
  if (isTRUE(do_cluster)) {
    cluster_count <- if (is.numeric(n_clusters)) {
      as.integer(n_clusters)
    } else {
      min(as.integer(max_clusters), max(2L, round(sqrt(n_cells / 2))))
    }
    cluster_count <- min(max(1L, cluster_count), n_cells)
    clusters <- factor(
      stats::kmeans(embedding, centers = cluster_count)$cluster
    )
    names(clusters) <- rownames(embedding)
    SeuratObject::Misc(reduction, slot = "clusters") <- clusters
  }
  reduction
}

phate_calc_affinity <- function(data, k, decay, metric) {
  metric <- tolower(metric)
  distance <- if (metric == "precomputed") {
    data
  } else if (metric %in% c("manhattan", "maximum", "canberra")) {
    as.matrix(stats::dist(data, method = metric))
  } else if (metric %in% c("cosine", "correlation")) {
    centered <- if (metric == "correlation") {
      sweep(data, 1L, rowMeans(data), "-")
    } else {
      data
    }
    norm <- sqrt(rowSums(centered^2))
    1 - tcrossprod(centered) / pmax(outer(norm, norm), .Machine$double.eps)
  } else {
    log_message(
      "Unsupported native PHATE distance {.val {metric}}",
      message_type = "error"
    )
  }
  diag(distance) <- Inf
  idx <- t(vapply(
    seq_len(nrow(distance)),
    function(i) as.integer(order(distance[i, ])[seq_len(k)]),
    integer(k)
  ))
  d <- matrix(
    distance[cbind(rep(seq_len(nrow(data)), each = k), as.vector(t(idx)))],
    nrow = nrow(data),
    byrow = TRUE
  )
  bandwidth <- pmax(d[, min(k, ncol(d))], .Machine$double.eps)
  weight <- exp(-(d / bandwidth)^as.numeric(decay))
  list(
    affinity_rows = as.integer(rep(seq_len(nrow(data)) - 1L, each = k)),
    affinity_cols = as.integer(as.vector(t(idx)) - 1L),
    affinity_vals = as.numeric(t(weight)),
    n_cells = as.integer(nrow(data))
  )
}
