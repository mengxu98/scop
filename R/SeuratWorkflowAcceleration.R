#' Seurat clustering with transparent backend delegation
#'
#' Seurat already performs Louvain and SLM clustering in compiled code and
#' delegates Leiden clustering to its selected compiled backend. scop therefore
#' preserves the complete Seurat contract for this step.
#'
#' @param object A Seurat object or graph accepted by Seurat.
#' @param graph.name,cluster.name Input graph and output metadata column names.
#' @param modularity.fxn,initial.membership,node.sizes Modularity function, initial labels and node weights for clustering.
#' @param resolution,algorithm Clustering resolution and optimization algorithm.
#' @param n.start,n.iter,random.seed Number of starts, iterations per start and random seed.
#' @param group.singletons Merge singleton clusters into neighboring clusters.
#' @param temp.file.location,edge.file.name Directory and file name for intermediate edge data.
#' @param verbose Show progress messages.
#' @param ... Arguments passed to other functions.
#' @return The value returned by [Seurat::FindClusters()].
#' @export
FindClusters <- function(
  object,
  graph.name = NULL,
  cluster.name = NULL,
  modularity.fxn = 1,
  initial.membership = NULL,
  node.sizes = NULL,
  resolution = 0.8,
  algorithm = 1,
  n.start = 10,
  n.iter = 10,
  random.seed = 0,
  group.singletons = TRUE,
  temp.file.location = NULL,
  edge.file.name = NULL,
  verbose = TRUE,
  ...
) {
  dots <- list(...)
  alg_is_louvain <- identical(algorithm, 1) ||
    identical(algorithm, 1L) ||
    (is.character(algorithm) &&
      length(algorithm) == 1L &&
      identical(tolower(algorithm), "louvain"))
  can_native <- length(dots) == 0L &&
    alg_is_louvain &&
    identical(as.numeric(modularity.fxn), 1) &&
    is.null(initial.membership) &&
    is.null(node.sizes) &&
    is.null(temp.file.location) &&
    is.null(edge.file.name) &&
    is.numeric(resolution) &&
    length(resolution) >= 1L &&
    all(is.finite(resolution) & resolution > 0) &&
    is.numeric(n.start) &&
    length(n.start) == 1L &&
    n.start >= 1 &&
    is.numeric(n.iter) &&
    length(n.iter) == 1L &&
    n.iter >= 1

  if (can_native && inherits(object, "Seurat")) {
    gname <- graph.name %||% paste0(SeuratObject::DefaultAssay(object), "_snn")
    if (length(gname) == 1L && gname %in% names(object@graphs)) {
      snn <- object@graphs[[gname]]
      if (
        inherits(snn, "dgCMatrix") &&
          nrow(snn) == ncol(snn) &&
          nrow(snn) == ncol(object)
      ) {
        cell_names <- colnames(snn)
        res_df <- data.frame(row.names = cell_names)
        last_fac <- NULL
        for (r in resolution) {
          fit <- louvain_csr_cpp(
            snn = snn,
            resolution = as.numeric(r),
            n_start = as.integer(n.start),
            n_iter = as.integer(n.iter),
            random_seed = as.integer(random.seed),
            group_singletons = isTRUE(group.singletons)
          )
          fac <- factor(fit[["clusters"]])
          col_nm <- if (!is.null(cluster.name) && length(resolution) == 1L) {
            cluster.name
          } else {
            paste0(gname, "_res.", r)
          }
          res_df[[col_nm]] <- fac
          last_fac <- fac
        }
        res_df[["seurat_clusters"]] <- last_fac
        object <- Seurat::AddMetaData(object = object, metadata = res_df)
        SeuratObject::Idents(object = object) <- "seurat_clusters"
        command <- SeuratObject::LogSeuratCommand(
          object = object,
          return.command = TRUE
        )
        command@assay.used <- SeuratObject::DefaultAssay(snn) %||%
          SeuratObject::DefaultAssay(object)
        object[[command@name]] <- command
        return(object)
      }
    }
  } else if (
    can_native && inherits(object, "dgCMatrix") && nrow(object) == ncol(object)
  ) {
    res_df <- data.frame(row.names = colnames(object))
    for (r in resolution) {
      fit <- louvain_csr_cpp(
        snn = object,
        resolution = as.numeric(r),
        n_start = as.integer(n.start),
        n_iter = as.integer(n.iter),
        random_seed = as.integer(random.seed),
        group_singletons = isTRUE(group.singletons)
      )
      res_df[[paste0("res.", r)]] <- factor(fit[["clusters"]])
    }
    return(res_df)
  }

  args <- list(
    object = object,
    modularity.fxn = modularity.fxn,
    initial.membership = initial.membership,
    node.sizes = node.sizes,
    resolution = resolution,
    algorithm = algorithm,
    n.start = n.start,
    n.iter = n.iter,
    random.seed = random.seed,
    group.singletons = group.singletons,
    temp.file.location = temp.file.location,
    edge.file.name = edge.file.name,
    verbose = verbose
  )
  if (inherits(object, "Seurat")) {
    args$graph.name <- graph.name
    args$cluster.name <- cluster.name
  }
  invoke_fun("FindClusters", c(args, dots), .env = asNamespace("Seurat"))
}

#' Seurat weighted-nearest-neighbor construction
#'
#' This wrapper preserves all Seurat multimodal-neighbor branches. The Seurat
#' implementation already uses optimized nearest-neighbor and SNN kernels, so
#' scop delegates rather than changing graph semantics.
#'
#' @param object A Seurat object.
#' @param ... Arguments passed to other functions.
#' @return A Seurat object returned by [Seurat::FindMultiModalNeighbors()].
#' @export
FindMultiModalNeighbors <- function(object, ...) {
  Seurat::FindMultiModalNeighbors(object = object, ...)
}

module_score_context <- function(object, assay, slot) {
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  if (!assay %in% names(object)) {
    return(NULL)
  }
  assay_object <- object[[assay]]
  if (inherits(assay_object, "Assay") && !inherits(assay_object, "StdAssay")) {
    if (!slot %in% methods::slotNames(assay_object)) {
      return(NULL)
    }
    data_use <- list(methods::slot(assay_object, slot))
  } else {
    layers <- SeuratObject::Layers(assay_object, search = slot)
    if (length(layers) == 0L) {
      return(NULL)
    }
    data_use <- lapply(layers, function(layer) {
      assay5_layer_dgc_fast(assay_object, layer)
    })
  }
  if (
    !all(vapply(
      data_use,
      inherits,
      logical(1),
      what = c("dgCMatrix", "DiskMatrix")
    ))
  ) {
    return(NULL)
  }
  data_use <- lapply(data_use, function(data) {
    if (is.null(rownames(data))) {
      rownames(data) <- rownames(assay_object)
    }
    data
  })
  list(assay = assay, data = data_use)
}

module_score_supported <- function(
  context,
  features,
  pool,
  nbin,
  ctrl,
  k,
  search,
  dots
) {
  !is.null(context) &&
    is.list(features) &&
    length(features) > 0L &&
    all(vapply(features, is.character, logical(1))) &&
    all(vapply(features, length, integer(1)) > 0L) &&
    all(vapply(
      context$data,
      function(data) {
        rn <- rownames(data)
        all(unique(unlist(features, use.names = FALSE)) %in% rn)
      },
      logical(1)
    )) &&
    (is.null(pool) ||
      (is.character(pool) &&
        all(vapply(
          context$data,
          function(data) all(pool %in% rownames(data)),
          logical(1)
        )))) &&
    is.numeric(nbin) &&
    length(nbin) == 1L &&
    is.finite(nbin) &&
    nbin >= 1 &&
    nbin == as.integer(nbin) &&
    is.numeric(ctrl) &&
    length(ctrl) == 1L &&
    is.finite(ctrl) &&
    ctrl >= 1 &&
    identical(k, FALSE)
}

module_score_compute <- function(
  object,
  context,
  features,
  pool,
  nbin,
  ctrl,
  name,
  seed = 1,
  cores = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed = seed)
  }
  features <- lapply(features, unique)
  score_parts <- lapply(context$data, function(data) {
    pool_use <- pool %||% rownames(data)
    data_avg <- disk_row_means(data)
    if (!is.null(pool) && !identical(pool_use, rownames(data))) {
      data_avg <- data_avg[pool_use]
    }
    data_avg <- data_avg[order(data_avg)]
    data_cut <- ggplot2::cut_number(
      data_avg + stats::rnorm(length(data_avg)) / 1e30,
      n = nbin,
      labels = FALSE,
      right = FALSE
    )
    names(data_cut) <- names(data_avg)

    sample_controls <- module_score_seurat_control_sampler(data_cut)
    control_sets <- lapply(features, sample_controls, ctrl = ctrl)
    rn <- rownames(data)
    rn_idx <- stats::setNames(seq_along(rn), rn)
    feat_flat <- unlist(features, use.names = FALSE)
    feat_lens <- lengths(features)
    feat_mapped <- unname(rn_idx[feat_flat])
    feat_ends <- cumsum(feat_lens)
    feat_starts <- feat_ends - feat_lens + 1L
    feat_idx_list <- Map(
      function(a, b) feat_mapped[a:b],
      feat_starts,
      feat_ends
    )

    ctrl_flat <- unlist(control_sets, use.names = FALSE)
    ctrl_lens <- lengths(control_sets)
    ctrl_mapped <- unname(rn_idx[ctrl_flat])
    ctrl_ends <- cumsum(ctrl_lens)
    ctrl_starts <- ctrl_ends - ctrl_lens + 1L
    ctrl_idx_list <- Map(
      function(a, b) ctrl_mapped[a:b],
      ctrl_starts,
      ctrl_ends
    )

    scores <- if (is_disk_matrix(data)) {
      disk_module_scores(data, feat_idx_list, ctrl_idx_list, cores)
    } else {
      module_score_sparse(
        expr = data,
        feature_sets = feat_idx_list,
        control_sets = ctrl_idx_list,
        n_threads = normalize_thread_count(cores)
      )
    }
    rownames(scores) <- colnames(data)
    scores
  })
  scores <- do.call(rbind, score_parts)
  colnames(scores) <- paste0(name, seq_along(features))
  object[[colnames(scores)]] <- as.data.frame(scores)
  SeuratObject::CheckGC()
  object
}

#' Add expression-program scores with a sparse native fast path
#'
#' The default Seurat contract is retained. For sparse assay layers, complete
#' feature lists, and `k = FALSE`, scop reproduces Seurat's binning and control
#' sampling and fuses all score calculations in one sparse compiled pass.
#' `search` and extra arguments are inert once every requested feature is
#' present. Other branches delegate to Seurat unchanged.
#'
#' @param object A Seurat object.
#' @param features A list of feature vectors.
#' @param pool,nbin,ctrl,k,assay,name,seed,search,slot Seurat-compatible
#'   module-score parameters.
#' @param ... Arguments passed to other functions.
#' @return The input Seurat object with module-score metadata columns.
#' @export
AddModuleScore <- function(
  object,
  features,
  pool = NULL,
  nbin = 24,
  ctrl = 100,
  k = FALSE,
  assay = NULL,
  name = "Cluster",
  seed = 1,
  search = FALSE,
  slot = "data",
  ...
) {
  dots <- list(...)
  n_threads <- dots$cores
  dots$cores <- NULL
  fallback <- function() {
    do.call(
      Seurat::AddModuleScore,
      c(
        list(
          object = object,
          features = features,
          pool = pool,
          nbin = nbin,
          ctrl = ctrl,
          k = k,
          assay = assay,
          name = name,
          seed = seed,
          search = search,
          slot = slot
        ),
        dots
      )
    )
  }
  if (!inherits(object, "Seurat")) {
    return(fallback())
  }
  context <- module_score_context(object, assay, slot)
  if (
    !module_score_supported(
      context = context,
      features = features,
      pool = pool,
      nbin = nbin,
      ctrl = ctrl,
      k = k,
      search = search,
      dots = dots
    )
  ) {
    return(fallback())
  }
  module_score_compute(
    object = object,
    context = context,
    features = features,
    pool = pool,
    nbin = as.integer(nbin),
    ctrl = as.integer(ctrl),
    name = name,
    seed = seed,
    cores = n_threads
  )
}

#' Cell-cycle scoring with native sparse module scoring
#'
#' This follows Seurat's cell-cycle classification contract while routing the
#' two module scores through [AddModuleScore()] when its native sparse contract
#' is met. Unsupported scoring branches transparently use Seurat.
#'
#' @param object A Seurat object.
#' @param s.features,g2m.features Feature vectors for S and G2M phases.
#' @param ctrl Number of control features; defaults to the smaller feature set.
#' @param set.ident Whether to set cell identities to the inferred phase.
#' @param ... Arguments passed to other functions.
#' @return A Seurat object containing `S.Score`, `G2M.Score`, and `Phase`.
#' @export
CellCycleScoring <- function(
  object,
  s.features,
  g2m.features,
  ctrl = NULL,
  set.ident = FALSE,
  ...
) {
  if (is.null(ctrl)) {
    ctrl <- min(length(s.features), length(g2m.features))
  }
  if (any(grepl("Cell.Cycle", colnames(object[[]]), fixed = TRUE))) {
    return(Seurat::CellCycleScoring(
      object = object,
      s.features = s.features,
      g2m.features = g2m.features,
      ctrl = ctrl,
      set.ident = set.ident,
      ...
    ))
  }
  object <- AddModuleScore(
    object = object,
    features = list(S.Score = s.features, G2M.Score = g2m.features),
    name = "Cell.Cycle",
    ctrl = ctrl,
    ...
  )
  scores <- object[[c("Cell.Cycle1", "Cell.Cycle2")]]
  phase <- ifelse(
    scores[[1L]] < 0 & scores[[2L]] < 0,
    "G1",
    ifelse(
      scores[[1L]] == scores[[2L]],
      "Undecided",
      ifelse(scores[[1L]] > scores[[2L]], "S", "G2M")
    )
  )
  metadata <- data.frame(
    S.Score = scores[[1L]],
    G2M.Score = scores[[2L]],
    Phase = phase,
    row.names = rownames(scores)
  )
  object[[colnames(metadata)]] <- metadata
  if (set.ident) {
    object[["old.ident"]] <- SeuratObject::Idents(object)
    SeuratObject::Idents(object) <- "Phase"
  }
  object
}

#' Select integration features with exact vectorized ranking
#'
#' Uses a vectorized rank calculation when every object already has unique
#' variable features in its default assay. Other branches delegate to Seurat.
#'
#' @param object.list List of Seurat objects.
#' @param nfeatures Number of integration features to return.
#' @param assay Assay names, one per object.
#' @param verbose Show Seurat progress messages on delegated paths.
#' @param fvf.nfeatures Features requested if Seurat must calculate them.
#' @param ... Arguments passed to other functions.
#' @return A character vector of integration features.
#' @export
SelectIntegrationFeatures <- function(
  object.list,
  nfeatures = 2000,
  assay = NULL,
  verbose = TRUE,
  fvf.nfeatures = 2000,
  ...
) {
  fallback <- function() {
    get("SelectIntegrationFeatures", asNamespace("Seurat"))(
      object.list = object.list,
      nfeatures = nfeatures,
      assay = assay,
      verbose = verbose,
      fvf.nfeatures = fvf.nfeatures,
      ...
    )
  }
  if (
    !length(object.list) ||
      !is.numeric(nfeatures) ||
      length(nfeatures) != 1L ||
      !is.finite(nfeatures) ||
      nfeatures < 1 ||
      nfeatures != as.integer(nfeatures) ||
      !isTRUE(check_r("matrixStats", install = FALSE, verbose = FALSE)[[
        "matrixStats"
      ]])
  ) {
    return(fallback())
  }

  defaults <- tryCatch(
    vapply(object.list, SeuratObject::DefaultAssay, character(1)),
    error = function(e) NULL
  )
  if (is.null(defaults)) {
    return(fallback())
  }
  if (is.null(assay)) {
    assay <- defaults
  } else if (
    !is.character(assay) ||
      length(assay) != length(object.list) ||
      anyNA(assay) ||
      !identical(as.character(assay), as.character(defaults))
  ) {
    return(fallback())
  }

  vf.list <- tryCatch(
    lapply(seq_along(object.list), function(i) {
      SeuratObject::VariableFeatures(object.list[[i]], assay = assay[[i]])
    }),
    error = function(e) NULL
  )
  if (
    is.null(vf.list) ||
      any(lengths(vf.list) == 0L) ||
      any(vapply(vf.list, anyDuplicated, integer(1)) > 0L)
  ) {
    return(fallback())
  }

  frequency <- sort(
    table(unlist(vf.list, use.names = FALSE)),
    decreasing = TRUE
  )
  for (i in seq_along(object.list)) {
    genes <- tryCatch(
      rownames(object.list[[i]][[assay[[i]]]]),
      error = function(e) NULL
    )
    if (is.null(genes)) {
      return(fallback())
    }
    frequency <- frequency[names(frequency) %in% genes]
  }
  if (!length(frequency)) {
    return(fallback())
  }

  tie.value <- frequency[min(nfeatures, length(frequency))]
  above <- names(frequency[frequency > tie.value])
  tied <- names(frequency[frequency == tie.value])
  candidates <- c(above, tied)
  ranks <- vapply(
    vf.list,
    function(vf) match(candidates, vf),
    integer(length(candidates))
  )
  ranks <- matrix(ranks, nrow = length(candidates), ncol = length(vf.list))
  median.rank <- get_namespace_fun("matrixStats", "rowMedians")(
    ranks,
    na.rm = TRUE
  )
  if (length(above)) {
    above <- above[order(median.rank[seq_along(above)])]
  }
  if (length(tied)) {
    tied.index <- length(above) + seq_along(tied)
    tied <- tied[order(median.rank[tied.index])]
  }
  c(above, utils::head(tied, nfeatures - length(above)))
}
