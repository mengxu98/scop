#' @title Run MDS (multi-dimensional scaling)
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunUMAP2
#' @param object An object. This can be a Seurat object, an assay object, or a matrix-like object.
#' @param nmds The number of dimensions to be computed.
#' @param dist.method The distance metric to be used.
#' Currently supported values are `"euclidean"`, `"chisquared"`, `"kullback"`, `"jeffreys"`,
#' `"jensen"`, `"manhattan"`, `"maximum"`, `"canberra"`, `"minkowski"`, and `"hamming"`.
#' @param mds.method The MDS algorithm to be used.
#' Currently supported values are `"cmdscale"`, `"isoMDS"`, and `"sammon"`.
#' @param rev.mds Whether to perform reverse MDS (i.e., transpose the input matrix) before running the analysis.
#' @param reduction.name Reduction to be stored in the Seurat object.
#' @param reduction.key The prefix for the column names of the basis vectors.
#' @param ... Arguments passed to other functions.
#' @return A `DimReduc` object, or a Seurat object containing the reduction.
#' For classical MDS, standard deviations are `sqrt(eigenvalue / (n - 1))`
#' for the retained coordinates, where `n` is the number of embedded points.
#'
#' @rdname RunMDS
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunMDS(pancreas_sub)
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   reduction = "mds"
#' )
RunMDS <- function(object, ...) {
  UseMethod(generic = "RunMDS", object = object)
}

#' @rdname RunMDS
#' @method RunMDS Seurat
#' @export
RunMDS.Seurat <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  nmds = 50,
  dist.method = "euclidean",
  mds.method = "cmdscale",
  rev.mds = FALSE,
  reduction.name = "mds",
  reduction.key = "MDS_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  features <- features %||% SeuratObject::VariableFeatures(object = object)
  assay <- assay %||% SeuratObject::DefaultAssay(object = object)
  assay_data <- Seurat::GetAssay(
    object = object,
    assay = assay
  )
  reduction_data <- RunMDS(
    object = assay_data,
    assay = assay,
    layer = layer,
    features = features,
    nmds = nmds,
    dist.method = dist.method,
    mds.method = mds.method,
    rev.mds = rev.mds,
    verbose = verbose,
    reduction.key = reduction.key,
    seed.use = seed.use,
    ...
  )
  object[[reduction.name]] <- reduction_data
  object <- Seurat::LogSeuratCommand(object = object)
  return(object)
}

#' @rdname RunMDS
#' @method RunMDS Assay
#' @export
RunMDS.Assay <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  nmds = 50,
  dist.method = "euclidean",
  mds.method = "cmdscale",
  rev.mds = FALSE,
  reduction.key = "MDS_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  features <- features %||% SeuratObject::VariableFeatures(object = object)
  data_use <- GetAssayData5(
    object = object,
    layer = layer
  )
  data_use <- disk_variable_features(data_use, features)
  reduction_data <- RunMDS(
    object = data_use,
    assay = assay,
    layer = layer,
    nmds = nmds,
    dist.method = dist.method,
    mds.method = mds.method,
    rev.mds = rev.mds,
    verbose = verbose,
    reduction.key = reduction.key,
    seed.use = seed.use,
    ...
  )
  return(reduction_data)
}

#' @rdname RunMDS
#' @method RunMDS Assay5
#' @export
RunMDS.Assay5 <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  nmds = 50,
  dist.method = "euclidean",
  mds.method = "cmdscale",
  rev.mds = FALSE,
  reduction.key = "MDS_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  RunMDS.Assay(
    object = object,
    assay = assay,
    layer = layer,
    features = features,
    nmds = nmds,
    dist.method = dist.method,
    mds.method = mds.method,
    rev.mds = rev.mds,
    reduction.key = reduction.key,
    verbose = verbose,
    seed.use = seed.use,
    ...
  )
}

#' @rdname RunMDS
#' @method RunMDS default
#' @export
RunMDS.default <- function(
  object,
  assay = NULL,
  layer = "data",
  nmds = 50,
  dist.method = "euclidean",
  mds.method = "cmdscale",
  rev.mds = FALSE,
  reduction.key = "MDS_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  if (!is.null(seed.use)) {
    set.seed(seed = seed.use)
  }
  nmds <- min(nmds, nrow(object) - 1L, ncol(object) - 1L)
  if (nmds < 1L) {
    stop("MDS requires at least two features and two observations.")
  }
  labels <- if (rev.mds) rownames(object) else colnames(object)
  if (is_disk_matrix(object) && identical(dist.method, "euclidean")) {
    cell_dist <- mds_disk_distances(object, rev.mds)
  } else {
    object <- disk_backend_matrix(object, "MDS")
    x <- if (rev.mds) object else Matrix::t(object)
    cell_dist <- stats::as.dist(proxyC::dist(x = x, method = dist.method))
  }
  if (mds.method == "cmdscale") {
    mds_results <- stats::cmdscale(
      cell_dist,
      k = nmds,
      eig = TRUE,
      ...
    )
  }
  if (mds.method == "isoMDS") {
    check_r("MASS", verbose = FALSE)
    mds_results <- MASS::isoMDS(cell_dist, k = nmds, ...)
  }
  if (mds.method == "sammon") {
    check_r("MASS", verbose = FALSE)
    mds_results <- MASS::sammon(cell_dist, k = nmds, ...)
  }
  cell_embeddings <- mds_results$points
  rownames(x = cell_embeddings) <- labels
  colnames(x = cell_embeddings) <- paste0(
    reduction.key,
    seq_len(ncol(cell_embeddings))
  )
  reduction_data <- SeuratObject::CreateDimReducObject(
    embeddings = cell_embeddings,
    stdev = if (mds.method == "cmdscale") {
      sqrt(
        mds_results$eig[seq_len(ncol(cell_embeddings))] /
          (nrow(cell_embeddings) - 1)
      )
    } else {
      numeric()
    },
    assay = assay,
    key = reduction.key,
    misc = list(
      slot = layer,
      mds.results = mds_results
    )
  )
  return(reduction_data)
}

mds_disk_distances <- function(x, reverse, limit = 2^21) {
  n <- if (reverse) nrow(x) else ncol(x)
  extent <- if (reverse) ncol(x) else nrow(x)
  labels <- if (reverse) rownames(x) else colnames(x)
  blocks <- disk_analysis_blocks(n, extent, cap = 1024L, limit = limit)
  read <- function(index) {
    if (reverse) {
      disk_ensure_dgc(x, features = index)
    } else {
      disk_ensure_dgc(x, cells = index)
    }
  }
  margin <- if (reverse) 1L else 2L
  distance <- numeric(as.double(n) * (n - 1L) / 2)
  for (j in seq_along(blocks)) {
    cols <- blocks[[j]]
    left <- read(cols)
    for (i in seq.int(j, length(blocks))) {
      rows <- blocks[[i]]
      right <- if (i == j) NULL else read(rows)
      tile <- as.matrix(proxyC::dist(
        left,
        right,
        margin = margin,
        method = "euclidean"
      ))
      for (k in seq_along(cols)) {
        column <- cols[k]
        keep <- rows > column
        offset <- (column - 1) * (2 * n - column) / 2
        distance[offset + (rows[keep] - column)] <- tile[k, keep]
      }
    }
  }
  structure(
    distance,
    Size = n,
    Labels = labels,
    Diag = FALSE,
    Upper = FALSE,
    class = "dist"
  )
}
