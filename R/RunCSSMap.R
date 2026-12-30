#' @title Single-cell reference mapping with CSS method
#'
#' @inheritParams RunKNNMap
#' @inheritParams thisutils::log_message
#' @param ref_css CSS reduction in the reference object to use for calculating the distance metric.
#'
#' @seealso
#' [RunKNNMap]
#'
#' @export
#'
#' @examples
#' data(panc8_sub)
#' panc8_sub <- RunStandardWorkflow(panc8_sub)
#' srt_ref <- panc8_sub[, panc8_sub$tech != "fluidigmc1"]
#' srt_query <- panc8_sub[, panc8_sub$tech == "fluidigmc1"]
#' srt_ref <- RunIntegration(
#'   srt_ref,
#'   batch = "tech",
#'   integration_methods = "CSS"
#' )
#' CellDimPlot(srt_ref, group.by = c("celltype", "tech"))
#'
#' # Projection
#' srt_query <- RunCSSMap(
#'   srt_query = srt_query,
#'   srt_ref = srt_ref,
#'   ref_css = "CSS",
#'   ref_umap = "CSSUMAP2D"
#' )
#' ProjectionPlot(
#'   srt_query = srt_query,
#'   srt_ref = srt_ref,
#'   query_group = "celltype",
#'   ref_group = "celltype"
#' )
RunCSSMap <- function(
  srt_query,
  srt_ref,
  query_assay = NULL,
  ref_assay = srt_ref[[ref_css]]@assay.used,
  ref_css = NULL,
  ref_umap = NULL,
  ref_group = NULL,
  projection_method = c("model", "knn"),
  nn_method = NULL,
  k = 30,
  distance_metric = "cosine",
  vote_fun = "mean",
  verbose = TRUE
) {
  check_r("quadbio/simspec", verbose = FALSE)
  query_assay <- query_assay %||% SeuratObject::DefaultAssay(srt_query)
  ref_assay <- ref_assay %||% SeuratObject::DefaultAssay(srt_ref)
  if (!is.null(ref_group)) {
    srt_ref <- prepare_mapping_reference(srt_ref, ref_group)
    ref_group <- "ref_group"
  }
  if (is.null(ref_css)) {
    ref_css <- sort(
      SeuratObject::Reductions(srt_ref)[grep(
        "css",
        SeuratObject::Reductions(srt_ref),
        ignore.case = TRUE
      )]
    )[1]
    if (length(ref_css) == 0) {
      log_message(
        "Cannot find CSS reduction in the {.arg srt_ref}",
        message_type = "error"
      )
    } else {
      log_message("Set {.arg ref_css} to {.val {ref_css}}", verbose = verbose)
      if (
        !"model" %in% names(srt_ref[[ref_css]]@misc) ||
          !"sim2profiles" %in% names(srt_ref[[ref_css]]@misc$model)
      ) {
        log_message(
          "CSS model is not in the reduction: {.val {ref_css}}",
          message_type = "error"
        )
      }
    }
  }
  if (is.null(ref_umap)) {
    ref_umap <- mapping_default_umap(srt_ref)
    log_message("Set {.arg ref_umap} to {.val {ref_umap}}", verbose = verbose)
  }
  projection_method <- match.arg(projection_method)
  if (
    projection_method == "model" &&
      !"model" %in% names(srt_ref[[ref_umap]]@misc)
  ) {
    log_message(
      "No UMAP model detected. Set the {.arg projection_method} to {.val knn}",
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
      "{.arg distance_metric} must be one of {.val euclidean}, {.val cosine}, {.val manhattan}, and {.val hamming} when {.arg projection_method='model'}",
      message_type = "warning",
      verbose = verbose
    )
  }

  ref_assay <- srt_ref[[ref_css]]@assay.used
  query_data <- GetAssayData5(srt_query, layer = "data", assay = query_assay)
  ref_data <- GetAssayData5(srt_ref, layer = "data", assay = ref_assay)
  status_query <- CheckDataType(query_data)
  log_message(
    "Detected {.arg srt_query} data type: {.val {status_query}}",
    verbose = verbose
  )
  status_ref <- CheckDataType(ref_data)
  log_message(
    "Detected {.arg srt_ref} data type: {.val {status_ref}}",
    verbose = verbose
  )
  if (
    status_ref != status_query ||
      any(status_query == "unknown", status_ref == "unknown")
  ) {
    log_message(
      "Data type is unknown or different between {.arg srt_query} and {.arg srt_ref}",
      message_type = "warning",
      verbose = verbose
    )
  }

  log_message("Run {.pkg CSS} projection", verbose = verbose)
  CSSmodel <- srt_ref[[ref_css]]@misc$model
  css_proj <- css_project_matrix(query_data, CSSmodel)
  rownames(css_proj) <- colnames(srt_query)
  colnames(css_proj) <- paste0("CSSPROJ_", seq_len(ncol(css_proj)))
  srt_query[["css_proj"]] <- SeuratObject::CreateDimReducObject(
    embeddings = css_proj,
    key = "CSSPROJ_",
    assay = query_assay
  )

  log_message("Run {.pkg UMAP} projection", verbose = verbose)
  ref_dims <- seq_len(dim(srt_ref[[ref_css]])[2])
  srt_query <- RunKNNMap(
    srt_query = srt_query,
    query_assay = query_assay,
    srt_ref = srt_ref,
    ref_assay = ref_assay,
    ref_group = ref_group,
    ref_umap = ref_umap,
    query_reduction = "css_proj",
    ref_reduction = ref_css,
    query_dims = ref_dims,
    ref_dims = ref_dims,
    projection_method = projection_method,
    nn_method = nn_method,
    k = k,
    distance_metric = distance_metric,
    vote_fun = vote_fun
  )
  return(srt_query)
}

css_project_matrix <- function(query, css_model) {
  model <- css_model$model
  profiles <- model$profiles
  kernel <- identical(model$spectrum_type, "corr_kernel")
  if (kernel) {
    lambda <- as.numeric(model$args[["lambda"]])
    if (length(lambda) != 1L || !is.finite(lambda)) {
      stop("CSS kernel projection requires a finite lambda.")
    }
    css_model$model$spectrum_type <- "corr_raw"
  }
  correlation <- length(profiles) > 0L &&
    model$spectrum_type %in% c("corr_raw", "corr_ztransform", "corr_kernel")
  combine <- correlation &&
    length(profiles) > 1L &&
    all(vapply(
      profiles,
      function(p) {
        length(dim(p)) == 2L &&
          ncol(p) >= 2L &&
          identical(rownames(p), rownames(profiles[[1L]]))
      },
      logical(1L)
    ))
  if (combine || kernel) {
    widths <- vapply(profiles, ncol, integer(1L))
    endpoints <- c(0L, cumsum(widths))
  }
  if (combine) {
    shared <- intersect(rownames(query), rownames(profiles[[1L]]))
    combine <- sum(widths) <= length(shared)
  }
  if (correlation && is_disk_matrix(query)) {
    genes <- if (combine) {
      shared
    } else {
      intersect(
        rownames(query),
        unique(unlist(lapply(profiles, rownames), use.names = FALSE))
      )
    }
    query <- query[genes, , drop = FALSE]
  }
  if (combine) {
    ref <- do.call(cbind, profiles)
    project <- get_namespace_fun("simspec", "ref_sim_spectrum.default")
    score <- function(x) {
      project(x, ref, method = model$args["corr_method"], scale = FALSE)
    }
  } else {
    project <- get_namespace_fun("simspec", "css_project")
    score <- function(x) project(object = x, model = css_model)
  }
  project_block <- function(x) {
    sim <- score(x)
    if (!kernel && !(combine && model$spectrum_type == "corr_ztransform")) {
      return(sim)
    }
    for (i in seq_along(widths)) {
      j <- seq.int(endpoints[i] + 1L, endpoints[i + 1L])
      z <- sim[, j, drop = FALSE]
      if (kernel) {
        shift <- apply(z, 1L, if (lambda < 0) min else max)
        z <- exp((z - shift) * lambda)
        sim[, j] <- z / rowSums(z)
      } else {
        sim[, j] <- t(scale(t(z)))
      }
    }
    sim
  }
  if (!is_disk_matrix(query)) {
    return(project_block(query))
  }
  blocks <- disk_pair_chunks(disk_column_chunks(query))
  result <- NULL
  for (idx in blocks) {
    block <- project_block(disk_ensure_dgc(query, cells = idx))
    if (length(blocks) == 1L) {
      return(block)
    }
    if (is.null(result)) {
      result <- matrix(
        NA_real_,
        ncol(query),
        ncol(block),
        dimnames = list(colnames(query), colnames(block))
      )
    }
    result[idx, ] <- block
  }
  result
}
