#' @title Run BayesSpace spatial clustering
#'
#' @md
#' @inheritParams RunStandardWorkflow
#' @inheritParams thisutils::log_message
#' @param q Number of BayesSpace clusters.
#' @param platform Spatial sequencing platform.
#' @param image Name of the Seurat spatial image used to recover spot
#' coordinates when they are not already present in metadata. For regular
#' Visium data with only pixel `x`/`y` coordinates, BayesSpace array
#' coordinates are inferred from the spatial grid.
#' @param coord.cols Two metadata columns containing raw x/y coordinates when
#' no spatial image is available. Non-default selections also determine the
#' coordinates passed to BayesSpace, overriding other metadata coordinate
#' columns. The default selection preserves existing `array_col`/`array_row`
#' or `col`/`row` indices when available. Standard array names (`col`/`row`,
#' `array_col`/`array_row`, or `arraycol`/`arrayrow`, case-insensitive) preserve
#' original array indices; other column names are treated as pixel coordinates
#' from which a regular array grid is inferred.
#' @param use_reduction Optional Seurat reduction to pass to BayesSpace as PCA.
#' @param dims Dimensions from `use_reduction` to use.
#' @param preprocess Whether to run `BayesSpace::spatialPreprocess()`.
#' @param n.PCs,n.HVGs Parameters passed to `spatialPreprocess()`.
#' @param skip.PCA Whether to skip PCA inside `spatialPreprocess()`.
#' @param spatial_preprocess_params Additional parameters passed to
#' `BayesSpace::spatialPreprocess()`.
#' @param spatial_cluster_params Additional parameters passed to
#' `BayesSpace::spatialCluster()`.
#' @param cluster_colname Metadata column used for BayesSpace clusters.
#' @param init_colname Metadata column used for BayesSpace initial clusters.
#' @param store_sce Whether to store the BayesSpace `SingleCellExperiment`
#' in `srt@tools`.
#'
#' @return A `Seurat` object with BayesSpace clusters in metadata and raw
#' results in `srt@tools[["BayesSpace"]]`.
#'
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' keep_spots <- unique(round(seq(1, ncol(visium_human_pancreas_sub), length.out = 400)))
#' spatial <- visium_human_pancreas_sub[, keep_spots]
#' spatial <- Seurat::NormalizeData(spatial, verbose = FALSE)
#' spatial <- Seurat::FindVariableFeatures(spatial, nfeatures = 200, verbose = FALSE)
#' spatial <- Seurat::ScaleData(spatial, verbose = FALSE)
#' spatial <- Seurat::RunPCA(spatial, npcs = 5, verbose = FALSE)
#' spatial <- RunBayesSpace(
#'   spatial,
#'   q = 3,
#'   use_reduction = "pca",
#'   dims = 1:5,
#'   store_sce = FALSE,
#'   spatial_cluster_params = list(nrep = 100, burn.in = 10, thin = 5),
#'   coord.cols = c("x", "y"),
#'   verbose = FALSE
#' )
#' SpatialSpotPlot(
#'   spatial,
#'   group.by = "BayesSpace_cluster",
#'   overlay_image = FALSE,
#'   coord.cols = c("x", "y"),
#'   pt.size = 1.5
#' )
RunBayesSpace <- function(
  object,
  q,
  assay = NULL,
  platform = c("Visium", "VisiumHD", "ST"),
  image = NULL,
  use_reduction = NULL,
  dims = 1:15,
  preprocess = TRUE,
  n.PCs = 15,
  n.HVGs = 2000,
  skip.PCA = !is.null(use_reduction),
  spatial_preprocess_params = list(),
  spatial_cluster_params = list(),
  cluster_colname = "BayesSpace_cluster",
  init_colname = "BayesSpace_init",
  store_sce = TRUE,
  verbose = TRUE,
  coord.cols = c("col", "row")
) {
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (missing(q) || length(q) != 1L || !is.numeric(q) || is.na(q) || q < 2) {
    log_message(
      "{.arg q} must be a single number >= 2",
      message_type = "error"
    )
  }
  validate_scalar_string(cluster_colname, "cluster_colname")
  if (!is.null(init_colname)) {
    validate_scalar_string(init_colname, "init_colname")
  }
  validate_scalar_flag(store_sce, "store_sce")
  platform <- match.arg(platform)
  input_info <- spatial_input_info(
    srt,
    assay = assay,
    image = image,
    coord.cols = coord.cols
  )
  assay <- input_info$assay
  if (input_info$data_type == "cell") {
    log_message(
      "BayesSpace requires a spot/bin array, not segmented cells",
      message_type = "error"
    )
  }

  check_r(
    c(
      "BayesSpace",
      "SingleCellExperiment",
      "SummarizedExperiment",
      "S4Vectors"
    ),
    verbose = FALSE
  )

  log_message(
    "Convert {.cls Seurat} to {.cls SingleCellExperiment} for {.pkg BayesSpace}",
    verbose = verbose
  )
  sce <- disk_to_sce(srt, assay = assay, layers = c("counts", "data"))
  coordinate_input <- bayesspace_add_spatial_coords(
    srt = srt,
    sce = sce,
    image = image,
    platform = platform,
    coord.cols = coord.cols
  )
  sce <- coordinate_input$sce

  use_dimred <- "PCA"
  d_use <- min(length(dims), n.PCs)
  if (!is.null(use_reduction)) {
    if (!use_reduction %in% SeuratObject::Reductions(srt)) {
      log_message(
        "{.arg use_reduction} {.val {use_reduction}} is not present in {.cls Seurat}",
        message_type = "error"
      )
    }
    emb <- SeuratObject::Embeddings(srt, reduction = use_reduction)
    dims_use <- dims[dims <= ncol(emb)]
    if (length(dims_use) == 0L) {
      log_message(
        "No valid {.arg dims} are available in reduction {.val {use_reduction}}",
        message_type = "error"
      )
    }
    emb <- emb[colnames(sce), dims_use, drop = FALSE]
    SingleCellExperiment::reducedDim(sce, use_dimred) <- emb
    d_use <- length(dims_use)
  }

  if (isTRUE(preprocess)) {
    if (!skip.PCA) {
      layer <- if (isTRUE(spatial_preprocess_params$log.normalize %||% TRUE)) {
        "counts"
      } else {
        spatial_preprocess_params$assay.type %||% "logcounts"
      }
      input <- SummarizedExperiment::assay(sce, layer)
      if (is_disk_matrix(input)) {
        SummarizedExperiment::assay(sce, layer) <- disk_backend_matrix(
          input,
          "BayesSpace PCA"
        )
      }
    }
    spatial_preprocess <- get_namespace_fun("BayesSpace", "spatialPreprocess")
    preprocess_args <- c(
      list(
        sce = sce,
        platform = platform,
        n.PCs = n.PCs,
        n.HVGs = n.HVGs,
        skip.PCA = skip.PCA
      ),
      spatial_preprocess_params
    )
    sce <- do.call(spatial_preprocess, preprocess_args)
  }

  cluster_args <- c(
    list(
      sce = sce,
      q = as.integer(q),
      use.dimred = use_dimred,
      d = d_use,
      platform = platform
    ),
    spatial_cluster_params
  )
  log_message(
    "Run {.pkg BayesSpace} spatial clustering with {.arg q = {q}}",
    verbose = verbose
  )
  spatial_cluster <- get_namespace_fun("BayesSpace", "spatialCluster")
  sce <- do.call(spatial_cluster, cluster_args)

  cdata <- as.data.frame(SummarizedExperiment::colData(sce))
  if (!"spatial.cluster" %in% colnames(cdata)) {
    log_message(
      "{.pkg BayesSpace} did not return {.val spatial.cluster}",
      message_type = "error"
    )
  }
  bayesspace_validate_output(
    cdata = cdata,
    cells = colnames(srt),
    cluster_col = "spatial.cluster",
    init_col = if (is.null(init_colname)) NULL else "cluster.init"
  )
  cdata <- cdata[colnames(srt), , drop = FALSE]
  cluster_df <- data.frame(
    BayesSpace_cluster = as.character(cdata[["spatial.cluster"]]),
    row.names = colnames(srt),
    stringsAsFactors = FALSE
  )
  colnames(cluster_df) <- cluster_colname
  srt <- Seurat::AddMetaData(srt, metadata = cluster_df)

  if ("cluster.init" %in% colnames(cdata) && !is.null(init_colname)) {
    init_df <- data.frame(
      BayesSpace_init = as.character(cdata[["cluster.init"]]),
      row.names = colnames(srt),
      stringsAsFactors = FALSE
    )
    colnames(init_df) <- init_colname
    srt <- Seurat::AddMetaData(srt, metadata = init_df)
  }

  tool <- list(
    colData = cdata,
    parameters = list(
      assay = assay,
      q = q,
      platform = platform,
      image = coordinate_input$source$image,
      coord.cols = coordinate_input$source$coord.cols,
      coordinate_space = "raw",
      use_reduction = use_reduction,
      dims = dims,
      preprocess = preprocess,
      n.PCs = n.PCs,
      n.HVGs = n.HVGs,
      skip.PCA = skip.PCA,
      spatial_preprocess_params = spatial_preprocess_params,
      spatial_cluster_params = spatial_cluster_params,
      cluster_colname = cluster_colname,
      init_colname = init_colname
    ),
    coords = coordinate_input$coords,
    cells = colnames(srt)
  )
  if (isTRUE(store_sce)) {
    tool$sce <- sce
  }
  tool$task <- "spatial_domain"
  tool$method <- "BayesSpace"
  tool$tool_name <- "BayesSpace"
  tool$provenance <- list(producer = "RunBayesSpace")
  srt@tools[["BayesSpace"]] <- spatial_tag_coordinate_contract(tool)

  domain_summary <- spatial_domain_summary(cluster_df[[cluster_colname]])
  n_spots <- nrow(cluster_df)
  n_domains <- nrow(domain_summary)
  domain_size_min <- if (n_domains > 0L) min(domain_summary$count) else 0L
  domain_size_max <- if (n_domains > 0L) max(domain_summary$count) else 0L
  image_use <- coordinate_input$source$image
  has_image <- length(image_use) == 1L && !is.na(image_use) && nzchar(image_use)
  scope <- if (!isTRUE(has_image)) {
    "assay {.val {assay}}, raw coordinates"
  } else {
    "assay {.val {assay}}, image {.val {image_use}}, raw coordinates"
  }
  display_scale <- if (
    isTRUE(has_image) && isTRUE(thisutils::get_verbose(verbose))
  ) {
    spatial_run_receipt_display_scale(srt, image_use)
  } else {
    NULL
  }
  plot_args <- c(
    paste0(
      "group.by = ",
      spatial_run_receipt_quote(cluster_colname, "cluster_colname")
    )
  )
  if (isTRUE(has_image) && !is.null(display_scale)) {
    plot_args <- c(
      plot_args,
      paste0("image = ", spatial_run_receipt_quote(image_use, "image"))
    )
    if (identical(display_scale, "hires")) {
      plot_args <- c(
        plot_args,
        paste0(
          "image.scale = ",
          spatial_run_receipt_quote(display_scale, "image.scale")
        )
      )
    }
  } else if (!isTRUE(has_image)) {
    plot_args <- c(
      plot_args,
      paste0(
        "coord.cols = ",
        deparse1(
          unname(as.character(coordinate_input$source$coord.cols)),
          width.cutoff = 500L
        )
      )
    )
  }
  plot_call <- if (!isTRUE(has_image) || !is.null(display_scale)) {
    paste0(
      "SpatialSpotPlot(<returned_object>, ",
      paste(plot_args, collapse = ", "),
      ")"
    )
  } else {
    NULL
  }
  inspect_call <- if (isTRUE(has_image) && is.null(display_scale)) {
    paste0(
      "<returned_object>[[]][, ",
      spatial_run_receipt_quote(cluster_colname, "cluster_colname"),
      ", drop = FALSE]"
    )
  } else {
    NULL
  }
  spatial_run_receipt(
    done = paste0(
      "{.pkg BayesSpace} completed: {.val {n_spots}} spots, ",
      "{.val {n_domains}} domains, domain size ",
      "{.val {domain_size_min}}-{.val {domain_size_max}}"
    ),
    scope = scope,
    saved = paste0(
      "metadata column {.var {cluster_colname}} and ",
      "returned object tool bundle {.var BayesSpace}"
    ),
    plot = plot_call,
    inspect = inspect_call,
    verbose = verbose,
    .envir = environment()
  )
  srt
}

bayesspace_add_spatial_coords <- function(
  srt,
  sce,
  image = NULL,
  platform = "Visium",
  coord.cols = c("col", "row")
) {
  if (length(coord.cols) < 2L) {
    log_message(
      "{.arg coord.cols} must contain two coordinate columns",
      message_type = "error"
    )
  }
  coord.cols <- coord.cols[seq_len(2L)]
  cdata <- as.data.frame(SummarizedExperiment::colData(sce))
  cells <- colnames(sce)
  if (
    is.null(rownames(cdata)) ||
      anyNA(rownames(cdata)) ||
      any(!nzchar(rownames(cdata))) ||
      anyDuplicated(rownames(cdata)) ||
      !setequal(rownames(cdata), cells)
  ) {
    log_message(
      "{.cls SingleCellExperiment} colData must have one unique row for every object cell or spot",
      message_type = "error"
    )
  }
  cdata <- cdata[cells, , drop = FALSE]

  resolved_image <- spatial_image_resolve(
    srt = srt,
    image = image,
    image_policy = "strict"
  )
  effective_coord_cols <- coord.cols
  if (
    is.null(resolved_image$image) &&
      !all(effective_coord_cols %in% colnames(srt[[]])) &&
      all(c("array_col", "array_row") %in% colnames(cdata))
  ) {
    effective_coord_cols <- c("array_col", "array_row")
  }
  raw <- spatial_coords_raw(
    srt = srt,
    image = resolved_image$image,
    coord.cols = effective_coord_cols,
    image_policy = "strict"
  )
  bayesspace_require_all_spots(raw$data$cell_id, cells)

  coords <- if (
    is.null(resolved_image$image) && !identical(coord.cols, c("col", "row"))
  ) {
    metadata_coords <- raw$data[, c("x", "y"), drop = FALSE]
    selected_cols <- tolower(raw$source$coord.cols)
    if (
      selected_cols[[1L]] %in%
        c("array_col", "col", "arraycol") &&
        selected_cols[[2L]] %in% c("array_row", "row", "arrayrow")
    ) {
      colnames(metadata_coords) <- c("col", "row")
    }
    metadata_coords
  } else if (all(c("array_row", "array_col") %in% colnames(cdata))) {
    cdata
  } else if (!is.null(resolved_image$image)) {
    bayesspace_get_seurat_coords(srt, image = resolved_image$image)
  } else {
    # The default pair is an auto-selection sentinel. Retain its native-grid
    # preference even when raw provenance is recovered from pixel columns.
    srt[[]]
  }
  coords <- bayesspace_normalize_coords(coords, platform = platform)
  bayesspace_require_all_spots(rownames(coords), cells)
  coords <- coords[cells, , drop = FALSE]
  bayesspace_validate_normalized_coords(coords)
  cdata[, colnames(coords)] <- coords
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cdata)
  source <- utils::modifyList(
    raw$source,
    list(
      image = resolved_image$image %||% NA_character_,
      coord.cols = raw$source$coord.cols,
      coordinate_space = "raw",
      unit = "native",
      backend_coordinate_space = "array_index",
      selection_strategy = if (is.null(resolved_image$image)) {
        "metadata_columns"
      } else {
        "explicit_or_single_image"
      },
      transform = raw$transform
    )
  )
  list(sce = sce, coords = raw$data, source = source)
}

bayesspace_require_all_spots <- function(coordinate_cells, object_cells) {
  coordinate_cells <- as.character(coordinate_cells)
  if (
    anyNA(coordinate_cells) ||
      any(!nzchar(coordinate_cells)) ||
      anyDuplicated(coordinate_cells) ||
      !setequal(coordinate_cells, object_cells)
  ) {
    missing <- setdiff(object_cells, coordinate_cells)
    extra <- setdiff(coordinate_cells, object_cells)
    log_message(
      paste0(
        "BayesSpace coordinates must contain exactly one row for every object spot",
        "; missing: ",
        length(missing),
        ", extra: ",
        length(extra)
      ),
      message_type = "error"
    )
  }
  invisible(TRUE)
}

bayesspace_validate_normalized_coords <- function(coords) {
  required <- c("array_row", "array_col", "row", "col")
  if (!all(required %in% colnames(coords))) {
    log_message(
      "Normalized BayesSpace coordinates are missing required array columns",
      message_type = "error"
    )
  }
  finite <- vapply(
    coords[, required, drop = FALSE],
    function(x) {
      all(is.finite(suppressWarnings(as.numeric(x))))
    },
    logical(1)
  )
  if (!all(finite)) {
    log_message(
      "BayesSpace array coordinates contain missing or non-finite values",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

bayesspace_validate_output <- function(
  cdata,
  cells,
  cluster_col,
  init_col = NULL
) {
  ids <- rownames(cdata)
  if (
    is.null(ids) ||
      anyNA(ids) ||
      any(!nzchar(ids)) ||
      anyDuplicated(ids) ||
      !setequal(ids, cells)
  ) {
    log_message(
      "BayesSpace output must contain exactly one row for every input spot",
      message_type = "error"
    )
  }
  validate_column <- function(column, label) {
    if (!column %in% colnames(cdata)) {
      if (identical(label, "spatial.cluster")) {
        log_message(
          "{.pkg BayesSpace} did not return {.val spatial.cluster}",
          message_type = "error"
        )
      }
      return(invisible(FALSE))
    }
    values <- as.character(cdata[cells, column])
    if (anyNA(values) || any(!nzchar(values))) {
      log_message(
        "BayesSpace output column {.val {label}} contains missing or empty values",
        message_type = "error"
      )
    }
    invisible(TRUE)
  }
  validate_column(cluster_col, cluster_col)
  if (!is.null(init_col) && init_col %in% colnames(cdata)) {
    validate_column(init_col, init_col)
  }
  invisible(TRUE)
}

bayesspace_get_seurat_coords <- function(srt, image = NULL) {
  resolved <- spatial_image_resolve(
    srt = srt,
    image = image,
    image_policy = "strict"
  )
  image <- resolved$image
  if (is.null(image)) {
    return(NULL)
  }
  spatial_image <- srt[[image]]
  if ("coordinates" %in% methods::slotNames(spatial_image)) {
    coords <- as.data.frame(
      methods::slot(spatial_image, "coordinates"),
      stringsAsFactors = FALSE
    )
    ids <- rownames(coords)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      log_message(
        "BayesSpace image coordinate metadata must have unique spot identifiers",
        message_type = "error"
      )
    }
    return(coords)
  }
  raw <- spatial_coords_raw(
    srt = srt,
    image = image,
    image_policy = "strict"
  )
  coords <- raw$data[, c("y", "x"), drop = FALSE]
  colnames(coords) <- c("imagerow", "imagecol")
  coords
}

bayesspace_normalize_coords <- function(coords, platform = "Visium") {
  coords <- as.data.frame(coords)
  row_col <- pick_case_insensitive_column(
    coords,
    c("array_row", "row", "arrayrow")
  )
  col_col <- pick_case_insensitive_column(
    coords,
    c("array_col", "col", "arraycol")
  )
  pxl_row_col <- pick_case_insensitive_column(
    coords,
    c("pxl_row_in_fullres", "imagerow", "image_row", "y")
  )
  pxl_col_col <- pick_case_insensitive_column(
    coords,
    c("pxl_col_in_fullres", "imagecol", "image_col", "x")
  )
  if (is.null(row_col) || is.null(col_col)) {
    coords <- bayesspace_infer_array_coords_from_pixels(
      coords = coords,
      platform = platform,
      pxl_row_col = pxl_row_col,
      pxl_col_col = pxl_col_col
    )
    row_col <- "array_row"
    col_col <- "array_col"
    pxl_row_col <- pick_case_insensitive_column(
      coords,
      c("pxl_row_in_fullres", "imagerow", "image_row", "y")
    )
    pxl_col_col <- pick_case_insensitive_column(
      coords,
      c("pxl_col_in_fullres", "imagecol", "image_col", "x")
    )
  }
  if (is.null(row_col) || is.null(col_col)) {
    log_message(
      "BayesSpace coordinate table must contain array row/column coordinates or regular pixel coordinates",
      message_type = "error"
    )
  }
  out <- data.frame(
    array_row = coords[[row_col]],
    array_col = coords[[col_col]],
    row = coords[[row_col]],
    col = coords[[col_col]],
    row.names = rownames(coords)
  )
  if (!is.null(pxl_row_col)) {
    out$pxl_row_in_fullres <- coords[[pxl_row_col]]
  }
  if (!is.null(pxl_col_col)) {
    out$pxl_col_in_fullres <- coords[[pxl_col_col]]
  }
  out
}

bayesspace_infer_array_coords_from_pixels <- function(
  coords,
  platform = "Visium",
  pxl_row_col = NULL,
  pxl_col_col = NULL
) {
  if (is.null(pxl_row_col) || is.null(pxl_col_col)) {
    log_message(
      "BayesSpace coordinate table must contain array row/column coordinates or pixel coordinate columns such as {.val x}/{.val y}",
      message_type = "error"
    )
  }
  pxl_row <- suppressWarnings(as.numeric(coords[[pxl_row_col]]))
  pxl_col <- suppressWarnings(as.numeric(coords[[pxl_col_col]]))
  keep <- is.finite(pxl_row) & is.finite(pxl_col)
  if (sum(keep) < 3L) {
    log_message(
      "At least three finite spatial coordinate pairs are required to infer BayesSpace array coordinates",
      message_type = "error"
    )
  }
  platform <- match.arg(platform, c("Visium", "VisiumHD", "ST"))
  if (platform == "Visium") {
    array_row <- bayesspace_infer_axis_index(pxl_row)
    same_row_diffs <- unlist(tapply(pxl_col, array_row, function(x) {
      diff(sort(unique(x[is.finite(x)])))
    }))
    col_pair_step <- bayesspace_nearest_regular_step(same_row_diffs)
    if (!is.finite(col_pair_step) || col_pair_step <= 0) {
      log_message(
        "Unable to infer Visium array columns from pixel coordinates",
        message_type = "error"
      )
    }
    array_col <- round(
      (pxl_col - min(pxl_col, na.rm = TRUE)) /
        (col_pair_step / 2)
    )
  } else {
    array_row <- bayesspace_infer_axis_index(pxl_row)
    array_col <- bayesspace_infer_axis_index(pxl_col)
  }
  if (any(!is.finite(array_row[keep])) || any(!is.finite(array_col[keep]))) {
    log_message(
      "Unable to infer BayesSpace array coordinates from pixel coordinates",
      message_type = "error"
    )
  }
  out <- data.frame(
    array_row = as.integer(array_row),
    array_col = as.integer(array_col),
    row = as.integer(array_row),
    col = as.integer(array_col),
    pxl_row_in_fullres = pxl_row,
    pxl_col_in_fullres = pxl_col,
    row.names = rownames(coords),
    stringsAsFactors = FALSE
  )
  out
}

bayesspace_infer_axis_index <- function(values) {
  values <- suppressWarnings(as.numeric(values))
  step <- bayesspace_regular_step(diff(sort(unique(values[is.finite(values)]))))
  if (!is.finite(step) || step <= 0) {
    log_message(
      "Unable to infer regular spatial grid spacing from pixel coordinates",
      message_type = "error"
    )
  }
  round((values - min(values, na.rm = TRUE)) / step)
}

bayesspace_regular_step <- function(diffs) {
  diffs <- as.numeric(diffs)
  diffs <- diffs[is.finite(diffs) & diffs > 0]
  if (length(diffs) == 0L) {
    return(NA_real_)
  }
  baseline <- stats::median(diffs, na.rm = TRUE)
  large <- diffs[diffs > baseline * 3]
  if (length(large) == 0L) {
    large <- diffs[diffs > max(1, baseline)]
  }
  if (length(large) == 0L) {
    large <- diffs
  }
  stats::median(large, na.rm = TRUE)
}

bayesspace_nearest_regular_step <- function(diffs) {
  diffs <- as.numeric(diffs)
  diffs <- diffs[is.finite(diffs) & diffs > 0]
  if (length(diffs) == 0L) {
    return(NA_real_)
  }
  low <- diffs[diffs <= stats::quantile(diffs, 0.25, na.rm = TRUE)]
  if (length(low) == 0L) {
    low <- diffs
  }
  stats::median(low, na.rm = TRUE)
}
