#' @title Build a spatial network
#'
#' @description
#' Build a k-nearest-neighbor or radius spatial network from raw Seurat spatial
#' coordinates. Results are stored as named graphs in
#' `srt@tools$SpatialNetwork`.
#'
#' @inheritParams thisutils::log_message
#' @param object A `Seurat` object.
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param method Network method, either `"knn"` or `"radius"`.
#' @param image Seurat image name. A single image is selected automatically;
#'   multi-image objects require an explicit value.
#' @param coord.cols Metadata columns used when the object has no image.
#' @param k Number of neighbors for `method = "knn"`.
#' @param radius Positive distance threshold for `method = "radius"`, expressed
#'   in the raw coordinate units.
#' @param graph.name Optional graph name. If `NULL`, a deterministic name is
#'   generated from the image, method, and method parameter.
#' @param overwrite Whether an existing graph with the same name may be
#'   replaced.
#' @param sample.by Optional metadata column identifying independent spatial
#'   samples. The selected image/coordinate nodes must belong to one non-missing
#'   sample. Subset independent samples and build their graphs separately;
#'   this guard does not split graphs. `NULL` retains existing behavior.
#'
#' @return The input `Seurat` object with a `SpatialNetwork` result in
#'   `srt@tools`.
#'
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- visium_human_pancreas_sub
#' spatial <- RunSpatialNetwork(object = spatial, k = 6, verbose = FALSE)
#' SpatialNetworkPlot(object = spatial, group.by = "coda_label")
RunSpatialNetwork <- function(
  object = NULL,
  method = c("knn", "radius"),
  image = NULL,
  coord.cols = c("col", "row"),
  k = 6,
  radius = NULL,
  graph.name = NULL,
  overwrite = FALSE,
  verbose = TRUE,
  srt = NULL,
  sample.by = NULL
) {
  srt <- spatial_resolve_object(
    object = object,
    srt = srt,
    object_missing = missing(object)
  )
  if (
    !is.null(image) &&
      (!is.character(image) ||
        length(image) != 1L ||
        is.na(image) ||
        !nzchar(image))
  ) {
    log_message(
      "{.arg image} must be one non-empty image name",
      message_type = "error"
    )
  }
  validate_scalar_flag(overwrite, "overwrite")
  method <- match.arg(method)
  coord_result <- spatial_coords_raw(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    image_policy = "strict"
  )
  selected_image <- coord_result$source$image
  coords <- coord_result$data
  cells <- intersect(colnames(srt), coords$cell_id)
  coords <- coords[match(cells, coords$cell_id), , drop = FALSE]
  rownames(coords) <- coords$cell_id
  if (length(cells) < 2L) {
    log_message(
      "At least two cells or spots with finite spatial coordinates are required",
      message_type = "error"
    )
  }
  if (!is.null(sample.by)) {
    validate_scalar_string(sample.by, "sample.by")
    if (!sample.by %in% colnames(srt[[]])) {
      log_message(
        "{.emph sample.by} must name a metadata column",
        message_type = "error"
      )
    }
    samples <- as.character(srt[[]][cells, sample.by])
    if (anyNA(samples) || any(!nzchar(samples))) {
      log_message(
        "{.emph sample.by} must contain non-missing, non-empty sample IDs for selected nodes",
        message_type = "error"
      )
    }
    if (length(unique(samples)) > 1L) {
      log_message(
        "RunSpatialNetwork requires one sample when sample.by is supplied; subset independent samples and build their graphs separately.",
        message_type = "error"
      )
    }
  }

  if (identical(method, "knn")) {
    k_numeric <- suppressWarnings(as.numeric(k))
    if (
      length(k_numeric) != 1L ||
        is.na(k_numeric) ||
        !is.finite(k_numeric) ||
        k_numeric != floor(k_numeric)
    ) {
      log_message(
        "{.arg k} must be one positive integer",
        message_type = "error"
      )
    }
    k <- as.integer(k_numeric)
    if (is.na(k) || k < 1L || k >= nrow(coords)) {
      log_message(
        "{.arg k} must be between 1 and the number of nodes minus one",
        message_type = "error"
      )
    }
  } else {
    if (is.null(radius) || length(radius) != 1L) {
      log_message(
        "{.arg radius} must be one positive finite number",
        message_type = "error"
      )
    }
    radius <- suppressWarnings(as.numeric(radius))
    if (is.na(radius) || !is.finite(radius) || radius <= 0) {
      log_message(
        "{.arg radius} must be one positive finite number",
        message_type = "error"
      )
    }
  }
  graph <- spatial_graph_compute(
    coords = coords,
    method = method,
    k = k,
    radius = radius,
    directed = FALSE,
    weight = "binary"
  )
  nodes <- graph$nodes[, c("cell_id", "x", "y"), drop = FALSE]
  nodes$image <- if (is.null(selected_image)) NA_character_ else selected_image
  edges <- graph$edges
  edges$from <- graph$nodes$cell_id[edges$from]
  edges$to <- graph$nodes$cell_id[edges$to]
  parameters <- graph$parameters
  parameters$coordinate_space <- "raw"
  parameters$coordinate_contract_version <- 3L
  parameters$sample.by <- sample.by

  sanitize_name <- function(x) {
    x <- gsub("[^A-Za-z0-9]+", "_", x)
    gsub("^_+|_+$", "", x)
  }
  if (is.null(graph.name)) {
    prefix <- if (is.null(selected_image)) {
      ""
    } else {
      paste0(sanitize_name(selected_image), "_")
    }
    if (identical(method, "knn")) {
      graph.name <- paste0(prefix, "knn_k", k)
    } else {
      radius_token <- format(
        radius,
        scientific = FALSE,
        trim = TRUE,
        digits = 15
      )
      radius_token <- gsub("-", "m", gsub("\\.", "p", radius_token))
      graph.name <- paste0(prefix, "radius_r", radius_token)
    }
  }
  if (
    !is.character(graph.name) ||
      length(graph.name) != 1L ||
      is.na(graph.name) ||
      !nzchar(graph.name)
  ) {
    log_message(
      "{.arg graph.name} must be one non-empty string",
      message_type = "error"
    )
  }

  store <- srt@tools[["SpatialNetwork"]] %||%
    list(
      method = "SpatialNetwork",
      active_graph = NULL,
      graphs = list()
    )
  store$graphs <- store$graphs %||% list()
  existing_graph <- !is.null(store$graphs[[graph.name]])
  if (!is.null(store$graphs[[graph.name]]) && !isTRUE(overwrite)) {
    log_message(
      "Spatial graph {.val {graph.name}} already exists; set {.arg overwrite = TRUE} to replace it",
      message_type = "error"
    )
  }
  store$graphs[[graph.name]] <- list(
    nodes = nodes,
    edges = edges,
    parameters = parameters,
    source = c(coord_result$source, list(transform = coord_result$transform))
  )
  store$active_graph <- graph.name
  store$parameters <- parameters
  store$coordinate_contract_version <- 3L
  store$summary <- list(
    active_graph = graph.name,
    n_graphs = length(store$graphs),
    n_nodes = nrow(nodes),
    n_edges = nrow(edges)
  )
  srt@tools[["SpatialNetwork"]] <- store
  done <- if (identical(method, "knn")) {
    paste0(
      "Spatial graph completed: {.val {method}}, {.arg k} = {.val {k}}, ",
      "{.val {nrow(nodes)}} nodes, {.val {nrow(edges)}} edges"
    )
  } else {
    paste0(
      "Spatial graph completed: {.val {method}}, {.arg radius} = {.val {radius}}, ",
      "{.val {nrow(nodes)}} nodes, {.val {nrow(edges)}} edges"
    )
  }
  scope <- if (is.null(selected_image)) {
    "raw coordinates"
  } else {
    "image {.val {selected_image}}, raw coordinates"
  }
  scope <- paste0(scope, "; {.val {nrow(nodes)}} observations")
  display_scale <- if (isTRUE(thisutils::get_verbose(verbose))) {
    spatial_run_receipt_display_scale(srt, selected_image)
  } else {
    NULL
  }
  plot_call <- if (is.null(selected_image) || !is.null(display_scale)) {
    plot_args <- c(
      paste0(
        "graph.name = ",
        spatial_run_receipt_quote(graph.name, "graph.name")
      )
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
    paste0(
      "SpatialNetworkPlot(<returned_object>, ",
      paste(plot_args, collapse = ", "),
      ")"
    )
  } else {
    paste0(
      "SpatialNetworkPlot(res = <returned_object>@tools[[\"SpatialNetwork\"]], ",
      "graph.name = ",
      spatial_run_receipt_quote(graph.name, "graph.name"),
      ")"
    )
  }
  spatial_run_receipt(
    done = done,
    scope = scope,
    saved = paste0(
      "graph {.val {graph.name}} in returned object tool bundle ",
      "{.var SpatialNetwork}, field {.var graphs}"
    ),
    plot = plot_call,
    replaced = isTRUE(existing_graph) && isTRUE(overwrite),
    verbose = verbose,
    .envir = environment()
  )
  srt
}

spatial_graph_validate <- function(graph) {
  if (
    !is.list(graph) ||
      !all(c("nodes", "edges", "parameters", "source") %in% names(graph))
  ) {
    log_message(
      "Stored spatial graph is missing nodes, edges, parameters, or source",
      message_type = "error"
    )
  }
  if (
    !is.data.frame(graph$nodes) ||
      !all(c("cell_id", "x", "y", "image") %in% colnames(graph$nodes))
  ) {
    log_message(
      "Spatial graph nodes must contain cell_id, x, y, and image",
      message_type = "error"
    )
  }
  if (
    !is.data.frame(graph$edges) ||
      !all(c("from", "to", "distance", "weight") %in% colnames(graph$edges))
  ) {
    log_message(
      "Spatial graph edges must contain from, to, distance, and weight",
      message_type = "error"
    )
  }
  ids <- as.character(graph$nodes$cell_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    log_message(
      "Spatial graph node identifiers must be unique and non-missing",
      message_type = "error"
    )
  }
  if (
    nrow(graph$edges) > 0L &&
      any(!graph$edges$from %in% ids | !graph$edges$to %in% ids)
  ) {
    log_message(
      "Spatial graph edges reference unknown nodes",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

#' @title Read or convert a stored spatial graph
#'
#' @description
#' Read a graph from a `SpatialNetwork` result without modifying the Seurat
#' object. Graphs can be returned as their complete list representation, a
#' sparse matrix, or a Seurat `Graph` object.
#'
#' @param object Optional `Seurat` object containing `SpatialNetwork` results.
#' @param res Optional `SpatialNetwork` result list.
#' @param graph.name Stored graph name. The active graph is used when `NULL`.
#' @param format Output representation.
#' @param value Edge value used for matrix conversions.
#'
#' @return A graph list, `dgCMatrix`, or Seurat `Graph` object.
#'
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- RunSpatialNetwork(
#'   visium_human_pancreas_sub,
#'   k = 6,
#'   coord.cols = c("x", "y"),
#'   verbose = FALSE
#' )
#' graph <- GetSpatialGraph(spatial, format = "list")
#' graph_sparse <- GetSpatialGraph(spatial, format = "sparse")
#' c(nodes = nrow(graph$nodes), edges = nrow(graph$edges))
#' graph_sparse[
#'   seq_len(min(3, nrow(graph_sparse))),
#'   seq_len(min(3, ncol(graph_sparse)))
#' ]
GetSpatialGraph <- function(
  object = NULL,
  res = NULL,
  graph.name = NULL,
  format = c("list", "sparse", "seurat"),
  value = c("weight", "distance")
) {
  format <- match.arg(format)
  value <- match.arg(value)
  if (!is.null(object) && !inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (is.null(res)) {
    if (is.null(object)) {
      log_message("Provide {.arg object} or {.arg res}", message_type = "error")
    }
    res <- object@tools[["SpatialNetwork"]]
  }
  if (!is.list(res) || is.null(res$graphs)) {
    log_message(
      "{.arg res} must contain SpatialNetwork graphs",
      message_type = "error"
    )
  }
  graph.name <- graph.name %||% res$active_graph
  if (is.null(graph.name) || is.null(res$graphs[[graph.name]])) {
    log_message(
      "Spatial graph {.val {graph.name}} was not found",
      message_type = "error"
    )
  }
  graph <- res$graphs[[graph.name]]
  spatial_require_coordinate_contract(graph, "RunSpatialNetwork()")
  spatial_graph_validate(graph)
  if (identical(format, "list")) {
    return(graph)
  }
  edges <- graph$edges
  if (
    identical(value, "distance") && nrow(edges) > 0L && any(edges$distance == 0)
  ) {
    log_message(
      "Zero-distance edges cannot be represented distinctly from absent edges in a sparse distance matrix; use {.code format = 'list'}",
      message_type = "error"
    )
  }
  ids <- as.character(graph$nodes$cell_id)
  i <- match(edges$from, ids)
  j <- match(edges$to, ids)
  x <- as.numeric(edges[[value]])
  directed <- isTRUE(graph$parameters$directed)
  if (!directed && length(i) > 0L) {
    i0 <- i
    i <- c(i0, j)
    j <- c(j, i0)
    x <- c(x, x)
  }
  matrix <- Matrix::sparseMatrix(
    i = i,
    j = j,
    x = x,
    dims = c(length(ids), length(ids)),
    dimnames = list(ids, ids),
    giveCsparse = TRUE
  )
  if (identical(format, "sparse")) {
    return(matrix)
  }
  methods::as(matrix, "Graph")
}

#' @title Plot a spatial network
#'
#' @description
#' Plot a graph produced by [RunSpatialNetwork()]. The graph can be read from a
#' Seurat object or supplied directly as `srt@tools$SpatialNetwork`.
#'
#' @param object Optional `Seurat` object containing the graph and metadata.
#' @param res Optional plain result list from `object@tools$SpatialNetwork`.
#' @param graph.name Stored graph name. The active graph is used when `NULL`.
#' @param group.by Node column or Seurat metadata column used for coloring.
#' @param image.scale Image scale factor matching the raster in `object`.
#' @inheritParams SpatialSpotPlot
#' @param edge.color,edge.linewidth Edge appearance.
#' @param pt.size,pt.alpha Node appearance.
#' @param palette,palcolor Palette name or explicit colors.
#' @param raster Whether to rasterize only the node layer.
#' @param raster.dpi Node rasterization resolution.
#' @param theme_use,theme_args Theme used to style the plot. Default is
#' `"theme_spatial"`.
#'
#' @return A `ggplot` object.
#'
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- RunSpatialNetwork(
#'   visium_human_pancreas_sub,
#'   k = 6,
#'   coord.cols = c("x", "y"),
#'   verbose = FALSE
#' )
#' SpatialNetworkPlot(
#'   spatial,
#'   group.by = "coda_label",
#'   edge.linewidth = 0.15,
#'   pt.size = 0.8
#' )
SpatialNetworkPlot <- function(
  object = NULL,
  res = NULL,
  graph.name = NULL,
  group.by = NULL,
  edge.color = "grey80",
  edge.linewidth = 0.2,
  pt.size = NULL,
  pt.alpha = 1,
  palette = "Paired",
  palcolor = NULL,
  raster = FALSE,
  raster.dpi = 300,
  theme_use = "theme_spatial",
  theme_args = list(),
  image.scale = c("lowres", "hires"),
  flip.y = NULL
) {
  image.scale <- match.arg(image.scale)
  if (!is.null(object) && !inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    !is.null(graph.name) &&
      (!is.character(graph.name) ||
        length(graph.name) != 1L ||
        is.na(graph.name) ||
        !nzchar(graph.name))
  ) {
    log_message(
      "{.arg graph.name} must be one non-empty string",
      message_type = "error"
    )
  }
  if (
    !is.null(group.by) &&
      (!is.character(group.by) ||
        length(group.by) != 1L ||
        is.na(group.by) ||
        !nzchar(group.by))
  ) {
    log_message(
      "{.arg group.by} must be one non-empty column name",
      message_type = "error"
    )
  }
  if (is.null(res)) {
    if (is.null(object)) {
      log_message(
        "Provide either {.arg object} or {.arg res}",
        message_type = "error"
      )
    }
    res <- object@tools[["SpatialNetwork"]]
  }
  if (!is.list(res) || is.null(res$graphs)) {
    log_message(
      "{.arg res} must be a SpatialNetwork result list",
      message_type = "error"
    )
  }
  graph.name <- graph.name %||% res$active_graph
  if (is.null(graph.name) || is.null(res$graphs[[graph.name]])) {
    log_message(
      "Spatial graph {.val {graph.name}} was not found",
      message_type = "error"
    )
  }
  graph <- res$graphs[[graph.name]]
  if (is.null(flip.y)) {
    image_class <- graph$source$image_class %||%
      graph$source$transform$image_class
    flip.y <- "FOV" %in% image_class && !"VisiumV2" %in% image_class
  }
  spatial_require_coordinate_contract(graph, "RunSpatialNetwork()")
  nodes <- as.data.frame(graph$nodes, stringsAsFactors = FALSE)
  edges <- as.data.frame(graph$edges, stringsAsFactors = FALSE)
  if (!all(c("cell_id", "x", "y") %in% colnames(nodes))) {
    log_message(
      "SpatialNetwork nodes must contain cell_id, x, and y",
      message_type = "error"
    )
  }

  image_info <- NULL
  if (is.null(object) && !is.null(graph$source$transform)) {
    stored_scale <- graph$source$transform$scale %||% NA_real_
    if (
      length(stored_scale) == 1L && is.finite(stored_scale) && stored_scale > 0
    ) {
      nodes <- spatial_coords_to_display(nodes, graph$source$transform)
    }
  }
  if (!is.null(object)) {
    keep <- nodes$cell_id %in% colnames(object)
    if (any(!keep)) {
      log_message(
        "Drop {.val {sum(!keep)}} graph nodes that are absent from {.arg object}",
        message_type = "warning"
      )
    }
    nodes <- nodes[keep, , drop = FALSE]
    source_image <- graph$source$image %||% NULL
    object_images <- tryCatch(
      SeuratObject::Images(object),
      error = function(e) character()
    )
    if (!is.null(source_image) && source_image %in% object_images) {
      display <- spatial_dim_coords(
        object,
        image = source_image,
        image.scale = image.scale,
        overlay_image = TRUE
      )
      matched <- match(nodes$cell_id, rownames(display$data))
      valid <- !is.na(matched)
      nodes <- nodes[valid, , drop = FALSE]
      matched <- matched[valid]
      nodes$x <- display$data$x[matched]
      nodes$y <- display$data$y[matched]
      image_info <- display$image
    }
  }
  if (nrow(nodes) == 0L) {
    log_message("No graph nodes remain for plotting", message_type = "error")
  }

  if (!is.null(group.by)) {
    if (group.by %in% colnames(nodes)) {
      nodes$.group <- nodes[[group.by]]
    } else if (!is.null(object) && group.by %in% colnames(object@meta.data)) {
      nodes$.group <- object@meta.data[nodes$cell_id, group.by]
    } else {
      log_message(
        "{.arg group.by} {.val {group.by}} was not found in graph nodes or Seurat metadata",
        message_type = "error"
      )
    }
  }

  from_idx <- match(edges$from, nodes$cell_id)
  to_idx <- match(edges$to, nodes$cell_id)
  keep_edges <- !is.na(from_idx) & !is.na(to_idx)
  edge_dat <- edges[keep_edges, , drop = FALSE]
  edge_dat$x <- nodes$x[from_idx[keep_edges]]
  edge_dat$y <- nodes$y[from_idx[keep_edges]]
  edge_dat$xend <- nodes$x[to_idx[keep_edges]]
  edge_dat$yend <- nodes$y[to_idx[keep_edges]]

  p <- ggplot2::ggplot()
  if (!is.null(image_info)) {
    p <- p +
      ggplot2::annotation_raster(
        spatial_dim_raster(image_info$image, 1),
        xmin = image_info$xmin %||% 0,
        xmax = image_info$width,
        ymin = image_info$ymin %||% 0,
        ymax = image_info$height
      )
  }
  p <- p +
    ggplot2::geom_segment(
      data = edge_dat,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        xend = .data$xend,
        yend = .data$yend
      ),
      color = edge.color,
      linewidth = edge.linewidth
    )
  pt.size <- pt.size %||% min(max(3000 / nrow(nodes), 1), 6)
  if (is.null(group.by)) {
    node_layer <- ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y),
      color = "grey20",
      size = pt.size,
      alpha = pt.alpha
    )
  } else if (is.numeric(nodes$.group)) {
    node_layer <- ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, color = .data$.group),
      size = pt.size,
      alpha = pt.alpha
    )
  } else {
    node_layer <- ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$.group),
      shape = 21,
      color = "grey20",
      stroke = 0.1,
      size = pt.size,
      alpha = pt.alpha
    )
  }
  if (isTRUE(raster)) {
    raster.dpi <- suppressWarnings(as.numeric(raster.dpi[[1L]]))
    if (is.na(raster.dpi) || !is.finite(raster.dpi) || raster.dpi <= 0) {
      log_message(
        "{.arg raster.dpi} must be one positive number",
        message_type = "error"
      )
    }
    check_r("ggrastr", verbose = FALSE)
    rasterise <- get_namespace_fun("ggrastr", "rasterise")
    node_layer <- rasterise(node_layer, dpi = raster.dpi)
  }
  p <- p + node_layer
  if (!is.null(group.by) && is.numeric(nodes$.group)) {
    p <- p +
      ggplot2::scale_color_gradientn(
        colors = spatial_palette_colors(
          type = "continuous",
          palette = palette,
          palcolor = palcolor
        ),
        na.value = "grey80"
      ) +
      ggplot2::labs(color = group.by)
  } else if (!is.null(group.by)) {
    lvls <- levels(spatial_plot_factor(nodes$.group))
    p <- p +
      ggplot2::scale_fill_manual(
        values = spatial_palette_colors(
          lvls,
          palette = palette,
          palcolor = palcolor
        ),
        na.value = "grey80"
      ) +
      ggplot2::labs(fill = group.by)
  }
  if (isTRUE(flip.y)) {
    p <- p + ggplot2::scale_y_reverse()
  }
  x_range <- range(nodes$x, na.rm = TRUE)
  y_range <- range(nodes$y, na.rm = TRUE)
  x_pad <- max(diff(x_range) * 0.04, .Machine$double.eps)
  y_pad <- max(diff(y_range) * 0.04, .Machine$double.eps)
  p +
    ggplot2::coord_equal(
      xlim = x_range + c(-x_pad, x_pad),
      ylim = y_range + c(-y_pad, y_pad)
    ) +
    ggplot2::labs(
      x = NULL,
      y = NULL
    ) +
    apply_plot_theme(theme_use = theme_use, theme_args = theme_args)
}
