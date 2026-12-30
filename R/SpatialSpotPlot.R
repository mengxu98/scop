#' @title Spatial spot plot
#'
#' @md
#' @inheritParams CellDimPlot
#' @inheritParams scop-params
#' @param object A `Seurat` object.
#' @param group.by Metadata columns to color spots by.
#' @param features Features to color spots by (from `assay`/`layer`).
#' @param values Spot-level values (named vector, matrix, or data.frame).
#' @param plot_type `"point"` or `"pie"`. Pie uses numeric `group.by` columns,
#' `values`, or `"<prefix>_prop_*"`/`"<prefix>_frac_*"` when `group.by` is
#' `"<prefix>_dominant_type"`.
#' @param plot.data,spot.by,color.by Long-format data for repeated spatial points
#' (e.g. cell-to-spot assignments).
#' @param geom `"point"` or `"jitter"` for `plot.data`.
#' @param overlay_image,image.alpha Draw the spatial image beneath spots.
#' @param image.scale Image scale factor matching the raster stored in the
#'   selected image. For Visium overlays, a hires request fails if no spot
#'   centers fit the raster at hires but all fit at lowres.
#' @param crop Crop the panel to plotted spots.
#' @param xlim,ylim Optional increasing ROI limits in raw coordinates. Cells
#' are selected by centroid; limits clip the display without modifying object.
#' @param molecules Optional names of already loaded molecules to overlay.
#' No files are read. Molecules are filtered by ROI, not assigned to cells.
#' @param mols.size,mols.alpha,mols.colors Molecule size, opacity, and optional
#' named colors matched to molecule names.
#' @param flip.y Reverse the y axis for coordinates without a Visium raster.
#'   `NULL` follows official FOV display orientation (y increasing downward),
#'   while metadata coordinates retain their orientation. Use `FALSE` for the
#'   historical FOV layout. Visium display coordinates already include a flip.
#' @param show_axes Keep axis text, ticks, and grid when `theme_use` is
#' `"theme_spatial"`.
#' @param theme_use Theme name or function.
#' @param pie.radius,pie.radius.scale Pie radius. `NULL` uses the median
#' two-dimensional nearest-spot distance within each selected panel before
#' dropping zero or incomplete pies, multiplied by `pie.radius.scale`.
#' @param stroke Point border width.
#' @param bg_color Point border color.
#' @param jitter_width,jitter_height Jitter when `geom = "jitter"`.
#' @param lower_quantile,upper_quantile,lower_cutoff,upper_cutoff Limits for
#' continuous feature scales. Non-`NULL` cutoffs take precedence over the
#' quantiles.
#' @details
#' Factor levels retain their order, including after selecting `cells`.
#' Named `palcolor` vectors map category names to colors; unnamed colors follow
#' factor order. A `NULL` palette uses `"Chinese"` for categories and pies and
#' `"Spectral"` for continuous values. Missing values remain distinct from a
#' category named `"NA"`.
#' Long-format point/jitter plots honor cutoff and quantile controls and return
#' a named one-element list when `combine = FALSE`. Their default continuous
#' range remains the full data range; an explicitly supplied `upper_quantile`
#' overrides that default.
#'
#' @return A `ggplot`, `patchwork`, or list of `ggplot` objects.
#' @export
#'
#' @examples
#' data(visium_human_pancreas_sub)
#' SpatialSpotPlot(
#'   object = visium_human_pancreas_sub,
#'   group.by = "coda_label"
#' )
#'
#' SpatialSpotPlot(
#'   object = visium_human_pancreas_sub,
#'   features = rownames(visium_human_pancreas_sub)[1:2],
#'   layer = "counts"
#' )
SpatialSpotPlot <- function(
  object = NULL,
  group.by = NULL,
  features = NULL,
  assay = NULL,
  layer = "data",
  values = NULL,
  plot_type = c("point", "pie"),
  plot.data = NULL,
  spot.by = NULL,
  color.by = NULL,
  geom = c("point", "jitter"),
  image = NULL,
  overlay_image = TRUE,
  image.alpha = 1,
  crop = TRUE,
  coord.cols = c("col", "row"),
  flip.y = NULL,
  show_axes = FALSE,
  split.by = NULL,
  cells = NULL,
  show_na = FALSE,
  pt.size = NULL,
  pie.radius = NULL,
  pie.radius.scale = 0.45,
  pt.alpha = 0.9,
  stroke = 0.1,
  jitter_width = 0.25,
  jitter_height = 0.25,
  palette = NULL,
  palcolor = NULL,
  bg_color = "grey20",
  lower_quantile = 0,
  upper_quantile = 0.99,
  lower_cutoff = NULL,
  upper_cutoff = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = NULL,
  theme_use = "theme_spatial",
  theme_args = list(),
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  verbose = TRUE,
  image.scale = c("lowres", "hires"),
  xlim = NULL,
  ylim = NULL,
  molecules = NULL,
  mols.size = 0.1,
  mols.alpha = 1,
  mols.colors = NULL
) {
  check_named_tail("image.scale")
  srt <- spatial_check_object(object)
  plot_type <- match.arg(plot_type)
  geom <- match.arg(geom)
  image.scale <- match.arg(image.scale)
  delayedAssign(
    "raw",
    SpatialCoordinates(
      srt,
      image = image,
      coord.cols = coord.cols,
      image.scale = image.scale
    )
  )
  layers <- NULL
  if (length(molecules)) {
    layers <- spatial_molecule_layers(
      srt,
      image,
      molecules,
      xlim,
      ylim,
      image.scale,
      mols.size,
      mols.alpha,
      mols.colors,
      transform = raw$transform
    )
    if (
      is.null(group.by) &&
        is.null(features) &&
        is.null(values) &&
        is.null(plot.data)
    ) {
      ids <- raw$data$cell_id
      values <- stats::setNames(rep("cell", length(ids)), ids)
    }
  }
  if (is.null(flip.y)) {
    selected_image <- spatial_image_resolve(srt, image = image)$image
    flip.y <- !is.null(selected_image) &&
      inherits(srt[[selected_image]], "FOV") &&
      !inherits(srt[[selected_image]], "VisiumV2")
  }
  limits <- NULL
  if (!is.null(xlim) || !is.null(ylim)) {
    cells <- spatial_roi_cells(raw$data, cells, xlim, ylim)
    limits <- spatial_coords_to_display(
      data.frame(
        x = xlim %||% range(raw$data$x),
        y = ylim %||% range(raw$data$y)
      ),
      raw$transform
    )
  }
  if (length(features)) {
    assay <- spatial_input_info(
      srt,
      assay = assay,
      image = image,
      coord.cols = coord.cols,
      coordinates = raw
    )$assay
  }
  delayedAssign(
    "coords",
    spatial_dim_coords(
      srt = srt,
      image = image,
      image.scale = image.scale,
      coord.cols = coord.cols,
      overlay_image = overlay_image,
      raw = if (length(molecules) || !is.null(limits) || length(features)) {
        raw
      } else {
        NULL
      }
    )
  )
  finish <- function(plot) {
    force(plot)
    if (!is.null(limits)) {
      clip <- ggplot2::coord_equal(
        xlim = if (!is.null(xlim)) range(limits$x) else NULL,
        ylim = if (!is.null(ylim)) range(limits$y) else NULL
      )
      plot <- if (inherits(plot, "patchwork")) {
        plot & clip
      } else {
        suppressMessages(spatial_plot_add_layers(plot, clip))
      }
    }
    if (length(layers)) {
      plot <- spatial_plot_add_layers(plot, layers)
    }
    plot
  }
  if (!is.null(plot.data)) {
    if (!identical(plot_type, "point")) {
      log_message(
        "{.arg plot.data} is only supported when {.arg plot_type = 'point'}",
        message_type = "error"
      )
    }
    return(finish(spatial_dim_long_plot(
      srt = srt,
      coords = coords,
      plot.data = plot.data,
      spot.by = spot.by,
      color.by = color.by,
      geom = geom,
      overlay_image = overlay_image,
      image.alpha = image.alpha,
      crop = crop,
      flip.y = flip.y,
      show_axes = show_axes,
      split.by = split.by,
      cells = cells,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      stroke = stroke,
      jitter_width = jitter_width,
      jitter_height = jitter_height,
      lower_quantile = lower_quantile,
      upper_quantile = if (missing(upper_quantile)) 1 else upper_quantile,
      lower_cutoff = lower_cutoff,
      upper_cutoff = upper_cutoff,
      palette = palette,
      palcolor = palcolor,
      bg_color = bg_color,
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.title = legend.title,
      theme_use = theme_use,
      theme_args = theme_args,
      combine = combine,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow
    )))
  }
  if (identical(plot_type, "pie")) {
    return(finish(spatial_dim_pie_plot(
      srt = srt,
      coords = coords,
      group.by = group.by,
      values = values,
      overlay_image = overlay_image,
      image.alpha = image.alpha,
      crop = crop,
      flip.y = flip.y,
      show_axes = show_axes,
      split.by = split.by,
      cells = cells,
      pie.radius = pie.radius,
      pie.radius.scale = pie.radius.scale,
      pt.alpha = pt.alpha,
      palette = palette %||% "Chinese",
      palcolor = palcolor,
      bg_color = bg_color,
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.title = legend.title,
      theme_use = theme_use,
      theme_args = theme_args
    )))
  }
  if (is.null(group.by) && is.null(features) && is.null(values)) {
    log_message(
      "One of {.arg group.by}, {.arg features}, {.arg values}, or {.arg plot.data} must be provided",
      message_type = "error"
    )
  }

  dat <- coords$data
  if (!is.null(cells)) {
    dat <- dat[intersect(rownames(dat), cells), , drop = FALSE]
  }
  if (nrow(dat) == 0L) {
    log_message("No spots are available for plotting", message_type = "error")
  }
  if (is.null(pt.size)) {
    pt.size <- max(0.65, min(2.2, 72 / sqrt(nrow(dat))))
  }

  if (is.null(split.by)) {
    dat[[".split"]] <- factor("All")
    split.by <- ".split"
  } else {
    if (!split.by %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg split.by} {.val {split.by}} is not in srt meta.data",
        message_type = "error"
      )
    }
    dat[[split.by]] <- srt@meta.data[rownames(dat), split.by, drop = TRUE]
  }

  value_items <- spatial_dim_value_items(values)
  plot_items <- c(group.by, features, value_items)
  value_type <- c(
    rep("metadata", length(group.by)),
    rep("feature", length(features)),
    rep("values", length(value_items))
  )
  names(value_type) <- plot_items
  features_expr <- if (length(features) > 0) {
    assay_use <- assay %||% SeuratObject::DefaultAssay(srt)
    GetAssayData5(
      srt,
      assay = assay_use,
      layer = layer,
      features = features,
      cells = rownames(dat)
    )
  } else {
    NULL
  }

  plots <- lapply(plot_items, function(item) {
    plot_dat <- dat
    plot_dat[[".value"]] <- spatial_dim_values(
      srt = srt,
      item = item,
      type = value_type[[item]],
      assay = assay,
      layer = layer,
      values = values,
      cells = rownames(plot_dat),
      show_na = show_na,
      expr_cache = features_expr
    )
    if (isFALSE(show_na)) {
      plot_dat <- plot_dat[!is.na(plot_dat[[".value"]]), , drop = FALSE]
    }
    spatial_dim_single_plot(
      plot_dat = plot_dat,
      value_col = ".value",
      value_name = item,
      split.by = split.by,
      image_info = coords$image,
      overlay_image = overlay_image,
      image.alpha = image.alpha,
      crop = crop,
      flip.y = flip.y && isFALSE(coords$uses_image),
      show_axes = show_axes,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      stroke = stroke,
      palette = palette,
      palcolor = palcolor,
      bg_color = bg_color,
      lower_quantile = lower_quantile,
      upper_quantile = upper_quantile,
      lower_cutoff = lower_cutoff,
      upper_cutoff = upper_cutoff,
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.title = if (!is.null(legend.title)) {
        legend.title
      } else if (length(plot_items) > 1L) {
        NULL
      } else {
        item
      },
      theme_use = theme_use,
      theme_args = theme_args
    )
  })
  names(plots) <- plot_items

  plot <- if (isFALSE(combine)) {
    plots
  } else if (length(plots) == 1L) {
    plots[[1L]]
  } else {
    patchwork::wrap_plots(plots, nrow = nrow, ncol = ncol, byrow = byrow)
  }
  finish(plot)
}

spatial_matrix_point_plot <- function(
  srt,
  values,
  value_names = colnames(values),
  value_kind = c("proportion", "topic-proportion", "abundance"),
  legend_title = NULL,
  plot_title = NULL,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  plot_args = list()
) {
  value_kind <- match.arg(value_kind)
  values <- spatial_matrix_plot_values(
    values = values,
    spot_ids = colnames(srt),
    kind = value_kind
  )
  if (is.null(value_names) || length(value_names) != ncol(values)) {
    value_names <- colnames(values)
  }
  if (
    anyNA(value_names) ||
      any(!nzchar(value_names)) ||
      anyDuplicated(value_names)
  ) {
    log_message(
      "Spatial matrix panel names must be unique and non-empty",
      message_type = "error"
    )
  }

  plot_args$object <- srt
  plot_args$values <- values
  plot_args$plot_type <- "point"
  plot_args$combine <- FALSE
  plots <- do.call(SpatialSpotPlot, plot_args)
  if (!is.list(plots) || length(plots) != length(value_names)) {
    log_message(
      "Spatial matrix renderer did not return one panel per column",
      message_type = "error"
    )
  }

  scale_args <- intersect(
    names(plot_args),
    c("lower_cutoff", "upper_cutoff", "lower_quantile", "upper_quantile")
  )
  custom_scale <- any(!vapply(plot_args[scale_args], is.null, logical(1)))
  limits <- if (!custom_scale) {
    spatial_matrix_plot_limits(values, value_kind)
  } else {
    NULL
  }
  legend_title <- legend_title %||%
    switch(
      value_kind,
      proportion = "Proportion",
      `topic-proportion` = "Proportion",
      abundance = "Abundance"
    )
  plots <- Map(
    function(plot, value_name) {
      plot <- plot + ggplot2::labs(title = value_name)
      if (
        ".value" %in%
          names(plot$data) &&
          is.numeric(plot$data$.value) &&
          any(is.finite(plot$data$.value))
      ) {
        plot <- set_continuous_color_scale(
          plot = plot,
          limits = if (custom_scale) {
            plot$scales$get_scales("colour")$limits
          } else {
            limits
          },
          title = legend_title,
          context = value_kind
        )
        if (!custom_scale) {
          scale <- plot$scales$get_scales("colour")
          scale$breaks <- ggplot2::waiver()
        }
      }
      plot
    },
    plots,
    value_names
  )
  names(plots) <- value_names
  if (isFALSE(combine)) {
    return(plots)
  }
  if (length(plots) == 1L) {
    return(plots[[1L]])
  }
  if (is.null(nrow) && is.null(ncol)) {
    ncol <- min(3L, ceiling(sqrt(length(plots))))
  }
  dots <- plot_args
  combined <- patchwork::wrap_plots(
    plots,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow,
    guides = "collect"
  )
  if (!is.null(plot_title)) {
    combined <- combined +
      patchwork::plot_annotation(
        title = plot_title,
        theme = ggplot2::theme(
          plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 8))
        )
      )
  }
  combined &
    ggplot2::theme(
      legend.position = dots$legend.position %||% "right",
      legend.direction = dots$legend.direction %||% "vertical"
    )
}

spatial_matrix_plot_values <- function(values, spot_ids, kind) {
  if (
    is.null(values) ||
      (!is.matrix(values) &&
        !inherits(values, "Matrix") &&
        !is.data.frame(values))
  ) {
    log_message(
      "Spatial matrix values must be a matrix-like object",
      message_type = "error"
    )
  }
  values <- as.matrix(values)
  valid_names <- function(x) {
    !is.null(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  }
  if (nrow(values) == 0L || ncol(values) == 0L) {
    log_message("Spatial matrix values are empty", message_type = "error")
  }
  if (!is.numeric(values)) {
    log_message("Spatial matrix values must be numeric", message_type = "error")
  }
  if (!valid_names(rownames(values))) {
    log_message(
      "Spatial matrix values must have unique, non-missing spot names",
      message_type = "error"
    )
  }
  if (!valid_names(colnames(values))) {
    log_message(
      "Spatial matrix values must have unique, non-missing panel names",
      message_type = "error"
    )
  }
  missing_spots <- setdiff(spot_ids, rownames(values))
  extra_spots <- setdiff(rownames(values), spot_ids)
  if (length(missing_spots) || length(extra_spots)) {
    log_message(
      "Spatial matrix spot identities are stale or incomplete: {.val {length(missing_spots)}} missing and {.val {length(extra_spots)}} unknown",
      message_type = "error"
    )
  }
  if (any(is.infinite(values))) {
    log_message(
      "Spatial matrix values cannot contain infinite values",
      message_type = "error"
    )
  }
  finite <- values[is.finite(values)]
  if (length(finite) && any(finite < 0)) {
    log_message(
      "Spatial matrix values must be non-negative",
      message_type = "error"
    )
  }
  if (
    identical(kind, "proportion") &&
      length(finite) &&
      any(finite > 1 + sqrt(.Machine$double.eps))
  ) {
    log_message(
      "Spatial proportions must lie between zero and one",
      message_type = "error"
    )
  }
  values[spot_ids, , drop = FALSE]
}

spatial_matrix_plot_limits <- function(values, kind) {
  if (identical(kind, "proportion")) {
    return(c(0, 1))
  }
  finite <- values[is.finite(values)]
  upper <- if (length(finite)) max(finite) else 1
  if (!is.finite(upper) || upper <= 0) {
    upper <- 1
  }
  c(0, upper)
}

spatial_dim_long_plot <- function(
  srt,
  coords,
  plot.data,
  spot.by,
  color.by,
  geom = c("point", "jitter"),
  overlay_image = TRUE,
  image.alpha = 1,
  crop = TRUE,
  flip.y = FALSE,
  show_axes = FALSE,
  split.by = NULL,
  cells = NULL,
  pt.size = NULL,
  pt.alpha = 0.9,
  stroke = 0.1,
  jitter_width = 0.25,
  jitter_height = 0.25,
  palette = "Chinese",
  palcolor = NULL,
  bg_color = "grey20",
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = NULL,
  theme_use = "theme_spatial",
  theme_args = list(),
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  lower_quantile = 0,
  upper_quantile = 1,
  lower_cutoff = NULL,
  upper_cutoff = NULL
) {
  geom <- match.arg(geom)
  df <- as.data.frame(plot.data, check.names = FALSE)
  if (is.null(spot.by) || !spot.by %in% colnames(df)) {
    log_message(
      "{.arg spot.by} must be a column in {.arg plot.data}",
      message_type = "error"
    )
  }
  if (is.null(color.by) || !color.by %in% colnames(df)) {
    log_message(
      "{.arg color.by} must be a column in {.arg plot.data}",
      message_type = "error"
    )
  }
  if (!is.null(cells)) {
    df <- df[df[[spot.by]] %in% cells, , drop = FALSE]
  }
  keep <- df[[spot.by]] %in% rownames(coords$data)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0L) {
    log_message(
      "No rows in {.arg plot.data} match spatial spots",
      message_type = "error"
    )
  }
  values <- df[[color.by]]
  spot_ids <- as.character(df[[spot.by]])
  df$x <- coords$data[spot_ids, "x"]
  df$y <- coords$data[spot_ids, "y"]
  if (!is.null(split.by)) {
    if (!split.by %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg split.by} {.val {split.by}} is not in srt meta.data",
        message_type = "error"
      )
    }
    df[[split.by]] <- srt@meta.data[spot_ids, split.by, drop = TRUE]
  }
  if (is.null(pt.size)) {
    pt.size <- min(3000 / nrow(df), 2)
  }

  df$.value <- if (is.numeric(values)) values else spatial_plot_factor(values)
  plot <- spatial_dim_single_plot(
    plot_dat = df,
    value_col = ".value",
    value_name = color.by,
    split.by = split.by %||% ".split",
    image_info = coords$image,
    overlay_image = overlay_image,
    image.alpha = image.alpha,
    crop = crop,
    flip.y = flip.y && !coords$uses_image,
    show_axes = show_axes,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    stroke = stroke,
    palette = palette,
    palcolor = palcolor,
    bg_color = bg_color,
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    lower_cutoff = lower_cutoff,
    upper_cutoff = upper_cutoff,
    legend.position = legend.position,
    legend.direction = legend.direction,
    legend.title = legend.title %||% color.by,
    theme_use = theme_use,
    theme_args = theme_args,
    position = if (geom == "jitter") {
      ggplot2::position_jitter(width = jitter_width, height = jitter_height)
    } else {
      ggplot2::position_identity()
    },
    title = NULL,
    drop = TRUE
  )
  combine_plot_list(
    stats::setNames(list(plot), color.by),
    combine = combine,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

spatial_dim_pie_plot <- function(
  srt,
  coords,
  group.by = NULL,
  values = NULL,
  overlay_image = TRUE,
  image.alpha = 1,
  crop = TRUE,
  flip.y = FALSE,
  show_axes = FALSE,
  split.by = NULL,
  cells = NULL,
  pie.radius = NULL,
  pie.radius.scale = 0.45,
  pt.alpha = 0.9,
  palette = "Chinese",
  palcolor = NULL,
  bg_color = "grey20",
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = NULL,
  theme_use = "theme_spatial",
  theme_args = list()
) {
  dat <- coords$data
  if (!is.null(cells)) {
    dat <- dat[intersect(rownames(dat), cells), , drop = FALSE]
  }
  if (nrow(dat) == 0L) {
    log_message("No spots are available for plotting", message_type = "error")
  }

  mat <- spatial_dim_pie_values(
    srt = srt,
    group.by = group.by,
    values = values,
    cells = rownames(dat)
  )
  if (any(is.infinite(mat)) || any(mat < 0, na.rm = TRUE)) {
    log_message(
      "Pie values must be non-negative and cannot be infinite",
      message_type = "error"
    )
  }
  totals <- rowSums(mat)
  keep <- which(totals > 0)
  if (!length(keep)) {
    return(
      spatial_empty_plot(
        "No spots with positive pie values",
        title = legend.title %||% "Proportion",
        theme_use = theme_use,
        theme_args = theme_args,
        image_info = if (isTRUE(overlay_image)) coords$image else NULL,
        image.alpha = image.alpha
      )
    )
  }
  check_r("scatterpie", verbose = FALSE)
  groups <- NULL
  if (!is.null(split.by)) {
    if (!split.by %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg split.by} {.val {split.by}} is not in srt meta.data",
        message_type = "error"
      )
    }
    groups <- srt@meta.data[rownames(dat), split.by, drop = TRUE]
  }
  visible <- dat[keep, , drop = FALSE]
  radius <- if (is.null(pie.radius)) {
    spatial_dim_pie_radius(dat, scale = pie.radius.scale, groups = groups)[keep]
  } else {
    spatial_dim_pie_radius(
      visible,
      radius = pie.radius,
      scale = pie.radius.scale
    )
  }

  mat <- mat[keep, , drop = FALSE] / totals[keep]
  types <- colnames(mat)
  facet_key <- split.by
  reserved <- c(names(visible), ".radius", "type", "value")
  if (!is.null(facet_key) && facet_key %in% reserved) {
    facet_key <- utils::tail(make.unique(c(reserved, facet_key)), 1L)
  }
  fields <- utils::tail(
    make.unique(c(reserved, facet_key, types)),
    length(types)
  )
  fractions <- stats::setNames(as.data.frame(mat, check.names = FALSE), fields)
  plot_dat <- cbind(visible, fractions)
  if (!is.null(facet_key)) {
    plot_dat[[facet_key]] <- groups[keep]
  }
  plot_dat[[".radius"]] <- radius
  cols <- spatial_palette_colors(types, palette = palette, palcolor = palcolor)
  fill_labels <- if (identical(fields, types)) {
    ggplot2::waiver()
  } else {
    stats::setNames(types, fields)
  }
  names(cols) <- fields
  theme_args$show_axes <- show_axes
  theme_obj <- apply_plot_theme(
    theme_use = theme_use,
    theme_args = theme_args
  )
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = x, y = y))
  if (isTRUE(overlay_image) && !is.null(coords$image)) {
    p <- p +
      ggplot2::annotation_raster(
        spatial_dim_raster(coords$image$image, image.alpha),
        xmin = coords$image$xmin %||% 0,
        xmax = coords$image$width,
        ymin = coords$image$ymin %||% 0,
        ymax = coords$image$height
      )
  }
  ord <- order(plot_dat$x, plot_dat$y, method = "radix")
  breaks <- c(TRUE, diff(plot_dat$x[ord]) != 0 | diff(plot_dat$y[ord]) != 0)
  pie_data <- plot_dat[,
    c("x", "y", ".radius", facet_key, fields),
    drop = FALSE
  ]
  group_key <- utils::tail(make.unique(c(names(pie_data), ".group.id")), 1L)
  pie_data[[group_key]] <- character(nrow(plot_dat))
  pie_data[[group_key]][ord] <- as.character(cumsum(breaks))
  pie_fields <- fields
  if (length(fields) == 1L) {
    empty <- utils::tail(make.unique(c(names(pie_data), ".empty")), 1L)
    pie_data[[empty]] <- 0
    pie_fields <- c(fields, empty)
  }
  p <- p +
    scatterpie::geom_scatterpie(
      ggplot2::aes(
        x = x,
        y = y,
        r = .data[[".radius"]],
        group = .data[[group_key]]
      ),
      data = pie_data,
      cols = pie_fields,
      color = bg_color,
      linewidth = if (is.null(pie.radius)) 0.12 else 0.5,
      alpha = pt.alpha,
      key_glyph = ggplot2::draw_key_point
    ) +
    ggplot2::scale_fill_manual(
      values = cols,
      labels = fill_labels,
      guide = ggplot2::guide_legend(
        override.aes = list(shape = 21, size = 3.4, stroke = 0.2)
      )
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = legend.title %||% "Proportion") +
    theme_obj +
    ggplot2::theme(
      legend.position = legend.position,
      legend.direction = legend.direction
    )

  if (isTRUE(flip.y) && isFALSE(coords$uses_image)) {
    p <- p + ggplot2::scale_y_reverse()
  }
  if (!is.null(split.by)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(!!rlang::sym(facet_key)))
  }
  if (isTRUE(crop)) {
    radius_max <- max(plot_dat[[".radius"]], na.rm = TRUE)
    limits <- spatial_crop_limits(plot_dat$x, plot_dat$y, min_pad = radius_max)
    p <- p +
      ggplot2::coord_equal(
        xlim = limits$xlim,
        ylim = limits$ylim,
        expand = FALSE
      )
  } else {
    p <- p + ggplot2::coord_equal()
  }
  p
}

spatial_dim_pie_values <- function(srt, group.by = NULL, values = NULL, cells) {
  if (!is.null(values)) {
    if (is.atomic(values) && is.null(dim(values))) {
      log_message(
        "{.arg values} must be a numeric matrix/data.frame for {.arg plot_type = 'pie'}",
        message_type = "error"
      )
    }
    spatial_dim_value_items(values)
    mat <- as.data.frame(values, check.names = FALSE)
    if (is.null(rownames(mat)) || !any(cells %in% rownames(mat))) {
      log_message(
        "{.arg values} row names must match spatial spot names",
        message_type = "error"
      )
    }
    mat <- mat[cells, , drop = FALSE]
  } else {
    if (is.null(group.by) || length(group.by) == 0L) {
      log_message(
        "{.arg group.by} or {.arg values} must be provided for {.arg plot_type = 'pie'}",
        message_type = "error"
      )
    }
    missing_cols <- setdiff(group.by, colnames(srt@meta.data))
    if (length(missing_cols) > 0L) {
      log_message(
        "{.arg group.by} columns are not in srt meta.data: {.val {missing_cols}}",
        message_type = "error"
      )
    }
    mat <- spatial_dim_pie_metadata(
      srt = srt,
      group.by = group.by,
      cells = cells
    )
  }
  if (ncol(mat) == 0L) {
    log_message(
      "Pie plotting requires at least one numeric column",
      message_type = "error"
    )
  }
  is_numeric <- vapply(mat, is.numeric, logical(1))
  if (!all(is_numeric)) {
    non_numeric <- colnames(mat)[!is_numeric]
    log_message(
      paste(
        "All pie columns must be numeric. Non-numeric column(s):",
        "{.val {non_numeric}}.",
        "For RCTD pies, use {.arg group.by} with {.val RCTD_prop_*}",
        "columns, or use {.val RCTD_dominant_type} when matching",
        "{.val RCTD_prop_*} columns are present."
      ),
      message_type = "error"
    )
  }
  as.matrix(mat)
}

spatial_dim_pie_metadata <- function(srt, group.by, cells) {
  mat <- srt@meta.data[cells, group.by, drop = FALSE]
  is_numeric <- vapply(mat, is.numeric, logical(1))
  if (all(is_numeric)) {
    return(mat)
  }
  inferred_cols <- spatial_dim_infer_pie_columns(srt, group.by)
  if (length(inferred_cols) > 0L) {
    return(srt@meta.data[cells, inferred_cols, drop = FALSE])
  }
  mat
}

spatial_dim_infer_pie_columns <- function(srt, group.by) {
  if (length(group.by) != 1L || !grepl("_dominant_type$", group.by)) {
    return(character())
  }
  prefix <- sub("_dominant_type$", "", group.by)
  meta_cols <- colnames(srt@meta.data)
  candidates <- meta_cols[
    startsWith(meta_cols, paste0(prefix, "_prop_")) |
      startsWith(meta_cols, paste0(prefix, "_frac_"))
  ]
  if (length(candidates) == 0L) {
    return(character())
  }
  is_numeric <- vapply(
    srt@meta.data[, candidates, drop = FALSE],
    is.numeric,
    logical(1)
  )
  candidates[is_numeric]
}

spatial_dim_pie_radius <- function(
  coords,
  radius = NULL,
  scale = 0.45,
  groups = NULL
) {
  if (
    length(scale) != 1L ||
      !is.numeric(scale) ||
      is.na(scale) ||
      scale <= 0
  ) {
    log_message(
      "{.arg pie.radius.scale} must be a single positive number",
      message_type = "error"
    )
  }
  if (!is.null(radius)) {
    if (!is.numeric(radius)) {
      log_message(
        "{.arg pie.radius} must be numeric",
        message_type = "error"
      )
    }
    if (length(radius) == 1L) {
      radius <- rep(radius, nrow(coords))
      spatial_dim_validate_pie_radius(radius)
      return(radius)
    }
    if (!is.null(names(radius))) {
      radius <- as.numeric(radius[rownames(coords)])
      spatial_dim_validate_pie_radius(radius)
      return(radius)
    }
    if (length(radius) != nrow(coords)) {
      log_message(
        "{.arg pie.radius} must have length 1 or one value per spot",
        message_type = "error"
      )
    }
    spatial_dim_validate_pie_radius(radius)
    return(radius)
  }
  panels <- if (is.null(groups)) {
    list(seq_len(nrow(coords)))
  } else {
    group_id <- as.integer(as.factor(groups))
    group_id[is.na(group_id)] <- 0L
    split(seq_len(nrow(coords)), group_id)
  }
  radius <- numeric(nrow(coords))
  nn2 <- NULL
  for (idx in panels) {
    xy <- unique(as.matrix(coords[idx, c("x", "y"), drop = FALSE]))
    spacing <- NA_real_
    if (nrow(xy) > 1L) {
      if (is.null(nn2)) {
        check_r("RANN", verbose = FALSE)
        nn2 <- get_namespace_fun("RANN", "nn2")
      }
      dx <- nn2(xy, k = 2L, eps = 0)$nn.dists[, 2L]
      spacing <- stats::median(dx[is.finite(dx) & dx > 0])
    }
    if (!is.finite(spacing) || spacing <= 0) {
      spacing <- max(diff(range(xy[, 1L])), diff(range(xy[, 2L])), 1) /
        sqrt(length(idx))
    }
    radius[idx] <- spacing * scale
  }
  radius
}

spatial_dim_validate_pie_radius <- function(radius) {
  if (any(!is.finite(radius) | radius <= 0)) {
    log_message(
      "{.arg pie.radius} values must be finite positive numbers",
      message_type = "error"
    )
  }
}

spatial_dim_coords <- function(
  srt,
  image = NULL,
  coord.cols = c("col", "row"),
  image.scale = c("lowres", "hires"),
  overlay_image = TRUE,
  image_policy = "strict",
  raw = NULL
) {
  image.scale <- match.arg(image.scale)
  if (is.null(raw)) {
    raw <- spatial_coords_raw(
      srt = srt,
      image = image,
      coord.cols = coord.cols,
      image.scale = image.scale,
      require_scale = TRUE,
      image_policy = image_policy
    )
  } else if (
    !is.finite(raw$transform$scale) ||
      !raw$transform$scale_name %in% c(image.scale, "identity")
  ) {
    scale_info <- spatial_image_scale_info(srt[[raw$source$image]], image.scale)
    raw$transform$scale <- scale_info$scale
    raw$transform$scale_name <- scale_info$scale_name
    raw$source$scale_factor <- scale_info$scale
    raw$source$scale_name <- scale_info$scale_name
    attr(raw$data, "spatial_source") <- raw$source
    attr(raw$data, "spatial_transform") <- raw$transform
  }
  selected_image <- raw$source$image
  out <- spatial_coords_to_display(raw$data, raw$transform)
  out <- out[, c("x", "y"), drop = FALSE]
  attr(out, "spatial_source") <- utils::modifyList(
    raw$source,
    list(coordinate_space = "legacy_display")
  )
  attr(out, "spatial_transform") <- raw$transform
  image_info <- NULL
  if (!is.null(selected_image)) {
    image_array <- tryCatch(srt[[selected_image]]@image, error = function(e) {
      NULL
    })
    if (!is.null(image_array)) {
      image_height <- dim(image_array)[1L]
      image_width <- dim(image_array)[2L]
      if (
        isTRUE(overlay_image) &&
          image.scale == "hires" &&
          inherits(srt[[selected_image]], c("VisiumV1", "VisiumV2"))
      ) {
        fits_raster <- function(scale) {
          x <- raw$data$x * scale
          y <- raw$data$y * scale
          x >= -1 & x <= image_width + 1 & y >= -1 & y <= image_height + 1
        }
        if (!any(fits_raster(raw$transform$scale))) {
          lowres <- spatial_image_scale_info(
            srt[[selected_image]],
            "lowres",
            required = FALSE
          )$scale
          if (is.finite(lowres) && all(fits_raster(lowres))) {
            log_message(
              paste0(
                "No spot centers fit the stored raster at hires, but all fit at lowres. ",
                "Use image.scale = 'lowres' or supply the matching hires raster."
              ),
              message_type = "error"
            )
          }
        }
      }
      image_info <- list(
        image = image_array,
        width = image_width,
        height = image_height,
        xmin = 0,
        ymin = 0
      )
      return(list(
        data = out,
        image = image_info,
        uses_image = TRUE,
        source = attr(out, "spatial_source"),
        transform = raw$transform
      ))
    }
  }
  morphology <- srt@misc$atera.morphology
  if (
    !is.null(selected_image) &&
      isTRUE(overlay_image) &&
      !is.null(morphology$image)
  ) {
    pixel_size <- morphology$pixel.size
    origin <- morphology$origin
    if (
      length(pixel_size) != 1L ||
        !is.finite(pixel_size) ||
        pixel_size <= 0 ||
        length(origin) != 2L ||
        any(!is.finite(origin))
    ) {
      log_message(
        "Atera morphology requires finite origin and positive pixel.size for overlay",
        message_type = "error"
      )
    }
    raster <- t(morphology$image)
    intensity <- range(raster, finite = TRUE)
    raster <- if (diff(intensity) > 0) {
      (raster - intensity[1L]) / diff(intensity)
    } else {
      raster * 0
    }
    image_info <- list(
      image = raster,
      xmin = unname(origin[1L]),
      ymin = unname(origin[2L]),
      width = unname(origin[1L]) + ncol(raster) * pixel_size,
      height = unname(origin[2L]) + nrow(raster) * pixel_size
    )
  }
  list(
    data = out,
    image = image_info,
    uses_image = FALSE,
    source = attr(out, "spatial_source"),
    transform = raw$transform
  )
}

spatial_dim_value_items <- function(values) {
  if (is.null(values)) {
    return(character())
  }
  if (is.atomic(values) && is.null(dim(values))) {
    return("value")
  }
  if (
    (!is.matrix(values) &&
      !inherits(values, "Matrix") &&
      !is.data.frame(values)) ||
      is.null(rownames(values)) ||
      anyNA(rownames(values)) ||
      any(!nzchar(rownames(values))) ||
      anyDuplicated(rownames(values))
  ) {
    log_message(
      "{.arg values} must be a matrix/data.frame with unique non-empty spot row names",
      message_type = "error"
    )
  }
  values <- as.data.frame(values, check.names = FALSE)
  if (ncol(values) == 0L) {
    log_message(
      "{.arg values} must contain at least one column",
      message_type = "error"
    )
  }
  if (
    anyNA(colnames(values)) ||
      any(!nzchar(colnames(values))) ||
      anyDuplicated(colnames(values))
  ) {
    log_message(
      "{.arg values} must have unique non-empty column names",
      message_type = "error"
    )
  }
  colnames(values)
}

spatial_dim_values_from_input <- function(
  values,
  item,
  cells,
  show_na = FALSE
) {
  if (is.atomic(values) && is.null(dim(values))) {
    if (is.null(names(values))) {
      log_message(
        "{.arg values} vector must be named with spatial spot names",
        message_type = "error"
      )
    }
    if (
      anyNA(names(values)) ||
        any(!nzchar(names(values))) ||
        anyDuplicated(names(values))
    ) {
      log_message(
        "{.arg values} must have unique non-empty spot names",
        message_type = "error"
      )
    }
    if (!any(cells %in% names(values))) {
      log_message(
        "{.arg values} names must match spatial spot names",
        message_type = "error"
      )
    }
    out <- values[cells]
    names(out) <- cells
  } else {
    values <- as.data.frame(values, check.names = FALSE)
    if (is.null(rownames(values)) || !any(cells %in% rownames(values))) {
      log_message(
        "{.arg values} matrix/data.frame row names must match spatial spot names",
        message_type = "error"
      )
    }
    if (!item %in% colnames(values)) {
      log_message(
        "{.arg values} does not contain column {.val {item}}",
        message_type = "error"
      )
    }
    out <- values[cells, item, drop = TRUE]
  }
  if (!is.numeric(out)) {
    out <- spatial_plot_factor(out)
  }
  out
}

spatial_dim_values <- function(
  srt,
  item,
  type = c("metadata", "feature", "values"),
  assay = NULL,
  layer = "data",
  values = NULL,
  cells,
  show_na = FALSE,
  expr_cache = NULL
) {
  type <- match.arg(type)
  if (type == "metadata") {
    if (!item %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg group.by} {.val {item}} is not in srt meta.data",
        message_type = "error"
      )
    }
    values <- srt@meta.data[cells, item, drop = TRUE]
    if (!is.numeric(values)) {
      values <- spatial_plot_factor(values)
    }
    return(values)
  }

  if (type == "values") {
    return(spatial_dim_values_from_input(values, item, cells, show_na))
  }

  if (!is.null(expr_cache) && item %in% rownames(expr_cache)) {
    return(as.numeric(expr_cache[item, cells, drop = TRUE]))
  }

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  expr <- GetAssayData5(
    srt,
    assay = assay,
    layer = layer,
    features = item,
    cells = cells
  )
  if (!item %in% rownames(expr)) {
    log_message(
      "{.arg features} {.val {item}} is not in assay {.val {assay}}",
      message_type = "error"
    )
  }
  as.numeric(expr[item, cells, drop = TRUE])
}

spatial_dim_single_plot <- function(
  plot_dat,
  value_col,
  value_name,
  split.by,
  image_info = NULL,
  overlay_image = TRUE,
  image.alpha = 1,
  crop = TRUE,
  flip.y = FALSE,
  pt.size = 1,
  pt.alpha = 0.9,
  stroke = 0.1,
  palette = "Chinese",
  palcolor = NULL,
  bg_color = "grey20",
  lower_quantile = 0,
  upper_quantile = 1,
  lower_cutoff = NULL,
  upper_cutoff = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = value_name,
  theme_use = "theme_spatial",
  theme_args = list(),
  show_axes = FALSE,
  position = ggplot2::position_identity(),
  title = value_name,
  drop = FALSE
) {
  theme_args$show_axes <- show_axes
  theme_obj <- apply_plot_theme(
    theme_use = theme_use,
    theme_args = theme_args
  )
  values <- plot_dat[[value_col]]
  if (nrow(plot_dat) == 0L || all(is.na(values))) {
    return(spatial_empty_plot(
      "No values available for plotting",
      title = title,
      theme_use = theme_use,
      theme_args = theme_args,
      image_info = if (isTRUE(overlay_image)) image_info else NULL,
      image.alpha = image.alpha
    ))
  }
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = .data$x, y = .data$y))
  if (isTRUE(overlay_image) && !is.null(image_info)) {
    p <- p +
      ggplot2::annotation_raster(
        spatial_dim_raster(image_info$image, image.alpha),
        xmin = image_info$xmin %||% 0,
        xmax = image_info$width,
        ymin = image_info$ymin %||% 0,
        ymax = image_info$height
      )
  }

  if (is.numeric(values)) {
    cols <- spatial_palette_colors(
      type = "continuous",
      palette = palette %||% "Spectral",
      palcolor = palcolor
    )
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[[value_col]]),
        size = pt.size,
        alpha = pt.alpha,
        position = position
      ) +
      spatial_dim_continuous_scale(
        values,
        aesthetic = "color",
        colors = cols,
        lower_quantile = lower_quantile,
        upper_quantile = upper_quantile,
        lower_cutoff = lower_cutoff,
        upper_cutoff = upper_cutoff
      )
  } else {
    lvls <- levels(spatial_plot_factor(values))
    cols <- spatial_palette_colors(
      lvls,
      palette = palette %||% "Chinese",
      palcolor = palcolor
    )
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(fill = .data[[value_col]]),
        shape = 21,
        color = bg_color,
        stroke = stroke,
        size = pt.size,
        alpha = pt.alpha,
        position = position
      ) +
      ggplot2::scale_fill_manual(
        values = cols,
        na.value = "grey80",
        drop = drop,
        guide = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))
      )
  }

  p <- p +
    theme_obj +
    ggplot2::labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme(
      legend.position = legend.position,
      legend.direction = legend.direction
    )
  if (is.numeric(values)) {
    p <- p +
      ggplot2::labs(color = legend.title) +
      ggplot2::guides(colour = spatial_colorbar_guide(legend.direction))
  } else {
    p <- p + ggplot2::labs(fill = legend.title)
  }

  if (isTRUE(flip.y)) {
    p <- p + ggplot2::scale_y_reverse()
  }
  if (isTRUE(crop)) {
    limits <- spatial_crop_limits(plot_dat$x, plot_dat$y)
    p <- p +
      ggplot2::coord_equal(
        xlim = limits$xlim,
        ylim = limits$ylim,
        expand = FALSE
      )
  } else {
    p <- p + ggplot2::coord_equal(expand = FALSE)
  }
  if (!identical(split.by, ".split")) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(!!rlang::sym(split.by)))
  }
  p
}

spatial_dim_continuous_scale <- function(
  values,
  aesthetic = c("color", "fill"),
  colors,
  lower_quantile = 0,
  upper_quantile = 1,
  lower_cutoff = NULL,
  upper_cutoff = NULL
) {
  aesthetic <- match.arg(aesthetic)
  if (any(is.infinite(values))) {
    log_message(
      "Continuous spatial values cannot be infinite",
      message_type = "error"
    )
  }
  for (cutoff in list(lower_cutoff, upper_cutoff)) {
    if (
      !is.null(cutoff) &&
        (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff))
    ) {
      log_message(
        "Continuous cutoffs must be finite numeric scalars",
        message_type = "error"
      )
    }
  }
  quantiles <- c(lower_quantile %||% 0, upper_quantile %||% 1)
  if (
    !is.numeric(quantiles) ||
      length(quantiles) != 2L ||
      any(!is.finite(quantiles)) ||
      any(quantiles < 0 | quantiles > 1) ||
      quantiles[1L] > quantiles[2L]
  ) {
    log_message(
      "Quantiles must satisfy 0 <= lower_quantile <= upper_quantile <= 1",
      message_type = "error"
    )
  }
  finite <- values[is.finite(values)]
  limits <- NULL
  breaks <- ggplot2::waiver()
  if (
    length(finite) > 0L || (!is.null(lower_cutoff) && !is.null(upper_cutoff))
  ) {
    min_v <- lower_cutoff %||%
      stats::quantile(finite, probs = quantiles[1L], na.rm = TRUE)
    max_v <- upper_cutoff %||%
      stats::quantile(finite, probs = quantiles[2L], na.rm = TRUE)
    if (min_v > max_v) {
      log_message(
        "The lower continuous limit must not exceed the upper limit",
        message_type = "error"
      )
    }
    if (min_v < max_v) limits <- unname(c(min_v, max_v))
  }
  if (is.null(limits) && length(unique(finite)) == 1L) {
    center <- unique(finite)
    span <- max(abs(center) * 0.1, 0.5)
    limits <- center + c(-span, span)
    breaks <- center
  }
  scale_fun <- if (identical(aesthetic, "color")) {
    ggplot2::scale_color_gradientn
  } else {
    ggplot2::scale_fill_gradientn
  }
  scale_fun(
    colors = colors,
    na.value = "grey80",
    limits = limits,
    breaks = breaks,
    oob = scales::squish
  )
}

spatial_dim_raster <- function(image, alpha = 1) {
  alpha <- max(min(alpha, 1), 0)
  if (alpha < 1) {
    image <- image * alpha + (1 - alpha)
  }
  as.raster(image)
}

spatial_dim_pick_col <- function(x, candidates) {
  nm <- colnames(x)
  hit <- candidates[tolower(candidates) %in% tolower(nm)][1L]
  if (is.na(hit)) {
    log_message(
      "Unable to resolve spatial coordinate columns from {.val {colnames(x)}}",
      message_type = "error"
    )
  }
  nm[match(tolower(hit), tolower(nm))]
}
