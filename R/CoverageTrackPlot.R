#' @title Coverage track plot for ATAC data
#'
#' @description
#' Plot Signac accessibility tracks with scop colors and an optional matched RNA summary.
#'
#' @md
#' @inheritParams CellDimPlot
#' @param region Genomic region passed to `Signac::CoveragePlot`.
#' @param assay ATAC assay used for plotting.
#' @param extend.upstream,extend.downstream Distance to extend around the region.
#' @param annotation,peaks,links Whether to show gene annotation, peaks and links.
#' @param tile Whether to show fragment tiles in the coverage plot.
#' @param ranges Optional genomic ranges added as external tracks.
#' @param ranges.group.by Optional grouping variable used for `ranges`.
#' @param region.highlight Optional genomic ranges highlighted in the locus panel.
#' @param verbose Whether to print progress messages.
#' @param ... Arguments passed to `Signac::CoveragePlot`. With `group.by`, a
#'   single gene supplied in `features` or as the `region` symbol adds a right
#'   track showing the percentage of those same cells with positive RNA
#'   expression. `expression.assay` and `expression.slot` select the RNA layer.
#'   A single visible peak–gene link uses a neutral arc without a score legend.
#'   Multiple links retain their score scale. Multiple genes and other Signac
#'   layouts retain their usual tracks.
#' @return A coverage plot object.
#' @export
#' @examples
#' \dontrun{
#' data("pbmcmultiome_sub", package = "scop")
#' # Coverage plotting requires an ATAC object with valid fragment information.
#' CoverageTrackPlot(
#'   pbmcmultiome_sub,
#'   region = rownames(pbmcmultiome_sub[["peaks"]])[1],
#'   assay = "peaks",
#'   group.by = "CellType"
#' )
#' }
CoverageTrackPlot <- function(
  object,
  region,
  assay = NULL,
  group.by = NULL,
  palette = "Chinese",
  palcolor = NULL,
  extend.upstream = 1000,
  extend.downstream = 1000,
  annotation = TRUE,
  peaks = TRUE,
  links = FALSE,
  tile = FALSE,
  ranges = NULL,
  ranges.group.by = NULL,
  region.highlight = NULL,
  verbose = TRUE,
  srt = NULL,
  ...
) {
  check_r("Signac", verbose = FALSE)

  srt <- resolve_deprecated_srt(object, srt, missing(object))
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (!inherits(srt[[assay]], "ChromatinAssay")) {
    log_message(
      "{.arg assay} must refer to a {.cls ChromatinAssay}",
      message_type = "error"
    )
  }

  dots <- list(...)
  args <- c(
    list(
      object = srt,
      region = region,
      assay = assay,
      group.by = group.by,
      extend.upstream = extend.upstream,
      extend.downstream = extend.downstream,
      annotation = annotation,
      peaks = peaks,
      links = links,
      tile = tile,
      ranges = ranges,
      ranges.group.by = ranges.group.by,
      region.highlight = region.highlight
    ),
    dots
  )
  draw <- get_namespace_fun("Signac", "CoveragePlot")
  log_message(
    "Drawing ATAC coverage plot for {.val {region}}",
    verbose = verbose
  )
  if (
    is.null(group.by) ||
      length(region) != 1L ||
      !is.null(dots$split.by) ||
      isTRUE(dots$split.assays)
  ) {
    return(do.call(draw, args))
  }

  expr_assay <- dots$expression.assay %||% "RNA"
  expr_layer <- dots$expression.slot %||% "data"
  feature <- dots$features %||% if (is.character(region)) region
  picked <- is.character(feature) &&
    length(feature) == 1L &&
    !is.na(feature) &&
    length(expr_layer) == 1L &&
    expr_layer %in% c("data", "counts") &&
    length(expr_assay) == 1L &&
    expr_assay %in% SeuratObject::Assays(srt) &&
    !inherits(srt[[expr_assay]], "ChromatinAssay") &&
    feature %in% rownames(srt[[expr_assay]])
  detected <- NULL
  if (picked) {
    has_expr_layer <- function(lyr) {
      if (inherits(srt[[expr_assay]], "StdAssay")) {
        length(SeuratObject::Layers(srt[[expr_assay]], search = lyr)) > 0L
      } else {
        lyr %in% SeuratObject::Layers(srt[[expr_assay]])
      }
    }
    if (is.null(dots$expression.slot) && !has_expr_layer(expr_layer)) {
      expr_layer <- "counts"
    }
    if (has_expr_layer(expr_layer)) {
      mat <- GetAssayData5(
        srt,
        assay = expr_assay,
        layer = expr_layer,
        features = feature
      )
      cells <- intersect(dots$cells %||% colnames(srt), colnames(srt[[assay]]))
      if (length(cells) && all(cells %in% colnames(mat))) {
        values <- as.numeric(mat[feature, cells, drop = TRUE])
        if (all(is.finite(values) & values >= 0)) {
          detected <- stats::setNames(values > 0, cells)
        }
      }
    }
  }
  requested <- args
  if (!is.null(detected)) {
    args$features <- NULL
  }
  plot <- do.call(draw, args)
  compact <- is.null(dots$heights) &&
    !isTRUE(tile) &&
    is.null(ranges) &&
    is.null(dots$bigwig) &&
    !isTRUE(dots$show.bulk)
  grouped <- coverage_track_summary(
    plot,
    detected,
    srt[[group.by, drop = TRUE]],
    rownames(srt[[]]),
    feature,
    palette,
    palcolor,
    compact
  )
  if (is.null(grouped)) {
    if (!is.null(detected) && !is.null(requested$features)) {
      return(do.call(draw, requested))
    }
    return(plot)
  }
  grouped
}

coverage_track_summary <- function(
  plot,
  detected,
  groups,
  cells,
  feature,
  palette,
  palcolor,
  compact
) {
  wrapped <- inherits(plot, "patchwork") && length(plot) == 1L
  stack <- if (wrapped) plot[[1L]] else plot
  layout <- if (inherits(stack, "patchwork")) stack$patches$layout else NULL
  if (!is.null(layout) && !identical(as.integer(layout$ncol), 1L)) {
    return(NULL)
  }
  n <- if (inherits(stack, "patchwork")) length(stack) else 1L
  tracks <- if (inherits(stack, "patchwork")) {
    lapply(seq_len(n), function(i) stack[[i]])
  } else {
    list(stack)
  }
  coverage <- tracks[[1L]]
  data <- coverage$data
  if (
    !is.data.frame(data) ||
      !all(c("group", "position", "coverage") %in% names(data))
  ) {
    return(NULL)
  }
  group <- as.character(data$group)
  shown <- if (is.factor(data$group)) {
    levels(droplevels(data$group))
  } else {
    unique(group)
  }
  shown <- shown[!is.na(shown)]
  if (!length(shown)) {
    return(NULL)
  }
  colors <- palette_colors(shown, palette = palette, palcolor = palcolor)
  tracks[[1L]] <- suppressMessages(
    coverage + ggplot2::scale_fill_manual(values = colors)
  )
  if (is.null(detected)) {
    if (inherits(stack, "patchwork")) {
      stack[[1L]] <- tracks[[1L]]
    } else {
      stack <- tracks[[1L]]
    }
    if (!wrapped) {
      return(stack)
    }
    plot[[1L]] <- stack
    return(plot)
  }
  ids <- match(names(detected), cells)
  matched <- factor(as.character(groups[ids]), levels = shown)
  if (any(table(matched) == 0L)) {
    return(NULL)
  }
  rate <- data.frame(
    group = factor(shown, levels = shown),
    detected = 100 * as.numeric(tapply(detected, matched, mean)),
    y = 0.5
  )
  single_link <- vapply(
    tracks,
    function(p) {
      d <- p$data
      identical(p$labels$y, "Links") &&
        is.data.frame(d) &&
        nrow(d) == 3L &&
        all(c("x", "y", "score", "group") %in% names(d)) &&
        length(unique(d$group)) == 1L
    },
    logical(1)
  )
  ink <- "#565C61"
  for (i in which(vapply(
    tracks,
    function(p) identical(p$labels$y, "Genes"),
    logical(1)
  ))) {
    tracks[[i]] <- suppressMessages(
      tracks[[i]] +
        ggplot2::scale_color_manual(
          values = stats::setNames(rep(ink, 3L), c("+", "-", "*")),
          guide = "none"
        )
    )
  }
  for (i in which(single_link)) {
    p <- tracks[[i]]
    p$layers <- Filter(
      function(layer) !inherits(layer$geom, "GeomHline"),
      p$layers
    )
    p$layers <- lapply(p$layers, function(layer) {
      ggplot2::ggproto(
        NULL,
        layer,
        aes_params = utils::modifyList(
          layer$aes_params,
          list(linewidth = 0.42)
        )
      )
    })
    tracks[[i]] <- suppressMessages(
      p +
        ggplot2::scale_color_gradient(low = ink, high = ink, guide = "none") +
        ggplot2::scale_y_continuous(
          expand = ggplot2::expansion(mult = c(0.16, 0.04))
        )
    )
  }
  spacing <- grid::unit(if (compact) 0.8 else 1.4, "mm")
  track_theme <- ggplot2::theme(
    axis.line.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(angle = 0, hjust = 1),
    panel.spacing.y = spacing
  )
  if (compact) {
    track_theme <- track_theme +
      ggplot2::theme(plot.margin = ggplot2::margin(1.2, 2.5, 1.2, 2.5, "pt"))
  }
  tracks <- lapply(tracks, function(p) p + track_theme)
  tracks[[1L]] <- tracks[[1L]] +
    ggplot2::labs(y = "ATAC") +
    ggplot2::theme(
      legend.position = "none",
      strip.background = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0)
    )
  rna <- ggplot2::ggplot(rate, ggplot2::aes(y = .data$y, color = .data$group)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = 100, yend = .data$y),
      color = "#EDF0F3",
      linewidth = 2.3
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = .data$detected, yend = .data$y),
      linewidth = 2.3
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.0f%%", .data$detected)),
      x = 108,
      hjust = 0,
      color = "#546476",
      size = 3
    ) +
    ggplot2::facet_wrap(ggplot2::vars(group), ncol = 1) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::coord_cartesian(xlim = c(0, 140), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(title = paste0(feature, " RNA detected")) +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_blank(),
      panel.spacing.y = spacing,
      plot.title = ggplot2::element_text(size = 9),
      plot.margin = if (compact) ggplot2::margin(1.2, 3, 1.2, 2, "pt") else NULL
    )
  heights <- layout$heights
  if (compact && is.numeric(heights) && length(heights) == n && n > 1L) {
    heights[-1L] <- 0.5 * heights[-1L]
    heights[single_link] <- 0.72 * heights[single_link]
  }
  if (compact) {
    tracks[[n]] <- tracks[[n]] +
      ggplot2::theme(
        axis.line.x.bottom = ggplot2::element_line(
          colour = ink,
          linewidth = 0.35
        )
      )
  }
  right <- c(list(rna), rep(list(patchwork::plot_spacer()), n - 1L))
  patchwork::wrap_plots(
    as.vector(rbind(tracks, right)),
    ncol = 2,
    widths = if (compact) c(5, 1.22) else c(5, 1.4),
    heights = heights
  )
}
