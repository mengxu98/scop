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
#'   Multiple genes and other Signac layouts retain their usual tracks.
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
  args <- c(list(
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
  ), dots)
  draw <- get_namespace_fun("Signac", "CoveragePlot")
  log_message(
    "Drawing ATAC coverage plot for {.val {region}}",
    verbose = verbose
  )
  if (is.null(group.by) || length(region) != 1L || !is.null(dots$split.by) ||
      isTRUE(dots$split.assays)) {
    return(do.call(draw, args))
  }

  expr_assay <- dots$expression.assay %||% "RNA"
  expr_layer <- dots$expression.slot %||% "data"
  feature <- dots$features %||% if (is.character(region)) region
  picked <- is.character(feature) && length(feature) == 1L &&
    !is.na(feature) && length(expr_layer) == 1L && expr_layer %in% c("data", "counts") &&
    length(expr_assay) == 1L && expr_assay %in% SeuratObject::Assays(srt) &&
    !inherits(srt[[expr_assay]], "ChromatinAssay") &&
    feature %in% rownames(srt[[expr_assay]])
  detected <- NULL
  if (picked) {
    available <- SeuratObject::Layers(srt[[expr_assay]])
    if (is.null(dots$expression.slot) && !expr_layer %in% available) {
      expr_layer <- "counts"
    }
    if (expr_layer %in% available) {
      mat <- SeuratObject::LayerData(
        srt, assay = expr_assay, layer = expr_layer, features = feature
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
  if (!is.null(detected)) args$features <- NULL
  plot <- do.call(draw, args)
  compact <- is.null(dots$heights) && !isTRUE(tile) && is.null(ranges) &&
    is.null(dots$bigwig) && !isTRUE(dots$show.bulk)
  grouped <- coverage_track_summary(
    plot, detected, srt[[group.by, drop = TRUE]], rownames(srt[[]]),
    feature, palette, palcolor, compact
  )
  if (is.null(grouped)) {
    if (!is.null(detected) && !is.null(requested$features)) {
      return(do.call(draw, requested))
    }
    return(plot)
  }
  grouped
}

coverage_track_summary <- function(plot, detected, groups, cells, feature, palette, palcolor, compact) {
  wrapped <- inherits(plot, "patchwork") && length(plot) == 1L
  stack <- if (wrapped) plot[[1L]] else plot
  layout <- if (inherits(stack, "patchwork")) stack$patches$layout else NULL
  if (!is.null(layout) && !identical(as.integer(layout$ncol), 1L)) return(NULL)
  n <- if (inherits(stack, "patchwork")) length(stack) else 1L
  tracks <- if (inherits(stack, "patchwork")) lapply(seq_len(n), function(i) stack[[i]]) else list(stack)
  coverage <- tracks[[1L]]
  data <- coverage$data
  if (!is.data.frame(data) || !all(c("group", "position", "coverage") %in% names(data))) return(NULL)
  group <- as.character(data$group)
  shown <- if (is.factor(data$group)) levels(droplevels(data$group)) else unique(group)
  shown <- shown[!is.na(shown)]
  if (!length(shown)) return(NULL)
  colors <- palette_colors(shown, palette = palette, palcolor = palcolor)
  tracks[[1L]] <- suppressMessages(coverage + ggplot2::scale_fill_manual(values = colors))
  if (is.null(detected)) {
    if (inherits(stack, "patchwork")) {
      stack[[1L]] <- tracks[[1L]]
    } else {
      stack <- tracks[[1L]]
    }
    if (!wrapped) return(stack)
    plot[[1L]] <- stack
    return(plot)
  }
  ids <- match(names(detected), cells)
  matched <- factor(as.character(groups[ids]), levels = shown)
  if (any(table(matched) == 0L)) return(NULL)
  rate <- data.frame(
    group = factor(shown, levels = shown),
    detected = 100 * as.numeric(tapply(detected, matched, mean)),
    y = 0.5
  )
  spacing <- grid::unit(1.4, "mm")
  track_theme <- ggplot2::theme(
    axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(angle = 0, hjust = 1),
    panel.spacing.y = spacing
  )
  tracks <- lapply(tracks, function(p) p + track_theme)
  tracks[[1L]] <- tracks[[1L]] + ggplot2::labs(y = "ATAC") +
    ggplot2::theme(
      legend.position = "none", strip.background = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0)
    )
  rna <- ggplot2::ggplot(rate, ggplot2::aes(y = .data$y, color = .data$group)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = 100, yend = .data$y), color = "#EDF0F3", linewidth = 2.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$detected, yend = .data$y), linewidth = 2.3) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.0f%%", .data$detected)),
      x = 108, hjust = 0, color = "#546476", size = 3
    ) +
    ggplot2::facet_wrap(ggplot2::vars(group), ncol = 1) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::coord_cartesian(xlim = c(0, 140), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(title = paste0(feature, " RNA detected")) +
    ggplot2::theme_void() + ggplot2::theme(
      legend.position = "none", strip.text = ggplot2::element_blank(), panel.spacing.y = spacing,
      plot.title = ggplot2::element_text(size = 9)
    )
  heights <- layout$heights
  if (compact && is.numeric(heights) && length(heights) == n && n > 1L) {
    heights[-1L] <- 0.65 * heights[-1L]
  }
  right <- c(list(rna), rep(list(patchwork::plot_spacer()), n - 1L))
  patchwork::wrap_plots(as.vector(rbind(tracks, right)), ncol = 2, widths = c(5, 1.4), heights = heights)
}
