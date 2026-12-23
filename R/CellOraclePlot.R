#' @title Plot stored CellOracle results
#'
#' @description
#' Display official CellOracle displacements, grid flow, predicted expression
#' changes or a cluster-specific regulatory network without rerunning Python.
#' @md
#' @param object A Seurat object returned by [RunCellOracle()].
#' @param tool_name Result name in `object@tools`.
#' @param plot_type One of `"quiver"`, `"flow"`, `"effect"`, or `"network"`.
#' @param randomized Show the official randomized displacement reference in
#' quiver/flow plots. This is not an independent biological replicate.
#' @param arrow_scale Positive multiplier of stored displacements in embedding
#' units. This is a display parameter, not matplotlib's inverse `scale` argument.
#' @param pt.size Background cell point size.
#' @param pt.alpha Background cell opacity.
#' @param top_n Number of genes in effect plots or edges in network plots.
#' @param cluster Cluster name required for network plots when multiple networks
#' are stored. Networks are never silently pooled across clusters.
#' @param theme_use Theme function or function name.
#' @param theme_args Named list of arguments passed to the theme function.
#' @param palette,palcolor Palette and optional colors passed to
#' [thisplot::plot_stat()] for effect bars and used for network node types.
#' @return A ggplot object. Flow plots apply the stored upstream `mass_filter`
#' (`TRUE` means excluded), without smoothing or resampling. Effect bars display
#' mean absolute `delta_X` across cells, not fold changes or p-values. Network
#' arrow widths reflect absolute upstream coefficients, not activation/repression.
#' @details
#' The effect example uses constructed stored predictions to demonstrate
#' plotting without running a perturbation model. Effect bars use
#' [thisplot::plot_stat()] with the stored values.
#' @seealso [RunCellOracle()], [thisplot::plot_stat()]
#' @export
#' @examples
#' demo <- Seurat::CreateSeuratObject(
#'   counts = matrix(
#'     c(3, 1, 0, 2, 1, 4), nrow = 3,
#'     dimnames = list(c("GeneA", "GeneB", "GeneC"), c("Cell1", "Cell2"))
#'   )
#' )
#' demo@tools$CellOracle <- list(gene_effect = data.frame(
#'   gene = c("GeneA", "GeneB", "GeneC"),
#'   mean_delta = c(-0.4, 0.8, 0.1),
#'   mean_abs_delta = c(0.6, 0.8, 0.2)
#' ))
#' CellOraclePlot(demo, plot_type = "effect")
CellOraclePlot <- function(
  object,
  tool_name = "CellOracle",
  plot_type = c("quiver", "flow", "effect", "network"),
  randomized = FALSE,
  arrow_scale = 1,
  pt.size = 0.5,
  pt.alpha = 0.4,
  top_n = 20L,
  cluster = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  palette = "Chinese",
  palcolor = NULL
) {
  plot_type <- match.arg(plot_type)
  if (!inherits(object, "Seurat") || !tool_name %in% names(object@tools)) {
    log_message("Cannot find stored CellOracle results", message_type = "error")
  }
  result <- object@tools[[tool_name]]
  if (
    !is.numeric(arrow_scale) ||
      length(arrow_scale) != 1L ||
      !is.finite(arrow_scale) ||
      arrow_scale <= 0 ||
      !is.numeric(top_n) ||
      length(top_n) != 1L ||
      !is.finite(top_n) ||
      top_n < 1 ||
      top_n != as.integer(top_n)
  ) {
    log_message(
      "{.arg arrow_scale} must be positive and {.arg top_n} a positive integer",
      message_type = "error"
    )
  }
  if (
    !is.logical(randomized) || length(randomized) != 1L || is.na(randomized)
  ) {
    log_message(
      "{.arg randomized} must be TRUE or FALSE",
      message_type = "error"
    )
  }
  if (plot_type == "network") {
    networks <- result$filtered_links
    cluster <- cluster %||%
      if (length(networks) == 1L) names(networks) else NULL
    if (length(cluster) != 1L || !cluster %in% names(networks)) {
      log_message(
        "Select one {.arg cluster} from the saved CellOracle networks",
        message_type = "error"
      )
    }
    edges <- networks[[cluster]]
    if (!nrow(edges)) {
      log_message(
        "The selected network has no filtered edges",
        message_type = "error"
      )
    }
    edges <- utils::head(edges[order(-edges$coef_abs), , drop = FALSE], top_n)
    genes <- unique(c(as.character(edges$source), as.character(edges$target)))
    theta <- 2 * pi * seq_along(genes) / length(genes) + pi / 4
    types <- c("TF", "gene")
    nodes <- data.frame(
      x = cos(theta),
      y = sin(theta),
      gene = genes,
      node_type = ifelse(genes %in% edges$source, "TF", "gene"),
      row.names = genes
    )
    edges$x <- nodes[edges$source, "x"]
    edges$y <- nodes[edges$source, "y"]
    edges$xend <- nodes[edges$target, "x"]
    edges$yend <- nodes[edges$target, "y"]
    dx <- edges$xend - edges$x
    dy <- edges$yend - edges$y
    distance <- sqrt(dx^2 + dy^2)
    tip_padding <- ifelse(edges$target %in% edges$source, 0.07, 0.05)
    trim <- ifelse(distance > 0, pmin(tip_padding / distance, 1 / 3), 0)
    arcs <- transform(edges, xend = xend - dx * trim, yend = yend - dy * trim)
    # Keep directed edges separately: a net-flow matrix would cancel reciprocal regulation.
    plot <- ggplot2::ggplot(edges, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_curve(
        data = arcs,
        ggplot2::aes(
          xend = .data$xend,
          yend = .data$yend,
          linewidth = .data$coef_abs
        ),
        curvature = 0.15,
        colour = "#657581",
        alpha = 0.7,
        arrow = grid::arrow(
          length = grid::unit(1.22, "mm"),
          angle = 23,
          type = "closed"
        )
      ) +
      ggplot2::geom_point(
        data = nodes,
        ggplot2::aes(
          fill = .data$node_type,
          shape = .data$node_type,
          size = .data$node_type
        ),
        colour = "#273440",
        stroke = 0.35
      ) +
      ggplot2::scale_fill_manual(
        name = "Node type",
        breaks = types,
        values = palette_colors(
          types,
          palette = palette,
          palcolor = palcolor,
          type = "discrete"
        )
      ) +
      ggplot2::scale_shape_manual(
        name = "Node type",
        breaks = types,
        values = c(TF = 23, gene = 21)
      ) +
      ggplot2::scale_size_manual(
        values = c(TF = 4.6, gene = 3.3),
        guide = "none"
      ) +
      ggrepel::geom_text_repel(
        data = nodes,
        ggplot2::aes(
          label = .data$gene,
          fontface = ifelse(.data$node_type == "TF", "bold", "plain")
        ),
        size = 3.7,
        colour = "#24313A",
        seed = 1234,
        max.overlaps = Inf,
        min.segment.length = 0.12,
        nudge_x = 0.11 * nodes$x,
        nudge_y = 0.11 * nodes$y
      ) +
      ggplot2::scale_linewidth_continuous(
        range = c(0.25, 0.80),
        breaks = scales::breaks_extended(n = 3L),
        name = "Absolute coefficient"
      ) +
      ggplot2::coord_equal(clip = "off") +
      ggplot2::labs(x = NULL, y = NULL)
    return(
      plot +
        apply_plot_theme(theme_use, theme_args) +
        ggplot2::theme(
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          axis.line = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank(),
          panel.border = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(8, 12, 8, 12, "mm"),
          legend.position = "right"
        )
    )
  }
  if (plot_type == "effect") {
    data <- result$gene_effect
    data <- utils::head(
      data[order(-data$mean_abs_delta), , drop = FALSE],
      top_n
    )
    return(thisplot::plot_stat(
      meta.data = data,
      stat.by = "gene",
      value.by = "mean_abs_delta",
      stat_type = "value",
      plot_type = "bar",
      rank.by = "value",
      flip = TRUE,
      palette = palette,
      palcolor = palcolor,
      xlab = NULL,
      ylab = "Mean absolute predicted expression change",
      legend.position = "none",
      theme_use = theme_use,
      theme_args = theme_args
    ))
  } else {
    cells <- result$cell_shift
    vectors <- if (plot_type == "quiver") {
      cells
    } else {
      result$grid_flow[!result$grid_flow$filtered, , drop = FALSE]
    }
    vectors$xend <- vectors$x +
      arrow_scale * vectors[[if (randomized) "dx_random" else "dx"]]
    vectors$yend <- vectors$y +
      arrow_scale * vectors[[if (randomized) "dy_random" else "dy"]]
    plot <- ggplot2::ggplot(cells, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_point(color = "grey65", size = pt.size, alpha = pt.alpha) +
      ggplot2::geom_segment(
        data = vectors,
        ggplot2::aes(xend = .data$xend, yend = .data$yend),
        arrow = grid::arrow(length = grid::unit(0.06, "inches")),
        linewidth = 0.25
      ) +
      ggplot2::coord_equal() +
      ggplot2::labs(
        x = "Embedding 1",
        y = "Embedding 2",
        title = if (randomized) {
          "CellOracle randomized reference"
        } else {
          "CellOracle predicted shift"
        }
      )
  }
  plot + do.call(match.fun(theme_use), theme_args)
}
