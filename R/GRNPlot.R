#' @title Plot a gene regulatory network
#'
#' @md
#' @inheritParams GetGRN
#' @param type `"network"` for edges, `"layered"` for native chains,
#'   `"overlap"` for shared edges, and `"genomic"` for genomic peak tracks.
#' @param top_n Maximum edges or chains to show per result. `Inf` shows all.
#' @param layout `"auto"`, `"star"`, `"hub"`, `"tripartite"`, `"kk"`, or `"fr"`.
#' @param label_nodes Show node labels.
#' @param compare Another GRN result or a named list of results for `"overlap"`.
#' @param compare_group One group per comparison, or a single group for all.
#'   Defaults to `group`.
#' @param title Network title, omitted by default.
#' @param method Optional GRN visualization backend. `NULL` plots a stored
#'   [RunGRN()] `GRNResult` when present, or auto-detects a specialized GRN
#'   result in `object@tools` (`"SCENIC"`, `"SCENICPlus"`, `"Dorothea"`,
#'   `"CellOracle"`, `"scTenifoldKnk"`, `"scTenifoldNet"`). Supplying `method`
#'   explicitly dispatches to [SCENICPlot()], [SCENICPlusPlot()],
#'   [DorotheaPlot()], [CellOraclePlot()], [scTenifoldKnkPlot()], or
#'   [scTenifoldNetPlot()].
#' @param plot_type Optional plot type for unified hub usage. For generic
#'   `GRNResult` views this is an alias for `type`; for specialized `method`
#'   backends it is forwarded as `plot_type` to the downstream plotting
#'   function.
#' @param ... Additional method-specific arguments forwarded to downstream GRN
#'   plotting functions when dispatching by `method`.
#' @param object A `GRNResult` or a Seurat object containing one (or a
#'   specialized GRN tool result in `object@tools`). With
#'   `type = "genomic"`, also a data frame with character columns `TF`,
#'   `Region` (`chromosome:start-end` or `chromosome-start-end`) and `Gene`, and optional numeric
#'   `triplet_rank` (smaller ranks first).
#' @return A ggplot object. For the network view, the `size` attribute
#'   holds the recommended export width, height, and units.
#' @details
#' Genomic tracks preserve source interval coordinates and group paths by
#' chromosome and target gene without estimating TF or target positions.
#' Purple and red lines distinguish the two link layers, not regulation signs
#' or scores. The dotted guides mark peak midpoints. To zoom, subset the chains
#' before plotting. Use `top_n = Inf` for all chains.
#'
#' Export with `thisplot::plot_autosize(p, save = 'network.png',
#' base_size = NULL, label_autosize = FALSE)` for automatic sizing,
#' or supply explicit width, height, and units to `ggplot2::ggsave()`.
#' @seealso [RunGRN()], [GetGRN()], [SCENICPlot()], [SCENICPlusPlot()],
#'   [DorotheaPlot()], [CellOraclePlot()], [scTenifoldKnkPlot()],
#'   [scTenifoldNetPlot()]
#' @export
GRNPlot <- function(
  object,
  group = NULL,
  layer = "tf_gene",
  type = c("network", "layered", "overlap", "genomic"),
  top_n = 100,
  layout = "auto",
  label_nodes = TRUE,
  compare = NULL,
  compare_group = NULL,
  tool_name = NULL,
  title = NULL,
  method = NULL,
  plot_type = NULL,
  ...
) {
  dots <- list(...)
  resolved <- grn_plot_resolve_method(
    object = object,
    method = method,
    tool_name = tool_name
  )
  resolved_method <- resolved$method
  if (is.null(tool_name) && !is.null(resolved$tool_name)) {
    tool_name <- resolved$tool_name
  }
  if (!identical(resolved_method, "GRN")) {
    unsupported <- c(
      if (!missing(type)) "type",
      if (!missing(layout)) "layout",
      if (!missing(label_nodes)) "label_nodes",
      if (!is.null(compare)) "compare",
      if (!is.null(compare_group)) "compare_group"
    )
    grn_plot_reject_unsupported(resolved_method, unsupported)
    return(grn_plot_dispatch_method(
      object = object,
      method = resolved_method,
      plot_type = plot_type,
      group = group,
      top_n = if (missing(top_n)) NULL else top_n,
      tool_name = tool_name,
      title = title,
      dots = dots
    ))
  }
  if (!is.null(plot_type)) {
    if (!missing(type) && !identical(type, plot_type)) {
      log_message(
        "Conflicting {.arg type} ({.val {type}}) and {.arg plot_type} ({.val {plot_type}})",
        message_type = "error"
      )
    }
    type <- plot_type
  }
  type <- match.arg(type)
  if (
    !is.numeric(top_n) ||
      length(top_n) != 1L ||
      is.na(top_n) ||
      top_n < 1 ||
      (!is.infinite(top_n) &&
        (top_n != floor(top_n) || top_n > .Machine$integer.max))
  ) {
    stop("`top_n` must be a positive integer or Inf.", call. = FALSE)
  }
  if (
    !is.logical(label_nodes) || length(label_nodes) != 1L || is.na(label_nodes)
  ) {
    stop("`label_nodes` must be TRUE or FALSE.", call. = FALSE)
  }
  if (
    !is.character(layout) ||
      length(layout) != 1L ||
      !layout %in% c("auto", "star", "hub", "tripartite", "kk", "fr")
  ) {
    stop(
      "`layout` must be auto, star, hub, tripartite, kk or fr.",
      call. = FALSE
    )
  }
  if (identical(type, "genomic") && is.data.frame(object)) {
    if (
      !is.null(group) ||
        !is.null(tool_name) ||
        !is.null(compare) ||
        !is.null(compare_group)
    ) {
      stop(
        "Group, tool and comparison arguments do not apply to a chain table.",
        call. = FALSE
      )
    }
    if (
      anyDuplicated(names(object)) ||
        !all(c("TF", "Region", "Gene") %in% names(object))
    ) {
      stop("A chain table must contain TF, Region and Gene.", call. = FALSE)
    }
    if (
      nrow(object) > top_n &&
        (!is.numeric(object$triplet_rank) ||
          any(!is.finite(object$triplet_rank)))
    ) {
      stop(
        "Supply finite numeric triplet_rank or use top_n = Inf.",
        call. = FALSE
      )
    }
    rows <- if (nrow(object) > top_n) {
      grn_plot_order(object, top_n, "triplet_rank", "ascending_score")
    } else {
      seq_len(nrow(object))
    }
    return(grn_plot_genomic(
      object[rows, , drop = FALSE],
      "TF",
      "Region",
      "Gene",
      label_nodes,
      title
    ))
  }
  result <- GetGRN(object, what = "result", tool_name = tool_name)
  group <- grn_select_group(names(result$groups), group)
  if (identical(type, "overlap")) {
    if (is.null(compare)) {
      stop(
        "`compare` must supply at least one GRN result for an overlap plot.",
        call. = FALSE
      )
    }
    comparisons <- if (inherits(compare, c("GRNResult", "Seurat"))) {
      list(compare)
    } else {
      compare
    }
    if (!is.list(comparisons) || !length(comparisons)) {
      stop(
        "`compare` must be a GRN result or a list of results.",
        call. = FALSE
      )
    }
    comparison_results <- lapply(comparisons, function(comparison) {
      comparison_tool <- if (
        inherits(comparison, "Seurat") &&
          inherits(comparison@tools[[tool_name %||% ""]], "GRNResult")
      ) {
        tool_name
      } else {
        NULL
      }
      GetGRN(comparison, what = "result", tool_name = comparison_tool)
    })
    results <- c(list(result), comparison_results)
    labels <- c(result$method, names(comparisons))
    method_names <- vapply(results, `[[`, character(1), "method")
    if (length(labels) != length(results)) {
      labels <- method_names
    }
    missing <- is.na(labels) | !nzchar(labels)
    labels[missing] <- method_names[missing]
    labels <- make.unique(labels)
    if (
      !is.null(compare_group) &&
        (!is.character(compare_group) ||
          !length(compare_group) %in% c(1L, length(comparisons)))
    ) {
      stop(
        "`compare_group` must name one group or one group per comparison result.",
        call. = FALSE
      )
    }
    groups <- c(group, rep_len(compare_group %||% group, length(comparisons)))
    tables <- lapply(seq_along(results), function(i) {
      GetGRN(results[[i]], group = groups[[i]], layer = layer, what = "edges")
    })
    endpoints <- lapply(tables, function(table) {
      list(
        source = grn_plot_node_key(table$source, table$source_type),
        target = grn_plot_node_key(table$target, table$target_type)
      )
    })
    source_universe <- Reduce(
      intersect,
      Map(
        function(table, ids) {
          unique(c(ids$source, ids$target[!table$directed]))
        },
        tables,
        endpoints
      )
    )
    target_universe <- Reduce(
      intersect,
      Map(
        function(table, ids) {
          unique(c(ids$target, ids$source[!table$directed]))
        },
        tables,
        endpoints
      )
    )
    counts <- data.frame(
      method = labels,
      total = integer(length(tables)),
      in_scope = integer(length(tables)),
      shown = integer(length(tables))
    )
    keys <- lapply(seq_along(tables), function(i) {
      table <- tables[[i]]
      source <- endpoints[[i]]$source
      target <- endpoints[[i]]$target
      edge_keys <- grn_plot_edge_key(source, target, table$directed)
      counts$total[[i]] <<- length(unique(edge_keys))
      in_scope <- source %in% source_universe & target %in% target_universe
      in_scope <- in_scope |
        (!table$directed &
          target %in% source_universe &
          source %in% target_universe)
      edge_keys <- edge_keys[in_scope]
      counts$in_scope[[i]] <<- length(unique(edge_keys))
      rank_by <- results[[i]]$groups[[groups[[i]]]]$layer_specs[[
        layer
      ]]$rank_by %||%
        "absolute_score"
      table <- table[in_scope, , drop = FALSE]
      rows <- grn_plot_order(table, top_n, "raw_score", rank_by, edge_keys)
      counts$shown[[i]] <<- length(rows)
      edge_keys[rows]
    })
    overlap <- expand.grid(
      method_1 = labels,
      method_2 = labels,
      stringsAsFactors = FALSE
    )
    overlap$shared_edges <- vapply(
      seq_len(nrow(overlap)),
      function(i) {
        length(intersect(
          keys[[match(overlap$method_1[[i]], labels)]],
          keys[[match(overlap$method_2[[i]], labels)]]
        ))
      },
      integer(1)
    )
    overlap$method_1 <- factor(overlap$method_1, levels = labels)
    overlap$method_2 <- factor(overlap$method_2, levels = rev(labels))
    colors <- palette_colors(type = "continuous", palette = "YlOrRd")
    fills <- scales::gradient_n_pal(colors)(scales::rescale(
      overlap$shared_edges
    ))
    overlap_labels <- transform(
      overlap,
      label_color = vapply(
        fills,
        heatmap_enrichment_contrast_color,
        character(1),
        threshold = 0.18
      )
    )
    plot <- ggplot2::ggplot(
      overlap,
      ggplot2::aes(
        x = .data$method_1,
        y = .data$method_2,
        fill = .data$shared_edges
      )
    ) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
      ggplot2::geom_text(
        data = overlap_labels,
        ggplot2::aes(
          label = .data$shared_edges,
          colour = .data$label_color,
          size = 4
        )
      ) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_size_identity() +
      scenic_gradient_scale(colors, "Shared edges", fill = TRUE) +
      ggplot2::coord_equal(expand = FALSE) +
      ggplot2::labs(title = title, x = NULL, y = NULL) +
      theme_scop() +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "right"
      )
    attr(plot, "grn_data") <- list(
      overlap = overlap,
      counts = counts,
      source_universe = source_universe,
      target_universe = target_universe
    )
    return(plot)
  }
  if (!is.null(compare)) {
    stop("`compare` is used only with type = 'overlap'.", call. = FALSE)
  }
  chains <- NULL
  subtitle <- NULL
  if (type %in% c("layered", "genomic")) {
    chains <- GetGRN(result, group = group, what = "chains")
    descriptor <- result$groups[[group]]$chains
    source_col <- intersect(
      descriptor$source %||% c("regulator", "TF", "tf", "source"),
      colnames(chains)
    )
    target_col <- intersect(
      descriptor$target %||% c("target", "gene"),
      colnames(chains)
    )
    region_col <- descriptor$region %||% "region"
    if (
      !length(source_col) ||
        !length(target_col) ||
        !region_col %in% colnames(chains)
    ) {
      stop(
        "A layered plot requires native chains with regulator, region and target identifiers.",
        call. = FALSE
      )
    }
    score_col <- intersect(
      descriptor$score %||% c("weight", "score", "estimate"),
      colnames(chains)
    )
    all_chains <- chains
    if (length(score_col)) {
      rows <- grn_plot_order(
        chains,
        top_n,
        score_col[[1L]],
        descriptor$rank_by %||% "absolute_score"
      )
      chains <- chains[rows, , drop = FALSE]
    } else if (nrow(chains) > top_n) {
      stop(
        "Native chains need a score column to select `top_n`; use top_n = Inf to display all chains.",
        call. = FALSE
      )
    }
    layers <- lapply(c("tf_region", "region_gene"), function(name) {
      GetGRN(result, group = group, layer = name, what = "edges")
    })
    source <- as.character(chains[[source_col[[1L]]]])
    target <- as.character(chains[[target_col[[1L]]]])
    region <- as.character(chains[[region_col]])
    tf_keys <- grn_plot_pair_key(layers[[1L]]$source, layers[[1L]]$target)
    gene_keys <- grn_plot_pair_key(layers[[2L]]$source, layers[[2L]]$target)
    selected_tf <- grn_plot_pair_key(source, region)
    selected_gene <- grn_plot_pair_key(region, target)
    if (!all(selected_tf %in% tf_keys) || !all(selected_gene %in% gene_keys)) {
      stop(
        "Selected native chains reference edges absent from their native layers.",
        call. = FALSE
      )
    }
    if (identical(type, "genomic")) {
      return(grn_plot_genomic(
        chains,
        source_col[[1L]],
        region_col,
        target_col[[1L]],
        label_nodes,
        title
      ))
    }
    keep_tf <- tf_keys %in% selected_tf
    keep_gene <- gene_keys %in% selected_gene
    common_columns <- Reduce(intersect, lapply(layers, colnames))
    edges <- rbind(
      layers[[1L]][keep_tf, common_columns, drop = FALSE],
      layers[[2L]][keep_gene, common_columns, drop = FALSE]
    )
    subtitle <- sprintf(
      "%s / %s: %d of %d native chains; %d layer edges",
      result$method,
      group,
      nrow(chains),
      nrow(all_chains),
      nrow(edges)
    )
  } else {
    edges <- GetGRN(result, group = group, layer = layer, what = "edges")
    rank_by <- result$groups[[group]]$layer_specs[[layer]]$rank_by %||%
      "absolute_score"
    keys <- NULL
    if (any(!edges$directed)) {
      source <- grn_plot_node_key(edges$source, edges$source_type)
      target <- grn_plot_node_key(edges$target, edges$target_type)
      keys <- grn_plot_edge_key(source, target, edges$directed)
      keys[edges$directed] <- paste0(
        "d",
        which(edges$directed),
        recycle0 = TRUE
      )
    }
    rows <- grn_plot_order(edges, top_n, "raw_score", rank_by, keys)
    edges <- edges[rows, , drop = FALSE]
  }
  layered <- identical(type, "layered")
  plot <- grn_plot_network(edges, layered, layout, label_nodes, title, subtitle)
  view <- attr(plot, "grn_data")
  view$chains <- chains
  view$group <- group
  view$method <- result$method
  view$top_n <- top_n
  attr(plot, "grn_data") <- view
  if (!layered) {
    sized <- thisplot::plot_autosize(
      plot,
      base_size = NULL,
      label_autosize = FALSE
    )
    attr(plot, "size") <- attr(sized, "size", exact = TRUE)
  }
  plot
}

grn_plot_pair_key <- function(first, second) {
  first <- enc2utf8(first)
  paste0(
    nchar(first, type = "bytes"),
    ":",
    first,
    enc2utf8(second),
    recycle0 = TRUE
  )
}

grn_plot_node_key <- function(ids, types, layered = FALSE) {
  types[tolower(types) == "tf"] <- if (layered) "TF" else "gene"
  grn_plot_pair_key(types, ids)
}

grn_plot_edge_key <- function(source, target, directed) {
  if (!length(source)) {
    return(character())
  }
  ids <- sort(unique(c(source, target)), method = "radix")
  swap <- !directed & match(source, ids) > match(target, ids)
  paste0(
    ifelse(directed, "d", "u"),
    grn_plot_pair_key(
      ifelse(swap, target, source),
      ifelse(swap, source, target)
    )
  )
}

grn_plot_order <- function(table, top_n, score, rank_by, keys = NULL) {
  if (!nrow(table) || (is.infinite(top_n) && !anyDuplicated(keys))) {
    return(seq_len(nrow(table)))
  }
  values <- table[[score]]
  if (identical(rank_by, "absolute_score")) {
    values <- abs(values)
  }
  if (!identical(rank_by, "ascending_score")) {
    values <- -values
  }
  rows <- order(values, na.last = TRUE, method = "radix")
  if (!is.null(keys)) {
    rows <- rows[!duplicated(keys[rows])]
  }
  utils::head(rows, top_n)
}

grn_plot_network <- function(
  edges,
  layered,
  layout,
  label_nodes,
  title,
  subtitle
) {
  if (!nrow(edges)) {
    plot <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text",
        x = 0,
        y = 0,
        label = "No edges to display",
        colour = "#828B91"
      ) +
      ggplot2::theme_void() +
      ggplot2::labs(title = title, subtitle = subtitle)
    attr(plot, "grn_data") <- list(edges = edges, nodes = data.frame())
    return(plot)
  }
  node_type <- function(x) {
    x[tolower(x) == "tf"] <- "TF"
    x
  }
  source_types <- node_type(as.character(edges$source_type))
  target_types <- node_type(as.character(edges$target_type))
  edges$from <- grn_plot_node_key(edges$source, source_types, layered)
  edges$to <- grn_plot_node_key(edges$target, target_types, layered)
  nodes <- rbind(
    data.frame(
      name = edges$from,
      label = edges$source,
      node_type = source_types
    ),
    data.frame(name = edges$to, label = edges$target, node_type = target_types)
  )
  nodes <- nodes[order(nodes$node_type != "TF"), , drop = FALSE]
  nodes <- nodes[!duplicated(nodes$name), , drop = FALSE]
  rownames(nodes) <- NULL
  graph_edges <- data.frame(
    from = edges$from,
    to = edges$to,
    weight = abs(edges$raw_score)
  )
  graph_edges$weight[
    !is.finite(graph_edges$weight) | graph_edges$weight <= 0
  ] <- 1
  graph <- igraph::graph_from_data_frame(
    graph_edges,
    directed = any(edges$directed),
    vertices = nodes
  )
  layout <- if (identical(layout, "auto")) {
    if (layered) "tripartite" else "kk"
  } else {
    layout
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(1234)
  xy <- scenic_network_layout(
    graph,
    layout = layout,
    node_type = stats::setNames(nodes$node_type, nodes$name)
  )
  nodes$x <- xy[nodes$name, 1L]
  nodes$y <- xy[nodes$name, 2L]
  edges$x <- nodes$x[match(edges$from, nodes$name)]
  edges$y <- nodes$y[match(edges$from, nodes$name)]
  edges$xend <- nodes$x[match(edges$to, nodes$name)]
  edges$yend <- nodes$y[match(edges$to, nodes$name)]
  distance <- sqrt((edges$xend - edges$x)^2 + (edges$yend - edges$y)^2)
  extent <- max(diff(range(nodes$x)), diff(range(nodes$y)))
  trim <- pmin(0.024 * extent, distance / 3)
  fraction <- ifelse(distance > 0, trim / distance, 0)
  dx <- edges$xend - edges$x
  dy <- edges$yend - edges$y
  edges$xend <- edges$xend - dx * fraction
  edges$yend <- edges$yend - dy * fraction
  edges$x <- edges$x + dx * fraction
  edges$y <- edges$y + dy * fraction
  edges$evidence <- ifelse(
    edges$score_type == "membership",
    "Membership",
    ifelse(
      is.na(edges$sign),
      "Unknown",
      ifelse(
        edges$sign == 0,
        "Zero",
        ifelse(edges$sign > 0, "Positive", "Negative")
      )
    )
  )
  edges$evidence <- factor(
    edges$evidence,
    levels = c("Positive", "Negative", "Zero", "Unknown", "Membership")
  )
  edges$edge_width <- abs(edges$raw_score)
  edges$edge_width[!is.finite(edges$edge_width)] <- 0
  if (length(unique(edges$edge_width)) == 1L) {
    edges$edge_width <- 1
  }
  plot <- ggplot2::ggplot() +
    ggplot2::geom_curve(
      curvature = 0.11,
      angle = 90,
      data = edges[distance > 0 & !edges$directed, , drop = FALSE],
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        colour = .data$evidence,
        linetype = .data$layer,
        linewidth = .data$edge_width
      ),
      alpha = 0.55
    ) +
    ggplot2::geom_curve(
      curvature = 0.11,
      angle = 90,
      data = edges[distance > 0 & edges$directed, , drop = FALSE],
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        colour = .data$evidence,
        linetype = .data$layer,
        linewidth = .data$edge_width
      ),
      arrow = grid::arrow(
        length = grid::unit(1.22, "mm"),
        angle = 23,
        type = "closed"
      ),
      alpha = 0.55
    )
  self <- which(edges$from == edges$to)
  if (length(self)) {
    loop_edges <- edges[self, , drop = FALSE]
    t <- seq(0, 1, length.out = 25L)
    u <- 1 - t
    radial <- 0.27 * (u^3 + t^3) + 5.1 * u * t
    lateral <- 0.27 * (t^3 - u^3) + 4.2 * u * t * (t - u)
    out <- distance > 0 & edges$from %in% loop_edges$from
    incoming <- distance > 0 & edges$to %in% loop_edges$from
    rays_by_node <- split(
      c(atan2(dy[out], dx[out]), atan2(-dy[incoming], -dx[incoming])),
      c(edges$from[out], edges$to[incoming])
    )
    angle <- vapply(
      loop_edges$from,
      function(node) {
        rays <- rays_by_node[[node]]
        if (!length(rays)) {
          return(pi / 2)
        }
        rays <- sort(unique(rays))
        gaps <- diff(c(rays, rays[1L] + 2 * pi))
        gap <- which.max(gaps)
        rays[gap] + gaps[gap] / 2
      },
      numeric(1L)
    )
    x <- cos(angle)
    y <- sin(angle)
    radius <- if (extent > 0) 0.11 * extent else 0.11
    ix <- rep(seq_along(self), each = length(t))
    r <- rep(radial, length(self))
    w <- rep(lateral, length(self))
    loops <- data.frame(
      x = loop_edges$x[ix] + radius * (x[ix] * r - y[ix] * w),
      y = loop_edges$y[ix] + radius * (y[ix] * r + x[ix] * w),
      edge_id = self[ix],
      directed = loop_edges$directed[ix],
      evidence = loop_edges$evidence[ix],
      layer = loop_edges$layer[ix],
      edge_width = loop_edges$edge_width[ix]
    )
    for (directed in unique(loops$directed)) {
      plot <- plot +
        ggplot2::geom_path(
          data = loops[loops$directed == directed, , drop = FALSE],
          ggplot2::aes(
            x = x,
            y = y,
            group = .data$edge_id,
            colour = .data$evidence,
            linetype = .data$layer,
            linewidth = .data$edge_width
          ),
          arrow = if (directed) {
            grid::arrow(
              length = grid::unit(1.22, "mm"),
              angle = 23,
              type = "closed"
            )
          },
          alpha = 0.55
        )
    }
  }
  plot <- plot +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(
        x = x,
        y = y,
        fill = node_type,
        shape = node_type,
        size = node_type
      ),
      colour = "#273440",
      stroke = 0.35
    ) +
    ggplot2::scale_colour_manual(
      values = c(
        Positive = "#B34740",
        Negative = "#2177B8",
        Zero = "#A7ADB1",
        Unknown = "#828B91",
        Membership = "#9570A6"
      ),
      name = "Sign or evidence",
      drop = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = palette_colors(
        c("TF", "gene", "region"),
        palette = "Chinese",
        type = "discrete"
      ),
      breaks = c("TF", "gene", "region"),
      name = "Node type"
    ) +
    ggplot2::scale_shape_manual(
      values = c(TF = 23, gene = 21, region = 22),
      breaks = c("TF", "gene", "region"),
      name = "Node type"
    ) +
    ggplot2::scale_size_manual(
      values = c(TF = 4.6, gene = 3.3, region = 3.5),
      guide = "none"
    ) +
    ggplot2::scale_linewidth_continuous(range = c(0.25, 0.80), guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::labs(title = title, subtitle = subtitle, linetype = "Layer") +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.margin = grid::unit(c(4, 6, 4, 6), "mm"),
      legend.position = "right"
    )
  if (length(unique(edges$layer)) == 1L) {
    plot <- plot + ggplot2::guides(linetype = "none")
  }
  if (!any(edges$evidence != "Unknown", na.rm = TRUE)) {
    plot <- plot + ggplot2::guides(colour = "none")
  }
  if (isTRUE(label_nodes)) {
    nodes$label <- scenic_network_node_labels(nodes$label, nodes$node_type)
    plot <- plot +
      ggrepel::geom_text_repel(
        data = nodes,
        ggplot2::aes(x = x, y = y, label = label),
        size = ifelse(nodes$node_type == "TF", 2.8, 2.2),
        colour = "#162739",
        bg.color = "white",
        bg.r = 0.14,
        box.padding = 0.36,
        point.padding = 0.38,
        force = 3.5,
        force_pull = 0.4,
        segment.color = "#64748b",
        segment.size = 0.25,
        fontface = ifelse(nodes$node_type == "TF", "bold", "plain"),
        seed = 1234,
        max.overlaps = Inf,
        min.segment.length = 0.20,
        max.time = 1.5,
        max.iter = 25000
      )
  }
  attr(plot, "grn_data") <- list(edges = edges, nodes = nodes)
  plot
}

grn_plot_resolve_method <- function(object, method = NULL, tool_name = NULL) {
  if (!inherits(object, c("Seurat", "GRNResult"))) {
    if (is.null(method)) {
      return(list(method = "GRN", tool_name = tool_name))
    }
    validate_scalar_string(method, "method")
    return(list(method = method, tool_name = tool_name))
  }
  if (!is.null(method) && is.null(tool_name)) {
    validate_scalar_string(method, "method")
    key <- grn_normalize_method_key(method)
    supported <- c(
      "grn",
      grn_supported_methods(),
      "dorothea",
      "celloracle",
      "sctenifoldknk",
      "sctenifoldnet"
    )
    if (
      !key %in% supported &&
        !key %in% grn_normalize_method_key(ListResults(object, "grn")$method)
    ) {
      log_message(
        "Unsupported GRN {.arg method} {.val {method}}",
        message_type = "error"
      )
    }
  }
  selected <- resolve_stored_result(object, "grn", method, tool_name)
  native <- grepl("GRNResult", selected$class[[1L]], fixed = TRUE)
  list(
    method = if (native) "GRN" else selected$method[[1L]],
    tool_name = if (inherits(object, "Seurat")) selected$key[[1L]] else NULL
  )
}

grn_plot_reject_unsupported <- function(method, unsupported) {
  if (length(unsupported) == 0L) {
    return(invisible(NULL))
  }
  hint <- if ("type" %in% unsupported) {
    " Use {.arg plot_type} for specialized GRN backends."
  } else {
    ""
  }
  log_message(
    paste0(
      "Unsupported argument(s) for GRN method {.val {method}}: {.val {unsupported}}.",
      hint
    ),
    message_type = "error"
  )
}

grn_plot_dispatch_method <- function(
  object,
  method,
  plot_type = NULL,
  group = NULL,
  top_n = NULL,
  tool_name = NULL,
  title = NULL,
  dots = list()
) {
  group_by <- dots[["group.by"]] %||% group
  dots[["group.by"]] <- NULL

  if (identical(method, "SCENIC")) {
    args <- list(
      object = object,
      tool_name = tool_name %||% "SCENIC",
      plot_type = plot_type %||% "rss_rank"
    )
    if (!is.null(group_by)) {
      args$group.by <- group_by
    }
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(title)) {
      args$title <- title
    }
    return(do.call(
      SCENICPlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  if (identical(method, "SCENICPlus")) {
    args <- list(
      object = object,
      tool_name = tool_name %||% "SCENICPlus",
      plot_type = plot_type %||% "heatmap_dotplot"
    )
    if (!is.null(group_by)) {
      args$group.by <- group_by
    }
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(title)) {
      args$title <- title
    }
    return(do.call(
      SCENICPlusPlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  if (identical(method, "Dorothea")) {
    args <- list(
      object = object,
      tool_name = tool_name %||% "Dorothea",
      plot_type = plot_type %||% "bar"
    )
    if (!is.null(group_by)) {
      args$group.by <- group_by
    }
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(title)) {
      args$title <- title
    }
    return(do.call(
      DorotheaPlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  if (identical(method, "CellOracle")) {
    grn_plot_reject_unsupported(
      method,
      if (!is.null(title)) "title" else character(0L)
    )
    args <- list(
      object = object,
      tool_name = tool_name %||% "CellOracle",
      plot_type = plot_type %||% "quiver"
    )
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(group_by) && !"cluster" %in% names(dots)) {
      args$cluster <- group_by
    }
    return(do.call(
      CellOraclePlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  if (identical(method, "scTenifoldKnk")) {
    grn_plot_reject_unsupported(
      method,
      if (!is.null(group_by)) "group" else character(0L)
    )
    args <- list(
      object = object,
      tool_name = tool_name %||% "scTenifoldKnk",
      plot_type = plot_type %||% "qq"
    )
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(title)) {
      args$title <- title
    }
    return(do.call(
      scTenifoldKnkPlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  if (identical(method, "scTenifoldNet")) {
    grn_plot_reject_unsupported(
      method,
      if (!is.null(group_by)) "group" else character(0L)
    )
    args <- list(
      object = object,
      tool_name = tool_name %||% "scTenifoldNet",
      plot_type = plot_type %||% "qq"
    )
    if (!is.null(top_n)) {
      args$top_n <- top_n
    }
    if (!is.null(title)) {
      args$title <- title
    }
    return(do.call(
      scTenifoldNetPlot,
      c(args[setdiff(names(args), names(dots))], dots)
    ))
  }

  log_message(
    "Unsupported GRN {.arg method} {.val {method}}",
    message_type = "error"
  )
}
