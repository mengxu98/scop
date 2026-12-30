benchmark_spatial_diagnostics <- function(
  result,
  type,
  methods,
  colors,
  theme,
  object,
  dots,
  top_n
) {
  rows <- function(key, fields) {
    benchmark_diagnostic_rows(result, key, fields, methods)
  }
  if (type == "boundary") {
    edges <- rows(
      "boundaries",
      c("spot_a", "spot_b", "slice", "truth", "prediction")
    )
    geometry <- benchmark_saved_geometry(
      result,
      rownames(result$artifacts$spatial_graph$coordinates)
    )
    coords <- geometry$coordinates
    if (
      is.null(coords) ||
        ncol(coords) < 2L ||
        anyDuplicated(rownames(coords)) ||
        !all(c(edges$spot_a, edges$spot_b) %in% rownames(coords))
    ) {
      stop("No aligned boundary coordinates.", call. = FALSE)
    }
    a <- match(edges$spot_a, rownames(coords))
    b <- match(edges$spot_b, rownames(coords))
    if (
      any(geometry$slice[a] != edges$slice | geometry$slice[b] != edges$slice)
    ) {
      stop("Cross-slice boundary edge.", call. = FALSE)
    }
    expected <- geometry$edges
    if (
      anyDuplicated(data.frame(method = edges$method, a = a, b = b)) ||
        !all(paste(a, b) %in% paste(expected$i, expected$j)) ||
        any(table(droplevels(edges$method)) != nrow(expected))
    ) {
      stop("Boundary edges do not match the saved geometry.", call. = FALSE)
    }
    edges$x <- (coords[a, 1] + coords[b, 1]) / 2
    edges$y <- (coords[a, 2] + coords[b, 2]) / 2
    edges$status <- ifelse(
      edges$truth,
      ifelse(edges$prediction, "Both", "Reference only"),
      ifelse(edges$prediction, "Prediction only", "Interior")
    )
    edges$status[is.na(edges$status)] <- "Unscored"
    colors <- c(
      "Unscored" = "#A8B3C0",
      "Interior" = "#E8ECF0",
      "Reference only" = "#2878A0",
      "Prediction only" = "#D67832",
      "Both" = "#312F62"
    )
    edges <- edges[order(match(edges$status, names(colors))), , drop = FALSE]
    edges$panel <- if (length(unique(edges$slice)) > 1L) {
      interaction(edges$method, edges$slice, drop = TRUE, sep = " / ")
    } else {
      edges$method
    }
    subtitle <- if (isTRUE(geometry$boundary_tolerance > 0)) {
      "Exact edge locations before applying the scoring tolerance"
    }
    return(
      ggplot2::ggplot(
        edges,
        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$status)
      ) +
        ggplot2::geom_point(
          size = if (nrow(edges) > 3000L) {
            .55
          } else if (nrow(edges) > 500L) {
            1.35
          } else {
            2.0
          },
          stroke = 0,
          na.rm = TRUE
        ) +
        ggplot2::scale_colour_manual(values = colors, na.value = "#BEC6D0") +
        ggplot2::guides(
          colour = ggplot2::guide_legend(
            override.aes = list(size = 2.5),
            nrow = 2
          )
        ) +
        ggplot2::scale_y_reverse() +
        ggplot2::coord_equal() +
        ggplot2::facet_wrap(~panel) +
        ggplot2::labs(
          title = "Domain boundaries on shared edges",
          subtitle = subtitle,
          x = NULL,
          y = NULL,
          colour = NULL
        ) +
        theme +
        ggplot2::theme(
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          legend.position = "bottom"
        )
    )
  }
  if (type == "fragmentation") {
    df <- rows("components", c("slice", "domain", "component", "size"))
    groups <- benchmark_group_rows(df, c("method", "slice", "domain"))
    parts <- do.call(
      rbind,
      lapply(groups, function(i) {
        data.frame(
          method = df$method[i[1L]],
          domain = df$domain[i[1L]],
          slice = df$slice[i[1L]],
          components = length(i),
          size = sum(df$size[i]),
          largest = max(df$size[i])
        )
      })
    )
    parts$outside <- 1 - parts$largest / parts$size
    parts$method <- factor(parts$method, levels = methods)
    return(
      ggplot2::ggplot(
        parts,
        ggplot2::aes(
          x = .data$components,
          y = .data$outside,
          size = .data$size,
          fill = .data$method
        )
      ) +
        ggplot2::geom_point(
          shape = 21,
          colour = "#1F2937",
          stroke = .5,
          alpha = .85
        ) +
        ggplot2::facet_wrap(~method) +
        ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::scale_size_area(max_size = 6) +
        ggplot2::scale_x_continuous(
          breaks = benchmark_count_breaks,
          expand = ggplot2::expansion(mult = 0.14)
        ) +
        ggplot2::scale_y_continuous(
          labels = scales::label_percent(),
          expand = ggplot2::expansion(mult = 0.14)
        ) +
        ggplot2::labs(
          title = "Fragmentation by domain and slice",
          x = "Connected components",
          y = "Outside largest component",
          size = "Spots"
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major = plot_grid_line()
        )
    )
  }
  df <- rows(
    "predictions",
    c("spot_id", "cell_type", "truth", "predicted", "observed")
  )
  if (anyDuplicated(df[c("method", "spot_id", "cell_type")])) {
    stop("Non-unique spot compositions.", call. = FALSE)
  }
  if (type == "spatial") {
    cell_type <- dots$cell_type
    if (is.null(cell_type)) {
      stop("Choose a cell_type to map.", call. = FALSE)
    }
    validate_scalar_string(cell_type, "cell_type")
    df <- df[df$cell_type == cell_type, , drop = FALSE]
    if (!nrow(df)) {
      stop("Unknown cell_type for these compositions.", call. = FALSE)
    }
    ids <- unique(df$spot_id)
    xy <- dots$coordinates
    if (is.null(xy)) {
      if (!inherits(object, "Seurat")) {
        stop("Supply spatial coordinates or a spatial object.", call. = FALSE)
      }
      xy <- resolve_spatial_spot_coords(
        object,
        ids,
        image = dots$image,
        coord.cols = dots$coord.cols %||% c("x", "y")
      )
    }
    if (
      !(is.data.frame(xy) || is.matrix(xy)) ||
        ncol(xy) < 2L ||
        anyDuplicated(rownames(xy)) ||
        !all(ids %in% rownames(xy))
    ) {
      stop(
        "Provide coordinates with one row for each named spot.",
        call. = FALSE
      )
    }
    df$x <- xy[match(df$spot_id, rownames(xy)), 1L]
    df$y <- xy[match(df$spot_id, rownames(xy)), 2L]
    if (
      !is.numeric(df$x) ||
        !is.numeric(df$y) ||
        any(!is.finite(df$x) | !is.finite(df$y))
    ) {
      stop("Expected finite numeric coordinates.", call. = FALSE)
    }
    df$predicted[!df$observed] <- NA_real_
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$predicted)
      ) +
        ggplot2::geom_point(size = 1.2, stroke = 0) +
        ggplot2::scale_y_reverse() +
        ggplot2::coord_equal() +
        ggplot2::scale_colour_viridis_c(na.value = "#DFE5EB") +
        ggplot2::facet_wrap(~method) +
        ggplot2::labs(
          title = paste("Spatial distribution of", cell_type),
          x = NULL,
          y = NULL,
          colour = "Estimate"
        ) +
        theme
    )
  }
  missing_note <- if (any(!df$observed)) {
    paste(sum(!df$observed), "missing entries scored as zero on covered spots")
  }
  if (type == "residual") {
    df$residual <- df$predicted - df$truth
    ct_levels <- rev(unique(df$cell_type))
    df$cell_type <- factor(df$cell_type, levels = ct_levels)
    bands <- data.frame(
      ymin = seq_along(ct_levels) - 0.5,
      ymax = seq_along(ct_levels) + 0.5
    )
    bands <- bands[seq_len(nrow(bands)) %% 2L == 1L, , drop = FALSE]
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(
          y = .data$cell_type,
          x = .data$residual,
          fill = .data$method
        )
      ) +
        ggplot2::geom_rect(
          data = bands,
          ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
          xmin = -Inf,
          xmax = Inf,
          fill = "#F8FAFC",
          inherit.aes = FALSE
        ) +
        ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "#64748B") +
        ggplot2::geom_boxplot(
          width = .58,
          linewidth = .35,
          colour = "#1F2937",
          outlier.size = .6,
          na.rm = TRUE
        ) +
        ggplot2::facet_wrap(~method) +
        ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::labs(
          title = "Composition residuals",
          caption = missing_note,
          x = "Estimate minus reference",
          y = NULL
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major.x = plot_grid_line()
        )
    )
  }
  ids <- unique(df$spot_id)
  shown <- utils::head(ids, top_n)
  df <- df[df$spot_id %in% shown, , drop = FALSE]
  truth <- df[!duplicated(df[c("spot_id", "cell_type")]), , drop = FALSE]
  key <- make.unique(c(as.character(methods), "Reference"))[
    length(methods) + 1L
  ]
  truth$predicted <- truth$truth
  truth$method <- key
  df <- rbind(truth, df)
  df$method <- factor(df$method, levels = c(key, methods))
  df$spot <- factor(df$spot_id, levels = shown, labels = seq_along(shown))
  palette <- benchmark_collection_palette(unique(df$cell_type))
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$spot, y = .data$predicted, fill = .data$cell_type)
  ) +
    ggplot2::geom_col(
      width = .88,
      colour = "white",
      linewidth = .25,
      na.rm = TRUE
    ) +
    ggplot2::facet_wrap(~method, ncol = 1L) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = "Cell type composition",
      caption = missing_note,
      x = paste(
        "Spot index (",
        length(shown),
        " of ",
        length(ids),
        ")",
        sep = ""
      ),
      y = "Composition",
      fill = "Cell type"
    ) +
    theme
}
