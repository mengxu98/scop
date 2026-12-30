integration_benchmark_success_methods <- function(info) {
  if (is.null(info) || is.null(info$runs)) {
    return(character())
  }
  ok <- info$runs$method[info$runs$status == "success"]
  if (!is.null(info$summary) && "overall" %in% colnames(info$summary)) {
    ord <- info$summary$method[order(info$summary$overall, decreasing = TRUE)]
    ok <- intersect(as.character(ord), as.character(ok))
  }
  unique(as.character(ok))
}

integration_benchmark_require_info <- function(info, plot_type) {
  if (is.null(info) || is.null(info$summary) || is.null(info$metrics)) {
    log_message(
      "{.arg plot_type} {.val {plot_type}} needs {.code srt@tools$IntegrationBenchmark} from {.fn RunBenchmark}",
      message_type = "error"
    )
  }
  info
}

parse_lisi_feature <- function(feature) {
  hit <- regexec("^(.*)_([^_]+)_LISI$", feature)
  parts <- regmatches(feature, hit)[[1L]]
  if (length(parts) != 3L) {
    return(NULL)
  }
  list(method = parts[[2L]], label = parts[[3L]])
}

integration_lisi_long <- function(srt, info = NULL) {
  methods <- integration_benchmark_success_methods(info)
  labels <- unique(c(info$batch, info$celltype))
  labels <- labels[!is.na(labels) & nzchar(as.character(labels))]
  cols <- grep("_LISI$", colnames(srt@meta.data), value = TRUE)
  cols <- cols[!grepl("_LISI_mean$", cols)]
  rows <- list()
  for (col in cols) {
    parsed <- parse_lisi_feature(col)
    if (is.null(parsed)) {
      next
    }
    if (length(methods) > 0L && !parsed$method %in% methods) {
      next
    }
    if (length(labels) > 0L && !parsed$label %in% labels) {
      next
    }
    metric <- parsed$label
    if (!is.null(info$batch) && identical(parsed$label, info$batch)) {
      metric <- "iLISI (batch mixing)"
    } else if (
      !is.null(info$celltype) && identical(parsed$label, info$celltype)
    ) {
      metric <- "cLISI (cell-type purity)"
    } else if (
      identical(parsed$label, "tech") ||
        grepl("batch", parsed$label, ignore.case = TRUE)
    ) {
      metric <- paste0("iLISI (", parsed$label, ")")
    } else {
      metric <- paste0("cLISI (", parsed$label, ")")
    }
    values <- as.numeric(srt[[col, drop = TRUE]])
    keep <- is.finite(values)
    if (!any(keep)) {
      next
    }
    rows[[length(rows) + 1L]] <- data.frame(
      method = parsed$method,
      metric = metric,
      value = values[keep],
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) {
    return(NULL)
  }
  out <- do.call(rbind, rows)
  method_levels <- integration_benchmark_success_methods(info)
  if (length(method_levels) == 0L) {
    method_levels <- unique(out$method)
  }
  out$method <- factor(out$method, levels = method_levels)
  out$metric <- factor(out$metric, levels = unique(out$metric))
  out
}

integration_benchmark_box <- function(
  srt,
  info,
  palette,
  palcolor,
  theme_use,
  theme_args,
  boxplot_jitter,
  verbose
) {
  df <- integration_lisi_long(srt, info)
  if (is.null(df) || nrow(df) == 0L) {
    log_message(
      "No per-cell LISI columns were found for the box plot",
      message_type = "warning",
      verbose = verbose
    )
    return(NULL)
  }
  cols <- palette_colors(
    levels(df$method),
    palette = palette,
    palcolor = palcolor
  )
  method_pos <- seq_along(levels(df$method))
  method_bands <- method_pos[method_pos %% 2L == 0L]
  metric_levels <- if (is.factor(df$metric)) {
    levels(df$metric)
  } else {
    unique(as.character(df$metric))
  }
  grid_rows <- lapply(metric_levels, function(m) {
    vals <- df$value[as.character(df$metric) == m & is.finite(df$value)]
    if (length(vals) == 0L) {
      return(NULL)
    }
    rng <- range(vals)
    brks <- scales::breaks_extended(n = 5L)(rng)
    brks <- brks[
      is.finite(brks) & brks >= rng[[1L]] - 1e-8 & brks <= rng[[2L]] + 1e-8
    ]
    if (length(brks) == 0L) {
      return(NULL)
    }
    data.frame(
      metric = factor(rep(m, length(brks)), levels = metric_levels),
      y = brks,
      stringsAsFactors = FALSE
    )
  })
  grid_df <- do.call(rbind, Filter(Negate(is.null), grid_rows))
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[["method"]],
      y = .data[["value"]],
      fill = .data[["method"]]
    )
  )
  if (length(method_bands) > 0L) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = method_bands - 0.5,
        xmax = method_bands + 0.5,
        ymin = -Inf,
        ymax = Inf,
        fill = "#F3F5F8"
      )
  }
  if (is.data.frame(grid_df) && nrow(grid_df) > 0L) {
    p <- p +
      ggplot2::geom_hline(
        data = grid_df,
        ggplot2::aes(yintercept = .data[["y"]]),
        colour = "grey80",
        linetype = "dashed",
        linewidth = 0.3
      )
  }
  p <- p +
    ggplot2::geom_boxplot(
      width = 0.55,
      outlier.size = 0.4,
      outlier.alpha = 0.35,
      linewidth = 0.35,
      alpha = 0.9
    )
  if (isTRUE(boxplot_jitter)) {
    p <- p +
      ggplot2::geom_jitter(
        width = 0.12,
        size = 0.25,
        alpha = 0.12,
        color = "grey50"
      )
  }
  p +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_extended(n = 5L)) +
    ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::labs(
      title = "LISI by integration method",
      x = NULL,
      y = "LISI",
      fill = NULL
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "plain",
        margin = ggplot2::margin(b = 8)
      ),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      legend.position = "none",
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", color = "black")
    )
}

integration_benchmark_heatmap <- function(
  info,
  metrics,
  theme_use,
  theme_args
) {
  info <- integration_benchmark_require_info(info, "heatmap")
  df <- info$metrics
  methods <- integration_benchmark_success_methods(info)
  df <- df[df$method %in% methods, , drop = FALSE]
  keep <- setdiff(
    unique(df$metric[df$category %in% c("batch", "bio")]),
    c("batch", "bio")
  )
  if (!is.null(metrics)) {
    keep <- intersect(as.character(metrics), unique(df$metric))
  }
  df <- df[df$metric %in% keep, , drop = FALSE]
  if (nrow(df) == 0L) {
    log_message(
      "No scaled integration metrics were available for the heatmap",
      message_type = "error"
    )
  }
  df$method <- factor(df$method, levels = rev(methods))
  df$metric <- factor(df$metric, levels = keep[keep %in% df$metric])
  metric_labels <- c(
    batch_ASW_mixing = "Batch ASW",
    celltype_ASW = "Cell-type ASW",
    celltype_graph_connectivity = "Graph connectivity",
    celltype_NMI = "NMI",
    celltype_ARI = "ARI",
    celltype_purity = "Purity"
  )
  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }
  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[["metric"]],
      y = .data[["method"]],
      fill = .data[["scaled"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = ifelse(
          is.finite(.data[["scaled"]]),
          sprintf("%.2f", .data[["scaled"]]),
          ""
        ),
        colour = ggplot2::after_scale(thisplot::contrast_text(.data[["fill"]]))
      ),
      size = 3,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_gradientn(
      colours = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      name = "Scaled\nscore",
      guide = plot_colorbar(theme = ggplot2::theme(legend.frame = border))
    ) +
    ggplot2::scale_x_discrete(
      labels = function(x) {
        labels <- unname(metric_labels[x])
        labels[is.na(labels)] <- x[is.na(labels)]
        labels
      },
      expand = ggplot2::expansion(add = 0.5)
    ) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Scaled integration metrics",
      x = NULL,
      y = NULL
    ) +
    plot_theme +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "plain"),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
}

integration_benchmark_scatter <- function(
  info,
  palette,
  palcolor,
  theme_use,
  theme_args
) {
  info <- integration_benchmark_require_info(info, "scatter")
  df <- info$summary
  methods <- integration_benchmark_success_methods(info)
  df <- df[df$method %in% methods, , drop = FALSE]
  cols <- palette_colors(
    as.character(df$method),
    palette = palette,
    palcolor = palcolor
  )
  if (
    identical(theme_use, "theme_scop") &&
      !any(startsWith(as.character(names(theme_args)), "panel.grid"))
  ) {
    theme_args$panel.grid.major <- plot_grid_line()
  }
  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[["batch"]],
      y = .data[["bio"]],
      fill = .data[["method"]],
      label = .data[["method"]]
    )
  ) +
    ggplot2::geom_point(
      shape = 21,
      size = 4.2,
      stroke = 0.6,
      color = "#1F2937"
    ) +
    ggrepel::geom_label_repel(
      size = 2.8,
      color = "#1F2937",
      fill = grDevices::adjustcolor("white", alpha.f = 0.88),
      linewidth = 0,
      label.padding = grid::unit(1.6, "pt"),
      label.r = grid::unit(1.5, "pt"),
      box.padding = 0.45,
      point.padding = 0.35,
      min.segment.length = 0.15,
      segment.color = "#94A3B8",
      segment.size = 0.35,
      seed = 11,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(
      title = "Bio conservation vs batch correction",
      x = "Batch correction",
      y = "Bio conservation",
      fill = NULL
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
}

integration_benchmark_umap <- function(
  srt,
  info,
  palette,
  palcolor,
  theme_use,
  theme_args,
  pt.size,
  pt.alpha,
  verbose,
  ...
) {
  if (is.null(info) || is.null(info$runs)) {
    log_message(
      "UMAP plots need {.code srt@tools$IntegrationBenchmark} from {.fn RunBenchmark}",
      message_type = "warning",
      verbose = verbose
    )
    return(NULL)
  }
  methods <- integration_benchmark_success_methods(info)
  group_cols <- unique(c(info$batch, info$celltype))
  group_cols <- group_cols[
    !is.na(group_cols) & group_cols %in% colnames(srt@meta.data)
  ]
  if (length(group_cols) == 0L) {
    return(NULL)
  }
  plots <- list()
  for (method in methods) {
    umap <- info$runs$umap[info$runs$method == method]
    umap <- umap[[1L]]
    if (is.na(umap) || !umap %in% SeuratObject::Reductions(srt)) {
      next
    }
    for (group in group_cols) {
      p <- CellDimPlot(
        srt,
        group.by = group,
        reduction = umap,
        title = paste(method, group),
        palette = palette,
        palcolor = palcolor,
        theme_use = theme_use,
        theme_args = theme_args,
        pt.size = pt.size,
        pt.alpha = pt.alpha,
        combine = FALSE,
        ...
      )
      if (is.list(p)) {
        p <- p[[1L]]
      }
      plots[[paste(method, group, sep = "__")]] <- p
    }
  }
  if (length(plots) == 0L) {
    return(NULL)
  }
  patchwork::wrap_plots(
    plots,
    ncol = length(group_cols)
  )
}
