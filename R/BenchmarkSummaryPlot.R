benchmark_result_plot <- function(
  result,
  plot_type,
  metrics,
  sort_by,
  show_values,
  show_status,
  resource_scale = "auto",
  palette,
  palcolor,
  theme_use,
  theme_args,
  include_resources = TRUE
) {
  use_default_theme <- identical(theme_use, "theme_scop")
  theme_use <- apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.position = "right",
      legend.justification = "center"
    )
  if (use_default_theme && !"plot.title" %in% names(theme_args)) {
    theme_use <- theme_use +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          hjust = 0.5,
          size = ggplot2::rel(1.1),
          margin = ggplot2::margin(b = 4)
        )
      )
  }
  if (use_default_theme && !"panel.border" %in% names(theme_args)) {
    theme_use <- theme_use +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(
          fill = NA,
          colour = "black",
          linewidth = 0.45
        )
      )
  }
  quality_metrics <- benchmark_plot_quality_metrics(result, metrics)
  method_levels <- benchmark_plot_method_levels(
    result = result,
    metrics = quality_metrics,
    sort_by = sort_by
  )
  if (identical(plot_type, "quality")) {
    return(benchmark_quality_plot(
      result,
      quality_metrics,
      method_levels,
      show_values,
      palette,
      palcolor,
      theme_use,
      theme_args
    ))
  }
  if (identical(plot_type, "efficiency")) {
    return(benchmark_efficiency_plot(
      result,
      quality_metrics,
      method_levels,
      resource_scale,
      theme_use,
      theme_args
    ))
  }
  if (identical(plot_type, "heatmap")) {
    return(benchmark_metric_heatmap(
      result,
      quality_metrics,
      method_levels,
      show_values,
      theme_use,
      theme_args,
      include_resources = include_resources
    ))
  }

  quality <- benchmark_quality_plot(
    result,
    quality_metrics,
    method_levels,
    show_values,
    palette,
    palcolor,
    theme_use,
    theme_args
  )
  heatmap <- benchmark_metric_heatmap(
    result,
    quality_metrics,
    method_levels,
    show_values,
    theme_use,
    theme_args,
    include_resources = include_resources
  )
  overview <- patchwork::wrap_plots(
    benchmark_free_panel(quality),
    heatmap,
    nrow = 1,
    widths = if (length(quality_metrics) >= 4L) c(1.35, 1.0) else c(1.15, 1.05)
  )
  failed <- result$summary$status != "success"
  if (isTRUE(show_status) && any(failed)) {
    status <- benchmark_status_plot(result$summary[failed, , drop = FALSE])
    overview <- patchwork::wrap_plots(
      overview,
      status,
      ncol = 1,
      heights = c(4, max(0.85, 0.48 * sum(failed)))
    )
  }
  overview +
    patchwork::plot_annotation(
      tag_levels = "a",
      theme = apply_plot_theme(theme_use, theme_args) +
        ggplot2::theme(
          plot.tag = ggplot2::element_text(
            face = "bold",
            size = ggplot2::rel(1.05),
            color = "#1F2937"
          )
        )
    )
}

benchmark_plot_quality_metrics <- function(
  result,
  metrics,
  allow_resources = FALSE
) {
  available <- intersect(c("ARI", "NMI", "purity"), colnames(result$summary))
  custom_m <- if (
    is.data.frame(result$metrics) && "metric" %in% colnames(result$metrics)
  ) {
    setdiff(
      intersect(
        unique(as.character(result$metrics$metric)),
        colnames(result$summary)
      ),
      c(available, "runtime_s", "peak_memory_mb", "memory_delta_mb")
    )
  } else {
    character()
  }
  all_quality <- c(available, custom_m)
  if (is.null(metrics)) {
    saved <- intersect(
      as.character(result$parameters[["metrics"]]),
      all_quality
    )
    if (length(saved)) return(saved)
  }
  if (isTRUE(allow_resources)) {
    allowed <- intersect(
      c(all_quality, "runtime_s", "peak_memory_mb"),
      colnames(result$summary)
    )
    if (is.null(metrics)) {
      return(if (length(available) > 0L) available else all_quality)
    }
    selected <- intersect(as.character(metrics), allowed)
    if (length(selected) == 0L) {
      log_message(
        "Requested metric(s) {.val {metrics}} are not available for benchmark plotting",
        message_type = "error"
      )
    }
    return(selected)
  }
  if (!is.null(metrics) && all(as.character(metrics) %in% all_quality)) {
    return(unique(as.character(metrics)))
  }
  if (is.null(metrics) && length(available) == 0L && length(custom_m) > 0L) {
    return(custom_m)
  }
  selected <- benchmark_resolve_metrics(metrics %||% c("ARI", "NMI", "purity"))
  selected <- selected[selected %in% all_quality]
  if (length(selected) == 0L) {
    log_message(
      "No quality metrics are available for benchmark plotting",
      message_type = "error"
    )
  }
  selected
}

benchmark_metric_directions <- function(result, metrics) {
  dirs <- stats::setNames(
    result$metrics$direction[match(metrics, result$metrics$metric)],
    metrics
  )
  dirs[
    is.na(dirs) & names(dirs) %in% c("runtime_s", "peak_memory_mb")
  ] <- "lower"
  dirs
}

benchmark_metric_targets <- function(result, metrics) {
  targets <- result$metrics$target %||% rep(NA_real_, nrow(result$metrics))
  tgts <- stats::setNames(
    targets[match(metrics, result$metrics$metric)],
    metrics
  )
  tgts
}

benchmark_plot_method_levels <- function(result, metrics, sort_by) {
  summary <- result$summary
  ranking_mask <- result$metrics$ranking[match(metrics, result$metrics$metric)]
  rank_metrics <- metrics[ranking_mask %in% TRUE]
  if (!length(rank_metrics)) {
    if (sort_by == "quality") {
      return(as.character(summary$method))
    }
    rank_metrics <- metrics
  }
  dirs <- benchmark_metric_directions(result, rank_metrics)
  tgts <- benchmark_metric_targets(result, rank_metrics)
  score_mat <- vapply(
    seq_along(rank_metrics),
    function(i) {
      m <- rank_metrics[[i]]
      benchmark_normalize_metric(
        summary[[m]],
        dirs[[m]],
        target = tgts[[m]]
      )
    },
    numeric(nrow(summary))
  )
  if (!is.matrix(score_mat)) {
    score_mat <- matrix(score_mat, ncol = length(rank_metrics))
  }
  any_finite <- apply(score_mat, 1L, function(r) any(is.finite(r)))
  penalized <- score_mat
  penalized[!is.finite(penalized)] <- 0
  quality <- ifelse(any_finite, rowMeans(penalized), -Inf)
  order_index <- switch(
    sort_by,
    quality = order(quality, decreasing = TRUE, na.last = TRUE),
    method = order(tolower(summary$method)),
    runtime = order(summary$runtime_s, na.last = TRUE),
    memory = order(summary$peak_memory_mb, na.last = TRUE)
  )
  summary$method[order_index]
}

benchmark_bar_x_breaks <- function(limits, n_metrics) {
  hi <- limits[[2L]]
  lo <- limits[[1L]]
  if (!is.finite(hi) || hi <= 0) {
    return(c(0, 0.5, 1))
  }
  if (hi <= 1.42 && hi >= 0.85 && lo >= -0.05) {
    if (n_metrics <= 2L) {
      return(c(0, 0.25, 0.5, 0.75, 1))
    }
    return(c(0, 0.5, 1))
  }
  n_brk <- if (n_metrics >= 4L && (hi < 0.5 || hi > 100)) 2L else 3L
  b <- scales::breaks_pretty(n = n_brk)(c(lo, hi * 0.84))
  b <- b[b >= lo - 1e-8 & b <= hi * 0.90]
  if (n_metrics >= 4L && hi < 0.5 && length(b) >= 3L) {
    b <- b[c(1L, length(b))]
  }
  b
}

benchmark_quality_plot <- function(
  result,
  metrics,
  method_levels,
  show_values,
  palette,
  palcolor,
  theme_use,
  theme_args
) {
  rows <- lapply(metrics, function(metric) {
    vals <- result$summary[[metric]]
    data.frame(
      method = result$summary$method,
      metric = metric,
      value = vals,
      label = ifelse(
        is.finite(vals),
        benchmark_format_metric(vals, metric),
        ""
      ),
      status = result$summary$status,
      stringsAsFactors = FALSE
    )
  })
  data <- do.call(rbind, rows)
  metric_labels <- benchmark_metric_labels(metrics)
  strip_labels <- stats::setNames(unname(metric_labels[metrics]), metrics)
  data$metric <- factor(data$metric, levels = metrics)
  data$metric_strip <- factor(
    unname(strip_labels[as.character(data$metric)]),
    levels = unname(strip_labels[metrics])
  )
  method_breaks <- seq_along(rev(method_levels))
  names(method_breaks) <- rev(method_levels)
  method_labels <- names(method_breaks)
  data$method <- factor(data$method, levels = method_levels)
  data$method_position <- as.numeric(unname(
    method_breaks[as.character(data$method)]
  ))

  method_colors <- spatial_palette_colors(
    method_levels,
    palette = palette,
    palcolor = palcolor
  )

  pad_rows <- lapply(metrics, function(m) {
    vals <- data$value[data$metric == m & is.finite(data$value)]
    is_res <- m %in% c("runtime_s", "peak_memory_mb", "memory_delta_mb")
    is_narrow <- length(metrics) >= 4L
    if (length(vals) == 0L) {
      hi <- 1.15
      lo <- 0
    } else {
      mx <- max(vals)
      mn <- min(vals)
      lo <- if (mn < 0) {
        min(-0.08, mn * 1.42 - 0.14 * max(mx, 0.5))
      } else {
        0
      }
      mult_hi <- if (is_res) {
        if (is_narrow) 1.34 else 1.26
      } else if (mx <= 0.35) {
        if (is_narrow) 1.42 else 1.28
      } else {
        if (is_narrow) {
          1.32
        } else if (length(metrics) == 3L) {
          1.26
        } else {
          1.18
        }
      }
      hi <- if (mx <= 0) 1.15 else mx * mult_hi
    }
    data.frame(
      metric_strip = factor(
        strip_labels[[m]],
        levels = levels(data$metric_strip)
      ),
      pad_lo = lo,
      pad_hi = hi,
      method_position = method_breaks[[1L]],
      stringsAsFactors = FALSE
    )
  })
  pad_df <- do.call(rbind, pad_rows)

  has_neg <- any(is.finite(data$value) & data$value < 0)
  data$label_hjust <- ifelse(
    is.finite(data$value) & data$value < 0,
    1.12,
    -0.12
  )
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data[["value"]],
      y = .data[["method_position"]],
      fill = .data[["method"]]
    )
  )
  y_pad <- 0.44
  bands <- unname(method_breaks[seq_along(method_breaks) %% 2L == 0L])
  if (length(bands) > 0L) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = pmax(bands - 0.5, min(method_breaks) - y_pad),
        ymax = pmin(bands + 0.5, max(method_breaks) + y_pad),
        fill = "#F3F5F8"
      )
  }
  grid_rows <- lapply(seq_len(nrow(pad_df)), function(i) {
    lo_i <- pad_df$pad_lo[[i]]
    hi_i <- pad_df$pad_hi[[i]]
    brks <- benchmark_bar_x_breaks(c(lo_i, hi_i), length(metrics))
    brks <- brks[abs(brks) > 1e-8]
    if (length(brks) == 0L) {
      return(NULL)
    }
    data.frame(
      metric_strip = rep(pad_df$metric_strip[[i]], length(brks)),
      x = brks,
      stringsAsFactors = FALSE
    )
  })
  grid_df <- do.call(rbind, Filter(Negate(is.null), grid_rows))
  if (is.data.frame(grid_df) && nrow(grid_df) > 0L) {
    p <- p +
      ggplot2::geom_vline(
        data = grid_df,
        ggplot2::aes(xintercept = .data[["x"]]),
        colour = "grey80",
        linetype = "dashed",
        linewidth = 0.3
      )
  }
  p <- p +
    ggplot2::geom_blank(
      data = pad_df,
      ggplot2::aes(x = .data[["pad_lo"]], y = .data[["method_position"]]),
      inherit.aes = FALSE
    ) +
    ggplot2::geom_blank(
      data = pad_df,
      ggplot2::aes(x = .data[["pad_hi"]], y = .data[["method_position"]]),
      inherit.aes = FALSE
    )
  neg_facets <- pad_df[pad_df$pad_lo < 0, , drop = FALSE]
  if (nrow(neg_facets) > 0L) {
    p <- p +
      ggplot2::geom_vline(
        data = neg_facets,
        ggplot2::aes(xintercept = 0),
        linetype = "dashed",
        colour = "grey55",
        linewidth = 0.35
      )
  }
  p <- p +
    ggplot2::geom_col(
      orientation = "y",
      width = 0.72,
      color = "#1F2937",
      linewidth = 0.28,
      alpha = 0.90,
      na.rm = TRUE,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = method_colors,
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::scale_x_continuous(
      breaks = function(limits) {
        benchmark_bar_x_breaks(limits, length(metrics))
      },
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      breaks = method_breaks,
      labels = benchmark_wrap_method(method_labels),
      expand = ggplot2::expansion(add = y_pad)
    )
  has_resources <- any(
    metrics %in% c("runtime_s", "peak_memory_mb", "memory_delta_mb")
  )
  panel_title <- if (isTRUE(has_resources)) {
    "Spatial benchmark metrics"
  } else {
    "Clustering agreement"
  }
  n_methods <- length(method_levels)
  n_facets <- length(metrics)
  aspect_scale <- if (n_facets >= 5L) {
    0.16
  } else if (n_facets == 4L) {
    0.30
  } else if (n_facets == 3L) {
    0.215
  } else if (n_facets == 2L) {
    0.16
  } else {
    0.12
  }
  bar_aspect <- min(
    max(aspect_scale * n_methods, 0.45),
    max(1.25, 0.30 * n_methods)
  )
  p <- p +
    ggplot2::facet_wrap(
      ~metric_strip,
      ncol = if (n_facets <= 3L) {
        n_facets
      } else if (n_facets <= 6L) {
        2L
      } else {
        3L
      },
      scales = "free_x",
      labeller = ggplot2::label_wrap_gen(width = 16)
    ) +
    ggplot2::labs(
      title = panel_title,
      x = NULL,
      y = NULL,
      fill = NULL
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      aspect.ratio = if ("aspect.ratio" %in% names(theme_args)) {
        theme_args$aspect.ratio
      } else {
        if (n_facets <= 3L) bar_aspect
      },
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "plain",
        margin = ggplot2::margin(b = 8)
      ),
      panel.grid.major.x = ggplot2::element_line(
        colour = NA,
        linetype = "dashed",
        linewidth = 0.3
      ),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.spacing.x = grid::unit(12, "pt"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        face = "plain",
        size = ggplot2::rel(if (length(metrics) >= 4L) 0.90 else 0.96),
        color = "black",
        margin = ggplot2::margin(t = 2, b = 4)
      )
    )
  if (isTRUE(show_values)) {
    val_size <- if (length(metrics) >= 4L) {
      2.45
    } else if (length(metrics) == 3L) {
      2.60
    } else {
      2.75
    }
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(
          label = .data[["label"]],
          hjust = .data[["label_hjust"]]
        ),
        color = "#1F2937",
        size = val_size,
        show.legend = FALSE,
        na.rm = TRUE
      )
  }
  adjust_unclipped_border(
    p +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::theme(plot.margin = ggplot2::margin(5, 8, 4, 5))
  )
}

benchmark_efficiency_plot <- function(
  result,
  metrics,
  method_levels,
  resource_scale,
  theme_use,
  theme_args
) {
  data <- result$summary
  data$quality <- rowMeans(data[, metrics, drop = FALSE], na.rm = TRUE)
  data$quality[!is.finite(data$quality)] <- NA_real_
  has_runtime <- data$status == "success" &
    is.finite(data$runtime_s) &
    data$runtime_s > 0
  has_memory <- has_runtime &
    is.finite(data$peak_memory_mb) &
    data$peak_memory_mb > 0
  if (!any(has_memory)) {
    if (
      any(has_runtime) &&
        !identical(result$task, "spatial_domain") &&
        all(is.na(data$peak_memory_mb))
    ) {
      return(benchmark_runtime_only_plot(
        data = data[has_runtime, , drop = FALSE],
        method_levels = method_levels,
        resource_scale = resource_scale,
        theme_use = theme_use,
        theme_args = theme_args
      ))
    }
    return(benchmark_empty_panel(
      "Computational efficiency",
      "No successful run has both\nruntime and memory measurements"
    ))
  }
  data <- data[has_memory, , drop = FALSE]
  memory_in_gb <- max(data$peak_memory_mb, na.rm = TRUE) >= 1024
  if (memory_in_gb) {
    data$memory_display <- data$peak_memory_mb / 1024
  } else {
    data$memory_display <- data$peak_memory_mb
  }
  x_log <- benchmark_resource_log(data$runtime_s, resource_scale)
  y_log <- benchmark_resource_log(data$memory_display, resource_scale)
  data$method <- factor(data$method, levels = method_levels)
  data$method_label <- benchmark_wrap_method(
    as.character(data$method),
    width = 18L
  )
  data$resource_label <- paste0(
    data$method_label,
    "\n",
    benchmark_format_metric(data$runtime_s, "runtime_s"),
    " | ",
    benchmark_format_metric(data$peak_memory_mb, "peak_memory_mb")
  )
  finite_q <- data$quality[is.finite(data$quality)]
  if (length(finite_q) >= 2L && diff(range(finite_q)) > 1e-6) {
    q_low <- max(0, floor((min(finite_q) - 0.04) * 10) / 10)
    q_high <- min(1, ceiling((max(finite_q) + 0.04) * 10) / 10)
    if (q_high - q_low < 0.2) {
      q_low <- max(0, q_high - 0.2)
    }
    fill_limits <- c(q_low, q_high)
  } else {
    fill_limits <- c(0, 1)
  }
  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data[["runtime_s"]],
      y = .data[["memory_display"]],
      fill = .data[["quality"]]
    )
  ) +
    ggplot2::geom_point(
      shape = 21,
      size = 4.6,
      stroke = 0.65,
      color = "#1F2937"
    ) +
    ggrepel::geom_label_repel(
      ggplot2::aes(label = .data[["resource_label"]]),
      size = 2.55,
      color = "#1F2937",
      fill = grDevices::adjustcolor("white", alpha.f = 0.88),
      linewidth = 0,
      label.padding = grid::unit(1.6, "pt"),
      label.r = grid::unit(1.5, "pt"),
      lineheight = 0.98,
      box.padding = 0.55,
      point.padding = 0.35,
      force = 3.5,
      min.segment.length = 0.1,
      segment.color = "#94A3B8",
      segment.size = 0.35,
      show.legend = FALSE,
      max.overlaps = Inf,
      seed = 1
    ) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = fill_limits,
      oob = scales::squish,
      na.value = "#D6D8DC",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(
          legend.frame = border
        )
      )
    ) +
    ggplot2::labs(
      title = "Computational efficiency",
      x = if (x_log) "Runtime (s, log10)" else "Runtime (s)",
      y = paste0(
        "Peak memory (",
        if (memory_in_gb) "GB" else "MB",
        if (y_log) ", log10" else "",
        ")"
      ),
      fill = "Mean\nquality"
    ) +
    plot_theme +
    ggplot2::theme(
      panel.grid.major = plot_grid_line(),
      legend.title = ggplot2::element_text(lineheight = 0.95)
    )
  if (x_log) {
    p <- p +
      ggplot2::scale_x_log10(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.18, 0.28))
      )
  } else {
    p <- p +
      ggplot2::scale_x_continuous(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.18, 0.28))
      )
  }
  if (y_log) {
    p <- p +
      ggplot2::scale_y_log10(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.24, 0.22))
      )
  } else {
    p <- p +
      ggplot2::scale_y_continuous(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.24, 0.22))
      )
  }
  p +
    ggplot2::theme(plot.margin = ggplot2::margin(5, 8, 5, 5))
}

benchmark_metric_labels <- function(metrics) {
  label_map <- c(
    ARI = "ARI",
    NMI = "NMI",
    purity = "Purity",
    overall = "Overall",
    bio = "Bio",
    batch = "Batch",
    iLISI = "iLISI",
    cLISI = "cLISI",
    batch_ASW_mixing = "Batch ASW",
    celltype_ASW = "Cell-type ASW",
    celltype_graph_connectivity = "Graph conn.",
    celltype_NMI = "NMI",
    celltype_ARI = "ARI",
    celltype_purity = "Purity",
    accuracy = "Accuracy",
    balanced_accuracy = "Balanced acc.",
    macro_f1 = "Macro F1",
    rare_recall = "Rare recall",
    unclassified_rate = "Unclassified",
    unassigned_rate = "Unassigned",
    coverage = "Coverage",
    ECE = "ECE",
    brier = "Brier",
    mean_confidence = "Confidence",
    Pearson = "Pearson",
    Spearman = "Spearman",
    feature_spearman = "Feature Spearman",
    sample_spearman = "Sample Spearman",
    feature_Spearman = "Feature Spearman",
    sample_Spearman = "Sample Spearman",
    feature_Pearson = "Feature Pearson",
    sample_Pearson = "Sample Pearson",
    RMSE = "RMSE",
    MAE = "MAE",
    JSD = "JSD",
    AUPRC = "AUPRC",
    AUROC = "AUROC",
    EPR = "EPR",
    precision_topK = "Precision@K",
    recall_topK = "Recall@K",
    F1_topK = "F1@topK",
    top1 = "Top 1",
    topK = "Top K",
    MRR = "MRR",
    FOSCTTM = "FOSCTTM (lower)",
    isolated_label_recall = "Isolated recall",
    F1 = "F1",
    precision = "Precision",
    recall = "Recall",
    mean_jaccard = "Jaccard",
    consensus_rate = "Consensus",
    boundary_F1 = "Boundary F1",
    tolerant_boundary_F1 = "Tolerant bnd. F1",
    fragmentation = "Fragmentation",
    length_weighted_agreement = "Length-wt. agr.",
    segment_overlap = "Segment overlap",
    gain_F1 = "Gain F1",
    loss_F1 = "Loss F1",
    neutral_F1 = "Neutral F1",
    breakpoint_F1 = "Breakpoint F1",
    breakpoint_distance = "Breakpoint dist.",
    region_coverage = "Region cov.",
    clone_ARI = "Clone ARI",
    clone_NMI = "Clone NMI",
    mean_IoU = "Mean IoU",
    mean_iou = "Mean IoU",
    recount_agreement = "Recount agr.",
    feature_coverage = "Feature cov.",
    sample_coverage = "Sample cov.",
    neighborhood_purity = "Purity",
    runtime_s = "Runtime",
    peak_memory_mb = "Peak memory"
  )
  out <- unname(label_map[metrics])
  missing <- is.na(out)
  out[missing] <- metrics[missing]
  repeated <- duplicated(out) | duplicated(out, fromLast = TRUE)
  out[repeated] <- metrics[repeated]
  stats::setNames(out, metrics)
}

benchmark_format_axis_number <- function(x) {
  scales::label_number(drop0trailing = TRUE, big.mark = "")(x)
}

benchmark_wrap_method <- function(x, width = 22L) {
  vapply(
    x,
    function(label) paste(strwrap(label, width = width), collapse = "\n"),
    character(1),
    USE.NAMES = FALSE
  )
}

benchmark_resource_log <- function(values, resource_scale) {
  if (identical(resource_scale, "log10")) {
    return(TRUE)
  }
  if (identical(resource_scale, "linear")) {
    return(FALSE)
  }
  values <- values[is.finite(values) & values > 0]
  length(values) >= 2L && max(values) / min(values) >= 10
}

benchmark_metric_heatmap <- function(
  result,
  quality_metrics,
  method_levels,
  show_values,
  theme_use,
  theme_args,
  include_resources = TRUE
) {
  metrics <- if (isTRUE(include_resources)) {
    union(quality_metrics, c("runtime_s", "peak_memory_mb"))
  } else {
    quality_metrics
  }
  directions <- benchmark_metric_directions(result, metrics)
  targets <- benchmark_metric_targets(result, metrics)
  rows <- lapply(metrics, function(metric) {
    values <- result$summary[[metric]]
    score <- benchmark_normalize_metric(
      values,
      directions[[metric]],
      target = targets[[metric]]
    )
    data.frame(
      method = result$summary$method,
      metric = metric,
      value = values,
      score = score,
      label = benchmark_format_metric(values, metric),
      stringsAsFactors = FALSE
    )
  })
  data <- do.call(rbind, rows)
  data$method <- factor(data$method, levels = rev(method_levels))
  labels <- benchmark_metric_labels(metrics)
  data$metric <- factor(data$metric, levels = metrics, labels = labels[metrics])
  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data[["metric"]],
      y = .data[["method"]],
      fill = .data[["score"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      guide = plot_colorbar(
        theme = ggplot2::theme(
          legend.frame = border
        )
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(
      labels = benchmark_wrap_method,
      expand = ggplot2::expansion(add = 0.5)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Spatial benchmark heatmap",
      x = NULL,
      y = NULL,
      fill = "Relative\nperformance"
    ) +
    plot_theme +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1),
      legend.title = ggplot2::element_text(lineheight = 0.95),
      plot.margin = ggplot2::margin(5, 8, 5, 5)
    )
  if (isTRUE(show_values)) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(
          label = .data[["label"]],
          color = ifelse(
            is.finite(.data[["score"]]) & .data[["score"]] > 0.68,
            "light",
            "dark"
          )
        ),
        size = 3,
        show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = c(light = "white", dark = "black"))
  }
  p
}

benchmark_normalize_metric <- function(values, direction, target = NULL) {
  finite <- is.finite(values)
  out <- rep(NA_real_, length(values))
  if (!any(finite)) {
    return(out)
  }
  if (identical(direction, "target")) {
    if (is.null(target) || length(target) != 1L || !is.finite(target)) {
      log_message(
        "Metrics with {.val direction = 'target'} require a finite numeric {.arg target}",
        message_type = "error"
      )
    }
    dist <- benchmark_snap_distance(
      abs(values[finite] - as.numeric(target)),
      target = target
    )
    limits <- range(dist)
    if (diff(limits) <= 1e-12 * max(1, abs(as.numeric(target)), limits[[2L]])) {
      out[finite] <- if (
        limits[[1L]] <= 1e-12 * max(1, abs(as.numeric(target)))
      ) {
        1
      } else {
        0.5
      }
    } else {
      out[finite] <- 1 - (dist - limits[[1L]]) / diff(limits)
    }
    return(out)
  }
  limits <- range(values[finite])
  if (diff(limits) == 0) {
    out[finite] <- 0.5
  } else {
    out[finite] <- (values[finite] - limits[[1L]]) / diff(limits)
  }
  if (identical(direction, "lower")) {
    out[finite] <- 1 - out[finite]
  }
  out
}

benchmark_format_metric <- function(values, metric) {
  if (identical(metric, "runtime_s")) {
    label <- ifelse(
      values > 0 & values < 0.1,
      paste0(scales::number(values * 1000, accuracy = 1), " ms"),
      paste0(scales::number(values, accuracy = 0.1), " s")
    )
    return(ifelse(is.finite(values), label, "NA"))
  }
  if (identical(metric, "peak_memory_mb")) {
    return(ifelse(
      is.finite(values),
      ifelse(
        values >= 1024,
        paste0(scales::number(values / 1024, accuracy = 0.01), " GB"),
        paste0(scales::number(values, accuracy = 1), " MB")
      ),
      "NA"
    ))
  }
  ifelse(is.finite(values), sprintf("%.2f", values), "NA")
}

benchmark_status_plot <- function(data) {
  status_colors <- c(
    failed = "#C95D63",
    unavailable = "#D89A45",
    timeout = "#8B6FAE"
  )
  data$method <- factor(data$method, levels = rev(data$method))
  error_clean <- gsub("[\r\n]+", " ", data$error)
  error_short <- ifelse(
    nchar(error_clean) > 72L,
    paste0(substr(error_clean, 1L, 69L), "..."),
    error_clean
  )
  data$label <- paste0(
    data$method,
    "  |  ",
    data$status,
    ifelse(nzchar(data$error), paste0("  -  ", error_short), "")
  )
  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = 1,
      y = .data[["method"]],
      fill = .data[["status"]]
    )
  ) +
    ggplot2::geom_tile(
      width = 1,
      height = 0.82,
      color = "white",
      linewidth = 0.6
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data[["label"]]),
      x = 0.525,
      hjust = 0,
      color = "white",
      size = 2.75
    ) +
    ggplot2::scale_fill_manual(values = status_colors, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = c(0.5, 1.5), clip = "off") +
    ggplot2::labs(title = "Incomplete runs") +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 9,
        hjust = 0,
        color = "#1F2937",
        margin = ggplot2::margin(b = 2)
      ),
      plot.margin = ggplot2::margin(4, 6, 2, 6)
    )
}


benchmark_empty_panel <- function(title, subtitle) {
  ggplot2::ggplot() +
    ggplot2::annotate(
      "text",
      x = 0.5,
      y = 0.5,
      label = subtitle,
      color = "#6B7280",
      size = 3,
      lineheight = 1.1
    ) +
    ggplot2::xlim(0, 1) +
    ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 9))
}

benchmark_feature_plot <- function(
  srt,
  features = NULL,
  tool_name = NULL,
  reduction = NULL,
  plot_type = "auto",
  plot_boxplot = TRUE,
  boxplot_jitter = FALSE,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  pt.size = NULL,
  pt.alpha = 1,
  palette = "Chinese",
  palcolor = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  verbose = TRUE,
  ...
) {
  tool_res <- NULL
  if (!is.null(tool_name)) {
    tool_name <- as.character(tool_name)
    tool_name_use <- tool_name[[1]]
    if (!tool_name_use %in% names(srt@tools)) {
      log_message(
        "Tool entry {.val {tool_name_use}} not found in {.cls Seurat}",
        message_type = "error"
      )
    }
    tool_res <- srt@tools[[tool_name_use]]
  }

  features_missing <- is.null(features)
  if (features_missing) {
    if (!is.null(tool_res) && "colnames" %in% names(tool_res)) {
      features <- tool_res[["colnames"]]
    } else {
      features <- grep("_LISI$", colnames(srt@meta.data), value = TRUE)
    }
  }
  features <- unique(features)
  if (length(features) == 0) {
    log_message(
      "No per-cell benchmark columns found. Please provide {.arg features} or a valid {.arg tool_name}.",
      message_type = "error"
    )
  }
  if (!all(features %in% colnames(srt@meta.data))) {
    missing_cols <- setdiff(features, colnames(srt@meta.data))
    log_message(
      "The following benchmark columns are missing: {.val {missing_cols}}",
      message_type = "error"
    )
  }

  if (
    identical(plot_type, "auto") &&
      length(features) < 2
  ) {
    plot_boxplot <- FALSE
  }

  if (
    isTRUE(plot_boxplot) &&
      isTRUE(features_missing) &&
      !is.null(tool_res) &&
      length(tool_res[["label_colnames"]] %||% character()) > 1
  ) {
    log_message(
      "Skip default benchmark boxplot because the selected tool contains multiple label types. Please provide comparable {.arg features}.",
      message_type = "warning",
      verbose = verbose
    )
    plot_boxplot <- FALSE
  }

  if (identical(plot_type, "boxplot")) {
    return(feature_boxplot(
      srt = srt,
      features = features,
      palette = palette,
      palcolor = palcolor,
      boxplot_jitter = boxplot_jitter,
      theme_use = theme_use,
      theme_args = theme_args,
      verbose = verbose
    ))
  }

  tool_reduction <- tool_res[["reduction"]] %||%
    tool_res[["reductions"]] %||%
    NULL
  if (length(tool_reduction) > 1) {
    tool_reduction <- NULL
  }
  reduction <- reduction %||% tool_reduction %||% DefaultReduction(srt)
  if (!reduction %in% SeuratObject::Reductions(srt)) {
    log_message(
      "Reduction {.val {reduction}} not found in {.cls Seurat}",
      message_type = "error"
    )
  }

  feature_title_map <- feature_boxplot_labels(features)
  feature_mean_df <- data.frame(
    feature = features,
    title = unname(feature_title_map[features]),
    mean_score = vapply(
      features,
      function(feature) mean(srt@meta.data[[feature]], na.rm = TRUE),
      numeric(1)
    ),
    stringsAsFactors = FALSE
  )
  feature_mean_df <- feature_mean_df[
    order(feature_mean_df$mean_score, decreasing = FALSE),
    ,
    drop = FALSE
  ]
  feature_plot_features <- feature_mean_df$feature[
    !duplicated(feature_mean_df$title)
  ]

  plots <- list()
  for (feature in feature_plot_features) {
    plots[[feature]] <- FeatureDimPlot(
      srt,
      features = feature,
      reduction = reduction,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      combine = FALSE,
      title = feature_title_map[[feature]],
      subtitle = NULL,
      show_stat = FALSE,
      ...
    )[[1]] +
      ggplot2::labs(title = feature_title_map[[feature]], subtitle = NULL) +
      ggplot2::theme(
        plot.subtitle = ggplot2::element_blank(),
        strip.text = ggplot2::element_blank(),
        strip.text.x = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(),
        strip.background.x = ggplot2::element_blank()
      )
  }

  if (!identical(plot_type, "feature") && isTRUE(plot_boxplot)) {
    plots[["benchmark_boxplot"]] <- feature_boxplot(
      srt = srt,
      features = features,
      palette = palette,
      palcolor = palcolor,
      boxplot_jitter = boxplot_jitter,
      theme_use = theme_use,
      theme_args = theme_args,
      verbose = verbose
    )
  }

  combine_plot_list(
    plots,
    combine = combine,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

benchmark_collect_summary_data <- function(
  srt = NULL,
  data = NULL,
  tool_name = NULL,
  metrics = NULL
) {
  if (!is.null(data)) {
    summary_df <- as.data.frame(data, stringsAsFactors = FALSE)
  } else {
    tool_name <- tool_name %||% names(srt@tools)
    tool_name <- unique(as.character(tool_name))
    if (length(tool_name) == 0) {
      log_message(
        "No benchmark tool entries were available",
        message_type = "error"
      )
    }
    summary_list <- lapply(tool_name, function(tool_nm) {
      if (!tool_nm %in% names(srt@tools)) {
        return(NULL)
      }
      tool_res <- srt@tools[[tool_nm]]
      summary_df <- NULL
      if (
        is.list(tool_res) &&
          "summary" %in% names(tool_res) &&
          is.data.frame(tool_res[["summary"]])
      ) {
        summary_df <- as.data.frame(
          tool_res[["summary"]],
          stringsAsFactors = FALSE
        )
      }
      if (
        is.null(summary_df) &&
          is.list(tool_res) &&
          "metrics" %in% names(tool_res) &&
          is.list(tool_res[["metrics"]]) &&
          is.data.frame(tool_res[["metrics"]][["summary"]])
      ) {
        summary_df <- as.data.frame(
          tool_res[["metrics"]][["summary"]],
          stringsAsFactors = FALSE
        )
      }
      if (is.null(summary_df)) {
        return(NULL)
      }
      summary_df$tool_name <- tool_nm
      if (!"method" %in% colnames(summary_df)) {
        summary_df$method <- tool_res[["integration_method"]] %||%
          tool_res[["method"]] %||%
          tool_res[["label_method"]] %||%
          gsub("_metrics$", "", tool_nm)
      }
      if (!"workflow" %in% colnames(summary_df)) {
        summary_df$workflow <- if (
          grepl("LabelTransfer", tool_nm, ignore.case = TRUE)
        ) {
          "LabelTransfer"
        } else if (grepl("ReferenceMapping", tool_nm, ignore.case = TRUE)) {
          "ReferenceMapping"
        } else if (
          grepl("integration", tool_nm, ignore.case = TRUE) ||
            grepl("_metrics$", tool_nm)
        ) {
          "Integration"
        } else {
          tool_nm
        }
      }
      summary_df
    })
    summary_list <- Filter(Negate(is.null), summary_list)
    if (length(summary_list) == 0) {
      log_message(
        "No summary benchmark data were found in {.arg srt@tools}",
        message_type = "error"
      )
    }
    summary_df <- do.call(rbind, summary_list)
  }

  if (!all(c("metric", "value") %in% colnames(summary_df))) {
    log_message(
      "{.arg data} must contain at least {.val metric} and {.val value} columns",
      message_type = "error"
    )
  }
  if (!"method" %in% colnames(summary_df)) {
    summary_df$method <- "Method1"
  }
  if (!"workflow" %in% colnames(summary_df)) {
    summary_df$workflow <- "Benchmark"
  }
  summary_df$metric <- as.character(summary_df$metric)
  summary_df$method <- as.character(summary_df$method)
  summary_df$workflow <- as.character(summary_df$workflow)
  summary_df$value <- as.numeric(summary_df$value)
  summary_df <- summary_df[!is.na(summary_df$value), , drop = FALSE]

  if (!is.null(metrics)) {
    metrics <- unique(as.character(metrics))
    summary_df <- summary_df[summary_df$metric %in% metrics, , drop = FALSE]
  }
  if (nrow(summary_df) == 0) {
    log_message(
      "No valid summary benchmark rows were available after filtering",
      message_type = "error"
    )
  }

  metric_levels <- metrics %||% unique(summary_df$metric)
  metric_levels <- metric_levels[metric_levels %in% summary_df$metric]
  summary_df$metric <- factor(summary_df$metric, levels = metric_levels)

  method_df <- stats::aggregate(
    value ~ method,
    data = summary_df,
    FUN = mean
  )
  method_df <- method_df[
    order(method_df$value, decreasing = TRUE),
    ,
    drop = FALSE
  ]
  summary_df$method <- factor(summary_df$method, levels = method_df$method)
  summary_df$workflow <- factor(
    summary_df$workflow,
    levels = unique(summary_df$workflow)
  )
  summary_df
}

benchmark_summary_barplot <- function(
  summary_df,
  palette = "Chinese",
  palcolor = NULL,
  theme_use = "theme_scop",
  theme_args = list()
) {
  fill_cols <- spatial_palette_colors(
    levels(summary_df$method),
    palette = palette,
    palcolor = palcolor
  )

  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(
      x = .data[["method"]],
      y = .data[["value"]],
      fill = .data[["method"]]
    )
  ) +
    ggplot2::geom_col(
      width = 0.7,
      color = "black",
      linewidth = 0.2
    ) +
    ggplot2::scale_fill_manual(values = fill_cols, drop = FALSE) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.08))
    ) +
    ggplot2::labs(
      x = "",
      y = "Score"
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      legend.position = "none",
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = plot_grid_line(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
    )

  if (length(levels(summary_df$workflow)) > 1) {
    p <- p + ggplot2::facet_grid(metric ~ workflow, scales = "free_y")
  } else {
    p <- p + ggplot2::facet_wrap(~metric, scales = "free_y")
  }
  p
}

benchmark_summary_funkyheatmap <- function(
  summary_df,
  metrics = NULL,
  verbose = TRUE
) {
  check_r("funkyheatmap", install = FALSE, strict = TRUE, verbose = FALSE)
  funky_heatmap <- get_namespace_fun("funkyheatmap", "funky_heatmap")
  position_arguments <- get_namespace_fun("funkyheatmap", "position_arguments")

  metrics_use <- metrics %||% levels(summary_df$metric)
  metrics_use <- metrics_use[metrics_use %in% as.character(summary_df$metric)]
  wide_df <- stats::reshape(
    as.data.frame(
      summary_df[, c("method", "metric", "value")],
      stringsAsFactors = FALSE
    ),
    idvar = "method",
    timevar = "metric",
    direction = "wide"
  )
  colnames(wide_df) <- sub("^value\\.", "", colnames(wide_df))
  keep_cols <- c("method", metrics_use)
  keep_cols <- keep_cols[keep_cols %in% colnames(wide_df)]
  wide_df <- wide_df[, keep_cols, drop = FALSE]

  column_info <- data.frame(
    id = c("method", metrics_use),
    group = c("", rep("Benchmark", length(metrics_use))),
    name = c("", metrics_use),
    geom = c("text", rep("funkyrect", length(metrics_use))),
    palette = c(NA_character_, rep("score_palette", length(metrics_use))),
    stringsAsFactors = FALSE
  )
  column_info$options <- I(c(
    list(list(hjust = 0, width = 4)),
    rep(list(list(width = 1.8, legend = TRUE)), length(metrics_use))
  ))
  column_info$options <- as.list(column_info$options)

  wide_df <- as.data.frame(wide_df, stringsAsFactors = FALSE)

  tryCatch(
    {
      funky_heatmap(
        data = wide_df,
        column_info = column_info,
        palettes = list(
          score_palette = grDevices::colorRampPalette(
            c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")
          )(100)
        ),
        position_args = position_arguments(expand_xmax = 4)
      )
    },
    error = function(error) {
      log_message(
        "Failed to render {.pkg funkyheatmap}: {.val {conditionMessage(error)}}",
        message_type = "warning",
        verbose = verbose
      )
      benchmark_summary_barplot(summary_df = summary_df)
    }
  )
}

feature_boxplot_labels <- function(features) {
  clean_method_label <- function(x) {
    x <- gsub("_+", "_", x)
    x <- gsub("^_+|_+$", "", x)
    raw_index <- grepl(
      "pca(UMAP2D|TSNE2D|DM2D|PHATE2D|PACMAP2D|TRIMAP2D|LARGEVIS2D|FR2D)?$",
      x,
      ignore.case = FALSE
    )
    x <- sub("UMAP2D$", "", x, ignore.case = TRUE)
    x <- sub("TSNE2D$", "", x, ignore.case = TRUE)
    x <- sub("DM2D$", "", x, ignore.case = TRUE)
    x <- sub("PHATE2D$", "", x, ignore.case = TRUE)
    x <- sub("PACMAP2D$", "", x, ignore.case = TRUE)
    x <- sub("TRIMAP2D$", "", x, ignore.case = TRUE)
    x <- sub("LARGEVIS2D$", "", x, ignore.case = TRUE)
    x <- sub("FR2D$", "", x, ignore.case = TRUE)
    x <- sub("(?<![A-Za-z])pca$", "", x, perl = TRUE)
    x <- sub("(?<![A-Za-z])PCA$", "", x, perl = TRUE)
    x <- sub("lsi$", "", x, ignore.case = FALSE)
    x <- sub("LSI$", "", x, ignore.case = FALSE)
    x <- gsub("^_+|_+$", "", x)
    x[raw_index | grepl("^pca$", x, ignore.case = TRUE)] <- "Raw"
    x[nchar(x) == 0] <- NA_character_
    x
  }

  common_suffix <- function(x) {
    if (length(x) == 0) {
      return("")
    }
    rev_split <- lapply(x, function(val) {
      strsplit(
        paste(rev(strsplit(val, "")[[1]]), collapse = ""),
        ""
      )[[1]]
    })
    min_len <- min(vapply(rev_split, length, integer(1)))
    chars <- character(0)
    for (i in seq_len(min_len)) {
      current <- vapply(rev_split, `[`, character(1), i)
      if (length(unique(current)) != 1) {
        break
      }
      chars <- c(chars, current[1])
    }
    if (length(chars) == 0) {
      return("")
    }
    paste(rev(chars), collapse = "")
  }

  feature_suffix <- common_suffix(features)
  feature_labels <- features
  if (nzchar(feature_suffix)) {
    feature_labels <- sub(
      paste0(gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", feature_suffix), "$"),
      "",
      features
    )
  }
  feature_labels <- gsub("_+$", "", feature_labels)
  feature_labels <- clean_method_label(feature_labels)
  feature_labels[is.na(feature_labels)] <- features[is.na(feature_labels)]
  feature_labels[!nzchar(feature_labels)] <- features[!nzchar(feature_labels)]
  stats::setNames(feature_labels, features)
}


feature_boxplot_data <- function(meta_data, features) {
  plot_list <- lapply(features, function(feature) {
    data.frame(
      feature = feature,
      score = meta_data[[feature]],
      stringsAsFactors = FALSE
    )
  })
  plot_df <- do.call(rbind, plot_list)
  plot_df[!is.na(plot_df$score), , drop = FALSE]
}

feature_boxplot <- function(
  srt,
  features,
  palette = "Chinese",
  palcolor = NULL,
  boxplot_jitter = FALSE,
  theme_use = "theme_scop",
  theme_args = list(),
  verbose = TRUE,
  y_label = "Score",
  empty_message = "No valid observations available for benchmark boxplot"
) {
  plot_df <- feature_boxplot_data(srt@meta.data, features)

  if (nrow(plot_df) == 0) {
    log_message(
      empty_message,
      message_type = "warning",
      verbose = verbose
    )
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void()
    )
  }

  label_map <- feature_boxplot_labels(features)
  plot_df$feature_label <- label_map[plot_df$feature]
  mean_df <- stats::aggregate(
    score ~ feature_label,
    data = plot_df,
    FUN = mean
  )
  mean_df <- mean_df[order(mean_df$score, decreasing = FALSE), , drop = FALSE]
  plot_df$feature_label <- factor(
    plot_df$feature_label,
    levels = mean_df$feature_label
  )
  fill_cols <- spatial_palette_colors(
    levels(plot_df$feature_label),
    palette = palette,
    palcolor = palcolor
  )

  feat_pos <- seq_along(levels(plot_df$feature_label))
  feat_bands <- feat_pos[feat_pos %% 2L == 0L]
  y_rng <- range(plot_df$score, na.rm = TRUE)
  y_brks <- scales::breaks_extended(n = 5L)(y_rng)
  y_brks <- y_brks[
    is.finite(y_brks) &
      y_brks >= y_rng[[1L]] - 1e-8 &
      y_brks <= y_rng[[2L]] + 1e-8
  ]
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data[["feature_label"]],
      y = .data[["score"]],
      fill = .data[["feature_label"]]
    )
  )
  if (length(feat_bands) > 0L) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = feat_bands - 0.5,
        xmax = feat_bands + 0.5,
        ymin = -Inf,
        ymax = Inf,
        fill = "#F3F5F8"
      )
  }
  if (length(y_brks) > 0L) {
    p <- p +
      ggplot2::geom_hline(
        yintercept = y_brks,
        colour = "grey80",
        linetype = "dashed",
        linewidth = 0.3
      )
  }
  p <- p +
    ggplot2::geom_boxplot(
      width = 0.5,
      outlier.shape = NA,
      linewidth = 0.4,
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

  if (
    length(levels(plot_df$feature_label)) >= 2 &&
      "Raw" %in% levels(plot_df$feature_label)
  ) {
    check_r("ggpubr", install = FALSE, strict = TRUE, verbose = FALSE)
    comparisons <- lapply(
      setdiff(levels(plot_df$feature_label), "Raw"),
      function(method) c("Raw", method)
    )
    y_top <- max(plot_df$score, na.rm = TRUE) * 1.2
    p <- p +
      ggpubr::stat_compare_means(
        comparisons = comparisons,
        method = "wilcox.test",
        label = "p.signif",
        step.increase = 0.08,
        tip.length = 0.03,
        size = 3
      ) +
      ggplot2::coord_cartesian(ylim = c(0, y_top))
  }

  p +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_extended(n = 5L)) +
    ggplot2::scale_fill_manual(values = fill_cols, drop = FALSE) +
    ggplot2::labs(
      x = "",
      y = y_label
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      aspect.ratio = 1,
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "none",
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
}
