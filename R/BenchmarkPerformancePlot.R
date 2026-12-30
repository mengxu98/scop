benchmark_opportunities <- function(runs) {
  unique(data.frame(
    dataset = runs$dataset,
    panel = runs$panel_id %||% runs$result_id
  ))
}

benchmark_tradeoff_points <- function(
  collection,
  metrics_use,
  methods,
  cost,
  pareto
) {
  mt <- collection$metrics_long
  available <- mt$metric[
    mt$ranking | (mt$comparable & mt$category == "concordance")
  ]
  metrics <- intersect(metrics_use, unique(available))
  if (!length(metrics)) {
    stop(
      "Select a comparable quality metric for trade-off analysis.",
      call. = FALSE
    )
  }
  cost_rows <- mt[mt$metric == cost & mt$usable & mt$value >= 0, , drop = FALSE]
  if (!nrow(cost_rows)) {
    stop("No finite ", cost, " measurements are available.", call. = FALSE)
  }
  key <- function(x) paste(x$result_id, x$method, sep = "/")
  values <- lapply(metrics, function(name) {
    scores <- mt[
      mt$metric == name & mt$usable & mt$method %in% methods,
      ,
      drop = FALSE
    ]
    i <- match(key(scores), key(cost_rows))
    select <- !is.na(i)
    scores <- scores[select, , drop = FALSE]
    if (!nrow(scores)) {
      return(NULL)
    }
    if (pareto) {
      scores <- benchmark_common_panel(scores, methods)
    }
    if (!nrow(scores)) {
      return(NULL)
    }
    times <- cost_rows[match(key(scores), key(cost_rows)), , drop = FALSE]
    records <- rbind(scores, times)
    cfg <- collection$stats_config
    cfg$n_bootstrap <- 0L
    tabs <- benchmark_collection_summary_tables(
      records,
      collection$runs,
      collection$datasets,
      cfg
    )
    ms <- tabs$method
    y <- ms[ms$metric == name, , drop = FALSE]
    x <- ms[ms$metric == cost, , drop = FALSE]
    x <- x[match(y$method, x$method), , drop = FALSE]
    target <- y$direction == "target"
    y$median[target] <- -y$utility_median[target]
    y$q25[target] <- -y$utility_q75[target]
    y$q75[target] <- -y$utility_q25[target]
    direction <- switch(
      y$direction[1L],
      target = paste("err from", y$target[1L]),
      lower = "lower",
      higher = "higher"
    )
    label <- paste0(unname(benchmark_metric_labels(name)), " (", direction, ")")
    out <- data.frame(
      method = y$method,
      metric = name,
      metric_label = label,
      cost = cost,
      median_rt = x$median,
      q25_rt = x$q25,
      q75_rt = x$q75,
      median_acc = y$median,
      q25_acc = y$q25,
      q75_acc = y$q75,
      utility_acc = y$utility_median,
      n_units = y$n_units_evaluable,
      n_runs = y$n_evaluable_runs,
      stringsAsFactors = FALSE
    )
    out$frontier <- vapply(
      seq_len(nrow(out)),
      function(j) {
        at_least <- out$median_rt <= out$median_rt[j] &
          out$utility_acc >= out$utility_acc[j]
        better <- out$median_rt < out$median_rt[j] |
          out$utility_acc > out$utility_acc[j]
        !any(at_least & better)
      },
      logical(1)
    )
    out
  })
  df <- dplyr::bind_rows(values)
  if (!nrow(df)) {
    stop(
      "No jointly evaluable measurements for the requested comparison.",
      call. = FALSE
    )
  }
  df$method <- factor(df$method, levels = methods)
  df$metric_label <- factor(df$metric_label, levels = unique(df$metric_label))
  df
}

benchmark_collection_tradeoff_plot <- function(
  collection,
  metrics_use,
  method_levels,
  method_colors,
  stat_theme,
  show_pareto = FALSE
) {
  pareto <- isTRUE(show_pareto)
  cost <- if (
    "peak_memory_mb" %in% metrics_use && !"runtime_s" %in% metrics_use
  ) {
    "peak_memory_mb"
  } else {
    "runtime_s"
  }
  df <- benchmark_tradeoff_points(
    collection,
    metrics_use,
    method_levels,
    cost,
    pareto
  )
  use_log <- min(df$median_rt) > 0 &&
    min(df$q25_rt) > 0 &&
    max(df$median_rt) / min(df$median_rt) >= 10
  unit <- if (cost == "runtime_s") {
    "Median runtime (s)"
  } else {
    "Median peak memory (MB)"
  }
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$median_rt, y = .data$median_acc)
  ) +
    ggplot2::facet_wrap(~metric_label, scales = "free_y")
  if (pareto) {
    frontier <- unique(df[
      df$frontier,
      c("metric_label", "median_rt", "median_acc")
    ])
    frontier <- frontier[
      duplicated(frontier$metric_label) |
        duplicated(frontier$metric_label, fromLast = TRUE),
      ,
      drop = FALSE
    ]
    if (nrow(frontier)) {
      p <- p +
        ggplot2::geom_step(
          data = frontier,
          colour = "#64748B",
          linewidth = .5,
          linetype = 2
        )
    }
  } else {
    p <- p +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = .data$q25_rt,
          xend = .data$q75_rt,
          yend = .data$median_acc
        ),
        linewidth = .38,
        colour = "#94A3B8"
      ) +
      ggplot2::geom_segment(
        ggplot2::aes(
          y = .data$q25_acc,
          yend = .data$q75_acc,
          xend = .data$median_rt
        ),
        linewidth = .38,
        colour = "#94A3B8"
      )
  }
  df$label <- as.character(df$method)
  if (pareto) {
    df$label[!df$frontier] <- ""
  }
  p <- p +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$method),
      shape = 21,
      colour = "#1F2937",
      size = 3.7,
      stroke = .5
    ) +
    ggrepel::geom_label_repel(
      data = df,
      ggplot2::aes(label = .data$label),
      size = 2.8,
      seed = 42L,
      fill = grDevices::adjustcolor("white", alpha.f = 0.85),
      label.padding = grid::unit(.12, "lines"),
      linewidth = 0,
      colour = "#1F2937",
      box.padding = .4,
      point.padding = .45,
      min.segment.length = .15,
      segment.colour = "#94A3B8",
      max.overlaps = Inf
    ) +
    ggplot2::scale_fill_manual(values = method_colors, guide = "none")
  if (use_log) {
    p <- p +
      ggplot2::scale_x_log10(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = .21)
      )
  } else {
    p <- p +
      ggplot2::scale_x_continuous(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = .21)
      )
  }
  p +
    ggplot2::scale_y_continuous(
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = .24)
    ) +
    ggplot2::labs(
      title = if (pareto) "Pareto frontier" else "Quality and resource use",
      subtitle = if (pareto) {
        "Non-dominated methods on common runs"
      } else {
        "Matched runs, median and IQR"
      },
      x = if (use_log) paste(unit, "on a log scale") else unit,
      y = NULL
    ) +
    stat_theme +
    ggplot2::theme(
      panel.grid.major = plot_grid_line(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

benchmark_funky_summary <- function(ms, metrics, verbose) {
  ok <- ms[is.finite(ms$utility_median) & ms$comparable, , drop = FALSE]
  if (!nrow(ok)) {
    stop("No comparable values for a normalized heatmap.", call. = FALSE)
  }
  ok$value <- ok$utility_median
  ok$workflow <- "Benchmark"
  df <- benchmark_collect_summary_data(data = ok, metrics = metrics)
  benchmark_summary_funkyheatmap(df, intersect(metrics, ok$metric), verbose)
}

benchmark_run_plot <- function(
  x,
  type,
  metrics,
  palette,
  theme,
  ordered_methods = NULL
) {
  runs <- x$runs
  methods <- unique(c(ordered_methods, as.character(runs$method)))
  mt <- x$metrics_long
  if (type == "failure") {
    state <- ifelse(
      runs$execution_status != "success",
      as.character(runs$execution_status),
      as.character(runs$evaluation_status)
    )
    state[
      state == "failed" & runs$execution_status == "success"
    ] <- "Evaluation failed"
    runs$state <- state
    reasons <- runs$reason %||% rep("", nrow(runs))
    reason <- !is.na(reasons) & nzchar(reasons) & state != "success"
    runs$state[reason] <- paste0(
      state[reason],
      " (",
      gsub("_", " ", reasons[reason], fixed = TRUE),
      ")"
    )
    groups <- benchmark_group_rows(runs, c("method", "state"))
    df <- do.call(
      rbind,
      lapply(groups, function(i) {
        data.frame(
          method = runs$method[i[1L]],
          state = runs$state[i[1L]],
          n = length(i)
        )
      })
    )
    df$method <- factor(df$method, levels = rev(methods))
    values <- unique(df$state)
    colors <- benchmark_collection_palette(values)
    colors[values == "success"] <- "#7BA79D"
    bands <- data.frame(
      ymin = seq_along(methods) - 0.5,
      ymax = seq_along(methods) + 0.5
    )
    bands <- bands[seq_len(nrow(bands)) %% 2L == 1L, , drop = FALSE]
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(y = .data$method, x = .data$n, fill = .data$state)
      ) +
        ggplot2::geom_rect(
          data = bands,
          ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
          xmin = -Inf,
          xmax = Inf,
          fill = "#F8FAFC",
          inherit.aes = FALSE
        ) +
        ggplot2::geom_col(
          width = .58,
          colour = "#1F2937",
          linewidth = .35
        ) +
        ggplot2::geom_text(
          ggplot2::aes(label = .data$n),
          position = ggplot2::position_stack(vjust = 0.5),
          size = 2.8,
          colour = "#1F2937"
        ) +
        ggplot2::scale_fill_manual(values = colors) +
        ggplot2::scale_x_continuous(
          breaks = benchmark_count_breaks,
          expand = ggplot2::expansion(mult = c(0, .06))
        ) +
        ggplot2::labs(
          title = "Execution and evaluation outcomes",
          y = NULL,
          x = "Runs",
          fill = "Outcome"
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major.x = plot_grid_line(),
          legend.position = "bottom",
          legend.text = ggplot2::element_text(size = 8.5)
        )
    )
  }
  if (type == "scaling") {
    resources <- intersect(c("runtime_s", "peak_memory_mb"), metrics)
    if (!length(resources)) {
      resources <- c("runtime_s", "peak_memory_mb")
    }
    df <- mt[
      mt$usable &
        mt$metric %in% resources &
        is.finite(mt$input_size) &
        mt$input_size > 0,
      ,
      drop = FALSE
    ]
    if (!nrow(df)) {
      stop(
        "Scaling requires measured costs and recorded input sizes.",
        call. = FALSE
      )
    }
    df$label <- ifelse(
      df$metric == "runtime_s",
      "Runtime (s)",
      "Peak memory (MB)"
    )
    groups <- benchmark_group_rows(df, c("method", "label", "input_size"))
    points <- do.call(
      rbind,
      lapply(groups, function(i) {
        data.frame(
          method = df$method[i[1L]],
          label = df$label[i[1L]],
          input_size = df$input_size[i[1L]],
          value = stats::median(df$value[i]),
          n = length(i)
        )
      })
    )
    lines <- points[
      stats::ave(
        seq_len(nrow(points)),
        points$method,
        points$label,
        FUN = length
      ) >
        1L,
      ,
      drop = FALSE
    ]
    p <- ggplot2::ggplot(
      points,
      ggplot2::aes(
        x = .data$input_size,
        y = .data$value,
        colour = .data$method,
        fill = .data$method,
        group = .data$method
      )
    )
    if (nrow(lines)) {
      p <- p + ggplot2::geom_line(data = lines, linewidth = .5)
    }
    p <- p +
      ggplot2::scale_x_continuous(
        breaks = if (length(unique(points$input_size)) < 6L) {
          sort(unique(points$input_size))
        } else {
          benchmark_count_breaks
        },
        expand = ggplot2::expansion(mult = 0.12)
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0, NA),
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.04, 0.14))
      )
    return(
      p +
        ggplot2::geom_point(
          shape = 21,
          size = 3.2,
          colour = "#1F2937",
          stroke = .5
        ) +
        ggplot2::scale_colour_manual(
          values = palette,
          breaks = methods,
          guide = "none"
        ) +
        ggplot2::scale_fill_manual(values = palette, breaks = methods) +
        ggplot2::facet_wrap(~label, scales = "free_y") +
        ggplot2::labs(
          title = "Resource use by input size",
          x = "Input units",
          y = NULL,
          fill = "Method"
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major = plot_grid_line()
        )
    )
  }
  if (type == "coverage") {
    scope <- x$opportunities %||% benchmark_opportunities(runs)
    panel <- expand.grid(
      method = methods,
      metric = metrics,
      dataset = unique(scope$dataset),
      stringsAsFactors = FALSE
    )
    observed <- x$dataset_summary
    key <- function(a) paste(a$dataset, a$method, a$metric, sep = "\r")
    idx <- match(key(panel), key(observed))
    panel$n_success <- ifelse(is.na(idx), 0L, observed$n_success[idx])
    panel$n_total <- as.integer(table(scope$dataset)[panel$dataset])
    panel$fraction <- panel$n_success / panel$n_total
    panel$method <- factor(panel$method, levels = rev(methods))
    panel$metric <- factor(
      panel$metric,
      levels = metrics,
      labels = unname(benchmark_metric_labels(metrics))
    )
    border <- ggplot2::calc_element("panel.border", theme)
    if (inherits(border, "element_rect")) {
      border$fill <- NA
    }
    return(
      ggplot2::ggplot(
        panel,
        ggplot2::aes(x = .data$dataset, y = .data$method, fill = .data$fraction)
      ) +
        ggplot2::geom_tile(colour = "white", linewidth = .5) +
        ggplot2::geom_text(
          ggplot2::aes(
            label = paste0(.data$n_success, "/", .data$n_total),
            colour = .data$fraction > .62
          ),
          size = 2.9
        ) +
        ggplot2::scale_colour_manual(
          values = c("TRUE" = "white", "FALSE" = "#1F2937"),
          guide = "none"
        ) +
        ggplot2::scale_fill_gradientn(
          colours = palette_colors(palette = "Reds"),
          limits = c(0, 1),
          labels = scales::label_percent(),
          guide = plot_colorbar(
            barwidth = grid::unit(3.6, "mm"),
            barheight = grid::unit(26, "mm"),
            theme = ggplot2::theme(legend.frame = border)
          )
        ) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
        ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
        ggplot2::coord_fixed() +
        ggplot2::facet_wrap(~metric) +
        ggplot2::labs(
          title = "Evaluable runs",
          x = NULL,
          y = NULL,
          fill = "Coverage"
        ) +
        theme +
        ggplot2::theme(
          axis.ticks = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
        )
    )
  }
  sample_unit <- identical(x$stats_config$inference_unit, "sample")
  df <- if (sample_unit) x$sample_summary else x$dataset_summary
  df <- df[df$metric %in% metrics & is.finite(df$seed_sd), , drop = FALSE]
  if (!nrow(df)) {
    stop(
      "Stability requires at least two recorded seeds on the same partition.",
      call. = FALSE
    )
  }
  df$method <- factor(df$method, levels = rev(methods))
  df$metric <- factor(
    df$metric,
    levels = metrics,
    labels = unname(benchmark_metric_labels(metrics))
  )
  bands <- data.frame(
    ymin = seq_along(methods) - 0.5,
    ymax = seq_along(methods) + 0.5
  )
  bands <- bands[seq_len(nrow(bands)) %% 2L == 1L, , drop = FALSE]
  all_zero <- max(df$seed_sd, na.rm = TRUE) <= 1e-12
  x_scale <- if (all_zero) {
    ggplot2::scale_x_continuous(
      limits = c(0, 0.05),
      breaks = c(0, 0.025, 0.05),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = c(0.05, 0.08))
    )
  } else {
    ggplot2::scale_x_continuous(
      limits = c(0, NA),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = c(0.05, 0.14))
    )
  }
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$seed_sd, y = .data$method, fill = .data$method)
  ) +
    ggplot2::geom_rect(
      data = bands,
      ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
      xmin = -Inf,
      xmax = Inf,
      fill = "#F8FAFC",
      inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitter(width = 0, height = .12, seed = 42),
      shape = 21,
      colour = "#1F2937",
      stroke = .45,
      size = 3.0
    ) +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    x_scale +
    ggplot2::facet_wrap(~metric, scales = "free_x") +
    ggplot2::labs(
      title = "Stability across seeds",
      subtitle = if (sample_unit) {
        "One point per sample"
      } else {
        "One point per dataset"
      },
      x = "Within-partition SD",
      y = NULL
    ) +
    theme +
    ggplot2::theme(
      panel.grid.major.x = plot_grid_line(),
      panel.spacing.x = grid::unit(12, "pt")
    )
}

benchmark_count_breaks <- function(x) {
  v <- scales::breaks_pretty(n = 5L)(x)
  v[is.finite(v) & v == floor(v) & v >= 0]
}
