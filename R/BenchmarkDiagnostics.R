benchmark_diagnostic_hash <- function(x) {
  fields <- c(
    "calibration",
    "per_class",
    "lisi_scores",
    "components",
    "boundaries",
    "curves",
    "per_tf",
    "baseline_precision",
    "spatial_interactions",
    "distance_support",
    "per_celltype",
    "per_feature",
    "intervals",
    "state_rates",
    "profiles",
    "replicates",
    "overlap_jaccard",
    "jaccard",
    "matching",
    "excluded_rows"
  )
  keys <- intersect(fields, names(x$artifacts))
  if (length(keys)) rlang::hash(x$artifacts[keys])
}

benchmark_validate_diagnostics <- function(x) {
  key <- x$provenance[["diagnostic_hash"]]
  if (!is.null(key) && !identical(key, benchmark_diagnostic_hash(x))) {
    stop("The recorded diagnostic evidence has changed.", call. = FALSE)
  }
  z <- x$artifacts[["calibration"]]
  if (identical(x$task, "annotation") && is.data.frame(z) && nrow(z)) {
    if (
      !all(c("method", "n", "confidence", "accuracy", "bin") %in% names(z)) ||
        anyDuplicated(z[c("method", "bin")]) ||
        any(!z$method %in% x$runs$method) ||
        any(!is.finite(z$n) | z$n <= 0 | z$n != floor(z$n)) ||
        any(!is.finite(z$accuracy) | z$accuracy < 0 | z$accuracy > 1) ||
        any(!is.finite(z$confidence) | z$confidence < 0 | z$confidence > 1)
    ) {
      stop("Invalid calibration evidence.", call. = FALSE)
    }
    for (idx in benchmark_group_rows(z, "method")) {
      i <- match(z$method[idx[1L]], x$summary$method)
      score <- stats::weighted.mean(
        abs(z$confidence[idx] - z$accuracy[idx]),
        z$n[idx]
      )
      if (
        !isTRUE(all.equal(
          score,
          x$summary$ECE[i],
          tolerance = 1e-12,
          check.attributes = FALSE
        ))
      ) {
        stop("Calibration bins disagree with the recorded ECE.", call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

benchmark_diagnostic_types <- function(task) {
  switch(
    task,
    annotation = c("calibration"),
    integration = c("batch_mixing", "conservation", "lisi"),
    spatial_domain = c("boundary", "fragmentation"),
    deconvolution = c("composition", "residual", "spatial"),
    grn = c("pr", "roc", "top_k", "per_tf", "evidence"),
    ccc = c("recovery", "colocalization", "distance"),
    cnv = c("cnv_heatmap", "segments", "clones"),
    metabolism = c("pathway", "flux", "balance", "replicates"),
    atac = c(
      "peaks",
      "dar",
      "motif",
      "footprint",
      "reduction",
      "gene_activity",
      "quantification",
      "coaccessibility"
    ),
    multiome = c(
      "prediction",
      "joint_embedding",
      "peak_gene",
      "regulatory_network"
    ),
    character()
  )
}

benchmark_diagnostic_rows <- function(result, key, fields, methods) {
  tbl <- if (key == "predictions") {
    result$predictions
  } else {
    result$artifacts[[key]]
  }
  if (!is.data.frame(tbl) || !all(c("method", fields) %in% names(tbl))) {
    stop(
      "This view requires recorded ",
      key,
      " with ",
      paste(fields, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  tbl <- tbl[tbl$method %in% methods, , drop = FALSE]
  if (!nrow(tbl)) {
    stop("No ", key, " records for the selected methods.", call. = FALSE)
  }
  tbl$method <- factor(tbl$method, levels = methods)
  tbl
}

benchmark_diagnostic_grid <- function(
  df,
  row,
  column,
  score,
  title,
  theme,
  top_n,
  limits = NULL,
  legend = score,
  show_values = TRUE
) {
  if (
    !score %in% names(df) ||
      !is.numeric(df[[score]]) ||
      !any(is.finite(df[[score]]))
  ) {
    stop(
      "No usable ",
      score,
      " observations in the selected results.",
      call. = FALSE
    )
  }
  ids <- unique(as.character(df[[row]]))
  if ("support" %in% names(df)) {
    frequency <- tapply(df$support, as.character(df[[row]]), max, na.rm = TRUE)
    ids <- names(sort(frequency, decreasing = TRUE))
  }
  total <- length(ids)
  ids <- utils::head(ids, top_n)
  subtitle <- if (total > length(ids)) {
    paste(
      "Showing",
      length(ids),
      "of",
      total,
      if ("support" %in% names(df)) "by reference support" else "in input order"
    )
  }
  df <- df[as.character(df[[row]]) %in% ids, , drop = FALSE]
  if (anyDuplicated(df[c(row, column)])) {
    stop("Multiple observations for one heatmap position.", call. = FALSE)
  }
  df[[row]] <- factor(df[[row]], levels = rev(ids))
  df$display <- ifelse(
    is.finite(df[[score]]),
    sprintf("%.2f", df[[score]]),
    "NA"
  )
  border <- ggplot2::calc_element("panel.border", theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }
  diverging <- !is.null(limits) &&
    length(limits) == 2L &&
    is.finite(limits[1L]) &&
    is.finite(limits[2L]) &&
    limits[1L] < 0 &&
    limits[2L] > 0
  fill_scale <- if (diverging) {
    ggplot2::scale_fill_gradient2(
      low = "#2B6CB0",
      mid = "#F8FAFC",
      high = "#C53030",
      midpoint = 0,
      limits = limits,
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    )
  } else {
    ggplot2::scale_fill_gradientn(
      colours = palette_colors(palette = "Reds"),
      limits = limits,
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    )
  }
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data[[column]], y = .data[[row]], fill = .data[[score]])
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = .5) +
    fill_scale +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      fill = legend
    ) +
    theme +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
    )
  if (isTRUE(show_values) && length(ids) <= 18L) {
    high <- limits %||% range(df[[score]], na.rm = TRUE)
    df$ink <- if (diverging) {
      ifelse(
        is.finite(df[[score]]) & abs(df[[score]]) > 0.62 * max(abs(high)),
        "white",
        "#1F2937"
      )
    } else {
      ifelse(
        is.finite(df[[score]]) & df[[score]] > high[1L] + .62 * diff(high),
        "white",
        "#1F2937"
      )
    }
    p <- p +
      ggplot2::geom_text(
        data = df,
        ggplot2::aes(label = .data$display, colour = .data$ink),
        size = 2.9
      ) +
      ggplot2::scale_colour_identity()
  }
  p
}

benchmark_method_distribution <- function(df, field, title, y, colors, theme) {
  df <- df[is.finite(df[[field]]), , drop = FALSE]
  if (!nrow(df)) {
    stop("No evaluable ", field, " observations.", call. = FALSE)
  }
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$method, y = .data[[field]], fill = .data$method)
  ) +
    ggplot2::geom_boxplot(
      width = .58,
      linewidth = .35,
      outlier.size = .65,
      outlier.alpha = .35,
      colour = "#1F2937"
    ) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::labs(title = title, x = NULL, y = y) +
    theme +
    ggplot2::theme(
      panel.grid.major.y = plot_grid_line(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
    )
}

benchmark_diagnostic_plot <- function(
  result,
  type,
  object,
  metrics,
  sort_by,
  show_values,
  palette,
  palcolor,
  theme,
  theme_args,
  dots
) {
  valid <- result$runs$status == "success" &
    result$runs$evaluation_status %in% c("success", "partial")
  if (!any(valid)) {
    stop("No evaluable results for this view.", call. = FALSE)
  }
  selected <- result$runs$method[valid]
  result <- benchmark_filter_methods(result, selected)
  default <- benchmark_default_metrics(
    result,
    unique(as.character(result$metrics$metric))
  )
  methods <- if (length(default)) {
    benchmark_plot_method_levels(result, default, sort_by)
  } else {
    selected
  }
  colors <- benchmark_collection_palette(methods, palette, palcolor)
  task <- result$task
  scenario <- result$provenance$evaluation_policy$scenario %||%
    result$artifacts$scenario
  required <- switch(
    task,
    atac = if (type == "peaks") "peak_calling" else type,
    multiome = type,
    metabolism = if (type == "pathway") {
      "activity"
    } else if (type != "replicates") {
      type
    }
  )
  if (!is.null(required) && !identical(scenario, required)) {
    stop(
      "The ",
      type,
      " view requires the ",
      required,
      " scenario.",
      call. = FALSE
    )
  }
  if (
    !is.null(metrics) &&
      !type %in%
        c(
          "batch_mixing",
          "conservation",
          "lisi",
          "top_k",
          "peak_gene",
          "regulatory_network",
          "coaccessibility",
          "evidence",
          "recovery",
          "peaks"
        )
  ) {
    stop(
      "The ",
      type,
      " view uses fixed diagnostic data. Omit metrics for this view.",
      call. = FALSE
    )
  }
  top_n <- dots$top_n %||% 20L
  benchmark_assert_number(
    top_n,
    "top_n",
    integer = TRUE,
    lower = 1,
    upper = .Machine$integer.max
  )
  rows <- function(key, fields) {
    benchmark_diagnostic_rows(result, key, fields, methods)
  }
  bars <- function(keys, title) {
    chosen <- intersect(
      keys,
      unique(result$metrics$metric[is.finite(result$metrics$value)])
    )
    if (!is.null(metrics)) {
      chosen <- benchmark_table_selection(chosen, metrics, "metrics")
    }
    if (!length(chosen)) {
      stop("No evaluable evidence for ", type, ".", call. = FALSE)
    }
    benchmark_quality_plot(
      result,
      chosen,
      methods,
      show_values,
      palette,
      colors,
      theme,
      theme_args
    ) +
      ggplot2::labs(title = title)
  }
  if (type == "calibration") {
    df <- rows("calibration", c("bin", "n", "confidence", "accuracy"))
    df <- df[
      df$n > 0 & is.finite(df$confidence) & is.finite(df$accuracy),
      ,
      drop = FALSE
    ]
    if (!nrow(df)) {
      stop("No occupied calibration bins.", call. = FALSE)
    }
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$confidence,
        y = .data$accuracy,
        colour = .data$method,
        fill = .data$method,
        group = .data$method
      )
    ) +
      ggplot2::geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2,
        colour = "#64748B",
        linewidth = .5
      )
    trace <- df[
      stats::ave(df$bin, df$method, FUN = length) > 1L,
      ,
      drop = FALSE
    ]
    if (nrow(trace)) {
      p <- p + ggplot2::geom_line(data = trace, linewidth = .55)
    }
    return(
      p +
        ggplot2::geom_point(
          ggplot2::aes(size = .data$n),
          shape = 21,
          colour = "#1F2937",
          stroke = .5,
          alpha = .92
        ) +
        ggplot2::scale_size_area(max_size = 5.5) +
        ggplot2::scale_colour_manual(values = colors, guide = "none") +
        ggplot2::scale_fill_manual(values = colors) +
        ggplot2::guides(
          fill = ggplot2::guide_legend(override.aes = list(size = 3.5))
        ) +
        ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        ggplot2::labs(
          title = "Probability calibration",
          x = "Mean confidence",
          y = "Observed accuracy",
          fill = "Method",
          size = "Cells"
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major = plot_grid_line()
        )
    )
  }
  if (type == "batch_mixing") {
    return(bars(
      result$metrics$metric[result$metrics$category == "batch"],
      "Batch mixing"
    ))
  }
  if (type == "conservation") {
    return(bars(
      result$metrics$metric[result$metrics$category %in% c("bio", "rare")],
      "Biological conservation"
    ))
  }
  if (type == "lisi") {
    scores <- result$artifacts$lisi_scores
    requested <- benchmark_table_selection(
      c("iLISI", "cLISI"),
      metrics,
      "LISI metrics"
    )
    df <- dplyr::bind_rows(lapply(
      intersect(methods, names(scores)),
      function(m) {
        z <- scores[[m]]
        if (is.null(z) || !nrow(z)) {
          return(NULL)
        }
        keys <- c("iLISI", "cLISI")[seq_len(ncol(z))]
        dplyr::bind_rows(lapply(which(keys %in% requested), function(i) {
          data.frame(
            method = m,
            index = if (i == 1L) "Batch LISI" else "Cell type LISI",
            LISI = z[, i]
          )
        }))
      }
    ))
    if (!nrow(df)) {
      stop("No per-cell LISI scores were saved.", call. = FALSE)
    }
    df$method <- factor(df$method, levels = methods)
    return(
      benchmark_method_distribution(
        df,
        "LISI",
        "Local label diversity",
        "Raw LISI",
        colors,
        theme
      ) +
        ggplot2::facet_wrap(~index, scales = "free_y")
    )
  }
  if (task %in% c("deconvolution", "spatial_domain")) {
    return(benchmark_spatial_diagnostics(
      result,
      type,
      methods,
      colors,
      theme,
      object,
      dots,
      top_n
    ))
  }
  if (type %in% c("pr", "roc")) {
    return(benchmark_grn_pr_roc_plot(
      result,
      methods,
      palette,
      colors,
      theme,
      theme_args,
      panel = type
    ))
  }
  if (
    type %in% c("top_k", "peak_gene", "regulatory_network", "coaccessibility")
  ) {
    top <- result$provenance$evaluation_policy$k_used
    title <- switch(
      type,
      peak_gene = "Peak-to-gene recovery",
      coaccessibility = "Co-accessibility recovery",
      regulatory_network = "Regulatory network recovery",
      if (isTRUE(is.finite(top))) {
        paste("Top", top, "edge recovery")
      } else {
        "Top edge recovery"
      }
    )
    keys <- c("precision_topK", "recall_topK", "F1_topK")
    if (type != "top_k") {
      keys <- c("AUPRC", "AUROC", keys)
    }
    return(bars(keys, title))
  }
  if (type == "per_tf") {
    df <- rows("per_tf", c("regulator", "n_positive", "AUPRC"))
    df$support <- df$n_positive
    return(benchmark_diagnostic_grid(
      df,
      "regulator",
      "method",
      "AUPRC",
      "Recovery by regulator",
      theme,
      top_n,
      c(0, 1),
      "AUPRC",
      show_values
    ))
  }
  if (type == "evidence") {
    return(bars(
      result$metrics$metric[
        result$metrics$category %in% c("binding", "response")
      ],
      "Independent network evidence"
    ))
  }
  if (type == "recovery") {
    return(bars(
      c("precision", "recall", "F1"),
      "Reference interaction recovery"
    ))
  }
  if (type == "colocalization") {
    df <- rows(
      "spatial_interactions",
      c("sender", "receiver", "colocalization")
    )
    return(benchmark_method_distribution(
      df,
      "colocalization",
      "Ligand and receptor colocalization",
      "Positive neighbor fraction",
      colors,
      theme
    ))
  }
  if (type == "distance") {
    df <- rows("distance_support", c("distance_band", "support"))
    df$distance_band <- factor(
      df$distance_band,
      levels = unique(df$distance_band)
    )
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = .data$distance_band,
          y = .data$support,
          fill = .data$method
        )
      ) +
        ggplot2::geom_col(position = "dodge", width = .72) +
        ggplot2::scale_fill_manual(values = colors) +
        ggplot2::labs(
          title = "Spatial support by distance",
          x = "Distance interval",
          y = "Supported fraction",
          fill = "Method"
        ) +
        theme
    )
  }
  if (task == "cnv") {
    return(benchmark_cnv_diagnostics(result, type, methods, theme))
  }
  benchmark_profile_diagnostics(
    result,
    type,
    methods,
    colors,
    theme,
    top_n,
    bars,
    show_values
  )
}
