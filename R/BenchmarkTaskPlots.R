benchmark_annotation_confusion_plot <- function(
  result,
  method_levels,
  theme_use,
  theme_args,
  nrow = NULL,
  ncol = NULL
) {
  preds <- result$predictions
  if (
    !is.data.frame(preds) ||
      nrow(preds) == 0L ||
      !all(c("gold_standard", "method", "prediction") %in% colnames(preds))
  ) {
    log_message(
      "{.arg plot_type = 'confusion'} requires per-cell annotation predictions in {.code result$predictions}",
      message_type = "error"
    )
  }
  preds <- preds[
    !is.na(preds$gold_standard) &
      nzchar(as.character(preds$gold_standard)) &
      preds$method %in% method_levels,
    ,
    drop = FALSE
  ]
  if (nrow(preds) == 0L) {
    return(benchmark_empty_panel(
      "Annotation confusion matrices",
      "No valid cell annotations available"
    ))
  }

  pred_vals <- as.character(preds$prediction)
  rejected <- is.na(pred_vals) | !nzchar(pred_vals)
  if (!is.null(preds$assigned)) {
    rejected <- rejected | !preds$assigned %in% TRUE
  }
  truth_levels <- unique(as.character(preds$gold_standard))
  pred_levels <- unique(c(truth_levels, pred_vals[!rejected]))
  if (any(rejected)) {
    pred_levels <- make.unique(c(pred_levels, "Unassigned"))
    pred_vals[rejected] <- pred_levels[length(pred_levels)]
  }
  preds$prediction <- pred_vals
  methods_use <- intersect(method_levels, unique(as.character(preds$method)))

  rows <- lapply(methods_use, function(m) {
    sub <- preds[preds$method == m, , drop = FALSE]
    tab <- table(
      truth = factor(sub$gold_standard, levels = truth_levels),
      predicted = factor(sub$prediction, levels = pred_levels)
    )
    mat <- unclass(tab)
    rs <- rowSums(mat)
    prop <- mat
    pos <- rs > 0
    prop[pos, ] <- sweep(mat[pos, , drop = FALSE], 1L, rs[pos], "/")
    df <- as.data.frame(as.table(prop), stringsAsFactors = FALSE)
    colnames(df) <- c("truth", "predicted", "proportion")
    df$method <- m
    df
  })
  plot_df <- do.call(rbind, rows)
  plot_df$method <- factor(plot_df$method, levels = methods_use)
  plot_df$truth <- factor(plot_df$truth, levels = rev(truth_levels))
  plot_df$predicted <- factor(plot_df$predicted, levels = pred_levels)

  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }

  text_size <- if (length(pred_levels) >= 5L) 2.35 else 2.75
  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data[["predicted"]],
      y = .data[["truth"]],
      fill = .data[["proportion"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.45) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = ifelse(
          .data[["proportion"]] >= 0.01,
          sprintf("%.2f", .data[["proportion"]]),
          ""
        ),
        color = ifelse(.data[["proportion"]] > 0.62, "light", "dark")
      ),
      size = text_size,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = c(light = "white", dark = "#1F2937")) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::facet_wrap(
      ~method,
      nrow = nrow,
      ncol = ncol %||% min(length(methods_use), 3L)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Annotation confusion matrices",
      x = "Predicted label",
      y = "Ground truth",
      fill = "Row\nrecall"
    ) +
    plot_theme +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "plain",
        margin = ggplot2::margin(b = 8)
      ),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, vjust = 1),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", color = "black"),
      legend.title = ggplot2::element_text(lineheight = 0.95)
    )
}

benchmark_annotation_per_class_plot <- function(
  result,
  method_levels,
  theme_use,
  theme_args,
  metric = "f1",
  show_values = TRUE,
  top_n = NULL
) {
  metric <- match.arg(
    tolower(as.character(metric)[1L]),
    c("f1", "recall", "precision")
  )
  if (!is.null(top_n)) {
    benchmark_assert_number(
      top_n,
      "top_n",
      integer = TRUE,
      lower = 1,
      upper = .Machine$integer.max
    )
  }
  pc <- result$artifacts$per_class
  if (
    !is.data.frame(pc) ||
      nrow(pc) == 0L ||
      !all(c("method", "class", metric) %in% colnames(pc))
  ) {
    preds <- result$predictions
    if (!is.data.frame(preds) || nrow(preds) == 0L) {
      log_message(
        "{.arg plot_type = 'per_class'} requires per-class tables or {.code result$predictions}",
        message_type = "error"
      )
    }
    methods_use <- intersect(method_levels, unique(as.character(preds$method)))
    pc <- do.call(
      rbind,
      lapply(methods_use, function(m) {
        sub <- preds[preds$method == m, , drop = FALSE]
        ev <- benchmark_compute_annotation_metrics(
          prediction = sub$prediction,
          truth = sub$gold_standard
        )
        out <- ev$per_class
        if (nrow(out) > 0L) {
          out$method <- m
        }
        out
      })
    )
  }
  if (!is.data.frame(pc) || nrow(pc) == 0L || !metric %in% colnames(pc)) {
    return(benchmark_empty_panel(
      "Per-class performance",
      "No per-class annotation metrics available"
    ))
  }

  methods_use <- intersect(method_levels, unique(as.character(pc$method)))
  pc <- pc[pc$method %in% methods_use, , drop = FALSE]
  total_classes <- length(unique(as.character(pc$class)))
  subtitle <- NULL
  if (!is.null(top_n) && total_classes > top_n) {
    if ("support" %in% colnames(pc)) {
      freq <- tapply(pc$support, as.character(pc$class), max, na.rm = TRUE)
      keep_cls <- utils::head(names(sort(freq, decreasing = TRUE)), top_n)
      subtitle <- paste(
        "Showing",
        length(keep_cls),
        "of",
        total_classes,
        "by reference support"
      )
    } else {
      keep_cls <- utils::head(unique(as.character(pc$class)), top_n)
      subtitle <- paste("Showing", length(keep_cls), "of", total_classes)
    }
    pc <- pc[as.character(pc$class) %in% keep_cls, , drop = FALSE]
  }
  class_means <- stats::aggregate(
    stats::as.formula(paste(metric, "~ class")),
    data = pc,
    FUN = mean
  )
  class_order <- class_means$class[order(
    class_means[[metric]],
    decreasing = FALSE
  )]
  pc$class <- factor(pc$class, levels = class_order)
  pc$method <- factor(pc$method, levels = methods_use)
  pc$score_val <- pc[[metric]]

  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }
  title_txt <- switch(
    metric,
    f1 = "Per-class F1 performance",
    recall = "Per-class recall performance",
    precision = "Per-class precision performance"
  )
  fill_txt <- switch(
    metric,
    f1 = "F1 score",
    recall = "Recall",
    precision = "Precision"
  )

  p <- ggplot2::ggplot(
    pc,
    ggplot2::aes(
      x = .data[["method"]],
      y = .data[["class"]],
      fill = .data[["score_val"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title_txt,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      fill = fill_txt
    ) +
    plot_theme +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
    )
  if (isTRUE(show_values)) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(
          label = ifelse(
            is.finite(.data[["score_val"]]),
            sprintf("%.2f", .data[["score_val"]]),
            "NA"
          ),
          color = ifelse(
            is.finite(.data[["score_val"]]) & .data[["score_val"]] > 0.65,
            "light",
            "dark"
          )
        ),
        size = 2.9,
        show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = c(light = "white", dark = "#1F2937"))
  }
  p
}

benchmark_deconvolution_correlation_plot <- function(
  result,
  method_levels,
  palette,
  palcolor,
  theme_use,
  theme_args,
  nrow = NULL,
  ncol = NULL
) {
  preds <- result$predictions
  if (
    !is.data.frame(preds) ||
      nrow(preds) == 0L ||
      !all(c("method", "cell_type", "predicted", "truth") %in% colnames(preds))
  ) {
    log_message(
      "{.arg plot_type = 'correlation'} requires proportion predictions in {.code result$predictions}",
      message_type = "error"
    )
  }
  methods_use <- intersect(method_levels, unique(as.character(preds$method)))
  df <- preds[
    preds$method %in%
      methods_use &
      is.finite(preds$predicted) &
      is.finite(preds$truth),
    ,
    drop = FALSE
  ]
  if (nrow(df) == 0L) {
    return(benchmark_empty_panel(
      "Deconvolution concordance",
      "No valid proportion predictions available"
    ))
  }

  label_map <- stats::setNames(
    vapply(
      methods_use,
      function(m) {
        row <- result$summary[result$summary$method == m, , drop = FALSE]
        if (nrow(row) == 0L) {
          return(m)
        }
        sprintf(
          "%s\nr = %.2f, RMSE = %.3f",
          m,
          row$Pearson[[1L]],
          row$RMSE[[1L]]
        )
      },
      character(1)
    ),
    methods_use
  )
  df$method_panel <- factor(
    unname(label_map[as.character(df$method)]),
    levels = unname(label_map[methods_use])
  )
  ct_levels <- unique(as.character(df$cell_type))
  df$cell_type <- factor(df$cell_type, levels = ct_levels)
  cols <- spatial_palette_colors(
    ct_levels,
    palette = palette %||% "Chinese",
    palcolor = palcolor
  )

  interior_grid <- c(0.25, 0.5, 0.75)
  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[["truth"]],
      y = .data[["predicted"]],
      color = .data[["cell_type"]]
    )
  ) +
    ggplot2::geom_vline(
      xintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::geom_hline(
      yintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::annotate(
      "segment",
      x = 0,
      y = 0,
      xend = 1,
      yend = 1,
      linetype = "dashed",
      color = "#64748B",
      linewidth = 0.45
    ) +
    ggplot2::geom_point(size = 1.6, alpha = 0.72, stroke = 0) +
    ggplot2::scale_color_manual(values = cols, drop = FALSE) +
    ggplot2::guides(
      color = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.03)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.03)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::facet_wrap(
      ~method_panel,
      nrow = nrow,
      ncol = ncol %||% min(length(methods_use), 4L)
    ) +
    ggplot2::labs(
      title = "Predicted vs ground-truth proportions",
      x = "Ground-truth proportion",
      y = "Predicted proportion",
      color = "Cell type"
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "plain",
        margin = ggplot2::margin(b = 8)
      ),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        face = "plain",
        color = "black",
        lineheight = 1.15
      )
    )
}

benchmark_deconvolution_celltype_error_plot <- function(
  result,
  method_levels,
  theme_use,
  theme_args
) {
  pc <- result$artifacts$per_celltype
  if (
    !is.data.frame(pc) ||
      nrow(pc) == 0L ||
      !all(c("method", "cell_type", "RMSE") %in% colnames(pc))
  ) {
    log_message(
      "{.arg plot_type = 'celltype_error'} requires per-cell-type error metrics in {.code result$artifacts$per_celltype}",
      message_type = "error"
    )
  }
  methods_use <- intersect(method_levels, unique(as.character(pc$method)))
  pc <- pc[pc$method %in% methods_use, , drop = FALSE]
  ct_means <- stats::aggregate(RMSE ~ cell_type, data = pc, FUN = mean)
  ct_order <- ct_means$cell_type[order(ct_means$RMSE, decreasing = TRUE)]
  pc$cell_type <- factor(pc$cell_type, levels = ct_order)
  pc$method <- factor(pc$method, levels = methods_use)

  max_err <- max(pc$RMSE[is.finite(pc$RMSE)], 0.1)
  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }

  ggplot2::ggplot(
    pc,
    ggplot2::aes(
      x = .data[["method"]],
      y = .data[["cell_type"]],
      fill = .data[["RMSE"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = ifelse(
          is.finite(.data[["RMSE"]]),
          sprintf("%.3f", .data[["RMSE"]]),
          "NA"
        ),
        color = ifelse(
          is.finite(.data[["RMSE"]]) & .data[["RMSE"]] > max_err * 0.65,
          "light",
          "dark"
        )
      ),
      size = 2.9,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = c(light = "white", dark = "#1F2937")) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = c(0, max_err),
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Per-cell-type deconvolution error",
      x = NULL,
      y = NULL,
      fill = "RMSE"
    ) +
    plot_theme +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
    )
}

benchmark_grn_pr_roc_plot <- function(
  result,
  method_levels,
  palette,
  palcolor,
  theme_use,
  theme_args,
  panel = "both"
) {
  curves <- result$artifacts$curves
  if (
    !is.data.frame(curves) ||
      nrow(curves) == 0L ||
      !all(
        c("method", "recall", "precision", "fpr", "tpr") %in% colnames(curves)
      )
  ) {
    log_message(
      "{.arg plot_type = 'pr_roc'} requires curve data in {.code result$artifacts$curves}",
      message_type = "error"
    )
  }
  methods_use <- intersect(method_levels, unique(as.character(curves$method)))
  curves <- curves[curves$method %in% methods_use, , drop = FALSE]
  curves$method <- factor(curves$method, levels = methods_use)
  cols <- spatial_palette_colors(
    methods_use,
    palette = palette %||% "Chinese",
    palcolor = palcolor
  )

  pr_labels <- stats::setNames(
    vapply(
      methods_use,
      function(m) {
        row <- result$summary[result$summary$method == m, , drop = FALSE]
        val <- if (nrow(row) > 0L && "AUPRC" %in% colnames(row)) {
          row$AUPRC[[1L]]
        } else {
          NA_real_
        }
        if (is.finite(val)) sprintf("%s (%.2f)", m, val) else m
      },
      character(1)
    ),
    methods_use
  )
  roc_labels <- stats::setNames(
    vapply(
      methods_use,
      function(m) {
        row <- result$summary[result$summary$method == m, , drop = FALSE]
        val <- if (nrow(row) > 0L && "AUROC" %in% colnames(row)) {
          row$AUROC[[1L]]
        } else {
          NA_real_
        }
        if (is.finite(val)) sprintf("%s (%.2f)", m, val) else m
      },
      character(1)
    ),
    methods_use
  )

  panel_data <- function(x, y, metric) {
    valid <- result$summary$method[is.finite(result$summary[[metric]])]
    d <- curves[
      curves$method %in%
        valid &
        is.finite(curves[[x]]) &
        is.finite(curves[[y]]),
      ,
      drop = FALSE
    ]
    d$method <- droplevels(d$method)
    d
  }
  pr <- panel_data("recall", "precision", "AUPRC")
  roc <- panel_data("fpr", "tpr", "AUROC")
  if (panel == "pr" && !nrow(pr)) {
    stop("No evaluable precision-recall curves.", call. = FALSE)
  }
  if (panel == "roc" && !nrow(roc)) {
    stop(
      "No evaluable ROC curves. Positive and negative references are required.",
      call. = FALSE
    )
  }
  interior_grid <- c(0.25, 0.5, 0.75)
  base_p <- result$artifacts$baseline_precision
  p_pr <- ggplot2::ggplot(
    pr,
    ggplot2::aes(
      x = .data[["recall"]],
      y = .data[["precision"]],
      color = .data[["method"]]
    )
  ) +
    ggplot2::geom_vline(
      xintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::geom_hline(
      yintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    )
  if (is.numeric(base_p) && length(base_p) == 1L && is.finite(base_p)) {
    p_pr <- p_pr +
      ggplot2::annotate(
        "segment",
        x = 0,
        xend = 1,
        y = base_p,
        yend = base_p,
        linetype = "dashed",
        color = "#94A3B8",
        linewidth = 0.45
      )
  }
  p_pr <- p_pr +
    ggplot2::geom_step(direction = "vh", linewidth = 0.95, alpha = 0.92) +
    ggplot2::scale_color_manual(
      values = cols,
      labels = pr_labels,
      drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.025)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.025)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Precision-Recall",
      x = "Recall",
      y = "Precision",
      color = "Method (AUPRC)"
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  p_roc <- ggplot2::ggplot(
    roc,
    ggplot2::aes(
      x = .data[["fpr"]],
      y = .data[["tpr"]],
      color = .data[["method"]]
    )
  ) +
    ggplot2::geom_vline(
      xintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::geom_hline(
      yintercept = interior_grid,
      colour = "grey80",
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::annotate(
      "segment",
      x = 0,
      y = 0,
      xend = 1,
      yend = 1,
      linetype = "dashed",
      color = "#94A3B8",
      linewidth = 0.45
    ) +
    ggplot2::geom_line(linewidth = 0.95, alpha = 0.92) +
    ggplot2::scale_color_manual(
      values = cols,
      labels = roc_labels,
      drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.025)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = 0.025)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "ROC",
      x = "False positive rate",
      y = "True positive rate",
      color = "Method (AUROC)"
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  check_area <- function(d, metric) {
    any(vapply(
      split(d, d$method),
      function(z) {
        area <- if (metric == "AUPRC") {
          sum(diff(z$recall) * z$precision[-1L])
        } else {
          sum(diff(z$fpr) * (z$tpr[-1L] + z$tpr[-nrow(z)]) * .5)
        }
        abs(
          area -
            result$summary[[metric]][match(z$method[1L], result$summary$method)]
        ) >
          1e-8
      },
      logical(1)
    ))
  }
  if (!nrow(pr)) {
    p_pr <- benchmark_empty_panel(
      "Precision-Recall",
      "No evaluable precision-recall curves"
    )
  } else if (check_area(pr, "AUPRC")) {
    p_pr <- p_pr +
      ggplot2::labs(caption = "Sampled thresholds. AUPRC uses all thresholds.")
  }
  if (!nrow(roc)) {
    p_roc <- benchmark_empty_panel(
      "ROC",
      "Positive and negative references are required"
    )
  } else if (check_area(roc, "AUROC")) {
    p_roc <- p_roc +
      ggplot2::labs(caption = "Sampled thresholds. AUROC uses all thresholds.")
  }
  if (panel == "pr") {
    return(p_pr)
  }
  if (panel == "roc") {
    return(p_roc)
  }
  patchwork::wrap_plots(p_pr, p_roc, nrow = 1L)
}

benchmark_jaccard_heatmap_panel <- function(
  mat,
  method_levels,
  title,
  fill_label,
  theme_use,
  theme_args
) {
  if (!is.matrix(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
    return(benchmark_empty_panel(title, "No pairwise overlap matrix available"))
  }
  methods_use <- intersect(method_levels, rownames(mat))
  if (length(methods_use) == 0L) {
    return(benchmark_empty_panel(
      title,
      "No selected methods have an overlap estimate"
    ))
  }
  mat <- mat[methods_use, methods_use, drop = FALSE]
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(df) <- c("row_method", "col_method", "jaccard")
  df$row_method <- factor(df$row_method, levels = rev(methods_use))
  df$col_method <- factor(df$col_method, levels = methods_use)

  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[["col_method"]],
      y = .data[["row_method"]],
      fill = .data[["jaccard"]]
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = ifelse(
          is.finite(.data[["jaccard"]]),
          sprintf("%.2f", .data[["jaccard"]]),
          "NA"
        ),
        color = ifelse(
          is.finite(.data[["jaccard"]]) & .data[["jaccard"]] > 0.65,
          "light",
          "dark"
        )
      ),
      size = 3,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = c(light = "white", dark = "#1F2937")) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      x = NULL,
      y = NULL,
      fill = fill_label
    ) +
    plot_theme +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1),
      legend.title = ggplot2::element_text(lineheight = 0.95)
    )
}

benchmark_grn_overlap_plot <- function(
  result,
  method_levels,
  theme_use,
  theme_args
) {
  mat <- result$artifacts$overlap_jaccard
  benchmark_jaccard_heatmap_panel(
    mat = mat,
    method_levels = method_levels,
    title = "Top-edge overlap (Jaccard)",
    fill_label = "Jaccard\nindex",
    theme_use = theme_use,
    theme_args = theme_args
  )
}

benchmark_ccc_concordance_plot <- function(
  result,
  method_levels,
  palette,
  palcolor,
  theme_use,
  theme_args
) {
  p_hm <- benchmark_jaccard_heatmap_panel(
    mat = result$artifacts$jaccard,
    method_levels = method_levels,
    title = "Pairwise CCC concordance",
    fill_label = "Jaccard\nindex",
    theme_use = theme_use,
    theme_args = theme_args
  )

  ok <- result$summary[
    result$summary$status == "success" &
      result$summary$method %in% method_levels,
    ,
    drop = FALSE
  ]
  if (nrow(ok) == 0L || !"n_interactions" %in% colnames(ok)) {
    return(p_hm)
  }
  methods_use <- intersect(method_levels, ok$method)
  method_breaks <- seq_along(rev(methods_use))
  names(method_breaks) <- rev(methods_use)
  ok$method <- factor(ok$method, levels = methods_use)
  ok$method_position <- as.numeric(unname(
    method_breaks[as.character(ok$method)]
  ))
  cols <- spatial_palette_colors(
    methods_use,
    palette = palette %||% "Chinese",
    palcolor = palcolor
  )
  y_pad <- 0.44
  bands <- unname(method_breaks[seq_along(method_breaks) %% 2L == 0L])
  max_n <- max(ok$n_interactions, na.rm = TRUE)
  x_breaks <- scales::breaks_pretty(n = 5L)(c(0, max_n))
  x_breaks <- x_breaks[
    is.finite(x_breaks) & x_breaks >= 0 & x_breaks <= max_n * 1.15
  ]

  p_bar <- ggplot2::ggplot(
    ok,
    ggplot2::aes(
      x = .data[["n_interactions"]],
      y = .data[["method_position"]],
      fill = .data[["method"]]
    )
  )
  if (length(bands) > 0L) {
    p_bar <- p_bar +
      ggplot2::annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = pmax(bands - 0.5, min(method_breaks) - y_pad),
        ymax = pmin(bands + 0.5, max(method_breaks) + y_pad),
        fill = "#F3F5F8"
      )
  }
  x_grid <- x_breaks[x_breaks > 0]
  if (length(x_grid) > 0L) {
    p_bar <- p_bar +
      ggplot2::geom_vline(
        xintercept = x_grid,
        colour = "grey80",
        linetype = "dashed",
        linewidth = 0.3
      )
  }
  bar_aspect <- min(max(0.115 * length(methods_use), 0.38), 0.85)
  p_bar <- p_bar +
    ggplot2::geom_col(
      orientation = "y",
      width = 0.72,
      color = "#1F2937",
      linewidth = 0.28,
      alpha = 0.90
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = as.character(.data[["n_interactions"]])),
      hjust = -0.15,
      size = 2.7,
      color = "#1F2937"
    ) +
    ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      expand = ggplot2::expansion(mult = c(0, 0.16))
    ) +
    ggplot2::scale_y_continuous(
      breaks = method_breaks,
      labels = benchmark_wrap_method(names(method_breaks)),
      expand = ggplot2::expansion(add = y_pad)
    ) +
    ggplot2::labs(
      title = "Inferred interactions",
      x = "Number of interactions",
      y = NULL
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      aspect.ratio = if ("aspect.ratio" %in% names(theme_args)) {
        theme_args$aspect.ratio
      } else {
        bar_aspect
      },
      legend.position = "none",
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )

  patchwork::wrap_plots(
    p_hm,
    benchmark_free_panel(p_bar),
    nrow = 1L,
    widths = c(1.15, 1.05)
  )
}
