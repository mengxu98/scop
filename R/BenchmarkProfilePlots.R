benchmark_cnv_diagnostics <- function(result, type, methods, theme) {
  rows <- function(key, fields) {
    benchmark_diagnostic_rows(result, key, fields, methods)
  }
  if (type == "clones") {
    df <- rows("predictions", c("reference_clone", "clone"))
    valid <- !is.na(df$reference_clone)
    if (!any(valid & !is.na(df$clone))) {
      stop("No comparable clone assignments.", call. = FALSE)
    }
    df <- df[valid, , drop = FALSE]
    measured <- unique(as.character(df$method[!is.na(df$clone)]))
    df <- df[df$method %in% measured, , drop = FALSE]
    df$clone <- as.character(df$clone)
    labels <- unique(df$clone[!is.na(df$clone)])
    df$clone[is.na(df$clone)] <- make.unique(c(labels, "Unassigned"))[
      length(labels) + 1L
    ]
    counts <- as.data.frame(
      table(
        method = droplevels(df$method),
        reference = df$reference_clone,
        clone = df$clone
      ),
      stringsAsFactors = FALSE
    )
    max_n <- max(counts$Freq, na.rm = TRUE)
    counts$label <- ifelse(counts$Freq > 0, as.character(counts$Freq), "")
    counts$ink <- ifelse(
      max_n > 0 & counts$Freq > 0.62 * max_n,
      "white",
      "#1F2937"
    )
    border <- ggplot2::calc_element("panel.border", theme)
    if (inherits(border, "element_rect")) {
      border$fill <- NA
    }
    return(
      ggplot2::ggplot(
        counts,
        ggplot2::aes(x = .data$clone, y = .data$reference, fill = .data$Freq)
      ) +
        ggplot2::geom_tile(colour = "white", linewidth = .5) +
        ggplot2::geom_text(
          ggplot2::aes(label = .data$label, colour = .data$ink),
          size = 2.9,
          show.legend = FALSE
        ) +
        ggplot2::scale_colour_identity() +
        ggplot2::scale_fill_gradientn(
          colours = palette_colors(palette = "Reds"),
          limits = c(0, max(1, max_n)),
          guide = plot_colorbar(
            barwidth = grid::unit(3.6, "mm"),
            barheight = grid::unit(26, "mm"),
            theme = ggplot2::theme(legend.frame = border)
          )
        ) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
        ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
        ggplot2::coord_fixed() +
        ggplot2::facet_wrap(~method) +
        ggplot2::labs(
          title = "Clone assignments",
          x = "Estimated clone",
          y = "Reference clone",
          fill = "Cells"
        ) +
        theme +
        ggplot2::theme(
          axis.ticks = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1)
        )
    )
  }
  if (type == "segments") {
    df <- rows("state_rates", c("state", "precision", "recall", "F1"))
    values <- dplyr::bind_rows(lapply(
      c("precision", "recall", "F1"),
      function(k) {
        data.frame(
          method = df$method,
          state = df$state,
          metric = k,
          value = df[[k]],
          stringsAsFactors = FALSE
        )
      }
    ))
    values$metric <- factor(
      values$metric,
      levels = c("precision", "recall", "F1"),
      labels = c("Precision", "Recall", "F1")
    )
    return(
      ggplot2::ggplot(
        values,
        ggplot2::aes(x = .data$metric, y = .data$value, fill = .data$state)
      ) +
        ggplot2::geom_col(
          position = ggplot2::position_dodge(width = 0.74),
          width = .68,
          colour = "#1F2937",
          linewidth = .35,
          na.rm = TRUE
        ) +
        ggplot2::scale_fill_manual(
          values = c(gain = "#C35D47", neutral = "#BDC8CB", loss = "#30759A")
        ) +
        ggplot2::scale_y_continuous(
          limits = c(0, 1),
          expand = ggplot2::expansion(mult = c(0, 0.05))
        ) +
        ggplot2::facet_wrap(~method) +
        ggplot2::labs(
          title = "Copy number recovery by genomic coverage",
          x = NULL,
          y = "Score",
          fill = "State"
        ) +
        theme +
        ggplot2::theme(
          panel.grid.major.y = plot_grid_line()
        )
    )
  }
  if (
    is.data.frame(result$artifacts$intervals) &&
      nrow(result$artifacts$intervals)
  ) {
    df <- rows(
      "intervals",
      c("cell", "chr", "start", "end", "prediction", "gold_standard")
    )
    df$cell_index <- match(df$cell, unique(df$cell))
    reference <- df
    reference$track <- "Reference"
    reference$state <- reference$gold_standard
    df$track <- "Estimate"
    df$state <- df$prediction
    tracks <- rbind(reference, df)
    tracks$track <- factor(tracks$track, levels = c("Reference", "Estimate"))
    return(
      ggplot2::ggplot(
        tracks,
        ggplot2::aes(
          xmin = .data$start,
          xmax = .data$end + 1,
          ymin = .data$cell_index - .5,
          ymax = .data$cell_index + .5,
          fill = .data$state
        )
      ) +
        ggplot2::geom_rect() +
        ggplot2::facet_grid(
          method + track ~ chr,
          scales = "free_x",
          space = "free_x"
        ) +
        ggplot2::scale_fill_manual(
          values = c(gain = "#C35D47", neutral = "#DCE2E5", loss = "#30759A")
        ) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0)) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)) +
        ggplot2::labs(
          title = "Copy number on shared intervals",
          x = "Genomic position",
          y = "Cell index",
          fill = "State"
        ) +
        theme +
        ggplot2::theme(
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank()
        )
    )
  }
  if (
    is.data.frame(result$predictions) &&
      nrow(result$predictions) &&
      any(!is.na(result$predictions$gold_standard))
  ) {
    df <- rows("predictions", c("cell_id", "gold_standard", "prediction"))
    df <- df[!is.na(df$gold_standard), , drop = FALSE]
    ref <- df[!duplicated(df$cell_id), , drop = FALSE]
    ref <- ref[
      order(ref$gold_standard, ref$cell_id, method = "radix"),
      ,
      drop = FALSE
    ]
    df$cell_index <- match(df$cell_id, ref$cell_id)
    ref$cell_index <- seq_len(nrow(ref))
    ref$method <- make.unique(c(methods, "Reference"))[length(methods) + 1L]
    ref$prediction <- ref$gold_standard
    df <- rbind(ref, df)
    df$method <- factor(df$method, levels = rev(c(ref$method[1L], methods)))
    values <- benchmark_collection_palette(unique(stats::na.omit(as.character(
      df$prediction
    ))))
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = .data$cell_index,
          y = .data$method,
          fill = .data$prediction
        )
      ) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_manual(values = values, na.value = "#D8DFE5") +
        ggplot2::labs(
          title = "Cell-level copy number calls",
          x = "Cells ordered by reference class",
          y = NULL,
          fill = "Class"
        ) +
        theme
    )
  }
  df <- rows("profiles", c("cell_id", "correlation"))
  df$index <- match(df$cell_id, unique(df$cell_id))
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$index, y = .data$method, fill = .data$correlation)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#286D94",
      high = "#BE4D32",
      limits = c(-1, 1)
    ) +
    ggplot2::labs(
      title = "Copy number profile recovery",
      x = "Cell index",
      y = NULL,
      fill = "Correlation"
    ) +
    theme
}

benchmark_profile_diagnostics <- function(
  result,
  type,
  methods,
  colors,
  theme,
  top_n,
  bars,
  show_values
) {
  rows <- function(key, fields) {
    benchmark_diagnostic_rows(result, key, fields, methods)
  }
  if (type == "replicates") {
    df <- rows("replicates", "correlation")
    return(benchmark_method_distribution(
      df,
      "correlation",
      "Metabolic reproducibility",
      "Replicate correlation",
      colors,
      theme
    ))
  }
  if (type %in% c("reduction", "joint_embedding")) {
    if (
      is.data.frame(result$artifacts$per_celltype) &&
        nrow(result$artifacts$per_celltype) > 0L
    ) {
      df <- rows("per_celltype", c("celltype", "n", "purity"))
      df$support <- df$n
      return(benchmark_diagnostic_grid(
        df,
        "celltype",
        "method",
        "purity",
        "Local cell type preservation",
        theme,
        top_n,
        c(0, 1),
        "Purity",
        show_values
      ))
    }
    return(bars(
      result$metrics$metric[result$metrics$ranking],
      "Neighborhood preservation"
    ))
  }
  if (type == "peaks") {
    return(bars(
      c("precision", "recall", "F1", "mean_IoU", "mean_iou"),
      "One-to-one peak recovery"
    ))
  }
  if (type %in% c("dar", "motif", "footprint")) {
    df <- rows("per_feature", c("score", "positive", "top_weight"))
    df$reference <- ifelse(df$positive, "Positive", "Negative")
    df <- df[is.finite(df$score), , drop = FALSE]
    if (!nrow(df)) {
      stop("No scored features.", call. = FALSE)
    }
    title <- switch(
      type,
      dar = "Differential accessibility",
      motif = "Motif activity",
      footprint = "Footprint support"
    )
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = .data$reference,
          y = .data$score,
          fill = .data$reference
        )
      ) +
        ggplot2::geom_boxplot(
          width = .55,
          outlier.size = .65,
          outlier.alpha = .45,
          linewidth = .35
        ) +
        ggplot2::scale_fill_manual(
          values = c(Positive = "#238A88", Negative = "#CDD7DE"),
          guide = "none"
        ) +
        ggplot2::facet_wrap(~method, scales = "free_y") +
        ggplot2::labs(
          title = title,
          x = "Reference class",
          y = "Feature score"
        ) +
        theme
    )
  }
  if (
    type %in%
      c(
        "pathway",
        "flux",
        "balance",
        "prediction",
        "gene_activity",
        "quantification"
      )
  ) {
    df <- rows("per_feature", "feature")
    title <- switch(
      type,
      pathway = "Pathway activity",
      flux = "Metabolic flux",
      balance = "Metabolite balance",
      gene_activity = "Gene activity",
      quantification = "Peak quantification",
      prediction = "Modality prediction"
    )
    measure <- if ("AUPRC" %in% names(df)) {
      "AUPRC"
    } else if (type %in% c("flux", "balance")) {
      "RMSE"
    } else {
      "Spearman"
    }
    if (!any(is.finite(df[[measure]])) && "RMSE" %in% names(df)) {
      measure <- "RMSE"
    }
    if (
      type %in%
        c("prediction", "gene_activity", "quantification") ||
        length(unique(df$feature)) > top_n
    ) {
      return(benchmark_method_distribution(
        df,
        measure,
        paste(title, "recovery"),
        paste("Per-feature", measure),
        colors,
        theme
      ))
    }
    limits <- if (measure == "Spearman") {
      c(-1, 1)
    } else if (measure == "AUPRC") {
      c(0, 1)
    }
    return(benchmark_diagnostic_grid(
      df,
      "feature",
      "method",
      measure,
      paste(title, "recovery"),
      theme,
      top_n,
      limits,
      show_values = show_values
    ))
  }
  stop("Unsupported diagnostic view.", call. = FALSE)
}
