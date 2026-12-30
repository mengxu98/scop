benchmark_hungarian_assign <- function(score_mat) {
  score_mat <- as.matrix(score_mat)
  nr <- nrow(score_mat)
  nc <- ncol(score_mat)
  if (nr == 0L || nc == 0L) {
    return(integer())
  }
  score_mat[!is.finite(score_mat)] <- 0
  n <- max(nr, nc)
  padded <- matrix(0, nrow = n, ncol = n)
  padded[seq_len(nr), seq_len(nc)] <- score_mat
  cost <- max(padded) - padded

  u <- numeric(n + 1L)
  v <- numeric(n + 1L)
  p <- integer(n + 1L)
  way <- integer(n + 1L)

  for (i in seq_len(n)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, n + 1L)
    used <- rep(FALSE, n + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 1L
      for (j in 2L:(n + 1L)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(n + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) {
        break
      }
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) {
        break
      }
    }
  }

  assignment <- integer(n)
  for (j in 2L:(n + 1L)) {
    if (p[j] > 0L) {
      assignment[p[j]] <- j - 1L
    }
  }
  out <- assignment[seq_len(nr)]
  out[out > nc] <- NA_integer_
  matched <- which(!is.na(out))
  if (length(matched) > 0L) {
    zero_overlap <- score_mat[cbind(matched, out[matched])] <= 0
    out[matched[zero_overlap]] <- NA_integer_
  }
  out
}

benchmark_align_labels <- function(
  prediction,
  truth,
  mode = c("one_to_one", "many_to_one")
) {
  mode <- match.arg(mode)
  pred_chr <- as.character(prediction)
  truth_chr <- as.character(truth)
  if (length(pred_chr) != length(truth_chr)) {
    log_message(
      "{.arg prediction} and {.arg truth} must have the same length",
      message_type = "error"
    )
  }
  valid <- !is.na(pred_chr) &
    nzchar(pred_chr) &
    !is.na(truth_chr) &
    nzchar(truth_chr)
  truth_levels <- unique(truth_chr[!is.na(truth_chr) & nzchar(truth_chr)])
  pred_levels <- unique(pred_chr[!is.na(pred_chr) & nzchar(pred_chr)])
  if (!any(valid) || length(pred_levels) == 0L || length(truth_levels) == 0L) {
    return(list(
      aligned = rep(NA_character_, length(pred_chr)),
      mapping = data.frame(
        predicted = character(),
        aligned = character(),
        matched = logical(),
        overlap = integer(),
        cluster_size = integer(),
        stringsAsFactors = FALSE
      ),
      extra_levels = character()
    ))
  }

  tab <- table(
    factor(pred_chr[valid], levels = pred_levels),
    factor(truth_chr[valid], levels = truth_levels)
  )
  mat <- unclass(tab)
  cluster_sizes <- as.integer(rowSums(mat))

  if (identical(mode, "one_to_one")) {
    col_idx <- benchmark_hungarian_assign(mat)
  } else {
    col_idx <- apply(mat, 1L, function(row) {
      if (all(row <= 0)) NA_integer_ else which.max(row)
    })
  }

  mapped_label <- character(length(pred_levels))
  matched_flag <- logical(length(pred_levels))
  overlap_cnt <- integer(length(pred_levels))
  extra_levels <- character()

  for (i in seq_along(pred_levels)) {
    ci <- col_idx[[i]]
    if (!is.na(ci)) {
      mapped_label[[i]] <- truth_levels[[ci]]
      matched_flag[[i]] <- TRUE
      overlap_cnt[[i]] <- as.integer(mat[i, ci])
    } else {
      raw_lab <- pred_levels[[i]]
      extra_lab <- if (raw_lab %in% truth_levels) {
        paste0("Unmatched: ", raw_lab)
      } else {
        paste0("Cluster ", raw_lab)
      }
      mapped_label[[i]] <- extra_lab
      matched_flag[[i]] <- FALSE
      overlap_cnt[[i]] <- 0L
      extra_levels <- c(extra_levels, extra_lab)
    }
  }

  map_vec <- stats::setNames(mapped_label, pred_levels)
  aligned <- rep(NA_character_, length(pred_chr))
  has_pred <- !is.na(pred_chr) & nzchar(pred_chr)
  aligned[has_pred] <- unname(map_vec[pred_chr[has_pred]])

  mapping_df <- data.frame(
    predicted = pred_levels,
    aligned = mapped_label,
    matched = matched_flag,
    overlap = overlap_cnt,
    cluster_size = cluster_sizes,
    stringsAsFactors = FALSE
  )

  list(
    aligned = aligned,
    mapping = mapping_df,
    extra_levels = unique(extra_levels)
  )
}

benchmark_spatial_prepare_predictions <- function(
  result,
  object,
  metrics,
  methods = NULL,
  sort_by = "quality"
) {
  if (is.null(object) || !inherits(object, "Seurat")) {
    log_message(
      "Spatial diagnostic plots require the spatial {.cls Seurat} object via {.arg object} (or {.code keep_object = TRUE} in {.fn RunBenchmark})",
      message_type = "error"
    )
  }
  preds <- result$predictions
  if (!is.data.frame(preds) || nrow(preds) == 0L) {
    log_message(
      "No per-spot predictions were found in {.code result$predictions}",
      message_type = "error"
    )
  }
  required_cols <- c("spot_id", "gold_standard", "method", "prediction")
  if (!all(required_cols %in% colnames(preds))) {
    log_message(
      "{.code result$predictions} must contain columns {.val {required_cols}}",
      message_type = "error"
    )
  }

  spot_ids <- colnames(object)
  preds <- preds[preds$spot_id %in% spot_ids, , drop = FALSE]
  if (nrow(preds) == 0L) {
    log_message(
      "No {.field spot_id} entries in {.code result$predictions} match {.code colnames(object)}",
      message_type = "error"
    )
  }

  quality_metrics <- benchmark_plot_quality_metrics(result, metrics)
  ordered_methods <- benchmark_plot_method_levels(
    result = result,
    metrics = quality_metrics,
    sort_by = sort_by
  )
  success_methods <- result$summary$method[result$summary$status == "success"]
  available_methods <- intersect(
    ordered_methods,
    intersect(success_methods, unique(as.character(preds$method)))
  )
  if (!is.null(methods)) {
    requested <- unique(as.character(methods))
    missing_m <- setdiff(requested, available_methods)
    if (length(missing_m) > 0L) {
      log_message(
        "Requested method(s) have no successful spatial predictions: {.val {missing_m}}",
        message_type = "error"
      )
    }
    available_methods <- intersect(available_methods, requested)
  }
  if (length(available_methods) == 0L) {
    log_message(
      "No successful methods with spatial predictions are available for plotting",
      message_type = "error"
    )
  }

  truth_vec <- stats::setNames(rep(NA_character_, length(spot_ids)), spot_ids)
  truth_rows <- preds[
    !is.na(preds$gold_standard),
    c("spot_id", "gold_standard"),
    drop = FALSE
  ]
  truth_rows <- truth_rows[!duplicated(truth_rows$spot_id), , drop = FALSE]
  truth_vec[truth_rows$spot_id] <- as.character(truth_rows$gold_standard)

  pred_list <- lapply(available_methods, function(m) {
    sub <- preds[preds$method == m, , drop = FALSE]
    sub <- sub[!duplicated(sub$spot_id), , drop = FALSE]
    vec <- stats::setNames(rep(NA_character_, length(spot_ids)), spot_ids)
    vec[sub$spot_id] <- as.character(sub$prediction)
    vec
  })
  names(pred_list) <- available_methods

  list(
    spot_ids = spot_ids,
    truth = truth_vec,
    methods = available_methods,
    predictions = pred_list,
    quality_metrics = quality_metrics
  )
}

benchmark_spatial_metric_subtitle <- function(result, method, metrics) {
  row <- result$summary[result$summary$method == method, , drop = FALSE]
  if (nrow(row) == 0L) {
    return(NULL)
  }
  labels <- benchmark_metric_labels(metrics)
  parts <- vapply(
    metrics,
    function(metric) {
      val <- row[[metric]][[1L]]
      if (is.finite(val)) {
        sprintf("%s %.2f", labels[[metric]], val)
      } else {
        sprintf("%s NA", labels[[metric]])
      }
    },
    character(1)
  )
  paste(parts, collapse = ", ")
}

benchmark_spatial_spot_args <- function(dots) {
  allowed <- c(
    "image",
    "overlay_image",
    "image.alpha",
    "image.scale",
    "crop",
    "coord.cols",
    "flip.y",
    "show_axes",
    "cells",
    "pt.size",
    "pt.alpha",
    "stroke",
    "bg_color",
    "xlim",
    "ylim"
  )
  dots[intersect(names(dots), allowed)]
}

benchmark_spatial_domain_plot <- function(
  result,
  object,
  metrics = NULL,
  methods = NULL,
  sort_by = "quality",
  show_truth = TRUE,
  align_labels = TRUE,
  alignment = c("one_to_one", "many_to_one"),
  palette = "Chinese",
  palcolor = NULL,
  theme_use = "theme_spatial",
  theme_args = list(),
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  combine = TRUE,
  ...
) {
  validate_scalar_flag(show_truth, "show_truth")
  validate_scalar_flag(align_labels, "align_labels")
  alignment <- match.arg(alignment)
  prep <- benchmark_spatial_prepare_predictions(
    result = result,
    object = object,
    metrics = metrics,
    methods = methods,
    sort_by = sort_by
  )

  truth_levels <- unique(prep$truth[!is.na(prep$truth) & nzchar(prep$truth)])
  aligned_preds <- list()
  mappings <- list()
  extra_levels <- character()

  for (m in prep$methods) {
    raw_pred <- prep$predictions[[m]]
    if (isTRUE(align_labels) && length(truth_levels) > 0L) {
      al <- benchmark_align_labels(
        prediction = raw_pred,
        truth = prep$truth,
        mode = alignment
      )
      aligned_preds[[m]] <- stats::setNames(al$aligned, prep$spot_ids)
      mappings[[m]] <- al$mapping
      extra_levels <- unique(c(extra_levels, al$extra_levels))
    } else {
      aligned_preds[[m]] <- raw_pred
      extra_levels <- unique(c(
        extra_levels,
        setdiff(
          unique(raw_pred[!is.na(raw_pred) & nzchar(raw_pred)]),
          truth_levels
        )
      ))
    }
  }

  all_levels <- unique(c(truth_levels, extra_levels))
  has_missing <- any(is.na(prep$truth)) ||
    any(vapply(aligned_preds, function(x) any(is.na(x)), logical(1)))
  shared_colors <- spatial_palette_colors(
    all_levels,
    palette = palette %||% "Chinese",
    palcolor = palcolor
  )
  if (isTRUE(has_missing)) {
    all_levels <- c(all_levels, "Missing")
    shared_colors <- c(shared_colors, Missing = "#D1D5DB")
  }

  to_domain_factor <- function(x) {
    chr <- as.character(x)
    if (isTRUE(has_missing)) {
      chr[is.na(chr) | !nzchar(chr)] <- "Missing"
    }
    factor(chr, levels = all_levels)
  }

  panel_cols <- list()
  if (isTRUE(show_truth) && length(truth_levels) > 0L) {
    panel_cols[["Ground truth"]] <- to_domain_factor(prep$truth)
  }
  for (m in prep$methods) {
    panel_cols[[m]] <- to_domain_factor(aligned_preds[[m]])
  }
  values_df <- as.data.frame(panel_cols, check.names = FALSE)
  rownames(values_df) <- prep$spot_ids

  spot_args <- benchmark_spatial_spot_args(list(...))
  call_args <- c(
    list(
      object = object,
      values = values_df,
      plot_type = "point",
      show_na = TRUE,
      palette = palette %||% "Chinese",
      palcolor = shared_colors,
      legend.title = "Spatial domain",
      theme_use = theme_use %||% "theme_spatial",
      theme_args = theme_args,
      combine = FALSE
    ),
    spot_args
  )
  call_args <- call_args[!duplicated(names(call_args))]
  plots <- do.call(SpatialSpotPlot, call_args)
  plots <- lapply(
    plots,
    benchmark_spatial_unify_discrete_legend,
    values = shared_colors,
    limits = all_levels,
    title = "Spatial domain"
  )

  header_theme <- ggplot2::theme(
    plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "plain",
      size = ggplot2::rel(0.92),
      color = "black",
      margin = ggplot2::margin(b = 5)
    )
  )

  subtitle_metrics <- if (is.null(metrics)) {
    utils::head(prep$quality_metrics, 2L)
  } else {
    prep$quality_metrics
  }
  if ("Ground truth" %in% names(plots)) {
    plots[["Ground truth"]] <- plots[["Ground truth"]] +
      ggplot2::labs(
        title = sprintf("Ground truth (%d domains)", length(truth_levels)),
        subtitle = NULL
      ) +
      header_theme
  }
  for (m in prep$methods) {
    sub_txt <- benchmark_spatial_metric_subtitle(
      result = result,
      method = m,
      metrics = subtitle_metrics
    )
    panel_title <- if (!is.null(sub_txt) && nzchar(sub_txt)) {
      sprintf("%s (%s)", m, sub_txt)
    } else {
      m
    }
    plots[[m]] <- plots[[m]] +
      ggplot2::labs(
        title = panel_title,
        subtitle = NULL
      ) +
      header_theme
  }

  out <- if (isFALSE(combine)) {
    plots
  } else {
    n_panels <- length(plots)
    ncol_use <- ncol %||% if (is.null(nrow)) min(n_panels, 5L) else NULL
    patchwork::wrap_plots(
      plots,
      nrow = nrow,
      ncol = ncol_use,
      byrow = byrow,
      guides = "collect"
    )
  }
  attr(out, "label_alignment") <- mappings
  out
}

benchmark_spatial_agreement_plot <- function(
  result,
  object,
  metrics = NULL,
  methods = NULL,
  sort_by = "quality",
  alignment = c("one_to_one", "many_to_one"),
  show_disagreement = TRUE,
  palette = NULL,
  palcolor = NULL,
  theme_use = "theme_spatial",
  theme_args = list(),
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  combine = TRUE,
  ...
) {
  alignment <- match.arg(alignment)
  validate_scalar_flag(show_disagreement, "show_disagreement")
  prep <- benchmark_spatial_prepare_predictions(
    result = result,
    object = object,
    metrics = metrics,
    methods = methods,
    sort_by = sort_by
  )
  truth_valid <- !is.na(prep$truth) & nzchar(prep$truth)
  if (!any(truth_valid)) {
    log_message(
      "Spatial agreement plots require non-missing {.field gold_standard} labels",
      message_type = "error"
    )
  }

  n_spots <- length(prep$spot_ids)
  n_methods <- length(prep$methods)
  match_mat <- matrix(
    NA,
    nrow = n_spots,
    ncol = n_methods,
    dimnames = list(prep$spot_ids, prep$methods)
  )
  status_cols <- list()
  mappings <- list()
  status_levels <- c("Matched", "Mismatched", "Missing")

  for (m in prep$methods) {
    raw_pred <- prep$predictions[[m]]
    al <- benchmark_align_labels(
      prediction = raw_pred,
      truth = prep$truth,
      mode = alignment
    )
    mappings[[m]] <- al$mapping
    has_pred <- !is.na(al$aligned) & nzchar(al$aligned)
    eval_mask <- truth_valid & has_pred
    matched <- rep(NA, n_spots)
    matched[eval_mask] <- al$aligned[eval_mask] == prep$truth[eval_mask]
    match_mat[, m] <- matched

    state <- rep("Missing", n_spots)
    state[eval_mask & matched] <- "Matched"
    state[eval_mask & !matched] <- "Mismatched"
    status_cols[[m]] <- factor(state, levels = status_levels)
  }

  valid_counts <- rowSums(!is.na(match_mat))
  agree_rate <- rep(NA_real_, n_spots)
  has_valid <- valid_counts > 0L
  agree_rate[has_valid] <- rowSums(
    match_mat[has_valid, , drop = FALSE],
    na.rm = TRUE
  ) /
    valid_counts[has_valid]
  summary_pct <- if (isTRUE(show_disagreement)) {
    (1 - agree_rate) * 100
  } else {
    agree_rate * 100
  }
  names(summary_pct) <- prep$spot_ids

  spot_args <- benchmark_spatial_spot_args(list(...))
  header_theme <- ggplot2::theme(
    plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "plain",
      size = ggplot2::rel(0.92),
      color = "black",
      margin = ggplot2::margin(b = 5)
    )
  )

  summary_palette <- palette %||% "Reds"
  summary_title <- if (isTRUE(show_disagreement)) {
    "Disagreement"
  } else {
    "Agreement"
  }
  summary_legend <- if (isTRUE(show_disagreement)) {
    "Disagreement (%)"
  } else {
    "Agreement (%)"
  }
  summary_call <- c(
    list(
      object = object,
      values = summary_pct,
      plot_type = "point",
      show_na = TRUE,
      palette = summary_palette,
      palcolor = palcolor,
      lower_cutoff = 0,
      upper_cutoff = 100,
      legend.title = summary_legend,
      theme_use = theme_use %||% "theme_spatial",
      theme_args = theme_args,
      combine = FALSE
    ),
    spot_args
  )
  summary_call <- summary_call[!duplicated(names(summary_call))]
  p_summary <- do.call(SpatialSpotPlot, summary_call)[[1L]] +
    ggplot2::labs(
      title = sprintf(
        "%s (mean %.1f%%)",
        summary_title,
        mean(summary_pct, na.rm = TRUE)
      ),
      subtitle = NULL
    ) +
    header_theme +
    ggplot2::theme(legend.title = ggplot2::element_text(lineheight = 0.95))

  status_df <- as.data.frame(status_cols, check.names = FALSE)
  rownames(status_df) <- prep$spot_ids
  status_colors <- c(
    Matched = "#CBD5E1",
    Mismatched = "#D9483B",
    Missing = "#F3F4F6"
  )
  method_call <- c(
    list(
      object = object,
      values = status_df,
      plot_type = "point",
      show_na = TRUE,
      palette = "Chinese",
      palcolor = status_colors,
      legend.title = "Spot status",
      theme_use = theme_use %||% "theme_spatial",
      theme_args = theme_args,
      combine = FALSE
    ),
    spot_args
  )
  method_call <- method_call[!duplicated(names(method_call))]
  method_plots <- do.call(SpatialSpotPlot, method_call)
  method_plots <- lapply(
    method_plots,
    benchmark_spatial_unify_discrete_legend,
    values = status_colors,
    limits = status_levels,
    title = "Spot status"
  )

  for (m in prep$methods) {
    matched <- match_mat[, m]
    n_eval <- sum(!is.na(matched))
    acc_pct <- if (n_eval > 0L) 100 * mean(matched, na.rm = TRUE) else NA_real_
    panel_title <- if (is.finite(acc_pct)) {
      sprintf("%s (%.1f%% matched)", m, acc_pct)
    } else {
      m
    }
    method_plots[[m]] <- method_plots[[m]] +
      ggplot2::labs(
        title = panel_title,
        subtitle = NULL
      ) +
      header_theme
  }

  all_plots <- c(
    stats::setNames(list(p_summary), summary_title),
    method_plots
  )
  out <- if (isFALSE(combine)) {
    all_plots
  } else if (is.null(nrow) && is.null(ncol)) {
    right_panel <- patchwork::wrap_plots(
      method_plots,
      nrow = 1L,
      guides = "collect"
    )
    patchwork::wrap_plots(
      p_summary,
      right_panel,
      nrow = 1L,
      widths = c(1.15, max(1, n_methods))
    )
  } else {
    patchwork::wrap_plots(
      all_plots,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow
    )
  }
  attr(out, "label_alignment") <- mappings
  out
}

benchmark_spatial_unify_discrete_legend <- function(p, values, limits, title) {
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
      p$layers[[i]]$show.legend <- TRUE
    }
  }
  suppressMessages(
    p +
      ggplot2::scale_fill_manual(
        values = values,
        limits = limits,
        drop = FALSE,
        name = title,
        guide = ggplot2::guide_legend(
          override.aes = list(size = 3, alpha = 1)
        )
      )
  )
}
