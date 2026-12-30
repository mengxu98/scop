#' @title Unified benchmark visualization
#'
#' @description
#' Visualize a standardized `benchmark_result` from [RunBenchmark()],
#' [EvaluateBenchmark()], a list of compatible results, or directly from a
#' `Seurat` or `SummarizedExperiment` object containing a stored benchmark
#' result. Shared task-agnostic views center on clean faceted method bar charts
#' (`"bar"`, the default for `"auto"`, with user-selectable `metrics` including
#' `"runtime_s"` and `"peak_memory_mb"`), normalized summary matrices
#' (`"heatmap"`), and compact two-panel `"overview"` summaries. Task-specific
#' diagnostic views dispatch automatically based on `result$task`.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param data A `benchmark_tuning` result (views `"search"`, `"stability"`
#'   and `"test"`), `benchmark_result`, `benchmark_collection` (from
#'   [c()]), `Seurat` or `SummarizedExperiment` object
#'   containing a stored benchmark result, an exported long table, or a
#'   method summary with one row per method.
#' @param object Optional `Seurat` object supplying spatial coordinates, images,
#'   or embeddings when `data` is a standalone `benchmark_result` without an
#'   attached `object`.
#' @param task Optional benchmark task filter when extracting from an object
#'   with multiple stored benchmark results.
#' @param tool_name Optional `object@tools` or metadata entry name.
#' @param plot_type One or more views. Use `"auto"` alone for the default.
#'   Shared views include `"bar"` (alias `"quality"`), `"heatmap"`, `"overview"`,
#'   `"rank"`, `"paired"`, `"forest"`, `"tradeoff"` (with optional
#'   `show_pareto = TRUE` to overlay the non-dominated frontier), `"stability"`,
#'   `"coverage"`, `"failure"` and `"scaling"`. A single result also supports
#'   `"funkyheatmap"` and diagnostics for its task. These use saved evidence
#'   and require the relevant scenario or measurements.
#'   * Annotation uses `"confusion"`, `"per_class"` (pass
#'     `per_class_metric = "recall"` or `"precision"` to switch from F1) and
#'     `"calibration"`.
#'   * Integration uses `"scatter"`, `"efficiency"`, `"box"`, `"umap"`, `"batch_mixing"`, `"conservation"` and `"lisi"`.
#'   * Spatial domains use `"efficiency"`, `"spatial"`, `"agreement"`, `"boundary"` and `"fragmentation"`.
#'   * Deconvolution uses `"composition"`, `"residual"`, `"spatial"`,
#'     `"correlation"` and `"celltype_error"`.
#'   * GRN uses `"pr_roc"`, `"pr"`, `"roc"`, `"top_k"`, `"per_tf"`,
#'     `"evidence"` and `"overlap"`.
#'   * CCC uses `"concordance"`, `"recovery"`, `"colocalization"` and `"distance"`.
#'   * CNV uses `"cnv_heatmap"`, `"segments"` and `"clones"`.
#'   * Metabolism uses `"pathway"`, `"flux"`, `"balance"` and `"replicates"`.
#'   * ATAC uses `"peaks"`, `"dar"`, `"motif"`, `"footprint"`, `"reduction"`,
#'     `"quantification"`, `"gene_activity"` and `"coaccessibility"`.
#'   * Multiome uses `"prediction"`, `"joint_embedding"`, `"peak_gene"` and
#'     `"regulatory_network"`.
#' @param metrics Optional metric names for comparisons, including `"runtime_s"`
#'   and `"peak_memory_mb"`. Diagnostic bar panels accept only their own
#'   measures. For `"lisi"`, select `"iLISI"` or `"cLISI"` to show the underlying
#'   per-cell scores. Omit this argument for fixed diagnostics.
#' @param methods Optional character vector of method names to include.
#' @param sort_by Method ordering for summary views (`"quality"`, `"method"`,
#'   `"runtime"`, or `"memory"`).
#' @param show_values Whether to print numeric values on bar and heatmap panels.
#' @param include_resources Whether `"heatmap"` appends `"runtime_s"` and
#'   `"peak_memory_mb"` columns alongside quality metrics. Set to `FALSE` to
#'   restrict `"heatmap"` to quality metrics only.
#' @param show_status Whether `"overview"` appends an optional incomplete-runs
#'   banner. Default is `FALSE` because failed or unavailable methods already
#'   appear cleanly as `NA` rows in `"bar"` and `"heatmap"`.
#' @param align_labels Whether `"spatial"` aligns predicted cluster IDs to
#'   ground-truth domains using exact linear-sum assignment (Hungarian
#'   algorithm). Quantitative metrics always reflect raw unaligned labels.
#' @param alignment Label alignment strategy (`"one_to_one"` or
#'   `"many_to_one"`).
#' @param show_truth Whether `"spatial"` includes the ground-truth panel.
#' @param show_disagreement Whether `"agreement"` plots truth-referenced
#'   disagreement percentage (`TRUE`) or agreement percentage (`FALSE`).
#' @param boxplot_jitter Whether to overlay jittered points in `"box"`.
#' @param combine Whether to combine multiple requested plot types into a single
#'   `patchwork` layout (`TRUE`) or return a named list (`FALSE`).
#' @param nrow,ncol,byrow Layout arguments when combining multiple panels.
#' @param pt.size,pt.alpha Optional point size and transparency forwarded to
#'   spatial or embedding views.
#' @param palette Color palette name.
#' @param palcolor Optional custom color vector.
#' @param theme_use Theme name or function. `NULL` selects `"theme_scop"` for
#'   statistical views and `"theme_spatial"` for spatial tissue views.
#' @param theme_args Named list of arguments passed to `theme_use`.
#' @param ... Additional arguments passed to task-specific plotting backends
#'   including `reference_method` for paired comparisons, `top_n` (default
#'   20) to limit diagnostic grids and compositions, or `cell_type` and
#'   `coordinates` (spot names in rows) for deconvolution maps. Spatial
#'   arguments include `image`, `overlay_image`, `image.alpha`, `crop`, `coord.cols`,
#'   `stroke` for spatial views. Use `resource_scale` ("auto", "linear", "log10")
#'   for efficiency plots. With Seurat data use `plot_type = "feature"` or
#'   `"boxplot"` with `features` and an optional `reduction` for per-cell values.
#'
#' @return A `ggplot` or `patchwork` object when `combine = TRUE`, or a named
#'   list of plots when `combine = FALSE`.
#'
#' @seealso [RunBenchmark()], [GetResult()], [SpatialSpotPlot()], [benchmark_collection]
#' @export
#'
#' @examples
#' truth <- c(a = "A", b = "A", c = "B", d = "B")
#' res <- EvaluateBenchmark(list(first = truth, second = c(a = "B", b = "A",
#'   c = "B", d = "B")), "annotation", truth)
#' BenchmarkPlot(res, metrics = "accuracy")
#' BenchmarkPlot(res, plot_type = c("confusion", "per_class"))
BenchmarkPlot <- function(
  data,
  object = NULL,
  task = NULL,
  tool_name = NULL,
  plot_type = "auto",
  metrics = NULL,
  methods = NULL,
  sort_by = c("quality", "method", "runtime", "memory"),
  show_values = TRUE,
  include_resources = TRUE,
  show_status = FALSE,
  align_labels = TRUE,
  alignment = c("one_to_one", "many_to_one"),
  show_truth = TRUE,
  show_disagreement = TRUE,
  boxplot_jitter = FALSE,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  pt.size = NULL,
  pt.alpha = NULL,
  palette = "Chinese",
  palcolor = NULL,
  theme_use = NULL,
  theme_args = list(),
  verbose = TRUE,
  ...
) {
  check_removed_arguments(...names())
  if (benchmark_result_list(data)) {
    data <- benchmark_pool(data)
  }
  sort_by <- match.arg(sort_by)
  alignment <- match.arg(alignment)
  validate_scalar_flag(show_values, "show_values")
  validate_scalar_flag(include_resources, "include_resources")
  validate_scalar_flag(show_status, "show_status")
  validate_scalar_flag(align_labels, "align_labels")
  validate_scalar_flag(show_truth, "show_truth")
  validate_scalar_flag(show_disagreement, "show_disagreement")
  validate_scalar_flag(boxplot_jitter, "boxplot_jitter")
  validate_scalar_flag(combine, "combine")

  if (inherits(data, "Seurat") && length(plot_type) == 1L) {
    if (plot_type %in% c("feature", "boxplot")) {
      return(benchmark_feature_plot(
        srt = data,
        tool_name = tool_name,
        plot_type = plot_type,
        boxplot_jitter = boxplot_jitter,
        combine = combine,
        nrow = nrow,
        ncol = ncol,
        byrow = byrow,
        pt.size = pt.size,
        pt.alpha = pt.alpha %||% 1,
        palette = palette,
        palcolor = palcolor,
        theme_use = theme_use %||% "theme_scop",
        theme_args = theme_args,
        verbose = verbose,
        ...
      ))
    }
    if (
      plot_type == "box" &&
        is.null(tool_name) &&
        is.null(task) &&
        !any(vapply(data@tools, benchmark_is_result, logical(1)))
    ) {
      return(integration_benchmark_box(
        data,
        info = NULL,
        palette = palette,
        palcolor = palcolor,
        theme_use = theme_use %||% "theme_scop",
        theme_args = theme_args,
        boxplot_jitter = boxplot_jitter,
        verbose = verbose
      ))
    }
  }
  if (inherits(data, "benchmark_tuning")) {
    methods <- benchmark_selected_names(methods, data$method, data$task)
    if (!is.null(methods) && !identical(methods, data$method)) {
      stop("Select the tuned method.", call. = FALSE)
    }
    if (!is.null(metrics) && !identical(metrics, data$metric)) {
      stop("Select the tuned metric.", call. = FALSE)
    }
    if (!is.null(task) && benchmark_normalize_task(task) != data$task) {
      stop("Task does not match the tuning result.", call. = FALSE)
    }
    plots <- benchmark_tuning_plots(
      data,
      plot_type,
      palette,
      palcolor,
      theme_use,
      theme_args
    )
    return(benchmark_finalize_plots(plots, combine, nrow, ncol, byrow))
  }
  if (inherits(data, "benchmark_collection") || is.data.frame(data)) {
    collection <- if (is.data.frame(data)) {
      benchmark_table_frame(data, task)
    } else {
      benchmark_checked_collection(data)
    }
    if (!is.null(task) && benchmark_normalize_task(task) != collection$task) {
      stop("Task does not match the collection.", call. = FALSE)
    }
    dots <- list(...)
    return(benchmark_collection_plot(
      collection = collection,
      plot_type = plot_type,
      metrics = metrics,
      methods = methods,
      sort_by = sort_by,
      show_values = show_values,
      combine = combine,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow,
      palette = palette,
      palcolor = palcolor,
      theme_use = theme_use,
      theme_args = theme_args,
      reference_method = dots$reference_method,
      show_pareto = isTRUE(dots$show_pareto),
      verbose = verbose
    ))
  }

  if (inherits(data, "Seurat") || methods::is(data, "SummarizedExperiment")) {
    if (is.null(object)) {
      object <- data
    }
    res <- benchmark_get_result(
      object = data,
      task = task,
      tool_name = tool_name
    )
  } else if (benchmark_is_result(data)) {
    res <- benchmark_get_result(
      object = data,
      task = task,
      tool_name = tool_name
    )
    if (
      is.null(object) &&
        (inherits(res[["object"]], "Seurat") ||
          methods::is(res[["object"]], "SummarizedExperiment"))
    ) {
      object <- res[["object"]]
    }
  } else {
    log_message(
      "{.arg data} must be a {.cls benchmark_result}, {.cls Seurat}, {.cls SummarizedExperiment}, or summary {.cls data.frame}",
      message_type = "error"
    )
  }

  all_methods <- as.character(res$summary$method)
  methods <- benchmark_selected_names(methods, all_methods, res$task)
  if (!is.null(methods)) {
    benchmark_table_selection(all_methods, methods, "methods")
    res <- benchmark_filter_methods(res, methods)
  }

  if (!is.null(metrics)) {
    benchmark_table_selection(
      unique(c(
        as.character(res$metrics$metric),
        intersect(names(res$summary), c("runtime_s", "peak_memory_mb"))
      )),
      metrics,
      "metrics"
    )
  }
  allowed_types <- benchmark_allowed_plot_types(res$task)
  requested <- benchmark_validate_plot_types(
    plot_type = plot_type,
    allowed = allowed_types,
    default_auto = "bar"
  )

  stat_theme_name <- theme_use %||% "theme_scop"
  spatial_theme_name <- theme_use %||% "theme_spatial"
  stat_theme <- benchmark_prepare_stat_theme(stat_theme_name, theme_args)
  dots <- list(...)

  method_palette <- if (is.null(palcolor) || is.null(names(palcolor))) {
    benchmark_collection_palette(all_methods, palette, palcolor)
  } else {
    palcolor
  }
  plots <- list()
  for (pt in requested) {
    if (pt == "efficiency") {
      quality <- benchmark_resolve_task_quality_metrics(
        res,
        metrics,
        allow_resources = FALSE
      )
      plots[[pt]] <- benchmark_efficiency_plot(
        res,
        quality,
        benchmark_plot_method_levels(res, quality, sort_by),
        match.arg(
          dots$resource_scale %||% "auto",
          c("auto", "linear", "log10")
        ),
        stat_theme,
        theme_args
      )
      next
    }
    if (pt == "scatter") {
      plots[[pt]] <- integration_benchmark_scatter(
        res,
        palette,
        method_palette,
        stat_theme_name,
        theme_args
      )
      next
    }
    if (
      pt %in%
        c(
          "rank",
          "paired",
          "forest",
          "tradeoff",
          "stability",
          "coverage",
          "failure",
          "scaling"
        )
    ) {
      plots[[pt]] <- benchmark_collection_plot(
        benchmark_combine(res, n_bootstrap = 0L),
        pt,
        metrics = metrics,
        sort_by = sort_by,
        show_values = show_values,
        palette = palette,
        palcolor = method_palette,
        theme_use = theme_use,
        theme_args = theme_args,
        reference_method = dots$reference_method,
        show_pareto = isTRUE(dots$show_pareto)
      )
      next
    }
    if (
      !pt %in% c("bar", "quality", "heatmap", "overview", "funkyheatmap") &&
        !any(res$runs$status == "success")
    ) {
      stop(
        "No successful selected methods are available for this plot.",
        call. = FALSE
      )
    }
    selected <- benchmark_visible_scores(res)
    if (!pt %in% c("bar", "quality", "heatmap", "overview", "funkyheatmap")) {
      valid <- selected$runs$status == "success" &
        selected$runs$evaluation_status %in% c("success", "partial")
      if (!any(valid)) {
        stop("No evaluable results for this view.", call. = FALSE)
      }
      selected <- benchmark_filter_methods(
        selected,
        selected$runs$method[valid]
      )
    }
    if (pt %in% benchmark_diagnostic_types(res$task)) {
      view <- benchmark_diagnostic_plot(
        selected,
        pt,
        object,
        metrics,
        sort_by,
        show_values,
        palette,
        method_palette,
        stat_theme,
        theme_args,
        dots
      )
      shown <- if (is.data.frame(view$data) && "method" %in% names(view$data)) {
        as.character(view$data$method)
      } else {
        selected$runs$method
      }
      absent <- setdiff(res$runs$method, shown)
      if (length(absent)) {
        reason <- if (pt == "calibration") {
          "No usable probability bins for"
        } else {
          "No usable evidence for"
        }
        note <- paste(reason, paste(absent, collapse = ", "))
        view <- view +
          ggplot2::labs(
            caption = paste(
              c(
                view$labels$caption,
                paste(strwrap(note, width = 67), collapse = "\n")
              ),
              collapse = "\n"
            )
          )
      }
      plots[[pt]] <- view
      next
    }
    if (
      pt %in%
        c("bar", "quality", "heatmap", "funkyheatmap") &&
        !is.null(metrics)
    ) {
      rows <- selected$metrics$metric %in% metrics
      if (any(rows) && !any(is.finite(selected$metrics$value[rows]))) {
        stop(
          "Selected metrics contain no finite evaluable values.",
          call. = FALSE
        )
      }
    }
    plots[[pt]] <- benchmark_dispatch_single_plot(
      result = selected,
      object = object,
      plot_type = pt,
      metrics = metrics,
      sort_by = sort_by,
      show_values = show_values,
      include_resources = include_resources,
      show_status = show_status,
      align_labels = align_labels,
      alignment = alignment,
      show_truth = show_truth,
      show_disagreement = show_disagreement,
      boxplot_jitter = boxplot_jitter,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      palette = palette,
      palcolor = if (
        pt %in%
          c(
            "spatial",
            "agreement",
            "umap",
            "confusion",
            "per_class",
            "correlation"
          )
      ) {
        palcolor
      } else {
        method_palette
      },
      stat_theme = stat_theme,
      stat_theme_name = stat_theme_name,
      spatial_theme_name = spatial_theme_name,
      theme_args = theme_args,
      nrow = if (length(requested) == 1L) nrow else NULL,
      ncol = if (length(requested) == 1L) ncol else NULL,
      byrow = byrow,
      verbose = verbose,
      dots = dots
    )
  }

  benchmark_finalize_plots(
    plots = plots,
    combine = combine,
    nrow = if (length(requested) > 1L) nrow else NULL,
    ncol = if (length(requested) > 1L) ncol else NULL,
    byrow = byrow
  )
}

benchmark_allowed_plot_types <- function(task) {
  universal <- c(
    "bar",
    "quality",
    "heatmap",
    "overview",
    "funkyheatmap",
    "rank",
    "paired",
    "forest",
    "tradeoff",
    "stability",
    "coverage",
    "failure",
    "scaling"
  )
  extra <- switch(
    task,
    spatial_domain = c("spatial", "agreement", "efficiency"),
    integration = c("box", "umap", "scatter", "efficiency"),
    annotation = c("confusion", "per_class"),
    deconvolution = c("correlation", "celltype_error"),
    grn = c("pr_roc", "overlap"),
    ccc = c("concordance"),
    character()
  )
  c(universal, extra, benchmark_diagnostic_types(task))
}

benchmark_validate_plot_types <- function(
  plot_type,
  allowed,
  default_auto = "bar"
) {
  if (
    !is.character(plot_type) ||
      length(plot_type) == 0L ||
      anyNA(plot_type) ||
      any(!nzchar(plot_type))
  ) {
    log_message(
      "{.arg plot_type} must be a non-empty character vector",
      message_type = "error"
    )
  }
  plot_type <- unique(plot_type)
  if ("auto" %in% plot_type) {
    if (length(plot_type) > 1L) {
      log_message(
        "{.val auto} cannot be combined with explicit {.arg plot_type} values",
        message_type = "error"
      )
    }
    return(default_auto)
  }
  invalid <- setdiff(plot_type, allowed)
  if (length(invalid) > 0L) {
    log_message(
      "Unsupported {.arg plot_type} value(s): {.val {invalid}}. Allowed values are {.val {c('auto', allowed)}}",
      message_type = "error"
    )
  }
  unique(plot_type)
}

benchmark_filter_methods <- function(res, methods) {
  methods <- unique(as.character(methods))
  methods <- methods[!is.na(methods) & nzchar(methods)]
  if (length(methods) == 0L) {
    log_message(
      "{.arg methods} must contain at least one method name",
      message_type = "error"
    )
  }
  avail <- unique(as.character(res$summary$method))
  missing_m <- setdiff(methods, avail)
  if (length(missing_m) > 0L) {
    log_message(
      "Unknown method(s) in {.arg methods}: {.val {missing_m}}. Available methods are {.val {avail}}",
      message_type = "error"
    )
  }
  res$summary <- res$summary[res$summary$method %in% methods, , drop = FALSE]
  if (is.data.frame(res$metrics) && "method" %in% colnames(res$metrics)) {
    res$metrics <- res$metrics[res$metrics$method %in% methods, , drop = FALSE]
    if (!is.null(res$provenance[["metric_keys_hash"]])) {
      res$provenance$metric_values_hash <- benchmark_metric_values_hash(
        res$metrics
      )
      res$provenance$metric_keys_hash <- benchmark_metric_keys_hash(res$metrics)
    }
  }
  if (is.data.frame(res$runs) && "method" %in% colnames(res$runs)) {
    res$runs <- res$runs[res$runs$method %in% methods, , drop = FALSE]
  }
  if (
    is.data.frame(res$predictions) &&
      nrow(res$predictions) > 0L &&
      "method" %in% colnames(res$predictions)
  ) {
    res$predictions <- res$predictions[
      res$predictions$method %in% methods,
      ,
      drop = FALSE
    ]
  }
  for (nm in names(res$artifacts)) {
    x <- res$artifacts[[nm]]
    if (is.data.frame(x) && "method" %in% names(x)) {
      res$artifacts[[nm]] <- x[x$method %in% methods, , drop = FALSE]
    }
  }
  res
}

benchmark_prepare_stat_theme <- function(theme_use, theme_args) {
  use_default_theme <- identical(theme_use, "theme_scop")
  out <- apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.position = "right",
      legend.justification = "center"
    )
  if (use_default_theme && !"plot.title" %in% names(theme_args)) {
    out <- out +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          hjust = 0.5,
          size = ggplot2::rel(1.1),
          margin = ggplot2::margin(b = 4)
        )
      )
  }
  if (use_default_theme && !"plot.subtitle" %in% names(theme_args)) {
    out <- out +
      ggplot2::theme(
        plot.subtitle = ggplot2::element_text(
          hjust = 0.5,
          size = ggplot2::rel(0.92),
          colour = "#475569",
          margin = ggplot2::margin(b = 4)
        )
      )
  }
  if (use_default_theme && !"panel.border" %in% names(theme_args)) {
    out <- out +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(
          fill = NA,
          colour = "black",
          linewidth = 0.45
        )
      )
  }
  if (use_default_theme && !"axis.line" %in% names(theme_args)) {
    out <- out +
      ggplot2::theme(
        axis.line = ggplot2::element_blank()
      )
  }
  out
}

benchmark_free_panel <- function(plot) {
  patchwork::wrap_elements(full = plot)
}

benchmark_has_fixed_aspect <- function(plot) {
  if (!inherits(plot, "ggplot")) {
    return(FALSE)
  }
  coords <- plot$coordinates
  inherits(coords, "CoordFixed") ||
    (!is.null(coords$ratio) && is.numeric(coords$ratio)) ||
    is.numeric(plot$theme$aspect.ratio)
}

benchmark_finalize_plots <- function(
  plots,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE
) {
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0L) {
    log_message(
      "No benchmark plots could be drawn",
      message_type = "error"
    )
  }
  if (isFALSE(combine)) {
    return(plots)
  }
  if (length(plots) == 1L) {
    return(plots[[1L]])
  }
  has_faceted <- any(vapply(
    plots,
    function(p) inherits(p, "ggplot") && !inherits(p$facet, "FacetNull"),
    logical(1)
  ))
  wrapped <- lapply(plots, function(p) {
    if (
      inherits(p, "ggplot") &&
        (benchmark_has_fixed_aspect(p) ||
          (has_faceted && !inherits(p$facet, "FacetNull")))
    ) {
      benchmark_free_panel(p)
    } else {
      p
    }
  })
  patchwork::wrap_plots(
    wrapped,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

benchmark_resolve_task_quality_metrics <- function(
  result,
  metrics = NULL,
  allow_resources = TRUE
) {
  if (identical(result$task, "spatial_domain")) {
    return(benchmark_plot_quality_metrics(
      result,
      metrics,
      allow_resources = allow_resources
    ))
  }
  available <- intersect(
    unique(as.character(result$metrics$metric)),
    names(result$summary)
  )
  if (allow_resources) {
    available <- union(
      available,
      intersect(names(result$summary), c("runtime_s", "peak_memory_mb"))
    )
  }
  if (!is.null(metrics)) {
    return(benchmark_table_selection(available, metrics, "metrics"))
  }
  selected <- benchmark_default_metrics(result, available)
  if (!length(selected)) {
    stop("No metrics are available for benchmark plotting.", call. = FALSE)
  }
  selected
}

benchmark_dispatch_single_plot <- function(
  result,
  object,
  plot_type,
  metrics,
  sort_by,
  show_values,
  include_resources,
  show_status,
  align_labels,
  alignment,
  show_truth,
  show_disagreement,
  boxplot_jitter,
  pt.size,
  pt.alpha,
  palette,
  palcolor,
  stat_theme,
  stat_theme_name,
  spatial_theme_name,
  theme_args,
  nrow,
  ncol,
  byrow,
  verbose,
  dots
) {
  if (identical(plot_type, "funkyheatmap")) {
    summary_df <- benchmark_collect_summary_data(
      srt = NULL,
      data = result$metrics,
      metrics = metrics
    )
    return(benchmark_summary_funkyheatmap(
      summary_df = summary_df,
      metrics = metrics,
      verbose = verbose
    ))
  }

  if (identical(result$task, "spatial_domain")) {
    if (identical(plot_type, "spatial")) {
      return(do.call(
        benchmark_spatial_domain_plot,
        c(
          list(
            result = result,
            object = object,
            metrics = metrics,
            sort_by = sort_by,
            show_truth = show_truth,
            align_labels = align_labels,
            alignment = alignment,
            palette = palette,
            palcolor = palcolor,
            theme_use = spatial_theme_name,
            theme_args = theme_args,
            nrow = nrow,
            ncol = ncol,
            byrow = byrow,
            combine = TRUE
          ),
          if (!is.null(pt.size)) list(pt.size = pt.size),
          if (!is.null(pt.alpha)) list(pt.alpha = pt.alpha),
          dots
        )
      ))
    }
    if (identical(plot_type, "agreement")) {
      return(do.call(
        benchmark_spatial_agreement_plot,
        c(
          list(
            result = result,
            object = object,
            metrics = metrics,
            sort_by = sort_by,
            alignment = alignment,
            show_disagreement = show_disagreement,
            palette = if (identical(palette, "Chinese")) NULL else palette,
            palcolor = palcolor,
            theme_use = spatial_theme_name,
            theme_args = theme_args,
            nrow = nrow,
            ncol = ncol,
            byrow = byrow,
            combine = TRUE
          ),
          if (!is.null(pt.size)) list(pt.size = pt.size),
          if (!is.null(pt.alpha)) list(pt.alpha = pt.alpha),
          dots
        )
      ))
    }
    if (plot_type %in% c("bar", "quality")) {
      sp_metrics <- benchmark_plot_quality_metrics(
        result,
        metrics,
        allow_resources = TRUE
      )
      sp_levels <- benchmark_plot_method_levels(
        result = result,
        metrics = sp_metrics,
        sort_by = sort_by
      )
      return(benchmark_quality_plot(
        result = result,
        metrics = sp_metrics,
        method_levels = sp_levels,
        show_values = show_values,
        palette = palette,
        palcolor = palcolor,
        theme_use = stat_theme,
        theme_args = theme_args
      ))
    }
    if (identical(plot_type, "heatmap")) {
      sp_metrics <- benchmark_plot_quality_metrics(
        result,
        metrics,
        allow_resources = TRUE
      )
      sp_levels <- benchmark_plot_method_levels(
        result = result,
        metrics = sp_metrics,
        sort_by = sort_by
      )
      return(benchmark_metric_heatmap(
        result = result,
        quality_metrics = sp_metrics,
        method_levels = sp_levels,
        show_values = show_values,
        theme_use = stat_theme,
        theme_args = theme_args,
        include_resources = include_resources
      ))
    }
    return(benchmark_result_plot(
      result = result,
      plot_type = plot_type,
      metrics = metrics,
      sort_by = sort_by,
      show_values = show_values,
      include_resources = include_resources,
      show_status = show_status,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme_name,
      theme_args = theme_args
    ))
  }

  quality_metrics <- benchmark_resolve_task_quality_metrics(
    result,
    metrics,
    allow_resources = TRUE
  )
  method_levels <- benchmark_plot_method_levels(
    result = result,
    metrics = quality_metrics,
    sort_by = sort_by
  )

  if (plot_type %in% c("bar", "quality")) {
    title_txt <- switch(
      result$task,
      integration = "Integration metrics",
      annotation = "Annotation metrics",
      deconvolution = "Deconvolution metrics",
      grn = "GRN inference metrics",
      ccc = "CCC benchmark metrics",
      cnv = "CNV benchmark metrics",
      metabolism = "Metabolism benchmark metrics",
      atac = "ATAC benchmark metrics",
      multiome = "Multiome benchmark metrics",
      "Benchmark metrics"
    )
    return(
      benchmark_quality_plot(
        result = result,
        metrics = quality_metrics,
        method_levels = method_levels,
        show_values = show_values,
        palette = palette,
        palcolor = palcolor,
        theme_use = stat_theme,
        theme_args = theme_args
      ) +
        ggplot2::labs(title = title_txt)
    )
  }

  if (identical(plot_type, "heatmap")) {
    return(benchmark_generic_heatmap(
      result = result,
      quality_metrics = quality_metrics,
      method_levels = method_levels,
      show_values = show_values,
      theme_use = stat_theme,
      theme_args = theme_args,
      include_resources = include_resources
    ))
  }

  if (identical(plot_type, "box")) {
    if (is.null(object) || !inherits(object, "Seurat")) {
      log_message(
        "{.arg plot_type = 'box'} requires a {.cls Seurat} object with per-cell LISI columns",
        message_type = "error"
      )
    }
    return(integration_benchmark_box(
      srt = object,
      info = result,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme_name,
      theme_args = theme_args,
      boxplot_jitter = boxplot_jitter,
      verbose = verbose
    ))
  }

  if (identical(plot_type, "umap")) {
    if (is.null(object) || !inherits(object, "Seurat")) {
      log_message(
        "{.arg plot_type = 'umap'} requires a {.cls Seurat} object with integrated UMAP reductions",
        message_type = "error"
      )
    }
    return(do.call(
      integration_benchmark_umap,
      c(
        list(
          srt = object,
          info = result,
          palette = palette,
          palcolor = palcolor,
          theme_use = stat_theme_name,
          theme_args = theme_args,
          pt.size = pt.size,
          pt.alpha = pt.alpha %||% 1,
          verbose = verbose
        ),
        dots
      )
    ))
  }

  if (identical(plot_type, "confusion")) {
    return(benchmark_annotation_confusion_plot(
      result = result,
      method_levels = method_levels,
      theme_use = stat_theme,
      theme_args = theme_args,
      nrow = nrow,
      ncol = ncol
    ))
  }

  if (identical(plot_type, "per_class")) {
    return(benchmark_annotation_per_class_plot(
      result = result,
      method_levels = method_levels,
      theme_use = stat_theme,
      theme_args = theme_args,
      metric = dots$per_class_metric %||% "f1",
      show_values = show_values,
      top_n = dots$top_n
    ))
  }

  if (identical(plot_type, "correlation")) {
    return(benchmark_deconvolution_correlation_plot(
      result = result,
      method_levels = method_levels,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme,
      theme_args = theme_args,
      nrow = nrow,
      ncol = ncol
    ))
  }

  if (identical(plot_type, "celltype_error")) {
    return(benchmark_deconvolution_celltype_error_plot(
      result = result,
      method_levels = method_levels,
      theme_use = stat_theme,
      theme_args = theme_args
    ))
  }

  if (identical(plot_type, "pr_roc")) {
    return(benchmark_grn_pr_roc_plot(
      result = result,
      method_levels = method_levels,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme,
      theme_args = theme_args
    ))
  }

  if (identical(plot_type, "overlap")) {
    return(benchmark_grn_overlap_plot(
      result = result,
      method_levels = method_levels,
      theme_use = stat_theme,
      theme_args = theme_args
    ))
  }

  if (identical(plot_type, "concordance")) {
    return(benchmark_ccc_concordance_plot(
      result = result,
      method_levels = method_levels,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme,
      theme_args = theme_args
    ))
  }

  if (identical(plot_type, "overview")) {
    left_title <- switch(
      result$task,
      integration = "Integration metrics",
      annotation = "Annotation metrics",
      deconvolution = "Deconvolution metrics",
      grn = "GRN inference metrics",
      ccc = "CCC benchmark metrics",
      "Benchmark metrics"
    )
    left <- benchmark_quality_plot(
      result = result,
      metrics = quality_metrics,
      method_levels = method_levels,
      show_values = show_values,
      palette = palette,
      palcolor = palcolor,
      theme_use = stat_theme,
      theme_args = theme_args
    ) +
      ggplot2::labs(title = left_title)

    has_per_class <- identical(result$task, "annotation") &&
      is.data.frame(result$artifacts$per_class) &&
      nrow(result$artifacts$per_class) > 0L
    has_ct_err <- identical(result$task, "deconvolution") &&
      is.data.frame(result$artifacts$per_celltype) &&
      nrow(result$artifacts$per_celltype) > 0L
    has_grn_curves <- identical(result$task, "grn") &&
      is.data.frame(result$artifacts$curves) &&
      nrow(result$artifacts$curves) > 0L
    has_ccc_jacc <- identical(result$task, "ccc") &&
      is.matrix(result$artifacts$jaccard) &&
      nrow(result$artifacts$jaccard) > 0L

    right <- if (identical(result$task, "integration")) {
      integration_benchmark_heatmap(
        info = result,
        metrics = metrics,
        theme_use = stat_theme_name,
        theme_args = theme_args
      )
    } else if (has_per_class) {
      benchmark_annotation_per_class_plot(
        result = result,
        method_levels = method_levels,
        theme_use = stat_theme,
        theme_args = theme_args
      )
    } else if (has_ct_err) {
      benchmark_deconvolution_celltype_error_plot(
        result = result,
        method_levels = method_levels,
        theme_use = stat_theme,
        theme_args = theme_args
      )
    } else if (has_grn_curves) {
      benchmark_grn_pr_roc_plot(
        result = result,
        method_levels = method_levels,
        palette = palette,
        palcolor = palcolor,
        theme_use = stat_theme,
        theme_args = theme_args
      )
    } else if (has_ccc_jacc) {
      benchmark_jaccard_heatmap_panel(
        mat = result$artifacts$jaccard,
        method_levels = method_levels,
        title = "Pairwise CCC concordance",
        fill_label = "Jaccard\nindex",
        theme_use = stat_theme,
        theme_args = theme_args
      )
    } else {
      benchmark_generic_heatmap(
        result = result,
        quality_metrics = quality_metrics,
        method_levels = method_levels,
        show_values = show_values,
        theme_use = stat_theme,
        theme_args = theme_args
      )
    }

    ov_widths <- if (has_grn_curves) {
      c(1.15, 1.75)
    } else if (length(quality_metrics) >= 4L) {
      c(1.35, 1.0)
    } else {
      c(1.15, 1.05)
    }
    overview <- patchwork::wrap_plots(
      benchmark_free_panel(left),
      right,
      nrow = 1L,
      widths = ov_widths
    )
    failed <- result$summary$status != "success"
    if (isTRUE(show_status) && any(failed)) {
      status <- benchmark_status_plot(result$summary[failed, , drop = FALSE])
      overview <- patchwork::wrap_plots(
        overview,
        status,
        ncol = 1L,
        heights = c(4, max(0.85, 0.48 * sum(failed)))
      )
    }
    return(
      overview +
        patchwork::plot_annotation(
          tag_levels = "a",
          theme = apply_plot_theme(stat_theme, theme_args) +
            ggplot2::theme(
              plot.tag = ggplot2::element_text(
                face = "bold",
                size = ggplot2::rel(1.05),
                color = "#1F2937"
              )
            )
        )
    )
  }

  log_message(
    "Unsupported {.arg plot_type} {.val {plot_type}}",
    message_type = "error"
  )
}

benchmark_runtime_only_plot <- function(
  data,
  method_levels,
  resource_scale,
  theme_use,
  theme_args
) {
  data$method <- factor(data$method, levels = rev(method_levels))
  x_log <- benchmark_resource_log(data$runtime_s, resource_scale)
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
  x_base <- if (x_log) min(data$runtime_s, na.rm = TRUE) * 0.8 else 0
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data[["runtime_s"]],
      y = .data[["method"]],
      fill = .data[["quality"]]
    )
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = x_base,
        xend = .data[["runtime_s"]],
        yend = .data[["method"]]
      ),
      color = "#94A3B8",
      linewidth = 1.1,
      alpha = 0.6
    ) +
    ggplot2::geom_point(
      shape = 21,
      size = 4.2,
      stroke = 0.6,
      color = "#1F2937"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = benchmark_format_metric(.data[["runtime_s"]], "runtime_s")
      ),
      color = "#1F2937",
      hjust = -0.35,
      size = 2.65
    ) +
    ggplot2::scale_fill_gradientn(
      colors = palette_colors(palette = "Reds"),
      limits = fill_limits,
      oob = scales::squish,
      na.value = "#D6D8DC",
      guide = plot_colorbar(
        barwidth = grid::unit(3.6, "mm"),
        barheight = grid::unit(26, "mm"),
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::labs(
      title = "Runtime efficiency",
      subtitle = "Peak memory not profiled",
      x = if (x_log) "Runtime (s, log10)" else "Runtime (s)",
      y = NULL,
      fill = "Mean\nquality"
    ) +
    plot_theme +
    ggplot2::theme(
      panel.grid.major.x = plot_grid_line(),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5,
        size = ggplot2::rel(0.82),
        color = "#64748B"
      ),
      legend.title = ggplot2::element_text(lineheight = 0.95)
    )
  if (x_log) {
    p <- p +
      ggplot2::scale_x_log10(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.06, 0.24))
      )
  } else {
    p <- p +
      ggplot2::scale_x_continuous(
        labels = benchmark_format_axis_number,
        expand = ggplot2::expansion(mult = c(0.04, 0.24))
      )
  }
  adjust_unclipped_border(
    p +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::theme(plot.margin = ggplot2::margin(5, 10, 5, 5))
  )
}

benchmark_generic_heatmap <- function(
  result,
  quality_metrics,
  method_levels,
  show_values,
  theme_use,
  theme_args,
  include_resources = TRUE
) {
  metrics <- quality_metrics
  if (isTRUE(include_resources)) {
    for (field in c("runtime_s", "peak_memory_mb")) {
      if (any(is.finite(result$summary[[field]]))) {
        metrics <- union(metrics, field)
      }
    }
  }
  benchmark_metric_heatmap(
    result,
    metrics,
    method_levels,
    show_values,
    theme_use,
    theme_args,
    FALSE
  ) +
    ggplot2::labs(title = benchmark_collection_task_title(result$task))
}

#' @rdname BenchmarkPlot
#' @param x A benchmark result, collection or tuning record.
#' @export
plot.benchmark_result <- function(x, ...) {
  BenchmarkPlot(x, ...)
}

#' @rdname BenchmarkPlot
#' @export
plot.benchmark_collection <- plot.benchmark_result

#' @rdname BenchmarkPlot
#' @export
plot.benchmark_tuning <- plot.benchmark_result
