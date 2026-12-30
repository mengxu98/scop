#' @title Plot CNV results
#'
#' @md
#' @inheritParams CellDimPlot
#' @inheritParams SpatialSpotPlot
#' @param plot_type Plot type: `"heatmap"`, `"dim"`, `"spatial"`, `"bar"`, or `"tree"`.
#' Heatmaps show cells in rows and features in columns. Use `cluster_columns`
#' for cells or `cluster_rows` for features; both default to `FALSE`.
#' @param tool_name Name of the stored CNV results.
#' @param method Stored CNV method, matched case-insensitively as in [RunCNV()].
#'   `NULL` uses the active method.
#' @param group.by A metadata column identifying heatmap or bar groups. For
#'   dimension and spatial plots, this selects a column when `value` is omitted.
#' Heatmaps prefer the grouping saved by RunCNV when available.
#' @param value Metadata column for `"dim"`, `"spatial"`, or `"bar"`. Explicit
#'   columns take precedence over the selected result's stored cell annotations.
#' @param cluster_tree_by Build the tree from cells or CNV clusters.
#' @param palette,palcolor Colors for discrete groups. Named `palcolor` entries
#'   override matching labels, including the built-in CNV class colors.
#' @param heatmap_palette,heatmap_palcolor Colors for heatmap scores.
#' Defaults to muted blue, white, and red.
#' @param title,subtitle Plot title and ggplot subtitle.
#' @param heatmap_limits Color limits. `NULL` uses `c(0.75, 1.25)` for inferCNV
#' and `c(-1, 1)` otherwise. `"auto"` uses the 95th percentile of absolute
#' deviations from the method's midpoint (1 or 0), with the method limits as
#' fallback. A numeric pair sets the limits and must span the midpoint.
#' @param max_cells Maximum number of displayed cells. When omitted, heatmaps
#'   use up to 2000 cells and cell trees use all cells in the object with stored
#'   profiles. Use `NULL` to keep all. Exact trees require quadratic distance storage.
#' @param sample_by Optional metadata column for heatmaps and cell trees.
#'   Reserve one cell per observed group before sampling without replacement.
#'   `max_cells` must allow at least one cell from every group.
#' @param aggregate_by Optional metadata column for mean heatmap profiles using
#'   all available cells, ignoring missing scores. Factor order is preserved.
#'   Replaces cell sampling and grouping. Do not combine with `sample_by` or
#'   `group.by`. All-missing windows remain missing.
#' @param ... Additional arguments passed to the selected plot.
#' @details For fastCNV results with independent references, identically
#' named windows can cover different genes across samples. Aggregated
#' heatmaps and trees warn when comparing such samples.
#'
#' @return A `ComplexHeatmap::Heatmap` for `"heatmap"`, an `hclust` for
#' `"tree"`, or a `ggplot`, `patchwork`, or list of `ggplot` objects otherwise.
#'
#' @seealso [RunCNV()]
#' @export
#' @inherit RunCNV examples source
CNVPlot <- function(
  object,
  plot_type = c("heatmap", "dim", "spatial", "bar", "tree"),
  tool_name = "CNV",
  method = NULL,
  group.by = NULL,
  reduction = NULL,
  value = NULL,
  cluster_tree_by = c("cluster", "cell"),
  palette = "Chinese",
  palcolor = NULL,
  heatmap_palette = "RdBu",
  heatmap_palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  heatmap_limits = NULL,
  ...,
  max_cells = NULL,
  sample_by = NULL,
  aggregate_by = NULL
) {
  check_removed_arguments(...names())
  check_r("withr", verbose = FALSE)
  withr::local_preserve_seed()
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  plot_type <- match.arg(plot_type)
  cluster_tree_by <- match.arg(cluster_tree_by)
  bundle <- cnv_get_method_bundle(srt, tool_name = tool_name, method = method)
  method <- bundle$method
  if (!is.null(aggregate_by) && plot_type != "heatmap") {
    log_message(
      "{.arg aggregate_by} requires a heatmap",
      message_type = "error"
    )
  }
  if (
    !is.null(sample_by) &&
      plot_type != "heatmap" &&
      !(plot_type == "tree" && cluster_tree_by == "cell")
  ) {
    log_message(
      "{.arg sample_by} requires a heatmap or cell tree",
      message_type = "error"
    )
  }
  if (plot_type %in% c("dim", "spatial")) {
    value <- value %||% group.by
  }
  default_group <- plot_type == "heatmap" &&
    is.null(group.by) &&
    is.null(aggregate_by)
  saved_group <- bundle$parameters$group.by
  if (
    default_group &&
      length(saved_group) == 1L &&
      saved_group %in% colnames(srt[[]])
  ) {
    group.by <- saved_group
    default_group <- FALSE
  }
  default_value <- plot_type %in% c("bar", "dim", "spatial") && is.null(value)
  if (default_group || default_value) {
    field <- cnv_plot_field(
      srt,
      bundle,
      tool_name,
      if (plot_type %in% c("dim", "spatial")) "score" else "cluster"
    )
    if (!is.null(field)) {
      # Keep explicitly selected metadata intact, even if another run reused
      # this prefix. Only the local plotting object receives the saved values.
      column <- field$column
      if (!is.null(field$values)) {
        if (column %in% c(group.by, sample_by)) {
          column <- utils::tail(
            make.unique(c(colnames(srt@meta.data), column)),
            1L
          )
        }
        srt@meta.data[[column]] <- field$values
      }
      if (default_group) group.by <- column else value <- column
    } else if (default_value) {
      log_message(
        "No usable CNV metadata for method {.val {method}} in {.val {tool_name}}",
        message_type = "error"
      )
    }
  }

  switch(
    plot_type,
    heatmap = {
      if (missing(heatmap_palette) && is.null(heatmap_palcolor)) {
        heatmap_palcolor <- c("#285E89", "#F9F9F7", "#AB403C")
      }
      cnv_plot_heatmap(
        srt = srt,
        max_cells = if (missing(max_cells)) 2000L else max_cells,
        sample_by = sample_by,
        aggregate_by = aggregate_by,
        bundle = bundle,
        method = method,
        group.by = group.by,
        palette = palette,
        palcolor = palcolor,
        heatmap_palette = heatmap_palette,
        heatmap_palcolor = heatmap_palcolor,
        heatmap_limits = heatmap_limits,
        title = title,
        ...
      )
    },
    dim = cnv_plot_dim(
      srt = srt,
      reduction = reduction,
      value = value,
      palette = palette,
      palcolor = palcolor,
      title = title,
      subtitle = subtitle,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    ),
    spatial = cnv_plot_spatial(
      srt = srt,
      value = value,
      palette = palette,
      palcolor = palcolor,
      title = title,
      subtitle = subtitle,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    ),
    bar = cnv_plot_bar(
      srt = srt,
      group.by = group.by,
      value = value,
      palette = palette,
      palcolor = palcolor,
      title = title,
      subtitle = subtitle,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    ),
    tree = cnv_plot_tree(
      bundle = bundle,
      by = cluster_tree_by,
      max_cells = max_cells,
      sample_by = sample_by,
      srt = srt,
      ...
    )
  )
}

cnv_get_method_bundle <- function(srt, tool_name, method = NULL) {
  tool <- srt@tools[[tool_name]]
  if (is.null(tool) || is.null(tool$methods)) {
    log_message(
      "Cannot find CNV results in {.code srt@tools[[{tool_name}]]}",
      message_type = "error"
    )
  }
  method <- method %||% tool$active_method
  if (!is.null(method)) {
    method <- cnv_match_method(method)
  }
  if (is.null(method) || !method %in% names(tool$methods)) {
    log_message(
      "{.arg method} must be one of stored CNV methods: {.val {names(tool$methods)}}",
      message_type = "error"
    )
  }
  bundle <- tool$methods[[method]]
  bundle$method <- method
  bundle
}

cnv_plot_heatmap <- function(
  srt,
  bundle,
  method,
  group.by = NULL,
  max_cells = 2000,
  sample_by = NULL,
  aggregate_by = NULL,
  heatmap_palette = "RdBu",
  heatmap_palcolor = NULL,
  palette = "Chinese",
  palcolor = NULL,
  title = NULL,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  use_raster = TRUE,
  heatmap_limits = NULL,
  ...
) {
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  check_r("ComplexHeatmap", verbose = FALSE)

  check_r("circlize", verbose = FALSE)
  mat <- cnv_require_matrix(bundle)
  cells <- intersect(colnames(mat), colnames(srt))
  if (length(cells) == 0L) {
    log_message(
      "CNV matrix contains no cells present in {.arg srt}",
      message_type = "error"
    )
  }
  if (!is.null(aggregate_by)) {
    if (!is.null(sample_by) || !is.null(group.by)) {
      log_message(
        "Use {.arg aggregate_by} without {.arg sample_by} or {.arg group.by}",
        message_type = "error"
      )
    }
    groups <- cnv_plot_groups(srt, cells, aggregate_by)
    cnv_check_window_comparison(srt, bundle, cells)
    mat <- cnv_group_profiles(mat, cells, groups)
    cells <- colnames(mat)
    if (missing(show_column_names)) {
      show_column_names <- TRUE
    }
  } else {
    groups <- if (!is.null(sample_by)) cnv_plot_groups(srt, cells, sample_by)
    cells <- cnv_plot_cells(cells, max_cells, groups)
  }
  row_order <- seq_len(nrow(mat))
  bin_info <- bundle$bin_info
  if (
    identical(method, "fastCNV") &&
      (is.null(bin_info) ||
        nrow(bin_info) != nrow(mat) ||
        !any(!is.na(bin_info$chr) & nzchar(bin_info$chr)))
  ) {
    windows <- rownames(mat)
    if (
      all(grepl(
        "^(?:chr)?(?:[1-9]|1[0-9]|2[0-3]|X|Y)[.][pq][0-9]+$",
        windows,
        ignore.case = TRUE,
        perl = TRUE
      ))
    ) {
      # Sample-specific windows may have been appended after the first
      # sample's q arm. Sort by arm and numeric index, not insertion order.
      arm <- tolower(sub("^.*[.]([pqPQ]).*$", "\\1", windows))
      index <- as.numeric(sub("^.*[.][pqPQ]", "", windows))
      bin_info <- data.frame(
        chr = sub("[.].*$", "", windows),
        start = index + (arm == "q") * (max(index) + 1)
      )
    }
  }
  if (!is.null(bin_info) && nrow(bin_info) == nrow(mat)) {
    row_order <- cnv_bin_order(bin_info)
    bin_info <- bin_info[row_order, , drop = FALSE]
  }
  if (is.null(bin_info) || nrow(bin_info) != nrow(mat)) {
    row_split <- NULL
  } else {
    row_split <- as.character(bin_info$chr)
    row_split[is.na(row_split) | !nzchar(row_split)] <- "unknown"
    row_split <- factor(
      as.character(row_split),
      levels = unique(as.character(row_split))
    )
  }

  group_values <- group_colors <- NULL
  if (!is.null(group.by)) {
    cnv_validate_metadata(srt, group.by, "group.by")
    group_values <- srt@meta.data[cells, group.by, drop = TRUE]
    if (!is.factor(group_values)) {
      group_values <- factor(
        as.character(group_values),
        levels = unique(as.character(group_values))
      )
    }
    group_order <- order(group_values, na.last = TRUE)
    cells <- cells[group_order]
    group_values <- group_values[group_order]
    group_colors <- list(
      group = cnv_discrete_colors(
        group_values,
        palette = palette,
        palcolor = palcolor
      )
    )
  }

  mat <- as.matrix(mat[row_order, cells, drop = FALSE])
  is_infercnv <- identical(method, "infercnv")
  neutral <- if (is_infercnv) 1 else 0
  default_limits <- if (is_infercnv) c(0.75, 1.25) else c(-1, 1)
  limits <- cnv_heatmap_limits(mat, heatmap_limits, default_limits, neutral)
  colors <- palette_colors(
    n = 101L,
    palette = heatmap_palette,
    palcolor = heatmap_palcolor
  )
  legend_at <- c(limits[1L], neutral, limits[2L])
  n_side <- (length(colors) + 1L) %/% 2L
  breaks <- c(
    seq(limits[1L], neutral, length.out = n_side),
    seq(neutral, limits[2L], length.out = n_side)[-1L]
  )
  ticks <- format(legend_at, digits = 4L, trim = TRUE)
  if (anyDuplicated(ticks)) {
    ticks <- format(legend_at, digits = 17L, trim = TRUE)
  }

  chr <- if (!is.null(row_split) && any(row_split != "unknown")) row_split
  Heatmap <- get_namespace_fun("ComplexHeatmap", "Heatmap")
  HeatmapAnnotation <- get_namespace_fun("ComplexHeatmap", "HeatmapAnnotation")
  legend_style <- list(
    title = group.by,
    title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 8),
    legend_gp = heatmap_border_gp(TRUE, "black"),
    border = heatmap_legend_border(TRUE, "black")
  )
  args <- list(
    matrix = t(mat),
    name = paste0(method, " CNV"),
    col = circlize::colorRamp2(breaks, colors),
    column_title = if (!identical(title, "")) title %||% paste0(method, " CNV"),
    column_title_gp = grid::gpar(fontsize = 10, fontface = "plain"),
    row_title = rep("", max(1L, length(unique(group_values)))),
    row_split = group_values,
    column_split = chr,
    row_gap = grid::unit(0.5, "mm"),
    column_gap = grid::unit(0.12, "mm"),
    cluster_rows = cluster_columns,
    cluster_columns = cluster_rows,
    cluster_row_slices = FALSE,
    cluster_column_slices = FALSE,
    show_row_names = show_column_names,
    show_column_names = show_row_names,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    use_raster = use_raster,
    border = TRUE,
    border_gp = heatmap_border_gp(TRUE, "grey55", 0.85),
    left_annotation = if (!is.null(group_values)) {
      HeatmapAnnotation(
        group = group_values,
        col = group_colors,
        which = "row",
        show_annotation_name = FALSE,
        simple_anno_size = grid::unit(3.5, "mm"),
        border = TRUE,
        annotation_legend_param = list(group = legend_style)
      )
    },
    top_annotation = if (!is.null(chr)) {
      HeatmapAnnotation(
        chromosome = cnv_chromosome_strip(chr, method),
        show_annotation_name = FALSE
      )
    },
    heatmap_legend_param = heatmap_colorbar_params(
      title = switch(
        method,
        infercnv = "Relative expression",
        fastCNV = "Window score",
        copykat = "CNA score",
        scevan = "Relative CNA",
        numbat = "Signed CNV evidence",
        "CNV"
      ),
      at = legend_at,
      labels = ticks
    )
  )
  dots <- list(...)
  if (is.list(dots$heatmap_legend_param)) {
    args$heatmap_legend_param <- utils::modifyList(
      args$heatmap_legend_param,
      dots$heatmap_legend_param
    )
    if (
      !is.null(dots$heatmap_legend_param$at) &&
        is.null(dots$heatmap_legend_param$labels)
    ) {
      args$heatmap_legend_param$labels <- as.character(
        dots$heatmap_legend_param$at
      )
    }
    dots$heatmap_legend_param <- NULL
  }
  do.call(Heatmap, c(args[setdiff(names(args), names(dots))], dots))
}

cnv_heatmap_limits <- function(mat, limits, defaults, neutral) {
  if (is.null(limits)) {
    return(defaults)
  }
  if (identical(limits, "auto")) {
    if (!is.finite(min(mat)) || !is.finite(max(mat))) {
      mat <- mat[is.finite(mat)]
    }
    deviations <- if (neutral == 0) abs(mat) else abs(mat - neutral)
    if (!length(deviations)) {
      return(defaults)
    }
    span <- stats::quantile(deviations, 0.95, names = FALSE)
    limits <- neutral + c(-span, span)
    return(
      if (limits[1L] < neutral && limits[2L] > neutral) limits else defaults
    )
  }
  if (
    !is.numeric(limits) ||
      is.complex(limits) ||
      length(limits) != 2L ||
      any(!is.finite(limits)) ||
      limits[1L] >= neutral ||
      limits[2L] <= neutral
  ) {
    log_message(
      "{.arg heatmap_limits} must be {.val auto} or two finite values that strictly span the neutral value ({neutral})",
      message_type = "error"
    )
  }
  limits
}

cnv_chromosome_strip <- function(chromosomes, method) {
  labels <- sub("^chr", "", levels(chromosomes), ignore.case = TRUE)
  if (method %in% c("fastCNV", "copykat")) {
    labels[labels == "23"] <- "X"
  }
  n <- length(labels)
  if (n > 12L) {
    keep <- unique(c(seq.int(1L, n, by = 3L), n))
    if (length(keep) > 1L && diff(utils::tail(keep, 2L)) == 1L) {
      keep <- keep[-(length(keep) - 1L)]
    }
    labels[-keep] <- ""
  }
  widths <- as.numeric(table(chromosomes)) / length(chromosomes)
  labels[widths < ifelse(nchar(labels) > 1L, 0.032, 0.020)] <- ""
  names(labels) <- levels(chromosomes)
  fills <- stats::setNames(rep_len(c("#D5DCE3", "#ECEFF2"), n), names(labels))
  anno_block <- get_namespace_fun("ComplexHeatmap", "anno_block")
  callback <- if ("panel_fun" %in% names(formals(anno_block))) {
    "panel_fun"
  } else {
    "graphics"
  }
  args <- list(height = grid::unit(3.2, "mm"))
  args[[callback]] <- function(index, levels) {
    chromosome <- as.character(chromosomes[index[1L]])
    grid::grid.rect(gp = grid::gpar(fill = fills[[chromosome]], col = NA))
    grid::grid.text(
      labels[[chromosome]],
      gp = grid::gpar(fontsize = 7.5, col = "#1F2937")
    )
  }
  do.call(anno_block, args)
}

cnv_plot_dim <- function(
  srt,
  reduction = NULL,
  value = NULL,
  palette = "Chinese",
  palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  cnv_validate_metadata(srt, value, "value")
  value_data <- srt@meta.data[[value]]
  if (is.numeric(value_data) || is.integer(value_data)) {
    FeatureDimPlot(
      object = srt,
      features = value,
      reduction = reduction,
      palette = palette,
      palcolor = palcolor,
      title = title %||% value,
      subtitle = subtitle,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    )
  } else {
    palcolor <- cnv_discrete_colors(
      value_data,
      palette = palette,
      palcolor = palcolor
    )
    CellDimPlot(
      object = srt,
      group.by = value,
      reduction = reduction,
      palette = palette,
      palcolor = palcolor,
      title = title %||% value,
      subtitle = subtitle,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    )
  }
}

cnv_plot_spatial <- function(
  srt,
  value = NULL,
  palette = "Chinese",
  palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  cnv_validate_metadata(srt, value, "value")
  value_data <- srt@meta.data[[value]]
  if (!is.numeric(value_data) && !is.integer(value_data)) {
    palcolor <- cnv_discrete_colors(
      value_data,
      palette = palette,
      palcolor = palcolor
    )
  }
  p <- SpatialSpotPlot(
    object = srt,
    group.by = value,
    palette = palette,
    palcolor = palcolor,
    theme_use = theme_use,
    theme_args = theme_args,
    ...
  )
  if (inherits(p, "ggplot")) {
    p <- p + ggplot2::labs(title = title %||% value, subtitle = subtitle)
  }
  p
}

cnv_plot_bar <- function(
  srt,
  group.by = NULL,
  value = NULL,
  palette = "Chinese",
  palcolor = NULL,
  position = c("fill", "stack", "dodge"),
  title = NULL,
  subtitle = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  position <- match.arg(position)
  if (is.null(value) || !value %in% colnames(srt@meta.data)) {
    log_message(
      "No CNV prediction or cluster metadata column is available for bar plotting",
      message_type = "error"
    )
  }
  group.by <- group.by %||% "All.cells"
  df <- srt@meta.data
  if (identical(group.by, "All.cells")) {
    df[[group.by]] <- "All.cells"
  } else {
    cnv_validate_metadata(srt, group.by, "group.by")
  }
  df <- df[, c(group.by, value), drop = FALSE]
  colnames(df) <- c("group", "value")
  df$value <- as.character(df$value)
  df$value[is.na(df$value) | !nzchar(df$value)] <- "NA"
  value_levels <- cnv_order_cnv_levels(unique(df$value))
  group_levels <- if (is.factor(df$group)) {
    levels(droplevels(df$group))
  } else {
    unique(as.character(df$group))
  }
  # table() would silently discard cells without a group.
  df$group <- as.character(df$group)
  missing_group <- is.na(df$group) | !nzchar(df$group)
  if (any(missing_group)) {
    group_levels <- group_levels[!is.na(group_levels) & nzchar(group_levels)]
    group_levels <- make.unique(c(group_levels, "Missing"))
    df$group[missing_group] <- utils::tail(group_levels, 1L)
  }
  df$value <- factor(df$value, levels = value_levels)
  df$group <- factor(df$group, levels = group_levels)
  summary_df <- as.data.frame(
    table(group = df$group, value = df$value),
    stringsAsFactors = FALSE
  )
  summary_df$n <- as.numeric(summary_df$Freq)
  summary_df$Freq <- NULL
  totals <- tapply(summary_df$n, summary_df$group, sum)
  summary_df$fraction <- summary_df$n / totals[as.character(summary_df$group)]
  summary_df$y <- if (identical(position, "fill")) {
    summary_df$fraction
  } else {
    summary_df$n
  }
  colors <- cnv_discrete_colors(
    summary_df$value,
    palette = palette,
    palcolor = palcolor
  )
  ggplot2::ggplot(
    summary_df,
    ggplot2::aes(x = .data$group, y = .data$y, fill = .data$value)
  ) +
    ggplot2::geom_col(
      position = if (identical(position, "fill")) "stack" else position,
      width = 0.72,
      ...
    ) +
    ggplot2::scale_fill_manual(values = colors, name = value) +
    ggplot2::labs(
      x = group.by,
      y = if (identical(position, "fill")) "Fraction" else "Cells",
      title = title %||% "CNV composition",
      subtitle = subtitle
    ) +
    ggplot2::scale_y_continuous(
      labels = if (identical(position, "fill")) {
        function(x) paste0(round(x * 100), "%")
      } else {
        ggplot2::waiver()
      },
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    apply_plot_theme(
      theme_use = theme_use,
      theme_args = theme_args,
      fallback = ggplot2::theme
    )
}

cnv_check_window_comparison <- function(srt, bundle, cells) {
  params <- bundle$parameters
  if (
    is.null(srt) ||
      !identical(bundle$method, "fastCNV") ||
      !isFALSE(params$pooledReference) ||
      is.null(params$sample.by) ||
      !params$sample.by %in% colnames(srt@meta.data)
  ) {
    return(invisible(NULL))
  }
  samples <- srt@meta.data[cells, params$sample.by, drop = TRUE]
  if (
    length(unique(samples[!is.na(samples) & nzchar(as.character(samples))])) >
      1L
  ) {
    log_message(
      "With independent fastCNV references, windows with the same name can contain different genes across samples. Consider rerunning with {.code pooledReference = TRUE}.",
      message_type = "warning"
    )
  }
}

cnv_plot_groups <- function(srt, cells, column) {
  cnv_validate_metadata(srt, column, "column")
  group <- srt@meta.data[cells, column, drop = TRUE]
  if (anyNA(group) || any(!nzchar(as.character(group)))) {
    log_message(
      "Missing group labels in {.val {column}}",
      message_type = "error"
    )
  }
  if (is.factor(group)) {
    return(droplevels(group))
  }
  group <- as.character(group)
  factor(group, levels = unique(group))
}

cnv_plot_cells <- function(cells, max_cells, groups = NULL) {
  if (is.null(max_cells) || identical(max_cells, Inf)) {
    return(cells)
  }
  if (
    !is.numeric(max_cells) ||
      length(max_cells) != 1L ||
      !is.finite(max_cells) ||
      max_cells < 1 ||
      max_cells != floor(max_cells)
  ) {
    log_message(
      "{.arg max_cells} must be a positive integer or NULL",
      message_type = "error"
    )
  }
  if (length(cells) <= max_cells) {
    return(cells)
  }
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  set.seed(11)
  if (is.null(groups)) {
    return(sample(cells, max_cells))
  }
  if (nlevels(groups) > max_cells) {
    log_message(
      "{.arg max_cells} must cover every group in {.arg sample_by}",
      message_type = "error"
    )
  }
  shuffled <- sample.int(length(cells))
  first <- !duplicated(groups[shuffled])
  cells[c(shuffled[first], shuffled[!first])[seq_len(max_cells)]]
}

# Aggregate windows in bounded blocks, without transposing all cells.
cnv_group_profiles <- function(mat, cells, groups) {
  indices <- split(match(cells, colnames(mat)), groups, drop = TRUE)
  out <- matrix(
    NA_real_,
    nrow(mat),
    length(indices),
    dimnames = list(rownames(mat), names(indices))
  )
  for (i in seq_along(indices)) {
    cols <- indices[[i]]
    height <- max(1L, 1048576L %/% length(cols))
    for (start in seq.int(1L, nrow(mat), by = height)) {
      rows <- seq.int(start, min(nrow(mat), start + height - 1L))
      block <- as.matrix(mat[rows, cols, drop = FALSE])
      out[rows, i] <- rowMeans(block, na.rm = TRUE)
    }
  }
  out[is.nan(out)] <- NA_real_
  out
}

# Write the lower triangle in dist order without a second square matrix.
cnv_correlation_dist <- function(mat, block_size = 512L) {
  n <- ncol(mat)
  if (n <= block_size) {
    return(stats::as.dist(1 - stats::cor(mat, use = "pairwise.complete.obs")))
  }
  values <- numeric(n * (n - 1) / 2)
  starts <- seq.int(1L, n, by = block_size)
  for (start in starts) {
    cols <- seq.int(start, min(start + block_size - 1L, n))
    x <- mat[, cols, drop = FALSE]
    for (other in starts[starts >= start]) {
      rows <- seq.int(other, min(other + block_size - 1L, n))
      y <- if (other == start) x else mat[, rows, drop = FALSE]
      distances <- 1 - stats::cor(x, y, use = "pairwise.complete.obs")
      for (j in seq_along(cols)) {
        col <- cols[j]
        keep <- rows > col
        offset <- (col - 1) * (2 * n - col) / 2
        values[offset + rows[keep] - col] <- distances[j, keep]
      }
    }
  }
  structure(
    values,
    Size = n,
    Labels = colnames(mat),
    Diag = FALSE,
    Upper = FALSE,
    class = "dist"
  )
}

cnv_plot_tree <- function(
  bundle,
  by = c("cluster", "cell"),
  distance = c("euclidean", "correlation"),
  hclust_method = "ward.D2",
  max_cells = NULL,
  sample_by = NULL,
  srt = NULL,
  ...
) {
  by <- match.arg(by)
  distance <- match.arg(distance)
  mat <- cnv_require_matrix(bundle)
  cells <- colnames(mat)
  if (!is.null(srt)) {
    cells <- intersect(cells, colnames(srt))
  }
  if (length(cells) < 2L) {
    log_message(
      "CNV tree requires at least two cells",
      message_type = "error"
    )
  }
  if (identical(by, "cluster")) {
    cell_info <- bundle$cell_info
    cluster <- cell_info$cluster[match(cells, cell_info$cell)]
    if (all(is.na(cluster) | !nzchar(as.character(cluster)))) {
      log_message(
        "CNV cluster information is unavailable; use {.arg cluster_tree_by = 'cell'}",
        message_type = "error"
      )
    }
    cnv_check_window_comparison(srt, bundle, cells[!is.na(cluster)])
    mat <- cnv_group_profiles(mat, cells, as.character(cluster))
  } else {
    groups <- if (!is.null(sample_by)) cnv_plot_groups(srt, cells, sample_by)
    cells <- cnv_plot_cells(cells, max_cells, groups)
    cnv_check_window_comparison(srt, bundle, cells)
    if (!identical(cells, colnames(mat))) {
      mat <- mat[, cells, drop = FALSE]
    }
  }
  if (ncol(mat) < 2L || ncol(mat) > 65536L) {
    log_message(
      "CNV trees require 2 to 65536 profiles. For a cell tree, reduce {.arg max_cells}.",
      message_type = "error"
    )
  }
  mat <- as.matrix(mat)
  if (!is.finite(min(mat)) || !is.finite(max(mat))) {
    mat[!is.finite(mat)] <- 0
  }
  dist_obj <- if (identical(distance, "correlation")) {
    cnv_correlation_dist(mat)
  } else {
    stats::dist(t(mat), method = "euclidean")
  }
  stats::hclust(dist_obj, method = hclust_method, ...)
}

cnv_require_matrix <- function(bundle) {
  mat <- bundle$cnv_matrix
  if (is.null(mat)) {
    log_message(
      "CNV matrix was not stored for this result. Re-run {.fn RunCNV} with {.arg store_matrix = TRUE}",
      message_type = "error"
    )
  }
  if (nrow(mat) == 0L || ncol(mat) == 0L) {
    log_message(
      "Stored CNV matrix is empty",
      message_type = "error"
    )
  }
  mat
}

cnv_plot_field <- function(srt, bundle, tool_name, fallback) {
  prefix <- bundle$parameters$prefix %||% "CNV"
  info <- bundle$cell_info
  indices <- match(colnames(srt), info$cell)
  has_values <- function(x) {
    if (is.numeric(x)) {
      any(is.finite(x))
    } else {
      any(!is.na(x) & nzchar(as.character(x)))
    }
  }
  for (field in c("prediction", fallback)) {
    column <- paste(prefix, bundle$method, field, sep = "_")
    if (!is.null(info$cell) && field %in% names(info)) {
      values <- info[[field]][indices]
      if (has_values(values)) {
        return(list(column = column, values = values))
      }
      next
    }
    # Older bundles may only have metadata columns. A generic label belongs
    # to the active method, never to an explicitly selected previous one.
    candidates <- column
    if (identical(bundle$method, srt@tools[[tool_name]]$active_method)) {
      candidates <- c(column, paste(prefix, field, sep = "_"))
    }
    for (candidate in intersect(candidates, colnames(srt@meta.data))) {
      values <- srt@meta.data[[candidate]]
      if (has_values(values)) {
        return(list(column = candidate))
      }
    }
  }
  NULL
}

cnv_bin_order <- function(bin_info) {
  chr <- as.character(bin_info$chr %||% rep(NA_character_, nrow(bin_info)))
  chr_clean <- sub("^chr", "", chr, ignore.case = TRUE)
  chr_clean <- toupper(chr_clean)
  chr_clean[chr_clean == "23" & !is.na(chr_clean)] <- "X"
  standard <- c(as.character(seq_len(22)), "X", "Y", "M", "MT")
  chr_rank <- match(chr_clean, unique(c(standard, chr_clean)))
  start <- suppressWarnings(as.numeric(
    bin_info$start %||% seq_len(nrow(bin_info))
  ))
  start[!is.finite(start)] <- seq_len(length(start))[!is.finite(start)]
  order(chr_rank, start, seq_along(chr_rank), na.last = TRUE)
}

cnv_discrete_colors <- function(values, palette = "Chinese", palcolor = NULL) {
  values <- if (is.factor(values)) {
    levels(droplevels(values))
  } else {
    cnv_order_cnv_levels(unique(as.character(values)))
  }
  values <- values[!is.na(values)]
  if (length(palcolor) && is.null(names(palcolor))) {
    return(palette_colors(values, palette = palette, palcolor = palcolor))
  }
  fallback <- palette_colors(values, palette = palette)
  defaults <- c(
    aneuploid = "#C44E52",
    tumor = "#C44E52",
    malignant = "#C44E52",
    altered = "#C44E52",
    gain = "#E76F51",
    amplification = "#E76F51",
    amp = "#E76F51",
    diploid = "#4C72B0",
    normal = "#4C72B0",
    neutral = "#BDBDBD",
    loss = "#3B6FB6",
    deletion = "#3B6FB6",
    del = "#3B6FB6",
    na = "#BDBDBD"
  )
  out <- fallback
  keys <- tolower(values)
  matched <- keys %in% names(defaults)
  out[matched] <- defaults[keys[matched]]
  names(out) <- values
  if (length(palcolor)) {
    named <- intersect(values, names(palcolor))
    out[named] <- spatial_palette_colors(named, palcolor = palcolor)
  }
  out
}

cnv_order_cnv_levels <- function(values) {
  values <- as.character(values)
  priority <- c(
    "aneuploid",
    "tumor",
    "malignant",
    "altered",
    "gain",
    "amplification",
    "amp",
    "loss",
    "deletion",
    "del",
    "diploid",
    "normal",
    "neutral",
    "NA"
  )
  keys <- tolower(values)
  rank <- match(keys, tolower(priority))
  rank[is.na(rank)] <- length(priority) + seq_len(sum(is.na(rank)))
  values[order(rank, values)]
}
