#' @title Plot deconvolution results
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams CellDimPlot
#' @inheritParams scop-params
#' @param object A `SummarizedExperiment` with deconvolution results in
#' `metadata(object)[["Deconvolution"]]`, or a spatial `Seurat` object with
#' a stored proportion matrix selected by `tool_name`.
#' @param res A deconvolution result data frame. When provided, `object` is
#' ignored.
#' @param plot_type Plot type. One of `"bar"`, `"heatmap"`, or `"box"`.
#' @param sample_order Optional sample order.
#' @param cell_type_order Optional cell-type order.
#' @param palette Palette used for discrete cell-type colors in `"bar"` and
#' `"box"` modes.
#' @param palcolor Optional custom colors for `palette`.
#' @param heatmap_palette Palette used for continuous proportions in
#' `"heatmap"` mode.
#' @param heatmap_palcolor Optional custom colors for `heatmap_palette`.
#' @param sample_annotation Character vector of sample or spot metadata
#' columns used as top annotations in `"heatmap"` mode.
#' @param sample_annotation_palette Palette(s) used for `sample_annotation`.
#' @param sample_annotation_palcolor Optional custom colors for
#' `sample_annotation_palette`. Use a list when multiple annotations are
#' provided.
#' @param sample_split Optional sample or spot metadata column used to split heatmap
#' columns for grouped comparison.
#' @param cluster_rows,cluster_columns Whether to cluster rows or columns in
#' `"heatmap"` mode.
#' @param show_row_names,show_column_names Whether to show row or column names in
#' `"heatmap"` mode.
#' @param grid_major Whether to show major grid lines for `"bar"` and `"box"`
#' plots.
#' @param tool_name Name of exactly one stored method in `object@tools` for
#' spatial `Seurat` input. For example, `"SPOTlight"` or `"RCTD"`.
#' @param ... Arguments passed to other functions.
#' @return A `ggplot` object.
#' For `plot_type = "heatmap"`, returns a `ComplexHeatmap::Heatmap` object.
#'
#' @details
#' Bar plots use [ImmuneAbundancePlot] with stacked stored proportions.
#' Box plots use the shared expression-statistics renderer. Neither view
#' estimates cell-type proportions again. The constructed result table below
#' demonstrates plotting previously computed proportions.
#' For a spatial object, missing proportions remain missing and are white in heatmaps.
#' Bars omit spots with incomplete proportions; boxes use available values.
#' Spatial coordinates are only needed for [SpatialDeconvolutionPlot()].
#'
#' @seealso [RunDeconvolution], [SpatialDeconvolutionPlot], [ImmuneAbundancePlot], [FeatureStatPlot]
#'
#' @export
#'
#' @examples
#' proportions <- data.frame(
#'   sample = rep(paste0("Sample", 1:4), each = 2),
#'   cell_type = rep(c("Alpha", "Beta"), 4),
#'   proportion = c(0.7, 0.3, 0.6, 0.4, 0.4, 0.6, 0.3, 0.7),
#'   method = "CIBERSORT"
#' )
#' DeconvolutionPlot(res = proportions, plot_type = "bar")
#' DeconvolutionPlot(res = proportions, plot_type = "box")
#'
#' data(islet_bulk)
#' data(panc8_sub)
#' profile <- Seurat::AverageExpression(
#'   panc8_sub, assays = "RNA", group.by = "celltype", layer = "counts", verbose = FALSE
#' )$RNA
#' markers <- unique(as.vector(apply(profile, 2, function(x) names(sort(x, decreasing = TRUE))[1:20])))
#' islet_bulk <- RunDeconvolution(islet_bulk, method = "CIBERSORT",
#'   sig_matrix = as.matrix(profile[markers, ]), backend = "cpp", perm = 0)
#' DeconvolutionPlot(islet_bulk, plot_type = "bar")
#'
#' DeconvolutionPlot(islet_bulk, plot_type = "box")
#'
#' ht <- DeconvolutionPlot(
#'   islet_bulk,
#'   plot_type = "heatmap",
#'   sample_annotation = "condition",
#'   sample_split = "condition"
#' )
#' ComplexHeatmap::draw(ht)
#'
#' \dontrun{
#' DeconvolutionPlot(spatial_fit, tool_name = "SPOTlight", plot_type = "heatmap")
#' }
DeconvolutionPlot <- function(
  object = NULL,
  res = NULL,
  plot_type = c("bar", "heatmap", "box"),
  sample_order = NULL,
  cell_type_order = NULL,
  palette = "Chinese",
  palcolor = NULL,
  heatmap_palette = "Reds",
  heatmap_palcolor = NULL,
  sample_annotation = NULL,
  sample_annotation_palette = "Chinese",
  sample_annotation_palcolor = NULL,
  sample_split = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = FALSE,
  theme_use = "theme_scop",
  theme_args = list(),
  legend.position = "right",
  legend.direction = "vertical",
  grid_major = FALSE,
  verbose = TRUE,
  tool_name = NULL,
  ...
) {
  plot_type <- match.arg(plot_type)
  spatial <- is.null(res) && inherits(object, "Seurat")
  mat <- NULL
  df <- NULL
  if (spatial) {
    mat <- spatial_deconvolution_matrix(object, tool_name)
    samples <- levels(bulk_match_levels(rownames(mat), sample_order))
    types <- levels(bulk_match_levels(colnames(mat), cell_type_order))
    if (!length(samples) || !length(types)) {
      log_message(
        "No deconvolution result is available for plotting.",
        message_type = "error"
      )
    }
    if (identical(plot_type, "bar")) {
      incomplete <- rownames(mat)[rowSums(is.na(mat)) > 0L]
      omitted <- sum(samples %in% incomplete)
      samples <- setdiff(samples, incomplete)
      if (!length(samples)) {
        log_message(
          "No spots have complete proportions for a stacked bar plot.",
          message_type = "error"
        )
      }
      if (omitted > 0L) {
        log_message(
          "Omitted {.val {omitted}} spot{?s} with incomplete proportions.",
          message_type = "warning"
        )
      }
    }
    mat <- mat[samples, types, drop = FALSE]
    if (identical(plot_type, "box")) {
      df <- as.data.frame(as.table(mat), responseName = "proportion")
      names(df)[1:2] <- c("sample", "cell_type")
      df <- df[!is.na(df$proportion), , drop = FALSE]
      if (!nrow(df)) {
        log_message(
          "No observed proportions are available for plotting.",
          message_type = "error"
        )
      }
    }
  } else {
    df <- resolve_deconvolution_result(object = object, res = res)
    if (nrow(df) == 0) {
      log_message(
        "No deconvolution result is available for plotting.",
        message_type = "error"
      )
    }
    df$sample <- bulk_match_levels(df$sample, sample_order)
    df$cell_type <- bulk_match_levels(df$cell_type, cell_type_order)
  }
  if (identical(plot_type, "bar")) {
    proportions <- mat
    if (is.null(proportions)) {
      proportions <- deconv_mat(df)
      proportions <- proportions[
        levels(df$sample),
        levels(df$cell_type),
        drop = FALSE
      ]
    }
    return(
      ImmuneAbundancePlot(
        immune.data = proportions,
        plot_type = "bar",
        bar_position = "stack",
        show_sample_names = TRUE,
        palette = palette,
        palcolor = palcolor,
        theme_use = theme_use,
        theme_args = theme_args,
        legend.position = legend.position,
        legend.direction = legend.direction,
        grid_major = grid_major
      ) +
        ggplot2::labs(y = "Proportion", fill = "Cell type")
    )
  }

  if (identical(plot_type, "heatmap")) {
    return(
      deconvolution_heatmap(
        object = if (!spatial && inherits(object, "Seurat")) NULL else object,
        df = df,
        mat = if (spatial) t(mat),
        sample_annotation = sample_annotation,
        sample_annotation_palette = sample_annotation_palette,
        sample_annotation_palcolor = sample_annotation_palcolor,
        sample_split = sample_split,
        heatmap_palette = heatmap_palette,
        heatmap_palcolor = heatmap_palcolor,
        cluster_rows = cluster_rows,
        cluster_columns = cluster_columns,
        show_row_names = show_row_names,
        show_column_names = show_column_names
      )
    )
  }

  df$cells <- rownames(df)
  rownames(df) <- make.unique(paste(df$sample, df$cell_type, sep = "::"))
  ExpressionStatPlot(
    meta.data = df,
    stat.by = "proportion",
    group.by = "cell_type",
    plot_type = "box",
    palette = palette,
    palcolor = palcolor,
    add_point = TRUE,
    pt.size = 1.3,
    pt.alpha = 0.75,
    jitter.width = 0.14,
    jitter.height = 0,
    box_width = 0.68,
    xlab = "",
    ylab = "Proportion",
    legend.position = "none",
    theme_use = theme_use,
    theme_args = theme_args,
    grid_major = grid_major
  )[[1L]] +
    ggplot2::facet_null()
}

bulk_match_levels <- function(x, levels_use = NULL) {
  x <- as.character(x)
  if (is.null(levels_use)) {
    return(factor(x, levels = unique(x)))
  }
  levels_use <- unique(as.character(levels_use))
  factor(x, levels = levels_use[levels_use %in% x])
}

deconvolution_heatmap <- function(
  object,
  df,
  mat = NULL,
  sample_annotation = NULL,
  sample_annotation_palette = "Chinese",
  sample_annotation_palcolor = NULL,
  sample_split = NULL,
  heatmap_palette = "Reds",
  heatmap_palcolor = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE
) {
  check_r("ComplexHeatmap", verbose = FALSE)

  if (is.null(mat)) {
    mat <- as.matrix(stats::xtabs(proportion ~ cell_type + sample, data = df))
    mat <- mat[
      levels(df$cell_type)[levels(df$cell_type) %in% rownames(mat)],
      levels(df$sample)[levels(df$sample) %in% colnames(mat)],
      drop = FALSE
    ]
  }
  fill_limits <- if (all(is.na(mat))) c(0, 1) else range(mat, na.rm = TRUE)
  if (!all(is.finite(fill_limits))) {
    fill_limits <- c(0, 1)
  }
  if (diff(fill_limits) <= 0) {
    fill_limits <- c(fill_limits[1], fill_limits[1] + 1e-8)
  }
  col_fun <- circlize::colorRamp2(
    breaks = seq(fill_limits[1], fill_limits[2], length.out = 100),
    colors = palette_colors(
      palette = heatmap_palette,
      palcolor = heatmap_palcolor,
      type = "continuous"
    )
  )

  column_meta <- resolve_deconvolution_column_metadata(
    object = object,
    sample_names = colnames(mat),
    sample_annotation = sample_annotation,
    sample_annotation_palette = sample_annotation_palette,
    sample_annotation_palcolor = sample_annotation_palcolor,
    sample_split = sample_split
  )

  body <- if (max(dim(mat)) <= 48L) {
    ccc_heatmap_body_size(
      nrow(mat),
      ncol(mat),
      units = "mm",
      default_cell_size = 4.8
    )
  }
  args <- list(
    matrix = mat,
    col = col_fun,
    na_col = "white",
    width = body$width,
    height = body$height,
    name = "Proportion",
    top_annotation = column_meta$top_annotation,
    column_split = column_meta$column_split,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 9),
    column_names_side = "bottom",
    column_names_gp = grid::gpar(fontsize = 9),
    column_names_rot = 90,
    rect_gp = grid::gpar(col = "white", lwd = 0.8),
    border = TRUE,
    border_gp = heatmap_border_gp(TRUE, "grey55", 0.85),
    heatmap_legend_param = heatmap_colorbar_params(title = "Proportion")
  )
  do.call(get_namespace_fun("ComplexHeatmap", "Heatmap"), args)
}

resolve_deconvolution_column_metadata <- function(
  object,
  sample_names,
  sample_annotation = NULL,
  sample_annotation_palette = "Chinese",
  sample_annotation_palcolor = NULL,
  sample_split = NULL
) {
  if (!inherits(object, c("SummarizedExperiment", "Seurat"))) {
    if (!is.null(sample_annotation) || !is.null(sample_split)) {
      log_message(
        "{.arg sample_annotation} and {.arg sample_split} require {.arg object} to be a {.cls SummarizedExperiment}.",
        message_type = "warning"
      )
    }
    return(list(top_annotation = NULL, column_split = NULL))
  }

  meta <- if (inherits(object, "Seurat")) {
    object[[]]
  } else {
    as.data.frame(SummarizedExperiment::colData(object))
  }
  idx <- match(sample_names, rownames(meta))
  if (inherits(object, "SummarizedExperiment")) {
    meta$sample <- rownames(meta)
  }
  if (any(is.na(idx))) {
    log_message(
      "Some deconvolution samples were not found in the object metadata.",
      message_type = "warning"
    )
  }
  meta <- meta[idx, , drop = FALSE]
  rownames(meta) <- sample_names

  top_annotation <- NULL
  if (!is.null(sample_annotation)) {
    sample_annotation <- intersect(sample_annotation, colnames(meta))
    if (length(sample_annotation) == 0) {
      log_message(
        "No requested {.arg sample_annotation} columns were found in the object metadata.",
        message_type = "warning"
      )
    } else {
      palette_use <- rep_len(
        sample_annotation_palette,
        length(sample_annotation)
      )
      if (is.null(sample_annotation_palcolor)) {
        palcolor_use <- rep(list(NULL), length(sample_annotation))
      } else if (is.list(sample_annotation_palcolor)) {
        palcolor_use <- rep_len(
          sample_annotation_palcolor,
          length(sample_annotation)
        )
      } else {
        palcolor_use <- rep(
          list(sample_annotation_palcolor),
          length(sample_annotation)
        )
      }

      anno_df <- meta[, sample_annotation, drop = FALSE]
      col_list <- list()
      anno_legend_param <- list()
      for (i in seq_along(sample_annotation)) {
        nm <- sample_annotation[i]
        values <- anno_df[[nm]]
        palette_i <- palette_use[i]
        palcolor_i <- palcolor_use[[i]]
        if (is.logical(values)) {
          values <- factor(values, levels = c(TRUE, FALSE))
          anno_df[[nm]] <- values
        } else if (!is.numeric(values)) {
          values <- factor(values, levels = unique(values))
          anno_df[[nm]] <- values
        }

        if (is.numeric(values)) {
          range_i <- range(values, na.rm = TRUE)
          if (!all(is.finite(range_i))) {
            next
          }
          if (diff(range_i) <= 0) {
            range_i <- c(range_i[1], range_i[1] + 1e-8)
          }
          num_palette <- if (
            is.null(palcolor_i) && identical(palette_i, "Chinese")
          ) {
            "Blues"
          } else {
            palette_i
          }
          col_list[[nm]] <- circlize::colorRamp2(
            breaks = seq(range_i[1], range_i[2], length.out = 100),
            colors = palette_colors(
              palette = num_palette,
              palcolor = palcolor_i,
              type = "continuous"
            )
          )
          anno_legend_param[[nm]] <- heatmap_colorbar_params(title = nm)
        } else {
          col_list[[nm]] <- stats::setNames(
            palette_colors(
              levels(anno_df[[nm]]),
              palette = palette_i,
              palcolor = palcolor_i
            ),
            levels(anno_df[[nm]])
          )
          anno_legend_param[[nm]] <- list(
            title = nm,
            title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
            labels_gp = grid::gpar(fontsize = 8),
            border = "grey55",
            grid_height = grid::unit(3.8, "mm"),
            grid_width = grid::unit(3.8, "mm")
          )
        }
      }

      top_annotation <- get_namespace_fun(
        "ComplexHeatmap",
        "HeatmapAnnotation"
      )(
        df = anno_df,
        col = col_list,
        which = "column",
        border = FALSE,
        gp = grid::gpar(col = "grey55", lwd = 0.45),
        show_annotation_name = TRUE,
        annotation_name_side = "left",
        annotation_name_gp = grid::gpar(fontsize = 9),
        simple_anno_size = grid::unit(4, "mm"),
        annotation_legend_param = anno_legend_param
      )
    }
  }

  column_split <- NULL
  if (!is.null(sample_split)) {
    if (!sample_split %in% colnames(meta)) {
      log_message(
        "{.arg sample_split} was not found in the object metadata.",
        message_type = "warning"
      )
    } else {
      split_values <- meta[[sample_split]]
      if (!is.factor(split_values)) {
        split_values <- factor(split_values, levels = unique(split_values))
      }
      column_split <- split_values
    }
  }

  list(
    top_annotation = top_annotation,
    column_split = column_split
  )
}
