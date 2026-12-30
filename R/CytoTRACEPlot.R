#' @title Plot CytoTRACE 2 Results
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams CellDimPlot
#' @param ... Arguments passed to other functions.
#' @return
#' If `combine = TRUE`, returns a `patchwork` object combining all plots.
#' If `combine = FALSE`, returns a named list of ggplot objects:
#' \itemize{
#'   \item \code{Score}: UMAP plot colored by score computed by CytoTRACE2;
#'   \item \code{Potency}: UMAP plot colored by potency category computed by CytoTRACE2;
#'   \item \code{Relative}: UMAP plot colored by relative score computed by CytoTRACE2;
#'   \item \code{Phenotype}: UMAP plot colored by phenotype (if \code{group.by} is provided);
#'   \item \code{Boxplot}: Boxplot of score computed by CytoTRACE2 corresponding to phenotype (if \code{group.by} is provided).
#' }
#'
#' @export
#' @seealso
#' [RunCytoTRACE], [CellDimPlot], [FeatureDimPlot]
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunCytoTRACE(
#'   pancreas_sub,
#'   species = "Mus_musculus",
#'   backend = "cpp"
#' )
#'
#' CytoTRACEPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
#'
#' plots <- CytoTRACEPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   combine = FALSE
#' )
#' plots$Boxplot
CytoTRACEPlot <- function(
  object,
  reduction = NULL,
  group.by = NULL,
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
  check_removed_arguments(...names())
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat}",
      message_type = "error"
    )
  }

  required_cols <- c(
    "CytoTRACE2_Potency",
    "CytoTRACE2_Score",
    "CytoTRACE2_Relative"
  )
  missing_cols <- required_cols[!required_cols %in% colnames(srt@meta.data)]
  if (length(missing_cols) > 0) {
    log_message(
      "Missing required CytoTRACE2 results: {.val {missing_cols}}, please run {.fn RunCytoTRACE} first",
      message_type = "error"
    )
  }

  if (!is.null(group.by)) {
    if (!group.by %in% colnames(srt@meta.data)) {
      log_message(
        "Column {.val {group.by}} not found in {.cls Seurat}",
        message_type = "error"
      )
    }
  }

  if (is.null(reduction)) {
    reduction <- DefaultReduction(srt)
  }

  colors_list <- c(
    "#D70440",
    "#ED5736",
    "#F9BD10",
    "#FFF799",
    "#519673",
    "#806D9E"
  )
  potency_order <- c(
    "Totipotent",
    "Pluripotent",
    "Multipotent",
    "Oligopotent",
    "Unipotent",
    "Differentiated"
  )
  names(colors_list) <- potency_order

  potency_levels_raw <- unique(
    as.character(srt@meta.data[["CytoTRACE2_Potency"]])
  )
  potency_levels <- intersect(potency_order, potency_levels_raw)
  srt@meta.data[["CytoTRACE2_Potency"]] <- factor(
    srt@meta.data[["CytoTRACE2_Potency"]],
    levels = potency_levels
  )
  potency_colors <- colors_list[potency_levels]

  plist <- list()
  plist[["Score"]] <- FeatureDimPlot(
    srt,
    features = "CytoTRACE2_Score",
    reduction = reduction,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    theme_use = theme_use,
    theme_args = theme_args,
    combine = FALSE,
    ...
  )[[1]] +
    ggplot2::guides(
      color = plot_colorbar(title = "Score")
    )

  plist[["Potency"]] <- CellDimPlot(
    srt,
    group.by = "CytoTRACE2_Potency",
    reduction = reduction,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    palcolor = potency_colors,
    theme_use = theme_use,
    theme_args = theme_args,
    combine = FALSE,
    ...
  )[[1]] +
    ggplot2::guides(
      color = ggplot2::guide_legend(title = "Potency"),
      fill = ggplot2::guide_legend(title = "Potency")
    )

  plist[["Relative"]] <- FeatureDimPlot(
    srt,
    features = "CytoTRACE2_Relative",
    reduction = reduction,
    pt.size = pt.size,
    pt.alpha = pt.alpha,
    theme_use = theme_use,
    theme_args = theme_args,
    combine = FALSE,
    ...
  )[[1]] +
    ggplot2::guides(
      color = plot_colorbar(title = "Relative")
    )

  if (!is.null(group.by)) {
    plist[["Phenotype"]] <- CellDimPlot(
      srt,
      group.by = group.by,
      reduction = reduction,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      palette = palette,
      palcolor = palcolor,
      theme_use = theme_use,
      theme_args = theme_args,
      combine = FALSE,
      ...
    )[[1]]

    plist[["Boxplot"]] <- potency_boxplot(
      srt = srt,
      group.by = group.by,
      pt.alpha = pt.alpha,
      theme_args = theme_args,
      verbose = verbose
    )
  }

  combine_plot_list(
    plist,
    combine = combine,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

potency_boxplot <- function(
  srt,
  group.by,
  score.name = "CytoTRACE2_Score",
  ylab = "Potency score",
  show_potency_axis = TRUE,
  pt.alpha = 1,
  theme_use = "theme_scop",
  theme_args = list(),
  verbose = TRUE
) {
  mtd <- srt@meta.data[, c(group.by, score.name), drop = FALSE]
  colnames(mtd)[1] <- "Phenotype_CT"
  colnames(mtd)[2] <- "Score_CT"

  mtd <- mtd[!is.na(mtd[["Phenotype_CT"]]), , drop = FALSE]
  mtd <- mtd[!is.na(mtd[["Score_CT"]]), , drop = FALSE]

  if (nrow(mtd) == 0) {
    log_message(
      "No valid data for boxplot after removing NA values",
      message_type = "warning",
      verbose = verbose
    )
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void()
    )
  }

  medians <- mtd |>
    dplyr::group_by(.data[["Phenotype_CT"]]) |>
    dplyr::summarise(
      Potency = stats::median(
        .data[["Score_CT"]],
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      dplyr::desc(.data[["Potency"]])
    )

  mtd <- mtd |>
    dplyr::inner_join(medians, by = "Phenotype_CT")
  mtd[["Phenotype_CT"]] <- factor(
    mtd[["Phenotype_CT"]],
    levels = medians[["Phenotype_CT"]]
  )

  labels <- c(
    "Differentiated",
    "Unipotent",
    "Oligopotent",
    "Multipotent",
    "Pluripotent",
    "Totipotent"
  )

  colors <- c(
    "#D70440",
    "#ED5736",
    "#F9BD10",
    "#FFF799",
    "#519673",
    "#806D9E"
  )
  x_labels <- function(x) {
    ifelse(
      nchar(x) > 18,
      paste0(substr(x, 1, 15), "..."),
      x
    )
  }
  boxplot_theme_args <- utils::modifyList(
    list(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      panel.grid.major.y = plot_grid_line(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(5.5, 12, 12, 12)
    ),
    theme_args
  )
  p <- ggplot2::ggplot(
    mtd,
    ggplot2::aes(
      x = .data[["Phenotype_CT"]],
      y = .data[["Score_CT"]]
    )
  ) +
    ggplot2::geom_boxplot(
      ggplot2::aes(fill = .data[["Potency"]]),
      width = 0.65,
      alpha = 0.9,
      colour = "#1F2937",
      linewidth = 0.35,
      outlier.shape = NA
    ) +
    ggplot2::geom_jitter(
      ggplot2::aes(fill = .data[["Potency"]]),
      width = 0.14,
      height = 0,
      alpha = min(pt.alpha, 0.55),
      shape = 21,
      colour = "#1F2937",
      stroke = 0.15,
      size = 0.85
    ) +
    (if (isTRUE(show_potency_axis)) {
      ggplot2::scale_y_continuous(
        breaks = seq(0, 1, by = 0.2),
        limits = c(0, 1),
        sec.axis = ggplot2::sec_axis(
          transform = ~.,
          breaks = seq(0, 1, by = 1 / 12),
          labels = c(
            "",
            "Differentiated",
            "",
            "Unipotent",
            "",
            "Oligopotent",
            "",
            "Multipotent",
            "",
            "Pluripotent",
            "",
            "Totipotent",
            ""
          )
        )
      )
    } else {
      ggplot2::scale_y_continuous()
    }) +
    ggplot2::scale_x_discrete(labels = x_labels) +
    (if (isTRUE(show_potency_axis)) {
      ggplot2::scale_fill_gradientn(
        name = "Potency",
        colors = rev(colors),
        breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1),
        limits = c(0, 1),
        labels = labels,
        guide = plot_colorbar(barheight = grid::unit(46, "mm"))
      )
    } else {
      ggplot2::scale_fill_gradientn(
        name = ylab,
        colors = rev(colors),
        guide = plot_colorbar()
      )
    }) +
    (if (isTRUE(show_potency_axis)) {
      ggplot2::scale_color_gradientn(
        colors = rev(colors),
        breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1),
        limits = c(0, 1),
        labels = labels,
        guide = "none"
      )
    } else {
      ggplot2::scale_color_gradientn(
        name = ylab,
        colors = rev(colors),
        guide = "none"
      )
    }) +
    ggplot2::labs(
      x = "Phenotype",
      y = ylab
    ) +
    apply_plot_theme(theme_use, boxplot_theme_args)

  return(p)
}
