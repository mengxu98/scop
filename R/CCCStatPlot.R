#' @title CCC statistical distribution and summary plots
#'
#' @md
#' @details Canonical selection parameters and legacy aliases may be supplied
#'   together only when their values agree. Conflicting values raise an error.
#' @inheritParams CellDimPlot
#' @inheritParams scop-params
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` object.
#' @param method Communication result type to use.
#' @param combine_methods Behavior when `method = "CCC"`. `"separate"` returns
#' one panel per backend, `"support"` counts supporting backends, `"rank"`
#' combines within-method percentile ranks for visualization, and `"legacy"`
#' retains the deprecated raw-score aggregation.
#' @param resource,sample Optional resource and sample/context filters for
#' unified CCC results. Native CellChat plots use a stored result selected
#' by `condition` and do not support these additional filters.
#' @param plot_type Plot type. One of:
#' - `"bar"` — horizontal bar chart of top pairs or interactions according to
#'   `display_by`.
#' - `"sankey"` — alluvial/sankey flow diagram.
#' - `"box"` / `"violin"` — distribution of interaction scores across sender-receiver pairs.
#' - `"comparison"` — comparison bars at overall or celltype level.
#' - `"lr_contribution"` — ligand-receptor contribution bar plot.
#' - `"gene"` —  pathway-related ligand/receptor gene expression panel.
#' - `"ranknet"` — pathway ranking comparison plot.
#' - `"scatter"` — outgoing vs. incoming signaling strength scatter.
#' - `"role_change"` — signaling change scatter for one cell identity.
#' @param condition Result name or comparison name.
#' @param dataset Dataset index or name.
#' @param comparison Comparison indices or names.
#' @param display_by Whether to summarize by `"aggregation"` or `"interaction"`.
#' @param sender.use Sender cell types to keep.
#' @param receiver.use Receiver cell types to keep.
#' @param ligand.use Ligands to keep.
#' @param receptor.use Receptors to keep.
#' @param interaction.use Interaction names to keep.
#' @param signaling Signaling pathway to focus on.
#' @param pairLR.use Specific ligand-receptor pair(s) to keep.
#' @param slot.name CellChat slot name.
#' @param thresh Significance threshold used when extracting communication results.
#'   CellChat comparison plots use the stored run threshold when this argument is omitted.
#' @param measure Summary measure for CellChat objects.
#' @param pattern Pattern used for pathway role plots.
#' @param compare_by Comparison mode for CellChat summary plots.
#' @param value Value column or summary statistic to use.
#' @param top_n Number of top records to retain.
#' @param x_text_angle Rotation angle for x-axis labels.
#' @param facet_by Faceting variable for interaction-level plots.
#' @param min_receiver_flow For `"sankey"`: minimum total receiver-side flow
#'   retained after top-N ranking. Useful when many small receiver nodes make
#'   the right side unreadable.
#' @param edge_value Aggregation statistic for network edges.
#' @param edge_threshold Minimum edge value to keep.
#' @param link_alpha Alpha used for network edges.
#' @param palette Main palette name.
#' @param palcolor Main custom palette colors.
#' @param cell_palette Cell annotation palette name.
#' @param cell_palcolor Custom cell annotation colors.
#' @param link_palette Link palette name.
#' @param link_palcolor Custom link palette colors.
#' @param title Plot title.
#' @param subtitle Plot subtitle.
#' @param font.size Base font size.
#' @param grid_major Whether to show major panel grid lines for applicable statistical panels.
#' @param grid_major_colour Color of major panel grid lines.
#' @param grid_major_linetype Linetype of major panel grid lines.
#' @param grid_major_linewidth Line width of major panel grid lines.
#' @param verbose Whether to print messages.
#' @param ... Arguments passed to other functions.
#' @param stat_type For `"bar"`: what to summarize per interaction. One of
#'   `"score"` (total aggregated score) or `"count"` (number of significant
#'   interactions).
#'
#' @return A ggplot or recorded base plot object.
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#'
#' pc1 <- Seurat::Embeddings(pancreas_sub, "Standardpca")[, 1]
#' ct <- as.character(pancreas_sub$CellType)
#' ct_medians <- tapply(pc1, ct, median)
#' pancreas_sub$Condition <- ifelse(
#'   pc1 > ct_medians[ct],
#'   "ConditionA",
#'   "ConditionB"
#' )
#'
#' pancreas_sub <- RunCellChat(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   group_column = "Condition",
#'   group_cmp = list(c("ConditionA", "ConditionB")),
#'   species = "Mus_musculus"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "sankey",
#'   display_by = "aggregation",
#'   top_n = 20
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "sankey",
#'   display_by = "interaction",
#'   top_n = 20
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "box",
#'   facet_by = "sender",
#'   top_n = 200
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "violin",
#'   facet_by = "receiver",
#'   top_n = 200
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "bar",
#'   palette = "Paired",
#'   top_n = 100
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "scatter"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "lr_contribution",
#'   signaling = "MK"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA",
#'   plot_type = "gene",
#'   signaling = "MK"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA_vs_ConditionB",
#'   plot_type = "comparison",
#'   measure = "count",
#'   compare_by = "overall"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA_vs_ConditionB",
#'   plot_type = "comparison",
#'   measure = "weight",
#'   compare_by = "celltype",
#'   pattern = "all"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA_vs_ConditionB",
#'   plot_type = "ranknet"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   condition = "ConditionA_vs_ConditionB",
#'   idents.use = "Ductal",
#'   plot_type = "role_change"
#' )
CCCStatPlot <- function(
  object,
  method = NULL,
  condition = NULL,
  dataset = 1,
  comparison = c(1, 2),
  plot_type = c(
    "bar",
    "sankey",
    "box",
    "violin",
    "role_scatter",
    "role_network",
    "role_network_marsilea",
    "pathway_summary",
    "comparison",
    "lr_contribution",
    "gene",
    "ranknet",
    "scatter",
    "role_change"
  ),
  display_by = c("aggregation", "interaction"),
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  signaling = NULL,
  pairLR.use = NULL,
  slot.name = "net",
  thresh = 0.05,
  measure = c("count", "weight"),
  pattern = c("all", "outgoing", "incoming"),
  compare_by = c("overall", "celltype"),
  value = "score",
  stat_type = c("score", "count"),
  top_n = 20,
  x_text_angle = 90,
  min_receiver_flow = 0,
  link_alpha = 0.6,
  facet_by = NULL,
  edge_value = c("sum", "mean", "max", "count"),
  edge_threshold = 0,
  palette = "Chinese",
  palcolor = NULL,
  cell_palette = NULL,
  cell_palcolor = NULL,
  link_palette = NULL,
  link_palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list(),
  grid_major = TRUE,
  grid_major_colour = "grey80",
  grid_major_linetype = 2,
  grid_major_linewidth = 0.3,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  verbose = TRUE,
  combine_methods = c("separate", "support", "rank", "legacy"),
  resource = NULL,
  sample = NULL,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }

  plot_type <- match.arg(plot_type)
  display_by <- match.arg(display_by)
  measure <- match.arg(measure)
  pattern <- match.arg(pattern)
  compare_by <- match.arg(compare_by)
  edge_value <- match.arg(edge_value)
  stat_type <- match.arg(stat_type)

  palette_cfg <- ccc_palettes(
    palette = palette,
    palcolor = palcolor,
    cell_palette = cell_palette,
    cell_palcolor = cell_palcolor,
    link_palette = link_palette,
    link_palcolor = link_palcolor
  )

  method <- detect_method(srt = srt, method = method)
  comparison_palette_cfg <- palette_cfg
  palette_cfg$cell_palcolor <- ccc_cell_palcolor(
    srt,
    method,
    palette_cfg$cell_palette,
    palette_cfg$cell_palcolor
  )
  dots <- list(...)
  return.data <- isTRUE(dots[["return.data"]])
  idents.use <- dots[["idents.use"]] %||% NULL
  idents.use <- ccc_alias_arg(
    dots,
    "idents_use",
    idents.use,
    supplied = "idents.use" %in% names(dots)
  )
  sender.use <- ccc_alias_arg(
    dots,
    "sender_use",
    sender.use,
    supplied = !missing(sender.use)
  )
  receiver.use <- ccc_alias_arg(
    dots,
    "receiver_use",
    receiver.use,
    supplied = !missing(receiver.use)
  )
  ligand.use <- ccc_alias_arg(
    dots,
    "ligand_use",
    ligand.use,
    supplied = !missing(ligand.use)
  )
  receptor.use <- ccc_alias_arg(
    dots,
    "receptor_use",
    receptor.use,
    supplied = !missing(receptor.use)
  )
  interaction.use <- ccc_alias_arg(
    dots,
    "interaction_use",
    interaction.use,
    supplied = !missing(interaction.use)
  )
  pairLR.use <- ccc_alias_arg(
    dots,
    "pair_lr_use",
    pairLR.use,
    supplied = !missing(pairLR.use)
  )
  native_thresh_supplied <- !missing(thresh) ||
    !is.null(dots[["pvalue_threshold"]])
  thresh <- ccc_alias_arg(
    dots,
    "pvalue_threshold",
    thresh,
    supplied = !missing(thresh)
  )
  signaling.exclude <- dots[["signaling.exclude"]] %||% NULL
  aspect.ratio <- dots[["aspect.ratio"]] %||% NULL
  sample_col <- dots[["sample_col"]] %||% NULL
  sample_col <- ccc_alias_arg(
    dots,
    c("context_col", "condition_col", "dataset_col"),
    sample_col,
    supplied = "sample_col" %in% names(dots)
  )

  combine_methods <- match.arg(combine_methods)
  srt <- ccc_prepare_filtered_object(
    srt = srt,
    native_thresh = if (native_thresh_supplied) thresh else NULL,
    method = method,
    resource = resource,
    condition = if (identical(method, "CellChat")) NULL else condition,
    sample = sample,
    native_cellchat = plot_type %in%
      c(
        "gene",
        "ranknet",
        "role_change",
        "role_network",
        "role_network_marsilea",
        "comparison"
      ) ||
      ccc_uses_native_cellchat_table(
        srt,
        method,
        condition,
        dataset,
        slot.name,
        signaling,
        pairLR.use,
        sender.use,
        receiver.use
      )
  )
  if (identical(method, "CCC") && identical(combine_methods, "separate")) {
    share_colors <- plot_type %in%
      c(
        "sankey",
        "scatter",
        "role_scatter",
        "role_network",
        "role_network_marsilea",
        "role_change"
      ) ||
      (plot_type %in% c("box", "violin") && !identical(facet_by, "pair"))
    return(ccc_plot_methods_separately(
      match.call(),
      srt = srt,
      env = parent.frame(),
      palette_cfg = if (share_colors) comparison_palette_cfg,
      condition = condition,
      filter_context = !is.null(resource) || !is.null(sample)
    ))
  }
  srt <- ccc_prepare_combined_object(
    srt = srt,
    method = method,
    combine_methods = combine_methods
  )

  if (identical(plot_type, "role_scatter")) {
    plot_type <- "scatter"
  }
  if (plot_type %in% c("role_network", "role_network_marsilea")) {
    return(CCCHeatmap(
      object = srt,
      method = method,
      condition = condition,
      dataset = dataset,
      comparison = comparison,
      plot_type = "role_heatmap",
      signaling = signaling,
      pattern = pattern,
      top_n = top_n,
      title = title,
      subtitle = subtitle,
      palette = palette,
      palcolor = palcolor,
      cell_palette = cell_palette,
      cell_palcolor = cell_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args,
      verbose = verbose
    ))
  }

  if (plot_type %in% c("ranknet", "role_change")) {
    if (!identical(method, "CellChat")) {
      log_message(
        paste0(
          "{.arg plot_type} = {.val {plot_type}} is currently only supported ",
          "for {.pkg CellChat} results"
        ),
        message_type = "error"
      )
    }
    if (identical(plot_type, "ranknet")) {
      return(ccc_cellchat_ranknet_plot(
        srt = srt,
        condition = condition,
        comparison = comparison,
        signaling = signaling,
        sender.use = sender.use,
        receiver.use = receiver.use,
        thresh = thresh,
        return.data = return.data,
        title = title,
        subtitle = subtitle,
        palette = palette_cfg$cell_palette,
        palcolor = palette_cfg$cell_palcolor,
        legend.position = legend.position,
        legend.direction = legend.direction,
        theme_use = theme_use,
        theme_args = theme_args,
        font.size = font.size
      ))
    }

    if (is.null(idents.use)) {
      log_message(
        "{.arg idents.use} must be provided for {.val plot_type = 'role_change'}",
        message_type = "error"
      )
    }
    return(ccc_cellchat_role_change_plot(
      srt = srt,
      condition = condition,
      comparison = comparison,
      idents.use = idents.use,
      signaling = signaling,
      signaling.exclude = signaling.exclude,
      return.data = return.data,
      title = title,
      subtitle = subtitle,
      palette = palette_cfg$cell_palette,
      palcolor = palette_cfg$cell_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      theme_use = theme_use,
      theme_args = theme_args,
      aspect.ratio = aspect.ratio,
      font.size = font.size
    ))
  }

  if (identical(plot_type, "lr_contribution")) {
    if (is.null(signaling)) {
      df <- ccc_long_table_for_method(
        srt = srt,
        method = method,
        condition = condition,
        dataset = dataset,
        slot.name = slot.name,
        signaling = signaling,
        pairLR.use = pairLR.use,
        sources.use = sender.use,
        targets.use = receiver.use,
        thresh = thresh
      )
      df <- standardize_long_df(df)
      df <- filter_long_df(
        df = df,
        sender.use = sender.use,
        receiver.use = receiver.use,
        ligand.use = ligand.use,
        receptor.use = receptor.use,
        interaction.use = interaction.use,
        signaling = signaling,
        pairLR.use = pairLR.use
      )
      df <- ccc_assign_plot_score(df = df, value = value, thresh = thresh)
      df <- prepare_plot_df(df)
      return(ccc_stat_bar_plot(
        df = df,
        pair_df = pair_plot_df(df),
        stat_type = if (identical(value, "count")) "count" else "score",
        display_by = "interaction",
        value = value,
        top_n = top_n,
        title = title,
        subtitle = subtitle,
        link_palette = palette_cfg$link_palette,
        link_palcolor = palette_cfg$link_palcolor,
        legend.position = legend.position,
        legend.direction = legend.direction,
        font.size = font.size,
        theme_use = theme_use,
        theme_args = theme_args
      ))
    }
    if (!identical(method, "CellChat")) {
      return(ccc_generic_lr_contribution_plot(
        srt = srt,
        method = method,
        signaling = signaling,
        sender.use = sender.use,
        receiver.use = receiver.use,
        ligand.use = ligand.use,
        receptor.use = receptor.use,
        interaction.use = interaction.use,
        pairLR.use = pairLR.use,
        top_n = top_n,
        value = value,
        return.data = return.data,
        title = title,
        subtitle = subtitle,
        link_palette = palette_cfg$link_palette,
        link_palcolor = palette_cfg$link_palcolor,
        legend.position = legend.position,
        legend.direction = legend.direction,
        theme_use = theme_use,
        theme_args = theme_args,
        font.size = font.size,
        combine = combine,
        nrow = nrow,
        ncol = ncol
      ))
    }
    return(ccc_lr_contribution_plot(
      srt = srt,
      condition = condition,
      dataset = dataset,
      signaling = signaling,
      sender.use = sender.use,
      receiver.use = receiver.use,
      thresh = thresh,
      top_n = top_n,
      return.data = return.data,
      title = title,
      subtitle = subtitle,
      link_palette = palette_cfg$link_palette,
      link_palcolor = palette_cfg$link_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      theme_use = theme_use,
      theme_args = theme_args,
      font.size = font.size,
      combine = combine,
      nrow = nrow,
      ncol = ncol
    ))
  }

  if (identical(plot_type, "gene")) {
    return(
      ccc_feature_plot(
        srt = srt,
        method = method,
        condition = condition,
        dataset = dataset,
        signaling = signaling,
        sender.use = sender.use,
        receiver.use = receiver.use,
        ligand.use = ligand.use,
        receptor.use = receptor.use,
        interaction.use = interaction.use,
        pairLR.use = pairLR.use,
        slot.name = slot.name,
        thresh = thresh,
        top_n = top_n,
        return.data = return.data,
        title = title,
        subtitle = subtitle,
        palette = palette_cfg$cell_palette,
        palcolor = palette_cfg$cell_palcolor,
        legend.position = legend.position,
        legend.direction = legend.direction,
        theme_use = theme_use,
        theme_args = theme_args,
        aspect.ratio = aspect.ratio,
        combine = combine,
        nrow = nrow,
        ncol = ncol,
        dots = dots
      )
    )
  }

  if (identical(plot_type, "comparison")) {
    return(ccc_stat_comparison_plot(
      srt = srt,
      method = method,
      condition = condition,
      comparison = comparison,
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      signaling = signaling,
      pairLR.use = pairLR.use,
      thresh = thresh,
      native_thresh_supplied = native_thresh_supplied,
      sample_col = sample_col,
      measure = measure,
      compare_by = compare_by,
      pattern = pattern,
      title = title,
      subtitle = subtitle,
      palette = palette_cfg$cell_palette,
      palcolor = palette_cfg$cell_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args
    ))
  }

  plot_data <- ccc_plot_data(
    srt = srt,
    method = method,
    condition = condition,
    dataset = dataset,
    slot.name = slot.name,
    signaling = signaling,
    pairLR.use = pairLR.use,
    sender.use = sender.use,
    receiver.use = receiver.use,
    ligand.use = ligand.use,
    receptor.use = receptor.use,
    interaction.use = interaction.use,
    value = value,
    thresh = thresh
  )
  df <- plot_data$long_df
  pair_df <- plot_data$pair_df
  interaction_df <- plot_data$interaction_df

  if (identical(plot_type, "pathway_summary")) {
    return(ccc_pathway_summary_plot(
      df = df,
      value = value,
      top_n = top_n,
      title = title,
      subtitle = subtitle,
      palette = palette_cfg$link_palette,
      palcolor = palette_cfg$link_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args,
      grid_major = grid_major,
      grid_major_colour = grid_major_colour,
      grid_major_linetype = grid_major_linetype,
      grid_major_linewidth = grid_major_linewidth
    ))
  }

  if (identical(plot_type, "bar")) {
    return(ccc_stat_bar_plot(
      df = df,
      pair_df = pair_df,
      stat_type = stat_type,
      display_by = display_by,
      value = value,
      top_n = top_n,
      title = title,
      subtitle = subtitle,
      link_palette = palette_cfg$link_palette,
      link_palcolor = palette_cfg$link_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args,
      grid_major = grid_major,
      grid_major_colour = grid_major_colour,
      grid_major_linetype = grid_major_linetype,
      grid_major_linewidth = grid_major_linewidth
    ))
  }

  if (identical(plot_type, "sankey")) {
    return(ccc_sankey_plot(
      pair_df = pair_df,
      interaction_df = interaction_df,
      display_by = display_by,
      top_n = top_n,
      edge_value = edge_value,
      min_receiver_flow = min_receiver_flow,
      cell_palette = palette_cfg$cell_palette,
      cell_palcolor = palette_cfg$cell_palcolor,
      link_palette = palette_cfg$link_palette,
      link_palcolor = palette_cfg$link_palcolor,
      title = title,
      subtitle = subtitle,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args
    ))
  }

  if (plot_type %in% c("box", "violin")) {
    return(ccc_distribution_plot(
      interaction_df = interaction_df,
      plot_type = plot_type,
      top_n = top_n,
      interaction.use = interaction.use,
      pairLR.use = pairLR.use,
      facet_by = facet_by,
      x_text_angle = if (missing(x_text_angle)) 45 else x_text_angle,
      cell_palette = palette_cfg$cell_palette,
      cell_palcolor = palette_cfg$cell_palcolor,
      title = title,
      subtitle = subtitle,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args
    ))
  }

  if (identical(plot_type, "scatter")) {
    return(ccc_scatter_plot(
      srt = srt,
      method = method,
      pair_df = pair_df,
      condition = condition,
      dataset = dataset,
      signaling = signaling,
      title = title,
      subtitle = subtitle,
      cell_palette = palette_cfg$cell_palette,
      cell_palcolor = palette_cfg$cell_palcolor,
      link_palette = palette_cfg$link_palette,
      link_palcolor = palette_cfg$link_palcolor,
      legend.position = legend.position,
      legend.direction = legend.direction,
      font.size = font.size,
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    ))
  }

  log_message(
    "Unsupported {.arg plot_type}: {.val {plot_type}}",
    message_type = "error"
  )
}

ccc_cellchat_subset_df <- function(
  object,
  signaling = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  pairLR.use = NULL,
  thresh = 0.05,
  dataset = NULL,
  slot.name = "net"
) {
  df <- subset_cc_table(
    object = object,
    slot.name = slot.name,
    signaling = signaling,
    pairLR.use = pairLR.use,
    sources.use = resolve_group_index_single(object, sender.use),
    targets.use = resolve_group_index_single(object, receiver.use),
    thresh = thresh,
    dataset = dataset
  )
  df <- standardize_long_df(df)
  if (nrow(df) == 0L) {
    return(df)
  }
  if (!"pathway_name" %in% colnames(df)) {
    df$pathway_name <- if ("signaling" %in% colnames(df)) {
      as.character(df$signaling)
    } else if (!is.null(signaling) && length(signaling) == 1L) {
      as.character(signaling)
    } else {
      NA_character_
    }
  }
  if (!"interaction_label" %in% colnames(df)) {
    df$interaction_label <- if ("interaction_name_2" %in% colnames(df)) {
      as.character(df$interaction_name_2)
    } else if ("interaction_name" %in% colnames(df)) {
      as.character(df$interaction_name)
    } else {
      paste(df$ligand, df$receptor, sep = " - ")
    }
  }
  if (!"prob" %in% colnames(df)) {
    df$prob <- suppressWarnings(as.numeric(df$score))
  }
  df
}

ccc_cellchat_weight_col <- function(df) {
  if ("prob" %in% colnames(df)) {
    return("prob")
  }
  if ("score" %in% colnames(df)) {
    return("score")
  }
  NULL
}

ccc_cellchat_pathway_summary_df <- function(
  object,
  dataset,
  signaling = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  thresh = 0.05
) {
  df <- ccc_cellchat_subset_df(
    object = object,
    signaling = signaling,
    sender.use = sender.use,
    receiver.use = receiver.use,
    thresh = thresh,
    dataset = dataset
  )
  if (nrow(df) == 0L) {
    return(data.frame(
      dataset = character(0),
      pathway = character(0),
      value = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  weight_col <- ccc_cellchat_weight_col(df)
  if (is.null(weight_col)) {
    log_message(
      "No communication weight column was found in CellChat results",
      message_type = "error"
    )
  }
  agg <- stats::aggregate(
    df[[weight_col]],
    by = list(pathway = as.character(df$pathway_name)),
    FUN = function(x) sum(as.numeric(x), na.rm = TRUE)
  )
  colnames(agg)[colnames(agg) == "x"] <- "value"
  agg$dataset <- dataset
  agg[, c("dataset", "pathway", "value"), drop = FALSE]
}

ccc_lr_contribution_plot <- function(
  srt,
  condition = NULL,
  dataset = 1,
  signaling,
  sender.use = NULL,
  receiver.use = NULL,
  thresh = 0.05,
  top_n = 20,
  return.data = FALSE,
  title = NULL,
  subtitle = NULL,
  link_palette = "Dark2",
  link_palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  font.size = 10,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL
) {
  info <- get_dataset_object(srt, condition = condition, dataset = dataset)
  signaling_use <- unique(as.character(signaling))
  contrib_list <- lapply(signaling_use, function(sig) {
    df <- ccc_cellchat_subset_df(
      object = info$object,
      signaling = sig,
      sender.use = sender.use,
      receiver.use = receiver.use,
      thresh = thresh,
      dataset = info$label
    )
    if (nrow(df) == 0L) {
      return(NULL)
    }
    weight_col <- ccc_cellchat_weight_col(df)
    agg <- stats::aggregate(
      df[[weight_col]],
      by = list(interaction = as.character(df$interaction_label)),
      FUN = function(x) sum(as.numeric(x), na.rm = TRUE)
    )
    colnames(agg)[colnames(agg) == "x"] <- "value"
    agg <- agg[is.finite(agg$value) & agg$value > 0, , drop = FALSE]
    if (nrow(agg) == 0L) {
      return(NULL)
    }
    agg <- agg[order(agg$value, decreasing = TRUE), , drop = FALSE]
    if (
      is.numeric(top_n) &&
        length(top_n) == 1L &&
        top_n > 0L &&
        nrow(agg) > top_n
    ) {
      agg <- agg[seq_len(top_n), , drop = FALSE]
    }
    agg$contribution <- agg$value / sum(agg$value, na.rm = TRUE)
    agg$signaling <- sig
    agg$dataset <- info$label
    agg
  })
  contrib_df <- do.call(rbind, Filter(Negate(is.null), contrib_list))
  if (is.null(contrib_df) || nrow(contrib_df) == 0L) {
    log_message(
      "No ligand-receptor contribution data available for the selected signaling pathway/pathways",
      message_type = "error"
    )
  }
  rownames(contrib_df) <- NULL
  if (isTRUE(return.data)) {
    return(contrib_df)
  }

  plot_list <- ccc_lr_contribution_panels(
    contrib_df,
    single_pathway = length(signaling_use) == 1L,
    title = title,
    subtitle = subtitle,
    link_palette = link_palette,
    link_palcolor = link_palcolor,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  )
  out <- plot_cc_list(plot_list, combine = combine, nrow = nrow, ncol = ncol)
  if (inherits(out, "patchwork")) {
    out <- patchwork_cc(
      out,
      title = if (length(signaling_use) > 1L) title %||% info$label else NULL,
      subtitle = if (length(signaling_use) > 1L) subtitle else NULL,
      legend.position = legend.position,
      legend.direction = legend.direction,
      theme_use = theme_use,
      theme_args = theme_args,
      font.size = font.size
    )
  }
  out
}

ccc_lr_contribution_panels <- function(
  contrib_df,
  single_pathway,
  title,
  subtitle,
  link_palette,
  link_palcolor,
  legend.position,
  legend.direction,
  theme_use,
  theme_args,
  font.size
) {
  value_limit <- max(contrib_df$contribution, na.rm = TRUE)
  percent_label <- scales::label_percent(accuracy = 0.1)
  lapply(
    split(contrib_df, contrib_df$signaling),
    function(df_sig) {
      df_sig <- df_sig[
        order(df_sig$contribution, decreasing = TRUE),
        ,
        drop = FALSE
      ]
      df_sig$interaction <- factor(
        df_sig$interaction,
        levels = rev(unique(df_sig$interaction))
      )
      cols <- palette_colors(
        unique(as.character(df_sig$interaction)),
        palette = link_palette,
        palcolor = link_palcolor
      )
      p <- ggplot2::ggplot(
        df_sig,
        ggplot2::aes(x = contribution, y = interaction, fill = interaction)
      ) +
        ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
        ggplot2::geom_text(
          ggplot2::aes(label = percent_label(contribution)),
          hjust = -0.13,
          size = font.size * 0.9,
          size.unit = "pt",
          colour = "grey25"
        ) +
        ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
        ggplot2::scale_x_continuous(
          limits = c(0, value_limit),
          labels = scales::label_percent(accuracy = 1),
          expand = ggplot2::expansion(mult = c(0, 0.32))
        )
      p <- finalize_cc_plot(
        p,
        title = if (single_pathway) {
          title %||% df_sig$signaling[1]
        } else {
          df_sig$signaling[1]
        },
        subtitle = if (single_pathway) subtitle else NULL,
        xlab = "Contribution share",
        legend.position = legend.position,
        legend.direction = legend.direction,
        theme_use = theme_use,
        theme_args = theme_args,
        font.size = font.size
      ) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          panel.grid.major.x = ggplot2::element_line(
            colour = "grey91",
            linewidth = 0.3
          ),
          panel.grid.major.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank()
        )
      row_mm <- max(4, font.size * 25.4 / 72 * 1.30)
      p + ggplot2::theme(aspect.ratio = (nrow(df_sig) + 0.2) * row_mm / 45)
    }
  )
}

ccc_cellchat_stat_comparison <- function(
  srt,
  condition = NULL,
  comparison = c(1, 2),
  min_n = 1L
) {
  cmp <- cc_get_cmp(srt = srt, condition = condition)
  comp_idx <- cc_resolve_dataset_index(cmp, comparison = comparison)
  if (length(comp_idx) < min_n) {
    log_message(
      "At least {min_n} dataset(s) are required for this CellChat comparison plot",
      message_type = "error"
    )
  }
  object_names <- names(cmp$object.list)[comp_idx]
  list(
    cmp = cmp,
    comp_idx = comp_idx,
    object_names = object_names,
    object_list = cmp$object.list[object_names]
  )
}

ccc_cellchat_ranknet_plot <- function(
  srt,
  condition = NULL,
  comparison = c(1, 2),
  signaling = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  thresh = 0.05,
  return.data = FALSE,
  title = NULL,
  subtitle = NULL,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  font.size = 10
) {
  cc_cmp <- ccc_cellchat_stat_comparison(
    srt = srt,
    condition = condition,
    comparison = comparison,
    min_n = 2L
  )
  if (length(cc_cmp$comp_idx) != 2L) {
    log_message(
      "{.val plot_type = 'ranknet'} currently requires exactly two datasets",
      message_type = "error"
    )
  }
  df_list <- lapply(seq_along(cc_cmp$comp_idx), function(i) {
    ccc_cellchat_pathway_summary_df(
      object = cc_cmp$object_list[[i]],
      dataset = cc_cmp$object_names[i],
      signaling = signaling,
      sender.use = sender.use,
      receiver.use = receiver.use,
      thresh = thresh
    )
  })
  pathway_union <- unique(unlist(lapply(df_list, function(x) x$pathway)))
  pathway_union <- pathway_union[!is.na(pathway_union)]
  if (length(pathway_union) == 0L) {
    log_message(
      "No signaling pathways are available for the selected comparison",
      message_type = "error"
    )
  }
  wide <- data.frame(pathway = pathway_union, stringsAsFactors = FALSE)
  for (i in seq_along(df_list)) {
    cur <- df_list[[i]]
    value <- rep(0, length(pathway_union))
    if (nrow(cur) > 0L) {
      idx <- match(cur$pathway, pathway_union)
      value[idx[!is.na(idx)]] <- cur$value[!is.na(idx)]
    }
    wide[[paste0("value_", i)]] <- value
    wide[[paste0("dataset_", i)]] <- cc_cmp$object_names[i]
  }
  wide$diff <- wide$value_2 - wide$value_1
  wide$rank_score <- pmax(wide$value_1, wide$value_2, na.rm = TRUE) +
    abs(wide$diff)
  wide <- wide[order(wide$rank_score, decreasing = TRUE), , drop = FALSE]
  wide$pathway <- factor(wide$pathway, levels = rev(unique(wide$pathway)))

  long_df <- rbind(
    data.frame(
      pathway = wide$pathway,
      dataset = cc_cmp$object_names[1],
      value = wide$value_1,
      stringsAsFactors = FALSE
    ),
    data.frame(
      pathway = wide$pathway,
      dataset = cc_cmp$object_names[2],
      value = wide$value_2,
      stringsAsFactors = FALSE
    )
  )
  if (isTRUE(return.data)) {
    return(data.frame(
      pathway = as.character(wide$pathway),
      dataset_1 = cc_cmp$object_names[1],
      value_1 = wide$value_1,
      dataset_2 = cc_cmp$object_names[2],
      value_2 = wide$value_2,
      diff = wide$diff,
      stringsAsFactors = FALSE
    ))
  }

  cols <- palette_colors(
    cc_cmp$object_names,
    palette = palette,
    palcolor = palcolor
  )
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = wide,
      ggplot2::aes(
        y = pathway,
        yend = pathway,
        x = value_1,
        xend = value_2
      ),
      color = "grey72",
      linewidth = 0.55
    ) +
    ggplot2::geom_point(
      data = long_df,
      ggplot2::aes(x = value, y = pathway, fill = dataset, size = dataset),
      shape = 21,
      colour = "grey25",
      stroke = 0.24
    ) +
    ggplot2::scale_fill_manual(
      name = "Condition",
      values = cols,
      breaks = cc_cmp$object_names,
      drop = FALSE,
      guide = ggplot2::guide_legend(override.aes = list(size = c(3, 2)))
    ) +
    ggplot2::scale_size_manual(
      values = stats::setNames(c(3, 2), cc_cmp$object_names),
      guide = "none"
    ) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.03, .08)))
  p <- finalize_cc_plot(
    p,
    title = title %||% cmp_cc_label(cc_cmp$cmp, cc_cmp$comp_idx),
    subtitle = subtitle,
    xlab = "Information flow",
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  ) +
    ggplot2::theme(
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.location = "panel",
      plot.title.position = "plot",
      legend.justification.right = c(0, 0.5),
      legend.box.spacing = grid::unit(2, "mm"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(
        colour = "grey91",
        linewidth = 0.3
      ),
      panel.grid.major.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
  axis_text <- ggplot2::calc_element(
    "axis.text.y",
    ggplot2::theme_get() + p$theme
  )
  label_size <- axis_text$size %||% font.size
  row_mm <- max(4, label_size * 25.4 / 72 * 1.25)
  p <- p + ggplot2::theme(aspect.ratio = (nrow(wide) + 0.2) * row_mm / 45)
  ccc_reserve_heading_width(thisplot::plot_autosize(p))
}

ccc_cellchat_role_components <- function(object, signaling = NULL) {
  outgoing <- ccc_cellchat_role_matrix(
    object = object,
    signaling = signaling,
    pattern = "outgoing",
    scale_rows = FALSE
  )$raw
  incoming <- ccc_cellchat_role_matrix(
    object = object,
    signaling = signaling,
    pattern = "incoming",
    scale_rows = FALSE
  )$raw
  list(outgoing = outgoing, incoming = incoming)
}

ccc_cellchat_role_change_plot <- function(
  srt,
  condition = NULL,
  comparison = c(1, 2),
  idents.use,
  signaling = NULL,
  signaling.exclude = NULL,
  return.data = FALSE,
  title = NULL,
  subtitle = NULL,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  aspect.ratio = NULL,
  font.size = 10
) {
  cc_cmp <- ccc_cellchat_stat_comparison(
    srt = srt,
    condition = condition,
    comparison = comparison,
    min_n = 2L
  )
  if (length(cc_cmp$comp_idx) != 2L) {
    log_message(
      "{.val plot_type = 'role_change'} currently requires exactly two datasets",
      message_type = "error"
    )
  }
  role_list <- lapply(cc_cmp$object_list, function(object) {
    ccc_cellchat_role_components(object, signaling = signaling)
  })
  safe_role_vector <- function(mat, pathways, celltype) {
    out <- stats::setNames(rep(0, length(pathways)), pathways)
    if (
      is.null(mat) ||
        !is.matrix(mat) ||
        !length(pathways) ||
        !celltype %in% colnames(mat)
    ) {
      return(out)
    }
    keep <- intersect(pathways, rownames(mat))
    if (length(keep) == 0L) {
      return(out)
    }
    vals <- mat[keep, celltype, drop = TRUE]
    vals <- as.numeric(vals)
    names(vals) <- keep
    out[keep] <- vals
    out[is.na(out)] <- 0
    out
  }
  pathway_union <- union(
    rownames(role_list[[1]]$outgoing),
    rownames(role_list[[2]]$outgoing)
  )
  if (!is.null(signaling.exclude)) {
    pathway_union <- setdiff(pathway_union, as.character(signaling.exclude))
  }
  if (length(pathway_union) == 0L) {
    log_message(
      "No signaling pathways remain after filtering for role-change plotting",
      message_type = "error"
    )
  }
  idents_use <- unique(as.character(idents.use))
  role_df <- do.call(
    rbind,
    lapply(idents_use, function(celltype) {
      out1 <- safe_role_vector(role_list[[1]]$outgoing, pathway_union, celltype)
      out2 <- safe_role_vector(role_list[[2]]$outgoing, pathway_union, celltype)
      in1 <- safe_role_vector(role_list[[1]]$incoming, pathway_union, celltype)
      in2 <- safe_role_vector(role_list[[2]]$incoming, pathway_union, celltype)
      data.frame(
        celltype = celltype,
        signaling = pathway_union,
        outgoing_1 = as.numeric(out1),
        outgoing_2 = as.numeric(out2),
        incoming_1 = as.numeric(in1),
        incoming_2 = as.numeric(in2),
        stringsAsFactors = FALSE
      )
    })
  )
  role_df$outgoing_diff <- role_df$outgoing_2 - role_df$outgoing_1
  role_df$incoming_diff <- role_df$incoming_2 - role_df$incoming_1
  role_df$magnitude <- sqrt(role_df$outgoing_diff^2 + role_df$incoming_diff^2)
  role_df$direction <- ifelse(
    role_df$outgoing_diff >= 0 & role_df$incoming_diff >= 0,
    paste0(cc_cmp$object_names[2], " up"),
    ifelse(
      role_df$outgoing_diff <= 0 & role_df$incoming_diff <= 0,
      paste0(cc_cmp$object_names[1], " up"),
      "mixed"
    )
  )
  if (isTRUE(return.data)) {
    return(role_df)
  }
  cell_cols <- palette_colors(
    idents_use,
    palette = palette,
    palcolor = ccc_align_named_palcolor(palcolor, idents_use)
  )
  label_df <- role_df
  if (any(table(role_df$celltype) > 12L)) {
    label_df <- do.call(
      rbind,
      lapply(split(role_df, role_df$celltype), function(df) {
        if (nrow(df) <= 12L) {
          return(df)
        }
        rows <- head(order(df$magnitude, decreasing = TRUE), 8L)
        df[rows, , drop = FALSE]
      })
    )
  }
  delta <- paste(cc_cmp$object_names[2], "-", cc_cmp$object_names[1])
  p <- ggplot2::ggplot(
    role_df,
    ggplot2::aes(
      x = outgoing_diff,
      y = incoming_diff,
      size = magnitude
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey80", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, color = "grey80", linewidth = 0.4) +
    ggplot2::geom_point(
      ggplot2::aes(fill = celltype),
      shape = 21,
      color = "grey20",
      alpha = 0.85,
      stroke = 0.25
    ) +
    ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(label = signaling),
      size = max(2.8, font.size * 0.28),
      min.segment.length = 0,
      box.padding = 0.4,
      segment.colour = "grey50",
      segment.size = 0.3,
      point.padding = 0.15,
      seed = 11,
      max.overlaps = Inf,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = cell_cols,
      name = "Cell type",
      drop = FALSE,
      guide = ggplot2::guide_legend(order = 1, override.aes = list(size = 3))
    ) +
    ggplot2::scale_size_continuous(
      name = "Change magnitude",
      range = c(2, 6),
      breaks = scales::breaks_extended(4),
      guide = ggplot2::guide_legend(
        order = 2,
        override.aes = list(fill = "grey55")
      )
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = .12)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = .12))
  if (length(idents_use) > 1L) {
    p <- p + ggplot2::facet_wrap(~celltype)
  }
  finalize_cc_plot(
    p,
    title = title %||% delta,
    subtitle = subtitle,
    xlab = if (is.null(title)) {
      "Outgoing change"
    } else {
      paste0("Outgoing change (", delta, ")")
    },
    ylab = "Incoming change",
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    aspect.ratio = aspect.ratio,
    font.size = font.size
  ) +
    ggplot2::theme(
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.location = "panel",
      legend.justification.right = c(0, 0.5),
      strip.text = ggplot2::element_text(colour = "black", face = "bold"),
      strip.background = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        colour = "grey91",
        linewidth = 0.25
      ),
      panel.grid.minor = ggplot2::element_blank()
    )
}

ccc_match_seurat_genes <- function(genes, seurat_genes) {
  genes <- unique(stats::na.omit(as.character(genes)))
  if (length(genes) == 0L) {
    return(character(0))
  }
  seurat_genes_upper <- toupper(seurat_genes)
  hit_direct <- genes[toupper(genes) %in% seurat_genes_upper]
  miss <- genes[!(toupper(genes) %in% seurat_genes_upper)]
  miss_trim <- gsub("[-_.].*$", "", miss)
  hit_trim <- miss_trim[toupper(miss_trim) %in% seurat_genes_upper]
  match_idx <- match(toupper(c(hit_direct, hit_trim)), seurat_genes_upper)
  unique(stats::na.omit(seurat_genes[match_idx]))
}

ccc_split_gene_tokens <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    return(character(0))
  }
  unique(unlist(strsplit(x, "_", fixed = TRUE), use.names = FALSE))
}

ccc_rank_token_table <- function(x, weight = NULL) {
  x <- as.character(x)
  keep <- which(!is.na(x) & nzchar(x))
  labels <- x[keep]
  has_byte_labels <- any(Encoding(labels) == "bytes")
  if (!has_byte_labels && !any(grepl("_", labels, fixed = TRUE))) {
    genes <- unname(labels)
    token_counts <- 1L
  } else {
    tokens <- if (has_byte_labels) {
      lapply(labels, ccc_split_gene_tokens)
    } else {
      lapply(strsplit(labels, "_", fixed = TRUE), unique)
    }
    genes <- unlist(tokens, use.names = FALSE)
    token_counts <- lengths(tokens)
  }
  if (!length(genes)) {
    return(data.frame(gene = character(0), weight = numeric(0)))
  }
  weights <- if (is.null(weight)) {
    rep(1, length(genes))
  } else {
    rep(weight[keep], token_counts)
  }
  out <- stats::aggregate(
    weight ~ gene,
    data = data.frame(gene = genes, weight = weights),
    FUN = sum,
    na.rm = TRUE
  )
  out[order(out$weight, decreasing = TRUE), , drop = FALSE]
}

ccc_standardize_generic_ligand_target <- function(df) {
  df <- standardize_df(df)
  if (is.null(df) || nrow(df) == 0L) {
    return(data.frame())
  }
  df <- ccc_ligand_target_columns(df)
  if (!"weight" %in% colnames(df)) {
    df$weight <- 1
  }
  if (!"ligand" %in% colnames(df)) {
    df$ligand <- NA_character_
  }
  if (!"target" %in% colnames(df)) {
    df$target <- NA_character_
  }
  if (!"sender" %in% colnames(df)) {
    df$sender <- NA_character_
  }
  if (!"receiver" %in% colnames(df)) {
    df$receiver <- NA_character_
  }
  df$weight <- suppressWarnings(as.numeric(df$weight))
  df
}

ccc_generic_lr_contribution_plot <- function(
  srt,
  method,
  signaling,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  pairLR.use = NULL,
  top_n = 20,
  value = "score",
  return.data = FALSE,
  title = NULL,
  subtitle = NULL,
  link_palette = "Dark2",
  link_palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  font.size = 10,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL
) {
  long_df <- ccc_long_table_for_method(
    srt = srt,
    method = method
  )
  long_df <- standardize_long_df(long_df)
  available_pathways <- unique(as.character(long_df$pathway_name))
  available_pathways <- available_pathways[
    !is.na(available_pathways) & nzchar(available_pathways)
  ]
  if (length(available_pathways) == 0L) {
    log_message(
      paste0(
        "{.val plot_type = 'lr_contribution'} requires pathway annotations ",
        "(for example {.code pathway_name} / {.code classification}) in the ",
        "stored CCC result table"
      ),
      message_type = "error"
    )
  }

  long_df <- filter_long_df(
    df = long_df,
    sender.use = sender.use,
    receiver.use = receiver.use,
    ligand.use = ligand.use,
    receptor.use = receptor.use,
    interaction.use = interaction.use,
    signaling = signaling,
    pairLR.use = pairLR.use
  )
  if (nrow(long_df) == 0L) {
    log_message(
      "No ligand-receptor contribution data available for the selected signaling pathway/pathways",
      message_type = "error"
    )
  }

  score_col <- value
  if (!score_col %in% colnames(long_df)) {
    score_col <- c("score", "means", "prob")[
      c("score", "means", "prob") %in% colnames(long_df)
    ][1]
  }
  if (is.null(score_col) || is.na(score_col)) {
    log_message(
      "No communication weight column was found in the selected CCC results",
      message_type = "error"
    )
  }

  long_df <- prepare_plot_df(long_df)
  long_df$score_use <- suppressWarnings(as.numeric(long_df[[score_col]]))
  long_df <- long_df[
    is.finite(long_df$score_use) & long_df$score_use > 0,
    ,
    drop = FALSE
  ]
  if (nrow(long_df) == 0L) {
    log_message(
      "No positive pathway-specific interaction scores remain after filtering",
      message_type = "error"
    )
  }

  signaling_use <- unique(as.character(signaling))
  contrib_list <- lapply(signaling_use, function(sig) {
    df_sig <- long_df[long_df$pathway_name %in% sig, , drop = FALSE]
    if (nrow(df_sig) == 0L) {
      return(NULL)
    }
    agg <- stats::aggregate(
      df_sig$score_use,
      by = list(interaction = as.character(df_sig$interaction_label)),
      FUN = function(x) sum(as.numeric(x), na.rm = TRUE)
    )
    colnames(agg)[colnames(agg) == "x"] <- "value"
    agg <- agg[is.finite(agg$value) & agg$value > 0, , drop = FALSE]
    if (nrow(agg) == 0L) {
      return(NULL)
    }
    agg <- agg[order(agg$value, decreasing = TRUE), , drop = FALSE]
    if (
      is.numeric(top_n) &&
        length(top_n) == 1L &&
        top_n > 0L &&
        nrow(agg) > top_n
    ) {
      agg <- agg[seq_len(top_n), , drop = FALSE]
    }
    agg$contribution <- agg$value / sum(agg$value, na.rm = TRUE)
    agg$signaling <- sig
    agg
  })
  contrib_df <- do.call(rbind, Filter(Negate(is.null), contrib_list))
  if (is.null(contrib_df) || nrow(contrib_df) == 0L) {
    log_message(
      "No ligand-receptor contribution data available for the selected signaling pathway/pathways",
      message_type = "error"
    )
  }
  rownames(contrib_df) <- NULL
  if (isTRUE(return.data)) {
    return(contrib_df)
  }

  plot_list <- ccc_lr_contribution_panels(
    contrib_df,
    single_pathway = length(signaling_use) == 1L,
    title = title,
    subtitle = subtitle,
    link_palette = link_palette,
    link_palcolor = link_palcolor,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  )

  plot_cc_list(plot_list, combine = combine, nrow = nrow, ncol = ncol)
}

ccc_generic_feature_genes <- function(
  srt,
  method,
  condition = NULL,
  dataset = 1,
  signaling = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  pairLR.use = NULL,
  slot.name = "net",
  thresh = 0.05,
  top_n = 20
) {
  long_df <- ccc_long_table_for_method(
    srt = srt,
    method = method,
    condition = condition,
    dataset = dataset,
    slot.name = slot.name,
    signaling = signaling,
    pairLR.use = pairLR.use,
    sources.use = sender.use,
    targets.use = receiver.use,
    thresh = thresh
  )
  long_df <- standardize_long_df(long_df)
  long_df <- filter_long_df(
    df = long_df,
    sender.use = sender.use,
    receiver.use = receiver.use,
    ligand.use = ligand.use,
    receptor.use = receptor.use,
    interaction.use = interaction.use,
    signaling = signaling,
    pairLR.use = pairLR.use
  )

  gene_panels <- list()
  if (nrow(long_df) > 0L) {
    ligand_tbl <- ccc_rank_token_table(long_df$ligand)
    receptor_tbl <- ccc_rank_token_table(long_df$receptor)
    if (nrow(ligand_tbl) > 0L) {
      gene_panels[["Ligand"]] <- utils::head(ligand_tbl$gene, top_n)
    }
    if (nrow(receptor_tbl) > 0L) {
      gene_panels[["Receptor"]] <- utils::head(receptor_tbl$gene, top_n)
    }
  }

  target_df <- ccc_standardize_generic_ligand_target(
    srt@tools[[method]]$ligand_target_df %||% data.frame()
  )
  if (nrow(target_df) > 0L) {
    if (!all(is.na(target_df$sender)) && !is.null(sender.use)) {
      target_df <- target_df[target_df$sender %in% sender.use, , drop = FALSE]
    }
    if (!all(is.na(target_df$receiver)) && !is.null(receiver.use)) {
      target_df <- target_df[
        target_df$receiver %in% receiver.use,
        ,
        drop = FALSE
      ]
    }
    if (!is.null(ligand.use)) {
      target_df <- target_df[target_df$ligand %in% ligand.use, , drop = FALSE]
    }
    if (nrow(target_df) > 0L) {
      target_tbl <- ccc_rank_token_table(
        target_df$target,
        weight = target_df$weight %||% NULL
      )
      if (nrow(target_tbl) > 0L) {
        gene_panels[["Target"]] <- utils::head(target_tbl$gene, top_n)
      }
      if (
        identical(method, "MultiNichenetr") && is.null(gene_panels[["Ligand"]])
      ) {
        ligand_target_tbl <- ccc_rank_token_table(
          target_df$ligand,
          weight = target_df$weight
        )
        if (nrow(ligand_target_tbl) > 0L) {
          gene_panels[["Ligand"]] <- utils::head(ligand_target_tbl$gene, top_n)
        }
      }
    }
  }

  if (length(gene_panels) == 0L) {
    return(data.frame(panel = character(0), gene = character(0)))
  }

  gene_df <- do.call(
    rbind,
    lapply(names(gene_panels), function(panel) {
      genes <- ccc_match_seurat_genes(gene_panels[[panel]], rownames(srt))
      if (length(genes) == 0L) {
        return(NULL)
      }
      data.frame(
        panel = panel,
        gene = genes,
        stringsAsFactors = FALSE
      )
    })
  )
  if (is.null(gene_df)) {
    gene_df <- data.frame(panel = character(0), gene = character(0))
  }
  rownames(gene_df) <- NULL
  gene_df
}

ccc_cellchat_signaling_genes <- function(
  object,
  seurat_object,
  signaling,
  sender.use = NULL,
  receiver.use = NULL,
  thresh = 0.05
) {
  df <- ccc_cellchat_subset_df(
    object = object,
    signaling = signaling,
    sender.use = sender.use,
    receiver.use = receiver.use,
    thresh = thresh
  )
  if (nrow(df) == 0L) {
    return(character(0))
  }
  gene_pool <- unique(c(
    ccc_split_gene_tokens(df$ligand),
    ccc_split_gene_tokens(df$receptor),
    ccc_split_gene_tokens(df$interaction_name)
  ))
  ccc_match_seurat_genes(gene_pool, rownames(seurat_object))
}

ccc_feature_plot <- function(
  srt,
  method = "CellChat",
  condition = NULL,
  dataset = 1,
  signaling = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  pairLR.use = NULL,
  slot.name = "net",
  thresh = 0.05,
  top_n = 20,
  return.data = FALSE,
  title = NULL,
  subtitle = NULL,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  aspect.ratio = NULL,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  dots = list()
) {
  if (identical(method, "CellChat")) {
    info <- get_dataset_object(srt, condition = condition, dataset = dataset)
    signaling_use <- unique(as.character(
      signaling %||% info$object@netP$pathways
    ))
    if (
      is.numeric(top_n) &&
        length(top_n) == 1L &&
        top_n > 0L &&
        length(signaling_use) > top_n
    ) {
      signaling_use <- signaling_use[seq_len(top_n)]
    }
    gene_df_list <- lapply(signaling_use, function(sig) {
      genes <- ccc_cellchat_signaling_genes(
        object = info$object,
        seurat_object = srt,
        signaling = sig,
        sender.use = sender.use,
        receiver.use = receiver.use,
        thresh = thresh
      )
      if (length(genes) == 0L) {
        return(NULL)
      }
      data.frame(
        panel = sig,
        gene = genes,
        stringsAsFactors = FALSE
      )
    })
    gene_df <- do.call(rbind, Filter(Negate(is.null), gene_df_list))
    if (is.null(gene_df) || nrow(gene_df) == 0L) {
      log_message(
        "No signaling genes were matched in the Seurat object for the selected CellChat pathway/pathways",
        message_type = "error"
      )
    }
    rownames(gene_df) <- NULL
  } else {
    gene_df <- ccc_generic_feature_genes(
      srt = srt,
      method = method,
      condition = condition,
      dataset = dataset,
      signaling = signaling,
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      pairLR.use = pairLR.use,
      slot.name = slot.name,
      thresh = thresh,
      top_n = top_n
    )
    if (nrow(gene_df) == 0L) {
      log_message(
        "No ligand/receptor/target genes were matched in the Seurat object for the selected CCC filters",
        message_type = "error"
      )
    }
    signaling_use <- unique(gene_df$panel)
  }

  if (isTRUE(return.data)) {
    return(gene_df)
  }

  group.by <- dots[["group.by"]] %||% get_group_by(srt, method = method)
  stack <- dots[["stack"]] %||% TRUE
  if (is.null(group.by) || !group.by %in% colnames(srt@meta.data)) {
    group.by <- ".ccc_gene_group"
    srt[[group.by]] <- as.character(SeuratObject::Idents(srt))
  }
  gene_plot_type <- dots[["gene_plot_type"]] %||% "violin"
  gene_split <- split(gene_df$gene, gene_df$panel)
  plot_list <- lapply(names(gene_split), function(panel_name) {
    genes <- unique(unname(gene_split[[panel_name]]))
    local_dots <- dots
    local_dots[c(
      "return.data",
      "idents.use",
      "signaling.exclude",
      "aspect.ratio",
      "gene_plot_type",
      "group.by",
      "stack"
    )] <- NULL
    p <- do.call(
      FeatureStatPlot,
      c(
        list(
          object = srt,
          stat.by = genes,
          group.by = group.by,
          plot.by = "feature",
          plot_type = gene_plot_type,
          palette = palette,
          palcolor = palcolor,
          stack = isTRUE(stack),
          legend.position = legend.position,
          legend.direction = legend.direction,
          theme_use = theme_use,
          theme_args = theme_args,
          aspect.ratio = aspect.ratio,
          title = if (length(signaling_use) == 1L) {
            title %||% panel_name
          } else {
            panel_name
          },
          subtitle = if (length(signaling_use) == 1L) subtitle else NULL
        ),
        local_dots
      )
    )
    p
  })
  plot_list <- lapply(plot_list, function(p) {
    table <- attr(p, "grobs", exact = TRUE)$full
    thisplot::plot_autosize(
      if (inherits(table, "gtable")) table else p,
      base_size = NULL,
      label_autosize = FALSE
    )
  })
  if (length(plot_list) > 1L && isTRUE(combine)) {
    np <- length(plot_list)
    ncol <- ncol %||%
      if (is.null(nrow)) grDevices::n2mfrow(np)[2L] else ceiling(np / nrow)
    ncol <- min(ncol, np)
    nrow <- nrow %||% ceiling(np / ncol)
    sizes <- lapply(plot_list, attr, which = "size", exact = TRUE)
    cols <- rep(seq_len(ncol), length.out = np)
    rows <- ceiling(seq_len(np) / ncol)
    widths <- tapply(vapply(sizes, `[[`, numeric(1), "width"), cols, max)
    heights <- tapply(vapply(sizes, `[[`, numeric(1), "height"), rows, max)
    p <- patchwork::wrap_plots(
      plot_list,
      ncol = ncol,
      nrow = nrow,
      widths = grid::unit(widths, "mm"),
      heights = grid::unit(heights, "mm")
    )
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    layout <- patchwork::patchworkGrob(p)
    attr(p, "size") <- list(
      width = grid::convertWidth(sum(layout$widths), "mm", valueOnly = TRUE),
      height = grid::convertHeight(sum(layout$heights), "mm", valueOnly = TRUE),
      units = "mm"
    )
    return(p)
  }
  plot_cc_list(plot_list, combine = combine, nrow = nrow, ncol = ncol)
}

ccc_stat_bar_plot <- function(
  df,
  pair_df,
  stat_type = "score",
  display_by = "aggregation",
  value = "sum",
  top_n = 20,
  title = NULL,
  subtitle = NULL,
  link_palette = "Dark2",
  link_palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list(),
  grid_major = TRUE,
  grid_major_colour = "grey80",
  grid_major_linetype = 2,
  grid_major_linewidth = 0.3
) {
  grid_major_element <- if (isTRUE(grid_major)) {
    ggplot2::element_line(
      colour = grid_major_colour,
      linetype = grid_major_linetype,
      linewidth = grid_major_linewidth
    )
  } else {
    ggplot2::element_blank()
  }
  display_by <- match.arg(display_by, c("aggregation", "interaction"))
  value_use <- if (identical(stat_type, "count")) "count" else value
  if (identical(display_by, "aggregation")) {
    if (is.null(pair_df) || nrow(pair_df) == 0L) {
      log_message(
        "No aggregated sender-receiver communication records remain after filtering",
        message_type = "error"
      )
    }
    if (!"pair" %in% colnames(pair_df)) {
      pair_df$pair <- paste(pair_df$sender, pair_df$receiver, sep = " -> ")
    }
    value_col <- value_use
    if (!value_col %in% colnames(pair_df)) {
      value_col <- c("sum", "score", "mean", "max", "count")[
        c("sum", "score", "mean", "max", "count") %in% colnames(pair_df)
      ][1]
    }
    if (is.null(value_col) || is.na(value_col)) {
      log_message(
        "No communication score column was found in aggregated CCC results",
        message_type = "error"
      )
    }
    plot_group <- as.character(pair_df$pair)
    metric <- suppressWarnings(as.numeric(pair_df[[value_col]]))
    value_use <- value_col
  } else {
    if (is.null(df) || nrow(df) == 0L) {
      log_message(
        "No interaction-level communication records remain after filtering",
        message_type = "error"
      )
    }
    if (!"significant" %in% names(df)) {
      df <- ccc_mark_significance(df)
    }
    df <- prepare_plot_df(df)
    plot_group <- as.character(df$interaction_label)
    metric <- if (identical(value_use, "count")) {
      as.numeric(df$significant)
    } else {
      suppressWarnings(as.numeric(df$score))
    }
  }
  plot_group[is.na(plot_group) | !nzchar(plot_group)] <- "Unclassified"
  metric[!is.finite(metric)] <- 0
  summary <- switch(
    value_use,
    mean = tapply(metric, plot_group, mean, na.rm = TRUE),
    max = tapply(metric, plot_group, max, na.rm = TRUE),
    count = tapply(metric, plot_group, sum, na.rm = TRUE),
    tapply(metric, plot_group, sum, na.rm = TRUE)
  )
  summary <- sort(summary, decreasing = TRUE)
  summary <- utils::head(summary, top_n)
  if (length(summary) == 0L) {
    log_message(
      "No communication groups remain after summarizing",
      message_type = "error"
    )
  }
  plot_df <- data.frame(
    group = names(summary),
    value = as.numeric(summary),
    stringsAsFactors = FALSE
  )
  plot_df$group <- factor(plot_df$group, levels = rev(plot_df$group))
  cols <- palette_colors(
    as.character(plot_df$group),
    palette = link_palette,
    palcolor = link_palcolor
  )
  value_label <- if (identical(value_use, "count")) {
    if (
      any(
        df$significance_basis %in%
          c("cellphonedb_detection", "cellphonedb_degs")
      )
    ) {
      "Retained interactions"
    } else {
      "Significant interactions"
    }
  } else if (identical(value_use, "mean")) {
    "Mean communication score"
  } else if (identical(value_use, "max")) {
    "Max communication score"
  } else {
    "Communication score"
  }
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = group, y = value, fill = group)
  ) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = cols, guide = "none")
  p <- finalize_cc_plot(
    p,
    title = title %||%
      paste0(
        "Top communication ",
        if (identical(display_by, "aggregation")) "pairs" else "interactions"
      ),
    subtitle = subtitle,
    ylab = value_label,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  ) +
    ggplot2::theme(
      panel.grid.major.x = grid_major_element,
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
  panel_height <- 35
  if (identical(theme_use, "theme_scop") && !length(theme_args)) {
    p <- p +
      ggplot2::theme(
        axis.ticks.y = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(4, 5, 4, 4)
      )
    row_mm <- max(4, font.size * 25.4 / 72 * 1.3)
    panel_height <- max(panel_height, (nrow(plot_df) + 1) * row_mm)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  layout <- ggplot2::ggplotGrob(p)
  headings <- layout$grobs[layout$layout$name %in% c("title", "subtitle")]
  panel_width <- max(
    45,
    vapply(
      headings,
      function(grob) {
        grid::convertWidth(grid::grobWidth(grob), "mm", valueOnly = TRUE) + 2
      },
      numeric(1)
    )
  )
  sized <- thisplot::plot_autosize(
    p,
    panel_width = panel_width,
    panel_height = panel_height,
    base_size = NULL,
    label_autosize = FALSE
  )
  attr(p, "size") <- attr(sized, "size")
  p
}

ccc_pathway_summary_plot <- function(
  df,
  value = "sum",
  top_n = 20,
  title = NULL,
  subtitle = NULL,
  palette = "Dark2",
  palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list(),
  grid_major = TRUE,
  grid_major_colour = "grey80",
  grid_major_linetype = 2,
  grid_major_linewidth = 0.3
) {
  if (is.null(df) || nrow(df) == 0L) {
    log_message(
      "No communication records remain after filtering",
      message_type = "error"
    )
  }
  if (!"significant" %in% names(df)) {
    df <- ccc_mark_significance(df)
  }
  pathway <- as.character(df$pathway_name)
  pathway[is.na(pathway) | !nzchar(pathway)] <- "Unclassified"
  score <- suppressWarnings(as.numeric(df$score))
  score[!is.finite(score)] <- 0
  metric <- if (identical(value, "count")) {
    as.numeric(df$significant)
  } else {
    score
  }
  total_strength <- switch(
    value,
    mean = tapply(metric, pathway, mean, na.rm = TRUE),
    max = tapply(metric, pathway, max, na.rm = TRUE),
    count = tapply(metric, pathway, sum, na.rm = TRUE),
    tapply(metric, pathway, sum, na.rm = TRUE)
  )
  significant <- tapply(as.numeric(df$significant), pathway, sum, na.rm = TRUE)
  classified <- tapply(!is.na(df$significant), pathway, sum)
  summary <- data.frame(
    pathway = names(total_strength),
    total_strength = as.numeric(total_strength),
    n_significant = as.integer(significant[names(total_strength)]),
    n_classified = as.integer(classified[names(total_strength)]),
    stringsAsFactors = FALSE
  )
  summary$is_significant <- summary$n_significant > 0
  summary <- summary[
    order(summary$is_significant, summary$total_strength, decreasing = TRUE),
    ,
    drop = FALSE
  ]
  summary <- utils::head(summary, top_n)
  if (nrow(summary) == 0L) {
    log_message(
      "No pathway communication records remain after summarizing",
      message_type = "error"
    )
  }
  summary$pathway <- factor(summary$pathway, levels = rev(summary$pathway))
  cols <- palette_colors(
    as.character(summary$pathway),
    palette = palette,
    palcolor = palcolor
  )
  bar_cols <- cols[as.character(summary$pathway)]
  bar_cols[!summary$is_significant] <- "#D9D9D9"
  summary$label <- ifelse(
    summary$n_classified > 0,
    paste0(summary$n_significant, "/", summary$n_classified, " sig"),
    ""
  )
  grid_major_element <- if (isTRUE(grid_major)) {
    ggplot2::element_line(
      colour = grid_major_colour,
      linetype = grid_major_linetype,
      linewidth = grid_major_linewidth
    )
  } else {
    ggplot2::element_blank()
  }
  compact <- identical(theme_use, "theme_scop") && !length(theme_args)
  metric_label <- switch(
    value,
    count = "Significant interactions",
    mean = "Mean pathway communication strength",
    max = "Maximum pathway communication strength",
    "Total pathway communication strength"
  )
  p <- ggplot2::ggplot(
    summary,
    ggplot2::aes(x = total_strength, y = pathway, fill = pathway)
  ) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_text(
      ggplot2::aes(label = label),
      hjust = -0.08,
      size = max(3, font.size * 0.28)
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_fill_manual(values = bar_cols, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.50)))

  p <- finalize_cc_plot(
    p,
    title = title %||% "Pathway communication summary",
    subtitle = subtitle,
    xlab = metric_label,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  ) +
    ggplot2::theme(
      panel.grid.major.x = grid_major_element,
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
  if (compact) {
    p <- p +
      ggplot2::theme(
        axis.ticks.y = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),
        axis.line.x = ggplot2::element_line(colour = "grey65", linewidth = 0.3),
        plot.margin = ggplot2::margin(4, 5, 4, 4)
      )
  }
  if (nrow(summary) > 9L) {
    pitch <- font.size * 25.4 / 72 * 1.6
    sized <- thisplot::plot_autosize(
      p,
      panel_height = (nrow(summary) + 1L) * pitch,
      base_size = NULL,
      label_autosize = FALSE
    )
    attr(p, "size") <- attr(sized, "size")
  }
  p
}

ccc_stat_comparison_plot <- function(
  srt,
  method,
  condition = NULL,
  comparison = c(1, 2),
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  signaling = NULL,
  pairLR.use = NULL,
  thresh = 0.05,
  native_thresh_supplied = FALSE,
  sample_col = NULL,
  measure = "count",
  compare_by = "overall",
  pattern = "all",
  title = NULL,
  subtitle = NULL,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list()
) {
  if (identical(method, "CellChat")) {
    cc_cmp <- ccc_cellchat_stat_comparison(
      srt = srt,
      condition = condition,
      comparison = comparison,
      min_n = 1L
    )
    context_names <- cc_cmp$object_names
    has_filters <- any(
      !vapply(
        list(
          sender.use,
          receiver.use,
          ligand.use,
          receptor.use,
          interaction.use,
          signaling,
          pairLR.use
        ),
        is.null,
        logical(1)
      )
    )
    cutoff <- if (native_thresh_supplied) {
      thresh
    } else {
      get_cc_obj(srt)$parameters$thresh %||% thresh
    }
    if (is.data.frame(pairLR.use)) {
      if (
        "pathway_name" %in%
          names(pairLR.use) &&
          !"interaction_name" %in% names(pairLR.use)
      ) {
        signaling <- if (is.null(signaling)) {
          pairLR.use$pathway_name
        } else {
          intersect(signaling, pairLR.use$pathway_name)
        }
        pairLR.use <- NULL
      } else if ("interaction_name" %in% names(pairLR.use)) {
        pairLR.use <- pairLR.use$interaction_name
      } else {
        log_message(
          "{.arg pairLR.use} needs an interaction_name or pathway_name column",
          message_type = "error"
        )
      }
    }
    df <- do.call(
      rbind,
      lapply(seq_along(cc_cmp$object_list), function(i) {
        obj <- cc_cmp$object_list[[i]]
        if (!has_filters) {
          net <- if (native_thresh_supplied) {
            get_namespace_fun("CellChat", "aggregateNet")(
              obj,
              thresh = cutoff,
              return.object = FALSE
            )
          } else {
            obj@net
          }
          mat <- net[[measure]]
        } else {
          prob <- obj@net$prob
          pvalue <- obj@net$pval
          groups <- dimnames(prob)[1:2]
          if (
            length(dim(prob)) != 3L ||
              !identical(dim(prob), dim(pvalue)) ||
              any(lengths(groups) == 0L)
          ) {
            log_message(
              "Filtered comparisons require stored CellChat interaction probabilities and p-values",
              message_type = "error"
            )
          }
          mat <- matrix(
            0,
            length(groups[[1L]]),
            length(groups[[2L]]),
            dimnames = groups
          )
          if (
            any(
              is.finite(prob) & prob > 0 & is.finite(pvalue) & pvalue < cutoff
            )
          ) {
            records <- standardize_long_df(subset_cc_table(
              obj,
              thresh = cutoff
            ))
            records <- filter_long_df(
              records,
              sender.use = if (is.numeric(sender.use)) {
                groups[[1L]][sender.use]
              } else {
                sender.use
              },
              receiver.use = if (is.numeric(receiver.use)) {
                groups[[2L]][receiver.use]
              } else {
                receiver.use
              },
              ligand.use = ligand.use,
              receptor.use = receptor.use,
              interaction.use = interaction.use,
              signaling = signaling,
              pairLR.use = pairLR.use
            )
            if (nrow(records)) {
              records$sender <- factor(records$sender, levels = groups[[1L]])
              records$receiver <- factor(
                records$receiver,
                levels = groups[[2L]]
              )
              records$amount <- if (identical(measure, "count")) {
                1
              } else {
                records$score
              }
              mat[] <- stats::xtabs(amount ~ sender + receiver, records)
            }
          }
        }
        group <- context_names[i]
        if (identical(compare_by, "overall")) {
          return(data.frame(
            dataset = group,
            group = group,
            value = sum(mat, na.rm = TRUE)
          ))
        }
        celltypes <- rownames(mat)
        value <- switch(
          pattern,
          outgoing = rowSums(mat, na.rm = TRUE),
          incoming = colSums(mat, na.rm = TRUE)[celltypes],
          all = rowSums(mat, na.rm = TRUE) +
            colSums(mat, na.rm = TRUE)[celltypes] -
            diag(mat[, celltypes, drop = FALSE])
        )
        data.frame(
          dataset = group,
          group = group,
          celltype = celltypes,
          value = as.numeric(value)
        )
      })
    )
    ylab <- if (identical(measure, "count")) {
      "Number of inferred interactions"
    } else {
      "Interaction strength"
    }
  } else {
    plot_data <- ccc_plot_data(
      srt = srt,
      method = method,
      signaling = signaling,
      pairLR.use = pairLR.use,
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      value = if (identical(measure, "count")) "count" else "score",
      thresh = thresh
    )
    if (nrow(plot_data$long_df) == 0L) {
      log_message(
        "No CCC records are available for generic comparison plotting",
        message_type = "error"
      )
    }
    cmp_data <- ccc_context_comparison_data(
      long_df = plot_data$long_df,
      comparison = comparison,
      sample_col = sample_col,
      measure = measure,
      compare_by = compare_by,
      pattern = pattern
    )
    df <- cmp_data$data
    context_names <- cmp_data$context_names
    ylab <- cmp_data$ylab
  }

  default_title <- paste(context_names, collapse = " vs ")
  cols <- palette_colors(context_names, palette = palette, palcolor = palcolor)
  df$group <- factor(df$group, levels = context_names)
  if (identical(compare_by, "celltype")) {
    df$celltype <- factor(df$celltype, levels = rev(unique(df$celltype)))
    dodge <- ggplot2::position_dodge(width = 0.8, preserve = "single")
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = celltype, y = value, fill = group)
    ) +
      ggplot2::geom_col(width = 0.75, position = dodge) +
      ggplot2::geom_text(
        ggplot2::aes(label = signif(value, 3)),
        position = dodge,
        hjust = -0.1,
        size = 2.8
      ) +
      ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(mult = c(0.02, 0.18))
      ) +
      ggplot2::scale_fill_manual(values = cols, drop = FALSE)
    p <- finalize_cc_plot(
      p,
      title = title %||% paste0(default_title, ": ", pattern),
      subtitle = subtitle,
      ylab = ylab,
      legend.position = legend.position,
      legend.direction = legend.direction,
      theme_use = theme_use,
      theme_args = theme_args,
      font.size = font.size
    )
    panel_height <- max(
      35,
      nlevels(df$celltype) * (nlevels(df$group) + 1L) * max(3, font.size * 0.31)
    )
    sized <- thisplot::plot_autosize(
      p,
      panel_height = panel_height,
      base_size = NULL,
      label_autosize = FALSE
    )
    attr(p, "size") <- attr(sized, "size")
    return(p)
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = group, y = value, fill = group)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_text(
      ggplot2::aes(label = signif(value, 3)),
      vjust = -0.25,
      size = 3
    ) +
    ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.04, 0.16))
    )
  finalize_cc_plot(
    p,
    title = title %||% default_title,
    subtitle = subtitle,
    ylab = ylab,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  )
}


finalize_cc_plot <- function(
  p,
  title = NULL,
  subtitle = NULL,
  xlab = NULL,
  ylab = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  aspect.ratio = NULL,
  font.size = NULL
) {
  if (!inherits(p, c("gg", "ggplot"))) {
    return(p)
  }
  theme_obj <- apply_plot_theme(
    theme_use = theme_use,
    theme_args = theme_args,
    allow_null = TRUE
  )

  p <- p +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = xlab,
      y = ylab,
      color = legend.title,
      fill = legend.title,
      size = legend.title
    ) +
    ggplot2::theme(
      legend.position = legend.position,
      legend.direction = legend.direction
    )
  if (!is.null(theme_obj)) {
    p <- p + theme_obj
  }
  if (!is.null(aspect.ratio)) {
    p <- p + ggplot2::theme(aspect.ratio = aspect.ratio)
  }
  if (!is.null(font.size)) {
    p <- p +
      ggplot2::theme(
        axis.text = ggplot2::element_text(size = font.size),
        axis.title = ggplot2::element_text(size = font.size + 1),
        plot.title = ggplot2::element_text(size = font.size + 2, face = "bold"),
        plot.subtitle = ggplot2::element_text(size = font.size),
        legend.text = ggplot2::element_text(size = font.size),
        legend.title = ggplot2::element_text(size = font.size + 1)
      )
  }
  p
}

get_group_by <- function(srt, method) {
  method <- detect_method(srt = srt, method = method)
  if (identical(method, "CCC")) {
    return(NULL)
  }
  if (identical(method, "CellChat")) {
    store <- get_cc_obj(srt)
    return(store$parameters$group.by %||% NULL)
  }
  bundle <- get_bundle(srt, method = method)
  bundle$parameters$group.by %||% NULL
}

ccc_context_column <- function(df, sample_col = NULL) {
  sample_col <- ccc_resolve_sample_col(df, sample_col = sample_col)
  if (!is.null(sample_col)) {
    return(list(column = sample_col, type = sample_col))
  }
  if ("method" %in% colnames(df)) {
    methods <- unique(as.character(df$method))
    methods <- methods[!is.na(methods) & nzchar(methods)]
    if (length(methods) > 1L) {
      return(list(column = "method", type = "method"))
    }
  }
  list(column = NULL, type = NULL)
}

ccc_resolve_context_spec <- function(
  df,
  comparison = c(1, 2),
  sample_col = NULL
) {
  context <- ccc_context_column(df, sample_col = sample_col)
  context_col <- context$column
  if (is.null(context_col)) {
    log_message(
      paste0(
        "CCC comparison plotting requires a context column. Add one of ",
        "{.val sample}, {.val context}, {.val condition}, or {.val dataset}; ",
        "pass {.arg sample_col}; or compare a unified CCC table with multiple ",
        "{.arg method} values."
      ),
      message_type = "error"
    )
  }

  context_values <- as.character(df[[context_col]])
  context_values[is.na(context_values)] <- ""
  context_names <- unique(context_values[nzchar(context_values)])
  if (length(context_names) == 0L) {
    log_message(
      "The CCC comparison context column {.val {context_col}} does not contain any non-empty labels",
      message_type = "error"
    )
  }

  if (is.numeric(comparison)) {
    comp_idx <- suppressWarnings(as.integer(comparison))
    if (
      any(is.na(comp_idx)) ||
        any(comp_idx < 1L) ||
        any(comp_idx > length(context_names))
    ) {
      log_message(
        "comparison indices out of range for available contexts: {.val {context_names}}",
        message_type = "error"
      )
    }
    return(list(
      names = context_names[comp_idx],
      column = context_col,
      type = context$type
    ))
  }

  comparison <- as.character(comparison)
  missing <- setdiff(comparison, context_names)
  if (length(missing) > 0L) {
    log_message(
      "comparison names not found: {.val {missing}}. Available contexts: {.val {context_names}}",
      message_type = "error"
    )
  }
  list(
    names = comparison,
    column = context_col,
    type = context$type
  )
}

ccc_pair_matrix <- function(pair_df, value_col = "sum", all_groups = NULL) {
  if (is.null(pair_df) || nrow(pair_df) == 0L) {
    groups <- all_groups %||% character(0)
    return(matrix(
      0,
      nrow = length(groups),
      ncol = length(groups),
      dimnames = list(groups, groups)
    ))
  }

  groups <- unique(c(
    all_groups %||% character(0),
    as.character(pair_df$sender),
    as.character(pair_df$receiver)
  ))
  groups <- groups[!is.na(groups) & nzchar(groups)]
  mat <- matrix(
    0,
    nrow = length(groups),
    ncol = length(groups),
    dimnames = list(groups, groups)
  )
  idx <- cbind(
    match(as.character(pair_df$sender), groups),
    match(as.character(pair_df$receiver), groups)
  )
  values <- suppressWarnings(as.numeric(pair_df[[value_col]]))
  values[!is.finite(values)] <- 0
  mat[idx] <- values
  mat
}

ccc_context_comparison_data <- function(
  long_df,
  comparison = c(1, 2),
  sample_col = NULL,
  measure = c("count", "weight"),
  compare_by = c("overall", "celltype"),
  pattern = c("all", "outgoing", "incoming")
) {
  measure <- match.arg(measure)
  compare_by <- match.arg(compare_by)
  pattern <- match.arg(pattern)
  if (is.null(long_df) || nrow(long_df) == 0L) {
    log_message(
      "No CCC records are available for comparison plotting",
      message_type = "error"
    )
  }

  context <- ccc_resolve_context_spec(
    df = long_df,
    comparison = comparison,
    sample_col = sample_col
  )
  context_names <- context$names
  context_col <- context$column
  ylab <- if (identical(measure, "count")) {
    "Number of inferred interactions"
  } else {
    "Interaction strength"
  }

  if (identical(compare_by, "overall")) {
    plot_df <- do.call(
      rbind,
      lapply(context_names, function(context_name) {
        context_df <- long_df[
          as.character(long_df[[context_col]]) == context_name,
          ,
          drop = FALSE
        ]
        value <- if (identical(measure, "count")) {
          sum(as.numeric(context_df$significant), na.rm = TRUE)
        } else {
          sum(suppressWarnings(as.numeric(context_df$score)), na.rm = TRUE)
        }
        data.frame(
          dataset = context_name,
          group = context_name,
          value = value,
          context_type = context$type,
          stringsAsFactors = FALSE
        )
      })
    )
    rownames(plot_df) <- NULL
    return(list(
      data = plot_df,
      context_names = context_names,
      context_col = context_col,
      context_type = context$type,
      measure = measure,
      compare_by = compare_by,
      pattern = pattern,
      ylab = ylab
    ))
  }

  pair_tables <- lapply(context_names, function(context_name) {
    context_df <- long_df[
      as.character(long_df[[context_col]]) == context_name,
      ,
      drop = FALSE
    ]
    aggregate_ccc_long(context_df, backend = "r")
  })
  all_celltypes <- unique(unlist(
    lapply(pair_tables, function(x) {
      unique(c(as.character(x$sender), as.character(x$receiver)))
    }),
    use.names = FALSE
  ))
  all_celltypes <- all_celltypes[!is.na(all_celltypes) & nzchar(all_celltypes)]

  plot_df <- do.call(
    rbind,
    lapply(seq_along(context_names), function(i) {
      value_col <- if (identical(measure, "count")) "count" else "sum"
      mat <- ccc_pair_matrix(
        pair_df = pair_tables[[i]],
        value_col = value_col,
        all_groups = all_celltypes
      )
      value <- switch(
        pattern,
        outgoing = rowSums(mat, na.rm = TRUE),
        incoming = colSums(mat, na.rm = TRUE),
        all = rowSums(mat, na.rm = TRUE) +
          colSums(mat, na.rm = TRUE) -
          diag(mat)
      )
      data.frame(
        dataset = context_names[i],
        group = context_names[i],
        celltype = all_celltypes,
        value = as.numeric(value),
        context_type = context$type,
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(plot_df) <- NULL
  list(
    data = plot_df,
    context_names = context_names,
    context_col = context_col,
    context_type = context$type,
    measure = measure,
    compare_by = compare_by,
    pattern = pattern,
    ylab = ylab
  )
}

ccc_scatter_df <- function(pair_df) {
  if (is.null(pair_df) || nrow(pair_df) == 0L) {
    return(data.frame())
  }
  value_col <- c("sum", "mean", "max", "count")
  value_col <- value_col[value_col %in% colnames(pair_df)][1]
  value_col <- value_col %||% "score"
  if (!value_col %in% colnames(pair_df)) {
    pair_df[[value_col]] <- 0
  }

  sender_df <- stats::aggregate(
    pair_df[[value_col]],
    by = list(cell = pair_df$sender),
    FUN = sum,
    na.rm = TRUE
  )
  colnames(sender_df)[2] <- "outgoing"

  receiver_df <- stats::aggregate(
    pair_df[[value_col]],
    by = list(cell = pair_df$receiver),
    FUN = sum,
    na.rm = TRUE
  )
  colnames(receiver_df)[2] <- "incoming"

  degree_df <- stats::aggregate(
    rep(1, nrow(pair_df)),
    by = list(cell = pair_df$sender),
    FUN = sum,
    na.rm = TRUE
  )
  colnames(degree_df)[2] <- "outgoing_links"

  degree_in_df <- stats::aggregate(
    rep(1, nrow(pair_df)),
    by = list(cell = pair_df$receiver),
    FUN = sum,
    na.rm = TRUE
  )
  colnames(degree_in_df)[2] <- "incoming_links"

  out <- merge(sender_df, receiver_df, by = "cell", all = TRUE)
  out <- merge(out, degree_df, by = "cell", all = TRUE)
  out <- merge(out, degree_in_df, by = "cell", all = TRUE)
  out[is.na(out)] <- 0
  out$total_strength <- out$outgoing + out$incoming
  out$total_links <- out$outgoing_links + out$incoming_links
  out
}

ccc_scatter_plot <- function(
  srt,
  method,
  pair_df,
  condition = NULL,
  dataset = 1,
  signaling = NULL,
  title = NULL,
  subtitle = NULL,
  cell_palette = "Chinese",
  cell_palcolor = NULL,
  link_palette = "Dark2",
  link_palcolor = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  dots <- list(...)
  dot_alpha <- dots[["dot.alpha"]] %||% 0.6
  dot_size <- dots[["dot.size"]] %||% c(2, 6)
  label_size <- dots[["label.size"]] %||% 3
  do_label <- if (is.null(dots[["do.label"]])) {
    TRUE
  } else {
    isTRUE(dots[["do.label"]])
  }
  show_legend <- if (is.null(dots[["show.legend"]])) {
    TRUE
  } else {
    isTRUE(dots[["show.legend"]])
  }
  show_axes <- if (is.null(dots[["show.axes"]])) {
    TRUE
  } else {
    isTRUE(dots[["show.axes"]])
  }
  xlabel <- dots[["xlabel"]] %||% "Outgoing strength"
  ylabel <- dots[["ylabel"]] %||% "Incoming strength"
  weight_minmax <- dots[["weight.MinMax"]] %||% NULL

  plot_df <- ccc_scatter_df(pair_df)
  if (is.null(plot_df) || nrow(plot_df) == 0L) {
    log_message(
      "No aggregated sender-receiver interactions are available for role scatter plotting",
      message_type = "error"
    )
  }

  cell_levels <- unique(as.character(plot_df$cell))
  cell_cols <- palette_colors(
    cell_levels,
    palette = cell_palette,
    palcolor = ccc_align_named_palcolor(cell_palcolor, cell_levels),
    NA_keep = TRUE
  )
  plot_df$cell <- factor(plot_df$cell, levels = cell_levels)

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = outgoing,
      y = incoming,
      size = total_links,
      fill = cell
    )
  ) +
    ggplot2::geom_point(
      shape = 21,
      color = "grey20",
      stroke = 0.35,
      alpha = dot_alpha
    ) +
    ggplot2::scale_fill_manual(
      values = cell_cols[cell_levels],
      drop = FALSE,
      guide = ggplot2::guide_legend(order = 1, override.aes = list(size = 3))
    ) +
    ggplot2::scale_size_continuous(
      range = dot_size,
      limits = weight_minmax,
      guide = ggplot2::guide_legend(
        order = 2,
        override.aes = list(fill = "grey60")
      )
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::labs(
      x = xlabel,
      y = ylabel,
      fill = "Cell type",
      size = "Link count"
    )
  if (isTRUE(do_label)) {
    p <- p +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = cell),
        show.legend = FALSE,
        box.padding = 0.3,
        point.padding = 0.2,
        segment.size = 0.2,
        segment.alpha = 0.5,
        seed = 1,
        max.overlaps = if (length(cell_levels) <= 12L) {
          Inf
        } else {
          getOption("ggrepel.max.overlaps", 10)
        },
        size = label_size,
        color = "grey15"
      )
  }

  p <- p +
    ggplot2::labs(title = title, subtitle = subtitle) +
    apply_plot_theme(
      theme_use = theme_use,
      theme_args = theme_args,
      allow_null = TRUE
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(size = font.size),
      legend.key.height = grid::unit(0.15, "in"),
      plot.title = ggplot2::element_text(size = font.size, face = "plain"),
      plot.subtitle = ggplot2::element_text(size = font.size),
      legend.position = legend.position,
      legend.direction = legend.direction,
      legend.location = "panel",
      legend.justification.right = c(0, 0.5),
      panel.grid.major = ggplot2::element_line(
        colour = "grey91",
        linewidth = 0.25
      ),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(linewidth = 0.25),
      axis.line.y = ggplot2::element_line(linewidth = 0.25)
    )
  if (!isTRUE(show_legend)) {
    p <- p + ggplot2::theme(legend.position = "none")
  }
  if (!isTRUE(show_axes)) {
    p <- p + ggplot2::theme_void(base_size = font.size)
  }
  p
}

ccc_sankey_plot <- function(
  pair_df,
  interaction_df = NULL,
  display_by = "aggregation",
  top_n = 20,
  edge_value = "sum",
  min_receiver_flow = 0,
  cell_palette = "RdBu",
  cell_palcolor = NULL,
  link_palette = "RdBu",
  link_palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list()
) {
  plot_theme_use <- resolve_plot_theme_use(theme_use)
  min_receiver_flow <- suppressWarnings(as.numeric(min_receiver_flow)[1])
  if (!is.finite(min_receiver_flow) || min_receiver_flow < 0) {
    min_receiver_flow <- 0
  }

  if (identical(display_by, "interaction")) {
    plot_df <- top_interactions(
      interaction_df,
      top_n = top_n,
      value_col = "score"
    )
    if (is.null(plot_df) || nrow(plot_df) == 0L) {
      log_message(
        "No interaction-level CCC records are available for sankey plotting",
        message_type = "error"
      )
    }
    if (min_receiver_flow > 0) {
      receiver_weight <- tapply(
        suppressWarnings(as.numeric(plot_df$score)),
        as.character(plot_df$receiver),
        sum,
        na.rm = TRUE
      )
      keep_receivers <- names(receiver_weight)[
        receiver_weight >= min_receiver_flow
      ]
      plot_df <- plot_df[
        as.character(plot_df$receiver) %in% keep_receivers,
        ,
        drop = FALSE
      ]
      if (nrow(plot_df) == 0L) {
        log_message(
          "No interaction-level communication flows remain after applying {.arg min_receiver_flow}",
          message_type = "error"
        )
      }
    }
    meta_data <- plot_df[,
      c("sender", "interaction_label", "receiver"),
      drop = FALSE
    ]
    colnames(meta_data) <- c("Sender", "Interaction", "Receiver")
    stat_by <- c("Sender", "Interaction", "Receiver")
    ylab_use <- "Interaction count"
  } else {
    plot_df <- top_pairs(pair_df, top_n = top_n, value_col = edge_value)
    if (is.null(plot_df) || nrow(plot_df) == 0L) {
      log_message(
        "No aggregated CCC records are available for sankey plotting",
        message_type = "error"
      )
    }
    receiver_value_col <- edge_value
    if (!receiver_value_col %in% colnames(plot_df)) {
      receiver_value_col <- if ("count" %in% colnames(plot_df)) {
        "count"
      } else {
        "sum"
      }
    }
    if (min_receiver_flow > 0 && receiver_value_col %in% colnames(plot_df)) {
      receiver_weight <- tapply(
        suppressWarnings(as.numeric(plot_df[[receiver_value_col]])),
        as.character(plot_df$receiver),
        sum,
        na.rm = TRUE
      )
      keep_receivers <- names(receiver_weight)[
        receiver_weight >= min_receiver_flow
      ]
      plot_df <- plot_df[
        as.character(plot_df$receiver) %in% keep_receivers,
        ,
        drop = FALSE
      ]
      if (nrow(plot_df) == 0L) {
        log_message(
          "No communication flows remain after applying {.arg min_receiver_flow}",
          message_type = "error"
        )
      }
    }
    if (!"count" %in% colnames(plot_df)) {
      plot_df$count <- 1
    }
    if (!identical(edge_value, "count")) {
      log_message(
        paste0(
          "{.fn thisplot::plot_stat} sankey is count-based. ",
          "For {.fn CCCStatPlot} with {.code plot_type = 'sankey'}, ",
          "{.arg edge_value} is used to rank/filter pairs, but flow width is shown by interaction count."
        ),
        message_type = "warning"
      )
    }
    repeat_n <- pmax(1L, round(as.numeric(plot_df$count)))
    meta_data <- plot_df[
      rep(seq_len(nrow(plot_df)), repeat_n),
      c("sender", "receiver"),
      drop = FALSE
    ]
    rownames(meta_data) <- NULL
    colnames(meta_data) <- c("Sender", "Receiver")
    stat_by <- c("Sender", "Receiver")
    ylab_use <- "Interaction count"
  }

  if (!is.null(names(cell_palcolor))) {
    sankey_levels <- unique(unlist(
      lapply(meta_data[stat_by], ccc_group_levels),
      use.names = FALSE
    ))
    colors <- thisplot::palette_colors(sankey_levels, palette = cell_palette)
    matched <- intersect(sankey_levels, names(cell_palcolor))
    colors[matched] <- cell_palcolor[matched]
    cell_palcolor <- unname(colors)
  }
  p <- thisplot::plot_stat(
    meta.data = meta_data,
    stat.by = stat_by,
    plot_type = "sankey",
    stat_type = "count",
    palette = cell_palette,
    palcolor = cell_palcolor,
    title = title,
    subtitle = subtitle,
    ylab = ylab_use,
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = plot_theme_use,
    theme_args = theme_args,
    combine = TRUE
  )
  gt <- attr(p, "grobs", exact = TRUE)$full
  if (!inherits(gt, "gtable")) {
    return(p)
  }
  panel <- match("panel", gt$layout$name)
  guides <- which(vapply(gt$grobs, inherits, logical(1), "gtable"))
  guides <- setdiff(guides, panel)
  if (is.na(panel)) {
    return(p)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  horizontal <- legend.position %in% c("top", "bottom")
  guide_span <- vapply(
    gt$grobs[guides],
    function(guide) {
      if (horizontal) {
        grid::convertWidth(gtable::gtable_width(guide), "mm", valueOnly = TRUE)
      } else {
        grid::convertHeight(
          gtable::gtable_height(guide),
          "mm",
          valueOnly = TRUE
        )
      }
    },
    numeric(1)
  )
  thisplot::panel_fix(
    gt,
    panel_index = panel,
    width = max(45, if (horizontal) guide_span),
    height = max(35, if (!horizontal) guide_span),
    units = "mm",
    margin = 2
  )
}

ccc_distribution_plot <- function(
  interaction_df,
  plot_type = c("box", "violin"),
  top_n = 20,
  interaction.use = NULL,
  pairLR.use = NULL,
  facet_by = NULL,
  x_text_angle = 90,
  cell_palette = "RdBu",
  cell_palcolor = NULL,
  title = NULL,
  subtitle = NULL,
  legend.position = "right",
  legend.direction = "vertical",
  font.size = 10,
  theme_use = "theme_scop",
  theme_args = list()
) {
  plot_type <- match.arg(plot_type)
  top_n_use <- if (!is.null(interaction.use) || !is.null(pairLR.use)) {
    NULL
  } else {
    top_n
  }
  plot_df <- top_interactions(
    interaction_df,
    top_n = top_n_use,
    value_col = "score"
  )
  if (is.null(plot_df) || nrow(plot_df) == 0L) {
    log_message(
      "No interaction-level CCC records are available for distribution plotting",
      message_type = "error"
    )
  }
  facet_by <- facet_by %||% "sender"
  if (!facet_by %in% c("sender", "receiver", "pair")) {
    facet_by <- "sender"
  }
  group_var <- if (identical(facet_by, "sender")) {
    "receiver"
  } else if (identical(facet_by, "receiver")) {
    "sender"
  } else {
    "pair"
  }
  fill_levels <- unique(as.character(plot_df[[group_var]]))
  fill_cols <- palette_colors(
    fill_levels,
    palette = cell_palette,
    palcolor = ccc_align_named_palcolor(cell_palcolor, fill_levels)
  )

  group_label <- switch(
    group_var,
    sender = "Sender",
    receiver = "Receiver",
    pair = "Sender\u2013receiver pair"
  )
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data[[group_var]], y = score, fill = .data[[group_var]])
  )
  if (identical(plot_type, "violin")) {
    observed <- plot_df[is.finite(plot_df$score), , drop = FALSE]
    paired <- duplicated(observed$pair) |
      duplicated(observed$pair, fromLast = TRUE)
    p <- p +
      ggplot2::geom_violin(
        data = observed[paired, , drop = FALSE],
        scale = "width",
        trim = FALSE,
        alpha = 0.72,
        linewidth = 0.32,
        colour = "grey30",
        key_glyph = ggplot2::draw_key_rect
      ) +
      ggplot2::geom_boxplot(
        data = observed[paired, , drop = FALSE],
        width = 0.15,
        outlier.size = 0.2,
        fill = "white",
        alpha = 0.8,
        linewidth = 0.32,
        colour = "grey25",
        show.legend = FALSE
      ) +
      ggplot2::geom_point(
        data = observed[!paired, , drop = FALSE],
        shape = 21,
        size = 2.2,
        stroke = 0.32,
        colour = "grey30",
        key_glyph = ggplot2::draw_key_rect
      )
  } else {
    p <- p +
      ggplot2::geom_boxplot(
        alpha = 0.8,
        outlier.size = 0.3,
        linewidth = 0.38,
        colour = "grey30",
        key_glyph = ggplot2::draw_key_rect
      )
  }
  if (!identical(facet_by, "pair")) {
    p <- p +
      ggplot2::facet_wrap(
        stats::as.formula(paste("~", facet_by)),
        scales = "free_x"
      )
  }
  p <- p +
    ggplot2::scale_fill_manual(
      name = group_label,
      values = fill_cols[fill_levels],
      drop = FALSE
    )
  p <- finalize_cc_plot(
    p,
    title = title,
    subtitle = subtitle,
    ylab = "Communication score",
    legend.position = legend.position,
    legend.direction = legend.direction,
    theme_use = theme_use,
    theme_args = theme_args,
    font.size = font.size
  )
  p +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = x_text_angle,
        hjust = if (isTRUE(x_text_angle == 0)) 0.5 else 1,
        vjust = if (isTRUE(x_text_angle == 90)) 0.5 else 1
      ),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey90",
        linewidth = 0.3
      ),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", colour = "black"),
      strip.background = ggplot2::element_blank(),
      legend.location = "panel",
      legend.justification.right = c(0, 0.5),
      legend.key.spacing.y = grid::unit(1, "mm")
    )
}
