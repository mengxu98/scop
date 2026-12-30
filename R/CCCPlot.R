#' @title Unified cell-cell communication visualization
#'
#' @md
#' @description
#' Unified upstream plotting hub for cell-cell communication (CCC) analyses in
#' `scop`, mirroring [RunCCC()]. Dispatches automatically across core CCC
#' visualization families ([CCCHeatmap()], [CCCNetworkPlot()], [CCCStatPlot()])
#' and spatial CCC package views ([COMMOTPlot()], [MistyRPlot()],
#' [SpaTalkPlot()], [SpatialCellChatPlot()], [SpatialDMPlot()],
#' [StatialKontextualPlot()]) based on `method` and `plot_type`.
#'
#' @param object A `Seurat` object containing stored CCC results in `object@tools`.
#' @param method Optional CCC method name. When `NULL`, auto-detects the active
#'   result in `object@tools` (preferring unified `"CCC"`, then core methods
#'   `"CellChat"`, `"CellphoneDB"`, `"LIANA"`, `"NicheNet"`, `"MultiNicheNet"`,
#'   `"MDIC3"`, and spatial CCC methods `"SpatialCellChat"`, `"SpatialDM"`,
#'   `"COMMOT"`, `"SpaTalk"`, `"MistyR"`, `"StatialKontextual"`).
#' @param plot_type Plot type to draw. `"auto"` selects the primary view for the
#'   resolved `method` (`"heatmap"` for core CCC methods, `"network"` for
#'   `COMMOT` and `SpaTalk`, `"spatial_network"` for `SpatialCellChat`,
#'   `"global"` for `SpatialDM`, `"improvements"` for `MistyR`).
#'   For core CCC methods, `plot_type` dispatches automatically to:
#'   - [CCCHeatmap()]: `"heatmap"`, `"focused_heatmap"`, `"dot"`, `"tile"`,
#'     `"sample_dot"`, `"bubble"`, `"pathway_bubble"`, `"ligand_target"`,
#'     `"role_heatmap"`, `"diff_heatmap"`.
#'   - [CCCNetworkPlot()]: `"circle"`, `"circle_focused"`, `"chord"`,
#'     `"lr_chord"`, `"gene_chord"`, `"pathway"`, `"individual"`,
#'     `"individual_lr"`, `"individual_outgoing"`, `"individual_incoming"`,
#'     `"arrow"`, `"sigmoid"`, `"bipartite"`, `"embedding_network"`,
#'     `"diff_network"`, `"spatial"`, `"diffusion"`.
#'   - [CCCStatPlot()]: `"bar"`, `"sankey"`, `"box"`, `"violin"`,
#'     `"pathway_summary"`, `"comparison"`, `"lr_contribution"`, `"gene"`,
#'     `"ranknet"`, `"role_change"`.
#' @param display_by Optional summarization level for core CCC views
#'   (`"aggregation"` or `"interaction"`). When `NULL`, interaction-only plot
#'   types (`"dot"`, `"tile"`, `"sample_dot"`) default to `"interaction"`, and
#'   other views use their downstream default.
#' @param condition Optional condition or comparison name for core CCC backends.
#' @param signaling Optional signaling pathway filter.
#' @param top_n Optional maximum number of top pairs, pathways, or features to
#'   display. When `NULL`, uses each downstream backend's default.
#' @param palette Optional color palette name passed to compatible backends.
#'   When `NULL`, each backend uses its own default palette.
#' @param palcolor Optional custom color vector.
#' @param theme_use Theme name or function (default `"theme_scop"`).
#' @param theme_args Named list of arguments passed to `theme_use`.
#' @param verbose Whether to print informative messages.
#' @param ... Additional method-specific arguments forwarded to the selected
#'   downstream plotting function.
#'
#' @return A `ggplot`, `Heatmap`, `patchwork`, recorded plot, or list returned
#'   by the downstream CCC plotting function.
#' @seealso [RunCCC()], [CCCHeatmap()], [CCCNetworkPlot()], [CCCStatPlot()],
#'   [COMMOTPlot()], [MistyRPlot()], [SpaTalkPlot()], [SpatialCellChatPlot()],
#'   [SpatialDMPlot()], [StatialKontextualPlot()]
#' @export
#' @examples
#' \dontrun{
#' srt <- RunCCC(srt, group.by = "CellType", methods = "CellChat")
#' CCCPlot(srt, plot_type = "heatmap")
#' CCCPlot(srt, plot_type = "circle")
#' CCCPlot(srt, plot_type = "pathway_summary")
#' CCCPlot(srt, method = "COMMOT", plot_type = "direction")
#' }
CCCPlot <- function(
  object,
  method = NULL,
  plot_type = "auto",
  display_by = NULL,
  condition = NULL,
  signaling = NULL,
  top_n = NULL,
  palette = NULL,
  palcolor = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  verbose = TRUE,
  ...
) {
  if (!inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    !is.character(plot_type) ||
      length(plot_type) != 1L ||
      is.na(plot_type) ||
      !nzchar(plot_type)
  ) {
    log_message(
      "{.arg plot_type} must be a single non-empty character string",
      message_type = "error"
    )
  }
  if (!is.null(display_by)) {
    display_by <- match.arg(display_by, c("aggregation", "interaction"))
  }
  resolved_method <- ccc_plot_resolve_method(object, method)
  dots <- list(...)
  custom_theme_use <- !missing(theme_use) && !identical(theme_use, "theme_scop")
  custom_theme_args <- !missing(theme_args) && length(theme_args) > 0L

  if (identical(resolved_method, "COMMOT")) {
    pt <- if (identical(plot_type, "auto")) "network" else plot_type
    unsupported <- c(
      if (!is.null(condition)) "condition",
      if (!identical(pt, "network") && !is.null(display_by)) "display_by",
      if (!identical(pt, "network") && !is.null(signaling)) "signaling",
      if (!identical(pt, "network") && !is.null(top_n)) "top_n"
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, pt)
    args <- list(
      object = object,
      plot_type = pt,
      theme_use = theme_use,
      theme_args = theme_args
    )
    if (!is.null(palette) && !"palette" %in% names(dots)) {
      args$palette <- palette
    }
    if (!is.null(palcolor) && !"palcolor" %in% names(dots)) {
      args$palcolor <- palcolor
    }
    if (identical(pt, "network")) {
      if (!is.null(display_by) && !"display_by" %in% names(dots)) {
        args$display_by <- display_by
      }
      if (!is.null(signaling) && !"signaling" %in% names(dots)) {
        args$signaling <- signaling
      }
      if (!is.null(top_n) && !"top_n" %in% names(dots)) {
        args$top_n <- top_n
      }
    }
    return(do.call(COMMOTPlot, c(args, dots)))
  }

  if (identical(resolved_method, "MistyR")) {
    pt <- if (identical(plot_type, "auto")) "improvements" else plot_type
    unsupported <- c(
      if (!is.null(display_by)) "display_by",
      if (!is.null(condition)) "condition",
      if (!is.null(signaling)) "signaling",
      if (!is.null(palette)) "palette",
      if (!is.null(palcolor)) "palcolor",
      if (custom_theme_use) "theme_use",
      if (custom_theme_args) "theme_args"
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, pt)
    args <- list(object = object, type = pt)
    if (!is.null(top_n) && !"top_n" %in% names(dots)) {
      args$top_n <- top_n
    }
    return(do.call(MistyRPlot, c(args, dots)))
  }

  if (identical(resolved_method, "SpaTalk")) {
    pt <- if (identical(plot_type, "auto")) "network" else plot_type
    unsupported <- c(
      if (!is.null(condition)) "condition",
      if (identical(pt, "tf") && !is.null(display_by)) "display_by",
      if (identical(pt, "tf") && !is.null(signaling)) "signaling",
      if (identical(pt, "tf") && !is.null(top_n)) "top_n"
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, pt)
    args <- list(
      object = object,
      plot_type = pt,
      theme_use = theme_use,
      theme_args = theme_args
    )
    if (!is.null(palette) && !"palette" %in% names(dots)) {
      args$palette <- palette
    }
    if (!is.null(palcolor) && !"palcolor" %in% names(dots)) {
      args$palcolor <- palcolor
    }
    if (!identical(pt, "tf")) {
      if (!is.null(display_by) && !"display_by" %in% names(dots)) {
        args$display_by <- display_by
      }
      if (!is.null(signaling) && !"signaling" %in% names(dots)) {
        args$signaling <- signaling
      }
      if (!is.null(top_n) && !"top_n" %in% names(dots)) {
        args$top_n <- top_n
      }
    }
    return(do.call(SpaTalkPlot, c(args, dots)))
  }

  if (identical(resolved_method, "SpatialCellChat")) {
    pt <- if (identical(plot_type, "auto")) "spatial_network" else plot_type
    fn_formals <- names(formals(SpatialCellChatPlot))
    has_dots <- "..." %in% fn_formals
    unsupported <- c(
      if (!is.null(display_by)) "display_by",
      if (!is.null(condition)) "condition",
      if (custom_theme_use && !has_dots && !"theme_use" %in% fn_formals) {
        "theme_use"
      },
      if (custom_theme_args && !has_dots && !"theme_args" %in% fn_formals) {
        "theme_args"
      }
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, pt)
    args <- list(
      object = object,
      plot_type = pt,
      signaling = signaling
    )
    if (!is.null(top_n) && !"top_n" %in% names(dots)) {
      args$top_n <- top_n
    }
    if (!is.null(palette) && !"palette" %in% names(dots)) {
      args$palette <- palette
    }
    if (!is.null(palcolor) && !"palcolor" %in% names(dots)) {
      args$palcolor <- palcolor
    }
    if (!has_dots) {
      if ("theme_use" %in% fn_formals) {
        args$theme_use <- theme_use
      }
      if ("theme_args" %in% fn_formals) {
        args$theme_args <- theme_args
      }
    }
    return(do.call(SpatialCellChatPlot, c(args, dots)))
  }

  if (identical(resolved_method, "SpatialDM")) {
    pt <- if (identical(plot_type, "auto")) "global" else plot_type
    unsupported <- c(
      if (!is.null(display_by)) "display_by",
      if (!is.null(condition)) "condition",
      if (!is.null(top_n)) "top_n"
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, pt)
    args <- list(
      object = object,
      plot_type = pt,
      theme_use = theme_use,
      theme_args = theme_args
    )
    if (!is.null(signaling) && !"signaling" %in% names(dots)) {
      args$signaling <- signaling
    }
    if (!is.null(palette) && !"palette" %in% names(dots)) {
      args$palette <- palette
    }
    if (!is.null(palcolor) && !"palcolor" %in% names(dots)) {
      args$palcolor <- palcolor
    }
    return(do.call(SpatialDMPlot, c(args, dots)))
  }

  if (identical(resolved_method, "StatialKontextual")) {
    if (!identical(plot_type, "auto")) {
      log_message(
        "{.val StatialKontextual} only supports {.arg plot_type = 'auto'}",
        message_type = "error"
      )
    }
    unsupported <- c(
      if (!is.null(display_by)) "display_by",
      if (!is.null(condition)) "condition",
      if (!is.null(signaling)) "signaling",
      if (!is.null(top_n)) "top_n",
      if (!is.null(palette)) "palette",
      if (!is.null(palcolor)) "palcolor",
      if (custom_theme_use) "theme_use",
      if (custom_theme_args) "theme_args"
    )
    ccc_plot_reject_unsupported(resolved_method, unsupported, "auto")
    return(do.call(
      StatialKontextualPlot,
      c(list(object = object), dots)
    ))
  }

  pt <- if (identical(plot_type, "auto")) "heatmap" else plot_type
  heatmap_types <- c(
    "heatmap",
    "focused_heatmap",
    "dot",
    "tile",
    "sample_dot",
    "bubble",
    "pathway_bubble",
    "ligand_target",
    "role_heatmap",
    "diff_heatmap"
  )
  network_types <- c(
    "circle",
    "circle_focused",
    "chord",
    "lr_chord",
    "gene_chord",
    "pathway",
    "individual_lr",
    "individual",
    "individual_outgoing",
    "individual_incoming",
    "arrow",
    "sigmoid",
    "bipartite",
    "embedding_network",
    "diff_network",
    "spatial",
    "diffusion"
  )
  stat_types <- c(
    "bar",
    "sankey",
    "box",
    "violin",
    "pathway_summary",
    "comparison",
    "lr_contribution",
    "gene",
    "ranknet",
    "role_change"
  )

  resolved_display_by <- display_by
  if (
    is.null(resolved_display_by) &&
      pt %in% c("dot", "tile", "sample_dot")
  ) {
    resolved_display_by <- "interaction"
  }

  common_args <- list(
    object = object,
    method = resolved_method,
    condition = condition,
    plot_type = pt,
    signaling = signaling,
    theme_use = theme_use,
    theme_args = theme_args,
    verbose = verbose
  )
  if (!is.null(resolved_display_by)) {
    common_args$display_by <- resolved_display_by
  }
  if (!is.null(top_n)) {
    common_args$top_n <- top_n
  }
  if (!is.null(palette)) {
    common_args$palette <- palette
  }
  if (!is.null(palcolor)) {
    common_args$palcolor <- palcolor
  }
  call_args <- c(common_args[setdiff(names(common_args), names(dots))], dots)

  if (pt %in% heatmap_types) {
    return(do.call(CCCHeatmap, call_args))
  }
  if (pt %in% network_types) {
    return(do.call(CCCNetworkPlot, call_args))
  }
  if (pt %in% stat_types) {
    return(do.call(CCCStatPlot, call_args))
  }

  log_message(
    paste0(
      "Unsupported {.arg plot_type} {.val {pt}} for CCC method {.val {resolved_method}}. ",
      "Supported values are {.val {c('auto', heatmap_types, network_types, stat_types)}}"
    ),
    message_type = "error"
  )
}

ccc_plot_reject_unsupported <- function(method, unsupported, plot_type = NULL) {
  if (length(unsupported) == 0L) {
    return(invisible(NULL))
  }
  ctx <- if (is.null(plot_type)) {
    method
  } else {
    paste0(method, " (plot_type = '", plot_type, "')")
  }
  log_message(
    "Unsupported argument(s) for CCC method {.val {ctx}}: {.val {unsupported}}",
    message_type = "error"
  )
}

ccc_plot_resolve_method <- function(object, method = NULL) {
  canonical <- c(
    ccc = "CCC",
    cellchat = "CellChat",
    cellphonedb = "CellphoneDB",
    liana = "LIANA",
    nichenet = "Nichenetr",
    nichenetr = "Nichenetr",
    multinichenet = "MultiNichenetr",
    multinichenetr = "MultiNichenetr",
    mdic3 = "MDIC3",
    spatialcellchat = "SpatialCellChat",
    spatialdm = "SpatialDM",
    commot = "COMMOT",
    spatalk = "SpaTalk",
    mistyr = "MistyR",
    statialkontextual = "StatialKontextual"
  )
  if (!is.null(method)) {
    if (!is.character(method) || length(method) != 1L || is.na(method)) {
      log_message(
        "{.arg method} must be a single character string",
        message_type = "error"
      )
    }
    key <- tolower(gsub("[^A-Za-z0-9]", "", method))
    if (key %in% names(canonical)) {
      resolved <- unname(canonical[[key]])
      if (
        identical(resolved, "Nichenetr") &&
          !"Nichenetr" %in% names(object@tools) &&
          "NicheNet" %in% names(object@tools)
      ) {
        return("NicheNet")
      }
      if (
        identical(resolved, "MultiNichenetr") &&
          !"MultiNichenetr" %in% names(object@tools) &&
          "MultiNicheNet" %in% names(object@tools)
      ) {
        return("MultiNicheNet")
      }
      return(resolved)
    }
    return(method)
  }
  tools_avail <- names(object@tools)
  priority <- unique(c(
    unname(canonical),
    "NicheNet",
    "MultiNicheNet"
  ))
  hit <- intersect(priority, tools_avail)
  if (length(hit) > 0L) {
    return(hit[[1L]])
  }
  log_message(
    "No CCC results were found in {.code object@tools}. Run {.fn RunCCC} or a spatial CCC method first, or specify {.arg method}",
    message_type = "error"
  )
}
