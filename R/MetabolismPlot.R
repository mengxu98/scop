#' @title Plots for metabolism pathway scoring
#'
#' @md
#' @inheritParams GSVAPlot
#' @param object A Seurat object containing the results of RunMetabolism.
#' @param group.by Grouping variable used in RunMetabolism.
#' @param assay_name Assay or tools slot containing metabolism results.
#' @param method Metabolism backend to visualize: `"auto"` (auto-detects `AUCell`,
#'   `GSVA`, `ssGSEA`, `VISION`, `MeanExpression`, or `scFEA`), `"AUCell"`, `"GSVA"`, `"ssGSEA"`,
#'   `"VISION"`, `"MeanExpression"`, or `"scFEA"`.
#' @param plot_type Optional plot type. For `"scFEA"`, one of `"heatmap"`
#'   (default), `"volcano"`, or `"balance"` (dispatching to [scFEAHeatmap()],
#'   [scFEAVolcanoPlot()], or [scFEABalanceBarPlot()]). For pathway-scoring
#'   methods, forwarded to [GSVAPlot()].
#' @param ... Arguments passed to other functions.
#' @seealso
#' [RunMetabolism], [EnrichmentPlot]
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunMetabolism(
#'   pancreas_sub,
#'   db = c("KEGG", "REACTOME"),
#'   group.by = "CellType",
#'   species = "Mus_musculus",
#'   Ensembl_version = 115,
#'   method = "AUCell",
#'   use_preparedb = FALSE
#' )
#'
#' ht1 <- MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   plot_type = "heatmap",
#'   topTerm = 10,
#'   show_row_names = TRUE,
#'   width = 1,
#'   height = 2
#' )
#' ht1$plot
#'
#' ht2 <- MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   plot_type = "heatmap",
#'   n_split = 3,
#'   topTerm = 100,
#'   use_raster = TRUE,
#'   width = 1,
#'   height = 2
#' )
#' ht2$plot
#'
#' MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   db = "GO_BP",
#'   plot_type = "comparison",
#'   topTerm = 5
#' )
#'
#' MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   db = "GO_BP",
#'   group_use = "Ductal",
#'   plot_type = "bar",
#'   topTerm = 5
#' )
#'
#' MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   group_use = "Ductal",
#'   db = "GO_BP",
#'   plot_type = "network",
#'   topTerm = 3
#' )
#'
#' MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   group_use = "Ductal",
#'   db = "GO_BP",
#'   plot_type = "enrichmap"
#' )
#'
#' MetabolismPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   group_use = "Ductal",
#'   plot_type = "wordcloud",
#'   word_type = "feature"
#' )
#'
#' pancreas_sub <- RunMetabolism(
#'   pancreas_sub,
#'   assay_name = "METABOLISM",
#'   db = c("KEGG", "REACTOME"),
#'   species = "Mus_musculus",
#'   Ensembl_version = 115,
#'   use_preparedb = FALSE
#' )
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   assay = "METABOLISM",
#'   features = rownames(pancreas_sub[["METABOLISM"]])[1:2],
#'   reduction = "umap"
#' )
#'
#' FeatureStatPlot(
#'   pancreas_sub,
#'   stat.by = rownames(pancreas_sub[["METABOLISM"]])[1:2],
#'   group.by = "CellType",
#'   assay = "METABOLISM"
#' )
#'
#' ht <- GroupHeatmap(
#'   pancreas_sub,
#'   exp_legend_title = "Z-score",
#'   features = rownames(pancreas_sub[["METABOLISM"]])[1:10],
#'   group.by = "CellType",
#'   assay = "METABOLISM",
#'   width = 1,
#'   height = 2
#' )
MetabolismPlot <- function(
  object = NULL,
  res = NULL,
  group.by = NULL,
  assay_name = "METABOLISM",
  verbose = TRUE,
  method = c(
    "auto",
    "AUCell",
    "GSVA",
    "ssGSEA",
    "VISION",
    "MeanExpression",
    "scFEA"
  ),
  plot_type = NULL,
  ...
) {
  check_named_tail("method", c(srt = "object"))
  srt <- object
  method <- match.arg(method)
  dots <- list(...)
  if (
    identical(method, "scFEA") ||
      (identical(method, "auto") &&
        is.null(res) &&
        !is.null(srt) &&
        !assay_name %in% SeuratObject::Assays(srt) &&
        !any(grepl("^Metabolism_", names(srt@tools))) &&
        any(c("scFEAflux", "scFEAbalance") %in% SeuratObject::Assays(srt)))
  ) {
    if (is.null(srt) || !inherits(srt, "Seurat")) {
      log_message(
        "{.arg object} must be a {.cls Seurat} object for {.val scFEA} plotting",
        message_type = "error"
      )
    }
    pt <- plot_type %||% "heatmap"
    pt <- match.arg(pt, c("heatmap", "volcano", "balance"))
    if (identical(pt, "heatmap")) {
      return(do.call(
        scFEAHeatmap,
        c(list(object = srt, group.by = group.by), dots)
      ))
    }
    if (identical(pt, "volcano")) {
      return(do.call(
        scFEAVolcanoPlot,
        c(list(object = srt, group.by = group.by), dots)
      ))
    }
    return(do.call(
      scFEABalanceBarPlot,
      c(list(object = srt, group.by = group.by), dots)
    ))
  }
  if (!is.null(plot_type) && !"plot_type" %in% names(dots)) {
    dots$plot_type <- plot_type
  }
  if (!is.null(res)) {
    return(do.call(GSVAPlot, c(list(res = res, assay_name = assay_name), dots)))
  }
  if (is.null(srt)) {
    log_message(
      "Either {.arg object} or {.arg res} must be provided",
      message_type = "error"
    )
  }
  candidate_methods <- if (identical(method, "auto")) {
    c("AUCell", "GSVA", "ssGSEA", "VISION", "MeanExpression")
  } else {
    method
  }
  tool_name <- NULL
  if (!is.null(group.by)) {
    for (m in candidate_methods) {
      tn <- paste0("Metabolism_", group.by, "_", m)
      if (tn %in% names(srt@tools)) {
        tool_name <- tn
        break
      }
    }
  }
  if (is.null(tool_name) && is.null(group.by)) {
    for (m in candidate_methods) {
      tn <- paste0("Metabolism_", m)
      if (tn %in% names(srt@tools)) {
        tool_name <- tn
        break
      }
    }
  }
  if (is.null(tool_name) && is.null(group.by) && !identical(method, "auto")) {
    suffix_pat <- paste0("^Metabolism_.*_", method, "$")
    hits <- grep(suffix_pat, names(srt@tools), value = TRUE)
    if (length(hits) == 1L) {
      tool_name <- hits[[1L]]
    }
  }
  if (!is.null(tool_name) && tool_name %in% names(srt@tools)) {
    obj <- srt@tools[[tool_name]]
    res <- list(
      scores = obj[["scores"]],
      enrichment = obj[["enrichment"]],
      group.by = obj[["group.by"]],
      db = obj[["db"]] %||% "Metabolism"
    )
  } else if (
    identical(method, "auto") &&
      is.null(group.by) &&
      assay_name %in% SeuratObject::Assays(srt)
  ) {
    scores <- GetAssayData5(srt, assay = assay_name, layer = "counts")
    res <- list(
      scores = as.matrix(scores),
      group.by = NULL,
      db = "Metabolism"
    )
  } else if (!identical(method, "auto")) {
    log_message(
      "Metabolism results for method {.val {method}} were not found in {.code object@tools}. Run {.fn RunMetabolism} with {.code method = '{method}'} first",
      message_type = "error"
    )
  } else {
    log_message(
      "Metabolism results not found. Please run RunMetabolism first",
      message_type = "error"
    )
  }
  if (
    !is.null(res[["enrichment"]]) &&
      is.data.frame(res[["enrichment"]]) &&
      "Database" %in% colnames(res[["enrichment"]])
  ) {
    db_in_res <- unique(as.character(res[["enrichment"]][["Database"]]))
    db_in_res <- db_in_res[!is.na(db_in_res) & nzchar(trimws(db_in_res))]
    if (length(db_in_res) > 0) {
      res[["db"]] <- db_in_res
    }
  } else if (is.null(res[["db"]])) {
    res[["db"]] <- "Metabolism"
  }
  do.call(GSVAPlot, c(list(res = res, assay_name = assay_name), dots))
}
