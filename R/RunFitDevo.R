#' @title Run the published FitDevo developmental potential model
#'
#' @description
#' Calculate the author's raw Pearson developmental potential using binary
#' background gene weights and, by default, sample-specific weights.
#'
#' @md
#' @param object A `Seurat` object or expression matrix with genes in rows and
#' cells in columns.
#' @param assay Assay used for Seurat input.
#' @param layer Layer used for Seurat input.
#' @param features Optional genes limiting the input. All input genes are used
#' when `NULL`.
#' @param nfeatures Number of variable genes used for PCA.
#' @param reference.by Retained for error reporting. The published method does
#' not take developmental labels; supply binary gene weights with `bgw`.
#' @param bgw Named binary gene-weight vector. If `NULL`, use the original
#' weights prepared by [PrepareDB()].
#' @param normalize Apply LogNormalize before fitting. Use `FALSE` for already
#' log-normalized expression.
#' @param sample.specific Fit sample-specific gene weights from principal
#' components before scoring.
#' @param pc.num Number of principal components used to fit gene weights.
#' @param max.cells Maximum number of cells used to fit gene weights. All cells
#' are scored.
#' @param seed Random seed for PCA and training-cell subsampling.
#' @param score.name Metadata column for the developmental potential score.
#' @param relative.name Metadata column for the relative rank.
#' @param tool_name Name used in `srt@tools`.
#' @param verbose Whether to print progress messages.
#' @param backend Pearson correlation backend. `"cpp"` uses sparse matrices;
#' `"r"` is a dense cross-check on the same model.
#'
#' @return A modified `Seurat` object or a result bundle for matrix input.
#'
#' @references
#' Zhang F, Yang C, Wang Y, Jiao H, Wang Z, Shen J, Li L. FitDevo:
#' accurate inference of single-cell developmental potential using
#' sample-specific gene weight. Briefings in Bioinformatics, 2022.
#' doi:10.1093/bib/bbac293.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunFitDevo(pancreas_sub)
#' FeatureDimPlot(pancreas_sub, features = "FitDevo_Score")
#' FitDevoPlot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
#' }
RunFitDevo <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  nfeatures = 2000,
  reference.by = NULL,
  score.name = "FitDevo_Score",
  relative.name = "FitDevo_Relative",
  tool_name = "FitDevo",
  verbose = TRUE,
  backend = c("cpp", "r"),
  bgw = NULL,
  normalize = TRUE,
  sample.specific = TRUE,
  pc.num = 50L,
  max.cells = 50000L,
  seed = 123L
) {
  backend <- match.arg(backend)
  input <- resolve_expression_input(object, assay = assay, layer = layer)
  mat <- input$matrix
  if (!is.null(reference.by)) {
    log_message(
      "{.arg reference.by} is not an input to the original FitDevo model. Supply {.arg bgw} instead.",
      message_type = "error"
    )
  }
  if (is.null(bgw)) {
    bgw <- readRDS(
      PrepareDB(db = "FitDevo", verbose = verbose)[["FitDevo"]]$path
    )
  }
  if (!is.null(features)) {
    missing <- setdiff(features, rownames(mat))
    if (length(missing) || anyDuplicated(features)) {
      log_message(
        "{.arg features} must be unique genes present in the expression matrix.",
        message_type = "error"
      )
    }
    mat <- mat[features, , drop = FALSE]
  }
  bundle <- fitdevo_score(
    mat = mat,
    bgw = bgw,
    nfeatures = nfeatures,
    normalize = normalize,
    sample.specific = sample.specific,
    pc.num = pc.num,
    max.cells = max.cells,
    seed = seed,
    backend = backend,
    verbose = verbose
  )
  bundle$parameters <- list(
    assay = input$assay,
    layer = layer,
    features = features,
    nfeatures = nfeatures,
    backend = backend,
    normalize = normalize,
    sample.specific = sample.specific,
    pc.num = pc.num,
    max.cells = max.cells,
    seed = seed
  )

  if (inherits(object, "Seurat")) {
    meta <- data.frame(
      FitDevo_Score = bundle$scores[colnames(object)],
      FitDevo_Relative = bundle$relative[colnames(object)],
      row.names = colnames(object)
    )
    colnames(meta) <- c(score.name, relative.name)
    object <- Seurat::AddMetaData(object, meta)
    object@tools[[tool_name]] <- bundle
    object <- suppressWarnings(Seurat::LogSeuratCommand(object))
    return(object)
  }
  bundle
}

#' @title Plot FitDevo results
#'
#' @description
#' Visualize FitDevo developmental potential scores with `scop` dimensional and
#' grouped summary plots.
#'
#' @md
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` object processed by [RunFitDevo()].
#' @param reduction Reduction used by [FeatureDimPlot()] and [CellDimPlot()].
#' @param group.by Optional metadata column used for phenotype and score
#' distribution plots.
#' @param score.name Metadata column containing the FitDevo score.
#' @param relative.name Metadata column containing the FitDevo relative rank.
#' @param combine Whether to combine plots with `patchwork`.
#' @param nrow,ncol,byrow Layout arguments passed to [patchwork::wrap_plots()].
#' @param pt.size,pt.alpha Point size and alpha.
#' @param palette,palcolor Palette arguments for grouped plots.
#' @param theme_use,theme_args Theme arguments passed to `scop` plot helpers.
#' @param ... Arguments passed to other functions.
#' @return A patchwork object or a named list of `ggplot` objects.
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunFitDevo(pancreas_sub, verbose = FALSE)
#' FitDevoPlot(pancreas_sub)
#' }
FitDevoPlot <- function(
  object,
  reduction = NULL,
  group.by = NULL,
  score.name = "FitDevo_Score",
  relative.name = "FitDevo_Relative",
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
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  required_cols <- c(score.name, relative.name)
  missing_cols <- required_cols[!required_cols %in% colnames(srt@meta.data)]
  if (length(missing_cols) > 0L) {
    log_message(
      "Missing FitDevo result columns: {.val {missing_cols}}.",
      message_type = "error"
    )
  }
  plist <- list(
    Score = FeatureDimPlot(
      srt,
      features = score.name,
      reduction = reduction,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      theme_use = theme_use,
      theme_args = theme_args,
      combine = FALSE,
      ...
    )[[1]] +
      ggplot2::theme(strip.text = ggplot2::element_text(size = 8.5)) +
      ggplot2::guides(color = ggplot2::guide_colorbar(title = "FitDevo score")),
    Relative = FeatureDimPlot(
      srt,
      features = relative.name,
      reduction = reduction,
      pt.size = pt.size,
      pt.alpha = pt.alpha,
      theme_use = theme_use,
      theme_args = theme_args,
      combine = FALSE,
      ...
    )[[1]] +
      ggplot2::theme(strip.text = ggplot2::element_text(size = 8.5)) +
      ggplot2::guides(color = ggplot2::guide_colorbar(title = "Relative rank"))
  )
  if (!is.null(group.by)) {
    box_theme <- if (identical(theme_use, "theme_blank")) {
      "theme_scop"
    } else {
      theme_use
    }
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
      score.name = score.name,
      group.by = group.by,
      ylab = "FitDevo score",
      pt.alpha = pt.alpha,
      theme_use = box_theme,
      theme_args = theme_args,
      show_potency_axis = FALSE
    )
  }
  if (isTRUE(combine)) {
    if (
      is.null(nrow) &&
        is.null(ncol) &&
        all(c("Score", "Relative", "Phenotype", "Boxplot") %in% names(plist))
    ) {
      return(
        (plist[["Score"]] | plist[["Relative"]]) /
          (plist[["Phenotype"]] | plist[["Boxplot"]])
      )
    }
    return(patchwork::wrap_plots(
      plotlist = plist,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow
    ))
  }
  plist
}
