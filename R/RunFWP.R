#' @title Run FWP feature-weight phenotype scoring
#'
#' @md
#' @inheritParams RunFitDevo
#' @param phenotype.by Metadata column used to train feature weights.
#' @param positive Positive phenotype label. If `NULL`, the last ordered label
#' is used.
#' @param weights Optional named vector of precomputed cohort feature weights.
#' @param features Optional expression features to include.
#' @param nfeatures Optionally restrict to this many variable genes when
#' `features` is omitted. The original model uses all overlapping variable genes.
#' @param npcs Number of principal components for the cohort-wide model.
#' @details The final FWP score combines original feature-weight correlation,
#' global PCA regression, and the sample-specific correlation-perturbation
#' model. The returned score is not min-max normalized.
#' @param score.name Metadata column for the FWP score.
#'
#' @return A modified `Seurat` object or a result bundle for matrix input.
#'
#' @references
#' Wang Q, Song JJ, Zhang F. Feature-weight based measurement of cancerous
#' transcriptome using cohort-wide and sample-specific information. Cellular
#' Oncology, 2024. doi:10.1007/s13402-023-00879-6.
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub$IsEndocrine <- pancreas_sub$CellType == "Endocrine"
#' pancreas_sub <- RunFWP(
#'   pancreas_sub,
#'   phenotype.by = "IsEndocrine",
#'   nfeatures = 300
#' )
#' FeatureDimPlot(
#'   pancreas_sub,
#'   features = "FWP_Score"
#' ) + CellDimPlot(
#'   pancreas_sub,
#'   group.by = "IsEndocrine",
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
RunFWP <- function(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  nfeatures = NULL,
  phenotype.by = NULL,
  positive = NULL,
  weights = NULL,
  score.name = "FWP_Score",
  tool_name = "FWP",
  verbose = TRUE,
  npcs = 2L
) {
  input <- resolve_expression_input(object, assay = assay, layer = layer)
  mat <- input$matrix
  if (!is.null(features) || !is.null(nfeatures)) {
    features <- resolve_method_features(mat, features, nfeatures)
    mat <- mat[features, , drop = FALSE]
  }
  y <- NULL
  if (is.null(weights)) {
    if (
      !inherits(object, "Seurat") ||
        is.null(phenotype.by) ||
        !phenotype.by %in% colnames(object@meta.data)
    ) {
      log_message(
        "Provide {.arg weights} or a valid Seurat {.arg phenotype.by} column.",
        message_type = "error"
      )
    }
    y <- binary_numeric(object@meta.data[[phenotype.by]], positive = positive)
  }
  log_message(
    "Run FWP scoring with {.val {length(features)}} features",
    verbose = verbose
  )
  bundle <- fwp_score(mat, y = y, weights = weights, npcs = npcs)
  bundle$parameters <- list(
    assay = input$assay,
    layer = layer,
    features = features,
    nfeatures = nfeatures,
    phenotype.by = phenotype.by,
    positive = positive,
    npcs = npcs
  )
  if (inherits(object, "Seurat")) {
    object <- Seurat::AddMetaData(
      object,
      data.frame(
        FWP_Score = bundle$score[colnames(object)],
        row.names = colnames(object)
      )
    )
    if (!identical(score.name, "FWP_Score")) {
      object[[score.name]] <- object[["FWP_Score", drop = TRUE]]
    }
    object@tools[[tool_name]] <- bundle
    object <- suppressWarnings(Seurat::LogSeuratCommand(object))
    return(object)
  }
  bundle
}
