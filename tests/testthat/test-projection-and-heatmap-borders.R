projection_theme_with_annotation <- function(...) {
  list(
    list(ggplot2::annotation_custom(grid::nullGrob())),
    list(ggplot2::theme_void())
  )
}

make_projection_test_srt <- function(prefix) {
  counts <- matrix(
    1L,
    nrow = 2L,
    ncol = 4L,
    dimnames = list(c("gene1", "gene2"), paste0(prefix, seq_len(4L)))
  )
  srt <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$group <- factor(rep(c("A", "B"), each = 2L))
  embedding <- cbind(
    UMAP_1 = c(0, 0.2, 2, 2.2),
    UMAP_2 = c(0, 0.2, 2, 2.2)
  )
  rownames(embedding) <- colnames(srt)
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  srt
}

make_heatmap_test_srt <- function() {
  counts <- matrix(
    rep(seq_len(8L), each = 4L),
    nrow = 4L,
    dimnames = list(paste0("gene", seq_len(4L)), paste0("cell", seq_len(8L)))
  )
  srt <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$group <- factor(rep(c("A", "B"), each = 4L))
  srt$batch <- factor(rep(c("X", "Y"), 4L))
  srt
}

capture_heatmap_legends <- function(code) {
  calls <- list()
  original <- ComplexHeatmap::Legend
  testthat::local_mocked_bindings(
    Legend = function(...) {
      args <- list(...)
      calls[[length(calls) + 1L]] <<- args
      do.call(original, args)
    },
    .package = "ComplexHeatmap"
  )
  force(code)
  stats::setNames(
    calls,
    vapply(calls, function(x) as.character(x$title), character(1L))
  )
}

test_that("ProjectionPlot finds query points after annotation layers", {
  query <- make_projection_test_srt("query")
  reference <- make_projection_test_srt("reference")
  assign(
    ".scop_projection_test_theme",
    projection_theme_with_annotation,
    envir = .GlobalEnv
  )
  on.exit(rm(".scop_projection_test_theme", envir = .GlobalEnv), add = TRUE)

  expect_no_error(ProjectionPlot(
    query,
    reference,
    query_group = "group",
    ref_group = "group",
    query_reduction = "umap",
    ref_reduction = "umap",
    query_param = list(
      palette = "Set1",
      cells.highlight = TRUE,
      raster = FALSE,
      theme_use = ".scop_projection_test_theme"
    ),
    ref_param = list(
      palette = "Set1",
      raster = FALSE,
      theme_use = ".scop_projection_test_theme"
    ),
    verbose = FALSE
  ))
})
