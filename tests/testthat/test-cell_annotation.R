test_that("RunCellAnnotation validates methods, references, and delegates cleanly", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        1:12,
        nrow = 3,
        dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
      ),
      sparse = TRUE
    )
  )
  srt$CellType <- c("A", "A", "B", "B")

  expect_error(RunCellAnnotation(list(), method = "SingleR"), "Seurat")
  expect_error(
    RunCellAnnotation(srt, method = "Unknown"),
    "Unknown cell annotation method"
  )
  expect_error(RunCellAnnotation(srt, method = "SingleR"), "reference")
  expect_error(
    RunCellAnnotation(srt, method = "SingleR", reference = srt),
    "reference_label"
  )
  expect_error(RunCellAnnotation(srt, method = "KNNPredict"), "bulk_ref")
  expect_error(
    RunCellAnnotation(srt, method = "CellTypist", reference = srt),
    "does not accept"
  )

  expect_identical(cell_annotation_resolve_method("singler"), "SingleR")
  expect_identical(cell_annotation_resolve_method("RunSciBet"), "SciBet")
  expect_identical(cell_annotation_resolve_method("scmap"), "Scmap")
  expect_identical(cell_annotation_resolve_method("knn"), "KNNPredict")
  expect_identical(cell_annotation_resolve_method("celltypist"), "CellTypist")

  testthat::local_mocked_bindings(
    RunSingleR = function(srt_query, srt_ref, ref_group, ...) {
      srt_query$singler_annotation <- c("A", "B", "B", "A")
      srt_query$singler_score <- c(0.9, 0.8, 0.7, 0.6)
      srt_query
    },
    RunSciBet = function(
      srt_query,
      srt_ref,
      ref_group,
      prefix = "scibet",
      ...
    ) {
      srt_query[[paste0(prefix, "_annotation")]] <- c("A", "A", "B", "B")
      srt_query[[paste0(prefix, "_score")]] <- c(0.95, 0.85, 0.88, 0.91)
      srt_query
    },
    RunKNNPredict = function(
      srt_query,
      srt_ref = NULL,
      ref_group = NULL,
      prefix = "KNNPredict",
      ...
    ) {
      srt_query[[paste0(prefix, "_classification")]] <- c("A", "A", "B", "B")
      srt_query[[paste0(prefix, "_simil")]] <- c(0.81, 0.79, 0.83, 0.80)
      srt_query
    },
    RunCellTypist = function(object, prefix = "celltypist_", ...) {
      object[[paste0(prefix, "predicted_labels")]] <- c("A", "A", "B", "B")
      object[[paste0(prefix, "conf_score")]] <- c(0.99, 0.92, 0.95, 0.94)
      object
    }
  )

  out_sr <- RunCellAnnotation(
    srt,
    method = "singler",
    reference = srt,
    reference_label = "CellType"
  )
  expect_identical(unname(out_sr$annotation_label), c("A", "B", "B", "A"))
  expect_equal(unname(out_sr$annotation_score), c(0.9, 0.8, 0.7, 0.6))
  expect_identical(out_sr@tools$CellAnnotation$method, "SingleR")
  expect_identical(
    out_sr@tools$CellAnnotation$native_label_col,
    "singler_annotation"
  )

  out_sb <- RunCellAnnotation(
    srt,
    method = "SciBet",
    reference = srt,
    reference_label = "CellType",
    label_col = "pred_ct",
    score_col = "pred_conf"
  )
  expect_identical(unname(out_sb$pred_ct), c("A", "A", "B", "B"))
  expect_equal(unname(out_sb$pred_conf), c(0.95, 0.85, 0.88, 0.91))

  out_knn <- RunCellAnnotation(
    srt,
    method = "knn",
    reference = srt,
    reference_label = "CellType"
  )
  expect_identical(unname(out_knn$annotation_label), c("A", "A", "B", "B"))
  expect_equal(unname(out_knn$annotation_score), c(0.81, 0.79, 0.83, 0.80))

  out_ct <- RunCellAnnotation(srt, method = "celltypist")
  expect_identical(unname(out_ct$annotation_label), c("A", "A", "B", "B"))
  expect_equal(unname(out_ct$annotation_score), c(0.99, 0.92, 0.95, 0.94))
})
