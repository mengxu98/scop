test_that("RunStandardWorkflow defaults to 2D UMAP and records a compact FindClusters command", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("uwot")

  set.seed(1)
  counts <- Matrix::rsparsematrix(120, 50, density = 0.08)
  counts@x <- abs(round(counts@x * 10)) + 1
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)

  out <- suppressWarnings(RunStandardWorkflow(
    srt,
    nHVF = 40,
    linear_reduction_dims = 10,
    linear_reduction_dims_use = 1:5,
    neighbor_k = 10,
    verbose = FALSE,
    cores = 1
  ))

  expect_true("StandardpcaUMAP2D" %in% SeuratObject::Reductions(out))
  expect_identical(
    SeuratObject::Key(out[["StandardUMAP2D"]]),
    "StandardUMAP2D_"
  )
  expect_identical(
    unname(SeuratObject::Embeddings(out[["StandardUMAP2D"]])),
    unname(SeuratObject::Embeddings(out[["StandardpcaUMAP2D"]]))
  )
  expect_false("StandardpcaUMAP3D" %in% SeuratObject::Reductions(out))

  command <- out@commands[["FindClusters"]]
  expect_identical(command@params$resolution, 0.6)
  expect_lt(sum(nchar(command@call.string)), 1000)
})

test_that("RunStandardWorkflow runs explicit 3D UMAP through RunUMAP2 path", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("uwot")

  set.seed(1)
  counts <- Matrix::rsparsematrix(120, 50, density = 0.08)
  counts@x <- abs(round(counts@x * 10)) + 1
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)

  out <- suppressWarnings(RunStandardWorkflow(
    srt,
    nHVF = 40,
    linear_reduction_dims = 10,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction_dims = c(2, 3),
    neighbor_k = 10,
    verbose = FALSE,
    cores = 1
  ))

  expect_true("Standardpca_SNN" %in% names(out@graphs))
  expect_true("StandardpcaUMAP2D" %in% SeuratObject::Reductions(out))
  expect_true("StandardpcaUMAP3D" %in% SeuratObject::Reductions(out))
})

test_that("workflow exports use their Run names", {
  for (removed in c("standard_scop", "integration_scop")) {
    expect_false(removed %in% getNamespaceExports("scop"))
    expect_false(exists(removed, envir = asNamespace("scop"), inherits = FALSE))
  }
  for (current in c("RunStandardWorkflow", "RunIntegration")) {
    expect_type(getExportedValue("scop", current), "closure")
    expect_true("object" %in% names(formals(getExportedValue("scop", current))))
  }
})
