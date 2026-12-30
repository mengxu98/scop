test_that("disk peaks enter count QC and streaming LSI without RNA layers", {
  set.seed(302)
  x <- methods::as(matrix(stats::rpois(120 * 90, 0.8), 120), "dgCMatrix")
  dimnames(x) <- list(paste0("peak", 1:120), paste0("cell", 1:90))
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 16L)
  s <- SeuratObject::CreateSeuratObject(d, assay = "peaks")
  expect_error(
    RunDEtestNormalizeDataLayer(s, "peaks", "Missing data", FALSE),
    "auto-normalized"
  )
  expect_diagnostics(
    s <- RunCellQC(s, return_filtered = FALSE, verbose = FALSE),
    c(
      "Nucleosome signal unavailable: no fragment counts available",
      "FRiP unavailable: supply explicit frip.columns with matching count units and the current peak universe"
    )
  )
  expect_equal(s$nCount_peaks, Matrix::colSums(x))
  expect_error(RunATACQC(s, frip = TRUE), "ChromatinAssay")
  z <- RunStandardWorkflow(
    s,
    nHVF = 70,
    linear_reduction_dims = 6,
    nonlinear_reduction = NULL,
    verbose = FALSE,
    seed = 17
  )
  expect_true(methods::validObject(z))
  expect_identical(SeuratObject::Layers(z[["peaks"]]), "counts")
  expect_true(z[["ATAClsi"]]@misc$is_out_of_core)
  expect_true(z[["ATAClsi"]]@misc$converged)
  expect_length(z$ATACclusters, 90)
  expected <- names(sort(Matrix::rowSums(x), decreasing = TRUE))[1:70]
  expect_identical(SeuratObject::VariableFeatures(z), expected)
  ref <- RunStreamingLSI(
    x,
    features = expected,
    n = 6,
    seed = 17,
    tol = 1e-7,
    verbose = FALSE
  )
  expect_equal(z[["ATAClsi"]]@misc$singular_values, ref$d, tolerance = 1e-10)
  paired <- SeuratObject::CreateSeuratObject(d, assay = "RNA")
  paired[["peaks"]] <- s[["peaks"]]
  expect_identical(wnn_assays(paired), list(rna = "RNA", atac = "peaks"))
  expect_identical(resolve_standard_assays(paired), c("RNA", "peaks"))
})

test_that("disk queries, split layers and SCE keep expression on disk", {
  set.seed(301)
  x <- methods::as(matrix(stats::rpois(110 * 4200, 0.4), 110), "dgCMatrix")
  dimnames(x) <- list(paste0("g", 1:110), paste0("c", 1:4200))
  disk <- function(m) {
    SeuratObject::CreateSeuratObject(thismatrix::write_disk_matrix(
      m,
      tempfile()
    ))
  }
  s <- NormalizeData(disk(x), verbose = FALSE)
  m <- NormalizeData(SeuratObject::CreateSeuratObject(x), verbose = FALSE)
  expect_error(ScaleData(s, verbose = FALSE), "Select features")
  for (agg in c("mean", "sum", "min", "max")) {
    query <- function(o) {
      GetSimilarFeatures(
        o,
        features = rownames(x)[1:66],
        n = 12,
        aggregator = agg,
        verbose = FALSE
      )
    }
    expect_identical(query(s), query(m))
  }
  withr::local_options(list(scop.disk.dir = tempfile()))
  combined <- merge(disk(x[, 1:50]), disk(x[, 51:100]))
  v <- GetAssayData5(
    combined,
    layer = "counts",
    features = c("g4", "g1"),
    cells = c("c98", "c3")
  )
  expect_s4_class(v, "DiskMatrix")
  expect_equal(as.matrix(v), as.matrix(x[c(4, 1), c(98, 3)]))
  if (
    isTRUE(check_r("SingleCellExperiment", install = FALSE, verbose = FALSE)[[
      "SingleCellExperiment"
    ]])
  ) {
    sce <- disk_to_sce(s)
    expect_true(methods::validObject(sce))
    expect_s4_class(SummarizedExperiment::assay(sce, "logcounts"), "DiskMatrix")
  }
})

test_that("spatial PCA streams by default and respects explicit scaling", {
  withr::local_seed(783L)
  x <- methods::as(matrix(stats::rpois(32000L, 1.3), 320L), "dgCMatrix")
  dimnames(x) <- list(paste0("g", 1:320), paste0("s", 1:100))
  obj <- SeuratObject::CreateSeuratObject(
    thismatrix::write_disk_matrix(x, tempfile()),
    assay = "Spatial"
  )
  obj$x <- rep(1:10, each = 10)
  obj$y <- rep(1:10, times = 10)
  run <- function(...) {
    RunStandardWorkflow(
      obj,
      workflow = "spatial",
      do_spot_qc = FALSE,
      do_spatial_variable_features = FALSE,
      nHVF = 100L,
      linear_reduction_dims = 6L,
      linear_reduction_dims_use = 1:5,
      nonlinear_reduction = NULL,
      verbose = FALSE,
      ...
    )
  }
  auto <- run()
  explicit <- run(do_scaling = TRUE)
  expect_false("scale.data" %in% SeuratObject::Layers(auto[["Spatial"]]))
  expect_true("scale.data" %in% SeuratObject::Layers(explicit[["Spatial"]]))
  expect_s4_class(GetAssayData5(auto, layer = "data"), "DiskMatrix")
  expect_identical(
    SeuratObject::VariableFeatures(auto),
    SeuratObject::VariableFeatures(explicit)
  )
  expect_equal(
    auto[["Standardpca"]]@stdev,
    explicit[["Standardpca"]]@stdev,
    tolerance = 1e-8
  )
})
