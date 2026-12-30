test_that("RunLSI and the legacy entry use one solver for both count stores", {
  expect_identical(RunLSI, RunStreamingLSI)
  expect_identical(benchmark_atac_scenario("RunLSI"), "reduction")
  set.seed(456)
  x <- Matrix::Matrix(matrix(rpois(120 * 80, 0.5), 120, 80), sparse = TRUE)
  dimnames(x) <- list(paste0("p", 1:120), paste0("cell", 1:80))
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  disk <- thismatrix::write_disk_matrix(x, path, block_cols = 13L)
  ref <- RunLSI(x, n = 6, seed = 11, cores = 2, verbose = FALSE)
  for (counts in list(x, disk)) {
    s <- SeuratObject::CreateSeuratObject(counts, assay = "ATAC")
    z <- RunDimsReduction(
      s,
      linear_reduction = "lsi",
      linear_reduction_dims = 6,
      linear_reduction_params = list(cores = 2),
      verbose = FALSE
    )
    expect_true(methods::validObject(z))
    z[["peaks"]] <- SeuratObject::CreateAssay5Object(counts = x)
    other <- RunDimsReduction(
      z,
      assay = "peaks",
      linear_reduction = "lsi",
      linear_reduction_dims = 6,
      linear_reduction_params = list(cores = 2),
      verbose = FALSE
    )
    expect_identical(SeuratObject::DefaultAssay(other[["lsi"]]), "peaks")
    expect_equal(z[["lsi"]]@misc$singular_values, ref$d, tolerance = 1e-12)
    expect_equal(
      abs(diag(stats::cor(SeuratObject::Embeddings(z, "lsi"), ref$embeddings))),
      stats::setNames(rep(1, 6), paste0("LSI_", 1:6)),
      tolerance = 1e-12
    )
    expect_true("StreamingLSI" %in% ListResults(z, "atac")$method)
    expect_identical(SeuratObject::Layers(z[["ATAC"]]), "counts")
    expect_error(
      RunDimsReduction(s, linear_reduction = "lsi", layer = "data"),
      "raw counts"
    )
    expect_error(
      RunDimsReduction(
        s,
        linear_reduction = "lsi",
        linear_reduction_params = list(n = 2)
      ),
      "named RunLSI"
    )
  }
})

test_that("peak testing uses the same TFIDF reference on memory and disk", {
  skip_if_not_installed("Signac")
  set.seed(217)
  x <- Matrix::Matrix(matrix(rpois(90 * 48, 0.5), 90, 48), sparse = TRUE)
  dimnames(x) <- list(paste0("p", 1:90), paste0("cell", 1:48))
  path <- tempfile()
  withr::local_options(scop.disk.dir = path)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  dir.create(path)
  disk <- thismatrix::write_disk_matrix(
    x,
    file.path(path, "counts"),
    block_cols = 7L
  )
  ref <- Signac::RunTFIDF(x, method = 1, verbose = FALSE)
  for (counts in list(x, disk)) {
    s <- SeuratObject::CreateSeuratObject(counts, assay = "peaks")
    expect_error(
      RunDEtestNormalizeDataLayer(s, "peaks", "Missing data", FALSE),
      "auto-normalized"
    )
    z <- peak_tfidf(s, "peaks")
    data <- GetAssayData5(z, layer = "data")
    expect_identical(is_disk_matrix(data), is_disk_matrix(counts))
    expect_true(isTRUE(attr(data, "scop_tfidf")))
    expect_lt(max(abs(methods::as(data, "dgCMatrix") - ref)), 1e-12)
  }
})
