test_that("peak normalization, selection and LSI reuse fitted values", {
  skip_if_not_installed("Signac")
  set.seed(83)
  x <- Matrix::Matrix(matrix(stats::rpois(140 * 90, 0.5), 140), sparse = TRUE)
  dimnames(x) <- list(paste0("p", 1:140), paste0("cell", 1:90))
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  disk <- thismatrix::write_disk_matrix(x, path, block_cols = 11L)
  ref <- Signac::RunTFIDF(x, scale.factor = 321, verbose = FALSE)
  peaks <- names(sort(Matrix::rowSums(x), decreasing = TRUE))[1:65]
  cells <- c(1:40, 51:80)
  exact <- svd(as.matrix(ref[peaks, cells]), nu = 0, nv = 6)
  for (counts in list(x, disk)) {
    s <- SeuratObject::CreateSeuratObject(counts, assay = "ATAC")
    z <- NormalizeData(
      s,
      normalization.method = "TFIDF",
      scale.factor = 321,
      verbose = FALSE
    )
    checked <- CheckDataList(
      srt_list = list(s),
      batch = "",
      assay = "ATAC",
      normalization_method = "TFIDF",
      do_normalization = TRUE,
      do_HVF_finding = TRUE,
      nHVF = 65,
      HVF_source = "separate",
      verbose = FALSE
    )
    expect_identical(
      SeuratObject::VariableFeatures(checked$srt_list[[1L]]),
      checked$HVF
    )
    expect_identical(checked$HVF, peaks)
    value <- GetAssayData5(z, layer = "data")
    expect_identical(is_disk_matrix(value), is_disk_matrix(counts))
    expect_lt(max(abs(methods::as(value, "dgCMatrix") - ref)), 1e-12)
    z <- FindVariableFeatures(
      z,
      selection.method = "peaks",
      nfeatures = 65,
      verbose = FALSE
    )
    expect_identical(SeuratObject::VariableFeatures(z), peaks)
    expect_identical(
      FindVariableFeatures(counts, selection.method = "peaks", nfeatures = 65),
      peaks
    )
    z <- subset(z, cells = colnames(z)[cells])
    z <- RunLSI(z, n = 6, cores = 2, verbose = FALSE)
    expect_identical(z[["lsi"]]@misc$n_features_retained, 65L)
    expect_identical(z[["lsi"]]@misc$scale_factor, 321)
    expect_equal(
      z[["lsi"]]@misc$singular_values,
      exact$d[1:6],
      tolerance = 1e-10
    )
    expect_gt(
      min(abs(diag(stats::cor(SeuratObject::Embeddings(z, "lsi"), exact$v)))),
      0.99999999
    )
  }
})
