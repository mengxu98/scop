test_that("fastMNN reconstruction keeps signed values and both layers on disk", {
  withr::local_options(list(scop.disk.dir = withr::local_tempdir()))
  x <- matrix(
    sin(seq_len(3 * 4101)),
    3,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:4101))
  )
  result <- fastmnn_assay(x, TRUE)
  expect_true(methods::validObject(result))
  for (layer in c("counts", "data")) {
    y <- SeuratObject::LayerData(result, layer = layer)
    expect_true(thismatrix::is_disk_matrix(y))
    expect_identical(as.matrix(y), x)
  }
  expect_length(list.files(getOption("scop.disk.dir")), 1L)
})

test_that("MNN batches log only raw counts and select features in order", {
  skip_if_not_installed("SingleCellExperiment")
  x <- matrix(
    seq_len(120) %% 11,
    10,
    dimnames = list(paste0("g", 1:10), paste0("c", 1:12))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  input <- SeuratObject::CreateSeuratObject(d)
  keys <- rownames(x)[c(8, 2, 5)]
  normalized <- NormalizeData(input, verbose = FALSE)
  got <- mnn_batches(list(normalized), keys, "fastMNN", FALSE)
  v <- SummarizedExperiment::assay(got[[1L]], "logcounts")
  expect_s4_class(v, "dgCMatrix")
  expect_identical(
    as.matrix(v),
    as.matrix(GetAssayData5(normalized, layer = "data")[keys, ])
  )
  expect_warning(
    out <- mnn_batches(list(input), keys, "fastMNN", FALSE),
    "Fallback"
  )
  expect_identical(
    as.matrix(SummarizedExperiment::assay(out[[1L]], "logcounts")),
    log1p(x[keys, ])
  )
  expect_warning(
    mnn_batches(list(normalized), keys, "MNN", FALSE),
    "3 features x 12 cells"
  )
  expect_true(thismatrix::is_disk_matrix(GetAssayData5(input)))
})
