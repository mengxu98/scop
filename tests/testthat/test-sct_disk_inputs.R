test_that("SCT temporary UMI input restricts split counts without modifying the original", {
  mat <- matrix(
    seq_len(37 * 32) / 11,
    37,
    dimnames = list(paste0("g", 1:37), paste0("c", 1:32))
  )
  d <- thismatrix::write_disk_matrix(mat, tempfile(), dtype = "float64")
  x <- SeuratObject::CreateSeuratObject(d)
  x[["RNA"]] <- split(x[["RNA"]], rep(c("a", "b"), 16))
  keep <- c("g8", "g10", "g1")
  out <- sct_umi_input(x, "RNA", keep)
  expect_true(methods::validObject(out))
  expect_true(disk_assay_has_disk(x, "RNA"))
  expect_equal(nrow(x), 37)
  got <- GetAssayData5(out, assay = "RNA", layer = "counts")
  expect_s4_class(got, "dgCMatrix")
  expect_identical(as.matrix(got), mat[c(1, 8, 10), ])
})
