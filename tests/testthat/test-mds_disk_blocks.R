test_that("MDS packs exact block distances in both orientations", {
  skip_if_not_installed("proxyC")
  set.seed(89)
  x <- Matrix::rsparsematrix(35, 17, density = .4)
  dimnames(x) <- list(paste0("g", 1:35), paste0("c", 1:17))
  d <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "float64")
  for (reverse in c(FALSE, TRUE)) {
    reference <- stats::as.dist(proxyC::dist(if (reverse) x else Matrix::t(x)))
    actual <- mds_disk_distances(d, reverse, limit = 121)
    expect_identical(as.numeric(actual), as.numeric(reference))
    expect_identical(attr(actual, "Labels"), attr(reference, "Labels"))
  }
  dr <- RunMDS(d, assay = "RNA", nmds = 50, verbose = FALSE)
  expect_equal(ncol(SeuratObject::Embeddings(dr)), 16)
})
