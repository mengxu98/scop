test_that("wide CytoTRACE2 projections preserve the centered singular vectors", {
  absent <- matrix(0, nrow = 4L, ncol = 3L)
  expect_null(cytotrace2_wide_pca_cpp(absent, 2L))
  set.seed(71)
  for (n in 11:14) {
    a <- matrix(sample(c(-3:4, rep(0, 8)), n * 25, replace = TRUE), n, 25)
    observed <- cytotrace2_wide_pca_cpp(a, 3L)
    if (is.null(observed)) {
      skip("Ordered reference BLAS is not available")
    }
    reference <- RSpectra::svds(a, k = 3L, nv = 0L, opts = list(center = TRUE))
    expect_identical(observed$d, reference$d, num.eq = FALSE)
    expect_identical(observed$u, reference$u, num.eq = FALSE)
  }
  a[1] <- NA_real_
  expect_null(cytotrace2_wide_pca_cpp(a, 3L))
})
