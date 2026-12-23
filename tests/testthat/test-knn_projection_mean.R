test_that("KNN coordinate averaging preserves neighbor order and base mean", {
  skip_if_not(capabilities("long.double"))
  x <- outer(seq_len(65L * 7L), c(1, -2, 0.3), function(i, scale) {
    c(1e30, -1e30, 1, -1, .Machine$double.xmin, -0, 0.05)[
      (i * (i %% 3L + 1L)) %% 7L + 1L
    ] *
      scale
  })

  for (n in c(1L, 3L, 63L, 64L, 65L)) {
    for (k in c(1L, 3L, 7L)) {
      m <- x[seq_len(n * k), , drop = FALSE]
      expected <- apply(array(m, c(n, k, ncol(x))), c(1L, 3L), base::mean)
      expect_identical(
        knn_projection_mean_cpp(m, n, k),
        expected,
        num.eq = FALSE
      )
    }
  }
})

test_that("KNN coordinate averaging defers overflow to base mean", {
  x <- matrix(rep(.Machine$double.xmax, 2L))
  expect_null(knn_projection_mean_cpp(x, 1L, 2L))
  expect_identical(base::mean(x[, 1L]), .Machine$double.xmax)
})
