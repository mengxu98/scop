test_that("Symphony reference summaries work with signed scaled disk layers", {
  x <- matrix(
    c(0, 1, 0, -2, 2, 0, 2, 3, 0, 0, 4, 0),
    nrow = 3,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
  )
  dm <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "float64")
  stats <- symphony_feature_stats(dm)
  expect_identical(stats$symbol, rownames(x))
  expect_equal(stats$mean, unname(rowMeans(x)), tolerance = 1e-14)
  expect_equal(stats$stddev, unname(apply(x, 1L, stats::sd)), tolerance = 1e-14)
})
