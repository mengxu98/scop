test_that("targeted ranks preserve the full walk with ties and adjacent probabilities", {
  set.seed(875)
  v <- matrix(sample(c(0, 1, 1, 2, 3), 1024 * 14, TRUE), 1024)
  v[, 1] <- 1
  v[, 2] <- 0
  mat <- methods::as(v, "dgCMatrix")
  dist <- list(
    p = seq.int(0L, 3072L, 3L),
    value = rep(c(1, 2, 3), 1024),
    cdf = rep(c(0.5, 0.5 + .Machine$double.eps, 1), 1024)
  )
  cdf <- mat
  cdf@x <- dist$cdf[mat@x]
  sets <- list(101:123, c(1024L, 3:9, 58:72))
  for (legacy in c(TRUE, FALSE)) {
    for (tau in c(1, 0.75)) {
      for (reciprocal in c(TRUE, FALSE)) {
        walk <- function(x, d) {
          gsva_gaussian_dense(
            x,
            sets,
            tau = tau,
            n_threads = 3L,
            operation = "walk",
            legacy_zero_walk = legacy,
            reciprocal_walk = reciprocal,
            distribution = d
          )
        }
        expect_identical(walk(mat, dist), walk(cdf, NULL))
      }
    }
  }
})
