test_that("Poisson fits preserve the serial probability sum across lookup boundaries", {
  rows <- list(
    c(1, 3, 1, 3, 1, 1, 1, 1, 1, 1, 1, 255),
    rep(c(1, 4, 256, 2, 2), 30),
    c(65535, 65536, 65537, 65536),
    rep(1:37, 15),
    rep(1:16, 30),
    rep(1, 7)
  )
  kernel <- Rcpp::Module("ordered_gsva_kernel", PACKAGE = "scop")
  band <- list(p = c(0L, cumsum(lengths(rows))), x = as.numeric(unlist(rows)))
  a <- kernel$levels(band, TRUE, 1L)
  b <- kernel$levels(band, TRUE, 8L)
  expect_identical(a, b)
  expect_identical(a$value, unlist(lapply(rows, function(v) sort(unique(v)))))
  ref <- unlist(lapply(rows, function(v) {
    if (length(unique(v)) == 1L) {
      return(0)
    }
    vapply(
      sort(unique(v)),
      function(y) {
        Reduce(`+`, stats::ppois(y, v + 0.5), init = 0) / length(v)
      },
      numeric(1)
    )
  }))
  expect_identical(a$cdf, ref)
})
