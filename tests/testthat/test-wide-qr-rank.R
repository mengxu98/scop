test_that("wide QR preserves dependent rows and numerical rank", {
  set.seed(333)
  x <- matrix(rnorm(12 * 10000), 12)
  x[5, ] <- x[1, ]
  x[11, ] <- x[3, ] + 1e-9 * x[11, ]
  x[12, ] <- 0
  for (threads in c(1L, 4L)) {
    z <- lsi_wide_qr_cpp(x, threads)
    expect_equal(z$rank, 10)
    expect_equal(which(diag(z$R) == 0), c(5L, 12L))
    expect_lt(max(abs(crossprod(z$R, z$Qt) - x)), 1e-10)
    expect_lt(max(abs(tcrossprod(z$Qt[diag(z$R) != 0, ]) - diag(10))), 1e-10)
  }
})

test_that("explicit dense PCA scaling agrees with exact SVD after constant removal", {
  set.seed(214)
  x <- matrix(
    rnorm(20 * 160),
    20,
    dimnames = list(paste0("f", 1:20), paste0("s", 1:160))
  )
  x[4, ] <- 5
  z <- RunPCA(
    x,
    backend = "cpp",
    do.center = TRUE,
    do.scale = TRUE,
    npcs = 5,
    verbose = FALSE
  )
  ref <- svd(scale(t(x[-4, ])), nu = 0, nv = 0)$d[1:5]
  expect_equal(unname(z@stdev) * sqrt(159), ref, tolerance = 1e-9)
  expect_identical(rownames(z@feature.loadings), rownames(x)[-4])
})
