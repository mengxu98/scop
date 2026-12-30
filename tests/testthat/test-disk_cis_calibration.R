test_that("cis calibration preserves the peak universe and original candidate indices", {
  skip_if_not_installed("thismatrix")
  set.seed(631)
  counts <- function(n) {
    x <- Matrix::rsparsematrix(n, 112, .35, rand.x = function(k) {
      sample(1:7, k, TRUE)
    })
    dimnames(x) <- list(paste0("f", seq_len(n)), paste0("c", 1:112))
    x
  }
  a <- counts(180)
  a[1, ] <- 0
  b <- counts(61)
  da <- thismatrix::write_disk_matrix(a, tempfile(), block_cols = 17L)
  db <- thismatrix::write_disk_matrix(b, tempfile(), block_cols = 13L)
  meta <- data.frame(
    peak = rownames(a),
    chr = rep(1:6, 30),
    gc = runif(180),
    width = 201:380
  )
  pairs <- data.frame(
    peak = c("f29", "f1", "f22", "f157", "f29", "missing"),
    gene = c("f61", "f8", "f17", "f3", "f61", "f1"),
    distance = 1:6
  )
  fit <- function(x, y, cores) {
    RunCalibratedCisLinks(
      x,
      y,
      pairs,
      meta,
      rep(1:4, 28),
      n_bg = 20L,
      cores = cores
    )
  }
  ref <- fit(a, b, 1L)
  expect_true(any(is.finite(ref$p_emp)))
  expect_identical(fit(da, db, 4L), ref)
  expect_identical(fit(da, b, 1L), ref)
  expect_identical(fit(a, db, 2L), ref)
  la <- thismatrix::normalize_disk_matrix(da)
  lb <- thismatrix::normalize_disk_matrix(db)
  expect_identical(
    fit(la, lb, 4L),
    fit(methods::as(la, "dgCMatrix"), methods::as(lb, "dgCMatrix"), 1L)
  )
  expect_error(fit(da, db[, 112:1], 1L), "identical order")
})
