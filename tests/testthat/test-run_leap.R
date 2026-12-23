test_that("RunLEAP exact C++ matches LEAP::MAC_counter bit-for-bit and fft matches lags and scores", {
  skip_if_not_installed("LEAP")
  set.seed(119L)
  x <- matrix(log1p(stats::rpois(69L * 127L, lambda = 3)), nrow = 69L)
  rownames(x) <- paste0("g", seq_len(nrow(x)))
  colnames(x) <- paste0("c", seq_len(ncol(x)))
  time <- stats::setNames(sample.int(ncol(x)), colnames(x))
  ordered <- order(time, colnames(x), method = "radix")
  reference <- LEAP::MAC_counter(
    x[, ordered],
    max_lag_prop = 1 / 3,
    MAC_cutoff = 0.04,
    lag_matrix = FALSE,
    symmetric = FALSE
  )

  obs_exact <- infer_leap(
    x,
    matrix(time, ncol = 1L),
    MAC_cutoff = 0.04,
    method = "exact"
  )
  expect_identical(obs_exact$branches[[1L]], reference)

  obs_fft <- infer_leap(
    x,
    matrix(time, ncol = 1L),
    MAC_cutoff = 0.04,
    method = "fft"
  )
  res_fft <- obs_fft$branches[[1L]]
  expect_identical(nrow(res_fft), nrow(reference))
  key_ref <- paste(
    reference[, "Row gene index"],
    reference[, "Column gene index"],
    sep = "_"
  )
  key_fft <- paste(
    res_fft[, "Row gene index"],
    res_fft[, "Column gene index"],
    sep = "_"
  )
  m <- match(key_ref, key_fft)
  expect_false(anyNA(m))
  expect_identical(res_fft[m, "Lag"], reference[, "Lag"])
  expect_lt(
    max(abs(res_fft[m, "Correlation"] - reference[, "Correlation"])),
    1e-12
  )

  # Ensure public RunGRN / RunLEAP dispatcher accepts method = "fft"
  via_rungrn <- RunGRN(
    x,
    methods = "LEAP",
    pseudotime = time,
    genes_in = "rows",
    method_args = list(MAC_cutoff = 0.04, method = "fft"),
    return_type = "result",
    verbose = FALSE
  )
  expect_identical(via_rungrn$groups[[1L]]$parameters$method, "fft")
  expect_gt(nrow(GetGRN(via_rungrn, what = "edges")), 0L)
})
