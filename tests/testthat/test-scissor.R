test_that("Scissor network wrappers run on real-data-derived inputs", {
  data("pancreas_sub", package = "scop")
  counts <- methods::as(
    GetAssayData5(pancreas_sub, assay = "RNA", layer = "counts"),
    "dgCMatrix"
  )
  x <- t(log1p(as.matrix(counts[seq_len(30), seq_len(120), drop = FALSE])))
  x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
  x <- x[, seq_len(min(20, ncol(x))), drop = FALSE]
  y_gauss <- as.numeric(scale(rowMeans(x[, seq_len(5), drop = FALSE])))
  y_bin <- rep(c(0, 1), length.out = nrow(x))

  omega <- abs(stats::cor(x))
  omega[!is.finite(omega)] <- 0
  diag(omega) <- 0
  omega[upper.tri(omega) | lower.tri(omega)] <- pmax(
    omega[upper.tri(omega) | lower.tri(omega)],
    1e-3
  )
  omega <- (omega + t(omega)) / 2
  omega <- methods::as(Matrix::Matrix(omega, sparse = TRUE), "generalMatrix")
  omega <- methods::as(omega, "dgCMatrix")
  lambda <- c(0.2, 0.1, 0.05)

  gauss <- scissor_gaussian_net_fit_cpp(
    x = x,
    y = y_gauss,
    omega = omega,
    alpha = 0.7,
    lambda = lambda,
    nlambda = length(lambda),
    foldid = NULL,
    inzero = FALSE,
    isd = FALSE,
    thresh = 1e-6,
    maxit = 200L,
    threshP = 1e-5
  )
  expect_true(all(is.finite(gauss$Beta)))
  expect_equal(nrow(gauss$fit), length(lambda))

  binomial <- scissor_binomial_net_fit_cpp(
    x = x,
    y = y_bin,
    omega = omega,
    alpha = 0.7,
    lambda = lambda,
    nlambda = length(lambda),
    foldid = NULL,
    inzero = FALSE,
    isd = FALSE,
    thresh = 1e-6,
    maxit = 200L,
    threshP = 1e-5
  )
  expect_true(all(is.finite(binomial$Beta)))
  expect_equal(nrow(binomial$fit), length(lambda))

  foldid <- rep(seq_len(4L), length.out = nrow(x))
  signs <- rep(c(1L, -1L), length.out = ncol(x))
  expect_identical(OmegaSC(omega, signs), OmegaC(as.matrix(omega), signs))
  for (fit in list(
    scissor_gaussian_net_fit_cpp,
    scissor_binomial_net_fit_cpp
  )) {
    y <- if (identical(fit, scissor_binomial_net_fit_cpp)) y_bin else y_gauss
    before <- omega
    out <- fit(
      x,
      y,
      omega,
      alpha = 0.7,
      lambda = lambda,
      foldid = foldid,
      inzero = FALSE
    )
    expect_identical(omega, before)
    expect_identical(out$fit$lambda, lambda)
    expect_true(all(is.finite(out$Beta)))
  }

  balanced_folds <- rep(rep(seq_len(4L), each = 2L), length.out = nrow(x))
  for (n in c(48L, 104L, 120L)) {
    rows <- seq_len(n)
    trimmed <- scissor_binomial_net_fit_cpp(
      x[rows, , drop = FALSE],
      y_bin[rows],
      omega,
      alpha = 0.7,
      lambda = c(100, 50, 20),
      foldid = balanced_folds[rows],
      inzero = TRUE
    )
    expect_equal(trimmed$fit0$cvm, 2 * log(2), tolerance = 1e-14)
    expect_true(all(trimmed$Beta0 == 0))
  }
})

test_that("Scissor status-difference range matches legacy row-wise extrema", {
  means <- rbind(
    FeatureA = c(0.2, 0.7, 0.4),
    FeatureB = c(NA_real_, 0.5, 0.5),
    FeatureC = c(NA_real_, NA_real_, NA_real_)
  )
  legacy <- suppressWarnings(apply(
    means,
    1L,
    function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE)
  ))

  expect_identical(scissor_feature_group_range(means), legacy)
})

test_that("Scissor Cox accepts one survival row per bulk sample", {
  data("panc8_sub", package = "scop")
  bulk <- matrix(
    1:12,
    nrow = 2L,
    dimnames = list(
      c("gene_not_in_pancreas_1", "gene_not_in_pancreas_2"),
      paste0("S", 1:6)
    )
  )
  phenotype <- cbind(time = 1:6, status = rep(0:1, 3))

  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    .package = "scop"
  )
  expect_error(
    RunScissor(panc8_sub, bulk, phenotype, family = "cox", verbose = FALSE),
    "There are no common genes"
  )
  expect_error(
    RunScissor(
      panc8_sub,
      bulk,
      phenotype[-1L, ],
      family = "cox",
      verbose = FALSE
    ),
    "one observation per bulk sample"
  )
})
