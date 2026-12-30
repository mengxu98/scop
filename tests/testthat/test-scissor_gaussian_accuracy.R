test_that("Gaussian Scissor solves the network objective on unscaled predictors", {
  set.seed(711)
  x <- sweep(matrix(rnorm(350), 50), 2, c(0, .001, .1, 1, 2, 4, .25), "*")
  y <- x[, 3] + x[, 4] - x[, 5] / 4 + rnorm(50)
  graph <- methods::as(
    Matrix::Matrix(matrix(1, 7, 7) - diag(7), sparse = TRUE),
    "generalMatrix"
  )
  laplacian <- diag(7) - as.matrix(graph) / 6
  centered <- scale(x, scale = FALSE)
  response <- y - mean(y)
  lambda <- c(.6, .18, .01)
  for (alpha in c(0, .2, .8)) {
    fit <- scissor_gaussian_net_fit_cpp(
      x,
      y,
      graph,
      alpha,
      lambda,
      thresh = 1e-11
    )
    expect_true(all(fit$flag == 0))
    for (k in seq_along(lambda)) {
      b <- fit$Beta[, k]
      residual <- response - drop(centered %*% b)
      gradient <- drop(
        -crossprod(centered, residual) /
          nrow(x) +
          lambda[k] * (1 - alpha) * laplacian %*% b
      )
      violation <- ifelse(
        b == 0,
        pmax(0, abs(gradient) - lambda[k] * alpha),
        abs(gradient + sign(b) * lambda[k] * alpha)
      )
      expect_lt(max(violation), 1e-10)
      expect_equal(
        fit$fit$rsq[k],
        1 - sum(residual^2) / sum(response^2),
        tolerance = 1e-13
      )
      if (!alpha) {
        reference <- solve(
          crossprod(centered) + nrow(x) * lambda[k] * laplacian,
          crossprod(centered, response)
        )
        expect_equal(b, drop(reference), tolerance = 1e-9)
      }
    }
  }
})

test_that("Gaussian Scissor CV evaluates the same path as fitting each training set", {
  set.seed(309)
  x <- matrix(rnorm(30 * 6), 30)
  x[, 1] <- 5
  y <- x[, 3] + rnorm(30)
  g <- methods::as(
    Matrix::Matrix(matrix(1, 6, 6) - diag(6), sparse = TRUE),
    "generalMatrix"
  )
  ids <- rep(1:4, length.out = nrow(x))
  penalty <- c(.8, .3, .045, .015)
  run <- function(a, b, foldid = NULL, trim = FALSE) {
    scissor_gaussian_net_fit_cpp(
      a,
      b,
      g,
      .33,
      penalty,
      foldid = foldid,
      inzero = trim
    )
  }
  cv <- run(x, y, ids)
  full <- run(x, y)
  errors <- lapply(1:4, function(k) {
    train <- ids != k
    fit <- run(x[train, ], y[train])
    test <- sweep(x[!train, ], 2, colMeans(x[train, ]), "-")
    colSums((y[!train] - mean(y[train]) - test %*% fit$Beta)^2)
  })
  scores <- Reduce("+", errors) / nrow(x)
  expect_equal(cv$fit$cvm, scores, tolerance = 1e-13)
  expect_identical(cv$Beta, full$Beta[, which.min(scores)])
  expect_identical(cv$Beta, run(x, y, ids, TRUE)$Beta)
  expect_error(run(x, y, ids[-1]), "fold")
  expect_error(run(x, y, ids * 2L), "fold")
  expect_error(run(x, y, replace(ids, 1, NA_integer_)), "fold")
  expect_true(all(is.na(run(x, rep(1, 30))$fit$rsq)))
})

test_that("Binomial Scissor rejects unsafe folds before fitting", {
  x <- matrix(seq_len(18), 6)
  y <- rep(0:1, 3)
  g <- methods::as(
    Matrix::Matrix(matrix(1, 3, 3) - diag(3), sparse = TRUE),
    "generalMatrix"
  )
  fit <- function(ids) scissor_binomial_net_fit_cpp(x, y, g, .5, foldid = ids)
  expect_error(fit(c(0L, 1:5)), "fold")
  expect_error(fit(c(NA_integer_, 1:5)), "fold")
  expect_error(fit(c(.Machine$integer.max, 1:5)), "fold")
  expect_error(fit(1:4), "fold")
  expect_error(fit(c(1:4, 6L, 6L)), "fold")
})

test_that("Scissor trim evaluates the right neighbor at the first penalty", {
  graph <- methods::as(
    Matrix::Matrix(matrix(1, 8, 8) - diag(8), sparse = TRUE),
    "generalMatrix"
  )
  for (family in c("gaussian", "binomial")) {
    set.seed(2)
    x <- matrix(rnorm(320), 40)
    gaussian <- family == "gaussian"
    y <- if (gaussian) x[, 1] / 2 + rnorm(40) else rep(0:1, 20)
    grid <- if (gaussian) c(.24, .06) else c(.12, .035)
    fit <- if (gaussian) {
      scissor_gaussian_net_fit_cpp
    } else {
      scissor_binomial_net_fit_cpp
    }
    evaluate <- function(lambda) {
      fit(
        x,
        y,
        graph,
        .6,
        lambda = lambda,
        foldid = rep(1:5, 8),
        inzero = TRUE,
        thresh = if (gaussian) 1e-10 else 1e-18
      )
    }
    result <- evaluate(grid)
    left <- evaluate(grid[1])
    right <- evaluate(grid[2])
    expect_true(all(result$flag == 0L))
    expect_identical(result$lambda.min, grid[1])
    expect_lt(right$fit0$cvm, left$fit0$cvm)
    expect_identical(result$lambda.opt, grid[2])
    expect_equal(result$fit0$cvm, right$fit0$cvm, tolerance = 1e-9)
    expect_identical(
      result$fit0$nzero,
      sum(utils::tail(result$Beta0, ncol(x)) != 0)
    )
  }
})

test_that("Gaussian trimming retains every coefficient when all are selected", {
  set.seed(22)
  x <- matrix(rnorm(200), 100)
  y <- drop(x %*% c(1, 2)) + rnorm(100, sd = .01)
  graph <- methods::as(
    Matrix::Matrix(matrix(c(0, 1, 1, 0), 2), sparse = TRUE),
    "generalMatrix"
  )
  fit <- scissor_gaussian_net_fit_cpp(
    x,
    y,
    graph,
    .6,
    lambda = .001,
    foldid = rep(1:5, 20),
    inzero = TRUE,
    thresh = 1e-10
  )
  expect_identical(fit$fit0$nzero, 2L)
  expect_identical(fit$Beta0, fit$Beta)
  expect_equal(fit$fit0$cvm, fit$fit$cvm, tolerance = 1e-13)
})

test_that("Binomial Scissor excludes the intercept even when it is exactly zero", {
  graph <- methods::as(
    Matrix::Matrix(matrix(c(0, 1, 1, 0), 2), sparse = TRUE),
    "generalMatrix"
  )
  x <- cbind(rep(c(-1, 1), 20), rep(c(-1, -1, 1, 1), 10))
  y <- rep(0:1, 20)
  fit <- function(ids) {
    scissor_binomial_net_fit_cpp(x, y, graph, 1, c(.4, .1, .01), foldid = ids)
  }
  plain <- fit(NULL)
  cv <- fit(rep(1:5, 8))
  expect_equal(
    plain$Beta[2, ],
    stats::qlogis(1 - c(.4, .1, .01)),
    tolerance = 1e-7
  )
  expect_identical(plain$fit$nzero, rep(1L, 3))
  expect_identical(cv$fit$nzero, plain$fit$nzero)
  expect_identical(cv$fit0$nzero, 1L)
})

test_that("Gaussian Scissor parallel CV evaluates the same path as fitting each training set", {
  set.seed(309)
  x <- matrix(rnorm(30 * 70), 30)
  x[, 1] <- 5
  y <- x[, 3] + rnorm(30)
  g <- methods::as(
    Matrix::Matrix(matrix(1, 70, 70) - diag(70), sparse = TRUE),
    "generalMatrix"
  )
  ids <- rep(1:4, length.out = nrow(x))
  penalty <- c(.8, .3, .045, .015)
  run <- function(a, b, foldid = NULL, trim = FALSE) {
    scissor_gaussian_net_fit_cpp(
      a,
      b,
      g,
      .33,
      penalty,
      foldid = foldid,
      inzero = trim
    )
  }
  cv <- run(x, y, ids)
  full <- run(x, y)
  errors <- lapply(1:4, function(k) {
    train <- ids != k
    fit <- run(x[train, ], y[train])
    test <- sweep(x[!train, ], 2, colMeans(x[train, ]), "-")
    colSums((y[!train] - mean(y[train]) - test %*% fit$Beta)^2)
  })
  scores <- Reduce("+", errors) / nrow(x)
  expect_equal(cv$fit$cvm, scores, tolerance = 1e-13)
  expect_identical(cv$Beta, full$Beta[, which.min(scores)])
  expect_identical(cv$Beta, run(x, y, ids, TRUE)$Beta)
})
