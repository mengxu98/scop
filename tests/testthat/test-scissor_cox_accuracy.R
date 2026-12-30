test_that("Cox Scissor reports the actual penalty and solves the graph objective", {
  set.seed(112)
  x <- matrix(rnorm(300), 60, 5)
  y <- cbind(
    time = exp(rnorm(60) - x[, 1] - x[, 3] / 2),
    status = rep(c(1, 1, 0), 20)
  )
  g <- Matrix::sparseMatrix(
    i = c(1, 2, 2, 3, 4, 5),
    j = c(2, 1, 3, 2, 5, 4),
    x = 1
  )
  fit <- function(a, graph, ...) {
    scissor_fit_cox(a, y, graph, alpha = .5, thresh = 1e-11, ...)
  }
  score <- function(b) {
    eta <- drop(x %*% b)
    Reduce(
      "+",
      lapply(which(y[, 2] == 1), function(i) {
        at_risk <- y[, 1] >= y[i, 1]
        w <- exp(eta[at_risk] - max(eta[at_risk]))
        x[i, ] - drop(crossprod(w, x[at_risk, , drop = FALSE])) / sum(w)
      })
    ) /
      nrow(x)
  }
  path <- fit(x, g, nlambda = 8)
  lambda <- path$fit$lambda
  expect_equal(lambda[1], 2 * max(abs(score(numeric(5)))), tolerance = 1e-13)
  expect_identical(path$Beta, fit(x, g, lambda = lambda)$Beta)
  idx <- c(5, 1, 3, 2, 4)
  perm <- fit(x[, idx], g[idx, idx], lambda = lambda)
  expect_lt(max(abs(perm$Beta - path$Beta[idx, ])), 1e-9)
  d <- Matrix::Diagonal(x = 1 / sqrt(Matrix::rowSums(g)))
  for (j in seq_along(lambda)) {
    b <- as.numeric(path$Beta[, j])
    l <- lambda[j] / 2
    grad <- score(b) - l * (b - as.numeric(d %*% g %*% d %*% b))
    expect_lt(
      max(ifelse(b == 0, pmax(0, abs(grad) - l), abs(grad - l * sign(b)))),
      1e-10
    )
  }
  cv <- fit(x, g, lambda = lambda, foldid = rep(1:5, 12), inzero = FALSE)
  expect_identical(cv$Beta, path$Beta[, which.min(cv$fit$cvm)])
  expect_error(fit(x, g, foldid = rep(1:3, 20)), "observed event")
  expect_error(fit(x, g, foldid = rep(0:2, 20)), "fold")
  expect_error(fit(x, g[1:4, 1:4]), "graph node")
})

test_that("Cox cross-validation handles tied times and censored observations", {
  set.seed(12)
  x <- matrix(rnorm(400), 50, 8)
  status <- sample(rep(c(0, 1), 25))
  y <- cbind(time = sample(1:9, 50, TRUE), status = status)
  g <- methods::as(
    Matrix::Matrix(matrix(1, 8, 8) - diag(8), sparse = TRUE),
    "generalMatrix"
  )
  ids <- rep(1:5, 10)
  ll <- function(z, y, b) {
    eta <- drop(z %*% b)
    sum(vapply(
      which(y[, 2] == 1),
      function(i) {
        risk <- eta[y[, 1] >= y[i, 1]]
        eta[i] - max(risk) - log(sum(exp(risk - max(risk))))
      },
      numeric(1)
    ))
  }
  fit <- function(x, y, ids = NULL) {
    scissor_fit_cox(
      x,
      y,
      g,
      .5,
      lambda = c(.5, .1, .02),
      foldid = ids,
      inzero = FALSE,
      thresh = 1e-10
    )
  }
  cv <- fit(x, y, ids)
  loss <- Reduce(
    "+",
    lapply(1:5, function(i) {
      w <- ids != i
      path <- as.matrix(fit(x[w, ], y[w, ])$Beta)
      apply(path, 2, function(u) ll(x[w, ], y[w, ], u) - ll(x, y, u))
    })
  ) /
    sum(status)
  expect_equal(cv$fit$cvm, loss, tolerance = 1e-13)
  expect_identical(cv$lambda.min, cv$fit$lambda[which.min(loss)])
})

test_that("Single-predictor Cox trimming preserves the fold dimension", {
  set.seed(12)
  x <- matrix(rnorm(60), 60)
  y <- cbind(time = exp(rnorm(60) - x[, 1]), status = rep(1, 60))
  g <- Matrix::sparseMatrix(
    i = integer(),
    j = integer(),
    x = numeric(),
    dims = c(1, 1)
  )
  fit <- function(trim) {
    scissor_fit_cox(
      x,
      y,
      g,
      alpha = .5,
      nlambda = 10,
      foldid = rep(1:5, 12),
      inzero = trim
    )
  }
  plain <- fit(FALSE)
  trimmed <- fit(TRUE)
  expect_identical(trimmed$Beta, plain$Beta)
  expect_identical(trimmed$fit, plain$fit)
  expect_length(trimmed$Beta0, 1L)
  expect_equal(trimmed$fit0$nzero, sum(trimmed$Beta0 != 0))
})
