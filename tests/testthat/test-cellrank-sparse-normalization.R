test_that("sparse GPCCA inserts and normalizes self edges in existing column order", {
  n <- 80L
  q <- seq_len(n - 2L)
  input <- diag(n)
  input[cbind(q, q)] <- rep(c(0, 0.002, 0.07, 0.2), length.out = length(q))
  input[cbind(q, c(q[-1L], q[1L]))] <- 0.25
  input[q, n - 1L] <- 0.68 * q / (n - 1L)
  input[q, n] <- 0.68 - input[q, n - 1L]
  input[5L, 5L] <- NA_real_
  input[6L, 7L] <- -Inf
  input[8L, 7L] <- -0.02
  input[9L, 1L] <- 0.07
  input[60L, 12L] <- 0.13
  input[70L, 75L] <- 1e-310
  ij <- rbind(which(input != 0 | !is.finite(input), arr.ind = TRUE), c(1L, 8L))
  transition <- Matrix::sparseMatrix(
    i = ij[, 1L], j = ij[, 2L], x = input[ij], dims = c(n, n)
  )
  expected <- input
  expected[!is.finite(expected) | expected <= 0] <- 0
  diag(expected) <- pmax(diag(expected), 0.01)
  denominator <- numeric(n)
  for (j in seq_len(n)) denominator <- denominator + expected[, j]
  expected <- expected / denominator

  fit <- cellrank_gpcca_cpp(
    transition, n_states = 2L, n_cells_terminal = 1L,
    preserve_kernel = FALSE, krylov = TRUE
  )
  expect_s4_class(fit$transition_matrix, "dgCMatrix")
  expect_identical(as.matrix(fit$transition_matrix), expected, num.eq = FALSE)
  expect_identical(fit$transition_matrix@i, Matrix::Matrix(expected, sparse = TRUE)@i)
  expect_identical(fit$transition_matrix@p, Matrix::Matrix(expected, sparse = TRUE)@p)
})
