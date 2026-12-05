test_that("BayesPrism preserves the multinomial size for every mixture entry", {
  phi <- rbind(c(0.3, 0.2, 0.4, 0.1), c(0.1, 0.4, 0.2, 0.3))
  mixture <- rbind(c(0.99, 4.75, 9.99, 0), c(3.25, 1.99, 0.5, 5))
  sizes <- matrix(
    vapply(mixture, function(x) stats::rmultinom(1, x, 1)[1L], integer(1)),
    nrow = nrow(mixture)
  )
  initial <- bayesprism_gibbs_initial_cpp(mixture, phi, 2:5)
  expect_equal(apply(initial$Z, c(1, 2), sum), sizes)
  expect_identical(initial, bayesprism_gibbs_initial_cpp(sizes, phi, 2:5))
  expect_identical(
    bayesprism_gibbs_final_cpp(mixture, phi, 2:5),
    bayesprism_gibbs_final_cpp(sizes, phi, 2:5)
  )
})

test_that("BayesPrism rejects invalid multinomial sizes before sampling", {
  largest <- as.double(.Machine$integer.max)
  at_limit <- bayesprism_gibbs_initial_cpp(matrix(largest + 0.5), matrix(1), 1L)
  expect_identical(as.numeric(at_limit$Z), largest)
  for (x in c(NA_real_, Inf, -1, as.double(.Machine$integer.max) + 1)) {
    expect_error(
      bayesprism_gibbs_initial_cpp(matrix(x), matrix(1), 1L),
      "multinomial size range"
    )
  }
})
