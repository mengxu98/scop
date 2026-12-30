test_that("Waddington-OT recovers representable mass when the initial kernel underflows", {
  for (value in c(800, 1500)) {
    expect_warning(
      fit <- cellrank_wot_transport_cpp(
        matrix(value, 4, 5),
        rep(1, 4),
        growth_iters = 1L
      ),
      "recovered from numerical overflow"
    )
    reference <- exp(-value / (1 + 50 + .05))
    expect_lt(max(abs(fit$plan * 5 / reference - 1)), 1e-9)
    expect_lt(max(abs(fit$growth[, 2] / reference - 1)), 1e-9)
  }
})

test_that("Waddington-OT handles a shared cost offset with nonuniform growth", {
  cost <- outer(1:4, 1:5, function(i, j) (i - j)^2 / 10)
  growth <- c(.8, 1, 1.2, 1.5)
  run <- function(offset, ...) {
    cellrank_wot_transport_cpp(cost + offset, growth, 1L, ...)
  }
  expect_warning(a <- run(800), "recovered from numerical overflow")
  expect_warning(b <- run(1000), "recovered from numerical overflow")
  expect_lt(max(abs(b$plan / a$plan / exp(-200 / 51.05) - 1)), 1e-9)
  expect_error(run(800, fixed = TRUE), "Overflow")
  expect_error(suppressWarnings(run(800, max_iter = 1L)), "Overflow")
  expect_error(run(0, epsilon = Inf), "Invalid")
})
