test_that("bounded projection preserves native curve ties, arc length, and endpoint stretch", {
  skip_if_not_installed("princurve")
  withr::local_seed(816L)
  for (n in c(17L, 150L, 300L, 701L)) {
    curve <- cbind(cumsum(rnorm(n)), cumsum(rnorm(n)))
    curve[2:5, ] <- curve[1L, ]
    curve[7:10, ] <- curve[6L, ]
    xy <- rbind(curve[1:6, ], matrix(rnorm(100L, sd = sqrt(n)), ncol = 2L))
    rownames(xy) <- paste0("c", seq_len(nrow(xy)))
    colnames(xy) <- c("x", "y")
    for (stretch in c(0, 0.25, 2)) {
      observed <- slingshot_project_cpp(xy, curve, stretch)
      skip_if(is.null(observed), "Requires the ordered Linux projection backend")
      reference <- princurve::project_to_curve(xy, curve, stretch = stretch)
      expect_identical(observed, reference)
    }
  }
})

test_that("unusual projection inputs fall back to the original backend", {
  lines <- cbind(seq_len(40L), seq_len(40L)) * 1.0
  expect_null(slingshot_project_cpp(cbind(lines, 0), cbind(lines, 0), 2))
  expect_null(slingshot_project_cpp(lines, lines, -1))
  expect_null(slingshot_project_cpp(lines, matrix(0.0, 100L, 2L), 2))
  lines[2L, 2L] <- NA_real_
  expect_null(slingshot_project_cpp(lines, lines, 2))
})
