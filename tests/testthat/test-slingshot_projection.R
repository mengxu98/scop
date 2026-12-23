test_that("bounded projection preserves native curve ties, arc length, and endpoint stretch", {
  skip_if_not_installed("princurve")
  withr::local_seed(816L)
  for (d in c(2L, 3L, 15L)) {
    for (n in c(17L, 150L, 300L)) {
      curve <- apply(matrix(rnorm(n * d), n, d), 2L, cumsum)
      curve[2:5, ] <- matrix(rep(curve[1L, ], each = 4L), 4L, d)
      curve[7:10, ] <- matrix(rep(curve[6L, ], each = 4L), 4L, d)
      xy <- rbind(
        curve[1:6, , drop = FALSE],
        matrix(rnorm(60L * d, sd = sqrt(n)), ncol = d)
      )
      rownames(xy) <- paste0("c", seq_len(nrow(xy)))
      colnames(xy) <- paste0("D", seq_len(d))
      for (stretch in c(0, 0.25, 2)) {
        observed <- slingshot_project_cpp(xy, curve, stretch)
        skip_if(is.null(observed), "Requires the ordered projection backend")
        reference <- princurve::project_to_curve(xy, curve, stretch = stretch)
        for (field in c("s", "lambda", "dist_ind", "dist")) {
          expect_equal(
            observed[[field]],
            reference[[field]],
            tolerance = 64 * .Machine$double.eps
          )
        }
        expect_equal(
          unname(observed$lambda[observed$ord]),
          unname(reference$lambda[reference$ord]),
          tolerance = 64 * .Machine$double.eps
        )
        expect_true(setequal(observed$ord, reference$ord))
      }
    }
  }
})

test_that("unusual projection inputs fall back to the original backend", {
  lines <- cbind(seq_len(40L), seq_len(40L)) * 1.0
  expect_null(slingshot_project_cpp(
    matrix(lines[, 1L], ncol = 1L),
    matrix(lines[, 1L], ncol = 1L),
    2
  ))
  expect_null(slingshot_project_cpp(
    matrix(0.0, 40L, 33L),
    matrix(0.0, 40L, 33L),
    2
  ))
  expect_null(slingshot_project_cpp(lines, lines, -1))
  expect_null(slingshot_project_cpp(lines, matrix(0.0, 100L, 2L), 2))
  lines[2L, 2L] <- NA_real_
  expect_null(slingshot_project_cpp(lines, lines, 2))
})

test_that("grouped spline moments preserve stats fits on repeated pseudotime", {
  withr::local_seed(50232L)
  for (i in seq_len(30L)) {
    x <- sample(runif(32L), 1500L, replace = TRUE)
    if (i %% 2L == 0L) {
      x <- sort(x)
    }
    y <- rnorm(length(x))
    w <- if (i %% 3L == 0L) {
      NULL
    } else {
      sample(c(0, 1e-5, 1, 2), length(x), replace = TRUE)
    }
    ordinary <- stats::smooth.spline(x, y, w, df = 5, keep.data = FALSE)
    fitter <- slingshot_fast_spline()
    fast <- fitter(x, y, w, df = 5, keep.data = FALSE)
    ordinary$call <- fast$call <- NULL
    expect_true(identical(ordinary, fast, num.eq = FALSE, single.NA = FALSE))
  }
  expect_null(slingshot_spline_bins_cpp(NA_real_, 1, 1L, 1L))
})
