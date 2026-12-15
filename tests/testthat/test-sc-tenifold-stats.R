test_that("shifted sums agree with split column reductions", {
  skip_if(!isTRUE(.Machine$sizeof.longdouble > 8L))
  for (n in c(5L, 9L, 40L)) {
    z <- abs(sin(outer(seq_len(n), seq_len(9L))))^2
    d <- rev(seq_len(n))
    origin <- rep.int(2, ncol(z))
    tau <- -seq_len(ncol(z)) / 17
    active <- c(2L, 6L, 9L, 3L)
    gaps <- outer(d, origin[active], "-") - rep(tau[active], each = n)
    terms <- z[, active, drop = FALSE] / gaps
    slopes <- terms / gaps
    for (split in c(1L, n %/% 2L, n - 1L)) {
      above <- seq_len(split)
      below <- seq.int(split + 1L, n)
      actual <- tenifold_shifted_sums_cpp(z, d, origin, tau, active, split)
      expected <- list(colSums(terms[above, , drop = FALSE]),
                       colSums(slopes[above, , drop = FALSE]),
                       colSums(terms[below, , drop = FALSE]),
                       colSums(slopes[below, , drop = FALSE]))
      expect_identical(actual, expected)
    }
  }
})

test_that("scoped tensor contractions retain non-finite dense semantics", {
  skip_if_not_installed("scTenifoldNet")
  skip_if(!identical(R.version$arch, "x86_64") ||
            !grepl("linux", R.version$os, fixed = TRUE) ||
            !isTRUE(.Machine$sizeof.longdouble > 8L) ||
            as.character(utils::packageVersion("scTenifoldNet")) != "1.4.3")
  fit <- get_namespace_fun("scTenifoldNet", "scTenifoldNet")
  tuned <- sc_tenifold_scope(fit)
  skip_if(identical(environment(fit), environment(tuned)))
  cp <- environment(environment(tuned)$cpDecomposition)
  x <- matrix(0, 8L, 8L)
  x[1L, 3L] <- 0.5
  x[4L, 7L] <- -0.75
  sparse <- cp$tenifold_sparse_slice(x)
  y <- cbind(sin(seq_len(8L)), cos(seq_len(8L)))
  expect_identical(cp$`%*%`(sparse, y), x %*% y)
  expect_identical(cp$crossprod(sparse, y), crossprod(x, y))
  y[4L, 1L] <- Inf
  expect_identical(cp$`%*%`(sparse, y), x %*% y)
  expect_identical(cp$crossprod(sparse, y), crossprod(x, y))
})
