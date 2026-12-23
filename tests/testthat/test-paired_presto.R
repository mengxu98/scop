test_that("shared sparse ranks preserve Presto two-sided ties and nested feature selections", {
  withr::local_seed(821L)
  groups <- rep.int(1:4, times = c(61L, 40L, 73L, 53L))
  m <- matrix(
    sample(c(rep(0, 15L), 1:8), 81L * length(groups), replace = TRUE),
    81L
  )
  m[1L, ] <- 0
  m[2L, ] <- 2
  m <- Matrix::Matrix(m, sparse = TRUE)
  pairs <- utils::combn(4L, 2L)
  wanted <- lapply(seq_len(ncol(pairs)), function(i) {
    c(1L, 2L, sample(3:81, 32L))
  })
  p <- wilcox_rank_sum_by_pair_sparse(
    Matrix::t(m),
    groups,
    4L,
    pairs,
    wanted,
    reference = 3L
  )
  skip_if(!length(p), "Presto arithmetic is not available with this compiler")
  ref <- lapply(seq_len(ncol(pairs)), function(i) {
    k <- pairs[, i]
    keep <- groups %in% k
    in_first <- groups[keep] == k[1L]
    ab <- sum(in_first) * sum(!in_first)
    n <- length(in_first)
    vapply(
      wanted[[i]],
      function(g) {
        vals <- as.numeric(m[g, keep])
        tvals <- as.numeric(table(vals))
        u <- sum(rank(vals)[in_first]) - sum(in_first) * (sum(in_first) + 1) / 2
        v <- u - .5 * ab
        v <- v - sign(v) * .5
        tie_factor <- ((n^3 - n) - sum(tvals^3 - tvals)) *
          (1 / (12 * (n^2 - n)))
        z <- v / sqrt(ab * tie_factor)
        if (!is.finite(z)) {
          z <- 0
        }
        2 * stats::pnorm(-abs(z))
      },
      numeric(1)
    )
  })
  expect_true(identical(p, ref, num.eq = FALSE))
  m[2L, 2L] <- -1
  expect_length(
    wilcox_rank_sum_by_pair_sparse(
      Matrix::t(m),
      groups,
      4L,
      pairs,
      wanted,
      reference = 3L
    ),
    0L
  )
})
