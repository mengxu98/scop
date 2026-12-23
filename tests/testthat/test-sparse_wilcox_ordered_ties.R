test_that("sparse Wilcoxon keeps zero, signed values and ties in rank order", {
  native <- getFromNamespace("wilcox_rank_sum_sparse", "scop")
  values <- rbind(
    mixed = c(-4, -4, -1, 0, 0, -0, 0, 1, 1, 1),
    negative = c(-3, -3, -1, -1, 0, -2, -2, -2, 0, -2),
    invalid = c(0, 0, NA, NaN, -Inf, Inf, 0, 1, 2, 2),
    unsigned = c(0, 1, 0, 2, 0, 3, 0, 2, 0, 1),
    boundary = c(
      0.2,
      0.2 + .Machine$double.eps,
      0.2,
      0.2,
      0,
      0.2,
      0.2 - .Machine$double.eps,
      0.2,
      0.2,
      1
    ),
    all_zero = rep(0, 10)
  )
  positions <- which(is.na(values) | values != 0, arr.ind = TRUE)
  positions <- rbind(positions, c(1L, 4L), c(1L, 6L))
  x <- Matrix::sparseMatrix(
    i = positions[, 1L],
    j = positions[, 2L],
    x = values[positions],
    dims = dim(values),
    dimnames = dimnames(values)
  )
  expect_true(any(x@x == 0, na.rm = TRUE))

  for (cut in c(-Inf, -2, 0, 0.2, Inf)) {
    effective <- values
    effective[!is.finite(effective) | effective <= cut] <- 0
    for (n1 in c(1L, 5L, 7L)) {
      reference <- apply(effective, 1L, function(row) {
        if (length(unique(row)) == 1L) {
          return(1)
        }
        left <- seq_len(n1)
        stats::wilcox.test(row[left], row[-left], exact = FALSE)$p.value
      })
      expect_equal(native(x, n1, cut, 1L), unname(reference), tolerance = 1e-15)
    }
  }
})

test_that("shared sparse ranks match one group at a time", {
  x <- Matrix::Matrix(
    matrix(
      c(
        0,
        0,
        2,
        1,
        1,
        0,
        3,
        3,
        2,
        2,
        0,
        0,
        2,
        1,
        1,
        1,
        0,
        4,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0
      ),
      nrow = 3,
      byrow = TRUE
    ),
    sparse = TRUE
  )
  group <- rep(1:3, 3)
  for (ref in 0:2) {
    expected <- vapply(
      1:3,
      function(g) {
        cells <- c(which(group == g), which(group != g))
        wilcox_rank_sum_sparse(x[, cells, drop = FALSE], 3L, 0, 1L, ref)
      },
      numeric(nrow(x))
    )
    expect_identical(
      wilcox_rank_sum_by_group_sparse(Matrix::t(x), group, 3L, ref),
      expected
    )
  }
})

test_that("pooled Wilcoxon ranks preserve oriented contrasts with selected genes", {
  sizes <- c(61L, 73L, 33L)
  groups <- rep(seq_along(sizes), sizes)
  values <- outer(seq_len(8L), seq_along(groups), function(i, j) (i * j) %% 11)
  values[2L, groups == 2L] <- 0
  values[4L, ] <- 1
  values[5L, seq(3L, ncol(values), by = 7L)] <- NA_real_
  x <- Matrix::Matrix(values, sparse = TRUE)
  pairs <- rbind(c(1L, 2L, 3L, 2L), c(2L, 3L, 1L, 1L))
  features <- list(c(8L, 1L, 4L), c(5L, 1L, 2L), c(1L, 3L, 7L), integer())
  for (reference in c(1L, 2L)) {
    expected <- lapply(seq_len(ncol(pairs)), function(i) {
      first <- which(groups == pairs[1L, i])
      second <- which(groups == pairs[2L, i])
      run_sparse_wilcox(
        x[features[[i]], c(first, second), drop = FALSE],
        length(first),
        cores = 1L,
        reference = reference
      )
    })
    expect_identical(
      wilcox_rank_sum_by_pair_sparse(
        Matrix::t(x),
        groups,
        length(sizes),
        pairs,
        features,
        reference
      ),
      expected
    )
  }
})
