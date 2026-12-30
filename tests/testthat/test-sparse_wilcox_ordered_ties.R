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

test_that("disk Wilcoxon selects the same tail calculation as Seurat", {
  limit <- floor(sqrt(.Machine$integer.max))
  base_ref <- RunDEtestBaseWilcoxReference()
  expect_identical(RunDEtestDiskWilcoxReference(limit + 1), base_ref)
  if (
    !isTRUE(thisutils::check_r("limma", install = FALSE, verbose = FALSE)[[
      "limma"
    ]])
  ) {
    expect_identical(RunDEtestDiskWilcoxReference(limit), base_ref)
    return(invisible(NULL))
  }
  expect_identical(RunDEtestDiskWilcoxReference(limit), 0L)
  x <- rbind(
    positive = c(rep(4, 64), rep(0, 64)),
    negative = c(rep(0, 64), rep(4, 64)),
    mixed = rep(0:3, 32)
  )
  colnames(x) <- paste0("cell", seq_len(ncol(x)))
  dm <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    withr::local_tempfile()
  )
  for (n in c(32L, 64L)) {
    j <- seq_len(n)
    keep <- c(j, j + 64L)
    expected <- apply(x[, keep], 1L, function(z) {
      min(1, 2 * min(limma::rankSumTestWithCorrelation(j, z)))
    })
    observed <- thismatrix::disk_wilcox_markers(
      dm[, keep],
      groups = rep(1:2, each = n),
      reference = RunDEtestDiskWilcoxReference(length(keep))
    )[, 1L]
    expect_true(all(observed > 0))
    expect_equal(unname(observed / expected), rep(1, 3L), tolerance = 1e-13)
  }
})

test_that("asymptotic tails retain order and adjust before rounding", {
  x <- Matrix::Matrix(rbind(pos = 65:128, neg = 1:64), sparse = TRUE)
  x <- cbind(x, x[2:1, ])
  p <- run_sparse_wilcox(x, 64L, reference = 2L)
  expect_identical(p[[1]], p[[2]])
  expect_equal(p[[1]] / 1.712830291740484e-22, 1, tolerance = 1e-12)
  p <- c(a = -748, b = -749, c = 0.2)
  fc <- data.frame(pct.1 = c(1, 0.9, 1), pct.2 = 0, row.names = names(p))
  z <- RunDEtestSparseWilcoxResult(p, fc, 100L)
  expect_identical(rownames(z), c("b", "a", "c"))
  expect_identical(z$p_val, c(0, 0, 0.2))
  expect_identical(z$p_val_adj[1:2], exp(c(-749, -748) + log(100)))
  expect_true(all(marker_adjust(p, "BH", 100L) > 0))
})

test_that("presto v1 ranks agree across sparse paths for rounded terminal ties", {
  x <- methods::as(
    rbind(c(1, 1 + 1e-9, 0, 0, 0, 1), c(1, 1, 2, 2, 0, 0)),
    "dgCMatrix"
  )
  x@x[1L] <- 0
  labels <- rep(1:2, each = 3L)
  for (ref in c(4L, 14L)) {
    expected <- wilcox_rank_sum_filtered_csc_cpp(x, labels, 2L, 1:2, ref)
    expect_identical(
      wilcox_rank_sum_by_group_sparse(Matrix::t(x), labels, 2L, ref),
      expected
    )
    expect_identical(wilcox_rank_sum_sparse(x, 3L, 0, 1L, ref), expected[, 1L])
  }
})

test_that("underflow correction respects each multiplicity method and missing tests", {
  p <- c(NA_real_, -747, -750, 0.001, 1)
  for (method in stats::p.adjust.methods) {
    actual <- marker_adjust(p, method, n = 100L)
    scaled <- stats::p.adjust(
      c(NA_real_, exp(-47), exp(-50), 1, 1),
      method,
      n = 100L
    )
    expect_equal(actual[2:3] / 2^-1074, scaled[2:3] * exp(-700) / 2^-1074)
    expect_identical(
      actual[c(1, 4, 5)],
      stats::p.adjust(c(NA, 0, 0, 0.001, 1), method, n = 100L)[c(1, 4, 5)]
    )
    expect_identical(
      marker_adjust(c(NA, 0.01, 1), method),
      stats::p.adjust(c(NA, 0.01, 1), method)
    )
  }
})
