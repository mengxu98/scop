test_that("empirical GSVA matches the complete sparse background for reordered views", {
  set.seed(510)
  x <- methods::as(
    matrix(sample(c(0, 0, 1:6, 17, 300), 63 * 106, TRUE), 63),
    "dgCMatrix"
  )
  dimnames(x) <- list(paste0("g", 1:63), paste0("c", 1:106))
  x[1, ] <- 0
  x[2, ] <- 2
  x[, 8] <- 0
  path <- tempfile()
  scratch <- tempfile()
  dir.create(scratch)
  on.exit(unlink(c(path, scratch), recursive = TRUE))
  dm <- thismatrix::write_disk_matrix(x, path, block_cols = 13L)
  cols <- c(106:54, 1:13, 8, 11)
  view <- dm[, cols, drop = FALSE]
  sets <- list(X = rownames(x)[1:22], Y = rownames(x)[24:53])
  prep <- disk_gsva_prepare(view, "none", 2L, scratch, budget = 240L)
  expect_equal(
    sum(file.size(list.files(scratch, full.names = TRUE))),
    10 * sum(x[, cols] != 0)
  )
  idx <- gene_set_scoring_indices(sets, rownames(view)[prep$keep])
  for (legacy in c(FALSE, TRUE)) {
    for (part in prep$parts) {
      block <- disk_gsva_read(part, seq_len(nrow(view)))
      a <- gsva_gaussian_dense(
        block[prep$keep, , drop = FALSE],
        idx,
        n_threads = 1L,
        legacy_zero_walk = legacy,
        operation = "walk"
      )
      expected <- gsva_gaussian_dense(
        x[prep$keep, cols, drop = FALSE],
        list(),
        n_threads = 1L,
        operation = "none"
      )
      mem <- x[prep$keep, cols, drop = FALSE]
      mem@x <- as.numeric(expected)
      b <- gsva_gaussian_dense(
        mem[, part$cells, drop = FALSE],
        idx,
        n_threads = 2L,
        legacy_zero_walk = legacy,
        operation = "walk"
      )
      expect_identical(a, b)
    }
  }
  fast <- run_gsva_scores(view, sets, kcdf = "none", cores = 2L)
  expect_identical(
    unname(fast[, 1L]),
    unname(gsva_gaussian_dense(
      mem,
      idx,
      n_threads = 1L,
      legacy_zero_walk = gsva_uses_legacy_sparse_walk(),
      reciprocal_walk = gsva_uses_reciprocal_walk(),
      operation = "walk"
    )[, 1L])
  )
  expect_identical(fast, run_gsva_scores(view, sets, kcdf = "none", cores = 1L))
})
