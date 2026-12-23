test_that("MDIC3 applies the original relative singular-value cutoff", {
  genes <- paste0("gene", seq_len(4))
  for (n in c(8L, 64L)) {
    cells <- paste0("cell", seq_len(n))
    x <- matrix(0, 4, n, dimnames = list(genes, cells))
    x[cbind(seq_len(4), seq_len(4))] <- 1
    g <- diag(c(1, 2e-15, 1e-15, 5e-16))
    labels <- rep(c("B", "A"), length.out = n)
    score <- RunMDIC3(
      x,
      labels = labels,
      grn = g,
      backend = "cpp",
      verbose = FALSE
    )
    m <- score$mdic3_matrix
    expect_identical(dimnames(m), list(cells, cells))
    expect_equal(
      unname(diag(m)[seq_len(4)]),
      c(1, 5e14, 0, 0),
      tolerance = 1e-14
    )
    expect_true(all(m[-c(1L, 2L), ] == 0))
    scaled <- RunMDIC3(
      x,
      labels = labels,
      grn = 4 * g,
      backend = "cpp",
      verbose = FALSE
    )
    expect_identical(scaled$mdic3_matrix, m / 4)
  }
})

test_that("MDIC3 uses vector-mode singular values at the rank boundary", {
  withr::local_seed(732L)
  x <- matrix(stats::rnorm(96), 3)[, 17:32]
  dimnames(x) <- list(paste0("gene", 1:3), paste0("cell", 1:16))
  g <- diag(c(1, 0.5, 2.213283355349137e-15))
  d <- base::La.svd(x, nu = 3L, nv = 3L)$d
  t_mat <- cbind(diag(d * diag(g)), matrix(0, 3, 13))
  d <- base::La.svd(t_mat, nu = 3L, nv = 3L)$d
  score <- RunMDIC3(
    x,
    labels = rep(c("A", "B"), 8),
    grn = g,
    backend = "cpp",
    verbose = FALSE
  )
  expect_equal(sum(rowSums(abs(score$mdic3_matrix)) > 0), sum(d > 1e-15 * d[1]))
})
