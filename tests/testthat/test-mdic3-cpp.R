test_that("MDIC3 applies the original relative singular-value cutoff", {
  genes <- paste0("gene", seq_len(4))
  for (n in c(8L, 64L)) {
    cells <- paste0("cell", seq_len(n))
    x <- matrix(0, 4, n, dimnames = list(genes, cells))
    x[cbind(seq_len(4), seq_len(4))] <- 1
    g <- diag(c(1, 2e-15, 1e-15, 5e-16))
    labels <- rep(c("B", "A"), length.out = n)
    score <- RunMDIC3(x, labels = labels, grn = g, backend = "cpp", verbose = FALSE)
    m <- score$mdic3_matrix
    expect_identical(dimnames(m), list(cells, cells))
    expect_equal(unname(diag(m)[seq_len(4)]), c(1, 5e14, 0, 0), tolerance = 1e-14)
    expect_true(all(m[-c(1L, 2L), ] == 0))
    scaled <- RunMDIC3(x, labels = labels, grn = 4 * g, backend = "cpp", verbose = FALSE)
    expect_identical(scaled$mdic3_matrix, m / 4)
  }
})
