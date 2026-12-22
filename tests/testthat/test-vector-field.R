test_that("native VECTOR arrows agree with the R reference", {
  vector_field <- getFromNamespace("vector_field", "scop")
  set.seed(17)
  emb <- matrix(rnorm(240), ncol = 2)
  pca <- matrix(rnorm(120 * 12), nrow = 120)
  rownames(emb) <- rownames(pca) <- paste0("cell", seq_len(nrow(emb)))

  native <- vector_field(
    emb,
    pca,
    grid.n = 9,
    arrow.p = 0.88,
    arrow.ol = 1.3,
    backend = "cpp"
  )
  reference <- vector_field(
    emb,
    pca,
    grid.n = 9,
    arrow.p = 0.88,
    arrow.ol = 1.3,
    backend = "r"
  )

  expect_equal(native$score, reference$score, tolerance = 1e-14)
  expect_equal(native$grid, reference$grid, tolerance = 1e-14)
  expect_equal(native$arrows, reference$arrows, tolerance = 5e-2)
  expect_identical(native$cell_grid, reference$cell_grid)
})
