test_that("peak partitions preserve kmeans starts and duplicate peak order", {
  set.seed(52)
  p <- matrix(rnorm(600), ncol = 6)
  p <- rbind(p, p[1:20, ])
  set.seed(12)
  expected <- stats::kmeans(p, 5, nstart = 3, iter.max = 100)
  state <- .Random.seed
  set.seed(12)
  expect_identical(peak_cluster(p, 5), expected$cluster)
  expect_identical(.Random.seed, state)
  expect_error(peak_cluster(p * 0, 5), "distinct")
})

test_that("disk peak aggregation agrees with scDblFinder", {
  skip_if_not_installed("scDblFinder")
  set.seed(42)
  x <- Matrix::rsparsematrix(430, 140, 0.15, rand.x = function(n) {
    sample.int(3, n, TRUE)
  })
  dimnames(x) <- list(
    paste0("f", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  dm <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 13)
  set.seed(18)
  ref <- scDblFinder::aggregateFeatures(x, dims.use = 2:6, k = 8)
  state <- .Random.seed
  set.seed(18)
  got <- aggregate_atac_counts(dm, 2:6, 8)
  expect_identical(.Random.seed, state)
  expect_identical(as.matrix(got), as.matrix(ref))
})

test_that("direct motif unions align IDs and collapse multiple motif hits", {
  hits <- Matrix::sparseMatrix(
    i = c(1, 2, 2, 3),
    j = c(1, 1, 2, 3),
    x = 1,
    dimnames = list(c("a", "b", "c"), c("x", "y", "z"))
  )
  map <- matrix(c(1, 1, 1, 0), 2, dimnames = list(c("y", "x"), c("A", "B")))
  ref <- matrix(c(1, 1, 0, 1), 2, dimnames = list(c("a", "b"), c("A", "B")))
  for (h in list(
    hits > 0,
    thismatrix::write_disk_matrix(hits, tempfile(), block_cols = 1)
  )) {
    expect_identical(
      as.matrix(motif_cistromes(
        list(hits = h, motif_to_tf = map),
        c("b", "a")
      )),
      ref
    )
  }
  map[1, 1] <- -1
  expect_error(
    motif_cistromes(list(hits = hits, motif_to_tf = map), "b"),
    "weights"
  )
})

test_that("disk BCDS and hybrid scores match scds with the same seed", {
  skip_if_not_installed("scds")
  skip_if_not_installed("xgboost")
  skip_if(
    "y" %in% names(formals(xgboost::xgboost)),
    "scds requires the earlier xgboost API"
  )
  set.seed(19)
  x <- Matrix::rsparsematrix(730, 180, 0.15, rand.x = function(n) {
    sample.int(7, n, TRUE)
  })
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  dm <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 19)
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = x))
  for (method in c("bcds", "hybrid")) {
    opts <- list(ntop = 125L, nmax = 10L)
    if (method == "hybrid") {
      opts <- list(bcdsArgs = opts)
    }
    fun <- if (method == "hybrid") scds::cxds_bcds_hybrid else scds::bcds
    set.seed(91)
    ref <- do.call(fun, c(list(sce = sce), opts))
    set.seed(91)
    got <- scds_disk_scores(dm, method, opts)
    expect_identical(unname(got), unname(ref[[paste0(method, "_score")]]))
  }
})
