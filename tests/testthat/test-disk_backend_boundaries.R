test_that("SCENIC+ matches transposed assays without rewriting cell barcodes", {
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 1),
    j = c(1, 2, 3),
    x = c(1, 2, 3),
    dimnames = list(c("chr1:1-2", "chr1:5-8"), c("lib:1", "lib:2", "lib:3"))
  )
  cells <- c("lib:3", "lib:1")
  d <- thismatrix::write_disk_matrix(Matrix::t(x), tempfile())
  expected <- x[, c(1, 3)]
  rownames(expected) <- sub(":", "-", rownames(expected))
  expect_identical(scenicplus_prepare_atac_expr(d, x, cells), expected)
  expect_identical(scenicplus_prepare_rna_expr(d, x, cells), x[, c(1, 3)])
  expect_identical(
    scenicplus_prepare_auc_expr(d, x[2, , drop = FALSE], cells),
    x[2, c(1, 3), drop = FALSE]
  )
  expect_error(scenicplus_prepare_atac_expr(d, x, "other"), "no cells matching")
})

test_that("Matrix Market export preserves double precision, empty columns and reordered views", {
  for (values in list(c(4294967295, 1), c(pi, -sqrt(2)), c(0, 0))) {
    x <- Matrix::sparseMatrix(
      i = 1:2,
      j = c(1, 4097),
      x = values,
      dims = c(2L, 4097L)
    )
    d <- thismatrix::write_disk_matrix(
      x,
      tempfile(),
      dtype = if (any(values < 0)) "float64" else "uint32"
    )
    path <- tempfile()
    disk_write_mtx(d[, 4097:1, drop = FALSE], path)
    actual <- Matrix::readMM(path)
    expect_identical(dim(actual), dim(x))
    expect_equal(as.matrix(actual), as.matrix(x[, 4097:1]), tolerance = 0)
  }
})

test_that("partial doublet results preserve existing cells and class labels", {
  skip_if_not_installed("SingleCellExperiment")
  m <- matrix(1:12, 3, dimnames = list(letters[1:3], LETTERS[1:4]))
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  obj$db.scDblFinder_class <- "existing"
  obj$db.scDblFinder_score <- -1
  fit <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = m[, c(4, 1)])
  )
  fit$scDblFinder.class <- factor(c("doublet", "singlet"))
  fit$scDblFinder.score <- c(.9, .1)
  out <- store_doublet_predictions(obj, fit, c("D", "A"))
  expect_identical(
    unname(out$db.scDblFinder_class),
    c("singlet", "existing", "existing", "doublet")
  )
  expect_identical(unname(out$db.scDblFinder_score), c(.1, -1, -1, .9))
  expect_error(store_doublet_predictions(obj, fit, c("A", "D")), "cell order")
})

test_that("official disk ssGSEA uses a single range across column blocks", {
  skip_if_not_installed("GSVA")
  x <- Matrix::sparseMatrix(
    i = rep(1:8, 13),
    j = rep(1:13, each = 8),
    x = (seq_len(104) * 7) %% 11,
    dimnames = list(letters[1:8], LETTERS[1:13])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  sets <- list(a = letters[1:4], b = letters[4:7])
  local_mocked_bindings(disk_chunk_width = function(x) 4L, .package = "scop")
  for (norm in c(TRUE, FALSE)) {
    p <- GSVA::ssgseaParam(
      as.matrix(x),
      sets,
      minSize = 2,
      maxSize = 6,
      normalize = norm
    )
    reference <- GSVA::gsva(p, verbose = FALSE)
    result <- disk_official_ssgsea(d, sets, 2, 6, normalize = norm)
    expect_identical(dimnames(result), dimnames(reference))
    expect_equal(as.numeric(result), as.numeric(reference), tolerance = 0)
  }
})

test_that("dense transpose reads bounded sparse blocks and preserves view order", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = c(1, 4, 3, 2),
    j = c(1, 3, 3, 5),
    x = c(2, 3, 0, 7),
    dimnames = list(letters[1:4], LETTERS[1:5])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  local_mocked_bindings(
    disk_column_chunks = function(x, depth) as.list(seq_len(ncol(x))),
    .package = "scop"
  )
  for (v in list(d, thismatrix::normalize_disk_matrix(d), d > 0)) {
    for (m in list(v, v[c(4, 1, 1), c(5, 2, 5, 3)], v[2, 3, drop = FALSE])) {
      expect_identical(disk_transpose(m), t(as.matrix(m)))
    }
  }
  unnamed <- d
  dimnames(unnamed) <- list(NULL, NULL)
  expect_identical(disk_transpose(unnamed), t(as.matrix(unnamed)))
  expect_identical(disk_dense_blocks(unnamed, FALSE), as.matrix(unnamed))
  expect_identical(disk_dense_blocks(d, FALSE), as.matrix(d))
  expect_warning(y <- disk_gene_matrix(d, "MDIC3", "columns"), "in-memory")
  expect_identical(y, t(as.matrix(d)))
  run <- Rcpp::Module("scop_native", PACKAGE = "scop")$dense_blocks
  expect_error(
    run(4L, 6L, 1L, function(i) x, rev(dimnames(x)), TRUE),
    "Incomplete"
  )
  expect_error(
    run(3L, 5L, 1L, function(i) x, rev(dimnames(x)), TRUE),
    "Invalid"
  )
})
