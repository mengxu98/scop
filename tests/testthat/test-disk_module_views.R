test_that("disk summaries preserve cell order, group labels and missing groups", {
  x <- Matrix::sparseMatrix(
    i = rep(1:2, 4097L),
    j = rep(seq_len(4097L), each = 2L),
    x = rep(c(1, 2, 0, 4), length.out = 8194L),
    dimnames = list(c("G1", "G2"), paste0("C", seq_len(4097L)))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 123L)
  groups <- rep(c("z", NA, "a"), length.out = ncol(x))
  expect_identical(
    aggregate_counts_by_group(d, groups),
    aggregate_counts_by_group(x, groups)
  )
  expect_equal(
    feature_cor_geometric_mean(d),
    feature_cor_geometric_mean(x),
    tolerance = 1e-14
  )
  cells <- rev(which(!is.na(groups)))
  expect_identical(
    scenic_calc_rss_matrix(d[, cells, drop = FALSE], groups[cells]),
    scenic_calc_rss_matrix(as.matrix(x[, cells]), groups[cells])
  )
  obj <- SeuratObject::CreateSeuratObject(d)
  expect_s4_class(
    cnv_get_counts(obj, "RNA", "counts", view_only = TRUE),
    "DiskMatrix"
  )
  expect_s4_class(
    scenic_get_rss_auc_matrix(obj, assay = "RNA", layer = "counts"),
    "DiskMatrix"
  )
})
