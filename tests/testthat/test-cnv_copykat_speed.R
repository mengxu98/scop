test_that("CopyKAT bin medians preserve endpoints, chromosome transitions and ties", {
  skip_if_not_installed("matrixStats")
  bins <- data.frame(
    chrom = c(rep(1L, 5), rep(2L, 4), 24L),
    chrompos = c(10, 20, 30, 40, 50, 0, 15, 30, 40, 10),
    abspos = seq_len(10L)
  )
  centers <- c(14, 1, 39, 10, 44, 21, 6)
  genes <- data.frame(
    chromosome_name = c(rep(1L, 5), 2L, 2L),
    start_position = centers - 1,
    end_position = centers + 1
  )
  x <- cbind(A = centers, B = -2 * centers)
  result <- cnv_copykat_bins(x, genes, bins)
  # Position 10 belongs to both closed intervals. Bins 3 and 6 are
  # equidistant from occupied bins and take the earlier neighbor.
  ref <- c(5.5, 12, 12, 39, 44, 44, 6, 21, 21)
  expect_identical(result$coords, bins[-10, ])
  expect_equal(unname(result$values[, "A"]), ref)
  expect_equal(unname(result$values[, "B"]), -2 * ref)
  expect_identical(colnames(result$values), colnames(x))
  single <- cnv_copykat_bins(x[, 1L, drop = FALSE], genes, bins)
  expect_identical(unname(single$values[, 1L]), ref)
  genes$chromosome_name <- 3L
  expect_error(cnv_copykat_bins(x, genes, bins), "No CopyKAT windows")
})

test_that("non-default CopyKAT options stay on the original backend", {
  expect_true(cnv_copykat_default_args(list()))
  expect_true(cnv_copykat_default_args(list(n.cores = 1L, plot.genes = FALSE)))
  expect_false(cnv_copykat_default_args(list(n.cores = 2L)))
  expect_false(cnv_copykat_default_args(list("S")))
  expect_false(cnv_copykat_default_args(list(n.cores = 1, n.cores = 2)))
  expect_false(cnv_copykat_default_args(list(LOW.DR = 0.2)))
  expect_false(cnv_copykat_default_args(list(output.seg = TRUE)))
  expect_false(cnv_copykat_default_args(list(cell.line = "yes")))
})

test_that("CopyKAT delegates requested output files to its original entry point", {
  counts <- Matrix::Matrix(matrix(1:6, ncol = 2L), sparse = TRUE)
  target <- withr::local_tempdir()
  called <- 0L
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    cnv_attach_package_data = function(...) FALSE,
    get_namespace_fun = function(package, name) {
      expect_identical(c(package, name), c("copykat", "copykat"))
      function(rawmat, sam.name) {
        called <<- called + 1L
        expect_identical(normalizePath(getwd()), normalizePath(target))
        expect_identical(sam.name, "scop_cnv")
        list(CNAmat = rawmat)
      }
    }
  )
  result <- cnv_run_copykat(counts, output_dir = target, backend = "auto")
  expect_identical(result$actual_backend, "original")
  expect_error(
    cnv_run_copykat(counts, output_dir = target, backend = "accelerated"),
    "output_dir"
  )
  expect_identical(called, 1L)
})
