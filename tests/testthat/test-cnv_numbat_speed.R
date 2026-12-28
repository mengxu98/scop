test_that("selected Numbat reads preserve cell IDs, aliases and genomic bounds", {
  directory <- withr::local_tempdir()
  cells <- c("003", "002", "001")
  joint <- data.frame(
    barcode = c("001", "002", "001", "001", "002", "absent"),
    seg_label = c("002", "001", "002", "001", "002", "003"),
    chromosome = c("X", "2", "X", "2", "X", "5"),
    Start = c(20, 1, 19, 4, NA, 100),
    End = c(28, 7, 29, 6, NA, 200),
    state_post = c("amp", "del", "amp", "neu", "del", "loh"),
    posterior = c(0.7, 0.4, 0.9, NA, 0.5, 0.2),
    ignored = "wide likelihood field"
  )
  clone <- data.frame(
    cell = c("002", "001"),
    compartment_opt = c("normal", "tumor"),
    p_cnv = c(0.1, 0.9)
  )
  for (kind in c("joint_post", "clone_post")) {
    utils::write.table(
      if (kind == "joint_post") joint else clone,
      file.path(directory, paste0(kind, "_2.tsv")),
      sep = "\t", row.names = FALSE, quote = FALSE
    )
  }
  projected <- cnv_read_numbat_output(directory, selected = TRUE)
  expect_false("ignored" %in% names(projected$joint_post))
  expect_identical(projected$joint_post$barcode, joint$barcode)
  expect_identical(projected$clone_post$cell, clone$cell)
  full <- cnv_extract_numbat("Success", cells, directory)
  selected <- cnv_extract_numbat("Success", cells, directory, selected = TRUE)
  expect_equal(selected, full, tolerance = 1e-12)
  expect_identical(rownames(selected$cnv_matrix), c("002", "001"))
  expect_identical(colnames(selected$cnv_matrix), cells)
  expect_true(all(is.na(selected$cnv_matrix[, "003"])))
  expect_equal(selected$cnv_matrix["002", "001"], 0.8)
  expect_equal(selected$cnv_matrix["001", "002"], -0.4)
  expect_equal(selected$bin_info$start, c(19, 1))
  expect_equal(selected$bin_info$end, c(29, 7))
  compact <- cnv_extract_numbat("Success", cells, directory, FALSE, selected = TRUE)
  expect_null(compact$cnv_matrix)
  expect_identical(compact$bin_info, full$bin_info)
  expect_identical(compact$cell_info, full$cell_info)

  path <- file.path(directory, "joint_post_3.tsv.gz")
  con <- gzfile(path, "wt")
  tryCatch(
    utils::write.table(joint, con, sep = "\t", row.names = FALSE, quote = FALSE),
    finally = close(con)
  )
  expect_equal(cnv_read_table(path, selected = TRUE), projected$joint_post)
})

test_that("wide Numbat tables retain the preferred fields during projected reads", {
  directory <- withr::local_tempdir()
  path <- file.path(directory, "joint_post_1.tsv")
  rows <- data.frame(
    cell = sprintf("%06d", seq_len(4096L)),
    seg = "001",
    seg_label = "ignored",
    p_cnv_x = 0.1,
    p_cnv = 0.5,
    cnv_state = "del",
    cnv_state_post = "amp",
    extra = strrep("x", 256L)
  )
  utils::write.table(rows, path, sep = "\t", quote = FALSE, row.names = FALSE)
  selected <- cnv_read_table(path, selected = TRUE)
  expect_identical(selected$cell, rows$cell)
  expect_identical(selected$seg, rows$seg)
  expect_identical(names(selected), c("cell", "seg", "p_cnv", "cnv_state_post"))
  expect_equal(
    cnv_matrix_from_numbat_joint_post(selected, rows$cell)$matrix,
    cnv_matrix_from_numbat_joint_post(rows, rows$cell)$matrix
  )
})

test_that("Numbat does not reuse stale posteriors after early termination", {
  directory <- withr::local_tempdir()
  joint <- data.frame(cell = "C1", seg = "s1", cnv_state = "amp", p_cnv = 0.5)
  utils::write.table(
    joint, file.path(directory, "joint_post_1.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  status <- "No clones remain after filtering by size."
  testthat::local_mocked_bindings(
    check_r = function(packages, ...) stats::setNames(list(packages == "numbat"), packages),
    cnv_attach_package_data = function(...) FALSE,
    get_namespace_fun = function(pkg, fun) {
      expect_identical(c(pkg, fun), c("numbat", "run_numbat"))
      function(count_mat, lambdas_ref, df_allele, out_dir) status
    }
  )
  run <- function() {
    cnv_run_numbat(
      counts = matrix(1, dimnames = list("gene", "C1")),
      allele_counts = data.frame(), reference_counts = matrix(1),
      output_dir = directory, backend = "original", verbose = FALSE
    )
  }
  expect_error(run(), "No clones remain")
  status <- "Success"
  native <- run()
  fast <- cnv_extract_numbat(status, "C1", directory, selected = TRUE)
  expect_identical(native$actual_reader, "original")
  expect_identical(native$actual_backend, "original")
  expect_identical(native$cnv_matrix, fast$cnv_matrix)

  current <- cnv_extract_numbat(
    list(joint_post = transform(joint, p_cnv = 0.75)), "C1", directory
  )
  expect_equal(current$cnv_matrix["s1", "C1"], 0.75)
})
