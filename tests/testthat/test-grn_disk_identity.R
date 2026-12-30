test_that("SCENIC tracks expression changes and preserves the filtered disk view", {
  x <- matrix(
    seq_len(600),
    20,
    dimnames = list(paste0("G", 1:20), paste0("C", 1:30))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "float64")
  key <- scenic_expression_key(d)
  expect_identical(key, scenic_expression_key(x))
  x[c(200, 201)] <- x[c(201, 200)]
  expect_false(identical(key, scenic_expression_key(x)))
  expect_false(identical(key, scenic_expression_key(d[, 30:1, drop = FALSE])))
  view <- scenic_prepare_grn_matrix(d, rownames(x)[3:9], verbose = FALSE)
  expect_true(thismatrix::is_disk_matrix(view))
  expect_identical(rownames(view), rownames(x)[3:9])
})

test_that("GRN expression export preserves column and row order across blocks", {
  x <- matrix(
    seq_len(4100),
    2,
    dimnames = list(c("TF,1", 'G"2'), paste0("C", 1:2050))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  path <- tempfile()
  for (rows in c(TRUE, FALSE)) {
    grn_write_expression(if (rows) d else t(x), path, rows)
    y <- utils::read.csv(path, check.names = FALSE, row.names = 1)
    expect_identical(as.matrix(y), t(x))
  }
})

test_that("disk GRN correlations and filled networks match in-memory inference", {
  set.seed(318)
  x <- matrix(
    rpois(600, 2),
    20,
    dimnames = list(paste0("G", 1:20), paste0("C", 1:30))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  edges <- data.frame(TF = c("G1", "G2"), target = c("G7", "G3"))
  expect_identical(
    scenic_add_correlation(edges, d, genes_in_rows = TRUE),
    scenic_add_correlation(edges, t(x))
  )
  for (method in c("pearson", "spearman")) {
    fit <- function(z) {
      RunGRNBoost2(
        z,
        regulators = rownames(x)[1:3],
        targets = rownames(x)[4:18],
        n_rounds = 5,
        correlation_fill = TRUE,
        correlation_method = method,
        backend = "cpp",
        verbose = FALSE
      )
    }
    expect_identical(fit(d), fit(x))
  }
})

test_that("RNA subprocess tables keep identifiers and only one header", {
  x <- matrix(
    seq_len(8200),
    4100,
    dimnames = list(sprintf("%05d", 1:4100), c("A-1", "B-2"))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  path <- tempfile()
  grn_write_rna_table(d, path)
  expected <- tempfile()
  utils::write.table(
    data.frame(gene = rownames(x), x, check.names = FALSE),
    expected,
    sep = "\t",
    row.names = FALSE,
    quote = TRUE
  )
  expect_identical(readLines(path), readLines(expected))
})
