test_that("CellRank sparse scans preserve scores, ties and fate statistics", {
  skip_if_not_installed("thismatrix")
  set.seed(467)
  x <- Matrix::rsparsematrix(111, 43, .31, rand.x = function(n) {
    sample.int(12L, n, TRUE)
  })
  x[1, ] <- 0
  x[2, ] <- 4
  dimnames(x) <- list(paste0("g", 1:111), paste0("c", 1:43))
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 6L)
  cells <- sample.int(ncol(x))
  graph <- Matrix::sparseMatrix(i = 1:43, j = c(2:43, 1L), x = runif(43))
  prob <- matrix(runif(43 * 7), 43)
  prob[, 4] <- .25
  index <- c(5L, 4L, 2L, 7L, 2L)
  expect_identical(cellrank_expression_input(d), methods::as(d, "dgCMatrix"))
  local_mocked_bindings(
    disk_entry_bounds = function(x) NULL,
    disk_column_chunks = function(x, depth) {
      split(seq_len(ncol(x)), (seq_len(ncol(x)) - 1L) %/% 7L)
    },
    disk_sparse_bytes = function(x, entries) {
      if (missing(entries)) Inf else 12 * entries
    },
    .package = "scop"
  )
  for (view in list(d, thismatrix::normalize_disk_matrix(d))) {
    view <- view[111:1, cells, drop = FALSE]
    mem <- methods::as(view, "dgCMatrix")
    input <- cellrank_expression_input(view)
    expect_identical(input$count, 7L)
    expect_identical(
      cellrank_lineage_drivers_cpp(input, prob, index),
      cellrank_lineage_drivers_cpp(mem, prob, index)
    )
    for (stored in c(TRUE, FALSE)) {
      expect_identical(
        cellrank_cytotrace_score_cpp(input, graph, 13L, if (stored) input),
        cellrank_cytotrace_score_cpp(mem, graph, 13L, if (stored) mem)
      )
    }
    expect_error(
      cellrank_lineage_drivers_cpp(input, prob[-1, ]),
      "probability rows"
    )
    input$count <- 6L
    expect_error(cellrank_lineage_drivers_cpp(input, prob), "Incomplete")
  }
})

test_that("Sparse column planning bounds explicit zeros and covers every cell", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = 1:4,
    j = 1:4,
    x = c(0, 1, 0, 1),
    dims = c(60000L, 1300L)
  )
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("s", seq_len(ncol(x)))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  chunks <- disk_column_chunks(d, disk_entry_bounds(d))
  if (!is.null(disk_entry_bounds(d))) {
    expect_identical(disk_entry_bounds(d), diff(x@p))
    sub <- d[, c(4, 2, 9), drop = FALSE]
    expect_equal(disk_sparse_bound(sub), 2)
    path <- tempfile()
    tiles <- disk_row_tiles(sub, path, budget = 40)
    expect_false(dir.exists(path))
    expect_identical(
      tiles$read(seq_len(nrow(sub))),
      methods::as(sub, "dgCMatrix")
    )
    expect_identical(length(chunks), 1L)
  }
  chunks <- disk_column_chunks(d)
  expect_identical(unlist(chunks, use.names = FALSE), seq_len(ncol(d)))
  expect_true(all(lengths(chunks) * nrow(d) <= 2^25))
  expect_gt(length(chunks), 1L)
})

test_that("CellRank retains only sparse blocks that fit its working budget", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(i = 1:6, j = 1:6, x = 1:6)
  dimnames(x) <- list(paste0("g", 1:6), paste0("s", 1:6))
  d <- thismatrix::write_disk_matrix(x, tempfile())
  calls <- integer()
  read <- disk_ensure_dgc
  local_mocked_bindings(
    disk_sparse_bytes = function(x, entries) {
      if (missing(entries)) Inf else 25 * 1024^2
    },
    disk_entry_bounds = function(x) NULL,
    disk_column_chunks = function(x, depth) list(1:3, 4:6),
    disk_ensure_dgc = function(x, cells) {
      calls <<- c(calls, cells[1L])
      read(x, cells = cells)
    },
    .package = "scop"
  )
  spec <- cellrank_expression_input(d)
  expect_identical(spec$read(1L), spec$read(1L))
  expect_identical(spec$read(2L), spec$read(2L))
  expect_identical(calls, c(1L, 4L, 4L))
})

test_that("CellRank replays only complete lossless integer blocks", {
  x <- Matrix::sparseMatrix(
    i = c(1, 65536, 3, 12, 8195, 12, 33, 1),
    j = c(1, 1, 2, 3, 3, 4, 4, 6),
    x = c(0, 2^32 - 1, 7, 1, 2, 6, 65537, 3),
    dims = c(65536L, 6L)
  )
  g <- Matrix::sparseMatrix(i = 1:6, j = c(2:6, 1), x = 1)
  for (value in c(65537, 1.25)) {
    x[33, 4] <- value
    calls <- integer(3L)
    spec <- list(shape = dim(x), count = 3L, stream = function(i) {
      calls[i] <<- calls[i] + 1L
      x[, 2L * i - 1:0, drop = FALSE]
    })
    expect_identical(
      cellrank_cytotrace_score_cpp(spec, g, 3L),
      cellrank_cytotrace_score_cpp(x, g, 3L)
    )
    expect_identical(calls[1L], 1L)
    if (value == 65537) {
      expect_identical(calls, rep(1L, 3L))
    } else {
      expect_true(all(calls[2:3] > 1L))
    }
  }
})

test_that("CytoTRACE verifies cached detections against the sparse columns", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 1, 2, 3, 1, 1),
    j = c(1, 1, 1, 2, 2, 3, 3, 4),
    x = c(2, 3, 4, 1, 0, 2, 8, 4),
    dims = c(3, 5),
    dimnames = list(letters[1:3], LETTERS[1:5])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "uint32")
  d <- d[, c(5, 4, 3, 1, 2, 1), drop = FALSE]
  y <- methods::as(d, "dgCMatrix")
  g <- Matrix::sparseMatrix(i = 1:6, j = c(2:6, 1), x = 1)
  local_mocked_bindings(
    disk_entry_bounds = function(x) rep(2^24, ncol(x)),
    disk_column_chunks = function(x, depth) list(1:3, 4:6),
    .package = "scop"
  )
  spec <- cellrank_expression_input(d)
  expect_identical(spec$detected(), as.integer(Matrix::colSums(y > 0)))
  expect_identical(
    cellrank_cytotrace_score_cpp(spec, g, 3L),
    cellrank_cytotrace_score_cpp(y, g, 3L)
  )
  expect_null(cellrank_expression_input(d[2:3, , drop = FALSE])$detected)
  spec$detected <- function() integer(6)
  expect_error(cellrank_cytotrace_score_cpp(spec, g, 3L), "Inconsistent")
  spec$detected <- function() integer(2)
  expect_error(cellrank_cytotrace_score_cpp(spec, g, 3L), "length")
})
