test_that("sparse grouped moments retain ordered scran contrasts across blocks", {
  skip_if_not_installed("scran")
  x <- Matrix::Matrix(
    rbind(
      c(0, 1, 3, 0, 1, 2, 3, 0, 4),
      c(0, 1, 1, 0, 1, 1, 0, 1, 1),
      rep(0, 9)
    ),
    sparse = TRUE
  )
  g <- factor(rep(c("B", "A", "C"), 3))
  blocks <- list(1:4, 5:9)
  read <- function(i) x[, blocks[[i]], drop = FALSE]
  stats <- grouped_sparse_stats(read, 2L, g, nrow(x), TRUE)
  result <- singler_t_statistics(stats, levels(g))
  ref <- scran::pairwiseTTests(
    x,
    groups = as.character(g),
    direction = "up",
    log.p = TRUE
  )
  expect_identical(
    as.character(result$pairs$first),
    as.character(ref$pairs$first)
  )
  expect_identical(
    as.character(result$pairs$second),
    as.character(ref$pairs$second)
  )
  for (j in seq_along(result$values)) {
    expect_equal(
      result$values[[j]],
      ref$statistics[[j]]$log.p.value,
      tolerance = 1e-14
    )
  }
  expect_error(
    grouped_sparse_stats(read, 2L, g[-1], nrow(x), TRUE),
    "Inconsistent"
  )
  y <- grouped_sparse_stats(read, 2L, g, nrow(x), threshold = 1)
  for (j in seq_along(levels(g))) {
    m <- as.matrix(x[, as.integer(g) == j])
    expect_identical(y$counts[, j], rowSums(m > 1))
    expect_identical(y$values[, j], rowSums(m * (m > 1)))
  }
})

test_that("scOMM sparse columns round-trip across batch boundaries", {
  skip_if_not_installed("thismatrix")
  path <- withr::local_tempdir()
  x <- Matrix::sparseMatrix(
    i = c(1, 3, 4, 2),
    j = c(2, 1024, 1024, 1026),
    x = c(0.5, 1, 2, 8),
    dims = c(4L, 1027L)
  )
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(path, "disk"),
    dtype = "float64"
  )
  for (data in list(x, d)) {
    f <- file.path(path, "batch")
    scomm_write_columns(data, f)
    p <- readBin(paste0(f, ".p"), integer(), ncol(x), endian = "little")
    i <- readBin(paste0(f, ".i"), integer(), 10L, endian = "little")
    v <- readBin(paste0(f, ".x"), numeric(), 10L, size = 4L, endian = "little")
    expect_identical(diff(x@p), p)
    expect_identical(x@i, i)
    expect_identical(x@x, v)
  }
})

test_that("Feather projection respects compression, order and unsupported layouts", {
  skip_if_not_installed("arrow")
  f <- withr::local_tempfile()
  df <- data.frame(a = 1:128, b = 128:1, motifs = paste0("m", 1:128))
  for (codec in c("uncompressed", "zstd", "lz4")) {
    if (codec != "uncompressed" && !arrow::codec_is_available(codec)) {
      next
    }
    arrow::write_feather(df, f, compression = codec)
    info <- feather_projection_index(f, c("b", "a"))
    expect_false(is.null(info))
    con <- file(f, "rb")
    values <- tryCatch(
      {
        reader <- feather_column_reader(info, con)
        expect_identical(reader$ids, df$motifs)
        reader$read(1:2, c(128, 1))
      },
      finally = close(con)
    )
    expect_identical(values, unname(as.matrix(df[c(128, 1), 2:1])))
  }
  arrow::write_feather(df, f, chunk_size = 32L)
  expect_null(feather_projection_index(f, "a"))
  df$a[1] <- NA_integer_
  arrow::write_feather(df, f)
  expect_null(feather_projection_index(f, "a"))
  writeBin(charToRaw("ARROW1"), f)
  expect_null(feather_projection_index(f, "a"))
})

test_that("thresholded contrasts preserve shuffled and interleaved cell order", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::Matrix(
    rbind(c(1, 2, 0, 1, 0, 4), c(-1, 0, 0.5, 2, 4, 0), rep(0, 6)),
    sparse = TRUE,
    dimnames = list(letters[1:3], LETTERS[1:6])
  )
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "x"),
    dtype = "float64",
    block_cols = 2L
  )
  for (i in list(c("A", "C", "E"), c("E", "C", "A"), c("A", "A", "E"))) {
    run <- function(m) {
      find_expressed_markers_sparse_fc(
        m,
        i,
        c("B", "D", "F"),
        c("c", "b", "a"),
        "data",
        "LogNormalize",
        0.5,
        1,
        2,
        "fc"
      )
    }
    expect_identical(run(d), run(x))
  }
})

test_that("scOMM threshold estimation requires both outcomes per class", {
  skip_if_not_installed("pROC")
  scores <- cbind(A = c(0.8, 0.2, 0.8, 0.2), B = c(0.2, 0.8, 0.2, 0.8))
  expect_identical(
    scomm_validation_thresholds(scores, rep(c("A", "B"), 2), c("A", "B")),
    c(0.5, 0.5)
  )
  expect_error(
    scomm_validation_thresholds(scores, rep("A", 4), c("A", "B")),
    "positive and negative"
  )
})
