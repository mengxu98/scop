test_that("deconvolution preserves order and full-library normalization", {
  x <- thisutils::as_dgc_matrix(matrix(
    c(1, 0, 4, 0, 3, 2, 2, 0, 1, 1, 3, 0),
    nrow = 3L,
    dimnames = list(letters[1:3], LETTERS[1:4])
  ))
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "ref")
  )
  labels <- factor(c("b", "a", "b", "c"), levels = c("c", "b", "a"))
  depth <- c(100, 300, 400, 500)
  expected <- vapply(
    levels(labels),
    function(g) {
      i <- which(labels == g)
      Matrix::rowSums(sweep(x[, i, drop = FALSE], 2L, depth[i], "/")) /
        length(i)
    },
    numeric(3L)
  )
  expect_identical(deconv_group_means(d, labels, depth), expected)
  means <- deconv_group_means(d, labels, complement = TRUE)
  for (i in seq_along(levels(labels))) {
    use <- labels == levels(labels)[i]
    expect_identical(means[, i], Matrix::rowMeans(x[, use, drop = FALSE]))
    expect_identical(means[, i + 3L], Matrix::rowMeans(x[, !use, drop = FALSE]))
  }
  expect_identical(deconv_apply(d, 1L, as.matrix, 4), as.matrix(x))
  expect_identical(
    deconv_apply(d, 2L, function(b) t(as.matrix(b)), 3),
    t(as.matrix(x))
  )
  expect_identical(spotlight_auto_mgs(d, labels), spotlight_auto_mgs(x, labels))
  x@x <- x@x / 3
  f <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "f"),
    dtype = "float64"
  )
  expect_identical(spotlight_auto_mgs(f, labels), spotlight_auto_mgs(x, labels))
})

test_that("RCTD sampling follows the backend order and RNG", {
  groups <- factor(rep(c("z", "a"), 30L))
  set.seed(712)
  expected <- unlist(lapply(levels(groups), function(g) {
    sample(which(groups == g), 5L)
  }))
  next_value <- runif(1)
  set.seed(712)
  expect_identical(rctd_sample_types(groups, 5L), expected)
  expect_identical(runif(1), next_value)
})

test_that("SpaTalk leaves unrecognized calls and the original function intact", {
  f <- function(x) list(NULL, x)
  expect_identical(spatalk_scoped_dec(f), f)
  expect_identical(spatalk_scoped_create(f), f)
})

test_that("floating point complements preserve cell order across column blocks", {
  x <- matrix(rep(c(1, 0, 1e16, 2, 1, 0, 3, 4, 0), 257L), nrow = 3L)
  dimnames(x) <- list(letters[1:3], paste0("s", seq_len(ncol(x))))
  x <- thisutils::as_dgc_matrix(x)
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "f"),
    dtype = "float64"
  )
  labels <- factor(rep(c("c", "a", "b"), 257L))
  observed <- deconv_marker_means(d, labels)
  for (j in seq_len(nlevels(labels))) {
    member <- labels == levels(labels)[j]
    expect_identical(observed[, j], Matrix::rowMeans(x[, member, drop = FALSE]))
    expect_identical(
      observed[, j + 3L],
      Matrix::rowMeans(x[, !member, drop = FALSE])
    )
  }
})

test_that("SpaTalk preserves distances and repeated reference selection", {
  xy <- data.frame(id = c("a", "b", "c"), x = c(1.2, 1.2, 9), y = c(0, 0, 0.4))
  expected <- as.matrix(stats::dist(cbind(xy$x, xy$y)))
  dimnames(expected) <- list(xy$id, xy$id)
  expect_identical(spatalk_distances(xy), expected)
  x <- thisutils::as_dgc_matrix(matrix(c(1, 2, 0, 0, 1, 3), nrow = 3L))
  ids <- c(2L, 1L, 2L)
  expect_identical(
    deconv_native()$deconv_prediction(x, ids),
    as.numeric(Matrix::rowSums(x[, ids, drop = FALSE]))
  )
  expect_error(deconv_native()$deconv_prediction(x, 0L), "Invalid sampled")
})

test_that("serial SpaTalk reconstruction preserves spot order and first maxima", {
  x <- thisutils::as_dgc_matrix(matrix(
    c(1, 0, 3, 2, 1, 0),
    nrow = 3L,
    dimnames = list(NULL, c("a", "b"))
  ))
  cells <- data.frame(cell = c("b", "a"), celltype = c("B", "A"))
  meta <- data.frame(
    spot = c("s2", "s1", "s2"),
    cell_ratio = 1,
    celltype = c("B", "A", "B"),
    x = 1:3,
    y = 3:1
  )
  y <- x
  colnames(y) <- c("s1", "s2")
  set.seed(91)
  for (i in seq_len(9L)) {
    sample.int(1L, 1L)
  }
  expected <- runif(1L)
  set.seed(91)
  result <- spatalk_reconstruct(meta, y, x, cells, 3L)
  expect_identical(runif(1L), expected)
  expect_identical(result$spot, c("s2", "s2", "s1"))
  expect_identical(result$cell_id, c("b", "b", "a"))
  expect_identical(result$cell, paste0("C", 1:3))
})
