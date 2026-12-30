test_that("reference tiles survive shuffled, duplicated and cross-block reads", {
  skip_if_not_installed("thismatrix")
  set.seed(71)
  x <- Matrix::rsparsematrix(8400L, 525L, density = 0.002, rand.x = runif)
  dimnames(x) <- list(
    paste0("f", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  path <- tempfile()
  folder <- tempfile()
  on.exit(unlink(c(path, folder), recursive = TRUE), add = TRUE)
  dm <- thismatrix::write_disk_matrix(x, path, dtype = "float64")
  memory <- disk_row_tiles(dm, folder)
  expect_false(dir.exists(folder))
  tiles <- disk_row_tiles(dm, folder, budget = 0)
  expect_gt(length(tiles$chunks), 1L)
  for (i in c(tiles$chunks, list(c(8300L, 2L, 2L, 8200L, 1L)))) {
    expect_identical(tiles$read(i), x[i, , drop = FALSE])
    expect_identical(memory$read(i), x[i, , drop = FALSE])
  }
})

test_that("Feather projections reuse ordered subsets and invalidate replaced files", {
  skip_if_not_installed("arrow")
  path <- tempfile(fileext = ".feather")
  on.exit(unlink(path), add = TRUE)
  x <- data.frame(motifs = letters[1:3], r1 = 1:3, r2 = 4:6)
  arrow::write_feather(x, path)
  db <- motif_feather(path, c("r1", "r2"), NULL, tempdir())
  before <- motif_projections$entries
  hit <- motif_feather(path, c("r2", "r1"), c("c", "b"), tempdir())
  expect_identical(hit$read(1:2), db$read(3:2)[2:1, ])
  expect_identical(motif_projections$entries, before)
  x$r1 <- c(21, 22, 23)
  x$r3 <- 7:9
  arrow::write_feather(x, path)
  fresh <- motif_feather(path, "r1", "b", tempdir())
  expect_identical(fresh$read(1L), matrix(22))
  expect_equal(fresh$total, 3)
})

test_that("VISION projection preserves sparse column normalization and constant columns", {
  skip_if_not_installed("VISION")
  set.seed(79)
  x <- Matrix::rsparsematrix(101L, 27L, density = .25, rand.x = runif)
  x[, 1L] <- 0
  dimnames(x) <- list(paste0("g", 1:101), paste0("c", 1:27))
  create <- get_namespace_fun("VISION", "createGeneSignature")
  sigs <- lapply(1:5, function(i) {
    create(paste0("s", i), stats::setNames(rep(1, 8), rownames(x)[i + 1:8]))
  })
  project <- get_namespace_fun("VISION", "sigsToSparseMatrix")(sigs, x)
  scale <- runif(ncol(x))
  scaled <- x %*% Matrix::Diagonal(x = scale)
  colnames(scaled) <- colnames(x)
  norm <- get_namespace_fun("VISION", "getNormalizedCopySparse")(
    scaled,
    "znorm_columns"
  )
  ref <- get_namespace_fun("VISION", "innerEvalSignatureBatchNorm")(norm, sigs)
  expect_identical(
    vision_block_scores(x, scale, project, Matrix::rowSums(project)),
    t(ref)
  )
})

test_that("classic marker selection preserves even splits, signs and implicit zeros", {
  skip_if_not_installed("SingleR")
  set.seed(90)
  x <- Matrix::rsparsematrix(240L, 30L, density = .3)
  x[1, 1:5] <- 7
  x[1, 6:10] <- 0
  dimnames(x) <- list(paste0("g", 1:240), paste0("c", 1:30))
  labels <- factor(rep(letters[1:3], each = 10L))
  tiles <- list(chunks = list(1:120, 121:240), read = function(i) {
    x[i, , drop = FALSE]
  })
  expected <- SingleR::getClassicMarkers(x, labels, de.n = 12L)
  expect_identical(
    singler_markers(x, labels, "classic", 12L, 1L, tiles),
    expected
  )
})

test_that("query gene order cannot change SingleR classic marker ties", {
  skip_if_not_installed("SingleR")
  skip_if_not_installed("thismatrix")
  set.seed(212L)
  counts <- matrix(sample.int(4L, 80L * 48L, replace = TRUE), 80L)
  counts[1:20, 1:12] <- 6
  counts[1:20, 13:24] <- 1
  counts[21:40, 1:12] <- 1
  counts[21:40, 13:24] <- 6
  dimnames(counts) <- list(paste0("g", 1:80), paste0("c", 1:48))
  counts <- methods::as(counts, "dgCMatrix")
  x <- log1p(counts)
  ref <- SeuratObject::CreateSeuratObject(counts[, 1:24])
  ref$group <- rep(c("a", "b"), each = 12)
  SeuratObject::LayerData(ref, layer = "data") <- x[, 1:24]
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  query <- SeuratObject::CreateSeuratObject(counts[80:1, 25:48])
  SeuratObject::LayerData(
    query,
    layer = "data"
  ) <- thismatrix::write_disk_matrix(
    x[80:1, 25:48],
    path,
    dtype = "float64"
  )
  z <- SingleR::SingleR(
    test = x[80:1, 25:48],
    ref = x[, 1:24],
    labels = ref$group,
    de.method = "classic",
    de.n = 5L,
    prune = FALSE
  )
  expect_warning(
    result <- RunSingleR(
      query,
      ref,
      ref_group = "group",
      de.method = "classic",
      de.n = 5L,
      prune = FALSE,
      verbose = FALSE
    ),
    "Data type is unknown"
  )
  expect_identical(unname(result$singler_annotation), unname(z$labels))
  expected <- z$scores[cbind(
    seq_along(z$labels),
    match(z$labels, colnames(z$scores))
  )]
  expect_identical(unname(result$singler_score), unname(expected))
})

test_that("Feather batch lengths handle more than one record batch and truncated input", {
  skip_if_not_installed("arrow")
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  x <- data.frame(motifs = paste0("m", 1:37), r1 = 1:37)
  arrow::write_feather(x, path, chunk_size = 10L)
  expect_identical(feather_batch_rows(path), 37)
  writeBin(charToRaw("ARROW1"), path)
  expect_null(feather_batch_rows(path))
  writeBin(raw(32L), path)
  expect_null(feather_batch_rows(path))
})

test_that("sparse tile bounds account for repeated rows and columns", {
  skip_if_not_installed("thismatrix")
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  x <- Matrix::sparseMatrix(i = 1:3, j = 1:3, x = 1:3)
  dm <- thismatrix::write_disk_matrix(x, path)
  expect_equal(disk_sparse_bound(dm), 3)
  expect_identical(disk_sparse_bound(dm[c(1, 1), , drop = FALSE]), Inf)
  expect_identical(disk_sparse_bound(dm[, c(1, 1), drop = FALSE]), Inf)
})
