test_that("chromosome smoothing normalizes truncated triangles and never crosses a boundary", {
  set.seed(151)
  sizes <- c(1L, 2L, 5L, 11L, 127L, 600L)
  x <- matrix(runif(sum(sizes) * 4, -3, 3), ncol = 4)
  dimnames(x) <- list(paste0("g", seq_len(nrow(x))), LETTERS[1:4])
  x[1L, ] <- 0
  indices <- split(seq_len(nrow(x)), rep(seq_along(sizes), sizes))
  for (width in c(3L, 5L, 11L, 101L)) {
    expected <- x
    for (idx in indices) {
      for (i in idx) {
        weights <- pmax(0, (width + 1) / 2 - abs(idx - i))
        expected[i, ] <- colSums(x[idx, , drop = FALSE] * weights) / sum(weights)
      }
    }
    expect_equal(cnv_pyramid_cpp(x, sizes, width), expected, tolerance = 1e-10)
  }
  expect_error(cnv_pyramid_cpp(x, sizes, 4L), "odd")
  expect_error(cnv_pyramid_cpp(x, c(2L, 4L), 3L), "lengths")
})

test_that("inferCNV keeps zero-depth residuals neutral after filtering", {
  x <- matrix(c(1, NaN, 3, 2, NaN, 8, 7, 3), nrow = 2L)
  expected <- matrix(c(-1, 0, 1, 0, 0, 0, 3, 0), nrow = 2L)
  expect_identical(cnv_infercnv_center(x, 1:2), expected)
  expect_error(cnv_infercnv_center(x, integer()), "reference cells")
})

test_that("genomic windows reuse clipped residuals including repeated genes", {
  counts <- matrix(c(1, 0, 7, 8, 12, 2, 1, 6), nrow = 4L)
  centers <- colMeans(counts)
  ref <- c(0, -1, 1, 0.1)
  windows <- list(c(1L, 2L, 2L), c(2L, 3L), 4L)
  values <- sweep(counts, 2L, centers) - ref
  values[values < -3] <- -3
  values[values > 3] <- 3
  expected <- t(vapply(windows, function(i) colMeans(values[i, , drop = FALSE]), numeric(2)))
  actual <- cnv_window_scores_cpp(counts, centers, ref, unlist(windows), cumsum(lengths(windows)))
  expect_identical(actual, expected)
  expect_error(cnv_window_scores_cpp(counts, centers, ref, 0L, 1L), "out of range")
  expect_error(cnv_window_scores_cpp(counts, centers, ref, 1L, c(0L, 1L)), "nonempty")
  expect_error(cnv_window_scores_cpp(counts, centers[1L], ref, 1L, 1L), "dimensions")
})

test_that("explicit backend and worker options do not override incompatible runs", {
  x <- Seurat::CreateSeuratObject(Matrix::Matrix(
    1:6, 3L,
    sparse = TRUE, dimnames = list(letters[1:3], c("one", "two"))
  ))
  expect_error(RunCNV(x, backend = "invalid"), "arg")
  expect_error(RunCNV(x, method = "numbat", cores = 0), "positive")
  expect_error(RunCNV(x, method = "numbat", cores = 2, ncores = 1), "either")
  expect_error(RunCNV(x, method = "numbat", backend = "original", cores = 2), "cores")
  expect_error(RunCNV(x, method = "scevan", backend = "cpp"), "requires")
  expect_error(RunCNV(x, method = "copykat", cores = 3), "Numbat")
  expect_false(cnv_infercnv_supported(function(...) NULL, list()))
  expect_null(cnv_fastcnv_plan(function(...) NULL, list()))
})

test_that("programmatic CNV calls preserve metadata without embedding input values", {
  x <- Seurat::CreateSeuratObject(Matrix::Matrix(
    1:6, 3L,
    sparse = TRUE, dimnames = list(letters[1:3], c("one", "two"))
  ))
  testthat::local_mocked_bindings(cnv_run_model = function(counts, ...) {
    list(cnv_matrix = as.matrix(counts), actual_backend = "accelerated")
  })
  out <- do.call(RunCNV, list(object = x, method = "copykat", verbose = FALSE))
  expect_identical(out@tools$CNV$methods$copykat$parameters$backend, "accelerated")
  cmd <- out@commands[["RunCNV.RNA"]]
  expect_identical(cmd@params$method, "copykat")
  expect_identical(cmd@assay.used, "RNA")
  expect_lt(sum(nchar(cmd@call.string)), 250L)
  expect_match(cmd@call.string[1], "RunCNV")
})

test_that("Numbat workers reject unknown references and keep the private binding local", {
  # Use a lightweight worker in place of the expensive likelihood calculation.
  lookup <- function(...) "native"
  call_runner <- function(...) get_exp_post(...)
  environment(call_runner) <- list2env(list(get_exp_post = lookup), parent = environment())
  pool <- list(1L, 2L)
  run <- cnv_numbat_parallel(call_runner, pool)
  expect_identical(call_runner(), "native")
  expect_identical(environment(call_runner)$get_exp_post, lookup)
  x <- matrix(1:9, nrow = 3, dimnames = list(letters[1:3], LETTERS[1:3]))
  expect_error(
    run(NULL, x, NULL, NULL, sc_refs = c(bad = "normal")),
    "reference cell IDs"
  )
  expect_identical(call_runner(), "native")
})

test_that("fastCNV reference indices cannot shift when annotations are missing", {
  x <- Seurat::CreateSeuratObject(Matrix::Matrix(
    1:6, 3L,
    sparse = TRUE, dimnames = list(letters[1:3], c("one", "two"))
  ))
  x$group <- c(NA_character_, "normal")
  expect_error(cnv_reference_cells(x, "fastCNV", "group", "normal"), "non-missing")
  expect_identical(cnv_reference_cells(x, "infercnv", "group", "normal"), "two")
  labels <- c("A", "B")
  annotations <- list(rep(rev(labels), 5L), rep(rev(labels), 5L))
  expect_null(cnv_fastcnv_refs(annotations, labels, TRUE))
  expected <- list(seq(2L, 10L, 2L), seq(1L, 9L, 2L))
  expect_identical(cnv_fastcnv_refs(annotations, labels, FALSE), list(expected, expected))
  annotations[[2]] <- rev(annotations[[2]])
  expect_identical(cnv_fastcnv_refs(annotations, labels, TRUE), list(expected, rev(expected)))
  annotations[[2]][1] <- NA_character_
  expect_null(cnv_fastcnv_refs(annotations, labels, TRUE))
})
