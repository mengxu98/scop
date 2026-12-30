test_that("Waddington-OT reads intermediate time points once", {
  set.seed(159)
  x <- matrix(
    rpois(40 * 48, 2),
    40,
    dimnames = list(paste0("g", 1:40), paste0("c", 1:48))
  )
  dm <- thismatrix::write_disk_matrix(x, tempfile())
  run <- function(z) {
    s <- SeuratObject::CreateSeuratObject(z)
    cellrank_wot_maps(
      s,
      "RNA",
      "counts",
      "time",
      1L,
      NULL,
      TRUE,
      FALSE,
      time = rep(1:4, 12),
      raw = TRUE
    )
  }
  expected <- run(Matrix::Matrix(x, sparse = TRUE))
  reads <- 0L
  original <- disk_transpose
  testthat::local_mocked_bindings(
    disk_transpose = function(x, ...) {
      reads <<- reads + 1L
      original(x, ...)
    },
    .package = "scop"
  )
  expect_identical(run(dm), expected)
  expect_identical(reads, 4L)
})
