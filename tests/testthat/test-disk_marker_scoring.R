test_that("DiskMatrix marker thresholds and sparse ranks preserve ties", {
  skip_if_not_installed("thismatrix")
  set.seed(517)
  x <- methods::as(
    matrix(sample(c(0, 0, 1:5), 31 * 125, replace = TRUE), 31),
    "dgCMatrix"
  )
  dimnames(x) <- list(paste0("g", 1:31), paste0("c", 1:125))
  x[1, ] <- 0
  x[2, ] <- 1
  x[, 13] <- 0
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  dm <- thismatrix::write_disk_matrix(x, path, block_cols = 17L)
  disk <- SeuratObject::CreateSeuratObject(dm)
  memory <- SeuratObject::CreateSeuratObject(x)
  for (threshold in c(0, 1, 2)) {
    run <- function(object) {
      FindExpressedMarkers(
        object,
        cells.1 = colnames(x)[seq(2, 124, 2)],
        layer = "counts",
        min.expression = threshold,
        logfc.threshold = 0,
        min.pct = 0,
        cores = 2L,
        verbose = FALSE
      )
    }
    expect_identical(run(disk), run(memory))
  }
  sets <- list(A = rownames(x)[1:13], B = rownames(x)[15:30])
  cells <- c(115L, 14L, 13L, 14L, 39:45, 1:8)
  view <- dm[, cells, drop = FALSE]
  blocks <- disk_scoring_blocks(view)
  expect_identical(sort(unlist(blocks, use.names = FALSE)), seq_along(cells))
  for (norm in c(FALSE, TRUE)) {
    expect_identical(
      run_ssgsea_scores(view, sets, normalize = norm, cores = 2L),
      run_ssgsea_scores(x[, cells], sets, normalize = norm)
    )
  }
})

test_that("DiskMatrix GSVA uses global distributions and original cell order", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("GSVA")
  set.seed(48)
  x <- methods::as(t(replicate(40, sample(rep(0:4, each = 20)))), "dgCMatrix")
  dimnames(x) <- list(paste0("g", 1:40), paste0("c", 1:100))
  x[1, ] <- 0
  x[2, ] <- 1
  x[3, ] <- 0
  x[3, 3] <- 2
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  dm <- thismatrix::write_disk_matrix(x, path, block_cols = 23L)
  sets <- list(A = rownames(x)[1:18], B = rownames(x)[20:31])
  cells <- sample(ncol(x))
  for (kernel in c("Gaussian", "none", "Poisson")) {
    expect_identical(
      run_gsva_scores(dm[, cells, drop = FALSE], sets, kernel, cores = 2L),
      run_gsva_scores(x[, cells], sets, kernel, cores = 1L)
    )
  }
  scratch <- tempfile()
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  prepared <- disk_gsva_prepare(dm, "none", 2L, scratch, budget = 90L)
  expect_identical(which(!prepared$keep), 1:3)
  for (part in prepared$parts) {
    block <- disk_gsva_read(part, seq_len(nrow(dm)))
    for (i in 4:6) {
      v <- x[i, ]
      expected <- numeric(length(v))
      expected[v > 0] <- rank(v[v > 0], ties.method = "max") / sum(v > 0)
      expect_identical(as.numeric(block[i, ]), expected[part$cells])
    }
  }
})
