test_that("Poisson lookup preserves ordered sums for mixed count levels", {
  rows <- list(
    c(255, 1, 256, 2, 1, 257, 255, 2, 1),
    c(65536, 1, 255, 0, 65535, 2, 1, 65536),
    c(1.25, 1, 2.75, 255, 256, 1, 1.25)
  )
  band <- list(p = c(0L, cumsum(lengths(rows))), x = unlist(rows))
  expected <- unlist(lapply(rows, function(x) {
    vapply(
      sort(unique(x)),
      function(q) {
        total <- 0
        for (v in x) {
          total <- total + stats::ppois(q, v + 0.5)
        }
        total / length(x)
      },
      numeric(1)
    )
  }))
  kernel <- Rcpp::Module("ordered_gsva_kernel", PACKAGE = "scop")
  for (threads in c(1L, 3L)) {
    result <- kernel$levels(band, TRUE, threads)
    expect_identical(result$cdf, expected)
  }
})

test_that("ordered Gaussian interpolation retains the in-memory rank walk", {
  set.seed(504)
  x <- matrix(sample(c(0, 1, 1, 1, 2, 3), 32 * 8500, TRUE), 32)
  x[32, ] <- sample.int(25000, ncol(x), TRUE)
  x[, 1] <- 0
  dimnames(x) <- list(paste0("g", 1:32), paste0("c", 1:ncol(x)))
  path <- tempfile()
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(c(path, tmp), recursive = TRUE))
  dm <- thismatrix::normalize_disk_matrix(thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    path,
    block_cols = 512L
  ))
  levels <- disk_ordered_gsva(dm, "Gaussian", tmp, 3L)
  expect_true(any(levels$inverse > 0))
  sets <- list(first = rownames(x)[1:14], second = rownames(x)[17:30])
  expected <- run_gsva_scores(
    methods::as(dm, "dgCMatrix"),
    sets,
    "Gaussian",
    cores = 1L
  )
  expect_identical(run_gsva_scores(dm, sets, "Gaussian", cores = 3L), expected)
  small <- dm[, seq_len(700), drop = FALSE]
  expect_identical(
    gene_set_scoring_nonzero_rows(small),
    thismatrix::disk_matrix_stats(small)$row_pos_nnz > 0
  )
})

test_that("normalized markers preserve the input order and the full correction universe", {
  set.seed(91)
  m <- matrix(sample(c(0, 0, 0, 1:6), 60 * 300, TRUE), 60)
  m[1, ] <- 0
  m[, 3] <- 0
  dimnames(m) <- list(paste0("g", 1:60), paste0("c", 1:300))
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  raw <- methods::as(m, "dgCMatrix")
  dm <- thismatrix::write_disk_matrix(raw, path, block_cols = 19L)
  x <- thismatrix::normalize_disk_matrix(dm)
  disk <- SeuratObject::CreateSeuratObject(dm)
  memory <- SeuratObject::CreateSeuratObject(raw)
  disk[["RNA"]]$data <- x
  memory[["RNA"]]$data <- methods::as(x, "dgCMatrix")
  cells <- sample(colnames(m), 158)
  for (thr in c(0, 2, 4.5)) {
    run <- function(s) {
      FindExpressedMarkers(
        s,
        cells.1 = cells,
        features = rownames(m)[60:1],
        min.expression = thr,
        min.pct = 0,
        logfc.threshold = 0,
        cores = 3L,
        verbose = FALSE
      )
    }
    expect_identical(run(disk), run(memory))
  }
})
