test_that("Scissor disk correlations match joint quantile normalization", {
  skip_if_not_installed("preprocessCore")
  set.seed(103)
  x <- matrix(
    sample(c(0, 0, 0, 1, 2, 3.5, 10), 97 * 300, TRUE),
    97,
    dimnames = list(paste0("g", 1:97), paste0("c", 1:300))
  )
  bulk <- x[, 1:12]
  cells <- x[, 13:300]
  dm <- thismatrix::write_disk_matrix(cells, tempfile(), dtype = "float64")
  z <- preprocessCore::normalize.quantiles(x)
  dimnames(z) <- dimnames(x)
  expect_identical(
    scissor_block_correlations(bulk, dm),
    stats::cor(z[, 1:12], z[, 13:300])
  )
  expect_identical(
    scissor_block_correlations(bulk, cells),
    stats::cor(z[, 1:12], z[, 13:300])
  )
  expect_identical(
    scissor_block_correlations(bulk, methods::as(cells, "dgCMatrix")),
    stats::cor(z[, 1:12], z[, 13:300])
  )
  bulk[1, 1] <- Inf
  expect_error(scissor_block_correlations(bulk, dm), "finite")
})

test_that("Scissor cached and uncached ranks agree on signed ties", {
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  for (n in c(1L, 2L, 11L, 12L, 71L)) {
    x <- cbind(rep(0, n), rep(-1, n), rep_len(c(-3, 0, 0, 0, 4, 4), n))
    dimnames(x) <- list(paste0("g", seq_len(n)), c("a", "b", "c"))
    for (divisor in c(1, 7)) {
      start <- seq_len(n) / 3
      cached <- kernel$quantile_cache(x, start, divisor)
      target <- kernel$quantile_target(x, start, divisor)
      expect_identical(cached$target, target)
      expect_identical(
        kernel$quantile_decode(cached$ranks, target),
        kernel$quantile_apply(x, target)
      )
    }
  }
  expect_error(kernel$quantile_decode(matrix(NA_integer_, 1, 1), 0), "rank")
  expect_error(kernel$quantile_cache(matrix(Inf, 1, 1), 0, 1), "finite")
})

test_that("Compact quantile ranks preserve structural zeros and signed values", {
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  x <- matrix(0, 83, 8)
  x[c(1, 2, 7, 82), 2] <- c(-4, -4, .1, 3)
  x[c(3, 6, 10), 4] <- c(-1, 1, 1)
  part <- kernel$quantile_cache(x, numeric(nrow(x)), 8)
  expect_lt(length(part$ranks), length(x))
  expect_identical(part$target, kernel$quantile_target(x, numeric(nrow(x)), 8))
  expect_identical(
    kernel$quantile_decode(part$ranks, part$target),
    kernel$quantile_apply(x, part$target)
  )
  bad <- part$ranks
  bad[3, 2] <- -1L
  expect_error(kernel$quantile_decode(bad, part$target), "row")
  bad[2, 2] <- .Machine$integer.max
  expect_error(kernel$quantile_decode(bad, part$target), "count")
})

test_that("Scissor selects common bulk genes before conversion", {
  x <- matrix(
    seq_len(300) %% 17,
    30,
    dimnames = list(paste0("g", 1:30), paste0("s", 1:10))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  sparse <- methods::as(x, "dgCMatrix")
  expect_identical(scissor_bulk_matrix(d), d)
  expect_identical(scissor_bulk_matrix(sparse), sparse)
  cells <- d[c(10:4, 15:18), 5:10, drop = FALSE]
  s <- SeuratObject::CreateSeuratObject(cells)
  graph <- Matrix::Diagonal(ncol(cells), x = 1)
  dimnames(graph) <- rep(list(colnames(cells)), 2)
  s[["RNA_snn"]] <- SeuratObject::as.Graph(methods::as(graph, "generalMatrix"))
  build <- function(b) {
    scissor_build_inputs(
      s,
      b,
      cells,
      "RNA",
      NULL,
      "RNA_snn",
      1:2,
      5,
      FALSE,
      retain_expression = FALSE
    )
  }
  ref <- build(x)
  expect_identical(build(d), ref)
  expect_identical(build(sparse), ref)
  expect_identical(
    ref$summary$features,
    intersect(rownames(x), rownames(cells))
  )
})

test_that("Scissor graph reuse skips directed neighbors and incomplete graphs", {
  x <- matrix(
    seq_len(60) %% 7,
    10,
    dimnames = list(paste0("g", 1:10), paste0("c", 1:6))
  )
  s <- SeuratObject::CreateSeuratObject(methods::as(x, "dgCMatrix"))
  g <- Matrix::sparseMatrix(
    i = 1:6,
    j = c(2:6, 1),
    x = 1,
    dimnames = rep(list(colnames(x)), 2)
  )
  s[["RNA_nn"]] <- SeuratObject::as.Graph(g)
  s[["Standardpca_SNN"]] <- SeuratObject::as.Graph(g + Matrix::t(g))
  s[["RNA_snn"]] <- SeuratObject::as.Graph(g[1:4, 1:4])
  run <- function(graph) scissor_network(s, x, "RNA", graph, 1:2, 5, FALSE)
  expect_identical(run(NULL)$graph, "Standardpca_SNN")
  expect_error(run("RNA_snn"), "cover all input cells")
  expect_error(run("missing"), "existing Seurat graph")
  s[["Standardpca_SNN"]] <- NULL
  s[["connectivities"]] <- SeuratObject::as.Graph(g + Matrix::t(g))
  expect_identical(run(NULL)$graph, "connectivities")
})
