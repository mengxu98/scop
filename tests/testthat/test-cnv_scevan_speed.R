test_that("SCEVAN shares ranks without changing tied Wilcoxon scores or per-cell FDR", {
  x <- outer(1:120, 1:9, function(g, c) (g * c + g %% 7) %% 19)
  dimnames(x) <- list(paste0("g", 1:120), paste0("c", 1:9))
  x[1, ] <- 3
  sets <- list(
    first = c(rownames(x)[1:13], "missing"),
    second = rownames(x)[9:37],
    third = rownames(x)[71:75],
    too_small = rownames(x)[1:5]
  )
  actual <- scevan_mww_scores(as.data.frame(x), sets)
  y <- (x - rowMeans(x)) / apply(x, 1L, stats::sd)
  y <- y[is.finite(y[, 1]), ]
  p <- nes <- matrix(NA_real_, 3L, ncol(y), dimnames = list(names(sets)[1:3], colnames(y)))
  for (j in seq_len(ncol(y))) {
    ranked <- sort(y[, j], decreasing = TRUE)
    for (k in seq_len(3L)) {
      hit <- intersect(sets[[k]], names(ranked))
      other <- setdiff(names(ranked), hit)
      test <- stats::wilcox.test(ranked[hit], ranked[other])
      p[k, j] <- test$p.value
      effect <- unname(test$statistic) / length(hit) / length(other)
      nes[k, j] <- log2(effect / (1 - effect))
    }
  }
  expect_equal(actual$NES, nes, tolerance = 1e-12)
  expect_equal(actual$pValue, p, tolerance = 1e-12)
  expect_equal(actual$FDR, apply(p, 2, stats::p.adjust, method = "fdr"), tolerance = 1e-12)
  expect_null(scevan_mww_scores(x[1:40, ], sets))
  sets$first <- c(sets$first, "g4")
  expect_null(scevan_mww_scores(x, sets))
})

test_that("SCEVAN respects manual references and nonstandard signatures", {
  stub <- function(count_mtx, norm_cell, SCEVANsignatures) NULL
  expect_null(scevan_reference_cells(stub, list(norm_cell = "A")))
  expect_null(scevan_reference_cells(stub, list(AdditionalGeneSets = list("A"))))
  expect_null(scevan_reference_cells(stub, list(organism = "mouse")))
  expect_null(scevan_reference_cells(stub, list(SCEVANsignatures = FALSE)))
  expect_null(scevan_reference_cells(function(count_mtx) NULL, list()))
})

test_that("SCEVAN automatic fallback reports the actual backend and preserves user references", {
  x <- matrix(
    1:6,
    nrow = 2L,
    dimnames = list(c("gene1", "gene2"), c("cell1", "cell2", "cell3"))
  )
  calls <- 0L
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(pkg, fun) {
      expect_identical(c(pkg, fun), c("SCEVAN", "pipelineCNA"))
      function(count_mtx, norm_cell = NULL, SCEVANsignatures = TRUE) {
        calls <<- calls + 1L
        expect_identical(norm_cell, "cell1")
        list(cnv_matrix = count_mtx)
      }
    }
  )
  for (backend in c("original", "auto")) {
    out <- cnv_run_scevan(x, backend = backend, reference_cells = "cell1")
    expect_identical(out$actual_backend, "original")
    expect_identical(out$cnv_matrix, x)
  }
  expect_error(
    cnv_run_scevan(x, backend = "accelerated", reference_cells = "cell1"),
    "automatic reference"
  )
  expect_identical(calls, 2L)
})
