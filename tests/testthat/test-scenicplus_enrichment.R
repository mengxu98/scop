test_that("DEM retains exact ties, strict ROC hits and query mappings", {
  x <- cbind(signal = c(rep(9, 24), rep(1, 24)), flat = rep(1, 48))
  rownames(x) <- paste0("r", 1:48)
  p <- list(
    scores = x,
    foreground = rownames(x)[1:24],
    background = rownames(x)[25:48]
  )
  z <- motif_enrichment(p)
  expect_identical(rownames(z$statistics), "signal")
  expect_identical(z$statistics$Motif_hit_thr, 9)
  expect_identical(z$statistics$Motif_hits, 0L)
  expect_gt(z$statistics$Adjusted_pval, 0)
  x[1, 1] <- 10
  p$scores <- thismatrix::write_disk_matrix(
    Matrix::Matrix(x, sparse = TRUE),
    tempfile()
  )
  p$regions_to_db <- data.frame(
    Query = c("r1", "r1", "r2"),
    Target = c("a", "b", "c")
  )
  expect_identical(as.numeric(motif_enrichment(p)$hits[, 1]), c(1, 1, 0))
  p$background <- p$foreground
  expect_error(motif_enrichment(p), "disjoint")
})

test_that("cisTarget uses zero-based AUC and the first maximum of the recovery curve", {
  x <- matrix(
    rep(20:29, 16),
    10,
    dimnames = list(paste0("r", 1:10), paste0("m", 1:16))
  )
  x[, 1] <- 0:9
  p <- list(rankings = x, total_regions = 1000, foreground = rownames(x))
  z <- motif_enrichment(p)
  expect_identical(rownames(z$statistics), "m1")
  expect_identical(z$statistics$AUC, 0.2)
  expect_equal(z$statistics$NES, sqrt(15), tolerance = 1e-14)
  expect_equal(z$statistics$Rank_at_max, 9)
  expect_identical(z$statistics$Motif_hits, 10L)
  p$rankings <- thismatrix::write_disk_matrix(
    Matrix::Matrix(x, sparse = TRUE),
    tempfile(),
    block_cols = 3
  )
  expect_identical(motif_enrichment(p), z)
  x[1, 2] <- -1
  p$rankings <- x
  expect_error(motif_enrichment(p), "zero-based")
  p$rankings <- x[, 3:16]
  expect_identical(nrow(motif_enrichment(p)$statistics), 0L)
})

test_that("SCENIC reads disk expression by edge genes in cell-by-gene orientation", {
  set.seed(201)
  x <- Matrix::rsparsematrix(120, 300, 0.2, rand.x = function(n) {
    sample.int(8, n, TRUE)
  })
  dimnames(x) <- list(paste0("c", 1:120), paste0("g", 1:300))
  edges <- data.frame(TF = c("g7", "g1", "g7"), target = c("g98", "g1", "g98"))
  dm <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 17)
  expect_identical(
    scenic_add_correlation(edges, dm),
    scenic_add_correlation(edges, x)
  )
})

test_that("scmap disk features retain official selection order", {
  skip_if_not_installed("scmap")
  set.seed(81)
  x <- Matrix::rsparsematrix(700, 96, 0.15, rand.x = function(n) {
    sample.int(7, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:700), paste0("c", 1:96))
  sce <- SingleCellExperiment::SingleCellExperiment(list(
    counts = x,
    logcounts = log1p(x)
  ))
  SummarizedExperiment::rowData(sce)$feature_symbol <- rownames(x)
  ref <- scmap::selectFeatures(sce, n_features = 100, suppress_plot = TRUE)
  selected <- scmap_disk_features(
    thismatrix::write_disk_matrix(x, tempfile()),
    thismatrix::write_disk_matrix(log1p(x), tempfile(), dtype = "float64"),
    100
  )
  expect_identical(
    selected,
    rownames(x)[SummarizedExperiment::rowData(ref)$scmap_features]
  )
})
