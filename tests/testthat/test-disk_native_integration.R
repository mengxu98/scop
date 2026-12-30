test_that("DEM preserves signed ranks with sparse zeros and reordered regions", {
  skip_if_not_installed("thismatrix")
  set.seed(44)
  x <- matrix(sample(-3:4, 700, TRUE), 100, 7)
  x[1:40, 1] <- 9
  x[41:80, 1] <- 1
  dimnames(x) <- list(paste0("p", 1:100), paste0("m", 1:7))
  order <- c(40:1, 80:41)
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  sparse <- methods::as(x, "dgCMatrix")
  z <- kernel$dem_statistics(sparse, 40L, order)
  stats <- apply(x[order, ], 2L, function(y) {
    (sum(rank(y)[1:40]) - 40 * 81 / 2) / sqrt(40^2 * 81 / 12)
  })
  expect_identical(z[3, ], unname(stats))
  p <- list(
    scores = x,
    foreground = rownames(x)[40:1],
    background = rownames(x)[80:41]
  )
  ref <- motif_enrichment(p)
  p$scores <- thismatrix::write_disk_matrix(
    sparse,
    tempfile(),
    dtype = "float64",
    block_cols = 2
  )
  expect_identical(motif_enrichment(p), ref)
  expect_error(kernel$dem_statistics(sparse, 40L, c(order, 101L)), "region")
})

test_that("Feather projections preserve motif and region order across blocks", {
  skip_if_not_installed("arrow")
  set.seed(77)
  ids <- paste0("m", 1:141)
  peaks <- paste0("r", 1:220)
  x <- matrix(
    sample.int(7, length(ids) * length(peaks), TRUE),
    length(peaks),
    dimnames = list(peaks, ids)
  )
  x[1:60, 1] <- 12
  path <- tempfile(fileext = ".feather")
  arrow::write_feather(
    data.frame(t(x), motifs = ids, check.names = FALSE),
    path
  )
  on.exit(unlink(path), add = TRUE)
  p <- list(
    scores = x[, 141:1],
    foreground = peaks[60:1],
    background = peaks[200:61]
  )
  ref <- motif_enrichment(p)
  p$scores <- path
  p$motifs <- rev(ids)
  expect_identical(motif_enrichment(p), ref)
  p$motifs <- "unknown"
  expect_error(motif_enrichment(p), "motif IDs")
})

test_that("SingleR retains marker sets across blocks with global adjustment", {
  skip_if_not_installed("SingleR")
  skip_if_not_installed("scran")
  skip_if_not_installed("thismatrix")
  set.seed(810)
  g <- rep(c("a", "b", "c"), each = 20)
  x <- matrix(rpois(4107 * 60, .12), 4107)
  for (j in 1:3) {
    x[4091:4095 + (j - 1) * 5, g == letters[j]] <- 12
  }
  dimnames(x) <- list(paste0("g", 1:4107), paste0("c", 1:60))
  x <- methods::as(x, "dgCMatrix")
  dm <- thismatrix::write_disk_matrix(x, tempfile())
  for (method in c("classic", "wilcox", "t")) {
    ref <- SingleR::trainSingleR(x, g, de.method = method, de.n = 5L)
    got <- singler_markers(dm, factor(g), method, 5L, 1L)
    expect_identical(
      unname(sort(unique(unlist(got)))),
      unname(sort(ref$markers$unique))
    )
  }
})
