test_that("DynamicHeatmap cell union matches the legacy per-cell NA scan", {
  cells <- paste0("Cell", 1:8)
  metadata <- data.frame(
    lineage_a = c(0.1, NA, 0.3, NA, NA, 0.6, NA, 0.8),
    lineage_b = c(NA, 0.2, 0.4, NA, NA, NA, 0.7, 0.9),
    other = seq_along(cells),
    row.names = cells
  )
  legacy <- unique(cells[apply(
    metadata[, c("lineage_a", "lineage_b"), drop = FALSE],
    1,
    function(x) !all(is.na(x))
  )])

  expect_identical(
    dynamic_heatmap_cell_union(cells, metadata, c("lineage_a", "lineage_b")),
    legacy
  )
})

test_that("DynamicHeatmap aligns library sizes before ordering lineage cells", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  cells <- paste0("Cell", seq_len(24))
  i <- seq_along(cells)
  counts <- rbind(Gene1 = (3L + i %% 3L) * i, Gene2 = (5L + i %% 5L) * i)
  colnames(counts) <- cells
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  object$lineage <- c(rev(seq_len(21)), NA, NA, NA)
  sizes <- setNames(100L * i, cells)
  draw <- function(libsize) {
    DynamicHeatmap(
      object,
      features = rownames(counts),
      lineages = "lineage",
      use_fitted = FALSE,
      libsize = libsize,
      exp_method = "raw",
      raster_by_magick = FALSE,
      verbose = FALSE
    )
  }
  original <- draw(sizes)
  reversed <- draw(rev(sizes))
  expect_identical(reversed$matrix, original$matrix)
  expect_identical(reversed$cell_order, original$cell_order)
  ordered <- rev(seq_len(21))
  expect_equal(
    unname(reversed$matrix["Gene1", ]),
    unname(counts["Gene1", ordered] / sizes[ordered]) * stats::median(colSums(counts))
  )
})
