test_that("cell density preserves global cutoffs and ranks within each split", {
  skip_if_not_installed("ggridges")
  counts <- rbind(gene = c(3, 1, 3, 2, 5, 6, 99, 0), other = 1:8)
  colnames(counts) <- paste0("cell", 1:8)
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt$score <- c(2, 4, Inf, -Inf, 9, NA, -8, 8)
  srt$group <- factor(rep(c("a", "b"), 4L), levels = c("b", "a"))
  srt$batch <- factor(rep(c("one", "two"), each = 4L))
  draw <- function(...) {
    CellDensityPlot(
      srt, c("score", "gene"),
      layer = "counts",
      group.by = "group", split.by = "batch",
      cells = colnames(srt)[1:6], combine = FALSE, verbose = FALSE,
      ...
    )
  }
  shared <- draw(same.y.lims = TRUE, y.min = -1, decreasing = TRUE)
  expect_identical(names(shared), c(
    "score:group:one", "score:group:two",
    "gene:group:one", "gene:group:two"
  ))
  for (p in shared) {
    expect_equal(p$scales$get_scales("x")$limits, c(-1, 99))
  }
  expect_equal(shared[[1]]$data$value, c(2, 4, 4, 2))
  expect_identical(shared[[2]]$data$cell, "cell5")
  expect_identical(levels(shared[[3]]$data$order), c("a", "b"))
  ranked <- draw(x_order = "rank", reverse = TRUE)
  expect_equal(ranked[[3]]$data$value, c(3.5, 1, 3.5, 2))
  expect_equal(ranked[[3]]$scales$get_scales("x")$limits, c(-3.5, -1))
  expect_identical(levels(ranked[[3]]$data$order), c("a", "b"))
})
