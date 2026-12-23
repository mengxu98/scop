make_cell_stat_srt <- function() {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::sparseMatrix(
      i = rep(1:2, each = 6),
      j = rep(1:6, times = 2),
      x = rep(1, 12),
      dims = c(2, 6),
      dimnames = list(c("gene1", "gene2"), paste0("cell", 1:6))
    )
  )
  srt$celltype <- c("A", "B", "A", "B", "C", "C")
  srt$group <- c("E1", "E1", "E2", "E2", "E3", "E3")
  srt
}

test_that("CellStatPlot validates chord stat.by length", {
  srt <- make_cell_stat_srt()

  expect_error(
    CellStatPlot(srt, stat.by = "celltype", plot_type = "chord"),
    "exactly two metadata columns"
  )
})

test_that("sankey selections preserve unweighted rows and explicit weights", {
  data <- data.frame(
    Group = c("A", "A", "B"),
    Type = c("X", "Y", "X"),
    weight = c(1, 2, 3)
  )
  unweighted <- thisplot::make_long(data, Group, Type, value = NULL)
  weighted <- thisplot::make_long(data, Group, Type, value = weight)
  expect_identical(
    as.character(unweighted$node),
    c("A", "X", "A", "Y", "B", "X")
  )
  expect_identical(
    as.character(unweighted$next_node),
    c("X", NA, "Y", NA, "X", NA)
  )
  expect_false("value" %in% names(unweighted))
  expect_equal(weighted$value, rep(data$weight, each = 2))
  expect_equal(weighted[names(unweighted)], unweighted)
  expect_equal(
    thisplot::make_long(data, Group = Group, Type = Type),
    unweighted
  )

  object <- make_cell_stat_srt()
  before <- object
  plot <- CellStatPlot(
    object,
    stat.by = c("celltype", "group"),
    plot_type = "sankey",
    stat_type = "count"
  )
  expect_s3_class(plot, "patchwork")
  expect_identical(object, before)
})
