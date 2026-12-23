test_that("DeconvolutionPlot keeps stored values and requested sample order", {
  res <- data.frame(
    sample = rep(c("Sample1", "Sample2"), each = 2L),
    cell_type = rep(c("Alpha", "Beta"), times = 2L),
    proportion = c(1.4, 0.6, 0.8, 1.2),
    method = "CIBERSORT"
  )
  bar <- DeconvolutionPlot(
    res = res,
    plot_type = "bar",
    sample_order = c("Sample2", "Sample1"),
    cell_type_order = c("Beta", "Alpha")
  )
  expect_equal(sort(bar$data$abundance), sort(res$proportion))
  expect_identical(
    unique(as.character(bar$data$sample)),
    c("Sample2", "Sample1")
  )
  expect_identical(unique(as.character(bar$data$cell_type)), c("Beta", "Alpha"))
  boxes <- DeconvolutionPlot(res = res, plot_type = "box")
  expect_equal(sort(boxes$data$value), sort(res$proportion))
})

test_that("tAgePlot retains predictions, ordering and facet membership", {
  predictions <- data.frame(
    condition = rep(c("Young", "Aged"), each = 4),
    batch = rep(c("A", "B"), times = 4),
    Mouse_tAge = c(3.1, 4.2, 5.0, 4.6, 18.2, 20.1, 21.3, 19.6)
  )
  plot <- tAgePlot(predictions, group.by = "condition", split.by = "batch")
  expect_equal(sort(plot$data$value), sort(predictions$Mouse_tAge))
  expect_identical(levels(plot$data$group.by), c("Young", "Aged"))
  expect_identical(
    plot$data$batch,
    predictions$batch[match(plot$data$cells, rownames(predictions))]
  )
})

test_that("immune box plots retain abundance values and comparison groups", {
  abundance <- matrix(
    c(0.7, 0.3, 0.6, 0.4, 0.4, 0.6, 0.3, 0.7),
    ncol = 2,
    byrow = TRUE,
    dimnames = list(paste0("Sample", 1:4), c("T cells", "B cells"))
  )
  groups <- stats::setNames(
    c("Control", "Control", "Treated", "Treated"),
    rownames(abundance)
  )
  plot <- ImmuneAbundancePlot(
    immune.data = abundance,
    group.data = groups,
    group.by = "condition",
    plot_type = "box"
  )
  expect_equal(sort(plot$data$value), sort(as.numeric(abundance)))
  expect_identical(levels(plot$data$split.by), c("Control", "Treated"))
})

test_that("immune abundance bars only label explicitly supplied groups", {
  mat <- matrix(
    c(0.2, 0.3, 0.7, 0.8),
    nrow = 2L,
    dimnames = list(c("S1", "S2"), c("Type1", "Type2"))
  )
  implicit <- ImmuneAbundancePlot(
    immune.data = mat,
    plot_type = "bar",
    show_sample_names = TRUE
  )
  explicit <- ImmuneAbundancePlot(
    immune.data = mat,
    plot_type = "bar",
    show_sample_names = TRUE,
    group.data = data.frame(sample = rownames(mat), group = "All")
  )
  expect_equal(implicit$theme$axis.text.x$angle, 90)
  expect_equal(implicit$theme$axis.text.x$vjust, 0.5)
  expect_identical(implicit$data, explicit$data)
  expect_identical(
    ggplot2::ggplot_build(implicit)$data[[1L]],
    ggplot2::ggplot_build(explicit)$data[[1L]]
  )
  expect_false(any(grepl(
    "^strip-t",
    ggplot2::ggplotGrob(implicit)$layout$name
  )))
  expect_true(any(grepl("^strip-t", ggplot2::ggplotGrob(explicit)$layout$name)))
})

test_that("spatial deconvolution plots keep method, spot order, and missing proportions", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(
      1,
      2,
      3,
      dimnames = list(c("Gene1", "Gene2"), paste0("s", 1:3))
    ),
    sparse = TRUE
  ))
  x$condition <- c("one", "two", "three")
  expected <- rbind(
    s1 = c(Alpha = 0.7, Beta = 0.3),
    s2 = c(Alpha = NA, Beta = 0.4),
    s3 = c(Alpha = 0, Beta = 1)
  )
  x@tools$SPOTlight <- list(proportions = expected[c(3, 1, 2), ])
  x@tools$RCTD <- list(proportions = expected * 0.5)
  expect_error(
    DeconvolutionPlot(x, plot_type = "heatmap"),
    "explicit non-empty key"
  )
  expect_error(
    DeconvolutionPlot(x, tool_name = "not_stored"),
    "not a spatial deconvolution result"
  )
  heat <- DeconvolutionPlot(
    x,
    tool_name = "SPOTlight",
    plot_type = "heatmap",
    sample_order = c("s3", "s2", "s1"),
    sample_annotation = "condition",
    sample_split = "condition"
  )
  expect_identical(heat@matrix, t(expected[c(3, 2, 1), ]))
  expect_identical(
    as.character(heat@matrix_param$column_split[[1]]),
    c("three", "two", "one")
  )
  expect_true(!is.null(heat@top_annotation))
  expect_identical(unname(heat@matrix_color_mapping@na_col), "#FFFFFFFF")
  other <- DeconvolutionPlot(x, tool_name = "RCTD", plot_type = "heatmap")
  expect_identical(other@matrix, t(expected * 0.5))
  expect_warning(
    bar <- DeconvolutionPlot(x, tool_name = "SPOTlight"),
    "incomplete proportions"
  )
  expect_identical(unique(as.character(bar$data$sample)), c("s1", "s3"))
  expect_equal(sort(bar$data$abundance), sort(as.vector(expected[c(1, 3), ])))
  box <- DeconvolutionPlot(x, tool_name = "SPOTlight", plot_type = "box")
  expect_equal(sort(box$data$value), sort(as.vector(expected), na.last = NA))

  cyto <- expected
  cyto["s2", ] <- 0
  x@tools$CytoSPACE <- list(
    assigned_locations = data.frame(),
    fractional_abundances_by_spot = cyto
  )
  heat <- DeconvolutionPlot(x, tool_name = "CytoSPACE", plot_type = "heatmap")
  cyto["s2", ] <- NA_real_
  expect_identical(heat@matrix, t(cyto))

  raw <- data.frame(
    sample = "other",
    cell_type = "Alpha",
    proportion = 1.4,
    method = "raw"
  )
  expect_equal(
    DeconvolutionPlot(x, res = raw, tool_name = "SPOTlight")$data$abundance,
    1.4
  )

  x@tools$MissingID <- list(proportions = expected[-2, ])
  expect_error(
    DeconvolutionPlot(x, tool_name = "MissingID"),
    "stale or incomplete"
  )
  expect_error(
    DeconvolutionPlot(x, tool_name = "SPOTlight", sample_order = "s2"),
    "No spots have complete proportions"
  )
})
