test_that("FeatureStatPlot proceeds without prompts in non-interactive sessions", {
  data("pancreas_sub", package = "scop")
  cells <- colnames(pancreas_sub)[1:50]
  stat_by <- head(rownames(pancreas_sub), 55)

  expect_false(interactive())
  p <- suppressWarnings(FeatureStatPlot(
    pancreas_sub,
    stat.by = stat_by,
    group.by = "CellType",
    cells = cells,
    layer = "counts"
  ))
  expect_false(is.null(p))
})

test_that("spatial_dim_continuous_scale respects upper_quantile and squish", {
  vals <- 1:100
  sc99 <- getFromNamespace("spatial_dim_continuous_scale", "scop")(
    vals,
    colors = c("blue", "red"),
    upper_quantile = 0.99
  )
  sc100 <- getFromNamespace("spatial_dim_continuous_scale", "scop")(
    vals,
    colors = c("blue", "red"),
    upper_quantile = 1
  )
  expect_equal(unname(sc99$limits), c(1, 99.01))
  expect_equal(unname(sc100$limits), c(1, 100))
  expect_equal(sc99$oob(c(-10, 50, 150), range = c(0, 100)), c(0, 50, 100))
})

test_that("continuous guides share a frame and respect plot-specific settings", {
  guide <- plot_colorbar(order = 2, title = "Score")
  style <- guide$params$theme
  expect_identical(style$legend.frame$colour, "grey55")
  expect_identical(style$legend.ticks$colour, style$legend.frame$colour)
  expect_equal(style$legend.key.size, grid::unit(4, "mm"))
  expect_equal(guide$params$order, 2)
  expect_identical(guide$params$title, "Score")
  border <- ggplot2::element_rect(colour = "grey30", linewidth = 0.5)
  custom <- plot_colorbar(theme = ggplot2::theme(legend.frame = border))
  expect_identical(custom$params$theme$legend.frame$colour, "grey30")
  expect_identical(custom$params$theme$legend.ticks$colour, "grey55")
  horizontal <- plot_colorbar(horizontal = TRUE)$params$theme
  expect_equal(horizontal$legend.key.width, grid::unit(36, "mm"))
  expect_equal(horizontal$legend.key.height, style$legend.key.size)
  for (side in c("right", "bottom")) {
    p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg, colour = hp)) +
      ggplot2::geom_point() +
      ggplot2::scale_colour_gradient(
        guide = plot_colorbar(horizontal = side == "bottom")
      ) +
      ggplot2::theme(legend.position = side)
    expect_silent(layout <- ggplot2::ggplotGrob(p))
    box <- layout$grobs[[match(paste0("guide-box-", side), layout$layout$name)]]
    guide <- box$grobs[[1]]
    bar <- guide$layout[guide$layout$name == "bar", ]
    width <- grid::convertWidth(guide$widths[bar$l], "mm", valueOnly = TRUE)
    height <- grid::convertHeight(guide$heights[bar$t], "mm", valueOnly = TRUE)
    if (side == "bottom") {
      expect_gt(width, height)
    } else {
      expect_gt(height, width)
    }
  }
})

test_that("ATACRegion plots, DeconvolutionPlot numeric annotations, and heatmap discrete legends stay visually consistent", {
  x <- structure(
    list(
      matrices = list(
        a = matrix(
          c(2, 4, 6, 8),
          2,
          dimnames = list(c("r1", "r2"), c("-1000", "1000"))
        ),
        b = matrix(
          c(1, 3, 5, 7),
          2,
          dimnames = list(c("r1", "r2"), c("-1000", "1000"))
        )
      ),
      positions = c(-1000, 1000),
      bin.widths = c(100, 100),
      cells.per.group = c(a = 2, b = 2)
    ),
    class = c("atac_regions", "list")
  )
  heat <- ATACRegionHeatmap(x)
  fill_scale <- heat$scales$get_scales("fill")
  expect_identical(fill_scale$guide$params$theme$legend.frame$colour, "grey55")
  curve <- ATACRegionPlot(x)
  expect_identical(curve$theme$panel.grid.major$linetype, "dashed")
  expect_identical(
    unname(curve$scales$get_scales("colour")$palette(2L)),
    unname(palette_colors(c("a", "b"), palette = "Chinese"))
  )

  skip_if_not_installed("ComplexHeatmap")
  lgd <- heatmap_discrete_legend(
    title = "Group",
    labels = c("A", "B"),
    fill = palette_colors(c("A", "B"), palette = "Chinese"),
    border = TRUE,
    border_color = "grey55"
  )
  expect_s4_class(lgd, "Legends")

  props <- matrix(
    c(0.7, 0.3, 0.4, 0.6),
    nrow = 2L,
    dimnames = list(c("Alpha", "Beta"), c("S1", "S2"))
  )
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      counts = matrix(1, 2, 2, dimnames = list(c("G1", "G2"), c("S1", "S2")))
    ),
    colData = S4Vectors::DataFrame(
      Score = c(0.1, 0.9),
      row.names = c("S1", "S2")
    )
  )
  S4Vectors::metadata(se)$Deconvolution <- list(proportions = props)
  ht <- DeconvolutionPlot(
    se,
    res = data.frame(
      cell_type = c("Alpha", "Beta", "Alpha", "Beta"),
      sample = c("S1", "S1", "S2", "S2"),
      proportion = as.vector(props)
    ),
    plot_type = "heatmap",
    sample_annotation = "Score"
  )
  expect_identical(ht@matrix_param$border_gp$col, "grey55")
  score_anno <- ht@top_annotation@anno_list$Score
  expect_true(is.function(score_anno@color_mapping@col_fun))
  expect_identical(
    substr(unname(score_anno@color_mapping@col_fun(c(0.1, 0.9))), 1L, 7L),
    unname(palette_colors(palette = "Blues", type = "continuous")[c(1L, 100L)])
  )
})
