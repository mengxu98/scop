test_that("coverage RNA detection follows plotted cell groups", {
  groups <- factor(c("B", "T", "B", "T", "M"), levels = c("T", "B", "M"))
  cells <- paste0("cell", seq_along(groups))
  values <- data.frame(
    group = rep(groups[1:4], each = 2),
    position = rep(1:2, 4),
    coverage = 1:8
  )
  at <- ggplot2::ggplot(
    values,
    ggplot2::aes(position, coverage, fill = group)
  ) +
    ggplot2::geom_area() +
    ggplot2::facet_wrap(ggplot2::vars(group), ncol = 1)
  stack <- patchwork::wrap_plots(at, at, ncol = 1, heights = c(10, 2))
  wrapped <- patchwork::wrap_plots(list(stack))
  detected <- stats::setNames(c(FALSE, FALSE, TRUE, FALSE, TRUE), cells)
  result <- coverage_track_summary(
    wrapped,
    detected,
    groups,
    cells,
    "TYMP",
    "Chinese",
    NULL,
    FALSE
  )
  expect_identical(as.character(result[[2]]$data$group), c("T", "B"))
  expect_identical(result[[2]]$data$detected, c(0, 50))
  expect_identical(result[[1]]$data, values)
  expect_identical(result[[3]]$data, values)
  expect_null(coverage_track_summary(
    wrapped,
    detected[cells[c(1, 3)]],
    groups,
    cells,
    "TYMP",
    "Chinese",
    NULL,
    FALSE
  ))
})

test_that("single coverage links use a compact neutral track without a score guide", {
  groups <- factor(c("B", "T"))
  cells <- c("b", "t")
  values <- data.frame(group = groups, position = 1:2, coverage = 1:2)
  coverage <- ggplot2::ggplot(
    values,
    ggplot2::aes(position, coverage, fill = group)
  ) +
    ggplot2::geom_area()
  arc <- data.frame(x = c(1, 2, 3), y = c(0, -1, 0), score = 0.34, group = 1L)
  draw <- function(d) {
    ggplot2::ggplot(d, ggplot2::aes(x, y, group = group, colour = score)) +
      ggplot2::geom_line() +
      ggplot2::geom_hline(yintercept = 0) +
      ggplot2::scale_color_gradient2() +
      ggplot2::labs(y = "Links")
  }
  detected <- stats::setNames(c(FALSE, TRUE), cells)
  make <- function(d, compact) {
    stack <- patchwork::wrap_plots(
      coverage,
      draw(d),
      ncol = 1,
      heights = c(10, 2)
    )
    coverage_track_summary(
      stack,
      detected,
      groups,
      cells,
      "TYMP",
      "Chinese",
      NULL,
      compact
    )
  }
  one <- make(arc, TRUE)
  expect_identical(one[[3]]$data, arc)
  expect_length(one[[3]]$layers, 1)
  expect_identical(one[[3]]$scales$get_scales("colour")$guide, "none")
  expect_identical(
    unique(ggplot2::ggplot_build(one[[3]])$data[[1]]$colour),
    "#565C61"
  )
  expect_identical(
    unique(ggplot2::ggplot_build(one[[3]])$data[[1]]$linewidth),
    0.42
  )
  expect_lt(one$patches$layout$heights[2], 2)
  expect_equal(make(arc, FALSE)$patches$layout$heights, c(10, 2))
  multiple <- make(rbind(arc, transform(arc, score = -0.34, group = 2L)), TRUE)
  expect_length(multiple[[3]]$layers, 2)
  expect_false(identical(
    multiple[[3]]$scales$get_scales("colour")$guide,
    "none"
  ))
})
