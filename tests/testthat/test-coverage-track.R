test_that("coverage RNA detection follows plotted cell groups", {
  groups <- factor(c("B", "T", "B", "T", "M"), levels = c("T", "B", "M"))
  cells <- paste0("cell", seq_along(groups))
  values <- data.frame(
    group = rep(groups[1:4], each = 2),
    position = rep(1:2, 4),
    coverage = 1:8
  )
  at <- ggplot2::ggplot(
    values, ggplot2::aes(position, coverage, fill = group)
  ) + ggplot2::geom_area() + ggplot2::facet_wrap(ggplot2::vars(group), ncol = 1)
  stack <- patchwork::wrap_plots(at, at, ncol = 1, heights = c(10, 2))
  wrapped <- patchwork::wrap_plots(list(stack))
  detected <- stats::setNames(c(FALSE, FALSE, TRUE, FALSE, TRUE), cells)
  result <- coverage_track_summary(
    wrapped, detected, groups, cells, "TYMP", "Chinese", NULL, FALSE
  )
  expect_identical(as.character(result[[2]]$data$group), c("T", "B"))
  expect_identical(result[[2]]$data$detected, c(0, 50))
  expect_identical(result[[1]]$data, values)
  expect_identical(result[[3]]$data, values)
  expect_null(coverage_track_summary(
    wrapped, detected[cells[c(1, 3)]], groups, cells, "TYMP", "Chinese", NULL, FALSE
  ))
})
