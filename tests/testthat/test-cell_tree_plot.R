test_that("annotation paths determine leaf counts and percentages", {
  skip_if_not_installed("ggforce")
  hierarchy <- c("major", "minor")
  annotations <- data.frame(
    major = c("B", "A", "A", "B", "A", "A/B"),
    minor = c("Shared", "Shared", "Shared", "Only", "B/C", "C")
  )
  result <- scop::CellTreePlot(annotations, hierarchy, return_data = TRUE)

  expect_s3_class(result$plot, "ggplot")
  expect_null(result$tracks)
  expect_equal(result$leaves$major, c("A", "A", "A/B", "B", "B"))
  expect_equal(result$leaves$minor, c("B/C", "Shared", "C", "Only", "Shared"))
  expect_equal(result$leaves$.count, c(1, 2, 1, 1, 1))
  expect_equal(result$leaves$.proportion, c(1, 2, 1, 1, 1) / 6)

  summary <- data.frame(
    major = c("B", "A"),
    minor = c("Shared", "Shared"),
    cells = c(0, 30)
  )
  weighted <- CellTreePlot(
    summary,
    hierarchy,
    count = "cells",
    return_data = TRUE
  )
  expect_equal(weighted$leaves$.count, c(30, 0))
  expect_equal(weighted$leaves$.proportion, c(1, 0))
})

test_that("rings use complete annotation paths and preserve missing values", {
  skip_if_not_installed("ggforce")
  hierarchy <- c("major", "minor")
  annotations <- data.frame(
    major = c("B", "A", "A"),
    minor = c("Shared", "Other", "Shared")
  )
  values <- data.frame(
    major = c("B", "A"),
    minor = c("Shared", "Shared"),
    RNA = c(0, 0.3),
    ATAC = c(-0.5, NA_real_)
  )
  result <- CellTreePlot(
    annotations,
    hierarchy,
    tracks = values,
    return_data = TRUE
  )
  expect_equal(result$tracks$major, c("A", "A", "B"))
  expect_equal(result$tracks$minor, c("Other", "Shared", "Shared"))
  expect_equal(result$tracks$RNA, c(NA_real_, 0.3, 0))
  expect_equal(result$tracks$ATAC, c(NA_real_, NA_real_, -0.5))
  fill_scale <- ggplot2::ggplot_build(result$plot)$plot$scales$get_scales(
    "fill"
  )
  expect_length(unique(fill_scale$map(c(NA_real_, 0))), 2L)
  breaks <- fill_scale$get_breaks()
  expect_length(breaks, 3L)
  expect_lt(breaks[[1L]], 0)
  expect_equal(breaks, c(-breaks[[3L]], 0, breaks[[3L]]))

  shuffled <- CellTreePlot(
    annotations[3:1, ],
    hierarchy,
    tracks = values[2:1, ],
    return_data = TRUE
  )
  expect_equal(shuffled$leaves, result$leaves)
  expect_equal(shuffled$tracks, result$tracks)
  expect_error(CellTreePlot(annotations, hierarchy, tracks = values[c(1, 1), ]))
  expect_error(CellTreePlot(
    annotations,
    hierarchy,
    tracks = transform(values, minor = "Unknown")
  ))
  expect_error(CellTreePlot(
    annotations,
    hierarchy,
    tracks = transform(values, RNA = Inf)
  ))
})

test_that("one-leaf and deeper hierarchies preserve annotation paths", {
  skip_if_not_installed("ggforce")
  one <- data.frame(label = "NA")
  one_ring <- data.frame(label = "NA", score = 0)
  p <- CellTreePlot(one, "label", tracks = one_ring, return_data = TRUE)
  expect_equal(p$leaves$.proportion, 1)

  nested <- data.frame(
    broad = c("A", "A", "B"),
    fine = c("Family", "Family", "Family"),
    leaf = c("x", "y", "x")
  )
  result <- CellTreePlot(nested, c("broad", "fine", "leaf"), return_data = TRUE)
  expect_equal(result$leaves$.proportion, rep(1 / 3, 3))
  expect_null(result$plot$labels$title)
  text_labels <- function(plot) {
    unlist(lapply(ggplot2::ggplot_build(plot)$data, function(layer) {
      layer$label
    }))
  }
  expect_false("Family" %in% text_labels(result$plot))
  labeled <- CellTreePlot(
    nested,
    c("broad", "fine", "leaf"),
    title = "My tree",
    show_internal_labels = TRUE
  )
  expect_identical(labeled$labels$title, "My tree")
  expect_true("Family" %in% text_labels(labeled))
  expect_error(CellTreePlot(
    transform(nested, leaf = NA_character_),
    c("broad", "fine", "leaf")
  ))
})

test_that("circular leaf labels reserve physical room around the panel", {
  skip_if_not_installed("ggforce")
  data <- data.frame(broad = rep(c("A", "B"), each = 4L), leaf = letters[1:8])
  longer <- transform(data, leaf = paste(leaf, "a much longer cell annotation"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  label_space <- function(input) {
    gt <- ggplot2::ggplotGrob(CellTreePlot(input, c("broad", "leaf")))
    panel <- gt$layout[gt$layout$name == "panel", ]
    c(
      grid::convertWidth(
        sum(gt$widths[c(panel$l - 1L, panel$r + 1L)]),
        "mm",
        TRUE
      ),
      grid::convertHeight(
        sum(gt$heights[c(panel$t - 1L, panel$b + 1L)]),
        "mm",
        TRUE
      )
    )
  }
  expect_true(all(label_space(data) > 0))
  expect_true(all(label_space(longer) > label_space(data)))
})
