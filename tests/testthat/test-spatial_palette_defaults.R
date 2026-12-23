spatial_palette_map <- function(plot, aesthetic, values) {
  ggplot2::ggplot_build(plot)$plot$scales$get_scales(aesthetic)$map(values)
}

test_that("spatial cells use the same category and numeric defaults for polygons and centroids", {
  xy <- data.frame(
    x = c(0, 1, 2),
    y = c(1, 0, 1),
    row.names = paste0("cell", 1:3)
  )
  counts <- matrix(1, 2, 3, dimnames = list(c("g1", "g2"), rownames(xy)))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object[["field"]] <- SeuratObject::CreateFOV(
    xy,
    type = "centroids",
    assay = "RNA",
    key = "fov_"
  )
  labels <- c("B", "A", "C")
  object$identity <- factor(c("A", "B", "C"), levels = labels, ordered = TRUE)
  object$score <- c(0, 2, 7)
  ix <- rep(1:3, each = 4)
  bounds <- data.frame(
    cell_id = rownames(xy)[ix],
    x = xy$x[ix] + rep(c(-0.1, 0.1, 0.1, -0.1), 3),
    y = xy$y[ix] + rep(c(-0.1, -0.1, 0.1, 0.1), 3)
  )
  bounds <- bounds[rev(seq_len(nrow(bounds))), ]
  pal <- c(A = "#13AA62", B = "#A82038", C = "#13AA60")
  for (opts in list(list(), list(palette = "Paired"), list(palcolor = pal))) {
    args <- c(
      list(object = object, group.by = "identity", overlay_image = FALSE),
      opts
    )
    points <- do.call(SpatialCellPlot, c(args, list(image = "field")))
    polygons <- do.call(SpatialCellPlot, c(args, list(boundaries = bounds)))
    expected <- unname(spatial_palette_colors(
      labels,
      palette = opts$palette %||% "Chinese",
      palcolor = opts$palcolor
    ))
    expect_identical(spatial_palette_map(points, "fill", labels), expected)
    expect_identical(spatial_palette_map(polygons, "fill", labels), expected)
  }
  values <- object$score
  points <- SpatialCellPlot(object, group.by = "score", overlay_image = FALSE)
  polygons <- SpatialCellPlot(
    object,
    boundaries = bounds,
    group.by = "score",
    overlay_image = FALSE
  )
  expected <- SpatialSpotPlot(
    object,
    group.by = "score",
    palette = "YlGnBu",
    overlay_image = FALSE
  )
  expect_identical(
    spatial_palette_map(points, "colour", values),
    spatial_palette_map(expected, "colour", values)
  )
  expect_identical(
    ggplot2::ggplot_build(polygons)$plot$scales$get_scales("fill")$palette(c(
      0,
      0.5,
      1
    )),
    ggplot2::ggplot_build(expected)$plot$scales$get_scales("colour")$palette(c(
      0,
      0.5,
      1
    ))
  )
})

test_that("spatial spot points and long data preserve explicit colours and continuous defaults", {
  counts <- matrix(1, 2, 3, dimnames = list(c("g1", "g2"), paste0("cell", 1:3)))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object$x <- 1:3
  object$y <- c(1, 2, 1)
  labels <- c("B", "A", "C")
  object$identity <- factor(c("A", "B", "C"), levels = labels, ordered = TRUE)
  object$score <- c(0, 2, 7)
  long <- data.frame(
    spot = colnames(object),
    identity = object$identity,
    score = object$score
  )
  coords <- list(
    coord.cols = c("x", "y"),
    overlay_image = FALSE,
    upper_quantile = 1
  )
  for (inputs in list(
    list(group.by = "identity"),
    list(plot.data = long, spot.by = "spot", color.by = "identity")
  )) {
    args <- c(list(object = object), inputs, coords)
    for (opts in list(
      list(),
      list(palette = "Spectral"),
      list(palcolor = c(C = "#247B75", A = "#113588", B = "#CB2444"))
    )) {
      plot <- do.call(SpatialSpotPlot, c(args, opts))
      expected <- unname(spatial_palette_colors(
        labels,
        palette = opts$palette %||% "Chinese",
        palcolor = opts$palcolor
      ))
      expect_identical(spatial_palette_map(plot, "fill", labels), expected)
    }
  }
  for (inputs in list(
    list(group.by = "score"),
    list(plot.data = long, spot.by = "spot", color.by = "score")
  )) {
    args <- c(list(object = object), inputs, coords)
    before <- do.call(SpatialSpotPlot, c(args, list(palette = "Spectral")))
    after <- do.call(SpatialSpotPlot, args)
    expect_identical(
      ggplot2::ggplot_build(before)$data,
      ggplot2::ggplot_build(after)$data
    )
  }
})

test_that("spatial pie fill defaults to Chinese without overriding a selected palette", {
  skip_if_not_installed("scatterpie")
  counts <- matrix(1, 2, 3, dimnames = list(c("g1", "g2"), paste0("cell", 1:3)))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object$x <- 1:3
  object$y <- c(1, 2, 1)
  groups <- c("B", "A")
  values <- matrix(
    c(1, 1, 0, 0, 1, 1),
    3,
    2,
    dimnames = list(colnames(object), groups)
  )
  args <- list(
    object = object,
    values = values,
    plot_type = "pie",
    overlay_image = FALSE
  )
  for (opts in list(
    list(),
    list(palette = "Spectral"),
    list(palcolor = c(A = "#113588", B = "#CB2444"))
  )) {
    plot <- do.call(SpatialSpotPlot, c(args, opts))
    expected <- unname(spatial_palette_colors(
      groups,
      palette = opts$palette %||% "Chinese",
      palcolor = opts$palcolor
    ))
    expect_identical(spatial_palette_map(plot, "fill", groups), expected)
  }
})
