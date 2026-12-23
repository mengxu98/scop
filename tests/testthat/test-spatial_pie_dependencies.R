spatial_pie_dependency_object <- function() {
  counts <- Matrix::Matrix(
    matrix(
      1,
      nrow = 2,
      ncol = 3,
      dimnames = list(c("Gene1", "Gene2"), paste0("Spot", 1:3))
    ),
    sparse = TRUE
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  object$x <- c(1, 2, 3)
  object$y <- c(1, 2, 1)
  object
}

test_that("empty pies render without looking up the optional backend", {
  object <- spatial_pie_dependency_object()
  dependency_calls <- character()
  testthat::local_mocked_bindings(
    check_r = function(packages, ...) {
      dependency_calls <<- c(dependency_calls, packages)
      stop("Unexpected pie dependency lookup")
    },
    .package = "scop"
  )
  values <- list(
    zero = matrix(0, 3, 2),
    missing = matrix(NA_real_, 3, 2),
    incomplete = cbind(c(1, NA, 0), c(NA, 1, 0))
  )
  for (state in names(values)) {
    value <- values[[state]]
    dimnames(value) <- list(colnames(object), c("A", "B"))
    if (identical(state, "zero")) {
      value <- as.data.frame(value)
    }
    plot <- scop::SpatialSpotPlot(
      object,
      values = value,
      plot_type = "pie",
      overlay_image = FALSE,
      legend.title = "Empty proportions",
      theme_use = NULL
    )
    expect_s3_class(plot, "ggplot")
    expect_identical(plot$data$label, "No spots with positive pie values")
    expect_identical(plot$labels$title, "Empty proportions")
    expect_identical(dependency_calls, character())
  }
})

test_that("pie filtering respects selected cells before requiring a backend", {
  object <- spatial_pie_dependency_object()
  dependency_calls <- character()
  testthat::local_mocked_bindings(
    check_r = function(packages, ...) {
      dependency_calls <<- c(dependency_calls, packages)
      stop("Unexpected pie dependency lookup")
    },
    .package = "scop"
  )
  values <- matrix(
    c(1, 0, 0, 0, 0, 0),
    3,
    2,
    dimnames = list(colnames(object), c("A", "B"))
  )
  plot <- scop::SpatialSpotPlot(
    object,
    values = values,
    cells = c("Spot2", "Spot3"),
    plot_type = "pie",
    overlay_image = FALSE,
    theme_use = NULL
  )
  expect_identical(plot$data$label, "No spots with positive pie values")
  expect_identical(dependency_calls, character())
})

test_that("invalid pie values fail validation before a dependency lookup", {
  object <- spatial_pie_dependency_object()
  dependency_calls <- character()
  testthat::local_mocked_bindings(
    check_r = function(packages, ...) {
      dependency_calls <<- c(dependency_calls, packages)
      stop("Unexpected pie dependency lookup")
    },
    .package = "scop"
  )
  for (invalid in c(-1, Inf, -Inf)) {
    values <- matrix(
      NA_real_,
      3,
      2,
      dimnames = list(colnames(object), c("A", "B"))
    )
    values[1, 1] <- invalid
    expect_error(
      scop::SpatialSpotPlot(
        object,
        values = values,
        plot_type = "pie",
        overlay_image = FALSE
      ),
      "Pie values must be non-negative and cannot be infinite"
    )
    expect_identical(dependency_calls, character())
  }
})

test_that("nonempty pies still require the scatterpie backend", {
  object <- spatial_pie_dependency_object()
  dependency_calls <- list()
  testthat::local_mocked_bindings(
    check_r = function(packages, verbose, ...) {
      dependency_calls[[length(dependency_calls) + 1L]] <<-
        list(packages = packages, verbose = verbose)
      stop("Pie backend is unavailable")
    },
    .package = "scop"
  )
  values <- matrix(0, 3, 2, dimnames = list(colnames(object), c("A", "B")))
  values[2, ] <- c(2, 3)
  expect_error(
    scop::SpatialSpotPlot(
      object,
      values = values,
      plot_type = "pie",
      overlay_image = FALSE
    ),
    "Pie backend is unavailable"
  )
  expect_identical(
    dependency_calls,
    list(list(packages = "scatterpie", verbose = FALSE))
  )
})

test_that("pie fractions use retained spot totals in original coordinate order", {
  skip_if_not_installed("scatterpie")
  object <- spatial_pie_dependency_object()
  values <- rbind(c(2, 3), c(NA_real_, 4), c(9, 1))[3:1, , drop = FALSE]
  dimnames(values) <- list(rev(colnames(object)), c("B", "A"))
  plot <- SpatialSpotPlot(
    object,
    values = values,
    plot_type = "pie",
    overlay_image = FALSE,
    pie.radius = .2
  )
  expect_identical(rownames(plot$data), colnames(object)[c(1L, 3L)])
  expect_identical(plot$data$B, c(.4, .9))
  expect_identical(plot$data$A, c(.6, .1))
})

test_that("auto pie radii use two-dimensional spacing in each panel", {
  skip_if_not_installed("RANN")
  xy <- expand.grid(x = 0:3, y = 0:2)
  theta <- pi / 13
  rotated <- data.frame(
    x = xy$x * cos(theta) - xy$y * sin(theta),
    y = xy$x * sin(theta) + xy$y * cos(theta)
  )
  input <- rbind(rotated, rotated * 5, rotated[1L, ])
  groups <- c(rep("a", nrow(xy)), rep(NA_character_, nrow(xy)), "a")
  expected <- ifelse(is.na(groups), 2.25, .45)
  at <- rev(seq_len(nrow(input)))
  expect_equal(spatial_dim_pie_radius(input, groups = groups), expected)
  expect_equal(
    spatial_dim_pie_radius(input[at, ], groups = groups[at]),
    expected[at]
  )
  expect_identical(
    spatial_dim_pie_radius(input, radius = .2),
    rep(.2, nrow(input))
  )
})

test_that("selecting cell types does not inflate the remaining pie footprints", {
  skip_if_not_installed("scatterpie")
  skip_if_not_installed("RANN")
  xy <- expand.grid(x = 0:10, y = 0:2)
  counts <- matrix(
    1,
    nrow = 1L,
    ncol = nrow(xy),
    dimnames = list("Gene1", paste0("S", seq_len(nrow(xy))))
  )
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object$x <- xy$x
  object$y <- xy$y
  a <- as.integer(xy$y == 0 & xy$x %in% c(0, 10))
  values <- cbind(A = a, B = 1 - a)
  rownames(values) <- colnames(object)
  object@tools[["Example"]] <- list(proportions = values)
  pie <- function(...) {
    SpatialDeconvolutionPlot(
      object,
      "Example",
      plot_type = "pie",
      overlay_image = FALSE,
      ...
    )
  }
  full <- pie()
  one <- pie(cell_types = "A")
  expect_identical(one$data$.radius, full$data[rownames(one$data), ".radius"])
  expect_identical(one$data$.radius, rep(.45, sum(a)))
  expect_identical(
    pie(cell_types = "A", pie.radius = c(.2, .3))$data$.radius,
    c(.2, .3)
  )
  expect_identical(
    pie(cell_types = "A", cells = rownames(one$data))$data$.radius,
    rep(4.5, sum(a))
  )
})

test_that("composition labels cannot overwrite spatial pie fields", {
  skip_if_not_installed("scatterpie")
  object <- spatial_pie_dependency_object()
  object$type <- c("first", "first", "second")
  types <- c("x", "y", ".radius", "type", "value", ".group.id", "regular")
  values <- matrix(
    seq_len(ncol(object) * length(types)),
    ncol(object),
    dimnames = list(colnames(object), types)
  )
  palette <- stats::setNames(grDevices::rainbow(length(types)), types)
  plot <- SpatialSpotPlot(
    object,
    values = values,
    plot_type = "pie",
    split.by = "type",
    overlay_image = FALSE,
    pie.radius = .2,
    palcolor = palette
  )
  expected <- values / rowSums(values)
  layer <- plot$layers[[length(plot$layers)]]
  for (j in seq_along(types)) {
    expect_equal(
      layer$data$value[as.integer(layer$data$type) == j],
      unname(expected[, j])
    )
  }
  built <- ggplot2::ggplot_build(plot)
  scale <- built$plot$scales$get_scales("fill")
  expect_identical(as.character(scale$get_labels()), types)
  expect_identical(unname(scale$map(scale$get_breaks())), unname(palette))
  expect_identical(plot$data$.radius, rep(.2, ncol(object)))
  legend <- ggplot2::ggplotGrob(plot)
  legend <- legend$grobs[legend$layout$name == "guide-box-right"][[1L]]
  points <- function(grob) {
    if (inherits(grob, "points")) {
      return(list(grob))
    }
    unlist(
      lapply(c(grob$grobs, as.list(grob$children)), points),
      recursive = FALSE
    )
  }
  keys <- points(legend)
  expect_length(keys, length(types))
  expect_true(all(vapply(
    keys,
    function(key) identical(as.numeric(key$pch), 21),
    logical(1)
  )))
  fill <- vapply(keys, function(key) key$gp$fill[[1L]], character(1))
  expect_identical(
    unname(grDevices::col2rgb(fill)),
    unname(grDevices::col2rgb(palette))
  )
})

test_that("empty deconvolution panels honor the requested tissue overlay", {
  data("visium_human_pancreas_sub", package = "scop", envir = environment())
  object <- visium_human_pancreas_sub
  weights <- matrix(0, ncol(object), 1L, dimnames = list(colnames(object), "A"))
  object@tools[["Composition"]] <- list(proportions = weights)
  calls <- character()
  testthat::local_mocked_bindings(
    check_r = function(packages, ...) {
      calls <<- c(calls, packages)
      stop("Unexpected dependency lookup")
    },
    .package = "scop"
  )
  plot <- function(type, overlay = TRUE, x = object) {
    SpatialDeconvolutionPlot(
      x,
      "Composition",
      plot_type = type,
      overlay_image = overlay,
      image.alpha = .4
    )
  }
  raster <- function(plot) {
    Filter(function(layer) inherits(layer$geom, "GeomRasterAnn"), plot$layers)
  }
  for (type in c("pie", "dominant")) {
    overlay <- plot(type)
    plain <- plot(type, FALSE)
    expect_length(raster(overlay), 1L)
    expect_length(overlay$layers, 1L)
    expect_length(raster(plain), 0L)
    expect_identical(overlay$data$label, plain$data$label)
    expect_identical(overlay$labels$caption, plain$data$label)
    expect_identical(overlay$coordinates$ratio, 1)
    expect_true(all(is.finite(unlist(overlay$coordinates$limits))))
  }
  points <- plot("point")
  expect_length(raster(points), 1L)
  expect_equal(nrow(ggplot2::ggplot_build(points)$data[[2L]]), ncol(object))
  missing <- object
  missing@tools[["Composition"]]$proportions[,] <- NA_real_
  expect_length(raster(plot("point", x = missing)), 1L)
  expect_length(plot("point", x = missing)$layers, 1L)
  expect_identical(calls, character())
})
