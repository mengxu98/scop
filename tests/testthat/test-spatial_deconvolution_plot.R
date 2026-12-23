make_spatial_deconvolution_plot_object <- function() {
  counts <- matrix(
    seq_len(12),
    nrow = 3,
    dimnames = list(paste0("Gene", 1:3), paste0("Spot", 1:4))
  )
  counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  srt <- SeuratObject::CreateSeuratObject(counts)
  srt$col <- c(0, 1, 0, 1)
  srt$row <- c(0, 0, 1, 1)
  srt
}

add_spatial_deconvolution_result <- function(srt, key) {
  proportions <- matrix(
    c(
      0.8,
      0.2,
      0.6,
      0.4,
      0.3,
      0.7,
      0.1,
      0.9
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(colnames(srt), c("Alpha", "Beta"))
  )
  srt@tools[[key]] <- list(
    proportions = proportions,
    cells = colnames(srt),
    coordinate_contract_version = 3L,
    parameters = list(
      coordinate_space = "raw",
      coordinate_contract_version = 3L
    )
  )
  srt
}

test_that("SpatialDeconvolutionPlot consumes each compatible stored family", {
  keys <- c("RCTD", "CARD", "SPOTlight")
  for (key in keys) {
    srt <- add_spatial_deconvolution_result(
      make_spatial_deconvolution_plot_object(),
      key = paste0(key, "Custom")
    )
    plots <- SpatialDeconvolutionPlot(
      srt,
      tool_name = paste0(key, "Custom"),
      combine = FALSE,
      overlay_image = FALSE
    )
    expect_named(plots, c("Alpha", "Beta"))
    expect_true(all(vapply(plots, inherits, logical(1), what = "ggplot")))
    expect_true(all(vapply(
      plots,
      function(plot) identical(plot$scales$scales[[1L]]$limits, c(0, 1)),
      logical(1)
    )))
    expect_s3_class(
      SpatialDeconvolutionPlot(
        srt,
        tool_name = paste0(key, "Custom"),
        plot_type = "dominant",
        overlay_image = FALSE
      ),
      "ggplot"
    )
  }
})

test_that("dominant deconvolution keeps its list key separate from plot labels", {
  srt <- add_spatial_deconvolution_result(
    make_spatial_deconvolution_plot_object(),
    "CARD"
  )
  srt$region <- c("Alpha", "Alpha", "Beta", "Beta")
  plots <- SpatialDeconvolutionPlot(
    srt,
    "CARD",
    plot_type = "dominant",
    combine = FALSE,
    overlay_image = FALSE
  )
  expect_named(plots, "value")
  expect_s3_class(plots[[1L]], "ggplot")
  expect_identical(plots[[1L]]$labels$title, "Dominant cell type")
  expect_identical(plots[[1L]]$labels$fill, "Cell type")

  extra <- SpatialDeconvolutionPlot(
    srt,
    "CARD",
    plot_type = "dominant",
    combine = FALSE,
    group.by = "region",
    legend.title = "Identity",
    overlay_image = FALSE
  )
  expect_named(extra, c("region", "value"))
  expect_identical(extra[[2L]]$labels$fill, "Identity")

  custom <- SpatialDeconvolutionPlot(
    srt,
    "CARD",
    plot_type = "dominant",
    combine = FALSE,
    plot.data = data.frame(
      spot = colnames(srt),
      `Dominant cell type` = srt$region,
      check.names = FALSE
    ),
    spot.by = "spot",
    color.by = "Dominant cell type",
    overlay_image = FALSE
  )
  expect_named(custom, "Dominant cell type")

  combined <- SpatialDeconvolutionPlot(
    srt,
    "CARD",
    plot_type = "dominant",
    overlay_image = FALSE
  )
  expect_s3_class(combined, "ggplot")
  expect_identical(combined$labels$title, "Dominant cell type")
})

test_that("SpatialDeconvolutionPlot requires an explicit result and supports layouts", {
  srt <- add_spatial_deconvolution_result(
    make_spatial_deconvolution_plot_object(),
    "CARD"
  )
  expect_error(
    SpatialDeconvolutionPlot(srt),
    "tool_name.*explicit"
  )
  expect_s3_class(
    SpatialDeconvolutionPlot(
      srt,
      tool_name = "CARD",
      overlay_image = FALSE,
      nrow = 1,
      byrow = FALSE
    ),
    "patchwork"
  )
  expect_s3_class(
    SpatialDeconvolutionPlot(
      srt,
      tool_name = "CARD",
      cell_types = "Alpha",
      overlay_image = FALSE
    ),
    "ggplot"
  )
  expect_error(
    SpatialDeconvolutionPlot(srt, tool_name = "CARD", cell_types = "Missing"),
    "Unknown.*cell_types"
  )
  srt <- add_spatial_deconvolution_result(srt, "RCTD")
  expect_s3_class(
    SpatialDeconvolutionPlot(
      srt,
      tool_name = "RCTD",
      cell_types = "Beta",
      overlay_image = FALSE
    ),
    "ggplot"
  )
})

test_that("SpatialDeconvolutionPlot rejects empty, partial, stale, and wrong results", {
  srt <- make_spatial_deconvolution_plot_object()
  srt <- add_spatial_deconvolution_result(srt, "CustomCARD")

  bad <- srt
  bad@tools$CustomCARD$proportions <- NULL
  expect_error(SpatialDeconvolutionPlot(bad, "CustomCARD"), "does not contain")

  bad <- srt
  bad@tools$CustomCARD$proportions <- bad@tools$CustomCARD$proportions[
    -1,
    ,
    drop = FALSE
  ]
  expect_error(
    SpatialDeconvolutionPlot(bad, "CustomCARD"),
    "stale or incomplete"
  )

  bad <- srt
  rownames(bad@tools$CustomCARD$proportions)[[1L]] <- "UnknownSpot"
  expect_error(
    SpatialDeconvolutionPlot(bad, "CustomCARD"),
    "stale or incomplete"
  )

  bad <- srt
  bad@tools$CustomCARD$proportions <- bad@tools$CustomCARD$proportions[,
    FALSE,
    drop = FALSE
  ]
  expect_error(SpatialDeconvolutionPlot(bad, "CustomCARD"), "empty")

  bad <- srt
  bad@tools$CustomCARD$proportions[[1L]] <- 1.2
  expect_error(
    SpatialDeconvolutionPlot(bad, "CustomCARD"),
    "between zero and one"
  )

  bad <- srt
  bad@tools$CustomCARD$proportions <- apply(
    bad@tools$CustomCARD$proportions,
    2,
    as.character
  )
  expect_error(SpatialDeconvolutionPlot(bad, "CustomCARD"), "must be numeric")

  expect_error(
    SpatialDeconvolutionPlot(srt, "MissingKey"),
    "not a spatial deconvolution result"
  )
})

test_that("SpatialDeconvolutionPlot rejects old coordinate-dependent results", {
  srt <- add_spatial_deconvolution_result(
    make_spatial_deconvolution_plot_object(),
    "OldRCTD"
  )
  srt@tools$OldRCTD$coordinate_contract_version <- NULL
  srt@tools$OldRCTD$parameters$coordinate_contract_version <- NULL
  srt@tools$OldRCTD$backend_api <- "mock"
  expect_error(
    SpatialDeconvolutionPlot(srt, "OldRCTD"),
    "rerun.*OldRCTD"
  )
})

test_that("RunRCTD writes custom-key plot-ready proportions", {
  srt <- make_spatial_deconvolution_plot_object()
  reference_counts <- matrix(
    c(8, 6, 1, 1, 1, 1, 7, 9, 5, 4, 2, 1),
    nrow = 3,
    dimnames = list(rownames(srt), paste0("Cell", 1:4))
  )
  reference_counts <- methods::as(
    Matrix::Matrix(reference_counts, sparse = TRUE),
    "dgCMatrix"
  )
  reference <- SeuratObject::CreateSeuratObject(reference_counts)
  reference$celltype <- c("Alpha", "Alpha", "Beta", "Beta")
  testthat::local_mocked_bindings(
    rctd_run_spacexr = function(st_counts, ...) {
      list(
        weights = matrix(
          rep(c(0.7, 0.3), each = ncol(st_counts)),
          nrow = ncol(st_counts),
          dimnames = list(colnames(st_counts), c("Alpha", "Beta"))
        ),
        metadata = list(),
        api = "mock",
        object = list()
      )
    },
    .package = "scop"
  )
  out <- RunRCTD(
    srt,
    reference,
    reference_label = "celltype",
    min_cells = 1,
    tool_name = "RCTDCustom",
    coord.cols = c("col", "row"),
    verbose = FALSE
  )
  expect_identical(out@tools$RCTDCustom$parameters$coordinate_space, "raw")
  expect_false("RCTD" %in% names(out@tools))
  expect_identical(rownames(out@tools$RCTDCustom$proportions), colnames(out))
  expect_s3_class(
    SpatialDeconvolutionPlot(
      out,
      tool_name = "RCTDCustom",
      cell_types = "Alpha",
      overlay_image = FALSE
    ),
    "ggplot"
  )
})

test_that("CytoSPACE uses stored assignments and leaves unassigned spots undefined", {
  srt <- make_spatial_deconvolution_plot_object()
  ref <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(
      c(9, 1, 2, 8, 2, 1, 1, 3, 9, 2, 1, 9),
      nrow = 3,
      dimnames = list(rownames(srt), paste0("Cell", 1:4))
    ),
    sparse = TRUE
  ))
  ref$celltype <- rep(c("Alpha", "Beta"), each = 2L)
  out <- RunCytoSPACE(
    srt,
    ref,
    "celltype",
    n_cells_per_spot = c(1L, 0L, 1L, 0L),
    cell_fractions = c(Alpha = 0.5, Beta = 0.5),
    verbose = FALSE
  )
  stored <- out@tools$CytoSPACE
  expect_equal(
    rowSums(stored$fractional_abundances_by_spot),
    c(
      Spot1 = 1,
      Spot2 = 0,
      Spot3 = 1,
      Spot4 = 0
    )
  )
  draw <- function(x, mode, ...) {
    SpatialDeconvolutionPlot(
      x,
      "CytoSPACE",
      plot_type = mode,
      overlay_image = FALSE,
      ...
    )
  }
  p <- draw(out, "point", combine = FALSE, show_na = TRUE)
  expect_named(p, colnames(stored$fractional_abundances_by_spot))
  for (label in names(p)) {
    d <- p[[label]]$data
    expect_equal(sum(is.na(d$.value)), 2)
    expect_equal(sort(stats::na.omit(d$.value)), c(0, 1), ignore_attr = TRUE)
  }
  dominant <- draw(out, "dominant", show_na = TRUE)
  expect_equal(sum(is.na(dominant$data$.value)), 2)
  expect_identical(out@tools$CytoSPACE, stored)
  old <- out
  old@tools$CytoSPACE$coordinate_contract_version <- NULL
  old@tools$CytoSPACE$parameters$coordinate_contract_version <- NULL
  attr(old@tools$CytoSPACE, "coordinate_contract_version") <- NULL
  expect_error(draw(old, "point"), "rerun[[:space:]]+CytoSPACE")
})

test_that("CytoSPACE pies omit empty spots and keep the dominant-map palette", {
  skip_if_not_installed("scatterpie")
  srt <- make_spatial_deconvolution_plot_object()
  fractions <- data.frame(
    Alpha = c(0.75, 0, 0.25, 0),
    Beta = c(0.25, 0, 0.75, 0),
    row.names = colnames(srt)
  )
  srt@tools$CytoSPACE <- spatial_tag_coordinate_contract(list(
    assigned_locations = data.frame(SpotID = c("Spot1", "Spot3")),
    fractional_abundances_by_spot = fractions[4:1, ]
  ))
  draw <- function(mode, ...) {
    SpatialDeconvolutionPlot(
      srt,
      "CytoSPACE",
      plot_type = mode,
      overlay_image = FALSE,
      ...
    )
  }
  d <- ggplot2::ggplot_build(draw("dominant"))
  p <- ggplot2::ggplot_build(draw("pie"))
  labels <- names(fractions)
  expect_equal(
    p$plot$scales$get_scales("fill")$map(labels),
    d$plot$scales$get_scales("fill")$map(labels)
  )
  expect_length(unique(p$data[[1L]]$group), 4)
  expect_true(all(is.na(p$data[[1L]]$colour)))
  custom <- ggplot2::ggplot_build(draw("pie", bg_color = "#202020"))
  expect_true(all(custom$data[[1L]]$colour == "#202020"))
  no_assignments <- draw("dominant", cell_types = "Beta", show_na = TRUE)
  expect_equal(sum(is.na(no_assignments$data$.value)), 2)
})

test_that("dominant type is the first strictly positive finite row maximum", {
  smallest_difference <- .Machine$double.eps
  values <- rbind(
    c(0, NA, NaN, 0),
    c(NA, 0.5, 0.5, 0.5),
    c(0.5, 0.5 + smallest_difference, 0, NA),
    c(NA, NaN, 0, 0.25),
    c(0.5, 0, 0, NA)
  )
  colnames(values) <- c("C", "B", "D", "A")
  want <- factor(c(NA, "B", "B", "A", "C"), levels = colnames(values))
  expect_identical(spatial_deconvolution_dominant(values), want)

  rows <- c(4L, 3L, 1L, 5L, 2L)
  expect_identical(
    spatial_deconvolution_dominant(values[rows, , drop = FALSE]),
    want[rows]
  )

  values <- values[, c("D", "B", "C", "A")]
  want <- factor(c(NA, "D", "B", "A", "C"), levels = colnames(values))
  expect_identical(spatial_deconvolution_dominant(values), want)
})
