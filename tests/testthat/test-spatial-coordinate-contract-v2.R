make_coordinate_contract_object <- function(image_class = c("VisiumV1", "VisiumV2")) {
  image_class <- match.arg(image_class)
  counts <- matrix(
    seq_len(12),
    nrow = 3,
    dimnames = list(paste0("Gene", 1:3), paste0("Spot", 1:4))
  )
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  raw <- data.frame(
    x = c(5, 10, 15, 20),
    y = c(4, 8, 12, 16),
    row.names = colnames(srt)
  )
  scale_factors <- structure(
    list(spot = 1, fiducial = 1, hires = 0.5, lowres = 0.25),
    class = "scalefactors"
  )
  raster <- array(1, dim = c(20, 30, 3))
  if (identical(image_class, "VisiumV1")) {
    image <- methods::new(
      "VisiumV1",
      image = raster,
      scale.factors = scale_factors,
      coordinates = data.frame(
        imagerow = raw$y,
        imagecol = raw$x,
        row.names = rownames(raw)
      ),
      spot.radius = 0.1,
      assay = "RNA",
      key = "v1_"
    )
  } else {
    fov <- SeuratObject::CreateFOV(
      data.frame(
        imagerow = raw$y,
        imagecol = raw$x,
        row.names = rownames(raw)
      ),
      type = "centroids",
      assay = "RNA",
      key = "v2_"
    )
    image <- methods::new(
      "VisiumV2",
      image = raster,
      scale.factors = scale_factors,
      molecules = fov@molecules,
      boundaries = fov@boundaries,
      assay = fov@assay,
      key = fov@key
    )
  }
  srt[["slice"]] <- image
  srt$group <- factor(c("A", "A", "B", "B"))
  list(object = srt, raw = raw)
}

test_that("VisiumV1 and VisiumV2 share full-resolution raw coordinates", {
  for (image_class in c("VisiumV1", "VisiumV2")) {
    fixture <- make_coordinate_contract_object(image_class)
    low_raw <- SpatialCoordinates(
      fixture$object,
      image = "slice",
      space = "raw",
      image.scale = "lowres"
    )
    high_raw <- SpatialCoordinates(
      fixture$object,
      image = "slice",
      space = "raw",
      image.scale = "hires"
    )
    expect_equal(low_raw$data$x, fixture$raw$x, info = image_class)
    expect_equal(low_raw$data$y, fixture$raw$y, info = image_class)
    expect_equal(high_raw$data[, c("x", "y")], low_raw$data[, c("x", "y")])
    expect_identical(low_raw$source$coordinate_contract_version, 3L)
    expect_identical(low_raw$source$image_class[[1L]], image_class)
  }
})

test_that("display coordinates scale and flip exactly once", {
  fixture <- make_coordinate_contract_object("VisiumV1")
  low <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    space = "display",
    image.scale = "lowres"
  )
  high <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    space = "display",
    image.scale = "hires"
  )
  expect_equal(low$data$x, fixture$raw$x * 0.25)
  expect_equal(low$data$y, 20 - fixture$raw$y * 0.25)
  expect_equal(high$data$x, fixture$raw$x * 0.5)
  expect_equal(high$data$y, 20 - fixture$raw$y * 0.5)
  expect_identical(low$source$scale_name, "lowres")
  expect_identical(high$source$scale_name, "hires")
})

test_that("Visium overlays reject hires coordinates that exceed a lowres raster", {
  for (image_class in c("VisiumV1", "VisiumV2")) {
    object <- make_coordinate_contract_object(image_class)$object
    plot <- function(scale, overlay = TRUE) {
      SpatialSpotPlot(object, image = "slice", group.by = "group", image.scale = scale, overlay_image = overlay)
    }
    object[["slice"]]@image <- array(1, dim = c(4, 5, 3))
    object[["slice"]]@scale.factors$hires <- 2
    expect_s3_class(plot("lowres"), "ggplot")
    expect_error(plot("hires"), "image.scale = 'lowres'")
    expect_s3_class(plot("hires", FALSE), "ggplot")
    object[["slice"]]@scale.factors$hires <- 0.5
    object[["slice"]]@image <- array(1, dim = c(8, 10, 3))
    expect_s3_class(plot("hires"), "ggplot")

    object[["slice"]]@image <- array(1, dim = c(8, 8, 3))
    expect_s3_class(SpatialSpotPlot(
      object, image = "slice", group.by = "group", image.scale = "hires",
      overlay_image = TRUE, cells = paste0("Spot", 1:3)
    ), "ggplot")
    expect_s3_class(SpatialSpotPlot(
      object, image = "slice", group.by = "group", image.scale = "hires",
      overlay_image = TRUE, xlim = c(4, 16), ylim = c(3, 13)
    ), "ggplot")
  }
})

test_that("VisiumV2 restores Read10X row/column order", {
  fixture <- make_coordinate_contract_object("VisiumV2")
  image <- fixture$object[["slice"]]
  seurat_coords <- SeuratObject::GetTissueCoordinates(
    image,
    scale = "lowres",
    full = FALSE
  )
  display <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    space = "display",
    image.scale = "lowres"
  )$data
  raw <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    space = "raw"
  )
  expect_equal(raw$data$x, fixture$raw$x)
  expect_equal(raw$data$y, fixture$raw$y)
  expect_identical(raw$source$coord.cols, c("y", "x"))
  expect_equal(display$x, seurat_coords$y)
  expect_equal(display$y, dim(image@image)[1L] - seurat_coords$x)
})

test_that("unset native orientation slots use the standard Seurat convention", {
  fixture <- make_coordinate_contract_object("VisiumV2")
  attr(fixture$object@images$slice, "coords_x_orientation") <- character(0)
  raw <- SpatialCoordinates(fixture$object)
  expect_equal(raw$data$x, fixture$raw$x)
  expect_equal(raw$data$y, fixture$raw$y)
  expect_identical(raw$source$coord.cols, c("y", "x"))
  fixture$object@misc$spatial_image_axes$slice <- character(0)
  expect_error(SpatialCoordinates(fixture$object), "coords_x_orientation")
})

test_that("VisiumV2 objects with explicit metadata coordinates overlay their image", {
  data("visium_human_pancreas_sub", package = "scop")
  srt <- visium_human_pancreas_sub
  image <- srt[["slice1"]]
  raw <- SpatialCoordinates(srt, image = "slice1", space = "raw")$data
  display <- SpatialCoordinates(
    srt,
    image = "slice1",
    space = "display",
    image.scale = "lowres"
  )$data
  image_coords <- as.data.frame(
    SeuratObject::GetTissueCoordinates(image, scale = "lowres", full = FALSE)
  )
  image_coords <- image_coords[match(raw$cell_id, rownames(image_coords)), , drop = FALSE]
  expect_equal(display$x, image_coords$x)
  expect_equal(display$y, dim(image@image)[1L] - image_coords$y)
  expect_true(all(display$x >= 0 & display$x <= dim(image@image)[2L]))
  expect_true(all(display$y >= 0 & display$y <= dim(image@image)[1L]))
})

test_that("FOV and metadata coordinates use identity transforms", {
  counts <- matrix(1:12, nrow = 3, dimnames = list(paste0("g", 1:3), paste0("c", 1:4)))
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  srt[["fov"]] <- SeuratObject::CreateFOV(
    data.frame(x = 1:4, y = 5:8, row.names = colnames(srt)),
    type = "centroids",
    assay = "RNA",
    key = "fov_"
  )
  fov <- SpatialCoordinates(srt, image = "fov", space = "display")
  expect_equal(fov$data$x, 1:4)
  expect_equal(fov$data$y, 5:8)
  expect_identical(fov$transform$scale_name, "identity")

  srt@images <- list()
  srt$col <- 1:4
  srt$row <- 5:8
  metadata <- SpatialCoordinates(srt, coord.cols = c("col", "row"), space = "display")
  expect_equal(metadata$data[, c("x", "y")], fov$data[, c("x", "y")])
  expect_false(metadata$transform$y_flip)
})

test_that("invalid selected scale fails without mutating the object", {
  skip_if_not_installed("BiocNeighbors")
  fixture <- make_coordinate_contract_object("VisiumV1")
  fixture$object[["slice"]]@scale.factors$lowres <- NA_real_
  before <- serialize(fixture$object, NULL)
  raw <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    space = "raw",
    image.scale = "lowres"
  )
  expect_equal(raw$data$x, fixture$raw$x)
  expect_equal(raw$data$y, fixture$raw$y)
  expect_error(
    SpatialCoordinates(
      fixture$object,
      image = "slice",
      space = "display",
      image.scale = "lowres"
    ),
    "lowres.*missing or invalid"
  )
  legacy <- spatial_analysis_coords(
    fixture$object,
    image = "slice",
    coordinate_space = "legacy_display"
  )
  expect_equal(legacy$data$x, fixture$raw$x * 0.5)
  expect_equal(legacy$data$y, 20 - fixture$raw$y * 0.5)
  expect_identical(legacy$source$scale_name, "hires")
  network <- RunSpatialNetwork(
    fixture$object,
    image = "slice",
    k = 1,
    verbose = FALSE
  )
  expect_identical(
    network@tools$SpatialNetwork$graphs[[1L]]$source$coordinate_space,
    "raw"
  )
  expect_s3_class(
    SpatialNetworkPlot(res = network@tools$SpatialNetwork),
    "ggplot"
  )
  expect_identical(serialize(fixture$object, NULL), before)
})

test_that("point pie and network use the same display coordinates", {
  skip_if_not_installed("BiocNeighbors")
  skip_if_not_installed("scatterpie")
  fixture <- make_coordinate_contract_object("VisiumV1")
  srt <- fixture$object
  expected <- SpatialCoordinates(
    srt,
    image = "slice",
    space = "display",
    image.scale = "lowres"
  )$data
  point <- SpatialSpotPlot(
    srt,
    group.by = "group",
    image = "slice",
    image.scale = "lowres",
    crop = FALSE
  )
  values <- matrix(
    rep(c(0.7, 0.3), each = ncol(srt)),
    nrow = ncol(srt),
    dimnames = list(colnames(srt), c("A", "B"))
  )
  pie <- SpatialSpotPlot(
    srt,
    values = values,
    plot_type = "pie",
    image = "slice",
    image.scale = "lowres",
    crop = FALSE
  )
  network_object <- RunSpatialNetwork(srt, image = "slice", k = 1, verbose = FALSE)
  network <- SpatialNetworkPlot(
    network_object,
    image.scale = "lowres",
    group.by = "group"
  )
  node_layers <- Filter(
    function(layer) inherits(layer$geom, "GeomPoint"),
    network$layers
  )
  expect_length(node_layers, 1L)
  node_data <- node_layers[[1L]]$data
  node_data <- node_data[match(expected$cell_id, node_data$cell_id), , drop = FALSE]
  expect_equal(point$data[, c("x", "y")], expected[, c("x", "y")])
  expect_equal(pie$data[, c("x", "y")], expected[, c("x", "y")])
  expect_equal(
    unname(as.matrix(node_data[, c("x", "y")])),
    unname(as.matrix(expected[, c("x", "y")]))
  )
})

test_that("raw distances do not depend on display image scale", {
  fixture <- make_coordinate_contract_object("VisiumV2")
  low <- SpatialCoordinates(fixture$object, image = "slice", image.scale = "lowres")$data
  high <- SpatialCoordinates(fixture$object, image = "slice", image.scale = "hires")$data
  expect_equal(
    unname(as.vector(stats::dist(low[, c("x", "y")]))),
    unname(as.vector(stats::dist(high[, c("x", "y")])))
  )
})

test_that("crop changes limits but not transformed spot coordinates", {
  fixture <- make_coordinate_contract_object("VisiumV2")
  cropped <- SpatialSpotPlot(
    fixture$object,
    group.by = "group",
    image = "slice",
    crop = TRUE
  )
  full <- SpatialSpotPlot(
    fixture$object,
    group.by = "group",
    image = "slice",
    crop = FALSE
  )
  expect_equal(cropped$data[, c("x", "y")], full$data[, c("x", "y")])
  expect_false(is.null(cropped$coordinates$limits$x))
  expect_true(is.null(full$coordinates$limits$x))
})

test_that("subsetting and RenameCells preserve coordinate identity and order", {
  for (image_class in c("VisiumV1", "VisiumV2")) {
    fixture <- make_coordinate_contract_object(image_class)
    subsetted <- suppressWarnings(fixture$object[, c("Spot4", "Spot2")])
    expect_identical(
      SpatialCoordinates(subsetted, image = "slice")$data$cell_id,
      colnames(subsetted)
    )
    renamed <- SeuratObject::RenameCells(
      fixture$object,
      new.names = paste0("Renamed", seq_len(ncol(fixture$object)))
    )
    expect_identical(
      SpatialCoordinates(renamed, image = "slice")$data$cell_id,
      colnames(renamed)
    )
  }
})

test_that("public HE overlay wrappers expose image.scale", {
  wrappers <- c(
    "SpatialCoordinates", "SpatialSpotPlot", "SpatialCellPlot", "SpatialNetworkPlot",
    "SpatialDeconvolutionPlot", "Cell2locationPlot", "STdeconvolvePlot",
    "SpatialDMPlot", "SpatialIntegrationPlot",
    "SpatialNeighborhoodPlot",
    "SpatialVariableFeaturePlot"
  )
  expect_true(all(vapply(wrappers, function(name) {
    "image.scale" %in% names(formals(getExportedValue("scop", name)))
  }, logical(1))))
  expect_true(all(vapply(wrappers, function(name) {
    args <- names(formals(getExportedValue("scop", name)))
    if ("..." %in% args) {
      return(match("image.scale", args) < match("...", args))
    }
    TRUE
  }, logical(1))))
})

test_that("old coordinate-dependent network results are rejected", {
  skip_if_not_installed("BiocNeighbors")
  fixture <- make_coordinate_contract_object("VisiumV1")
  out <- RunSpatialNetwork(fixture$object, image = "slice", k = 1, verbose = FALSE)
  graph_name <- out@tools$SpatialNetwork$active_graph
  out@tools$SpatialNetwork$graphs[[graph_name]]$source$coordinate_contract_version <- NULL
  out@tools$SpatialNetwork$graphs[[graph_name]]$parameters$coordinate_contract_version <- NULL
  expect_error(GetSpatialGraph(out), "rerun\\s+RunSpatialNetwork")
  expect_error(SpatialNetworkPlot(out), "rerun\\s+RunSpatialNetwork")
})
