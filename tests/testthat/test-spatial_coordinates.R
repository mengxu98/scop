make_coordinate_contract_object <- function(
  image_class = c("VisiumV1", "VisiumV2")
) {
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
      SpatialSpotPlot(
        object,
        image = "slice",
        group.by = "group",
        image.scale = scale,
        overlay_image = overlay
      )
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
    expect_s3_class(
      SpatialSpotPlot(
        object,
        image = "slice",
        group.by = "group",
        image.scale = "hires",
        overlay_image = TRUE,
        cells = paste0("Spot", 1:3)
      ),
      "ggplot"
    )
    expect_s3_class(
      SpatialSpotPlot(
        object,
        image = "slice",
        group.by = "group",
        image.scale = "hires",
        overlay_image = TRUE,
        xlim = c(4, 16),
        ylim = c(3, 13)
      ),
      "ggplot"
    )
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
  image_coords <- image_coords[
    match(raw$cell_id, rownames(image_coords)),
    ,
    drop = FALSE
  ]
  expect_equal(display$x, image_coords$x)
  expect_equal(display$y, dim(image@image)[1L] - image_coords$y)
  expect_true(all(display$x >= 0 & display$x <= dim(image@image)[2L]))
  expect_true(all(display$y >= 0 & display$y <= dim(image@image)[1L]))
})

test_that("FOV and metadata coordinates use identity transforms", {
  counts <- matrix(
    1:12,
    nrow = 3,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
  )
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
  metadata <- SpatialCoordinates(
    srt,
    coord.cols = c("col", "row"),
    space = "display"
  )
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
  network_object <- RunSpatialNetwork(
    srt,
    image = "slice",
    k = 1,
    verbose = FALSE
  )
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
  node_data <- node_data[
    match(expected$cell_id, node_data$cell_id),
    ,
    drop = FALSE
  ]
  expect_equal(point$data[, c("x", "y")], expected[, c("x", "y")])
  expect_equal(pie$data[, c("x", "y")], expected[, c("x", "y")])
  expect_equal(
    unname(as.matrix(node_data[, c("x", "y")])),
    unname(as.matrix(expected[, c("x", "y")]))
  )
})

test_that("raw distances do not depend on display image scale", {
  fixture <- make_coordinate_contract_object("VisiumV2")
  low <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    image.scale = "lowres"
  )$data
  high <- SpatialCoordinates(
    fixture$object,
    image = "slice",
    image.scale = "hires"
  )$data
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
    "SpatialCoordinates",
    "SpatialSpotPlot",
    "SpatialCellPlot",
    "SpatialNetworkPlot",
    "SpatialDeconvolutionPlot",
    "Cell2locationPlot",
    "STdeconvolvePlot",
    "SpatialDMPlot",
    "SpatialIntegrationPlot",
    "SpatialNeighborhoodPlot",
    "SpatialVariableFeaturePlot"
  )
  expect_true(all(vapply(
    wrappers,
    function(name) {
      "image.scale" %in% names(formals(getExportedValue("scop", name)))
    },
    logical(1)
  )))
  expect_true(all(vapply(
    wrappers,
    function(name) {
      args <- names(formals(getExportedValue("scop", name)))
      if ("..." %in% args) {
        return(match("image.scale", args) < match("...", args))
      }
      TRUE
    },
    logical(1)
  )))
})

test_that("old coordinate-dependent network results are rejected", {
  skip_if_not_installed("BiocNeighbors")
  fixture <- make_coordinate_contract_object("VisiumV1")
  out <- RunSpatialNetwork(
    fixture$object,
    image = "slice",
    k = 1,
    verbose = FALSE
  )
  graph_name <- out@tools$SpatialNetwork$active_graph
  out@tools$SpatialNetwork$graphs[[
    graph_name
  ]]$source$coordinate_contract_version <- NULL
  out@tools$SpatialNetwork$graphs[[
    graph_name
  ]]$parameters$coordinate_contract_version <- NULL
  expect_error(GetSpatialGraph(out), "rerun\\s+RunSpatialNetwork")
  expect_error(SpatialNetworkPlot(out), "rerun\\s+RunSpatialNetwork")
})

make_coordinate_provenance_object <- function(images = TRUE) {
  counts <- matrix(
    seq_len(24),
    nrow = 3,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:8))
  )
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  srt$sample <- rep(c("S1", "S2"), each = 4)
  srt$type <- rep(c("A", "B"), 4)
  srt$x <- seq_len(8)
  srt$y <- seq_len(8) * 2
  if (images) {
    for (i in 1:2) {
      cells <- colnames(srt)[srt$sample == paste0("S", i)]
      srt[[paste0("slice", i)]] <- SeuratObject::CreateFOV(
        data.frame(
          x = c(10, 20, 30, 40),
          y = c(30, 40, 60, 50),
          row.names = cells
        ),
        type = "centroids",
        assay = "RNA",
        key = paste0("v", i, "_")
      )
    }
  }
  srt
}

test_that("VisiumV2 image provenance survives metadata edits and cell operations", {
  data(visium_human_pancreas_sub, package = "scop")
  srt <- visium_human_pancreas_sub
  expected <- SpatialCoordinates(srt, image = "slice1")$data
  srt$x <- NULL
  srt$y <- NULL
  expect_equal(SpatialCoordinates(srt, image = "slice1")$data, expected)
  srt$x <- rev(expected$y)
  srt$y <- rev(expected$x)
  expect_equal(SpatialCoordinates(srt, image = "slice1")$data, expected)
  cells <- expected$cell_id[c(5, 2, 1)]
  smaller <- suppressWarnings(srt[, cells])
  expect_equal(
    SpatialCoordinates(smaller)$data[, c("x", "y")],
    expected[colnames(smaller), c("x", "y")]
  )
  renamed <- SeuratObject::RenameCells(smaller, new.names = paste0("new", 1:3))
  expect_equal(
    SpatialCoordinates(renamed)$data$x,
    expected[colnames(smaller), "x"]
  )
  expect_identical(renamed@misc$spatial_image_axes$slice1, "horizontal")
  p <- SpatialSpotPlot(srt, group.by = "coda_label", image = "slice1")
  expect_equal(p$data$x, expected$x * srt[["slice1"]]@scale.factors$lowres)
  srt@misc$spatial_image_axes$slice1 <- "unknown"
  expect_error(SpatialCoordinates(srt), "coords_x_orientation")
})

test_that("numeric text coordinates retain values and true source columns", {
  srt <- make_coordinate_provenance_object(FALSE)
  srt$x <- factor(as.character(seq_len(8) * 100))
  srt$y <- factor(as.character(seq_len(8) * 1000))
  coords <- SpatialCoordinates(srt)
  expect_equal(coords$data$x, seq_len(8) * 100)
  expect_equal(coords$data$y, seq_len(8) * 1000)
  expect_identical(coords$source$coord.cols, c("x", "y"))
  expect_identical(coords$transform$raw_x_col, "x")
  srt$x <- c("bad", as.character(2:8))
  expect_error(SpatialCoordinates(srt), "non-finite")
  srt$x <- rep(TRUE, 8)
  expect_error(SpatialCoordinates(srt), "numeric")
})

test_that("explicit image axes migrate legacy objects before subsetting and merging", {
  data(visium_human_pancreas_sub, package = "scop")
  original <- visium_human_pancreas_sub
  original@misc$spatial_image_axes <- NULL
  original <- SetSpatialImageAxes(
    original,
    image = "slice1",
    x_orientation = "horizontal"
  )
  raw <- SpatialCoordinates(original)$data
  a <- suppressWarnings(original[, 1:4])
  b <- suppressWarnings(original[, 5:8])
  parts <- spatial_integration_as_list(list(S1 = a, S2 = b), "sample")
  expect_warning(
    merged <- spatial_integration_merge_list(parts, "sample"),
    class = "existingKeyWarning"
  )
  coords <- spatial_sample_coords(merged, "sample")$data
  expect_equal(coords$x, raw[1:8, "x"])
  expect_equal(coords$y, raw[1:8, "y"])
  expect_length(merged@misc$spatial_image_axes, 2L)
  expect_error(
    SetSpatialImageAxes(make_coordinate_provenance_object(), image = "slice1"),
    "VisiumV2"
  )
})

test_that("FOV point pie and network final axes agree", {
  skip_if_not_installed("BiocNeighbors")
  skip_if_not_installed("scatterpie")
  srt <- make_coordinate_provenance_object()
  point <- SpatialSpotPlot(
    srt,
    image = "slice1",
    group.by = "type",
    crop = FALSE
  )
  pie <- SpatialSpotPlot(
    srt,
    image = "slice1",
    plot_type = "pie",
    values = matrix(
      1,
      nrow = 8,
      ncol = 2,
      dimnames = list(colnames(srt), c("A", "B"))
    )
  )
  graph <- RunSpatialNetwork(srt, image = "slice1", k = 1, verbose = FALSE)
  network <- SpatialNetworkPlot(graph)
  point_built <- ggplot2::ggplot_build(point)
  pie_built <- ggplot2::ggplot_build(pie)
  network_built <- ggplot2::ggplot_build(network)
  expect_equal(point_built$data[[1]]$y, network_built$data[[2]]$y)
  expect_identical(
    pie_built$layout$panel_scales_y[[1]]$get_transformation()$name,
    "reverse"
  )
  manual <- SpatialSpotPlot(
    srt,
    image = "slice1",
    group.by = "type",
    flip.y = FALSE
  )
  expect_equal(
    ggplot2::ggplot_build(manual)$data[[1]]$y,
    -point_built$data[[1]]$y
  )
})

test_that("SpatialExperiment preserves raw units through display exports and subsets", {
  skip_if_not_installed("SpatialExperiment")
  data(visium_human_pancreas_sub, package = "scop")
  srt <- suppressWarnings(visium_human_pancreas_sub[, c(5, 2, 1, 4)])
  raw <- SpatialCoordinates(srt)$data
  for (space in c("raw", "legacy_display")) {
    spe <- srt_to_spe(srt, coordinate_space = space)
    expect_identical(
      S4Vectors::metadata(spe)$scop_spatial_coordinates$source$coordinate_space,
      space
    )
    spe <- spe[, c(4, 1)]
    out <- spe_to_srt(spe)
    restored <- SpatialCoordinates(out)$data
    expect_equal(restored$x, raw[colnames(spe), "x"])
    expect_equal(restored$y, raw[colnames(spe), "y"])
    expect_identical(restored$cell_id, colnames(spe))
  }
  default <- srt_to_spe(srt)
  expect_equal(
    unname(SpatialExperiment::spatialCoords(default)),
    unname(as.matrix(raw[, c("x", "y")]))
  )
  bad <- srt_to_spe(srt, coordinate_space = "legacy_display")
  S4Vectors::metadata(bad)$scop_spatial_coordinates$transform$scale <- NULL
  expect_error(spe_to_srt(bad), "saved scale")
})

test_that("integration covers all image-backed samples and records their sources", {
  srt <- make_coordinate_provenance_object()
  testthat::local_mocked_bindings(spatial_integration_run_model = function(
    method,
    input,
    ...
  ) {
    expect_setequal(input$samples, c("S1", "S2"))
    expect_length(input$cells, 8)
    expect_equal(input$coords$x, rep(c(10, 20, 30, 40), 2))
    list(
      domains = stats::setNames(rep("D1", 8), input$cells),
      raw_result = list()
    )
  })
  for (object in list(
    srt,
    validated_spatial_subset(Seurat::SplitObject(srt, split.by = "sample"))
  )) {
    out <- validated_spatial_subset(RunSpatialIntegration(
      object,
      sample.by = "sample",
      verbose = FALSE
    ))
    sources <- out@tools$SpatialIntegration$parameters$coordinate_sources
    expect_named(sources, c("S1", "S2"))
    expect_identical(sources$S1$image, "slice1")
    expect_identical(sources$S2$image, "slice2")
    expect_false(anyNA(out$SpatialIntegration_PRECAST_domain))
  }
  expect_error(
    RunSpatialIntegration(
      srt,
      sample.by = "sample",
      image = "slice1",
      verbose = FALSE
    ),
    "cover every cell"
  )
  duplicate <- srt[["slice1"]]
  SeuratObject::Key(duplicate) <- "duplicate_"
  srt[["duplicate"]] <- duplicate
  expect_error(
    RunSpatialIntegration(srt, sample.by = "sample", verbose = FALSE),
    "one image covering"
  )
  expect_no_error(validated_spatial_subset(RunSpatialIntegration(
    srt,
    sample.by = "sample",
    image = c(S1 = "slice1", S2 = "slice2"),
    verbose = FALSE
  )))
})

test_that("SpatialEcoTyper analysis uses the same selected raw image coordinates", {
  srt <- make_coordinate_provenance_object()
  observed <- NULL
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(package, name) {
      if (package != "SpatialEcoTyper") {
        return(get(name, asNamespace(package)))
      }
      if (name %in% c("mostFrequent", "GetSpatialMetacells", "GetPCList")) {
        return(function(...) NULL)
      }
      if (name == "SpatialEcoTyper") {
        return(function(normdata, metadata, ...) {
          observed <<- metadata
          list(
            metadata = data.frame(
              SE = rep("SE1", ncol(normdata)),
              row.names = colnames(normdata)
            )
          )
        })
      }
      function(data_list, metadata_list, ...) {
        observed <<- metadata_list
        data.frame(
          CID = unlist(lapply(data_list, colnames), use.names = FALSE),
          Sample = rep(names(data_list), lengths(lapply(data_list, colnames))),
          InitSE = "I1",
          SE = "SE1"
        )
      }
    }
  )
  expect_error(
    RunSpatialEcoTyper(srt, layer = "counts", celltype.by = "type"),
    "Multiple spatial images"
  )
  out <- RunSpatialEcoTyper(
    srt,
    layer = "counts",
    celltype.by = "type",
    image = "slice1",
    verbose = FALSE
  )
  expect_equal(observed$X, c(10, 20, 30, 40))
  expect_identical(rownames(observed), colnames(srt)[1:4])
  expect_true(all(is.na(out$SpatialEcoTyper_SE[5:8])))
  expect_equal(out@tools$SpatialEcoTyper$coordinates$x, observed$X)
  expect_identical(
    out@tools$SpatialEcoTyper$source$samples$single$image,
    "slice1"
  )
  out <- RunSpatialEcoTyper(
    srt,
    mode = "multi",
    sample.by = "sample",
    layer = "counts",
    celltype.by = "type",
    outdir = tempfile(),
    verbose = FALSE
  )
  expect_named(observed, c("S1", "S2"))
  expect_equal(observed$S1$X, observed$S2$X)
  expect_false(anyNA(out$SpatialEcoTyper_SE))
  expect_identical(out@tools$SpatialEcoTyper$source$samples$S2$image, "slice2")
  expect_error(
    spatialecotyper_build_metadata(
      data.frame(X = Inf, Y = 1, ct = "A"),
      "ct",
      "X",
      "Y"
    ),
    "invalid"
  )
})

test_that("SpotSweeper sample prefixes are restored only with a verified mapping", {
  skip_if_not_installed("SpatialExperiment")
  srt <- make_coordinate_provenance_object(FALSE)
  spe <- srt_to_spe(srt)
  output <- spe[, c(8, 2, 5, 1, 6, 3, 7, 4)]
  colnames(output) <- paste(
    SummarizedExperiment::colData(output)$sample,
    colnames(output),
    sep = "."
  )
  SummarizedExperiment::colData(output)$value_z <- seq_len(8)
  restored <- spot_sweeper_align_local_output(output, spe, "sample", "value")
  expect_identical(colnames(restored), colnames(spe))
  expect_equal(
    SummarizedExperiment::colData(restored)$value_z,
    match(seq_len(8), c(8, 2, 5, 1, 6, 3, 7, 4))
  )
  changed <- output
  SpatialExperiment::spatialCoords(changed)[1, 1] <- 999
  expect_error(
    spot_sweeper_align_local_output(changed, spe, "sample", "value"),
    "changed spot"
  )
  colnames(changed) <- paste0("wrong.", colnames(output))
  expect_error(
    spot_sweeper_align_local_output(changed, spe, "sample", "value"),
    "changed spot"
  )
  expect_error(
    spot_sweeper_align_local_output(output[, -1], spe, "sample", "value"),
    "changed spot"
  )
})

test_that("v2 coordinate results are rejected after the semantic repair", {
  expect_error(
    spatial_require_coordinate_contract(
      list(coordinate_contract_version = 2L),
      "producer"
    ),
    "rerun"
  )
})

test_that("list image maps refer to each input object's local image names", {
  srt <- make_coordinate_provenance_object()
  objects <- validated_spatial_subset(Seurat::SplitObject(
    srt,
    split.by = "sample"
  ))
  objects$S2@images <- list(slice1 = objects$S2@images$slice2)
  testthat::local_mocked_bindings(spatial_integration_run_model = function(
    method,
    input,
    ...
  ) {
    expect_length(input$cells, 8)
    expect_equal(input$coords$x, rep(c(10, 20, 30, 40), 2))
    list(
      domains = stats::setNames(rep("D1", 8), input$cells),
      raw_result = list()
    )
  })
  for (map in list(c(S1 = "slice1", S2 = "slice1"), "slice1")) {
    expect_no_error(
      out <- validated_spatial_subset(RunSpatialIntegration(
        objects,
        sample.by = "sample",
        image = map,
        verbose = FALSE
      ))
    )
    expect_false(anyNA(out$SpatialIntegration_PRECAST_domain))
    expect_identical(
      out@tools$SpatialIntegration$parameters$coordinate_sources$S2$input_image,
      "slice1"
    )
  }
})

test_that("the shared Visium input produces plottable raw-coordinate results", {
  skip_if_not_installed("BiocNeighbors")
  data(visium_human_pancreas_sub, package = "scop")
  spatial <- suppressWarnings(visium_human_pancreas_sub[, 1:40])
  expected <- SpatialCoordinates(spatial, image = "slice1")$data
  spatial <- RunSpatialNetwork(
    spatial,
    image = "slice1",
    k = 4,
    verbose = FALSE
  )
  spatial <- RunSpatialNeighborhood(
    spatial,
    group.by = "coda_label",
    method = "observed",
    image = "slice1",
    k = 4,
    backend = "r",
    verbose = FALSE
  )
  expect_equal(SpatialCoordinates(spatial, image = "slice1")$data, expected)
  expect_s3_class(SpatialNetworkPlot(spatial), "ggplot")
  expect_s3_class(
    SpatialNeighborhoodPlot(spatial, plot_type = "spatial"),
    "ggplot"
  )
})

test_that("spatial integration preserves named backend domains by cell identity", {
  standardize <- getFromNamespace(
    "spatial_integration_standardize_named_vector",
    "scop"
  )
  cells <- c("cell1", "cell2", "cell3")
  domains <- c(cell3 = "D3", cell1 = "D1", cell2 = "D2")
  expect_identical(
    unname(standardize(domains, cells)),
    c("D1", "D2", "D3")
  )
  expect_named(standardize(domains, cells), cells)
  expect_error(
    standardize(c(cell1 = "D1", cell2 = "D2"), cells),
    "missing.*cell3"
  )
  expect_error(
    standardize(c(cell1 = "D1", cell1 = "D2", cell3 = "D3"), cells),
    "unique"
  )
})

test_that("spatial integration preserves named backend embeddings by cell identity", {
  standardize <- getFromNamespace(
    "spatial_integration_standardize_embedding",
    "scop"
  )
  cells <- c("cell1", "cell2", "cell3")
  embedding <- matrix(
    1:6,
    ncol = 2,
    dimnames = list(c("cell3", "cell1", "cell2"), c("d1", "d2"))
  )
  out <- standardize(embedding, cells)
  expect_identical(rownames(out), cells)
  expect_equal(unname(out[, 1L]), unname(embedding[cells, 1L]))
  expect_error(
    standardize(embedding[c("cell1", "cell2"), , drop = FALSE], cells),
    "exactly"
  )
  extra <- rbind(embedding, cell4 = c(7, 8))
  expect_error(standardize(extra, cells), "exactly")
  dup <- embedding
  rownames(dup) <- c("cell1", "cell1", "cell3")
  expect_error(standardize(dup, cells), "exactly")
  na_ids <- embedding
  rownames(na_ids)[1L] <- NA_character_
  expect_error(standardize(na_ids, cells), "exactly")
})

test_that("spatial integration preserves named backend coords by cell identity", {
  standardize <- getFromNamespace(
    "spatial_integration_standardize_coords",
    "scop"
  )
  cells <- c("cell1", "cell2", "cell3")
  coords <- data.frame(
    x = c(30, 10, 20),
    y = c(3, 1, 2),
    row.names = c("cell3", "cell1", "cell2")
  )
  out <- standardize(coords, cells)
  expect_identical(rownames(out), cells)
  expect_equal(out$x, c(10, 20, 30))
  expect_error(
    standardize(coords[c("cell1", "cell2"), , drop = FALSE], cells),
    "exactly"
  )
  extra <- rbind(coords, cell4 = c(40, 4))
  expect_error(standardize(extra, cells), "exactly")
  dup <- matrix(
    c(10, 20, 30, 1, 2, 3),
    ncol = 2,
    dimnames = list(c("cell1", "cell1", "cell3"), c("x", "y"))
  )
  expect_error(standardize(dup, cells), "exactly|duplicate")
})

test_that("metadata-only sample coordinates resolve the object axis once per call", {
  object <- make_spatial_test_grid()
  object$sample <- c("B", "A", "B", "C")
  original <- object
  calls <- 0L
  resolve <- spatial_analysis_coords
  testthat::local_mocked_bindings(
    spatial_analysis_coords = function(...) {
      calls <<- calls + 1L
      resolve(...)
    },
    .package = "scop"
  )
  for (space in c("raw", "legacy_display")) {
    got <- spatial_sample_coords(object, "sample", coordinate_space = space)
    expect_identical(rownames(got$data), colnames(object))
    expect_equal(got$data$x, unname(object$col))
    expect_equal(got$data$y, unname(object$row))
    expect_identical(names(got$sources), c("B", "A", "C"))
    expect_identical(got$sources$B, got$sources$A)
    expect_identical(got$sources$B, got$sources$C)
  }
  expect_identical(calls, 2L)
  expect_identical(object, original)
})
