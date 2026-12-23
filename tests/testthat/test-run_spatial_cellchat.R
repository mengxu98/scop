make_spatialcellchat_test_object <- function(samples = "s1") {
  cells <- paste0("spot", seq_len(8))
  counts <- matrix(
    rep(seq_len(24), length.out = 6 * length(cells)),
    nrow = 6,
    dimnames = list(paste0("gene", seq_len(6)), cells)
  )
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$celltype <- rep(c("A", "B"), each = 4)
  srt$sample <- rep(samples, length.out = ncol(srt))
  srt$col <- rep(0:3, 2)
  srt$row <- rep(0:1, each = 4)
  srt
}


mock_spatialcellchat_table <- function(sample, analysis.level) {
  data.frame(
    sender = c("A", "B"),
    receiver = c("B", "A"),
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    interaction_name = c("L1_R1", "L2_R2"),
    pathway_name = c("PATH1", "PATH2"),
    classification = c("PATH1", "PATH2"),
    pair_lr = c("L1-R1", "L2-R2"),
    interaction_label = c("L1 - R1", "L2 - R2"),
    interaction_display = c("L1 - R1", "L2 - R2"),
    ligand_display = c("L1", "L2"),
    receptor_display = c("R1", "R2"),
    score = c(0.8, 0.4),
    pvalue = c(0.01, 0.04),
    significant = TRUE,
    neglog10_pvalue = -log10(c(0.01, 0.04)),
    method = "SpatialCellChat",
    sample = sample,
    modality = "spatial",
    analysis_level = analysis.level,
    spatially_constrained = TRUE,
    significance_basis = "spatial_permutation",
    passes_filter = TRUE,
    stringsAsFactors = FALSE
  )
}

local_mock_spatialcellchat_backend <- function(fail = FALSE) {
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(package, name) {
      if (identical(package, "SpatialCellChat")) {
        return(function(...) invisible(NULL))
      }
      if (identical(package, "ComplexHeatmap")) {
        return(thisutils::get_namespace_fun(package, name))
      }
      stop("unexpected namespace lookup")
    },
    spatialcellchat_database = function(...) list(mock = TRUE),
    spatialcellchat_run_one = if (isTRUE(fail)) {
      function(...) stop("backend failed")
    } else {
      function(...) structure(list(mock = TRUE), class = "mock_spatialcellchat")
    },
    spatialcellchat_extract_table = function(
      chat,
      sample,
      analysis.level,
      do.permutation
    ) {
      mock_spatialcellchat_table(sample, analysis.level)
    },
    .package = "scop",
    .env = parent.frame()
  )
}

test_that("coordinate conversion is explicit and micron based", {
  srt <- make_spatialcellchat_test_object()
  metric <- spatialcellchat_metric_coordinates(
    srt,
    cells = colnames(srt),
    image = NULL,
    coord.cols = c("col", "row"),
    technology = "generic",
    coordinate.unit = "pixel",
    ratio = 0.5,
    tol = 5
  )
  expect_equal(unname(metric$data$x), unname(srt$col * 0.5))
  expect_equal(unname(metric$data$x_raw), unname(srt$col))
  expect_equal(unname(metric$data$x_display), unname(srt$col))
  expect_equal(unname(metric$data$y_display), unname(srt$row))
  expect_identical(metric$source$coordinate_unit, "pixel")
  expect_equal(metric$source$scale_to_micron, 0.5)
  expect_equal(metric$spatial.factors, list(ratio = 1, tol = 5))
  expect_error(
    spatialcellchat_metric_coordinates(
      srt,
      colnames(srt),
      NULL,
      c("col", "row"),
      "generic",
      "pixel",
      NULL,
      5
    ),
    "explicit positive"
  )
})

test_that("raw SpatialCellChat coordinates do not require a display scale", {
  counts <- matrix(
    seq_len(24),
    nrow = 3,
    dimnames = list(paste0("gene", 1:3), paste0("spot", 1:8))
  )
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$celltype <- rep(c("A", "B"), each = 4)
  image <- methods::new(
    "VisiumV1",
    image = array(1, dim = c(20, 30, 3)),
    scale.factors = structure(
      list(spot = 1, fiducial = 1, hires = 0.5, lowres = NA_real_),
      class = "scalefactors"
    ),
    coordinates = data.frame(
      imagerow = rep(4:5, each = 4),
      imagecol = rep(5:8, 2),
      row.names = colnames(srt)
    ),
    spot.radius = 0.1,
    assay = "RNA",
    key = "v1_"
  )
  srt[["slice"]] <- image

  metric <- spatialcellchat_metric_coordinates(
    srt,
    cells = colnames(srt),
    image = "slice",
    coord.cols = c("col", "row"),
    technology = "visium",
    coordinate.unit = "pixel",
    ratio = 1,
    tol = 1
  )

  expect_equal(metric$data$x, metric$data$x_raw)
  expect_equal(metric$data$y, metric$data$y_raw)
  expect_equal(metric$data$x_display, metric$data$x_raw)
  expect_equal(metric$data$y_display, metric$data$y_raw)
  expect_identical(metric$source$plot_coordinate_space, "raw")

  local_mock_spatialcellchat_backend()
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    image = "slice",
    technology = "visium",
    analysis.level = "cell",
    coordinate.unit = "pixel",
    ratio = 1,
    tol = 1,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  stored <- out@tools$SpatialCellChat$results$default$ALL
  expect_identical(stored$source$plot_coordinate_space, "raw")
  expect_equal(stored$coordinates$x_display, stored$coordinates$x_raw)
  expect_equal(stored$coordinates$y_display, stored$coordinates$y_raw)
})
test_that("strict auto detection refuses ambiguous generic data", {
  srt <- make_spatialcellchat_test_object()
  expect_error(
    spatialcellchat_detect_technology(srt, "auto"),
    "Supply.*technology"
  )
  expect_error(
    spatialcellchat_detect_level(srt, "auto", "generic", NULL),
    "Cannot determine"
  )
})

test_that("Visium scale evidence and multi-image selection are strict", {
  srt <- make_spatialcellchat_test_object()
  srt@misc$scalefactors_json <- list(
    slice1 = list(spot_diameter_fullres = 130)
  )
  expect_equal(spatialcellchat_visium_spot_diameter(srt, "slice1"), 130)
  testthat::local_mocked_bindings(
    Images = function(object) c("slice1", "slice2"),
    .package = "SeuratObject"
  )
  expect_error(
    spatialcellchat_image_map(srt, "ALL", image = NULL),
    "Multiple spatial images"
  )
})

test_that("standard Seurat Visium scale factors provide the full-resolution diameter", {
  data(visium_human_pancreas_sub)
  diameter <- spatialcellchat_visium_spot_diameter(
    visium_human_pancreas_sub,
    "slice1"
  )
  expect_equal(diameter, 35.69412, tolerance = 1e-6)
})

test_that("composition validation aligns and normalizes spots", {
  cells <- paste0("spot", 1:3)
  composition <- matrix(
    c(2, 1, 1, 3, 4, 1),
    nrow = 3,
    dimnames = list(cells, c("A", "B"))
  )
  out <- spatialcellchat_validate_composition(
    composition[, c("B", "A")],
    cells,
    groups = c("A", "B"),
    normalize = TRUE
  )
  expect_true(out$normalized)
  expect_equal(unname(rowSums(out$data)), rep(1, 3))
  expect_identical(colnames(out$data), c("A", "B"))
  expect_error(
    spatialcellchat_validate_composition(composition[-1, ], cells),
    "missing selected spots"
  )
})

test_that("expression validation rejects scientifically invalid backend input", {
  srt <- make_spatialcellchat_test_object()
  expression <- GetAssayData5(srt, assay = "RNA", layer = "data")
  expect_true(spatialcellchat_validate_expression(expression, colnames(srt)))

  negative <- as.matrix(expression)
  negative[[1L]] <- -1
  expect_error(
    spatialcellchat_validate_expression(negative, colnames(srt)),
    "non-negative"
  )

  non_finite <- as.matrix(expression)
  non_finite[[1L]] <- Inf
  expect_error(
    spatialcellchat_validate_expression(non_finite, colnames(srt)),
    "non-finite"
  )

  expect_error(
    spatialcellchat_validate_expression(expression, rev(colnames(srt))),
    "do not align"
  )
})

test_that("pathway-level output is retained when ligand-receptor extraction fails", {
  chat <- list(
    net = list(prob = array(0.4, dim = c(1, 1, 1))),
    netP = list(
      prob = array(
        0.8,
        dim = c(1, 1, 1),
        dimnames = list("A", "B", "PATH1")
      )
    )
  )
  testthat::local_mocked_bindings(
    get_namespace_fun = function(package, name) {
      expect_identical(package, "SpatialCellChat")
      expect_identical(name, "subsetCommunication")
      function(object, slot.name = "net") {
        stop("'names' attribute [1] must be the same length as the vector [0]")
      }
    }
  )
  table <- spatialcellchat_extract_table(
    chat,
    sample = "sample1",
    analysis.level = "spot",
    do.permutation = TRUE
  )
  expect_identical(table$result_level, "pathway")
  expect_identical(table$pathway_name, "PATH1")
  expect_true(is.na(table$interaction_name))
  expect_identical(
    table$significance_basis,
    "aggregated_ligand_receptor_probability"
  )
})

test_that("empty SpatialCellChat ligand-receptor and pathway outputs fail explicitly", {
  chat <- list(
    net = list(prob = array(numeric(), dim = c(2, 2, 0))),
    netP = list(prob = array(numeric(), dim = c(2, 2, 0)))
  )
  testthat::local_mocked_bindings(
    get_namespace_fun = function(...) stop("subsetCommunication must not run")
  )
  expect_error(
    spatialcellchat_extract_table(
      chat,
      sample = "sample1",
      analysis.level = "spot",
      do.permutation = TRUE
    ),
    "neither ligand-receptor nor pathway-level"
  )
})

test_that("SpatialCellChat backend calls avoid global progress handlers", {
  testthat::local_mocked_bindings(
    get_namespace_fun = function(package, name) {
      if (identical(package, "future.apply")) {
        stop("future.apply must not be used by the compatibility path")
      }
      if (identical(package, "spatstat.sparse")) {
        return(function(...) structure(list(...), class = "mock_sparse3d"))
      }
      expect_identical(package, "SpatialCellChat")
      if (identical(name, "identifyOverExpressedGenes")) {
        return(compiler::cmpfun(function(object) {
          computeExpr_LR(object)
        }))
      }
      if (identical(name, "computeExpr_LR")) {
        return(compiler::cmpfun(function(object) {
          computeExpr_complex(object)
        }))
      }
      if (identical(name, "computeExpr_complex")) {
        return(compiler::cmpfun(function(object) {
          sum(my_future_sapply(1:3, identity, strategy.message = FALSE)) +
            object
        }))
      }
      if (identical(name, "computeCommunProb")) {
        return(compiler::cmpfun(function(object) {
          my_as_sparse3Darray(object)
        }))
      }
      if (identical(name, "my_as_sparse3Darray")) {
        return(function(x, ...) x)
      }
      function(...) NULL
    }
  )
  expect_equal(
    spatialcellchat_call(
      "identifyOverExpressedGenes",
      list(object = 1),
      analysis.level = "cell"
    ),
    7
  )
  sparse_input <- list(
    Matrix::Matrix(diag(c(1, 0)), sparse = TRUE),
    Matrix::Matrix(diag(c(0, 2)), sparse = TRUE)
  )
  sparse_output <- spatialcellchat_call(
    "computeCommunProb",
    list(object = sparse_input),
    analysis.level = "cell"
  )
  expect_s3_class(sparse_output, "mock_sparse3d")
  expect_identical(sparse_output$dims, c(2L, 2L, 2L))
  expect_identical(sparse_output$k, c(1L, 2L))
})

test_that("SpatialCellChat ignores unavailable private compatibility helpers", {
  testthat::local_mocked_bindings(
    get_namespace_fun = function(package, name) {
      if (
        identical(package, "SpatialCellChat") && identical(name, "subsetData")
      ) {
        return(function(object) object + 1)
      }
      stop("private helper is unavailable")
    },
    .package = "scop"
  )

  expect_equal(
    spatialcellchat_call(
      "subsetData",
      list(object = 1),
      analysis.level = "cell"
    ),
    2
  )
})

test_that("RunSpatialCellChat stores truthful schema and unified CCC rows", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  expect_identical(out@tools$SpatialCellChat$active_result, "default")
  expect_equal(out@tools$SpatialCellChat$parameters$interaction.range, 250)
  expect_equal(out@tools$SpatialCellChat$parameters$scale.distance, 0.2)
  expect_null(out@tools$SpatialCellChat$results$default$ALL$native_object)
  stored_coords <- out@tools$SpatialCellChat$results$default$ALL$coordinates
  expect_true(all(
    c(
      "x",
      "y",
      "x_raw",
      "y_raw",
      "x_display",
      "y_display"
    ) %in%
      colnames(stored_coords)
  ))
  expect_identical(
    out@tools$SpatialCellChat$results$default$ALL$diagnostics$interpretation,
    "cell-level communication"
  )
  spatial_rows <- out@tools$CCC$long_table$method == "SpatialCellChat"
  expect_true(any(spatial_rows))
  expect_true(all(out@tools$CCC$long_table$spatially_constrained[spatial_rows]))
  expect_identical(
    out@tools$SpatialCellChat$long_table$method,
    rep("SpatialCellChat", 2)
  )
  expect_error(GetCCCObject(out, method = "SpatialCellChat"), "not stored")
  incoming <- SpatialCellChatPlot(out, plot_type = "incoming")
  network <- SpatialCellChatPlot(
    out,
    plot_type = "spatial_network",
    title = "Custom title"
  )
  expect_s3_class(incoming, "ggplot")
  expect_s3_class(network, "ggplot")
  expect_null(incoming$labels$subtitle)
  expect_null(network$labels$subtitle)
  expect_identical(network$labels$title, "Custom title")
  expect_error(
    SpatialCellChatPlot(out, plot_type = "pathway"),
    "signaling.*required"
  )
  expect_error(
    SpatialCellChatPlot(out, plot_type = "lr_spatial"),
    "pairLR.use.*required"
  )
  pathway <- SpatialCellChatPlot(
    out,
    plot_type = "pathway",
    signaling = "PATH1"
  )
  outgoing <- SpatialCellChatPlot(
    out,
    plot_type = "outgoing",
    signaling = "PATH1"
  )
  receiving <- SpatialCellChatPlot(
    out,
    plot_type = "pathway",
    signaling = "PATH1",
    direction = "incoming"
  )
  expect_equal(
    pathway$data$communication_score,
    outgoing$data$communication_score
  )
  expect_equal(
    pathway$data$communication_score,
    ifelse(pathway$data$label == "A", 0.8, NA_real_)
  )
  expect_equal(
    receiving$data$communication_score,
    ifelse(receiving$data$label == "B", 0.8, NA_real_)
  )
  expect_s3_class(
    SpatialCellChatPlot(out, plot_type = "lr_spatial", pairLR.use = "L1_R1"),
    "ggplot"
  )
  expect_s3_class(
    CCCNetworkPlot(out, method = "SpatialCellChat", plot_type = "circle"),
    "recordedplot"
  )
  expect_s3_class(
    CCCHeatmap(out, method = "SpatialCellChat", plot_type = "bubble"),
    "ggplot"
  )
  expect_s3_class(
    CCCStatPlot(out, method = "SpatialCellChat", plot_type = "bar"),
    "ggplot"
  )
})

test_that("cell, spot, and composition routes stay semantically distinct", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  common <- list(
    object = srt,
    group.by = "celltype",
    technology = "generic",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  cell <- do.call(RunSpatialCellChat, c(common, list(analysis.level = "cell")))
  spot <- do.call(RunSpatialCellChat, c(common, list(analysis.level = "spot")))
  composition <- matrix(
    rep(c(0.7, 0.3), ncol(srt)),
    nrow = ncol(srt),
    byrow = TRUE,
    dimnames = list(colnames(srt), c("A", "B"))
  )
  composed <- do.call(
    RunSpatialCellChat,
    c(
      common,
      list(
        analysis.level = "composition",
        composition = composition
      )
    )
  )
  expect_identical(cell@tools$SpatialCellChat$summary$analysis_level, "cell")
  expect_identical(spot@tools$SpatialCellChat$summary$analysis_level, "spot")
  expect_identical(
    composed@tools$SpatialCellChat$summary$analysis_level,
    "composition"
  )
  expect_match(
    spot@tools$SpatialCellChat$results$default$ALL$diagnostics$interpretation,
    "spot/domain"
  )
  expect_error(
    do.call(
      RunSpatialCellChat,
      c(
        common,
        list(
          analysis.level = "spot",
          contact.dependent = TRUE,
          contact.range = 10
        )
      )
    ),
    "not cells"
  )
})

test_that("CellChat and SpatialCellChat rows coexist without method theft", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  cellchat <- mock_spatialcellchat_table("legacy", "cell")
  cellchat$method <- "CellChat"
  cellchat$modality <- NA_character_
  cellchat$analysis_level <- NA_character_
  cellchat$spatially_constrained <- NA
  cellchat$significance_basis <- NA_character_
  cellchat$passes_filter <- NA
  srt@tools$CCC <- list(
    method = "CCC",
    methods = "CellChat",
    long_table = cellchat,
    metadata = list()
  )
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  expect_setequal(out@tools$CCC$methods, c("CellChat", "SpatialCellChat"))
  expect_true(all(
    c("CellChat", "SpatialCellChat") %in% out@tools$CCC$long_table$method
  ))
  legacy <- out@tools$CCC$long_table$method == "CellChat"
  expect_true(all(is.na(out@tools$CCC$long_table$spatially_constrained[
    legacy
  ])))
})

test_that("multi-sample runs remain isolated and require sample-aware access", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object(samples = c("s1", "s2"))
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    sample.by = "sample",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 1,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  expect_identical(
    names(out@tools$SpatialCellChat$results$default),
    c("s1", "s2")
  )
  expect_true(all(vapply(
    out@tools$SpatialCellChat$results$default,
    function(x) length(unique(x$interactions$sample)) == 1L,
    logical(1)
  )))
  expect_error(SpatialCellChatPlot(out), "select.*sample")
  expect_s3_class(
    SpatialCellChatPlot(out, sample = "s1", plot_type = "outgoing"),
    "ggplot"
  )
})

test_that("backend failure leaves the object unchanged", {
  local_mock_spatialcellchat_backend(fail = TRUE)
  srt <- make_spatialcellchat_test_object()
  before <- srt@tools
  expect_error(
    RunSpatialCellChat(
      srt,
      group.by = "celltype",
      technology = "generic",
      analysis.level = "cell",
      coordinate.unit = "micron",
      tol = 5,
      database = "custom",
      custom.db = list(mock = TRUE),
      verbose = FALSE
    ),
    "backend failed"
  )
  expect_identical(srt@tools, before)
})

test_that("full storage exposes native objects and protects result names", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    store.object = "full",
    backend = "r",
    verbose = FALSE
  )
  expect_s3_class(
    GetCCCObject(out, method = "SpatialCellChat"),
    "mock_spatialcellchat"
  )
  expect_error(
    RunSpatialCellChat(
      out,
      group.by = "celltype",
      technology = "generic",
      analysis.level = "cell",
      coordinate.unit = "micron",
      tol = 5,
      database = "custom",
      custom.db = list(mock = TRUE),
      verbose = FALSE
    ),
    "already exists"
  )
})

test_that("appended SpatialCellChat results retain per-result coordinate contracts", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  common <- list(
    group.by = "celltype",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  out <- do.call(
    RunSpatialCellChat,
    c(
      list(object = srt),
      common,
      list(
        result.name = "first"
      )
    )
  )
  out@tools$SpatialCellChat$results$first$ALL$source$coordinate_contract_version <- NULL
  out <- do.call(
    RunSpatialCellChat,
    c(
      list(object = out),
      common,
      list(
        result.name = "second"
      )
    )
  )
  expect_setequal(
    names(out@tools$SpatialCellChat$results),
    c("first", "second")
  )
  expect_error(
    SpatialCellChatPlot(out, result.name = "first", plot_type = "outgoing"),
    "rerun\\s+RunSpatialCellChat"
  )
  expect_s3_class(
    SpatialCellChatPlot(out, result.name = "second", plot_type = "outgoing"),
    "ggplot"
  )
})

test_that("unified CCC plots reject old SpatialCellChat coordinate results", {
  local_mock_spatialcellchat_backend()
  srt <- make_spatialcellchat_test_object()
  out <- RunSpatialCellChat(
    srt,
    group.by = "celltype",
    technology = "generic",
    analysis.level = "cell",
    coordinate.unit = "micron",
    tol = 5,
    min.cells = 2,
    min.links = 1,
    nboot = 2,
    database = "custom",
    custom.db = list(mock = TRUE),
    backend = "r",
    verbose = FALSE
  )
  out@tools$SpatialCellChat$parameters$coordinate_contract_version <- NULL

  expect_error(
    CCCNetworkPlot(out, method = "SpatialCellChat", plot_type = "circle"),
    "rerun\\s+RunSpatialCellChat"
  )
  expect_error(
    CCCHeatmap(out, method = "SpatialCellChat", plot_type = "bubble"),
    "rerun\\s+RunSpatialCellChat"
  )
  expect_error(
    CCCStatPlot(out, method = "SpatialCellChat", plot_type = "bar"),
    "rerun\\s+RunSpatialCellChat"
  )

  without_cache <- out
  without_cache@tools$CCC <- NULL
  expect_error(
    CCCNetworkPlot(
      without_cache,
      method = "SpatialCellChat",
      plot_type = "circle"
    ),
    "rerun\\s+RunSpatialCellChat"
  )
})

test_that("SpatialCellChat selects image assay cells without inspecting unrelated labels", {
  object <- make_spatialcellchat_test_object()
  selected <- colnames(object)[c(1, 2, 5, 6)]
  object[["Spatial"]] <- SeuratObject::CreateAssay5Object(
    counts = GetAssayData5(object, cells = selected),
    data = GetAssayData5(object, layer = "data", cells = selected)
  )
  object[["roi"]] <- SeuratObject::CreateFOV(
    object[[]][selected, c("col", "row")],
    type = "centroids",
    assay = "Spatial",
    key = "roi_"
  )
  object$celltype[!colnames(object) %in% selected] <- NA_character_
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(...) function(...) NULL,
    spatialcellchat_database = function(...) list(mock = TRUE),
    spatialcellchat_run_one = function(...) list(mock = TRUE),
    spatialcellchat_extract_table = function(
      chat,
      sample,
      analysis.level,
      do.permutation
    ) {
      mock_spatialcellchat_table(sample, analysis.level)
    }
  )
  result <- RunSpatialCellChat(
    object,
    image = "roi",
    group.by = "celltype",
    technology = "atera",
    tol = 5,
    min.cells = 1,
    min.links = 1,
    do.permutation = FALSE,
    verbose = FALSE
  )
  expect_setequal(result@tools$SpatialCellChat$cells, selected)
  expect_identical(result@tools$SpatialCellChat$parameters$assay, "Spatial")
  expect_identical(colnames(result), colnames(object))
})

test_that("spatial communication network summarizes each ordered pair within sample", {
  ids <- data.frame(
    sender = c("x\ry", "x", "x", "x\ry", NA_character_),
    receiver = c("z", "y\rz", "y\rz", "z", "z"),
    sample = c("A", "A", "A", "B", "A"),
    score = c(0.1, 0.3, NA_real_, 0.9, 1)
  )
  for (index in list(seq_len(nrow(ids)), nrow(ids):1L, c(4L, 2L, 1L, 5L, 3L))) {
    network <- spatialcellchat_extract_network(ids[index, , drop = FALSE])
    expect_named(network, c("sender", "receiver", "sample", "weight", "count"))
    expect_identical(nrow(unique(network[, 1:3])), nrow(network))
    expect_equal(sum(network$count), sum(stats::complete.cases(ids[, 1:3])))
    expect_equal(
      sum(network$weight),
      sum(ids$score[!is.na(ids$sender)], na.rm = TRUE)
    )
    expect_equal(
      network$weight[network$sender == "x" & network$sample == "A"],
      0.3
    )
    expect_identical(
      network$count[network$sender == "x" & network$sample == "A"],
      2
    )
  }
  expect_identical(
    spatialcellchat_extract_network(ids[FALSE, , drop = FALSE]),
    data.frame()
  )
})
