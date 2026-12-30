test_that("public object arguments have no transitional input names", {
  exports <- getNamespaceExports("scop")
  names_with_srt <- Filter(
    function(name) {
      fun <- getExportedValue("scop", name)
      is.function(fun) && "srt" %in% names(formals(fun))
    },
    exports
  )
  expect_length(names_with_srt, 0L)
  for (fun in list(
    RunBenchmark,
    RunDEtest,
    RunDoubletCalling,
    RunSpatialVariableFeatures,
    RunStandardWorkflow
  )) {
    expect_error(fun(srt = stop("forced input")), "srt.*object")
    expect_error(do.call(fun, list(object = NULL, srt = NULL)), "srt.*object")
  }
})

test_that("point aesthetics have one spelling and reject removed options", {
  for (fun in list(
    CellScoringPlot,
    DorotheaPlot,
    scPagwasPlot,
    SpatialCellChatPlot,
    VECTORPlot,
    SCENICPlot,
    tAgePlot
  )) {
    arguments <- names(formals(fun))
    expect_true("pt.size" %in% arguments)
    expect_false(any(
      c("point.size", "point.alpha", "point_size", "point_alpha") %in% arguments
    ))
  }
  expect_error(CellScoringPlot(point.size = 1), "point.size.*pt.size")
  expect_error(SCENICPlot(point_alpha = 0.5), "point_alpha.*pt.alpha")
  expect_error(VECTORPlot(point.alpha = 0.5), "point.alpha.*pt.alpha")
  expect_error(tAgePlot(point_size = 1), "point_size.*pt.size")
})

test_that("a placeholder cannot move a seed into the time budget", {
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(1:16, 4, dimnames = list(letters[1:4], LETTERS[1:4])),
    sparse = TRUE
  ))
  testthat::local_mocked_bindings(
    benchmark_run_integration_core = function(seed, timeout, ...) {
      stop(sprintf("seed=%d timeout=%d", seed, timeout), call. = FALSE)
    },
    .package = "scop"
  )
  run <- function(...) RunBenchmark(...)
  args <- list(object, "integration", "Uncorrected", batch = "batch")
  expect_error(do.call(run, c(args, list(seed = 42))), "seed=42 timeout=3600")
  expect_error(
    do.call(run, c(args, list(seed = 42, timeout = 4, execution = "isolated"))),
    "seed=42 timeout=4"
  )
  expect_error(
    do.call(run, c(args, list(quote(expr = ), 42L))),
    "missing|empty|by name"
  )
})

test_that("shifted optional arguments require names even through forwarding", {
  draw <- function(...) tAgePlot(...)
  args <- list(
    NULL,
    NULL,
    "group",
    NULL,
    "tAge",
    "box",
    "Chinese",
    NULL,
    1,
    2.2,
    NULL,
    0.35
  )
  expect_error(do.call(draw, args), "pt.alpha.*by name")
  expect_error(tAgePlot(NULL, , , , , , , , , , , 0.35), "pt.alpha.*by name")
  expect_error(
    RunSpatialNetwork(NULL, , , , , , , , , NULL),
    "sample.by.*by name"
  )
  expect_error(RunscPagwas(NULL, , stop("forced input")), "gwas_data.*by name")
  expect_error(
    RunscPagwas(object = NULL, stop("forced input")),
    "gwas_data.*by name"
  )
  expect_error(RunscPagwas(gwas_data = NULL, 1), "gwas_data.*required")
  expect_error(
    RunscPagwas(single_data = stop("forced input")),
    "single_data.*object"
  )
})
