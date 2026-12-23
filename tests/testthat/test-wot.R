test_that("WOT uses the observed numeric times and preserves population outputs", {
  data(pancreas_sub, package = "scop", envir = environment())
  counts <- SeuratObject::LayerData(pancreas_sub, layer = "counts")[, seq_len(
    18L
  )]
  genes <- head(order(Matrix::rowSums(counts > 0), decreasing = TRUE), 20L)
  object <- SeuratObject::CreateSeuratObject(counts[genes, ])
  object$Time <- rep(c(11L, 2L, 5L), length.out = ncol(object))
  object$Group <- rep(c("Z+", "A/B"), each = 3L, length.out = ncol(object))
  object$cell_growth_rate <- seq(.85, 1.25, length.out = ncol(object))
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) stop("Python must not start"),
    check_python = function(...) stop("Python must not start"),
    .package = "scop"
  )
  run <- function(x, from, to, ...) {
    RunWOT(
      x,
      group.by = "Group",
      time_from = from,
      time_to = to,
      get_coupling = TRUE,
      growth_iters = 1L,
      tmap_out = NULL,
      backend = "cpp",
      verbose = FALSE,
      ...
    )
  }
  set.seed(81)
  rng <- .Random.seed
  numeric <- run(object, 2, 11)
  factors <- object
  factors$Time <- factor(factors$Time, levels = c("11", "2", "5"))
  fitted <- run(factors, "2", "11")

  expect_identical(fitted@misc, numeric@misc)
  expect_identical(fitted$time_field, object$Time)
  expect_identical(colnames(fitted), colnames(object))
  expect_identical(rng, .Random.seed)
  expect_named(
    numeric@misc,
    c("trajectory_2", "fates_2", "transition_2_to_11", "coupling_2_to_11")
  )
  expect_named(numeric@misc$trajectory_2, c("Z+", "A/B"))
  expect_identical(rownames(numeric@misc$trajectory_2), colnames(object))
  expect_equal(
    colSums(numeric@misc$trajectory_2[object$Time == 5L, ]),
    c("Z+" = 1, "A/B" = 1)
  )
  expect_true(all(numeric@misc$fates_2[object$Time > 2L, ] == 0))
  expect_equal(sum(as.matrix(numeric@misc$transition_2_to_11)), 1)
  first <- run(object, 2, 5)@misc$coupling_2_to_5
  second <- run(object, 5, 11)@misc$coupling_5_to_11
  expect_equal(
    as.matrix(numeric@misc$coupling_2_to_11),
    as.matrix(first) %*% as.matrix(second)
  )
  labels <- object
  labels$Time <- factor(
    c("late", "middle", "early")[match(labels$Time, c(11, 2, 5))],
    levels = c("late", "middle", "early")
  )
  coded <- object
  coded$Time <- as.integer(labels$Time) - 1L
  expect_identical(
    unname(run(labels, "late", "early")@misc),
    unname(run(coded, 0, 2)@misc)
  )
  adjacent <- object
  close <- 1 + c(1, 2, 3) * .Machine$double.eps
  adjacent$Time <- close[match(adjacent$Time, c(2, 5, 11))]
  precise <- run(adjacent, close[1L], close[3L])
  expect_identical(names(precise@misc)[1L], "trajectory_1.0000000000000002")
  expect_true(all(precise@misc[[2L]][adjacent$Time > close[1L], ] == 0))
  expect_error(run(object, 11, 2), "ending time cannot precede")
  expect_error(
    run(object, 2, 11, return_seurat = FALSE),
    "requires Seurat input and output"
  )
  if (rlang::is_installed("rhdf5")) {
    path <- withr::local_tempdir()
    cached <- function(x, from, to) {
      RunWOT(
        x,
        group.by = "Group",
        time_from = from,
        time_to = to,
        get_coupling = TRUE,
        growth_iters = 1L,
        dirpath = path,
        tmap_out = "maps/example",
        backend = "cpp",
        verbose = FALSE
      )
    }
    expect_identical(cached(object, 2, 11)@misc, numeric@misc)
    paths <- list.files(file.path(path, "maps"), full.names = TRUE)
    expect_identical(
      basename(paths),
      c("example_2.0_5.0.h5ad", "example_5.0_11.0.h5ad")
    )
    hashes <- tools::md5sum(paths)
    expect_identical(cached(factors, "2", "11")@misc, numeric@misc)
    expect_identical(tools::md5sum(paths), hashes)
    expect_error(cached(coded, 0, 2), "new.*prefix")
  }
})

test_that("Python WOT creates and reuses H5AD maps without changing AnnData", {
  skip_if_not(reticulate::py_available(initialize = FALSE))
  skip_if_not(reticulate::py_module_available("wot"))
  skip_if_not(reticulate::py_module_available("scanpy"))
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) invisible(NULL),
    .package = "scop"
  )
  withr::local_options(scop_skip_python_prepare = TRUE)
  data(pancreas_sub, package = "scop", envir = environment())
  counts <- SeuratObject::LayerData(pancreas_sub, layer = "counts")[, seq_len(
    9L
  )]
  genes <- head(order(Matrix::rowSums(counts > 0), decreasing = TRUE), 12L)
  object <- SeuratObject::CreateSeuratObject(counts[genes, ])
  scaled <- log1p(counts[genes, ])
  SeuratObject::LayerData(object[["RNA"]], layer = "data") <- scaled
  object$Time <- rep(c(2L, 5L, 11L), each = 3L)
  object$Group <- rep(c("A", "B", "B"), 3L)
  path <- withr::local_tempdir()
  legacy_reader <- reticulate::py_eval("hasattr(__import__('anndata'), 'read')")
  run <- function(return_seurat = TRUE) {
    suppressWarnings(RunWOT(
      object,
      group.by = "Group",
      time_from = 2,
      time_to = 11,
      layer_x = "data",
      get_coupling = TRUE,
      growth_iters = 3L,
      dirpath = path,
      tmap_out = "maps/example",
      assay_y = character(),
      return_seurat = return_seurat,
      verbose = FALSE
    ))
  }
  a <- run()
  files <- list.files(file.path(path, "maps"), full.names = TRUE)
  expect_length(files[endsWith(files, ".h5ad")], 2L)
  growth <- utils::read.delim(file.path(path, "maps", "example_g.txt"))
  expect_named(growth, c("id", "g0", "g1", "g2", "g3"))
  expect_identical(growth$id, colnames(object)[object$Time < 11])
  Sys.setFileTime(files, as.POSIXct("2001-01-01", tz = "UTC"))
  times <- file.info(files)$mtime
  b <- run()
  expect_identical(file.info(files)$mtime, times)
  expect_equal(a@misc, b@misc, tolerance = 0)
  expect_identical(lapply(a@misc, dimnames), lapply(b@misc, dimnames))
  expect_identical(rownames(a@misc$fates_2), colnames(object))
  previous <- getOption("scop_adata_float64")
  adata <- run(return_seurat = FALSE)
  dtype <- reticulate::import("operator")$attrgetter("X.dtype.name")
  expect_identical(dtype(adata), "float64")
  expect_identical(
    unname(as.matrix(adata$X)),
    unname(t(as.matrix(scaled)))
  )
  expect_identical(getOption("scop_adata_float64"), previous)
  expect_identical(
    reticulate::py_eval("hasattr(__import__('anndata'), 'read')"),
    legacy_reader
  )
})
