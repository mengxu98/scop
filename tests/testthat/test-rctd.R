rctd_nonzero_shared_features <- function(st_counts, ref_counts) {
  st_counts <- methods::as(st_counts, "dgCMatrix")
  ref_counts <- methods::as(ref_counts, "dgCMatrix")
  quality <- rctd_sparse_quality_cpp(st_counts, ref_counts)
  rownames(st_counts)[quality$keep_features]
}
make_rctd_validation_pair <- function() {
  counts <- matrix(
    c(4, 1, 0, 3, 2, 1),
    nrow = 3,
    dimnames = list(paste0("Gene", 1:3), paste0("Cell", 1:2))
  )
  counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  spatial <- SeuratObject::CreateSeuratObject(counts)
  reference <- SeuratObject::CreateSeuratObject(counts)
  reference$celltype <- c("Alpha", "Beta")
  list(spatial = spatial, reference = reference)
}

test_that("RunRCTD validates result names and storage before backend work", {
  pair <- make_rctd_validation_pair()
  backend_touched <- FALSE
  testthat::local_mocked_bindings(
    check_r = function(...) {
      backend_touched <<- TRUE
      stop("backend check should not run")
    },
    rctd_run_spacexr = function(...) {
      backend_touched <<- TRUE
      stop("backend should not run")
    },
    .package = "scop"
  )
  invalid <- list(
    prefix = list("", 1L),
    tool_name = list("", 1L),
    store_results = list(1L, NA)
  )
  base_args <- list(
    object = pair$spatial,
    reference = pair$reference,
    reference_label = "celltype",
    verbose = FALSE
  )
  for (arg in names(invalid)) {
    pattern <- if (identical(arg, "store_results")) {
      "store_results.*TRUE or FALSE"
    } else {
      paste0(arg, ".*single non-empty string")
    }
    for (value in invalid[[arg]]) {
      args <- base_args
      args[[arg]] <- value
      expect_error(do.call(RunRCTD, args), pattern)
    }
  }
  expect_false(backend_touched)
})

test_that("RCTD sparse quality helper matches R sparse summaries", {
  st_dense <- matrix(
    c(
      1,
      0,
      2,
      0,
      0,
      0,
      3,
      0,
      0,
      0,
      5,
      0,
      0,
      0,
      0
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:5), paste0("Spot", 1:3))
  )
  ref_dense <- matrix(
    c(
      0,
      4,
      0,
      1,
      2,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      1,
      1,
      0,
      0,
      0,
      0,
      7,
      0
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:5), paste0("Cell", 1:4))
  )
  st <- methods::as(Matrix::Matrix(st_dense, sparse = TRUE), "dgCMatrix")
  ref <- methods::as(Matrix::Matrix(ref_dense, sparse = TRUE), "dgCMatrix")

  out <- rctd_sparse_quality_cpp(st, ref)
  keep <- Matrix::rowSums(st) > 0 & Matrix::rowSums(ref) > 0

  expect_equal(out$keep_features, unname(keep))
  expect_equal(
    out$st_numi,
    unname(Matrix::colSums(st[keep, , drop = FALSE]))
  )
  expect_equal(
    out$ref_numi,
    unname(Matrix::colSums(ref[keep, , drop = FALSE]))
  )
  expect_equal(rctd_nonzero_shared_features(st, ref), rownames(st)[keep])
})

test_that("RCTD keeps the installed spacexr and falls back only when missing", {
  requested <- character()
  local_available <- TRUE
  testthat::local_mocked_bindings(
    check_r = function(pkgs, install = TRUE, verbose = FALSE) {
      requested <<- c(requested, paste(pkgs, install))
      values <- rep(TRUE, length(pkgs))
      if (identical(pkgs, "spacexr") && !install) {
        values <- local_available
      }
      stats::setNames(as.list(values), sub("^.*/", "", pkgs))
    },
    .package = "scop"
  )
  expect_invisible(rctd_require_namespaces(c("spacexr", "S4Vectors")))
  expect_identical(requested, c("spacexr FALSE", "S4Vectors TRUE"))
  requested <- character()
  local_available <- FALSE
  expect_invisible(rctd_require_namespaces("spacexr"))
  expect_identical(requested, c("spacexr FALSE", "dmcable/spacexr TRUE"))
  expect_invisible(rctd_require_namespaces(c(
    "SpatialExperiment",
    "SummarizedExperiment",
    "S4Vectors"
  )))

  testthat::local_mocked_bindings(
    check_r = function(...) list(unexpected = TRUE),
    .package = "scop"
  )
  expect_error(
    rctd_require_namespaces("spacexr"),
    "invalid result"
  )
})

test_that("spacexr API variants prefer new and accept complete legacy exports", {
  new_api <- c("createRctd", "runRctd")
  legacy_api <- c("SpatialRNA", "Reference", "create.RCTD", "run.RCTD")
  args <- list(
    st_counts = matrix(1, 2, 2),
    coords = data.frame(x = 1:2, y = 1:2),
    st_numi = 1:2,
    ref_counts = matrix(1, 2, 2),
    ref_labels = c("A", "B"),
    ref_numi = 1:2,
    rctd_mode = "doublet",
    max_cores = 1,
    create_rctd_params = list(),
    run_rctd_params = list()
  )
  testthat::local_mocked_bindings(
    .package = "scop",
    rctd_require_namespaces = function(...) invisible(TRUE),
    rctd_run_spacexr_new = function(...) "new_api",
    rctd_run_spacexr_old = function(...) "old_api",
    rctd_spacexr_exports = function() new_api
  )
  expect_identical(do.call(rctd_run_spacexr, args), "new_api")

  testthat::local_mocked_bindings(
    .package = "scop",
    rctd_require_namespaces = function(...) invisible(TRUE),
    rctd_run_spacexr_new = function(...) stop("new API must not run"),
    rctd_run_spacexr_old = function(...) "old_api",
    rctd_spacexr_exports = function() legacy_api
  )
  expect_identical(do.call(rctd_run_spacexr, args), "old_api")
})

test_that("legacy RCTD extracts weights for the mode actually fitted", {
  testthat::skip_if_not_installed("spacexr")
  testthat::skip_if(!"run.RCTD" %in% getNamespaceExports("spacexr"))
  spots <- "spot"
  cell_types <- c("A", "B", "C")
  make_spatial <- methods::setClass(
    "RCTDModeTestSpatial",
    slots = c(counts = "matrix", coords = "data.frame"),
    where = environment()
  )
  make_fit <- methods::setClass(
    "RCTDModeTestFit",
    slots = c(results = "list", spatialRNA = "ANY", cell_type_info = "list"),
    where = environment()
  )
  counts <- matrix(5, 1L, 1L, dimnames = list("gene", spots))
  coords <- data.frame(x = 1, y = 1, row.names = spots)
  unrestricted <- matrix(
    c(0.2, 0.3, 0.5),
    1L,
    dimnames = list(spots, cell_types)
  )
  doublet <- matrix(c(1, 0, 0), 1L, dimnames = list(spots, cell_types))
  providers <- list(
    SpatialRNA = function(...) NULL,
    Reference = function(...) NULL,
    create.RCTD = function(...) NULL,
    run.RCTD = function(object, doublet_mode = "doublet") {
      fitted <- switch(
        doublet_mode,
        doublet = list(weights = unrestricted),
        multi = list(list(
          all_weights = as.numeric(unrestricted),
          cell_type_list = c("A", "C"),
          sub_weights = c(0.6, 0.4)
        )),
        full = list(weights = unrestricted)
      )
      make_fit(
        results = fitted,
        spatialRNA = make_spatial(counts = counts, coords = coords),
        cell_type_info = list(renorm = list(NULL, cell_types))
      )
    },
    get_doublet_weights = function(fit) doublet,
    get_beta_multi = getFromNamespace("get_beta_multi", "spacexr"),
    normalize_weights = function(weights) weights
  )
  testthat::local_mocked_bindings(
    get_namespace_fun = function(pkg, fun) providers[[fun]],
    rctd_spacexr_exports = function() names(providers),
    .package = "scop"
  )
  run <- function(mode, force_mode = list()) {
    rctd_run_spacexr_old(
      counts,
      coords,
      c(spot = 5),
      counts,
      factor("A"),
      c(spot = 5),
      mode,
      1L,
      list(),
      force_mode
    )$weights
  }
  expect_identical(run("full"), unrestricted)
  expect_identical(run("doublet"), doublet)
  multi <- matrix(c(0.6, 0, 0.4), 1L, dimnames = list(spots, cell_types))
  expect_identical(run("multi"), multi)
  expect_identical(run("full", list(doublet_mode = "multi")), multi)
  expect_identical(run("multi", list(doublet_mode = NULL)), doublet)
})

test_that("RCTD native likelihood preserves clipping and spline arithmetic", {
  knots <- seq(1e-4, by = 1.3e-4, length.out = 64L)
  q <- matrix(sin(seq_len(8L * length(knots))), nrow = 8L)
  sq <- matrix(cos(seq_len(length(q))), nrow = 8L)
  y <- c(0L, 1L, 4L, 5L, 6L, 100L, 2L)
  x <- c(-Inf, 1e-4, 1.01e-4, 0.0002, 0.001, 0.005, Inf)
  cap <- max(knots) - 1e-4
  z <- pmin(pmax(1e-4, x), cap)
  l <- floor((z / 1e-6)^(1 / 2))
  m <- pmin(l - 9, 40) + pmax(ceiling(sqrt(pmax(l - 48.7499, 0) * 4)) - 2, 0)
  m0 <- cbind(pmin(y, nrow(q) - 3L) + 1L, m)
  m1 <- m0
  m1[, 2L] <- m1[, 2L] + 1L
  dx <- knots[m + 1L] - knots[m]
  d1 <- z - knots[m]
  d2 <- knots[m + 1L] - z
  f1 <- q[m1] / dx - sq[m1] * dx / 6
  f2 <- q[m0] / dx - sq[m0] * dx / 6
  expected <- -(sq[m1] /
    dx *
    d1^3 /
    6 +
    sq[m0] / dx * d2^3 / 6 +
    f1 * d1 +
    f2 * d2)
  expect_identical(rctd_log_spline_cpp(y, x, q, sq, knots, cap), expected)
  expect_null(rctd_log_spline_cpp(-1, 1, q, sq, knots, cap))
})
