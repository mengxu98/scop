test_that("external_wrappers retains the scMalignantFinder Python profile", {
  modules <- getFromNamespace("normalize_env_modules", "scop")("external_wrappers")

  expect_setequal(
    modules,
    c("scmalignantfinder", "scanpy")
  )
})

test_that("scMalignantFinder module declares Python runtime requirements", {
  req <- scop::env_requirements(modules = "scmalignantfinder")

  expect_identical(
    unname(req$packages[["scMalignantFinder"]]),
    "git+https://github.com/Jonyyqn/scMalignantFinder.git"
  )
  expect_identical(unname(req$install_methods[["scMalignantFinder"]]), "pip")
  expect_identical(unname(req$packages[["numpy"]]), "numpy==1.26.4")
  expect_identical(unname(req$packages[["pyarrow"]]), "pyarrow==14.0.2")
  expect_false("xgboost" %in% names(req$packages))
  expect_false("scanpy" %in% names(req$packages))
})

test_that("PrepareEnv supports explicit R and Python components", {
  expect_identical(formals(scop::PrepareEnv)$components, "python")
  expect_setequal(getFromNamespace("norm_env_components", "scop")("all"), c("python", "r"))

  testthat::local_mocked_bindings(
    .package = "scop",
    resolve_conda = function(...) stop("Unexpected Python setup"),
    check_r = function(packages, cores, ...) {
      expect_identical(cores, 2L)
      packages
    }
  )
  expect_error(scop::PrepareEnv(modules = "choir"), "unsupported values")
  expect_error(scop::PrepareEnv(modules = "secact"), "unsupported values")
  expect_error(scop::PrepareEnv(modules = "scpagwas"), "unsupported values")
  packages <- scop::PrepareEnv(components = "r", cores = 2L, verbose = FALSE)
  expect_true(all(c(
    "reticulate", "UCell", "corceslab/CHOIR", "sulab-wmu/scPagwas",
    "jinworks/SpatialCellChat", "data2intelligence/SecAct"
  ) %in% packages))
})
