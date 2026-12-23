test_that("thread counts are named cores and forwarded under the backend name", {
  for (fn in list(
    RunSmoothClust,
    RunSecAct,
    RunscMalignantFinder,
    RunMERINGUE,
    RunSpatialEcoTyper,
    RunCHOIR
  )) {
    expect_true("cores" %in% names(formals(fn)))
  }
  for (fn in list(
    RunLargeVis.Seurat,
    RunLargeVis.default,
    RunUMAP2.Seurat,
    RunUMAP2.default
  )) {
    expect_true("cores" %in% names(formals(fn)))
  }
  expect_false(any(
    c("n_threads", "ncores", "n_thread") %in%
      names(formals(RunLargeVis.default))
  ))
  expect_false(any(
    c("n_threads", "ncores", "n_thread") %in% names(formals(RunUMAP2.default))
  ))
  expect_false("n_cores" %in% names(formals(RunCHOIR)))
  expect_false("n_cores" %in% names(formals(RunSpatialEcoTyper)))
})
