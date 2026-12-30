test_that("RunSpatialDomain validates method names and method-specific cluster arguments", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        1:12,
        nrow = 3,
        dimnames = list(paste0("g", 1:3), paste0("s", 1:4))
      ),
      sparse = TRUE
    )
  )
  expect_error(RunSpatialDomain(list(), method = "BANKSY"), "Seurat")
  expect_error(
    RunSpatialDomain(srt, method = "Unknown"),
    "Unknown spatial domain method"
  )
  expect_error(RunSpatialDomain(srt, method = "BayesSpace"), "n_clusters")
  expect_error(
    RunSpatialDomain(srt, method = "BayesSpace", n_clusters = 3, q = 3),
    "not both"
  )
  expect_error(
    RunSpatialDomain(srt, method = "BANKSY", n_clusters = 3),
    "resolution"
  )
  expect_error(
    RunSpatialDomain(srt, method = "SmoothClust"),
    "n_clusters"
  )
  expect_identical(spatial_domain_resolve_method("bayesspace"), "BayesSpace")
  expect_identical(spatial_domain_resolve_method("RunBANKSY"), "BANKSY")
  expect_identical(spatial_domain_resolve_method("smoothclust"), "SmoothClust")
})

test_that("RunSpatialDeconvolution validates method names and reference requirements", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        1:12,
        nrow = 3,
        dimnames = list(paste0("g", 1:3), paste0("s", 1:4))
      ),
      sparse = TRUE
    )
  )
  expect_error(RunSpatialDeconvolution(list(), method = "RCTD"), "Seurat")
  expect_error(
    RunSpatialDeconvolution(srt, method = "Unknown"),
    "Unknown spatial deconvolution method"
  )
  expect_error(RunSpatialDeconvolution(srt, method = "RCTD"), "reference")
  expect_error(RunSpatialDeconvolution(srt, method = "CARD"), "reference")
  expect_error(RunSpatialDeconvolution(srt, method = "SPOTlight"), "reference")
  expect_error(
    RunSpatialDeconvolution(srt, method = "Cell2location"),
    "reference_signatures"
  )
  expect_error(
    RunSpatialDeconvolution(srt, method = "STdeconvolve", reference = srt),
    "reference-free"
  )
  expect_identical(spatial_deconvolution_resolve_method("rctd"), "RCTD")
  expect_identical(spatial_deconvolution_resolve_method("RunCARD"), "CARD")
  expect_identical(
    spatial_deconvolution_resolve_method("spotlight"),
    "SPOTlight"
  )
  expect_identical(
    spatial_deconvolution_resolve_method("cell2location"),
    "Cell2location"
  )
  expect_identical(
    spatial_deconvolution_resolve_method("stdeconvolve"),
    "STdeconvolve"
  )
})

test_that("RunSpatialDomain and RunSpatialDeconvolution delegate arguments accurately", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        1:12,
        nrow = 3,
        dimnames = list(paste0("g", 1:3), paste0("s", 1:4))
      ),
      sparse = TRUE
    )
  )
  captured <- list()
  testthat::local_mocked_bindings(
    RunBayesSpace = function(
      object,
      q,
      cluster_colname = "BayesSpace_cluster",
      ...
    ) {
      captured$bayes <<- list(q = q, cluster_colname = cluster_colname)
      object
    },
    RunBANKSY = function(object, resolution = 0.6, ...) {
      captured$banksy <<- list(resolution = resolution)
      object
    },
    RunSmoothClust = function(object, n_clusters, ...) {
      captured$smooth <<- list(n_clusters = n_clusters)
      object
    },
    RunRCTD = function(
      object,
      reference,
      reference_label = "celltype",
      tool_name = "RCTD",
      ...
    ) {
      captured$rctd <<- list(
        has_ref = inherits(reference, "Seurat"),
        reference_label = reference_label,
        tool_name = tool_name
      )
      object
    },
    RunSTdeconvolve = function(
      object,
      k = NULL,
      tool_name = "STdeconvolve",
      ...
    ) {
      captured$stdeconv <<- list(k = k, tool_name = tool_name)
      object
    }
  )
  RunSpatialDomain(
    srt,
    method = "bayesspace",
    n_clusters = 4L,
    cluster_colname = "dom"
  )
  expect_identical(captured$bayes$q, 4L)
  expect_identical(captured$bayes$cluster_colname, "dom")

  RunSpatialDomain(srt, method = "BANKSY", resolution = 0.8)
  expect_identical(captured$banksy$resolution, 0.8)

  RunSpatialDomain(srt, method = "smoothclust", n_clusters = 5L)
  expect_identical(captured$smooth$n_clusters, 5L)

  RunSpatialDeconvolution(
    srt,
    method = "rctd",
    reference = srt,
    reference_label = "ct",
    tool_name = "RCTD_custom"
  )
  expect_true(captured$rctd$has_ref)
  expect_identical(captured$rctd$reference_label, "ct")
  expect_identical(captured$rctd$tool_name, "RCTD_custom")

  RunSpatialDeconvolution(
    srt,
    method = "stdeconvolve",
    k = 6L,
    tool_name = "ST_custom"
  )
  expect_identical(captured$stdeconv$k, 6L)
  expect_identical(captured$stdeconv$tool_name, "ST_custom")
})
