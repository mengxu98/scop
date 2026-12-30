test_that("RunHarmony2 writes matrix-level component standard deviations", {
  counts <- Matrix::Matrix(
    matrix(
      c(1, 2, 3, 4, 2, 3, 4, 5),
      nrow = 2,
      dimnames = list(c("Gene1", "Gene2"), paste0("Cell", 1:4))
    ),
    sparse = TRUE
  )
  srt <- Seurat::CreateSeuratObject(counts)
  srt$batch <- c("A", "A", "B", "B")
  pca_embeddings <- matrix(
    seq_len(8),
    ncol = 2,
    dimnames = list(colnames(srt), c("PC_1", "PC_2"))
  )
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = pca_embeddings,
    assay = "RNA",
    key = "PC_"
  )
  corrected <- matrix(
    c(1, 3, 2, 5, 4, 2, 6, 8),
    nrow = 2,
    dimnames = list(c("H1", "H2"), colnames(srt))
  )

  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      expect_identical(package, "harmony")
      expect_identical(name, "RunHarmony")
      function(...) {
        list(
          Z_corr = corrected,
          R = matrix(1, nrow = 1, ncol = ncol(srt))
        )
      }
    },
    .package = "scop"
  )

  out <- RunHarmony2(
    srt,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:2,
    project.dim = FALSE,
    verbose = FALSE
  )
  expected_embed <- t(corrected)

  expect_equal(
    unname(out[["Harmony"]]@stdev),
    unname(apply(expected_embed, 2, stats::sd)),
    tolerance = 1e-12
  )
})

test_that("integration propagates the run seed and records explicit Harmony overrides", {
  x <- matrix(
    seq_len(48L),
    6L,
    dimnames = list(paste0("g", 1:6), paste0("c", 1:8))
  )
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  obj$batch <- rep(letters[1:2], each = 4)
  used <- list()
  testthat::local_mocked_bindings(
    prepare_integration_data = function(...) {
      list(srt_merge = obj, HVF = rownames(obj), assay = "RNA")
    },
    should_scale_integration_data = function(...) FALSE,
    RunDimsReduction = function(srt, ...) srt,
    RunHarmony2 = function(object, seed.use, ...) {
      used$harmony <<- seed.use
      object
    },
    FindNeighbors = function(object, ...) object,
    FindClusters = function(object, random.seed, ...) {
      used$cluster <<- random.seed
      object$seurat_clusters <- SeuratObject::Idents(object)
      object
    },
    srt_reorder = function(object, ...) object,
    run_nonlinear_reduction = function(srt, ...) srt,
    .package = "scop"
  )
  for (override in list(list(), list(seed.use = 17L))) {
    used <- list()
    Harmony_integrate(
      srt_merge = obj,
      batch = "batch",
      append = FALSE,
      seed = 23L,
      linear_reduction_dims_use = 1:3,
      harmony_dims_use = 1:3,
      RunHarmony_params = override,
      verbose = FALSE
    )
    args <- list(seed = 23L, RunHarmony_params = override)
    fit <- benchmark_fit_info(
      list(status = "success"),
      "RunIntegration",
      args,
      "Harmony"
    )
    expect_identical(used$cluster, 23L)
    expect_identical(used$harmony, if (length(override)) 17L else 23L)
    expect_identical(fit$backend_seed, used$harmony)
  }
})
