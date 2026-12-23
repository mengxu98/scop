test_that("RunPCA accepts cores and keeps the embedding stable", {
  skip_if_not_installed("Seurat")
  set.seed(17)
  X <- matrix(stats::rnorm(300L * 400L), nrow = 300L, ncol = 400L)
  object <- Seurat::CreateSeuratObject(
    Matrix::Matrix(abs(X), sparse = TRUE),
    assay = "RNA"
  )
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  object <- Seurat::FindVariableFeatures(
    object,
    nfeatures = 40L,
    verbose = FALSE
  )
  object <- Seurat::ScaleData(object, verbose = FALSE)

  single <- RunPCA(
    object,
    npcs = 8L,
    cores = 1L,
    backend = "cpp",
    verbose = FALSE
  )
  multi <- RunPCA(
    object,
    npcs = 8L,
    cores = 2L,
    backend = "cpp",
    verbose = FALSE
  )

  scaled <- as.matrix(SeuratObject::LayerData(
    object[["RNA"]],
    layer = "scale.data"
  ))
  expect_gte(ncol(scaled), 8L * nrow(scaled))
  native_one <- pca_backend_run(scaled, 8L, TRUE, n_threads = 1L)
  native_many <- pca_backend_run(scaled, 8L, TRUE, n_threads = 2L)
  expect_type(native_one, "list")
  expect_close_to_reference(
    as.numeric(native_many$embeddings),
    as.numeric(native_one$embeddings),
    atol = 1e-8,
    rtol = 1e-6
  )
  expect_close_to_reference(
    as.numeric(native_one$sdev),
    sqrt(pmax(as.numeric(native_one$eigvals), 0)) / sqrt(ncol(scaled) - 1),
    atol = 1e-10,
    rtol = 1e-10
  )

  expect_s4_class(single[["pca"]], "DimReduc")
  expect_close_to_reference(
    as.numeric(SeuratObject::Embeddings(multi[["pca"]])),
    as.numeric(SeuratObject::Embeddings(single[["pca"]])),
    atol = 1e-8,
    rtol = 1e-6
  )
})

test_that("PCA preserves thread state across successive core counts", {
  skip_if_not_installed("RhpcBLASctl")
  package_path <- getNamespaceInfo(asNamespace("scop"), "path")
  source_tree <- file.exists(file.path(package_path, ".Rbuildignore"))
  result <- callr::r(
    function(package_path, source_tree, libpath) {
      .libPaths(unique(c(if (!source_tree) dirname(package_path), libpath)))
      if (source_tree) {
        pkgload::load_all(package_path, quiet = TRUE)
      }
      run_pca <- get("pca_backend_run", asNamespace("scop"))
      set.seed(17)
      x <- matrix(stats::rnorm(40L * 400L), nrow = 40L)
      reference <- svd(t(x), nu = 0L, nv = 8L)
      before <- c(
        blas = RhpcBLASctl::blas_get_num_procs(),
        omp = RhpcBLASctl::omp_get_max_threads()
      )
      fits <- lapply(c(1L, 2L, 1L, 2L), function(cores) {
        fit <- run_pca(x, npcs = 8L, weight_by_var = TRUE, n_threads = cores)
        after <- c(
          blas = RhpcBLASctl::blas_get_num_procs(),
          omp = RhpcBLASctl::omp_get_max_threads()
        )
        list(fit = fit, state = after)
      })
      list(fits = fits, reference = reference, before = before)
    },
    args = list(package_path, source_tree, .libPaths()),
    env = c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1"),
    timeout = 120
  )

  for (item in result$fits) {
    expect_identical(item$state, result$before)
    expected_sdev <- result$reference$d[seq_len(8L)] / sqrt(399)
    expected_projector <- tcrossprod(result$reference$v)
    expected_embeddings <- result$fits[[1L]]$fit$embeddings
    expect_true(all(
      abs(drop(item$fit$sdev) - expected_sdev) <=
        1e-12 + 1e-10 * abs(expected_sdev)
    ))
    expect_true(all(
      abs(tcrossprod(item$fit$loadings) - expected_projector) <=
        1e-12 + 1e-10 * abs(expected_projector)
    ))
    expect_true(all(
      abs(item$fit$embeddings - expected_embeddings) <=
        1e-12 + 1e-10 * abs(expected_embeddings)
    ))
  }
})
