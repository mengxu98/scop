test_that("RunUMAP2 appends spread without shifting existing formals", {
  seurat_args <- names(formals(RunUMAP2.Seurat))
  default_args <- names(formals(RunUMAP2.default))

  expect_identical(
    seurat_args[match("min.dist", seurat_args) + 1L],
    "set.op.mix.ratio"
  )
  expect_identical(
    default_args[match("min.dist", default_args) + 1L],
    "set.op.mix.ratio"
  )
  expect_gt(match("spread", seurat_args), match("seed.use", seurat_args))
  expect_gt(match("spread", default_args), match("seed.use", default_args))
  expect_true("cores" %in% seurat_args)
  expect_true("cores" %in% default_args)
  expect_false("n_threads" %in% seurat_args)
  expect_false("n_threads" %in% default_args)
  expect_true("spread" %in% seurat_args)
  expect_true("spread" %in% default_args)
})

test_that("reusing neighbors preserves layouts, fitted models, and RNG", {
  skip_if(utils::packageVersion("uwot") != "0.2.5")
  x <- cbind(sin(seq_len(40)), cos(seq_len(40)), seq_len(40) / 30)
  rownames(x) <- paste0("cell", seq_len(nrow(x)))
  run <- function(n, seed = 11L) {
    RunUMAP2.default(
      x,
      assay = "RNA",
      n.neighbors = 8L,
      n.components = n,
      n.epochs = 20L,
      return.model = TRUE,
      verbose = FALSE,
      seed.use = seed
    )
  }
  withr::local_options(list(scop.integration_umap_cache = NULL))
  before <- lapply(c(2L, 3L), run)
  rng <- .Random.seed
  cache <- new.env(parent = emptyenv())
  options(scop.integration_umap_cache = cache)
  after <- lapply(c(2L, 3L), run)
  expect_false(is.null(cache$nn))
  expect_identical(after, before)
  expect_identical(.Random.seed, rng)
  fresh_seed <- run(3L, seed = 29L)
  expect_identical(cache$key[[3L]], 29L)
  options(scop.integration_umap_cache = NULL)
  expect_identical(fresh_seed, run(3L, seed = 29L))
})
