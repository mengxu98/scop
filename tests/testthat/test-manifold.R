test_that("manifold preprocessing preserves PCA boundaries and method-specific behavior", {
  trimap <- get("manifold_prepare_data", asNamespace("scop"))
  pacmap <- get("pacmap_prepare_data", asNamespace("scop"))
  data <- matrix(
    sin(seq_len(25L * 101L)^2),
    nrow = 25L,
    dimnames = list(paste0("cell", 25:1), paste0("feature", 1:101))
  )
  narrow <- data[, seq_len(100L)]
  normalize <- function(input) {
    scaled <- (input - min(input)) / diff(range(input))
    sweep(scaled, 2L, colMeans(scaled), "-")
  }
  pca <- stats::prcomp(data, center = TRUE, scale. = FALSE, rank. = 24L)$x

  expect_identical(trimap(narrow), narrow)
  expect_identical(pacmap(narrow), normalize(narrow))
  expect_identical(trimap(data, apply_pca = FALSE), data)
  expect_identical(pacmap(data, apply_pca = FALSE), normalize(data))
  expect_identical(trimap(data), pca)
  expect_identical(pacmap(data), pca)

  data[1L, 1L] <- Inf
  expect_error(trimap(data), "Manifold algorithm requires finite input values")
  expect_error(pacmap(data), "PaCMAP requires finite input values")
})

test_that("native manifold KNN uses the cell index to break rounded distance ties", {
  data <- rbind(
    c(0, 0),
    c(1, sqrt(.Machine$double.eps)),
    c(1, 0),
    c(0, 1),
    cbind(2:13, 2:13)
  )
  out <- manifold_exact_knn_cpp(data, 2L)
  expect_identical(out$idx[1L, ], c(1L, 2L))
  expect_identical(out$distance[1L, ], c(0, 1))
})

test_that("native PaCMAP covers initialization and distance branches", {
  set.seed(20260730)
  data <- rbind(
    matrix(rnorm(30 * 6, mean = -2), ncol = 6),
    matrix(rnorm(30 * 6, mean = 2), ncol = 6)
  )
  rownames(data) <- paste0("Cell", seq_len(nrow(data)))

  for (metric in c("euclidean", "manhattan", "cosine", "angular", "hamming")) {
    for (init in c("pca", "random")) {
      fit <- function() {
        RunPaCMAP(
          data,
          assay = "RNA",
          backend = "cpp",
          distance_method = metric,
          init = init,
          n.neighbors = 6,
          num_iters = 20,
          seed.use = 17,
          verbose = FALSE
        )
      }
      first <- fit()
      second <- fit()
      expect_s4_class(first, "DimReduc")
      expect_equal(Seurat::Embeddings(first), Seurat::Embeddings(second))
      expect_true(all(is.finite(Seurat::Embeddings(first))))
    }
  }
})

test_that("native PaCMAP honors distinct phase schedules with the same total", {
  set.seed(11L)
  data <- matrix(rnorm(120), ncol = 3L)
  rownames(data) <- paste0("Cell", seq_len(nrow(data)))
  fit <- function(iterations) {
    Seurat::Embeddings(RunPaCMAP(
      data,
      assay = "RNA",
      backend = "cpp",
      init = "pca",
      n.neighbors = 6L,
      num_iters = iterations,
      verbose = FALSE
    ))
  }
  expect_identical(fit(12L), fit(c(100L, 100L, 12L)))
  expect_false(identical(fit(c(6L, 12L, 8L)), fit(c(12L, 6L, 8L))))
  expect_true(all(is.finite(fit(c(0L, 0L, 8L)))))
  expect_error(fit(c(10L, 20L)), "num_iters")
})

test_that("native TriMap covers all optimizers and distance branches", {
  set.seed(20260731)
  data <- matrix(rnorm(50 * 8), nrow = 50)
  rownames(data) <- paste0("Cell", seq_len(nrow(data)))

  for (metric in c("euclidean", "manhattan", "cosine", "angular", "hamming")) {
    for (optimizer in c("dbd", "sd", "momentum")) {
      result <- RunTriMap(
        data,
        backend = "cpp",
        assay = "RNA",
        distance_method = metric,
        opt_method = optimizer,
        n_inliers = 5,
        n_outliers = 2,
        n_random = 1,
        n_iters = 20,
        seed.use = 19,
        verbose = FALSE
      )
      expect_s4_class(result, "DimReduc")
      expect_equal(dim(Seurat::Embeddings(result)), c(50L, 2L))
      expect_true(all(is.finite(Seurat::Embeddings(result))))
    }
  }
})

test_that("TriMap random triplets follow scaled affinities", {
  data <- matrix(c(0, .1, .5, 1, 1.1, 1.5, 4, 6, 8), ncol = 1L)
  initial <- scale(cbind(data, sin(data)), scale = FALSE)
  knn <- manifold_exact_knn_cpp(data, 6L)$idx
  n_random <- 10000L
  lr <- 1 / n_random
  actual <- trimap_optimize_cpp(
    data,
    initial,
    knn,
    0L,
    n_random,
    lr,
    1L,
    2L,
    11L
  )
  observed <- (initial - actual) / (n_random * lr)
  expected <- matrix(
    c(
      -.00207944,
      .00045133,
      .01295513,
      .00813987,
      .00638571,
      .00268386,
      -.02540383,
      -.00920234,
      .00606972,
      -.00659699,
      -.00499837,
      -.00054224,
      .00212982,
      .00322321,
      .00519797,
      -.00483920,
      -.00226244,
      .00868823
    ),
    nrow = 9L
  )
  expect_lt(sum(abs(observed - expected)) / sum(abs(expected)), .08)
})

test_that("TriMap exhausts eligible outliers without resampling them", {
  data <- matrix(c(0, .2, 1.1, 3, 6), ncol = 1L)
  initial <- scale(cbind(data, sin(data)), scale = FALSE)
  knn <- manifold_exact_knn_cpp(data, nrow(data))$idx
  fit <- function(seed) {
    trimap_optimize_cpp(
      data,
      initial,
      knn,
      20L,
      0L,
      .1,
      1L,
      2L,
      seed,
      max_inliers = 3L
    )
  }
  expect_equal(fit(11L), fit(19L), tolerance = 1e-12)
})

test_that("native BBKNN graph contains neighbors from every batch", {
  set.seed(20260801)
  embedding <- rbind(
    matrix(rnorm(20 * 5, mean = -1), ncol = 5),
    matrix(rnorm(20 * 5, mean = 1), ncol = 5)
  )
  rownames(embedding) <- paste0("Cell", seq_len(nrow(embedding)))
  batches <- rep(c("A", "B"), each = 20)
  native <- getFromNamespace("bbknn_graph_matrix", "scop")(
    embedding,
    batches,
    params = list(
      neighbors_within_batch = 3,
      computation = "exact",
      metric = "euclidean",
      cores = 1
    )
  )
  distance <- native[[1]]

  for (cell in seq_len(nrow(distance))) {
    neighbors <- which(distance[cell, ] > 0)
    expect_true(all(c("A", "B") %in% unique(batches[neighbors])))
  }
  expect_true(Matrix::isSymmetric(native[[2]]))
  expect_identical(native[[3]]$backend, "cpp_exact")
})

test_that("BBKNN Annoy path uses Seurat and reports parameters", {
  set.seed(20260802)
  embedding <- matrix(rnorm(80 * 8), nrow = 80)
  rownames(embedding) <- paste0("Cell", seq_len(nrow(embedding)))
  batches <- rep(c("A", "B", "C", "D"), each = 20)
  params <- list(
    neighbors_within_batch = 3,
    computation = "annoy",
    annoy_n_trees = 10,
    metric = "euclidean",
    trim = 0,
    cores = 2
  )
  first <- getFromNamespace("bbknn_graph_matrix", "scop")(
    embedding,
    batches,
    params
  )
  second <- getFromNamespace("bbknn_graph_matrix", "scop")(
    embedding,
    batches,
    params
  )

  expect_equal(first[[1]], second[[1]], tolerance = 0)
  expect_equal(first[[2]], second[[2]], tolerance = 0)
  expect_identical(first[[3]]$backend, "seurat_annoy")
  expect_identical(first[[3]]$computation, "annoy")
  expect_identical(first[[3]]$annoy_n_trees, 10L)
})

test_that("the low-dimensional native tree preserves Euclidean neighbor ties", {
  grid <- as.matrix(expand.grid(x = 0:36, y = 0:30))
  x <- rbind(grid, matrix(0, 20L, 2L))
  x <- x[order((seq_len(nrow(x)) * 173L) %% nrow(x)), , drop = FALSE]
  withr::local_seed(44L)
  state <- .Random.seed
  x10 <- cbind(
    x,
    outer(seq_len(nrow(x)), seq_len(8L), function(i, j) (i * j) %% 17L)
  )
  for (data in list(x, x10)) {
    result <- manifold_exact_knn_cpp(data, 16L)
    for (i in c(1L, 50L, 101L, 400L, 921L, nrow(data))) {
      distance <- sqrt(rowSums(sweep(data, 2L, data[i, ], "-")^2))
      ord <- order(distance, seq_len(nrow(data)))[seq_len(16L)]
      expect_identical(result$idx[i, ], ord)
      expect_identical(result$distance[i, ], distance[ord])
    }
  }
  expect_identical(.Random.seed, state)
})

test_that("native tree and full search rank extreme distances identically", {
  for (scale in c(1e-163, 1e150, 1e255)) {
    data <- scale *
      cbind(
        rep(c(1, 1 + 2e-16, 3, 0), 275L),
        rep(c(0, 1, 2, 0), 275L)
      )
    tree <- manifold_exact_knn_cpp(data, 12L)
    full <- manifold_exact_knn_cpp(data, 275L)
    expect_identical(tree$idx, full$idx[, 1:12, drop = FALSE])
    expect_identical(tree$distance, full$distance[, 1:12, drop = FALSE])
  }
})

test_that("TriMap preserves embedded coordinates when an inert dimension is added", {
  x <- cbind(c(0, .2, .5, 1, 2, 3), c(.5, 0, 1, .3, 2, 1))
  start <- cbind(c(0, 1, 2, 4, 3, 1) / 8, c(0, 1, 2, 4, 1, 2) / 16)
  knn <- manifold_exact_knn_cpp(x, 5L)$idx
  seed <- 23L
  for (optimizer in 1:3) {
    fit <- function(init) {
      trimap_optimize_cpp(x, init, knn, 2L, 1L, .1, 12L, optimizer, seed)
    }
    two <- fit(start)
    three <- fit(cbind(start, 0))
    expect_true(identical(two, fit(start), num.eq = FALSE))
    expect_true(identical(three, fit(cbind(start, 0)), num.eq = FALSE))
    expect_identical(writeBin(three[, 3L], raw()), raw(8L * nrow(three)))

    trimmed <- three[, 1:2, drop = FALSE]
    expect_identical(dim(two), dim(trimmed))
    coordinate_scale <- pmax(1, abs(two), abs(trimmed))
    expect_lte(
      max(abs(two - trimmed) / coordinate_scale),
      4 * .Machine$double.eps
    )
  }
})
