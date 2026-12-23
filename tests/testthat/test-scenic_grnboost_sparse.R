test_that("C++ GRNBoost2 sparse path matches dense path", {
  expr_dense <- matrix(
    c(
      0,
      1,
      0,
      2,
      0,
      3,
      2,
      0,
      1,
      0,
      3,
      0,
      0,
      0,
      2,
      2,
      1,
      1,
      3,
      2,
      0,
      0,
      1,
      0,
      1,
      0,
      3,
      1,
      0,
      2,
      0,
      3,
      1,
      0,
      2,
      1
    ),
    nrow = 6,
    byrow = TRUE
  )
  colnames(expr_dense) <- paste0("Gene", seq_len(ncol(expr_dense)))
  rownames(expr_dense) <- paste0("Cell", seq_len(nrow(expr_dense)))
  expr_sparse <- Matrix::Matrix(expr_dense, sparse = TRUE)
  regulators <- colnames(expr_dense)[1:3]
  targets <- colnames(expr_dense)[4:6]

  dense <- RunGRNBoost2(
    expr_dense,
    genes_in = "columns",
    regulators = regulators,
    targets = targets,
    backend = "cpp",
    n_rounds = 12,
    max_depth = 2,
    max_features = 0.8,
    subsample = 0.8,
    early_stop_window_length = 4,
    seed = 7,
    verbose = FALSE
  )
  auto_dense <- RunGRNBoost2(
    expr_sparse,
    genes_in = "columns",
    regulators = regulators,
    targets = targets,
    backend = "cpp",
    n_rounds = 12,
    max_depth = 2,
    max_features = 0.8,
    subsample = 0.8,
    early_stop_window_length = 4,
    seed = 7,
    verbose = FALSE
  )
  old_options <- options(scop.grnboost_dense_max_entries = 0)
  on.exit(options(old_options), add = TRUE)
  sparse <- RunGRNBoost2(
    expr_sparse,
    genes_in = "columns",
    regulators = regulators,
    targets = targets,
    backend = "cpp",
    n_rounds = 12,
    max_depth = 2,
    max_features = 0.8,
    subsample = 0.8,
    early_stop_window_length = 4,
    seed = 7,
    verbose = FALSE
  )

  dense <- dense[order(dense$TF, dense$target), , drop = FALSE]
  auto_dense <- auto_dense[
    order(auto_dense$TF, auto_dense$target),
    ,
    drop = FALSE
  ]
  sparse <- sparse[order(sparse$TF, sparse$target), , drop = FALSE]
  rownames(dense) <- NULL
  rownames(auto_dense) <- NULL
  rownames(sparse) <- NULL

  expect_identical(auto_dense, dense)
  expect_identical(sparse, dense)
})

test_that("C++ GRNBoost2 preserves sparse zero ordering on larger matrices", {
  old_options <- options(scop.grnboost_dense_max_entries = 0)
  on.exit(options(old_options), add = TRUE)
  set.seed(42)
  expr_dense <- matrix(stats::rpois(300L * 150L, lambda = 0.3), nrow = 300L)
  expr_dense[expr_dense < 1L] <- 0
  rownames(expr_dense) <- paste0("Cell", seq_len(nrow(expr_dense)))
  colnames(expr_dense) <- paste0("Gene", seq_len(ncol(expr_dense)))
  regulators <- colnames(expr_dense)[1:50]
  targets <- colnames(expr_dense)[51:150]

  dense <- RunGRNBoost2(
    expr_dense,
    genes_in = "columns",
    regulators = regulators,
    targets = targets,
    backend = "cpp",
    n_rounds = 30L,
    max_depth = 3L,
    max_features = 0.1,
    subsample = 0.9,
    early_stop_window_length = 25L,
    seed = 1234L,
    verbose = FALSE
  )
  sparse <- RunGRNBoost2(
    Matrix::Matrix(expr_dense, sparse = TRUE),
    genes_in = "columns",
    regulators = regulators,
    targets = targets,
    backend = "cpp",
    n_rounds = 30L,
    max_depth = 3L,
    max_features = 0.1,
    subsample = 0.9,
    early_stop_window_length = 25L,
    seed = 1234L,
    verbose = FALSE
  )
  dense <- dense[order(dense$TF, dense$target), , drop = FALSE]
  sparse <- sparse[order(sparse$TF, sparse$target), , drop = FALSE]
  rownames(dense) <- NULL
  rownames(sparse) <- NULL

  expect_identical(sparse, dense)
})

test_that("finite Pearson moments agree with the pairwise stats reference", {
  vals <- rep(c(1, 0, 2, 1, -3, 4, 0.1, 0.2, 0.2, 0.7), length.out = 35)
  x <- cbind(matrix(vals, 7), const = 2)
  y <- x[, c(5, 2, 1, 6), drop = FALSE]
  for (x_named in c(FALSE, TRUE)) {
    for (y_named in c(FALSE, TRUE)) {
      colnames(x) <- if (x_named) c("A", "B", "A", "D", "E", "constant")
      colnames(y) <- if (y_named) c("a", "b", "a", "fixed")
      actual <- grn_finite_pearson_cpp(x, y, capabilities("long.double"))
      expected <- list(
        correlation = suppressWarnings(stats::cor(
          x,
          y,
          use = "pairwise.complete.obs"
        )),
        covariance = stats::cov(x, y, use = "pairwise.complete.obs")
      )
      expect_identical(actual, expected)
    }
  }
  for (missing in c(NA_real_, NaN, Inf, -Inf)) {
    x[2, 3] <- missing
    expect_null(grn_finite_pearson_cpp(x, y, capabilities("long.double")))
  }
  expect_null(grn_finite_pearson_cpp(
    x[1L, , drop = FALSE],
    y[1L, , drop = FALSE],
    capabilities("long.double")
  ))
})

test_that("correlation filling matches regulator-target pairs without joining labels", {
  regulators <- c("a", "a\rb")
  targets <- c("b\rc", "c")
  expr <- cbind(
    c(1, 2, 3, 4, 5),
    c(5, 8, 4, 2, 6),
    c(1, 3, 4, 6, 8),
    c(4, 5, 3, 1, 5)
  )
  colnames(expr) <- c(regulators, targets)
  adjacency <- data.frame(
    TF = regulators[c(1, 2, 1)],
    target = targets[c(1, 2, 1)],
    importance = c(0.1, 1, 0.2)
  )
  edges <- fill_grnboost_edges(
    adjacency,
    expr,
    regulators,
    targets,
    correlation_weight = 0,
    covariance_weight = 0,
    boost_weight = 1
  )
  expect_identical(
    edges[, c("TF", "target")],
    data.frame(
      TF = regulators[2:1],
      target = targets[2:1],
      row.names = c(2L, 1L)
    )
  )
  expect_identical(edges$importance, c(1, 0.2))
})

test_that("native GRN chooses the original split for complementary regulators", {
  tf <- c(1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 1)
  target <- c(
    100.3,
    30.1,
    0.1,
    5.3,
    30.1,
    0.7,
    0.7,
    100.3,
    1.1,
    700.9,
    100.3,
    0.7,
    0.1
  )
  x <- cbind(tf, 1 - tf, target)
  expected <- data.frame(regulator = 2L, target = 3L, importance = 1)
  args <- list(
    regulator_idx = 1:2,
    target_idx = 3L,
    n_rounds = 1L,
    max_depth = 1L,
    max_features = 1,
    random_seed = 1234L
  )
  expect_identical(do.call(grnboost_tree, c(list(x), args)), expected)
  expect_identical(
    do.call(
      grnboost_tree_sparse,
      c(list(Matrix::Matrix(x, sparse = TRUE)), args)
    ),
    expected
  )
})

test_that("native GRN preserves the reference split across reduction blocks", {
  i <- seq_len(8193L)
  regulator <- as.double(i %% 10L == 9L)
  target <- ((15L * i) %% 45L) *
    (0.01 + 0.03) +
    regulator * (0.19 + 8 / 3) +
    ((21L * i) %% 17L) * 0.13
  x <- cbind(regulator, 1 - regulator, target)
  args <- list(
    regulator_idx = 1:2,
    target_idx = 3L,
    n_rounds = 1L,
    max_depth = 1L,
    max_features = 1,
    subsample = 0.9,
    random_seed = 1234L
  )
  expected <- data.frame(regulator = 1L, target = 3L, importance = 1)
  expect_identical(do.call(grnboost_tree, c(list(x), args)), expected)
  expect_identical(
    do.call(
      grnboost_tree_sparse,
      c(list(Matrix::Matrix(x, sparse = TRUE)), args)
    ),
    expected
  )
})

test_that("native GRN matches original weights for tied expression", {
  set.seed(15L)
  levels <- c(0, 0, 0, 0, 0, 0.1, 0.3, 0.7, 1.1, 2.7, 5.3, 30.1, 100.3, 700.9)
  x <- matrix(sample(levels, 32L * 8L, replace = TRUE), nrow = 32L)
  edges <- grnboost_tree(x, 1:7, 8L, n_rounds = 20L, max_features = 0.45)
  expect_identical(edges$regulator, c(7L, 6L, 5L, 2L, 4L, 1L, 3L))
  expect_equal(
    edges$importance,
    c(
      6.586708016294429,
      4.310288692073469,
      3.617195819082237,
      2.1378140899911466,
      1.408254071289381,
      1.061118064332994,
      0.878621246936344
    ),
    tolerance = 1e-12
  )
})

test_that("serial root order reuse preserves independent native target fits", {
  withr::local_seed(273L)
  x <- matrix(
    sample(c(0, 0, 0, -2, 1, 4, 5, NA_real_), 520L * 24L, replace = TRUE),
    nrow = 520L
  )
  x[, 13L] <- 0
  regulators <- c(2:10, 4L)
  targets <- c(2L, 13L, 15:24, 16L)
  args <- list(
    regulator_idx = regulators,
    n_rounds = 6L,
    max_depth = 3L,
    max_features = 0.4,
    subsample = 0.9,
    early_stop_window_length = 3L,
    random_seed = 11L
  )
  initial <- .Random.seed
  for (sparse in c(FALSE, TRUE)) {
    fit <- if (sparse) grnboost_tree_sparse else grnboost_tree
    mat <- if (sparse) Matrix::Matrix(x, sparse = TRUE) else x
    run <- function(targets) {
      do.call(fit, c(list(expr = mat, target_idx = targets), args))
    }
    all <- run(targets)
    each <- do.call(rbind, lapply(targets, run))
    each <- each[
      order(each$target, -each$importance, each$regulator),
      ,
      drop = FALSE
    ]
    rownames(each) <- NULL
    expect_identical(all, each)
  }
  expect_identical(.Random.seed, initial)
})
