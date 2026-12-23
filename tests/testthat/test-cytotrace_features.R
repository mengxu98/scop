test_that("CytoTRACE2 model loading tolerates duplicated CSV row indexes", {
  data_dir <- tempfile()
  dir.create(data_dir)
  saveRDS(list(), file.path(data_dir, "model_parameters.rds"))
  writeLines(
    c(
      ",0",
      "0,A1bg",
      "0,A1cf",
      "1,A4galt"
    ),
    file.path(data_dir, "features_model_training_17.csv")
  )

  expect_identical(
    load_cytotrace2_data(data_dir, verbose = FALSE)$features,
    c("A1bg", "A1cf", "A4galt")
  )
})

test_that("CytoTRACE2 model loading rejects duplicated feature names", {
  data_dir <- tempfile()
  dir.create(data_dir)
  saveRDS(list(), file.path(data_dir, "model_parameters.rds"))
  writeLines(
    c(
      ",0",
      "0,A1bg",
      "1,A1bg"
    ),
    file.path(data_dir, "features_model_training_17.csv")
  )

  expect_error(
    load_cytotrace2_data(data_dir, verbose = FALSE),
    "duplicated feature names"
  )
})

test_that("CytoTRACE2 reloads replaced and removed model assets at the same path", {
  data_dir <- tempfile()
  dir.create(data_dir)
  on.exit(unlink(data_dir, recursive = TRUE), add = TRUE)
  saveRDS(list(version = 1L), file.path(data_dir, "model_parameters.rds"))
  features <- file.path(data_dir, "features_model_training_17.csv")
  writeLines(c(",0", "0,A1bg"), features)
  first <- load_cytotrace2_data(data_dir, verbose = FALSE)
  expect_identical(load_cytotrace2_data(data_dir, verbose = FALSE), first)
  stamp <- file.info(features)$mtime
  writeLines(c(",0", "0,A1cf"), features)
  Sys.setFileTime(features, stamp)
  expect_identical(
    load_cytotrace2_data(data_dir, verbose = FALSE)$features,
    "A1cf"
  )
  mapping <- file.path(data_dir, "mt_human_alias.csv")
  writeLines(c("alias,gene", "old,A1cf"), mapping)
  expect_false(is.null(
    load_cytotrace2_data(data_dir, verbose = FALSE)$alias_dict
  ))
  unlink(mapping)
  expect_null(load_cytotrace2_data(data_dir, verbose = FALSE)$alias_dict)
  saveRDS(list(version = 2L), file.path(data_dir, "model_parameters.rds"))
  expect_identical(
    load_cytotrace2_data(data_dir, verbose = FALSE)$parameter_dict$version,
    2L
  )
  unlink(features)
  expect_error(
    load_cytotrace2_data(data_dir, verbose = FALSE),
    "Feature file not found"
  )
})

test_that("CytoTRACE2 model loads do not share mutable state across runs", {
  data_dir <- tempfile()
  dir.create(data_dir)
  on.exit(unlink(data_dir, recursive = TRUE), add = TRUE)
  state <- new.env(parent = emptyenv())
  state$value <- 1L
  saveRDS(list(state = state), file.path(data_dir, "model_parameters.rds"))
  writeLines(
    c(",0", "0,A1bg"),
    file.path(data_dir, "features_model_training_17.csv")
  )

  first <- load_cytotrace2_data(data_dir, verbose = FALSE)
  first$parameter_dict$state$value <- 2L
  second <- load_cytotrace2_data(data_dir, verbose = FALSE)

  expect_identical(second$parameter_dict$state$value, 1L)
  expect_false(identical(
    first$parameter_dict$state,
    second$parameter_dict$state
  ))
})

test_that("CytoTRACE2 preserves near-neighbor ordering under coordinate translation", {
  n <- 120L
  coords <- cbind(
    c(
      1 + c(9, 7, 5, 3, 1, 8, 6, 4, 2, 0) * 1e-9,
      seq(-5, -1, length.out = n - 10L)
    ),
    c(rep(1, 10), sin(seq_len(n - 10L)))
  )
  log2_data <- cbind(
    c(rep(1, 5), rep(3, 5), seq(0.1, 4, length.out = n - 10L)),
    seq(1, 2, length.out = n)
  )
  layer <- list(
    weight = Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(2L, 1L)),
    n = 1,
    maxrank_norm = 3,
    gs.backgrounds = Matrix::sparseMatrix(
      i = integer(),
      j = integer(),
      x = numeric(),
      dims = c(2L, 1L)
    ),
    scale.factors = 1,
    running_mean = c(0, 0),
    running_var = c(1, 1),
    out.weight = c(0, 0),
    out.bias = 0
  )
  low <- high <- layer
  low$out.weight <- c(0, -10)
  low$out.bias <- 20
  high$out.weight <- c(0, 10)
  high$out.bias <- -20
  model <- list(list(layer, low, layer, layer, high, layer))
  score <- function(pca) {
    cytotrace2_main(matrix(1, n, 2), log2_data, model, rep(1L, n), 1L, 14L, pca)
  }
  pred <- score(coords)
  shifted <- score(coords - 1)
  expect_equal(
    pred$CytoTRACE2_Score,
    shifted$CytoTRACE2_Score,
    tolerance = 1e-12
  )
  expect_identical(pred$CytoTRACE2_Potency, shifted$CytoTRACE2_Potency)
  nearest <- c(1L, 6L, 2L, 7L)
  distance <- sqrt(rowSums(sweep(coords, 2L, coords[1L, ], "-")^2))
  expected <- stats::weighted.mean(
    pred$preKNN_CytoTRACE2_Score[nearest],
    (1 - distance[nearest] / max(distance))^2
  )
  expect_equal(pred$CytoTRACE2_Score[1L], expected, tolerance = 1e-12)
})

test_that("CytoTRACE2 combines rank, expression, and background weights correctly", {
  expression <- cbind(c(1, 3, 5), c(2, 4, 7))
  ranking <- cbind(c(1, 4, 5), c(2, 3, 1))
  layer <- list(
    weight = Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(2L, 1L)),
    n = 2,
    maxrank_norm = 3,
    gs.backgrounds = Matrix::sparseMatrix(
      i = 2L,
      j = 1L,
      x = 2,
      dims = c(2L, 1L)
    ),
    scale.factors = 4,
    running_mean = c(0.2, 0.3),
    running_var = c(1, 2),
    out.weight = c(0.45, 0.7),
    out.bias = 0.1
  )
  zero <- layer
  zero$out.weight <- c(0, 0)
  zero$out.bias <- 0
  model <- list(c(rep(list(zero), 5L), list(layer)))
  result <- cytotrace2_main(
    ranking,
    expression,
    model,
    1:3,
    1L,
    14L,
    matrix(numeric(), 3L, 0L)
  )
  ucell <- 1 - (pmin(ranking[, 1L], 3) - 3) / 6
  ams <- (expression[, 1L] - expression[, 2L]) / 2
  logit <- 0.1 +
    0.45 * (ucell - 0.2) / sqrt(1 + 1e-5) +
    0.7 * (ams - 0.3) / sqrt(2 + 1e-5)
  expected <- 0.1 * (2 + exp(logit)) / (5 + exp(logit))
  expect_equal(
    as.numeric(result$preKNN_CytoTRACE2_Score),
    expected,
    tolerance = 1e-13
  )
})

test_that("CytoTRACE2 keeps input order across a dispersion cutoff tie", {
  n <- 5L
  common <- matrix(rep((seq_len(n) * 7) %% 19, 999L), n, 999L)
  common[, seq(2, 999, 3)] <- common[, seq(2, 999, 3), drop = FALSE] +
    (seq_len(n) * 5) %% 7
  common[, seq(3, 999, 3)] <- common[, seq(3, 999, 3), drop = FALSE] +
    rev(seq_len(n)) * 7
  one <- c(0, 0, 0, 0, 5 / 16)
  two <- rev(one)
  expression <- cbind(common, one, two)
  without_second <- cbind(common, one, 0)
  without_first <- cbind(common, 0, two)
  expect_identical(stats::var(one) / mean(one), 5 / 16)
  expect_identical(stats::var(two) / mean(two), 5 / 16)
  base <- list(
    weight = Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(1001L, 1L)),
    n = 1,
    maxrank_norm = 3,
    gs.backgrounds = Matrix::sparseMatrix(
      i = integer(),
      j = integer(),
      x = numeric(),
      dims = c(1001L, 1L)
    ),
    scale.factors = 1,
    running_mean = c(0, 0),
    running_var = c(1, 1),
    out.weight = c(0, 0),
    out.bias = 0
  )
  hi <- base
  hi$out.weight <- c(0, .25)
  model <- list(c(rep(list(base), 5L), list(hi)))
  score <- function(x) {
    cytotrace2_main(
      matrix(1, n, 1001L),
      x,
      model,
      rep(1L, n),
      1L,
      14L,
      matrix(numeric(), n, 0L)
    )$preKNN_CytoTRACE2_Score
  }
  expected <- score(without_second)
  expect_identical(score(expression), expected)
  expect_false(identical(score(without_first), expected))
})

test_that("sparse CytoTRACE2 preprocessing matches dense ranks and thresholds", {
  values <- matrix(0, 503L, 6L)
  values[1:503, 1] <- rep(c(1, 2, 3), length.out = 503L)
  values[1:499, 2] <- 2
  values[2:501, 3] <- 1
  values[503, 5] <- 4000
  values[, 6] <- 1
  rows <- which(values != 0, arr.ind = TRUE)
  sparse <- Matrix::sparseMatrix(
    i = c(rows[, 1L], 503L),
    j = c(rows[, 2L], 4L),
    x = c(values[rows], 0),
    dims = dim(values)
  )
  withr::local_seed(17L)
  state <- .Random.seed
  expected <- cytotrace2_preprocess_numeric(values, 1L)
  actual <- cytotrace2_preprocess_sparse_numeric(sparse, 1L)
  expect_identical(actual, expected)
  expect_identical(actual$count_cells_few_genes, 3L)
  expect_identical(.Random.seed, state)
})

test_that("omitting right vectors preserves the scores for wide CytoTRACE2 PCA inputs", {
  skip_if_not_installed("RSpectra")
  for (p in c(32L, 101L)) {
    x <- withr::with_seed(353L, matrix(stats::rnorm(32L * p), nrow = 32L))
    run <- function(nv) {
      set.seed(170L)
      svd <- RSpectra::svds(
        x,
        k = 5L,
        nv = nv,
        opts = list(center = TRUE, scale = FALSE)
      )
      list(pca = sweep(svd$u, 2L, svd$d, "*"), seed = .Random.seed)
    }
    withr::local_preserve_seed()
    expect_identical(run(0L), run(5L))
  }
})

test_that("sparse CytoTRACE2 initializes zero ranks by cell rather than row order", {
  values <- cbind(
    c(0, 0, 3, 3, 0, 17),
    c(0, -3, NA_real_, 0, 0, 0),
    c(Inf, -Inf, 4, 4, 0, 1.2),
    c(0, 0, 0, 0, 0, 0),
    c(1, 2, 3, 5, 0, 0),
    c(.1, .3, 8.2, 7.1, 0, 0)
  )
  x <- methods::as(Matrix::Matrix(values, sparse = TRUE), "dgCMatrix")
  withr::local_seed(241L)
  seed <- .Random.seed
  before <- serialize(x, NULL)
  whole <- cytotrace2_preprocess_sparse_numeric(x, 1L)
  cells <- rep(c(6L, 1L, 4L, 3L, 2L, 4L, 5L), length.out = 143L)
  replay <- cytotrace2_preprocess_sparse_numeric(x[, cells, drop = FALSE], 1L)
  expect_identical(replay$ranked_data, whole$ranked_data[cells, , drop = FALSE])
  expect_identical(replay$log2_data, whole$log2_data[cells, , drop = FALSE])
  expect_identical(replay$count_cells_few_genes, length(cells))
  expect_identical(serialize(x, NULL), before)
  expect_identical(.Random.seed, seed)
})

test_that("wide CytoTRACE2 projections preserve the centered singular vectors", {
  absent <- matrix(0, nrow = 4L, ncol = 3L)
  expect_null(cytotrace2_wide_pca_cpp(absent, 2L))
  set.seed(71)
  for (n in 11:14) {
    a <- matrix(sample(c(-3:4, rep(0, 8)), n * 25, replace = TRUE), n, 25)
    observed <- cytotrace2_wide_pca_cpp(a, 3L)
    if (is.null(observed)) {
      skip("Ordered reference BLAS is not available")
    }
    reference <- RSpectra::svds(a, k = 3L, nv = 0L, opts = list(center = TRUE))
    expect_identical(observed$d, reference$d, num.eq = FALSE)
    expect_identical(observed$u, reference$u, num.eq = FALSE)
  }
  a[1] <- NA_real_
  expect_null(cytotrace2_wide_pca_cpp(a, 3L))
})
