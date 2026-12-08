meringue_real_features <- function(srt, k = 12, seed = 1) {
  expr <- Seurat::GetAssayData(srt, assay = SeuratObject::DefaultAssay(srt), layer = "data")
  set.seed(seed)
  head(rownames(expr)[order(apply(expr, 1, stats::var), decreasing = TRUE)], k)
}

meringue_test_weight <- function(srt) {
  coords <- getFromNamespace("spatial_analysis_coords", "scop")(
    srt = srt,
    image = NULL,
    coord.cols = c("x", "y"),
    coordinate_space = "raw"
  )$data
  MERINGUE::getSpatialNeighbors(
    pos = as.matrix(coords[, c("x", "y"), drop = FALSE]),
    filterDist = NA_real_,
    binary = TRUE,
    verbose = FALSE
  )
}

test_that("meringue_moran_matrix_cpp matches MERINGUE::moranTest exactly", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 120)
  expr <- Seurat::GetAssayData(srt, assay = SeuratObject::DefaultAssay(srt), layer = "data")
  features <- meringue_real_features(srt)
  weight <- meringue_test_weight(srt)
  rounding <- tryCatch(
    identical(RNGkind()[3], "Rounding"),
    error = function(e) FALSE
  )

  batch <- getFromNamespace("meringue_moran_matrix_cpp", "scop")(
    as.matrix(expr[features, rownames(weight)]),
    weight,
    "greater",
    rounding
  )
  for (i in seq_along(features)) {
    feature <- features[[i]]
    r_out <- MERINGUE::moranTest(expr[feature, rownames(weight)], weight, alternative = "greater")
    expect_equal(batch[i, "observed"], r_out[["observed"]], tolerance = 1e-12, label = paste0(feature, " observed"))
    expect_equal(batch[i, "expected"], r_out[["expected"]], tolerance = 1e-12, label = paste0(feature, " expected"))
    expect_equal(batch[i, "sd"], r_out[["sd"]], tolerance = 1e-12, label = paste0(feature, " sd"))
    expect_equal(batch[i, "p_value"], r_out[["p.value"]], tolerance = 1e-12, label = paste0(feature, " p"))
  }
})

test_that("RunMERINGUE batch cpp path matches the r backend end to end", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 150)
  features <- meringue_real_features(srt, k = 100)

  cpp_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation", coord.cols = c("x", "y"),
    features = features, min_spots = 5, nperm = 0, backend = "cpp", verbose = FALSE
  )
  r_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation", coord.cols = c("x", "y"),
    features = features, min_spots = 5, nperm = 0, backend = "r", verbose = FALSE
  )
  ct <- cpp_out@tools$MERINGUE$autocorrelation
  rt <- r_out@tools$MERINGUE$autocorrelation
  expect_identical(ct$feature, rt$feature)
  expect_equal(ct$statistic, rt$statistic, tolerance = 1e-12)
  expect_equal(ct$sd, rt$sd, tolerance = 1e-12)
  expect_identical(ct$rank, rt$rank)
  expect_identical(ct$variance, rt$variance)
})

test_that("meringue_moran_matrix_cpp permutation matches MERINGUE::moranPermutationTest", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 120)
  expr <- Seurat::GetAssayData(srt, assay = SeuratObject::DefaultAssay(srt), layer = "data")
  features <- meringue_real_features(srt, k = 6)
  weight <- meringue_test_weight(srt)
  rounding <- tryCatch(
    identical(RNGkind()[3], "Rounding"),
    error = function(e) FALSE
  )

  for (feature in features) {
    set.seed(11)
    cpp_out <- getFromNamespace("meringue_moran_matrix_cpp", "scop")(
      as.matrix(expr[feature, rownames(weight), drop = FALSE]),
      weight,
      "greater",
      rounding,
      n_perm = 103L,
      n_threads = 1L
    )
    state <- .Random.seed
    set.seed(11)
    r_out <- MERINGUE::moranPermutationTest(
      z = expr[feature, rownames(weight)],
      w = weight,
      alternative = "greater",
      N = 103,
      seed = 11,
      ncores = 1,
      plot = FALSE
    )
    expect_identical(.Random.seed, state)
    expect_equal(cpp_out[1, "observed"], r_out[["observed"]], tolerance = 1e-12, label = paste0(feature, " observed"))
    expect_equal(cpp_out[1, "expected"], r_out[["expected"]], tolerance = 1e-12, label = paste0(feature, " expected"))
    expect_equal(cpp_out[1, "sd"], r_out[["sd"]], tolerance = 1e-12, label = paste0(feature, " sd"))
    expect_equal(cpp_out[1, "p_value"], r_out[["p.value"]], tolerance = 1e-12, label = paste0(feature, " p"))
  }
})

test_that("meringue permutation batch is invariant to thread count", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 120)
  expr <- Seurat::GetAssayData(
    srt,
    assay = SeuratObject::DefaultAssay(srt),
    layer = "data"
  )
  features <- meringue_real_features(srt, k = 12)
  weight <- meringue_test_weight(srt)
  rounding <- tryCatch(
    identical(RNGkind()[3], "Rounding"),
    error = function(e) FALSE
  )

  set.seed(11)
  batch <- getFromNamespace("meringue_moran_matrix_cpp", "scop")(
    as.matrix(expr[features, rownames(weight)]),
    weight,
    "greater",
    rounding,
    n_perm = 100L,
    n_threads = 2L
  )
  expect_identical(rownames(batch), features)
  expect_identical(
    colnames(batch),
    c("observed", "expected", "sd", "p_value", "N")
  )

  set.seed(11)
  single <- getFromNamespace("meringue_moran_matrix_cpp", "scop")(
    as.matrix(expr[features, rownames(weight)]),
    weight,
    "greater",
    rounding,
    n_perm = 100L,
    n_threads = 1L
  )
  expect_equal(batch, single, tolerance = 1e-12)
})

test_that("RunMERINGUE cpp and r backends give identical autocorrelation tables", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 120)
  features <- meringue_real_features(srt, k = 30)

  set.seed(42)
  cpp_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    filterDist = NA_real_,
    binary = TRUE,
    alternative = "greater",
    nperm = 30,
    cores = 1,
    seed = 11,
    set_variable_features = FALSE,
    backend = "cpp",
    verbose = FALSE
  )
  set.seed(42)
  r_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    filterDist = NA_real_,
    binary = TRUE,
    alternative = "greater",
    nperm = 30,
    cores = 1,
    seed = 11,
    set_variable_features = FALSE,
    backend = "r",
    verbose = FALSE
  )

  cpp_table <- cpp_out@tools$MERINGUE$autocorrelation
  r_table <- r_out@tools$MERINGUE$autocorrelation
  expect_identical(cpp_table$feature, r_table$feature)
  expect_equal(cpp_table$statistic, r_table$statistic, tolerance = 1e-12)
  expect_equal(cpp_table$expected, r_table$expected, tolerance = 1e-12)
  expect_equal(cpp_table$sd, r_table$sd, tolerance = 1e-12)
  expect_equal(cpp_table$p_value, r_table$p_value, tolerance = 1e-12)
  expect_equal(cpp_table$q_value, r_table$q_value, tolerance = 1e-12)
  expect_identical(cpp_table$rank, r_table$rank)
  expect_identical(
    cpp_out@tools$MERINGUE$parameters$value[
      match("backend", cpp_out@tools$MERINGUE$parameters$key)
    ],
    "cpp"
  )
})

test_that("RunMERINGUE cpp backend matches r for permutations", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 120)
  features <- meringue_real_features(srt, k = 20)

  cpp_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    filterDist = NA_real_,
    binary = TRUE,
    alternative = "greater",
    nperm = 200,
    cores = 1,
    seed = 11,
    set_variable_features = FALSE,
    backend = "cpp",
    verbose = FALSE
  )
  r_out <- RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    filterDist = NA_real_,
    binary = TRUE,
    alternative = "greater",
    nperm = 200,
    cores = 1,
    seed = 11,
    set_variable_features = FALSE,
    backend = "r",
    verbose = FALSE
  )

  cpp_table <- cpp_out@tools$MERINGUE$autocorrelation
  r_table <- r_out@tools$MERINGUE$autocorrelation
  expect_true(all(is.finite(cpp_table$p_value)))
  expect_equal(cpp_table, r_table, tolerance = 1e-12)
})

test_that("RunMERINGUE cpp backend honors moran_params with a warning", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 80)
  features <- meringue_real_features(srt, k = 5)

  warnings_seen <- character(0)
  testthat::local_mocked_bindings(
    log_message = function(msg, message_type = "info", ...) {
      if (identical(message_type, "warning")) {
        warnings_seen <<- c(warnings_seen, as.character(msg))
      }
      invisible(TRUE)
    },
    .package = "scop"
  )

  out <- suppressMessages(RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    moran_params = list(plot = FALSE),
    backend = "cpp",
    verbose = FALSE
  ))
  expect_true(any(grepl("moran_params.*ignored by the cpp backend", warnings_seen)))
})

test_that("RunMERINGUE cpp default stores kernel-produced autocorrelation", {
  skip_on_cran()
  skip_if_not_installed("MERINGUE")

  srt <- make_visium_test_subset(n = 80)
  features <- meringue_real_features(srt, k = 5)

  out <- RunMERINGUE(
    srt,
    mode = "autocorrelation",
    coord.cols = c("x", "y"),
    features = features,
    min_spots = 5,
    set_variable_features = FALSE,
    verbose = FALSE
  )
  auto <- out@tools$MERINGUE$autocorrelation
  expect_equal(nrow(auto), length(features))
  expect_true(all(is.finite(auto$statistic)))
  expect_true(all(auto$p_value %in% c(NA_real_)))
  expect_identical(
    out@tools$MERINGUE$parameters$value[
      match("backend", out@tools$MERINGUE$parameters$key)
    ],
    "cpp"
  )
  expect_true(all(is.finite(auto$mean)))
  expect_true(all(is.finite(auto$variance)))
})

test_that("MERINGUE includes the observed statistic when all resamples are undefined", {
  withr::local_seed(11, .rng_kind = "Mersenne-Twister", .rng_sample_kind = "Rejection")
  n <- 32L
  ids <- paste0("s", seq_len(n))
  positive <- c(1L, 4L, 9L, 10L, 18L)
  weight <- matrix(0, n, n, dimnames = list(ids, ids))
  weight[cbind(seq_len(n), c(2:n, 1L))] <- 1
  weight <- weight + t(weight)
  expr <- rbind(variable = as.numeric(seq_len(n) %in% positive), constant = rep(1, n))
  colnames(expr) <- ids
  expect_false(any(sample.int(n, n, replace = TRUE) %in% positive))
  run <- function(alternative, nperm = 1L, seed = 11L) {
    meringue_run_autocorrelation(
      expr, weight, c(variable = 5L, constant = n),
      alternative = alternative, nperm = nperm, seed = seed
    )
  }
  for (alternative in c("greater", "less", "two.sided")) {
    result <- run(alternative)
    expect_equal(result$statistic, c(7 / 135, NA_real_))
    expect_identical(result$p_value, c(1, NA_real_))
    expect_true(all(is.na(result$expected)))
    expect_true(all(is.na(result$sd)))
  }
  expect_identical(run("l", 30L, 12L), run("less", 30L, 12L))
  expect_identical(run("t", 30L, 12L), run("two.sided", 30L, 12L))
  expect_error(run("bad"), "should be one of")

  expr[1, 1:2] <- c(NA_real_, 1)
  missing_observed <- run("greater")
  row <- missing_observed[missing_observed$feature == "variable", ]
  expect_true(is.finite(row$expected))
  expect_true(is.na(row$p_value))
})

test_that("reused Moran workspaces do not leak across feature rows or draws", {
  n <- 14L
  x <- rbind(
    ordinary = rep(c(0, 1, 7, 2, 1, 5, 0), length.out = n),
    constant = rep(3, n),
    signed = rep(c(-3.1, 0.7, -0.2, 2.1), length.out = n),
    missing = c(rep(NA_real_, 3), rep(0, n-3)),
    repeat_first = rep(c(0, 1, 7, 2, 1, 5, 0), length.out = n)
  )
  weights <- matrix(0, n, n)
  weights[cbind(seq_len(n-2L), seq.int(2, n-1L))] <- c(1, 2)
  weights <- weights+t(weights)
  compare <- function(w, perms, alt, rounding) {
    set.seed(310L)
    repeat_one <- meringue_moran_matrix_cpp(x, w, alt, rounding, perms, 1L)
    final <- .Random.seed
    pieces <- lapply(seq_len(nrow(x)), function(i) {
      set.seed(310L)
      out <- meringue_moran_matrix_cpp(x[i,,drop=FALSE], w, alt, rounding, perms, 1L)
      expect_identical(.Random.seed, final)
      out
    })
    expect_identical(repeat_one, do.call(rbind, pieces))
  }
  mode <- RNGkind()
  on.exit(do.call(RNGkind, as.list(mode)), add = TRUE)
  withr::local_seed(123L)
  for (w in list(weights, abs(outer(seq_len(n), seq_len(n), '-')))) {
    compare(w, 0L, "greater", FALSE)
    compare(w, 9L, "two.sided", FALSE)
    suppressWarnings(RNGkind(sample.kind = "Rounding"))
    compare(w, 9L, "less", TRUE)
    RNGkind(sample.kind = "Rejection")
  }
})
