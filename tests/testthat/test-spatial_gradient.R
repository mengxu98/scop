make_spatial_gradient_seurat <- function() {
  counts <- matrix(
    c(
      1,
      0,
      2,
      3,
      0,
      4,
      1,
      0,
      5,
      1,
      0,
      2
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:3), paste0("Spot", 1:4))
  )
  counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$x <- c(1, 2, 1, 2)
  srt$y <- c(1, 1, 2, 2)
  srt
}

make_spatial_gradient_result <- function() {
  list(
    screening = data.frame(
      variable = rep(c("Gene1", "Gene2"), each = 3),
      distance = rep(c(0, 1, 2), times = 2),
      value = c(1, 2, 3, 3, 2, 1),
      estimate = c(1.1, 1.9, 3.1, 3.0, 2.1, 0.9),
      reference = "trajectory",
      mode = "trajectory",
      stringsAsFactors = FALSE
    ),
    significance = data.frame(
      variable = c("Gene1", "Gene2"),
      tot_var = c(0.8, 0.7),
      p_value = c(0.001, 0.01),
      fdr = c(0.002, 0.02),
      stringsAsFactors = FALSE
    ),
    model_fits = data.frame(
      variable = c("Gene1", "Gene1", "Gene2"),
      model = c("ascending", "descending", "descending"),
      mae = c(0.1, 0.4, 0.2),
      rmse = c(0.2, 0.5, 0.3),
      r2 = c(0.95, 0.6, 0.9),
      stringsAsFactors = FALSE
    ),
    top_variables = data.frame(
      variable = c("Gene1", "Gene2"),
      rank = c(1, 2),
      fdr = c(0.002, 0.02),
      best_model = c("ascending", "descending"),
      mae = c(0.1, 0.2),
      rmse = c(0.2, 0.3),
      stringsAsFactors = FALSE
    ),
    parameters = data.frame(
      key = c("reference", "assay", "seed"),
      value = c("trajectory", "RNA", "123"),
      stringsAsFactors = FALSE
    )
  )
}

test_that("SPATA2 output tables are standardized to stable column names", {
  significance <- sgf_standardize_significance(data.frame(
    variables = "Gene1",
    p.value = 0.01,
    q_value = 0.02,
    tot_var = 0.8
  ))
  expect_named(significance[1:4], c("variable", "tot_var", "p_value", "fdr"))
  expect_equal(significance$variable, "Gene1")
  expect_equal(significance$fdr, 0.02)

  model_fits <- sgf_standardize_model_fits(data.frame(
    genes = "Gene1",
    models = "ascending",
    mae = 0.1,
    rmse = 0.2
  ))
  expect_named(model_fits[1:4], c("variable", "model", "mae", "rmse"))
  expect_equal(model_fits$model, "ascending")

  screening <- sgf_standardize_screening_df(
    data.frame(
      feature = c("Gene1", "Gene1"),
      dist = c(0, 1),
      expr = c(1, 2),
      fitted = c(1.1, 1.9)
    ),
    reference = "trajectory"
  )
  expect_named(
    screening[1:6],
    c("variable", "distance", "value", "estimate", "reference", "mode")
  )
  expect_equal(unique(screening$reference), "trajectory")
})


test_that("cpp backend coordinates prefer metadata coord.cols", {
  srt <- make_spatial_gradient_seurat()
  coords <- sgf_cpp_coords(srt, image = NULL, coord.cols = c("x", "y"))

  expect_equal(rownames(coords), colnames(srt))
  expect_equal(unname(coords$x), unname(srt$x))
  expect_equal(unname(coords$y), unname(srt$y))
})

test_that("top variable table merges significance and best model fits deterministically", {
  significance <- data.frame(
    variable = c("Gene3", "Gene1", "Gene2"),
    p_value = c(0.03, 0.001, 0.01),
    fdr = c(0.06, 0.002, 0.02),
    stringsAsFactors = FALSE
  )
  model_fits <- data.frame(
    variable = c("Gene1", "Gene1", "Gene2"),
    model = c("ascending", "descending", "descending"),
    mae = c(0.1, 0.4, 0.2),
    rmse = c(0.2, 0.5, 0.3),
    stringsAsFactors = FALSE
  )

  top <- sgf_top_variables(
    screening_out = list(),
    significance = significance,
    model_fits = model_fits,
    nfeatures = 2,
    sign_var = "fdr",
    sign_threshold = 0.05
  )

  expect_equal(top$variable, c("Gene1", "Gene2"))
  expect_equal(top$rank, c(1L, 2L))
  expect_equal(top$best_model, c("ascending", "descending"))
  expect_equal(top$rmse, c(0.2, 0.3))

  extras <- rbind(
    model_fits,
    data.frame(
      variable = c("Gene3", "Gene1", "Gene1"),
      model = c("peak", "tied", "missing"),
      mae = c(0, 0.1, NA_real_),
      rmse = c(0, 0.2, 0)
    )
  )
  for (nfeatures in c(1L, 2L)) {
    kept <- sgf_top_variables(
      list(),
      significance,
      extras,
      nfeatures,
      "fdr",
      0.05
    )
    expect_identical(kept, top[seq_len(nfeatures), , drop = FALSE])
  }
  sig_only <- significance[significance$variable == "Gene3", , drop = FALSE]
  unmatched <- sgf_top_variables(list(), sig_only, model_fits, 1L, "fdr", 1)
  expect_identical(unmatched$variable, "Gene3")
  expect_true(is.na(unmatched$best_model))
})

test_that("spatial gradient storage keeps only plain data frames", {
  srt <- make_spatial_gradient_seurat()
  result <- make_spatial_gradient_result()

  srt <- sgf_store_result(
    srt = srt,
    result_name = "mock",
    result = result,
    assay = "RNA"
  )

  stored <- srt@tools[["SpatialGradientFeatures"]][["mock"]]
  table_names <- c(
    "screening",
    "significance",
    "model_fits",
    "top_variables",
    "parameters"
  )
  expect_equal(names(stored), c(table_names, "source"))
  expect_true(all(vapply(stored[table_names], is.data.frame, logical(1))))
  expect_type(stored$source, "list")
  expect_false(any(vapply(stored, methods::is, logical(1), class2 = "SPATA2")))
  expect_equal(
    srt@tools[["SpatialGradientFeatures"]]$summary$top_features,
    c("Gene1", "Gene2")
  )
  expect_identical(srt@tools[["SpatialGradientFeatures"]]$summary$n_results, 1L)
  expect_false(
    "coordinate_contract_version" %in%
      names(
        srt@tools[["SpatialGradientFeatures"]]
      )
  )
  expect_identical(sgf_get_result(srt, "mock"), stored)
  expect_error(
    sgf_get_result(srt, "coordinate_contract_version"),
    "not present"
  )
})

test_that("cpp backend stores annotation gradient result tables", {
  srt <- make_spatial_gradient_seurat()
  srt$source_score <- c(1, 0, 0, 0)

  srt <- RunSpatialGradientFeatures(
    srt,
    reference = "annotation",
    backend = "cpp",
    result_name = "cpp_annotation",
    set_variable_features = TRUE,
    variables = c("Gene1", "Gene2"),
    annotation.variable = "source_score",
    annotation.threshold = 0,
    layer = "counts",
    coord.cols = c("x", "y"),
    coordinate_space = "raw",
    n_random = 0,
    n_bins = 3,
    min_spots = 1,
    sign_threshold = 1,
    nfeatures = 2,
    verbose = FALSE
  )

  stored <- srt@tools[["SpatialGradientFeatures"]][["cpp_annotation"]]
  table_names <- c(
    "screening",
    "significance",
    "model_fits",
    "top_variables",
    "parameters"
  )
  expect_equal(names(stored), c(table_names, "source"))
  expect_true(all(vapply(stored[table_names], is.data.frame, logical(1))))
  expect_type(stored$source, "list")
  expect_false(any(vapply(stored, methods::is, logical(1), class2 = "SPATA2")))
  expect_true(nrow(stored$screening) > 0)
  expect_true(nrow(stored$top_variables) > 0)
  expect_identical(
    SeuratObject::VariableFeatures(srt, assay = "RNA"),
    unique(stored$top_variables$variable)
  )
  expect_equal(
    stored$parameters$value[match("backend", stored$parameters$key)],
    "cpp"
  )
  expect_false("spata2_version" %in% stored$parameters$key)
  expect_true(all(
    c("norm_var", "rel_var", "linear_r2") %in% colnames(stored$significance)
  ))
  expect_true(all(
    c("ascending", "descending", "peak", "valley", "linear") %in%
      stored$model_fits$model
  ))
  expect_true(any(
    stored$significance$tot_var != stored$significance$linear_r2,
    na.rm = TRUE
  ))
  expect_identical(srt@tools$SpatialGradientFeatures$parameters$backend, "cpp")
  expect_identical(
    srt@tools$SpatialGradientFeatures$summary$active_result,
    "cpp_annotation"
  )
})

test_that("removed gradient compatibility arguments fail explicitly", {
  srt <- make_spatial_gradient_seurat()

  expect_error(
    RunSpatialGradientFeatures(
      srt,
      reference = "annotation",
      backend = "cpp",
      variables = "Gene1",
      annotation_ids = "legacy_annotation",
      layer = "counts",
      coord.cols = c("x", "y"),
      n_random = 0,
      n_bins = 3,
      min_spots = 1,
      verbose = FALSE
    ),
    "unused argument|annotation_ids"
  )
})

test_that("cpp backend stores trajectory gradient result tables", {
  srt <- make_spatial_gradient_seurat()

  srt <- RunSpatialGradientFeatures(
    srt,
    reference = "trajectory",
    backend = "cpp",
    result_name = "cpp_trajectory",
    variables = c("Gene1", "Gene2"),
    start = c(1, 1),
    end = c(2, 2),
    unit = "micron",
    layer = "counts",
    coord.cols = c("x", "y"),
    n_random = 0,
    n_bins = 3,
    min_spots = 1,
    sign_threshold = 1,
    nfeatures = 2,
    verbose = FALSE
  )

  stored <- srt@tools[["SpatialGradientFeatures"]][["cpp_trajectory"]]
  table_names <- c(
    "screening",
    "significance",
    "model_fits",
    "top_variables",
    "parameters"
  )
  expect_true(all(vapply(stored[table_names], is.data.frame, logical(1))))
  expect_identical(stored$source$units, "micron")
  expect_identical(stored$source$coordinate_space, "raw")
  expect_true(nrow(stored$significance) > 0)
  expect_true(nrow(stored$model_fits) > 0)
  expect_equal(unique(stored$screening$mode), "trajectory")
  expect_false(any(
    c(
      "trajectory_id",
      "annotation_id",
      "core",
      "distance",
      "angle_span"
    ) %in%
      stored$parameters$key
  ))
  expect_identical(
    srt@tools$SpatialGradientFeatures$summary$active_result,
    "cpp_trajectory"
  )
})

test_that("SpatialGradientPlot handles stored results and missing tables clearly", {
  srt <- make_spatial_gradient_seurat()
  result <- make_spatial_gradient_result()
  srt <- sgf_store_result(srt, "mock", result, assay = "RNA")

  p_line <- SpatialGradientPlot(
    srt,
    result_name = "mock",
    plot_type = "line",
    theme_use = NULL
  )
  expect_s3_class(p_line, "ggplot")
  expect_identical(p_line$labels$y, "Scaled local estimate")
  expect_equal(
    ggplot2::layer_data(p_line, 1L)$y,
    p_line$data$estimate,
    tolerance = 0
  )
  expect_equal(
    sort(ggplot2::layer_data(p_line, 2L)$y),
    sort(p_line$data$estimate),
    tolerance = 0
  )
  p_line_lm <- SpatialGradientPlot(
    srt,
    result_name = "mock",
    plot_type = "line",
    line_fit = "lm",
    theme_use = NULL
  )
  expect_s3_class(p_line_lm, "ggplot")
  expect_s3_class(p_line_lm$layers[[2]]$geom, "GeomSmooth")
  expect_identical(p_line_lm$labels$y, "Stored normalized expression")
  expect_equal(
    ggplot2::layer_data(p_line_lm, 1L)$y,
    p_line_lm$data$value,
    tolerance = 0
  )
  no_estimate <- result
  no_estimate$screening$estimate[] <- NA_real_
  srt <- sgf_store_result(srt, "no_estimate", no_estimate, assay = "RNA")
  p_no_estimate <- SpatialGradientPlot(
    srt,
    result_name = "no_estimate",
    plot_type = "line",
    theme_use = NULL
  )
  expect_identical(p_no_estimate$labels$y, "Stored normalized expression")
  expect_equal(
    ggplot2::layer_data(p_no_estimate, 1L)$y,
    p_no_estimate$data$value,
    tolerance = 0
  )
  p_summary <- SpatialGradientPlot(
    srt,
    result_name = "mock",
    plot_type = "summary",
    theme_use = NULL
  )
  expect_s3_class(p_summary, "ggplot")
  expect_identical(p_summary$labels$x, "RMSE")
  expect_identical(p_summary$scales$get_scales("colour")$guide, "none")
  p_model <- SpatialGradientPlot(
    srt,
    result_name = "mock",
    plot_type = "model",
    theme_use = NULL
  )
  expect_s3_class(p_model, "ggplot")
  expect_error(
    SpatialGradientPlot(srt, result_name = "mock", plot_type = "surface"),
    "one of.*summary.*line.*model"
  )
  expect_s3_class(p_model$layers[[2]]$geom, "GeomText")
  no_screening <- result
  no_screening$screening <- data.frame()
  srt <- sgf_store_result(srt, "no_screening", no_screening, assay = "RNA")
  expect_error(
    SpatialGradientPlot(
      srt,
      result_name = "no_screening",
      plot_type = "line",
      theme_use = NULL
    ),
    "screening data"
  )

  empty_top <- result
  empty_top$top_variables <- empty_top$top_variables[0, , drop = FALSE]
  srt <- sgf_store_result(srt, "empty_top", empty_top, assay = "RNA")
  expect_error(
    SpatialGradientPlot(
      srt,
      result_name = "empty_top",
      plot_type = "summary",
      theme_use = NULL
    ),
    "No top spatial gradient variables"
  )
})

test_that("indexed annotation distances preserve all screening results", {
  points <- cbind(seq_len(300L) %% 25L, seq_len(300L) %/% 25L)
  query <- cbind(seq_len(450L) %% 25L + 0.5, seq_len(450L) %/% 25L + 0.25)
  coords <- rbind(points, points, query)
  storage.mode(coords) <- "double"
  v <- seq_len(nrow(coords))
  expr <- methods::as(
    Matrix::Matrix(rbind(v %% 13L, v %% 19L), sparse = TRUE),
    "dgCMatrix"
  )
  screen <- function(n_refs) {
    spatial_gradient_screening_cpp(
      expr,
      coords,
      v <= n_refs,
      matrix(numeric(), 0L, 2L),
      c("A", "B"),
      "annotation",
      n_bins = 12L,
      n_random = 31L
    )
  }
  expect_identical(screen(300L), screen(600L))
})

test_that("a zero-width gradient neighborhood is independent of spot order", {
  d <- c(rep(0, 64), 2, 3, 4, 8, 9, 12)
  coords <- cbind(d, 0)
  y <- (3 + seq_along(d) %% 7)^2
  expr <- Matrix::Matrix(rbind(y), sparse = TRUE)
  score <- function(p) {
    spatial_gradient_screening_cpp(
      expr[, p, drop = FALSE],
      coords[p, , drop = FALSE],
      d[p] == 0,
      matrix(numeric(), 0L, 2L),
      "A",
      "annotation",
      n_bins = 12L
    )$screening$estimate
  }
  v <- seq_along(d)
  expected <- score(v)
  expect_length(expected, 7L)
  expect_true(all(is.finite(expected)))
  for (p in list(
    rev(v),
    c(v[d > 0], v[d == 0]),
    c(v[v %% 2 == 0], v[v %% 2 != 0])
  )) {
    expect_equal(score(p), expected, tolerance = 1e-12)
  }
})

test_that("the stored local estimates track a linear fitted level, not its slope", {
  d <- 0:72
  expr <- Matrix::Matrix(rbind(5 + 2 * d), sparse = TRUE)
  got <- spatial_gradient_screening_cpp(
    expr,
    cbind(d, 0),
    d == 0,
    matrix(numeric(), 0L, 2L),
    "A",
    "annotation",
    n_bins = 8L
  )$screening
  expect_gt(diff(range(got$estimate)), 0)
  expect_equal(
    got$estimate,
    (got$distance - min(got$distance)) / diff(range(got$distance)),
    tolerance = 1e-12
  )
})

test_that("screening counts negative spot values as non-zero", {
  d <- 0:72
  y <- (3 + d) / 13
  y[1:17] <- 0
  expr <- Matrix::Matrix(rbind(Positive = y, Negative = -y), sparse = TRUE)
  out <- spatial_gradient_screening_cpp(
    expr,
    cbind(d, 0),
    d == 0,
    matrix(numeric(), 0L, 2L),
    rownames(expr),
    "annotation",
    n_bins = 8L,
    min_spots = 10L
  )
  expect_identical(out$significance$variable, rownames(expr))
  expect_true(all(out$significance$n_nonzero == sum(y != 0)))
  fit <- split(out$screening$estimate, out$screening$variable)
  expect_equal(
    fit$Positive + fit$Negative,
    rep(1, length(fit$Positive)),
    tolerance = 1e-12
  )
})

test_that("spatial gradient null sampling handles seeds that cross the signed range", {
  d <- 0:72
  x <- Matrix::Matrix(rbind(Zero = 0 * d, A = (d %% 11)^2), sparse = TRUE)
  run <- function(x, seed) {
    spatial_gradient_screening_cpp(
      x,
      cbind(d, 0),
      d == 0,
      matrix(numeric(), 0L, 2L),
      rownames(x),
      "annotation",
      n_bins = 8L,
      n_random = 7L,
      seed = seed
    )
  }
  seed <- 2147400000L
  equivalent <- as.integer(as.double(seed) + 104729 - 2^32)
  expect_identical(run(x, seed), run(x[2L, , drop = FALSE], equivalent))
})

test_that("native gradient bins keep implicit zeros and normalize full signed rows", {
  expr <- Matrix::Matrix(
    rbind(
      a = c(-5, -4, -7, -3, -2, -6, -1, -8),
      b = c(0, 2, 0, 4, 1, 0, 0, 5)
    ),
    sparse = TRUE
  )
  coords <- cbind(0:7, 0)
  path <- rbind(c(0, 0), c(7, 0))
  result <- spatial_gradient_screening_cpp(
    expr,
    coords,
    rep(FALSE, 8L),
    path,
    rownames(expr),
    "trajectory",
    n_bins = 4L,
    n_random = 0L,
    min_spots = 1L
  )
  expect_identical(result$significance$n_nonzero, c(8L, 4L))
  expect_equal(
    result$screening$value[result$screening$variable == "a"],
    c(.5, 3 / 7, 4 / 7, .5)
  )
  expect_equal(
    result$screening$value[result$screening$variable == "b"],
    c(.2, .4, .1, .5)
  )
})

test_that("gradient model selection treats variable names as data", {
  keys <- c(
    "",
    "1",
    "make.row.names",
    "deparse.level",
    "factor.exclude",
    "stringsAsFactors"
  )
  df <- data.frame(
    variable = rep(keys, each = 3L),
    model = rep(c("late", "first", "tied"), length(keys)),
    mae = rep(c(NA_real_, 0.2, 0.2), length(keys)),
    rmse = rep(c(0, 0.4, 0.4), length(keys))
  )
  best <- sgf_best_model_fits(df)
  expect_identical(best$best_model, rep("first", length(keys)))
  expect_identical(best$variable, sort(keys))
  expect_false(anyDuplicated(rownames(best)) > 0L)
})

test_that("default gradient colors distinguish categories from fit errors", {
  srt <- sgf_store_result(
    make_spatial_gradient_seurat(),
    "palette",
    make_spatial_gradient_result(),
    assay = "RNA"
  )
  ids <- c("Gene1", "Gene2")
  plot <- function(type, ...) {
    SpatialGradientPlot(
      srt,
      result_name = "palette",
      plot_type = type,
      features = ids,
      theme_use = NULL,
      ...
    )
  }
  color <- function(p) {
    ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$map(ids)
  }
  chinese <- unname(spatial_palette_colors(ids, palette = "Chinese")[ids])
  for (type in c("line", "summary")) {
    expect_identical(color(plot(type)), chinese)
    expect_identical(
      color(plot(type, palcolor = c("#3D4D5A", "#B65B47"))),
      c("#3D4D5A", "#B65B47")
    )
  }
  colors <- function(p) {
    ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")$palette(c(0, .5, 1))
  }
  expect_identical(
    colors(plot("model")),
    colors(plot("model", palette = "Spectral"))
  )
})

test_that("spatial gradient permutation null preserves marginal sparsity and avoids zero p-values", {
  set.seed(42L)
  n <- 120L
  d <- seq(0, 10, length.out = n)
  coords <- cbind(d, 0)
  signal <- ifelse(d < 4, rpois(n, lambda = 4), 0)
  noise <- sample(signal)
  expr <- methods::as(
    Matrix::Matrix(rbind(Signal = signal, Noise = noise), sparse = TRUE),
    "dgCMatrix"
  )
  n_rand <- 199L
  out <- spatial_gradient_screening_cpp(
    expr,
    coords,
    d == 0,
    matrix(numeric(), 0L, 2L),
    rownames(expr),
    "annotation",
    n_bins = 15L,
    n_random = n_rand,
    seed = 123L,
    min_spots = 5L
  )
  sig <- out$significance
  expect_true(all(sig$p_value >= 1 / (n_rand + 1) - 1e-12))
  expect_true(all(sig$p_value <= 1))
  expect_lt(sig$p_value[sig$variable == "Signal"], 0.05)
  expect_gt(sig$p_value[sig$variable == "Noise"], 0.05)
})
