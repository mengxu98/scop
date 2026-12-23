make_empty_spatial_variable_seurat <- function() {
  counts <- matrix(
    1,
    nrow = 3,
    ncol = 9,
    dimnames = list(paste0("Gene", 1:3), paste0("Spot", 1:9))
  )
  srt <- suppressWarnings(Seurat::CreateSeuratObject(counts = counts))
  srt$x <- rep(0:2, 3)
  srt$y <- rep(0:2, each = 3)
  srt
}

make_spatial_variable_image_seurat <- function(
  lowres = NA_real_,
  hires = 0.5
) {
  srt <- make_spatial_test_object()
  scale_factors <- structure(
    list(spot = 1, fiducial = 1, hires = hires, lowres = lowres),
    class = "scalefactors"
  )
  coordinates <- data.frame(
    imagerow = c(4, 6, 8, 10, 12),
    imagecol = c(5, 10, 15, 20, 25),
    row.names = colnames(srt)
  )
  srt[["slice"]] <- methods::new(
    "VisiumV1",
    image = array(1, dim = c(20, 30, 3)),
    scale.factors = scale_factors,
    coordinates = coordinates,
    spot.radius = 0.1,
    assay = SeuratObject::DefaultAssay(srt),
    key = "svf_"
  )
  srt
}

test_that("RunSpatialVariableFeatures validates storage flags before backend work", {
  backend_touched <- FALSE
  testthat::local_mocked_bindings(
    check_r = function(...) {
      backend_touched <<- TRUE
      stop("backend check should not run")
    },
    get_namespace_fun = function(...) {
      backend_touched <<- TRUE
      stop("backend should not run")
    },
    .package = "scop"
  )
  invalid <- list(
    set_variable_features = list(1L, NA, c(TRUE, FALSE)),
    store_results = list(1L, NA, c(TRUE, FALSE))
  )
  base_args <- list(
    object = make_spatial_test_object(),
    method = "SPARKX",
    layer = "counts",
    coord.cols = c("x", "y"),
    min_spots = 1,
    verbose = FALSE
  )
  for (arg in names(invalid)) {
    for (value in invalid[[arg]]) {
      args <- base_args
      args[[arg]] <- value
      expect_error(
        do.call(RunSpatialVariableFeatures, args),
        paste0(arg, ".*TRUE or FALSE")
      )
    }
  }
  expect_false(backend_touched)
})

test_that("native spatial variable feature results keep normalized columns", {
  skip_if_not_installed("BiocNeighbors")
  srt <- RunSpatialVariableFeatures(
    make_spatial_test_object(),
    method = "moran",
    layer = "counts",
    coord.cols = c("x", "y"),
    min_spots = 1,
    nfeatures = 3,
    verbose = FALSE
  )

  result <- srt@tools[["SpatialVariableFeatures"]][["result"]]
  expect_identical(
    srt@tools$SpatialVariableFeatures$parameters$coordinate_space,
    "raw"
  )
  expect_true(all(
    c(
      "feature",
      "rank",
      "method",
      "statistic",
      "score",
      "p_value",
      "q_value",
      "mean",
      "variance",
      "n_spots"
    ) %in%
      colnames(result)
  ))
  expect_equal(unique(result$method), "moran")
  expect_equal(result$rank, seq_len(nrow(result)))
  expect_equal(
    length(srt@tools[["SpatialVariableFeatures"]]$summary$top_features),
    3
  )
  expect_named(
    srt@tools[["SpatialVariableFeatures"]]$summary,
    c("n_features", "top_features", "top_feature_summary")
  )
})

test_that("native SVF writes an explicit empty active selection", {
  skip_if_not_installed("BiocNeighbors")
  out <- RunSpatialVariableFeatures(
    make_empty_spatial_variable_seurat(),
    method = "moran",
    layer = "counts",
    coord.cols = c("x", "y"),
    k = 2,
    min_spots = 1,
    nfeatures = 3,
    backend = "r",
    set_variable_features = TRUE,
    store_results = FALSE,
    verbose = FALSE
  )
  feature_metadata <- out[["RNA"]][[]]

  expect_null(out@tools[["SpatialVariableFeatures"]])
  expect_true(spatial_has_explicit_empty_variable_features(out, assay = "RNA"))
  expect_true(all(!feature_metadata$var.features))
  expect_true(all(is.na(feature_metadata$var.features.rank)))
  expect_identical(
    standard_spatial_variable_features(out, assay = "RNA"),
    character()
  )

  rerun <- NULL
  expect_no_error(
    rerun <- RunSpatialVariableFeatures(
      out,
      method = "moran",
      layer = "counts",
      coord.cols = c("x", "y"),
      k = 2,
      min_spots = 1,
      nfeatures = 3,
      backend = "r",
      set_variable_features = TRUE,
      store_results = FALSE,
      verbose = FALSE
    )
  )
  expect_true(spatial_has_explicit_empty_variable_features(
    rerun,
    assay = "RNA"
  ))
})

test_that("C++ spatial scores agree with the R reference", {
  score_matrix <- getFromNamespace("spatial_variable_score_matrix", "scop")
  run_knn <- getFromNamespace("spatial_variable_run_knn", "scop")
  expr <- matrix(
    c(
      1,
      0,
      2,
      0,
      4,
      1,
      3,
      NA,
      1,
      2,
      0,
      4,
      2,
      2,
      2,
      2,
      2,
      2,
      0,
      1,
      0,
      3,
      0,
      5
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:4), paste0("Spot", 1:6))
  )
  edges <- data.frame(
    from = c(1L, 2L, 3L, 4L, 5L, 6L, 1L, 3L),
    to = c(2L, 3L, 4L, 5L, 6L, 1L, 4L, 6L)
  )

  for (method in c("moran", "geary")) {
    reference <- score_matrix(expr, edges, method = method)
    dense <- run_knn(expr, edges, method = method, backend = "cpp")
    sparse <- run_knn(
      methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix"),
      edges,
      method = method,
      backend = "cpp"
    )

    expect_equal(dense$statistic, reference$statistic, tolerance = 1e-12)
    expect_equal(dense$score, reference$score, tolerance = 1e-12)
    expect_equal(sparse$statistic, reference$statistic, tolerance = 1e-12)
    expect_equal(sparse$score, reference$score, tolerance = 1e-12)
    expect_true(all(is.na(dense$p_value)))
  }
})

test_that("native backend selection is explicit and reproducible", {
  skip_if_not_installed("BiocNeighbors")
  args <- list(
    object = make_spatial_test_object(),
    method = "geary",
    layer = "counts",
    coord.cols = c("x", "y"),
    min_spots = 1,
    nfeatures = 3,
    verbose = FALSE
  )
  cpp <- do.call(RunSpatialVariableFeatures, c(args, backend = "cpp"))
  reference <- do.call(RunSpatialVariableFeatures, c(args, backend = "r"))
  cpp_result <- cpp@tools$SpatialVariableFeatures$result
  reference_result <- reference@tools$SpatialVariableFeatures$result
  cpp_result <- cpp_result[order(cpp_result$feature), ]
  reference_result <- reference_result[order(reference_result$feature), ]

  expect_equal(
    cpp_result$statistic,
    reference_result$statistic,
    tolerance = 1e-12
  )
  expect_identical(cpp@tools$SpatialVariableFeatures$parameters$backend, "cpp")
  expect_identical(
    reference@tools$SpatialVariableFeatures$parameters$backend,
    "r"
  )
  permutation_args <- c(args, nperm = 20, seed = 20260730)
  cpp_permutation <- do.call(
    RunSpatialVariableFeatures,
    c(permutation_args, backend = "cpp")
  )
  r_permutation <- do.call(
    RunSpatialVariableFeatures,
    c(permutation_args, backend = "r")
  )
  cpp_p <- cpp_permutation@tools$SpatialVariableFeatures$result
  r_p <- r_permutation@tools$SpatialVariableFeatures$result
  cpp_p <- cpp_p[order(cpp_p$feature), ]
  r_p <- r_p[order(r_p$feature), ]
  expect_equal(
    cpp_p$p_value,
    r_p$p_value,
    tolerance = 0.2
  )
})

test_that("large sparse permutation boundaries agree exactly", {
  run_knn <- getFromNamespace("spatial_variable_run_knn", "scop")
  set.seed(20260731)
  expr <- Matrix::rsparsematrix(12, 5000, density = 0.01)
  expr@x <- abs(round(expr@x * 5))
  rownames(expr) <- paste0("Gene", seq_len(nrow(expr)))
  edges <- data.frame(
    from = rep(seq_len(ncol(expr)), each = 6L),
    to = as.integer(
      (rep(seq_len(ncol(expr)), each = 6L) +
        rep(seq_len(6L), times = ncol(expr)) -
        1L) %%
        ncol(expr) +
        1L
    )
  )

  for (method in c("moran", "geary")) {
    set.seed(91)
    reference <- run_knn(
      expr,
      edges,
      method = method,
      nperm = 10L,
      backend = "r"
    )
    reference_seed <- .Random.seed
    set.seed(91)
    candidate <- run_knn(
      expr,
      edges,
      method = method,
      nperm = 10L,
      backend = "cpp"
    )
    expect_identical(.Random.seed, reference_seed)
    expect_equal(candidate$statistic, reference$statistic, tolerance = 1e-12)
    expect_equal(candidate$p_value, reference$p_value, tolerance = 1e-12)
  }
})

test_that("SPARKX backend output is normalized without storing backend objects", {
  srt <- make_spatial_test_object()
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(pkg, fun) {
      expect_identical(pkg, "SPARK")
      expect_identical(fun, "sparkx")
      function(count_in, locus_in, ...) {
        expect_equal(rownames(count_in), paste0("Gene", 1:4))
        expect_equal(nrow(locus_in), ncol(count_in))
        list(
          res_mtest = data.frame(
            combinedPval = c(0.2, 0.01, 0.05, 0.3),
            adjustedPval = c(0.2, 0.04, 0.08, 0.3),
            row.names = rownames(count_in)
          )
        )
      }
    }
  )

  messages <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      srt,
      method = "SPARKX",
      layer = "counts",
      coord.cols = c("x", "y"),
      min_spots = 1,
      nfeatures = 2,
      verbose = TRUE
    )
  )

  result <- out@tools[["SpatialVariableFeatures"]][["result"]]
  plain <- cli::ansi_strip(paste(messages, collapse = "\n"))
  expect_equal(unique(result$method), "SPARKX")
  expect_equal(result$feature[[1]], "Gene2")
  expect_true(grepl(
    'Scope method "SPARKX" ("SPARK" backend)',
    plain,
    fixed = TRUE
  ))
  expect_identical(
    out@tools[["SpatialVariableFeatures"]]$parameters$backend,
    "SPARK"
  )
  expect_equal(
    out@tools[["SpatialVariableFeatures"]]$summary$top_features,
    c("Gene2", "Gene3")
  )
  expect_false(any(vapply(
    out@tools[["SpatialVariableFeatures"]],
    methods::is,
    logical(1),
    class2 = "SPARK"
  )))
})

test_that("nnSVG backend output is normalized through lightweight helpers", {
  srt <- make_spatial_test_object()
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    spatial_variable_make_spe = function(expr, coords, assay = NULL) {
      list(expr = expr, coords = coords, assay = assay)
    },
    get_namespace_fun = function(pkg, fun) {
      expect_identical(pkg, "nnSVG")
      expect_identical(fun, "nnSVG")
      function(spe, assay_name = "counts", ...) {
        expect_identical(assay_name, "counts")
        list(
          row_data = data.frame(
            LR_stat = c(2, 9, 1, 4),
            pval = c(0.2, 0.001, 0.5, 0.03),
            padj = c(0.2, 0.004, 0.5, 0.06),
            row.names = rownames(spe$expr)
          )
        )
      }
    },
    spatial_variable_row_data = function(x) x$row_data
  )

  messages <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      srt,
      method = "nnSVG",
      layer = "counts",
      coord.cols = c("x", "y"),
      min_spots = 1,
      nfeatures = 2,
      verbose = TRUE
    )
  )

  result <- out@tools[["SpatialVariableFeatures"]][["result"]]
  plain <- cli::ansi_strip(paste(messages, collapse = "\n"))
  expect_equal(unique(result$method), "nnSVG")
  expect_equal(result$feature[[1]], "Gene2")
  expect_true(grepl(
    'Scope method "nnSVG" ("nnSVG" backend)',
    plain,
    fixed = TRUE
  ))
  expect_identical(
    out@tools[["SpatialVariableFeatures"]]$parameters$backend,
    "nnSVG"
  )
  expect_equal(
    out@tools[["SpatialVariableFeatures"]]$summary$top_features,
    c("Gene2", "Gene4")
  )
})

test_that("SpatialVariableFeaturePlot defaults to expression maps only", {
  skip_if_not_installed("BiocNeighbors")
  srt <- RunSpatialVariableFeatures(
    make_spatial_test_object(),
    method = "moran",
    layer = "counts",
    coord.cols = c("x", "y"),
    min_spots = 1,
    nfeatures = 3,
    verbose = FALSE
  )
  result <- srt@tools$SpatialVariableFeatures$result
  args <- list(
    object = srt,
    nfeatures = 2,
    combine = FALSE,
    overlay_image = FALSE
  )
  plots <- do.call(SpatialVariableFeaturePlot, args)
  expect_named(plots, head(result$feature[is.finite(result$score)], 2))
  expect_true(all(vapply(plots, inherits, logical(1), "ggplot")))
  built_data <- function(plots) {
    lapply(plots, function(p) ggplot2::ggplot_build(p)$data)
  }
  for (mode in c("surface", "summary", "combined")) {
    explicit <- do.call(
      SpatialVariableFeaturePlot,
      c(args, list(plot_type = mode))
    )
    expect_identical(built_data(explicit), built_data(plots))
  }
  expect_identical(srt@tools$SpatialVariableFeatures$result, result)
})

test_that("SVF receipt carries the hires scale selected by legacy display fallback", {
  skip_if_not_installed("BiocNeighbors")
  skip_if_not_installed("patchwork")
  messages <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      make_spatial_variable_image_seurat(),
      method = "moran",
      layer = "counts",
      image = "slice",
      k = 1,
      min_spots = 1,
      nfeatures = 2,
      coordinate_space = "legacy_display",
      backend = "r",
      verbose = TRUE
    )
  )
  plain <- cli::ansi_strip(paste(messages, collapse = "\n"))
  plot_call <- paste0(
    "SpatialVariableFeaturePlot(<returned_object>, ",
    "assay = \"RNA\", image = \"slice\", image.scale = \"hires\", ",
    "coord.cols = c(\"imagecol\", \"imagerow\"))"
  )
  expect_true(grepl(plot_call, plain, fixed = TRUE))
  plot <- NULL
  expect_no_error(
    plot <- eval(parse(
      text = sub(
        "<returned_object>",
        "out",
        plot_call,
        fixed = TRUE
      )
    ))
  )
  expect_s3_class(plot, "patchwork")
})

test_that("SVF receipt points to the ranking table when no display scale works", {
  skip_if_not_installed("BiocNeighbors")
  messages <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      make_spatial_variable_image_seurat(hires = NA_real_),
      method = "moran",
      layer = "counts",
      image = "slice",
      k = 1,
      min_spots = 1,
      nfeatures = 2,
      coordinate_space = "raw",
      backend = "r",
      verbose = TRUE
    )
  )
  plain <- cli::ansi_strip(paste(messages, collapse = "\n"))
  inspect_call <- "head(<returned_object>@tools[['SpatialVariableFeatures']]$result)"
  expect_true(grepl(inspect_call, plain, fixed = TRUE))
  expect_false(grepl("SpatialVariableFeaturePlot", plain, fixed = TRUE))
  expect_identical(
    eval(parse(
      text = sub("<returned_object>", "out", inspect_call, fixed = TRUE)
    )),
    head(out@tools$SpatialVariableFeatures$result)
  )
})

test_that("SVF receipt lists separate maps when patchwork is unavailable", {
  skip_if_not_installed("BiocNeighbors")
  testthat::local_mocked_bindings(
    spatial_run_receipt_package_available = function(package) {
      expect_identical(package, "patchwork")
      FALSE
    },
    .package = "scop"
  )
  messages <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      make_spatial_variable_image_seurat(lowres = 0.25),
      method = "moran",
      layer = "counts",
      image = "slice",
      k = 1,
      min_spots = 1,
      nfeatures = 2,
      backend = "r",
      verbose = TRUE
    )
  )
  plain <- cli::ansi_strip(paste(messages, collapse = "\n"))
  plot_call <- paste0(
    "SpatialVariableFeaturePlot(<returned_object>, assay = \"RNA\", image = \"slice\", ",
    "coord.cols = c(\"imagecol\", \"imagerow\"), combine = FALSE)"
  )
  expect_true(grepl(plot_call, plain, fixed = TRUE))
  plot <- eval(parse(
    text = sub("<returned_object>", "out", plot_call, fixed = TRUE)
  ))
  result <- out@tools$SpatialVariableFeatures$result
  expect_setequal(result$feature, paste0("Gene", 1:4))
  expect_identical(result$rank, seq_len(nrow(result)))
  expect_identical(result$score[match("Gene3", result$feature)], NA_real_)
  expect_identical(result$variance[match("Gene3", result$feature)], 0)
  expect_length(plot, 3L)
  expect_named(plot, result$feature[is.finite(result$score)])
  explicit <- SpatialVariableFeaturePlot(
    out,
    features = "Gene3",
    combine = FALSE
  )
  expect_named(explicit, "Gene3")
})

test_that("Moran and Geary test signed features past the non-zero spot cutoff", {
  skip_if_not_installed("BiocNeighbors")
  v <- c(0, 1, 4, 0, 2, 8)
  x <- Matrix::Matrix(
    rbind(Positive = v, Negative = -v, Zero = 0 * v),
    sparse = TRUE
  )
  colnames(x) <- paste0("Spot", seq_along(v))
  obj <- SeuratObject::CreateSeuratObject(abs(x))
  SeuratObject::LayerData(obj[["RNA"]], layer = "data") <- x
  obj$x <- c(0, 1, 2, 0, 1, 2)
  obj$y <- c(0, 0, 0, 1, 1, 1)
  for (method in c("moran", "geary")) {
    got <- RunSpatialVariableFeatures(
      obj,
      method = method,
      k = 3L,
      min_spots = 4L,
      coord.cols = c("x", "y"),
      verbose = FALSE,
      cores = 1L
    )@tools$SpatialVariableFeatures$result
    expect_setequal(got$feature, c("Positive", "Negative"))
    expect_true(all(got$n_spots == 4L))
    expect_equal(
      got$statistic[got$feature == "Positive"],
      got$statistic[got$feature == "Negative"],
      tolerance = 1e-12
    )
  }
})

test_that("spatial permutations preserve the R stream above a 15-bit spot index", {
  n <- 32769L
  x <- Matrix::sparseMatrix(
    i = rep(1L, 6L),
    j = c(1L, 2L, 3L, 17L, n - 1L, n),
    x = c(2, 1, 5, 2, 8, 3),
    dims = c(1L, n),
    dimnames = list("Gene", NULL)
  )
  edges <- data.frame(from = c(1L, 2L, 3L, n - 1L), to = c(3L, 4L, 17L, n))
  withr::local_seed(297L, .rng_sample_kind = "Rejection")
  st <- .Random.seed
  expected <- spatial_variable_run_knn(
    x,
    edges,
    "moran",
    nperm = 3L,
    backend = "r"
  )
  end <- .Random.seed
  assign(".Random.seed", st, envir = .GlobalEnv)
  actual <- spatial_variable_run_knn(
    x,
    edges,
    "moran",
    nperm = 3L,
    backend = "cpp",
    cores = 1L
  )
  expect_identical(.Random.seed, end)
  expect_equal(actual, expected, tolerance = 1e-12)
})

test_that("non-finite values do not count as detected spots or spoil native screening", {
  skip_if_not_installed("BiocNeighbors")
  obj <- make_empty_spatial_variable_seurat()
  x <- GetAssayData5(obj, layer = "counts")
  x[1L, ] <- c(0, 1, NA_real_, 4, 0, Inf, 0, 0, 0)
  SeuratObject::LayerData(obj[["RNA"]], layer = "data") <- x
  g <- rownames(x)[1L]
  for (method in c("moran", "geary")) {
    run <- function(backend, count) {
      RunSpatialVariableFeatures(
        obj,
        method = method,
        backend = backend,
        features = g,
        k = 3L,
        coord.cols = c("x", "y"),
        min_spots = count,
        verbose = FALSE,
        cores = 1L
      )@tools$SpatialVariableFeatures$result
    }
    a <- run("cpp", 2L)
    b <- run("r", 2L)
    expect_identical(a$n_spots, 2L)
    expect_true(is.finite(a$statistic))
    expect_equal(a$statistic, b$statistic, tolerance = 1e-12)
    expect_error(run("cpp", 3L), "No features")
  }
})

test_that("native detection counts only finite nonzero stored values", {
  x <- methods::as(
    Matrix::Matrix(
      rbind(
        a = c(NA, Inf, NaN, -Inf, 0, 1, -1, 0),
        b = c(0, 0, 0, 0, 0, 0, 0, 0),
        c = c(-2, -1, 0, 1, 2, Inf, 0, 0)
      ),
      sparse = TRUE
    ),
    "dgCMatrix"
  )
  x@x[match(2L, x@i)] <- 0
  reference <- Matrix::rowSums(x != 0, na.rm = TRUE) -
    Matrix::rowSums(is.infinite(x))
  expect_identical(
    spatial_variable_expressed_spots_cpp(x@i, x@x, nrow(x)),
    unname(as.integer(reference))
  )
  expect_error(spatial_variable_expressed_spots_cpp(3L, 1, 3L), "outside")
  expect_error(
    spatial_variable_expressed_spots_cpp(NA_integer_, 1, 3L),
    "outside"
  )
  expect_error(
    spatial_variable_expressed_spots_cpp(0L, c(1, 2), 3L),
    "do not match"
  )
})

test_that("spatial feature summaries preserve backend feature order and subset", {
  x <- matrix(seq_len(35L), 5L, dimnames = list(letters[1:5], NULL))
  x <- Matrix::Matrix(x * (x %% 3L != 0L), sparse = TRUE)
  detected <- Matrix::rowSums(x != 0)
  for (index in list(seq_len(nrow(x)), c(5L, 2L, 4L))) {
    features <- rownames(x)[index]
    scores <- data.frame(feature = features, score = rev(seq_along(features)))
    result <- spatial_variable_finalize_result(scores, x, detected, "geary")
    target <- x[index, , drop = FALSE]
    expect_identical(result$feature, features)
    expect_identical(result$mean, unname(Matrix::rowMeans(target)))
    expect_identical(result$variance, unname(fast_row_vars(target)))
    expect_identical(result$n_spots, as.integer(detected[index]))
  }
})

test_that("automatic spatial maps skip unranked genes without discarding named requests", {
  result <- data.frame(
    feature = c("a", "b", "c", "d", "e"),
    score = c(0.9, 0, NA_real_, -Inf, NaN)
  )
  expect_identical(spatial_variable_plot_features(result), c("a", "b"))
  expect_identical(spatial_variable_plot_features(result, nfeatures = 1L), "a")
  expect_identical(
    spatial_variable_plot_features(result, features = c("d", "c")),
    c("d", "c")
  )
  expect_error(
    spatial_variable_plot_features(result[3:5, ]),
    "No .*features.* available"
  )
})

test_that("spatial variable feature receipts only suggest maps for ranked results", {
  skip_if_not_installed("BiocNeighbors")
  obj <- make_empty_spatial_variable_seurat()
  msg <- testthat::capture_messages(
    out <- RunSpatialVariableFeatures(
      obj,
      method = "moran",
      layer = "counts",
      coord.cols = c("x", "y"),
      k = 2L,
      min_spots = 1L,
      backend = "r",
      verbose = TRUE
    )
  )
  stored <- out@tools$SpatialVariableFeatures
  expect_true(nrow(stored$result) > 0L)
  expect_false(any(is.finite(stored$result$score)))
  plain <- cli::ansi_strip(paste(msg, collapse = "\n"))
  expect_match(plain, "Inspect returned object", fixed = TRUE)
  expect_false(grepl("SpatialVariableFeaturePlot", plain, fixed = TRUE))
  plot <- SpatialVariableFeaturePlot(
    out,
    features = stored$result$feature[1L],
    combine = FALSE
  )
  expect_named(plot, stored$result$feature[1L])
})
