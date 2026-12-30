test_that("batched spatial statistics retain global corrections and permutation order", {
  withr::local_seed(712)
  x <- matrix(
    sample(-2:4, 31 * 16, TRUE),
    31L,
    dimnames = list(paste0("g", 1:31), paste0("s", 1:16))
  )
  x <- thisutils::as_dgc_matrix(x)
  disk <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "m"),
    dtype = "float64"
  )
  testthat::local_mocked_bindings(
    spatial_stat_blocks = function(expr, sparse = FALSE) {
      disk_analysis_blocks(nrow(expr), ncol(expr), cap = 7L)
    },
    .package = "scop"
  )
  edges <- data.frame(from = 1:16, to = c(2:16, 1L))
  for (method in c("moran", "geary")) {
    for (backend in c("cpp", "r")) {
      run <- function(mat) {
        set.seed(991)
        out <- spatial_variable_run_knn(mat, edges, method, 19L, backend, 1L)
        list(out[, 1:5], .Random.seed)
      }
      expect_identical(
        run(disk),
        run(if (backend == "cpp") x else as.matrix(x))
      )
    }
  }
})

test_that("streaming smoothclust PCA preserves loadings and dropped features", {
  withr::local_seed(498)
  x <- matrix(
    rnorm(550 * 21),
    550L,
    dimnames = list(paste0("g", 1:550), paste0("s", 1:21))
  )
  x[c(1L, 411L), ] <- 1
  for (center in c(TRUE, FALSE)) {
    for (scale in c(TRUE, FALSE)) {
      ref <- stats::prcomp(
        t(x[-c(1, 411), ]),
        center = center,
        scale. = scale,
        rank. = 8L
      )
      out <- smoothclust_run_pca(x, 8L, center, scale, FALSE)
      expect_identical(out$embedding, ref$x)
      expect_identical(out$rotation, ref$rotation)
      expect_identical(out$center, ref$center)
      expect_identical(out$scale, ref$scale)
      expect_identical(out$sdev, ref$sdev[1:8])
    }
  }
})

test_that("all-predictor GENIE3 matches both official tree methods and target order", {
  skip_if_not_installed("GENIE3")
  withr::local_seed(171)
  x <- matrix(
    sample(0:4, 30 * 24, TRUE),
    30L,
    dimnames = list(paste0("g", 1:30), paste0("s", 1:24))
  )
  disk <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "d")
  )
  for (model in c("RF", "ET")) {
    run <- function(mat) {
      set.seed(871)
      z <- RunGENIE3(
        mat,
        targets = rownames(x)[30:6],
        treeMethod = model,
        max_edges_per_target = 5L,
        nTrees = 4L,
        verbose = FALSE
      )
      list(z, .Random.seed)
    }
    expect_identical(run(disk), run(x))
  }
})

test_that("external spatial blocks preserve spot support, global adjustment and tied ranks", {
  x <- matrix(
    0,
    1025L,
    5L,
    dimnames = list(paste0("g", 1:1025), paste0("p", 1:5))
  )
  x[1:1024, 1:3] <- 2
  x[1025, 4] <- 1
  disk <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "s")
  )
  prob <- stats::setNames(seq_len(nrow(x)) / 3000, rownames(x))
  testthat::local_mocked_bindings(
    spatial_variable_run_sparkx = function(expr, coords, ...) {
      expect_s4_class(expr, "dgCMatrix")
      expect_identical(
        unname(Matrix::colSums(expr) > 0),
        c(rep(TRUE, 4), FALSE)
      )
      data.frame(
        feature = rownames(expr),
        p_value = unname(prob[rownames(expr)])
      )
    },
    spatial_variable_run_nnsvg = function(expr, coords, assay, ...) {
      expect_true(is.matrix(expr) && nrow(expr) <= 400L)
      data.frame(
        feature = rownames(expr),
        p_value = unname(prob[rownames(expr)]),
        statistic = expr[, 1],
        draw = runif(1)
      )
    },
    .package = "scop"
  )
  withr::local_seed(41)
  for (m in c("SPARKX", "nnSVG")) {
    out <- spatial_variable_external_blocks(
      disk,
      NULL,
      m,
      NULL,
      400 * 5 * 8 / 1024^3,
      41
    )
    expect_identical(out$feature, rownames(x))
    expect_identical(out$mean, unname(rowMeans(x)))
    expect_identical(
      out$q_value,
      unname(p.adjust(prob, if (m == "SPARKX") "BY" else "BH"))
    )
    if (m == "nnSVG") {
      expect_length(unique(out$draw), 1L)
      expect_identical(out$rank, unname(rank(-x[, 1])))
    }
  }
})

test_that("sparse spatial product preserves weighted column orientation", {
  x <- thisutils::as_dgc_matrix(matrix(c(1, 0, 2, 3, 0, -1), 2L))
  w <- thisutils::as_dgc_matrix(matrix(c(1, 0, 0, 0.25, 0.75, 0, 0, 0, 1), 3L))
  f <- Rcpp::Module("scop_native", PACKAGE = "scop")$smooth_product
  expect_identical(f(x, w), unname(as.matrix(x %*% w)))
})

test_that("gradient permutations and MISTy column order are independent of block boundaries", {
  withr::local_seed(197)
  x <- matrix(
    sample(0:4, 25 * 24, TRUE),
    25L,
    dimnames = list(paste0("gene ", 1:25), paste0("spot", 1:24))
  )
  x[4, ] <- 0
  disk <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "g")
  )
  testthat::local_mocked_bindings(
    disk_feature_blocks = function(x) {
      disk_analysis_blocks(nrow(x), ncol(x), cap = 6L)
    },
    .package = "scop"
  )
  coords <- cbind(1:24, 0)
  path <- coords[c(1, 24), ]
  ref <- spatial_gradient_screening_cpp(
    thisutils::as_dgc_matrix(x),
    coords,
    rep(FALSE, 24),
    path,
    rownames(x),
    "trajectory",
    5L,
    23L,
    17L,
    3L
  )
  expect_identical(
    sgf_screen_blocks(
      disk,
      coords,
      rep(FALSE, 24),
      path,
      "trajectory",
      5L,
      23L,
      17L,
      3L
    ),
    ref
  )
  expect_identical(
    mistyr_expression_frame(disk),
    as.data.frame(t(x * 1.0), check.names = FALSE)
  )
})
