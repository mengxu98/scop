test_that("disk validation and grouped counts respect signed values and view order", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 3),
    j = c(1, 2, 3, 4),
    x = c(3, 2, 1, 4),
    dimnames = list(letters[1:3], LETTERS[1:4])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 2L)
  j <- c(4L, 2L, 4L, 1L, 3L)
  groups <- c("z", "a", "z", "a", "c")
  expect_identical(
    metacell_aggregate_counts(d[, j], groups),
    metacell_aggregate_counts(x[, j], groups)
  )
  expect_identical(matrix_value_issue(d, 0), 0L)
  x[2, 2] <- 1.25
  v <- thismatrix::write_disk_matrix(x, tempfile())
  expect_identical(matrix_value_issue(v, 0), 1L)
  x[1, 3] <- -1
  v <- thismatrix::write_disk_matrix(x, tempfile())
  expect_identical(matrix_value_issue(v, 0), 2L)
  expect_error(
    spatialcellchat_validate_expression(v, colnames(v)),
    "non-negative"
  )
  expect_true(scenic_has_expression(v))
  expect_false(scenic_has_expression(v[2:3, c(1, 3), drop = FALSE]))
})

test_that("disk adapters preserve selected expression, projections and module controls", {
  skip_if_not_installed("thismatrix")
  set.seed(431)
  x <- Matrix::rsparsematrix(200, 64, .4, rand.x = function(n) {
    sample(1:19, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:200), paste0("c", 1:64))
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 7L)
  auc <- function(z) {
    CellScoring(
      z,
      features = list(A = rownames(x)[1:16], B = rownames(x)[18:32]),
      method = "AUCell",
      backend = "cpp",
      chunk_size = 11L,
      cores = 2L
    )$scores
  }
  expect_identical(auc(d), auc(x))
  make <- function(mat) {
    s <- SeuratObject::CreateSeuratObject(mat)
    s$grp <- rep(letters[1:4], 16)
    s
  }
  s <- make(d)
  m <- make(x)
  expect_s4_class(
    scenic_get_expression_matrix(s, "RNA", "counts"),
    "DiskMatrix"
  )
  expect_identical(
    rownames(augur_select_variance(d, 1)),
    rownames(augur_select_variance(x, 1))
  )
  lr <- data.frame(ligand = c("g3", "g2"), receptor = c("g7", "g9"))
  expect_identical(
    benchmark_expression_support(s, "grp", lr),
    benchmark_expression_support(m, "grp", lr)
  )
  score <- function(z) {
    out <- AddModuleScore2(
      z,
      list(c("g2", "g4"), c("g8", "g5")),
      layer = "counts",
      nbin = 4,
      ctrl = 3,
      name = "S",
      verbose = FALSE
    )
    out[[]][, c("S1", "S2")]
  }
  expect_identical(score(s), score(m))
  local_mocked_bindings(disk_chunk_width = function(x) 9L, .package = "scop")
  for (standardize in c(TRUE, FALSE)) {
    fit <- function(v) RunCCA.default(v[, 1:32], v[, 33:64], standardize, 5)
    expect_equal(fit(d), fit(x), tolerance = 1e-12)
  }
})

test_that("signed views retain detection thresholds, variances and AUCell ties", {
  skip_if_not_installed("thismatrix")
  set.seed(1)
  x <- Matrix::rsparsematrix(120, 43, .4, rand.x = function(n) {
    sample(0:4, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:120), paste0("c", 1:43))
  x[1, ] <- 2
  x[5, 2] <- -1
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 5L)
  expect_identical(scmf_auc_threshold(d), scmf_auc_threshold(x))
  expect_identical(disk_feature_variances(d), disk_feature_variances(x))
  expect_identical(
    rownames(disk_variable_features(d, 1:8)),
    rownames(disk_variable_features(x, 1:8))
  )
  local_mocked_bindings(disk_chunk_width = function(x) 8L, .package = "scop")
  for (tie in c("hash", "first", "numpy")) {
    score <- function(z) {
      run_aucell_scores(
        z,
        list(A = rownames(x)[1:10], B = rownames(x)[31:40]),
        strategy = "topk",
        algorithm = "ctxcore",
        seed = 2L,
        tie_method = tie,
        auc_threshold = .15,
        normalize_by_signature_max = TRUE,
        cores = 1L
      )
    }
    expect_identical(score(d), score(x))
  }
})

test_that("CSS projection scores disk blocks with the complete reference profiles", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("simspec")
  set.seed(12)
  x <- Matrix::rsparsematrix(104, 17, .5, rand.x = function(n) {
    sample(1:8, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:104), paste0("c", 1:17))
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 3L)
  query <- SeuratObject::CreateSeuratObject(d)
  SeuratObject::LayerData(
    query,
    layer = "data"
  ) <- thismatrix::normalize_disk_matrix(d)
  reference <- query
  make_reduction <- function(key) {
    embeddings <- matrix(
      seq_len(34),
      ncol = 2L,
      dimnames = list(colnames(x), paste0(key, 1:2))
    )
    SeuratObject::CreateDimReducObject(embeddings, assay = "RNA", key = key)
  }
  reference[["css"]] <- make_reduction("CSS_")
  reference[["umap"]] <- make_reduction("UMAP_")
  profiles <- matrix(
    stats::rnorm(240),
    80,
    dimnames = list(rownames(x)[80:1], paste0("p", 1:3))
  )
  local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    RunKNNMap = function(srt_query, ...) srt_query,
    disk_chunk_width = function(x) 4L,
    .package = "scop"
  )
  v <- methods::as(GetAssayData5(query, layer = "data"), "dgCMatrix")
  for (type in c("corr_raw", "corr_ztransform")) {
    model <- list(
      model = list(
        spectrum_type = type,
        profiles = list(A = profiles, B = profiles[, 3:1]),
        args = c(corr_method = "pearson")
      )
    )
    reference[["css"]]@misc$model <- model
    expected <- simspec::css_project(v, model)
    out <- RunCSSMap(
      query,
      reference,
      ref_css = "css",
      ref_umap = "umap",
      projection_method = "knn",
      verbose = FALSE
    )
    actual <- SeuratObject::Embeddings(out, "css_proj")
    expect_identical(rownames(actual), colnames(x))
    expect_equal(unname(actual), unname(expected), tolerance = 1e-12)
  }
})

test_that("column blocks preserve row variance and order under cancellation", {
  skip_if_not_installed("thismatrix")
  n <- 2100L
  j <- seq_len(n)
  x <- Matrix::sparseMatrix(
    i = rep(1:3, each = n),
    j = rep(j, 3L),
    x = c(1e10 + j %% 3L, j / 7, rep(1, n)),
    dims = c(n, n),
    dimnames = list(paste0("g", j), paste0("c", j))
  )
  d <- thismatrix::write_disk_matrix(
    x,
    tempfile(),
    dtype = "float64",
    block_cols = 79L
  )
  cols <- c(rev(j), 3L, 3L)
  for (unbiased in c(TRUE, FALSE)) {
    actual <- disk_feature_variances(d[, cols], unbiased)
    expected <- thisutils::fast_row_vars(x[, cols], unbiased)
    expect_true(identical(actual, expected, num.eq = FALSE))
    expect_identical(order(actual), order(expected))
  }
  expect_warning(
    disk_backend_notice(d, "test", TRUE),
    "Dense payload 33.65 MiB"
  )
  expect_warning(
    disk_backend_notice(d[, cols], "test"),
    "Sparse payload at most"
  )
})

test_that("CytoSPACE preserves sampled duplicates and random state across blocks", {
  skip_if_not_installed("thismatrix")
  j <- seq_len(4100L)
  x <- Matrix::sparseMatrix(
    i = rep(1:2, each = length(j)),
    j = rep(j, 2L),
    x = rep(c(3, 8), length(j)),
    dimnames = list(c("a", "b"), paste0("c", j))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 127L)
  labels <- stats::setNames(ifelse(j == 4100L, "B", "A"), colnames(d))
  for (limit in c(4, 0)) {
    run <- function(y) {
      cytospace_sample_reference_cells(
        y,
        labels,
        c("A", "B"),
        c(A = 10L, B = 3L),
        limit,
        17
      )
    }
    expected <- run(as.matrix(x))
    after <- runif(5)
    actual <- run(d)
    expect_identical(runif(5), after)
    expect_identical(actual, expected)
  }
})

test_that("selected spatial and correlation panels align reordered disk views", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 1),
    j = 1:4,
    x = c(2, 4, 5, 1),
    dimnames = list(letters[1:3], LETTERS[1:4])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 2L)
  genes <- c("c", "a")
  expect_identical(
    resolve_gene_expression_matrix(d, features = genes),
    resolve_gene_expression_matrix(x, features = genes)
  )
  panel <- function(mat) {
    obj <- SeuratObject::CreateSeuratObject(mat)
    obj$col <- c(1, 1, 2, 2)
    obj$row <- c(1, 2, 1, 2)
    obj$group <- c("A", "B", "B", "A")
    spatial_neighborhood_input(
      obj,
      "group",
      layer = "counts",
      features = genes
    )$cells
  }
  expected <- panel(x)
  expect_identical(panel(d), expected)
  expect_identical(expected$a, as.numeric(x["a", expected$cell]))
})
