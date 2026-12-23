test_that("Milo C++ neighborhood kernels count undirected one-hop samples", {
  knn_idx <- matrix(
    as.integer(c(
      2,
      3,
      1,
      3,
      1,
      2,
      5,
      3,
      4,
      3
    )),
    nrow = 5,
    byrow = TRUE
  )
  out <- milo_nhood_counts_cpp(
    knn_idx = knn_idx,
    sampled_vertices = as.integer(c(1, 4)),
    sample_id = as.integer(c(1, 1, 2, 2, 1)),
    n_samples = 2L,
    k_dist = rep(1, 5)
  )

  expect_equal(
    out$counts,
    matrix(as.integer(c(2, 1, 1, 2)), nrow = 2, byrow = TRUE)
  )
  expect_equal(out$nhood_size, as.integer(c(3, 3)))
  expect_equal(out$sampled_vertices, as.integer(c(1, 4)))

  repeated <- cbind(knn_idx[, 2:1], knn_idx, seq_len(5L), 6L, NA_integer_)
  duplicate <- milo_nhood_counts_cpp(
    repeated,
    c(4L, 1L, 4L),
    c(1L, 1L, 2L, 2L, 1L),
    2L,
    rep(1, 5)
  )
  expect_identical(duplicate$counts, out$counts[c(2L, 1L, 2L), , drop = FALSE])
  expect_identical(
    duplicate$members,
    list(c(3L, 4L, 5L), c(1L, 2L, 3L), c(3L, 4L, 5L))
  )
  expect_error(
    milo_nhood_counts_cpp(knn_idx, NA_integer_, rep(1L, 5), 2L, rep(1, 5)),
    "1-based cell indices"
  )
})

test_that("Milo weighted FDR preserves NA p-values and monotone adjustment", {
  out <- milo_weighted_fdr_cpp(
    pvalues = c(0.01, 0.20, NA, 0.03),
    weights = c(1, 2, 1, 1)
  )

  expect_equal(is.na(out), c(FALSE, FALSE, TRUE, FALSE))
  expect_equal(out[c(1, 2, 4)], c(0.04, 0.20, 0.06), tolerance = 1e-12)
})

test_that("RunMilo exposes r and cpp backend choices", {
  expect_equal(eval(formals(RunMilo)$backend), c("r", "cpp"))
})

test_that("Milo uses full-reduction distances for spatial FDR without changing neighborhoods", {
  for (pkg in c("edgeR", "limma", "BiocNeighbors")) {
    testthat::skip_if_not_installed(pkg)
  }

  set.seed(581)
  n <- 240L
  cells <- paste0("cell", seq_len(n))
  counts <- Matrix::Matrix(
    matrix(1, 3L, n, dimnames = list(paste0("gene", 1:3), cells)),
    sparse = TRUE
  )
  srt <- SeuratObject::CreateSeuratObject(counts)
  srt$sample <- rep(paste0("sample", 1:8), length.out = n)
  srt$condition <- rep(rep(c("A", "B"), each = 4L), length.out = n)
  srt$type <- "alpha"
  coords <- matrix(
    stats::rnorm(n * 3L),
    nrow = n,
    dimnames = list(cells, paste0("PC_", 1:3))
  )
  run <- function(coords, comparisons = matrix(c("A", "B"), nrow = 1L)) {
    object <- srt
    object[["pca"]] <- SeuratObject::CreateDimReducObject(
      embeddings = coords,
      key = "PC_",
      assay = "RNA"
    )
    run_milo_da_cpp(
      object,
      "type",
      "condition",
      "sample",
      comparisons_condition = comparisons,
      milo_k = 12L,
      milo_d = 2L,
      reduction = "pca",
      seed = 581L,
      verbose = FALSE
    )
  }

  full <- run(coords)
  cut <- run(coords[, 1:2, drop = FALSE])
  attr_full <- full$graph_data$.metadata
  attr_cut <- cut$graph_data$.metadata
  fields <- setdiff(names(attr_full), "k_distance")
  expect_identical(attr_full[fields], attr_cut[fields])
  expect_identical(full$results$A_vs_B$PValue, cut$results$A_vs_B$PValue)

  expected <- BiocNeighbors::findKNN(
    coords,
    k = 12L,
    subset = attr_full$sampled_vertices,
    get.index = FALSE
  )$distance[, 12L]
  expect_equal(attr_full$k_distance, expected)
  expect_equal(
    full$results$A_vs_B$SpatialFDR,
    milo_weighted_fdr_cpp(full$results$A_vs_B$PValue, 1 / expected)
  )

  reverse <- run(coords, matrix(c("B", "A"), nrow = 1L))
  state <- .Random.seed
  both <- run(coords, rbind(c("A", "B"), c("B", "A")))
  expect_identical(both$results, c(full$results, reverse$results))
  expect_identical(both$graph_data$.metadata, attr_full)
  expect_identical(.Random.seed, state)
})

test_that("Milo refinement preserves augmented-search ordering for tied cells", {
  testthat::skip_if_not_installed("BiocNeighbors")

  set.seed(581)
  coords <- matrix(stats::rnorm(150), ncol = 3L)
  coords <- rbind(coords, coords)
  coords[51:60, 3L] <- coords[51:60, 3L] + 16 * .Machine$double.eps
  seeds <- c(1:10, 51:60)
  param <- BiocNeighbors::KmknnParam()
  index <- BiocNeighbors::buildIndex(coords, BNPARAM = param)
  neighbors <- BiocNeighbors::findKNN(index, k = 5L)$index[
    seeds,
    ,
    drop = FALSE
  ]
  medians <- milo_neighborhood_medians_cpp(coords, neighbors)
  n <- nrow(medians)
  legacy <- BiocNeighbors::findKNN(
    rbind(medians, coords),
    k = n + 1L,
    subset = seq_len(n),
    get.distance = FALSE,
    BNPARAM = param
  )$index
  expected <- apply(legacy, 1L, function(row) row[row > n][1L] - n)
  state <- .Random.seed
  expect_identical(
    milo_refined_vertices(coords, neighbors, index, param),
    expected
  )
  expect_identical(.Random.seed, state)
})

test_that("Milo metadata preserves sparse membership order and empty neighborhoods", {
  testthat::skip_if_not_installed("miloR")
  cells <- paste0("c", seq_len(6L))
  counts <- Matrix::sparseMatrix(
    i = 1L,
    j = 1L,
    x = 1,
    dims = c(1L, 6L),
    dimnames = list("gene", cells)
  )
  x <- miloR::Milo(SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts)
  ))
  incidence <- Matrix::sparseMatrix(
    i = c(1L, 4L, 6L, 3L),
    j = c(1L, 1L, 1L, 3L),
    x = c(1, 0, NA_real_, 1),
    dims = c(6L, 3L)
  )
  for (matrix in list(incidence, Matrix::t(incidence))) {
    miloR::nhoods(x) <- matrix
    result <- extract_milo_r_neighborhood_metadata(x)
    expect_identical(
      result$members,
      list(nhood_1 = "c1", nhood_2 = character(0), nhood_3 = "c3")
    )
    expect_identical(result$cell_names, cells)
  }
})

test_that("Milo reuses the exact neighborhood distance index", {
  skip_if_not_installed("miloR")
  skip_if(as.character(utils::packageVersion("miloR")) != "2.10.0")
  fit <- get_namespace_fun("miloR", "testNhoods")
  original <- get_namespace_fun("miloR", "graphSpatialFDR")
  scoped <- environment(milo_scope_fdr(fit))$graphSpatialFDR
  coords <- cbind(sin(seq_len(80L)), cos(seq_len(80L)), seq_len(80L) / 80)
  args <- list(
    x.nhoods = NULL,
    graph = NULL,
    pvalues = c(.04, .3, NA, .2),
    k = 5L,
    reduced.dimensions = coords,
    indices = c(10L, 1L, 40L, 10L)
  )
  expect_identical(do.call(scoped, args), do.call(original, args))
  args$reduced.dimensions <- coords[nrow(coords):1L, , drop = FALSE]
  expect_identical(do.call(scoped, args), do.call(original, args))
  expect_identical(environment(original), environment(fit))
})
