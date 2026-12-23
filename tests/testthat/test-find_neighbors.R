track_neighbor_fallback <- function() {
  fallback_calls <- 0L
  fallback <- get("find_neighbors_default_seurat", asNamespace("scop"))
  testthat::local_mocked_bindings(
    find_neighbors_default_seurat = function(...) {
      fallback_calls <<- fallback_calls + 1L
      fallback(...)
    },
    .package = "scop",
    .env = parent.frame()
  )
  function() fallback_calls
}

make_native_neighbor_matrix <- function() {
  x <- rbind(
    a = c(0, 0),
    b = c(0.2, 0.1),
    c = c(4, 4),
    d = c(4.2, 4.1),
    e = c(8, 0)
  )
  storage.mode(x) <- "double"
  x
}

make_native_seurat_object <- function(seed = 71) {
  set.seed(seed)
  counts <- Matrix::rsparsematrix(80, 40, density = 0.12)
  counts@x <- abs(counts@x * 10)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  obj <- Seurat::CreateSeuratObject(counts = counts)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = 40, verbose = FALSE)
  obj <- Seurat::ScaleData(
    obj,
    features = SeuratObject::VariableFeatures(obj),
    verbose = FALSE
  )
  Seurat::RunPCA(
    obj,
    features = SeuratObject::VariableFeatures(obj),
    npcs = 10,
    verbose = FALSE
  )
}

test_that("native Annoy embedding queries match Seurat", {
  reference <- make_native_neighbor_matrix()
  query <- rbind(q1 = c(0.1, 0.1), q2 = c(4.1, 4.1))
  fallback_calls <- track_neighbor_fallback()

  out <- FindNeighbors(
    reference,
    query = query,
    k.param = 2,
    return.neighbor = TRUE,
    verbose = FALSE
  )

  expect_identical(fallback_calls(), 0L)
  expected <- seurat_reference_method(
    "FindNeighbors",
    "default",
    reference,
    query = query,
    k.param = 2,
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expect_s4_class(out, "Neighbor")
  expect_identical(out@nn.idx, expected@nn.idx)
  expect_equal(out@nn.dist, expected@nn.dist, tolerance = 1e-6)
  expect_identical(dim(out@nn.idx), c(2L, 2L))
  expect_identical(out@cell.names, rownames(query))
  expect_identical(out@alg.info$metric, "euclidean")
  expect_true(all(is.finite(out@nn.dist)))
})

test_that("cosine Neighbor distances match Seurat", {
  reference <- rbind(
    a = c(1, 0),
    b = c(0.8, 0.2),
    c = c(0, 1),
    d = c(-1, 0)
  )
  query <- rbind(q1 = c(1, 0.1), q2 = c(0.1, 1))

  actual <- FindNeighbors(
    reference,
    query = query,
    k.param = 2,
    annoy.metric = "cosine",
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expected <- seurat_reference_method(
    "FindNeighbors",
    "default",
    reference,
    query = query,
    k.param = 2,
    annoy.metric = "cosine",
    return.neighbor = TRUE,
    verbose = FALSE
  )

  expect_identical(actual@nn.idx, expected@nn.idx)
  expect_equal(actual@nn.dist, expected@nn.dist, tolerance = 1e-6)
})

test_that("native Annoy matches Seurat NN and SNN graphs", {
  x <- make_native_neighbor_matrix()
  fallback_calls <- track_neighbor_fallback()
  actual <- FindNeighbors(x, k.param = 3, verbose = FALSE)
  expected <- seurat_reference_method(
    "FindNeighbors",
    "default",
    x,
    k.param = 3,
    verbose = FALSE
  )

  expect_identical(fallback_calls(), 0L)
  expect_named(actual, c("nn", "snn"))
  expect_s4_class(actual$nn, "Graph")
  expect_s4_class(actual$snn, "Graph")
  expect_identical(as.matrix(actual$nn), as.matrix(expected$nn))
  expect_equal(
    as.matrix(actual$snn),
    as.matrix(expected$snn),
    tolerance = 1e-12
  )
})

test_that("native RANN embedding flow matches Seurat exact neighbors", {
  x <- make_native_neighbor_matrix()
  testthat::local_mocked_bindings(
    find_neighbors_default_seurat = function(...) {
      stop("RANN embedding unexpectedly fell back to Seurat")
    },
    .package = "scop"
  )
  actual <- FindNeighbors(x, k.param = 3, nn.method = "rann", verbose = FALSE)
  expected <- seurat_reference_method(
    "FindNeighbors",
    "default",
    x,
    k.param = 3,
    nn.method = "rann",
    verbose = FALSE
  )

  expect_identical(as.matrix(actual$nn), as.matrix(expected$nn))
  expect_equal(
    as.matrix(actual$snn),
    as.matrix(expected$snn),
    tolerance = 1e-12
  )
})

test_that("precomputed distance matrices use the native graph flow", {
  x <- make_native_neighbor_matrix()
  distance <- as.matrix(stats::dist(x))
  testthat::local_mocked_bindings(
    find_neighbors_default_seurat = function(...) {
      stop("distance matrix unexpectedly fell back to Seurat")
    },
    .package = "scop"
  )

  actual <- FindNeighbors(
    distance,
    distance.matrix = TRUE,
    k.param = 3,
    verbose = FALSE
  )
  expected <- seurat_reference_method(
    "FindNeighbors",
    "default",
    distance,
    distance.matrix = TRUE,
    k.param = 3,
    verbose = FALSE
  )

  expect_identical(as.matrix(actual$nn), as.matrix(expected$nn))
  expect_equal(
    as.matrix(actual$snn),
    as.matrix(expected$snn),
    tolerance = 1e-12
  )
})

test_that("cosine Annoy runs natively while cache.index delegates to Seurat", {
  x <- make_native_neighbor_matrix()
  fallback_calls <- track_neighbor_fallback()

  # Some testthat versions evaluate expect_s4_class's expression twice.
  # Materialize each call so the strict dispatch count measures our methods.
  cosine <- FindNeighbors(
    x,
    k.param = 2,
    annoy.metric = "cosine",
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expect_identical(fallback_calls(), 0L)
  cached <- FindNeighbors(
    x,
    k.param = 2,
    cache.index = TRUE,
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expect_s4_class(cosine, "Neighbor")
  expect_s4_class(cached, "Neighbor")
  expect_identical(fallback_calls(), 1L)
})

test_that("Seurat method stores a native Neighbor result for RANN", {
  obj <- make_native_seurat_object()
  fallback_calls <- 0L
  testthat::local_mocked_bindings(
    find_neighbors_default_seurat = function(...) {
      fallback_calls <<- fallback_calls + 1L
      stop("Seurat embedding Neighbor unexpectedly fell back")
    },
    .package = "scop"
  )

  out <- FindNeighbors(
    obj,
    reduction = "pca",
    dims = 1:10,
    k.param = 10,
    nn.method = "rann",
    return.neighbor = TRUE,
    verbose = FALSE
  )

  expect_identical(fallback_calls, 0L)
  expect_true("RNA.nn" %in% names(out@neighbors))
  expect_s4_class(out@neighbors$RNA.nn, "Neighbor")
})

test_that("dist and Assay inputs retain the complete Seurat workflow", {
  x <- make_native_neighbor_matrix()
  dist_out <- FindNeighbors(stats::dist(x), k.param = 3, verbose = FALSE)
  expect_named(dist_out, c("nn", "snn"))

  obj <- make_native_seurat_object()
  assay_out <- FindNeighbors(
    obj[["RNA"]],
    features = SeuratObject::VariableFeatures(obj),
    k.param = 5,
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expect_s4_class(assay_out, "Neighbor")
})

test_that("neighbor warnings remain catchable and status messages follow verbose", {
  find_neighbors_default <- get("FindNeighbors.default", asNamespace("scop"))
  expect_warning(
    suppressMessages(find_neighbors_default(
      make_native_neighbor_matrix(),
      k.param = 20,
      compute.SNN = FALSE,
      verbose = FALSE
    )),
    "k.param set larger",
    class = "warning"
  )

  object <- make_native_seurat_object()
  capture_messages <- function(verbose) {
    messages <- character()
    suppressWarnings(withCallingHandlers(
      FindNeighbors(
        object,
        reduction = "pca",
        dims = 1:3,
        k.param = 2,
        compute.SNN = FALSE,
        verbose = verbose
      ),
      message = function(condition) {
        messages <<- c(messages, conditionMessage(condition))
        invokeRestart("muffleMessage")
      }
    ))
    messages
  }

  message_text <- "Only one graph name supplied, storing nearest-neighbor graph only"
  expect_false(any(grepl(message_text, capture_messages(FALSE), fixed = TRUE)))
  expect_true(any(grepl(message_text, capture_messages(TRUE), fixed = TRUE)))
})

test_that("build_nn_snn_cpp safely handles duplicate and NA neighbor indices", {
  idx <- matrix(
    c(
      1L,
      2L,
      2L,
      2L,
      1L,
      NA_integer_,
      3L,
      3L,
      1L
    ),
    nrow = 3L,
    byrow = TRUE
  )
  res <- build_nn_snn_cpp(idx, prune_snn = 0.0, compute_snn = TRUE)
  expect_s4_class(res$nn, "dgCMatrix")
  expect_s4_class(res$snn, "dgCMatrix")
  expect_identical(res$nn@p, c(0L, 3L, 5L, 6L))
  expect_identical(res$nn@i, c(0L, 1L, 2L, 0L, 1L, 2L))
  expect_true(all(is.finite(res$snn@x)))
  expect_true(all(res$snn@x >= 0 & res$snn@x <= 1))
})

test_that("FindNeighbors search_k controls Annoy recall and SNN graphs", {
  skip_if_not_installed("RcppAnnoy")
  set.seed(86L)
  n <- 300L
  d <- 15L
  k <- 15L
  emb <- matrix(
    stats::rnorm(n * d),
    nrow = n,
    ncol = d,
    dimnames = list(paste0("C", seq_len(n)), paste0("PC_", seq_len(d)))
  )
  exact_nn <- FindNeighbors(
    emb,
    k.param = k,
    nn.method = "rann",
    return.neighbor = TRUE,
    cores = 1L,
    verbose = FALSE
  )
  exact_idx <- SeuratObject::Indices(exact_nn)

  low_nn <- FindNeighbors(
    emb,
    k.param = k,
    nn.method = "annoy",
    n.trees = 10L,
    search_k = 150L,
    return.neighbor = TRUE,
    cores = 1L,
    verbose = FALSE
  )
  high_nn <- FindNeighbors(
    emb,
    k.param = k,
    nn.method = "annoy",
    n.trees = 10L,
    search_k = 3000L,
    return.neighbor = TRUE,
    cores = 1L,
    verbose = FALSE
  )
  expect_identical(low_nn@alg.info$search_k, 150L)
  expect_identical(high_nn@alg.info$search_k, 3000L)

  recall_stats <- function(approx_idx) {
    rec <- vapply(
      seq_len(n),
      function(i) mean(approx_idx[i, ] %in% exact_idx[i, ]),
      numeric(1)
    )
    c(mean = mean(rec), p05 = unname(stats::quantile(rec, 0.05)))
  }
  r_low <- recall_stats(SeuratObject::Indices(low_nn))
  r_high <- recall_stats(SeuratObject::Indices(high_nn))
  expect_gt(r_high[["mean"]], r_low[["mean"]])
  expect_gte(r_high[["p05"]], r_low[["p05"]])
  expect_gt(r_high[["mean"]], 0.98)

  # Verify Graph output & cosine metric conversion
  graphs <- FindNeighbors(
    emb,
    k.param = k,
    nn.method = "annoy",
    n.trees = 10L,
    search_k = 500L,
    compute.SNN = TRUE,
    verbose = FALSE
  )
  expect_true(inherits(graphs$nn, "Graph"))
  expect_true(inherits(graphs$snn, "Graph"))
  expect_identical(dim(graphs$nn), c(n, n))

  cos_nn <- FindNeighbors(
    emb,
    k.param = 10L,
    nn.method = "annoy",
    annoy.metric = "cosine",
    n.trees = 10L,
    search_k = 500L,
    return.neighbor = TRUE,
    verbose = FALSE
  )
  expect_identical(cos_nn@alg.info$metric, "cosine")
  distances <- SeuratObject::Distances(cos_nn)
  expect_true(all(distances >= 0))
  unit <- emb / sqrt(rowSums(emb^2))
  indices <- SeuratObject::Indices(cos_nn)
  expected <- vapply(
    seq_len(ncol(indices)),
    function(j) {
      1 - rowSums(unit * unit[indices[, j], , drop = FALSE])
    },
    numeric(nrow(unit))
  )
  expect_equal(unname(distances), unname(expected), tolerance = 1e-6)
})
