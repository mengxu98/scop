test_that("temporal coupling percentiles preserve stitching and within-time mass", {
  plan <- matrix(c(.2, .1, .8, .9), 2L)
  within <- methods::as(
    Matrix::Matrix(matrix(c(0, 1, 1, 0), 2L), sparse = TRUE),
    "generalMatrix"
  )
  out <- cellrank_temporal_transition_cpp(
    list(plan),
    list(c(3L, 1L), c(2L, 4L)),
    4L,
    list(within, NULL),
    c(.2, 0),
    TRUE,
    "percentile",
    50
  )
  expect_equal(out[3L, ], c(.2, 0, 0, .8))
  expect_equal(out[1L, ], c(0, 0, .2, .8))
  expect_equal(out[2L, ], c(0, .5, 0, .5))
  expect_equal(rowSums(out), rep(1, 4L))
})

test_that("moscot Sinkhorn respects the two transport marginals", {
  cost <- matrix(c(.1, .3, .8, .2, 1, .4), 2L)
  a <- c(.35, .65)
  b <- c(.2, .3, .5)
  fit <- moscot_sinkhorn_cpp(cost, a, b, tau_a = 1, threshold = 1e-10)
  expect_true(fit$converged)
  expect_equal(rowSums(fit$plan), a, tolerance = 1e-9)
  expect_equal(colSums(fit$plan), b, tolerance = 1e-9)
  reversed <- moscot_sinkhorn_cpp(
    cost[2:1, 3:1],
    rev(a),
    rev(b),
    tau_a = 1,
    threshold = 1e-10
  )
  expect_equal(fit$plan, reversed$plan[2:1, 3:1], tolerance = 1e-9)
  full <- moscot_sinkhorn_cpp(
    cost,
    a,
    b,
    max_iterations = 22L,
    inner_iterations = 5L,
    threshold = 1e-20
  )
  expect_false(full$converged)
  expect_identical(full$iterations, 25L)
  kernel <- moscot_sinkhorn_cpp(cost, a, b, lse_mode = FALSE)
  expect_equal(
    kernel$plan,
    moscot_sinkhorn_cpp(cost, a, b)$plan,
    tolerance = 1e-10
  )
})

test_that("native moscot keeps cell order and does not dispatch to Python", {
  counts <- methods::as(
    Matrix::Matrix(matrix(c(3, 2, 4, 7, 6, 9, 2, 4, 8, 6, 1, 4), 2L)),
    "generalMatrix"
  )
  dimnames(counts) <- list(paste0("g", 1:2), paste0("c", 1:6))
  srt <- Seurat::CreateSeuratObject(
    counts = methods::as(counts, "CsparseMatrix")
  )
  srt$time <- factor(
    rep(c("later", "earlier", "middle"), 2L),
    c("later", "earlier", "middle")
  )
  srt$cluster <- factor(rep(c("a", "b"), each = 3L))
  embedding <- cbind(UMAP_1 = 1:6, UMAP_2 = seq_len(6)^2)
  rownames(embedding) <- colnames(srt)
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = "RNA"
  )

  fail_python <- function(...) stop("Python dispatch called")
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = fail_python,
    check_python = fail_python,
    import_bundled_python = fail_python
  )
  run <- function(
    moscot_args = list(),
    backward = FALSE,
    self_transitions = "all",
    conn_kwargs = list()
  ) {
    suppressWarnings(RunCellRank(
      srt,
      assay_x = "RNA",
      layer_x = "counts",
      kernel_type = "moscot",
      backend = "cpp",
      group.by = "cluster",
      time_field = "time",
      time_values = c(earlier = 2, middle = 5.5, later = 11),
      moscot_args = moscot_args,
      realtime_args = list(
        transition = list(
          self_transitions = self_transitions,
          conn_kwargs = conn_kwargs
        )
      ),
      backward = backward,
      n_macrostates = 2L,
      n_cells_terminal = 1L,
      compute_lineage_drivers = FALSE,
      show_plot = FALSE,
      verbose = FALSE
    ))
  }
  out <- run()
  tool <- out@tools$CellRank
  tran <- as.matrix(tool$transition_matrix)
  expect_identical(tool$backend, "cpp")
  expect_identical(rownames(tran), colnames(srt))
  expect_identical(colnames(tran), colnames(srt))
  expect_identical(tool$temporal$time_values, c(2, 5.5, 11))
  expect_identical(
    vapply(tool$temporal$pair_shapes, `[[`, "", "pair"),
    c("(2.0, 5.5)", "(5.5, 11.0)")
  )
  expect_true(is.ordered(out@meta.data$cellrank_moscot_time))
  expect_equal(rowSums(tran), stats::setNames(rep(1, 6), colnames(srt)))
  time <- as.numeric(as.character(out$cellrank_moscot_time))
  expect_true(all(tran[outer(time, time, ">")] == 0))
  expect_equal(
    unname(rowSums(tran[time < 11, time == 11 | time == 5.5, drop = FALSE])[
      time[time < 11] == 2
    ]),
    rep(.8, 2)
  )
  expect_true(all(
    diag(as.matrix(
      run(self_transitions = "diagonal")@tools$CellRank$transition_matrix
    ))[time == 11] ==
      1
  ))
  expect_error(
    run(list(solve = list(rank = 3L))),
    "Unsupported C[+][+] moscot option"
  )
  expect_error(
    run(list(growth = list(proliferation_genes = "human"))),
    "Unsupported.*growth.*option"
  )
  expect_error(
    run(list(growth = list(gene_set_proliferation = "human"))),
    "No valid moscot growth genes"
  )
  expect_error(run(backward = TRUE), "forward-only")
  expect_error(
    run(conn_kwargs = list(metric = "cosine")),
    "Unsupported C[+][+] moscot option"
  )
  expect_equal(
    as.matrix(
      run(conn_kwargs = list(n_neighbors = 2L))@tools$CellRank$transition_matrix
    ),
    tran
  )
})

test_that("moscot log-space transport recovers columns whose kernels underflow", {
  a <- c(.35, .65)
  b <- c(.2, .3, .5)
  cost <- matrix(rep(c(0, 60, 120), each = 2L), nrow = 2L)
  fit <- moscot_sinkhorn_cpp(cost, a, b, tau_a = 1, threshold = 1e-10)
  expect_true(fit$converged)
  expect_equal(fit$plan, tcrossprod(a, b), tolerance = 1e-10)
  expect_equal(colSums(fit$plan), b, tolerance = 1e-10)
})

test_that("moscot diagnostic cadence does not change fixed-iteration transport", {
  cost <- matrix(c(0, .7, 2, 1.5, .2, .4, 1.1, .9, .3, 2.2, .5, .2), 3L)
  a <- c(.2, .3, .5)
  b <- c(.4, .1, .3, .2)
  for (parallel in c(FALSE, TRUE)) {
    for (lse in c(FALSE, TRUE)) {
      for (tau_a in c(.95, 1)) {
        fit <- function(n) {
          moscot_sinkhorn_cpp(
            cost,
            a,
            b,
            tau_a = tau_a,
            min_iterations = 50L,
            max_iterations = 50L,
            inner_iterations = n,
            lse_mode = lse,
            parallel_dual_updates = parallel
          )
        }
        expect_identical(fit(1L), fit(5L))
      }
    }
  }
})

test_that("moscot growth scores use the reference Scanpy control bins", {
  x <- Matrix::sparseMatrix(
    i = 1:12,
    j = rep(1:2, 6),
    x = 2 * (1:12),
    dims = c(12L, 2L)
  )
  markers <- list(c(2L, 3L, 7L))
  a <- moscot_scanpy_scores_cpp(x, markers, 1:12, 3L, 2L, TRUE, 0)
  b <- moscot_scanpy_scores_cpp(x, markers, 1:12, 3L, 2L, FALSE, 0)
  expect_setequal(a$controls[[1]], c(1L, 6L, 8L))
  expect_setequal(b$controls[[1]], c(5L, 4L, 11L, 9L))
  expect_equal(drop(a$scores), c(6, -8))
  expect_equal(drop(b$scores), c(-35 / 6, -2 / 3))

  counts <- x[, rep(1:2, 3), drop = FALSE]
  dimnames(counts) <- list(paste0("g", 1:12), paste0("c", 1:6))
  srt <- SeuratObject::CreateSeuratObject(counts)
  srt$time <- rep(c(2L, 5L, 11L), each = 2L)
  srt$cell_type <- rep(c("A", "B"), 3L)
  e <- matrix(
    c(0, 1, 2, 4, 3, 7, 1, 3, 4, 2, 0, 5),
    6L,
    dimnames = list(colnames(srt), c("JOINT_1", "JOINT_2"))
  )
  srt[["joint"]] <- SeuratObject::CreateDimReducObject(
    embeddings = e,
    key = "JOINT_",
    assay = "RNA"
  )
  growth <- list(
    gene_set_proliferation = c("g2", "g3", "g7"),
    n_bins = 3L,
    ctrl_size = 2L
  )
  fail <- function(...) stop("Python dispatch called")
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = fail,
    import_bundled_python = fail,
    check_python = fail
  )
  srt[["score_assay"]] <- SeuratObject::CreateAssayObject(
    counts = 2 * counts[12:1, , drop = FALSE]
  )
  fit <- function(..., score_growth = growth, score_assays = character()) {
    suppressWarnings(RunCellRank(
      srt,
      group.by = "cell_type",
      kernel_type = "moscot",
      time_field = "time",
      backend = "cpp",
      assay_y = score_assays,
      layer_x = "counts",
      n_macrostates = 2L,
      n_cells_terminal = 1L,
      moscot_args = list(
        growth = score_growth,
        prepare = c(list(joint_attr = "joint"), list(...))
      ),
      realtime_args = list(
        transition = list(self_transitions = "diagonal", threshold = NULL)
      ),
      compute_lineage_drivers = FALSE,
      show_plot = FALSE,
      verbose = FALSE
    ))
  }
  set.seed(83)
  before <- .Random.seed
  out <- fit()
  explicit <- fit(a = TRUE, b = TRUE)
  expect_identical(
    out$proliferation,
    setNames(rep(c(6, -8), 3L), colnames(srt))
  )
  expect_identical(
    out@tools$CellRank$transition_matrix,
    explicit@tools$CellRank$transition_matrix
  )
  expect_identical(out@tools$CellRank$temporal$prepare$a, TRUE)
  expect_false(identical(
    out@tools$CellRank$transition_matrix,
    fit(a = FALSE)@tools$CellRank$transition_matrix
  ))
  expect_error(
    fit(score_growth = c(growth, layer = "score_assay")),
    "included in"
  )
  layer_fit <- fit(
    score_growth = c(growth, layer = "score_assay"),
    score_assays = "score_assay"
  )
  expect_identical(layer_fit$proliferation, 2 * out$proliferation)
  expect_identical(.Random.seed, before)
})

test_that("temporal percentiles keep ties and the original transport cell order", {
  old <- matrix(c(0.1, 0.3, 0.3, 0.2, 0.5, 0.5), 3L)
  source <- c(3L, 1L, 5L)
  target <- c(4L, 2L)
  within <- list(
    methods::as(Matrix::Diagonal(3L, x = 1), "CsparseMatrix"),
    NULL
  )
  for (p in c(0, 17.5, 50, 85, 100)) {
    kept <- old
    kept[kept < stats::quantile(old, p / 100, names = FALSE)] <- 0
    empty <- which(rowSums(kept) == 0)
    kept[empty, ] <- 1
    expected <- matrix(0, 5L, 5L)
    expected[cbind(source, source)] <- 0.25
    expected[target, target] <- 0.5
    expected[source, target] <- 0.75 * (kept / rowSums(kept))
    if (identical(empty, 1L)) {
      expected[source[1L], ] <- 0
      expected[source[1L], source[1L]] <- 1
    }
    actual <- suppressWarnings(cellrank_temporal_transition_cpp(
      list(old),
      list(source, target),
      5L,
      within,
      c(0.25, 1),
      TRUE,
      "percentile",
      p
    ))
    expect_equal(actual, expected, tolerance = 1e-14)
  }
})

test_that("sparse temporal assembly preserves weights, axes, and empty row behavior", {
  n <- 64L
  source <- seq.int(n - 1L, 1L, by = -2L)
  target <- seq.int(2L, n, by = 2L)
  map <- diag(32L)
  within <- list(methods::as(Matrix::Diagonal(32L), "CsparseMatrix"), NULL)
  fit <- function(
    x,
    mode = "auto",
    w = list(),
    weight = numeric(),
    uniform = FALSE,
    sparse = TRUE
  ) {
    cellrank_temporal_transition_cpp(
      list(x),
      list(source, target),
      n,
      w,
      weight,
      uniform,
      mode,
      85,
      sparse_output = sparse
    )
  }

  for (mode in c("auto", "auto_local", "none", "percentile")) {
    s <- fit(map, mode)
    d <- fit(map, mode, sparse = FALSE)
    expect_s4_class(s, "dgCMatrix")
    expect_identical(as.matrix(s), d)
    expect_identical(rowSums(d), rep(1, n))
  }

  map[1L, ] <- 0
  expect_error(fit(map), "single empty first source row")
  s <- fit(map, w = within, weight = c(0.7, 1))
  expect_s4_class(s, "dgCMatrix")
  expect_identical(
    as.matrix(s),
    fit(map, w = within, weight = c(0.7, 1), sparse = FALSE)
  )
  expect_identical(s[source[1L], source[1L]], 1)
  map[4L, ] <- 0
  expect_warning(s <- fit(map), "2 empty temporal transport row")
  expect_identical(as.matrix(s), suppressWarnings(fit(map, sparse = FALSE)))

  flat <- matrix(1, 32L, 32L)
  expect_identical(fit(flat), fit(flat, sparse = FALSE))
  expect_identical(
    fit(diag(32L), uniform = TRUE),
    fit(diag(32L), uniform = TRUE, sparse = FALSE)
  )
  expect_identical(
    as.matrix(cellrank_wot_transition_cpp(
      list(diag(32L)),
      list(source, target),
      n,
      TRUE
    )),
    cellrank_wot_transition_cpp(list(diag(32L)), list(source, target), n)
  )
})

test_that("moscot cached PCA determines within-time neighbors independently of expression", {
  counts <- matrix(
    1 + (seq_len(68L * 8L) %% 17L),
    68L,
    dimnames = list(paste0("g", seq_len(68L)), paste0("c", 1:8))
  )
  fit <- function(x, representation = NULL, n_pcs = NULL) {
    object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
    object$time <- rep(c(0, 1), each = 4L)
    pca <- cbind(
      PC_1 = c(0, 1, 3, 7, .2, 1.5, 3.8, 8),
      PC_2 = c(0, 1, 1, 4, 2, 1.5, 3, 5)
    )
    rownames(pca) <- colnames(object)
    object[["pca"]] <- SeuratObject::CreateDimReducObject(
      embeddings = pca,
      key = "PC_",
      assay = "RNA"
    )
    cellrank_moscot_transition(
      object,
      "RNA",
      "counts",
      "time",
      NULL,
      list(prepare = list(joint_attr = "pca")),
      list(
        transition = list(
          conn_kwargs = list(
            use_rep = representation,
            n_pcs = n_pcs,
            n_neighbors = 3L
          )
        )
      ),
      "pca",
      2L,
      1,
      FALSE,
      sparse_output = TRUE
    )$transition
  }
  for (n_pcs in list(NULL, 1L, 2L)) {
    expected <- fit(counts, "pca", n_pcs)
    expect_identical(fit(counts, n_pcs = n_pcs), expected)
    expect_identical(
      fit(counts[nrow(counts):1L, , drop = FALSE], n_pcs = n_pcs),
      expected
    )
  }
})
