make_scanpy_data <- function(
  n_genes = 20,
  n_cells = 30,
  n_neighbors = 8,
  seed = 42
) {
  set.seed(seed)
  spliced <- matrix(
    stats::rgamma(n_genes * n_cells, shape = 2, rate = 1),
    nrow = n_genes,
    ncol = n_cells
  )
  unspliced <- 0.4 *
    spliced +
    matrix(
      stats::rnorm(n_genes * n_cells, sd = 0.3),
      nrow = n_genes,
      ncol = n_cells
    )
  unspliced <- pmax(unspliced, 0)

  knn_idx <- matrix(NA_integer_, nrow = n_cells, ncol = n_neighbors)
  for (i in seq_len(n_cells)) {
    candidates <- setdiff(seq_len(n_cells), i)
    knn_idx[i, ] <- sort(sample(candidates, n_neighbors))
  }

  list(
    spliced = spliced,
    unspliced = unspliced,
    knn_idx = knn_idx,
    n_genes = n_genes,
    n_cells = n_cells,
    n_neighbors = n_neighbors
  )
}


test_that("connectivity moments can skip unused second-order matrices", {
  set.seed(20260810)
  spliced <- matrix(stats::rexp(8L * 12L), 8L, 12L)
  unspliced <- matrix(stats::rexp(8L * 12L), 8L, 12L)
  knn_idx <- t(vapply(
    seq_len(12L),
    function(cell) {
      sample(setdiff(seq_len(12L), cell), 4L)
    },
    integer(4L)
  ))

  full <- scanpy_moments_connectivities_cpp(
    spliced,
    unspliced,
    knn_idx,
    compute_second_order = TRUE
  )
  first_order <- scanpy_moments_connectivities_cpp(
    spliced,
    unspliced,
    knn_idx,
    compute_second_order = FALSE
  )

  expect_equal(first_order$Ms, full$Ms, tolerance = 0)
  expect_equal(first_order$Mu, full$Mu, tolerance = 0)
  expect_null(first_order$Mss)
  expect_null(first_order$Mus)
  adjacency <- lapply(seq_len(12L), function(cell) cell)
  for (cell in seq_len(12L)) {
    for (neighbor in knn_idx[cell, ]) {
      adjacency[[cell]] <- c(adjacency[[cell]], neighbor)
      adjacency[[neighbor]] <- c(adjacency[[neighbor]], cell)
    }
  }
  adjacency <- lapply(adjacency, unique)
  mss <- vapply(
    adjacency,
    function(cells) rowMeans(spliced[, cells, drop = FALSE]^2),
    numeric(8L)
  )
  mus <- vapply(
    adjacency,
    function(cells) {
      rowMeans(
        spliced[, cells, drop = FALSE] * unspliced[, cells, drop = FALSE]
      )
    },
    numeric(8L)
  )
  expect_equal(full$Mss, mss, tolerance = 1e-12)
  expect_equal(full$Mus, mus, tolerance = 1e-12)
})

test_that("deterministic scVelo fit matches extreme-quantile semantics", {
  set.seed(20260810)
  n_genes <- 24L
  n_cells <- 80L
  Ms <- matrix(stats::rgamma(n_genes * n_cells, shape = 1.5), n_genes)
  Ms[matrix(stats::runif(length(Ms)), n_genes) < 0.55] <- 0
  Mu <- matrix(
    pmax(
      0,
      Ms *
        stats::runif(n_genes, 0.25, 0.9) +
        matrix(stats::rnorm(length(Ms), sd = 0.18), n_genes)
    ),
    nrow = n_genes
  )
  Mu[1L, ] <- 0
  Ms[2L, ] <- 0
  Mu[3:5, ] <- matrix(stats::rexp(3L * n_cells), 3L)
  knn_idx <- t(vapply(
    seq_len(n_cells),
    function(cell) {
      sample(setdiff(seq_len(n_cells), cell), 8L)
    },
    integer(8L)
  ))

  reference_fit <- lapply(seq_len(n_genes), function(gene) {
    s <- Ms[gene, ]
    u <- Mu[gene, ]
    normalized <- s / max(max(s), 1e-3) + u / max(max(u), 1e-3)
    keep <- normalized >= stats::quantile(normalized, 0.95, type = 7)
    denominator <- sum(s[keep]^2)
    gamma <- if (denominator > 0) sum(s[keep] * u[keep]) / denominator else 0
    total <- sum((u - mean(u))^2)
    residual_sum <- sum((u - gamma * s)^2)
    r2 <- if (total > 0) 1 - residual_sum / total else 0
    c(gamma = gamma, r2 = r2)
  })
  reference_fit <- do.call(rbind, reference_fit)
  velocity_genes <- reference_fit[, "r2"] > 0.01 &
    reference_fit[, "gamma"] > 0.01 &
    rowSums(Ms > 0) > 0 &
    rowSums(Mu > 0) > 0
  if (sum(velocity_genes) < 2L) {
    velocity_genes <- reference_fit[, "r2"] >
      stats::quantile(reference_fit[, "r2"], 0.80, type = 7)
  }
  expect_gt(sum(velocity_genes), 1L)
  expect_true(any(!velocity_genes))

  observed <- scanpy_deterministic_cpp(
    Ms = Ms,
    Mu = Mu,
    fit_offset = FALSE,
    perc = 95
  )

  expect_named(observed, c("gamma", "r2", "velocity_genes", "residual"))
  expect_equal(observed$gamma, reference_fit[, "gamma"], tolerance = 1e-12)
  expect_equal(observed$r2, reference_fit[, "r2"], tolerance = 1e-12)
  expect_identical(as.logical(observed$velocity_genes), velocity_genes)
  expect_equal(
    observed$residual,
    Mu - reference_fit[, "gamma"] * Ms,
    tolerance = 1e-12
  )

  confidence <- scanpy_velocity_confidence_cpp(
    Ms = Ms[velocity_genes, , drop = FALSE],
    residual = observed$residual[velocity_genes, , drop = FALSE],
    knn_idx = knn_idx
  )
  centered <- sweep(
    observed$residual[velocity_genes, , drop = FALSE],
    2L,
    colMeans(observed$residual[velocity_genes, , drop = FALSE]),
    "-"
  )
  expect_equal(
    confidence$velocity_length,
    round(sqrt(colSums(centered^2)), 2),
    tolerance = 1e-12
  )
})

test_that("stochastic first-stage gamma keeps cell order after the 95th percentile", {
  set.seed(20260810)
  n_genes <- 24L
  n_cells <- 80L
  Ms <- matrix(stats::rgamma(n_genes * n_cells, shape = 1.5), n_genes)
  Ms[matrix(stats::runif(length(Ms)), n_genes) < 0.55] <- 0
  Mu <- matrix(
    pmax(
      0,
      Ms *
        stats::runif(n_genes, 0.25, 0.9) +
        matrix(stats::rnorm(length(Ms), sd = 0.18), n_genes)
    ),
    nrow = n_genes
  )
  Mss <- Ms * Ms
  Mus <- matrix(stats::rexp(n_genes * n_cells), n_genes, n_cells)

  det <- scanpy_deterministic_cpp(
    Ms,
    Mu,
    fit_offset = FALSE,
    perc = 95
  )
  st <- scanpy_stochastic_cpp(Ms, Mu, Mss, Mus)
  expect_named(st, names(det))
  expect_equal(
    unname(as.numeric(st$r2)),
    unname(as.numeric(det$r2)),
    tolerance = 1e-10
  )
  keep <- as.integer(st$velocity_genes) == 0L
  if (sum(keep) > 0L) {
    expect_equal(
      unname(as.numeric(st$gamma)[keep]),
      unname(as.numeric(det$gamma)[keep]),
      tolerance = 1e-10
    )
  }
})


test_that("scanpy_knn_cpp matches across thread counts", {
  set.seed(11)
  coords <- matrix(rnorm(40 * 4), nrow = 40, ncol = 4)
  knn1 <- scanpy_knn_cpp(coords, 8L, TRUE, 1L)
  knn2 <- scanpy_knn_cpp(coords, 8L, TRUE, 2L)
  expect_identical(knn1[["idx"]], knn2[["idx"]])
  expect_equal(knn1[["dist"]], knn2[["dist"]], tolerance = 1e-12)
})

test_that("scanpy_velocity_graph_cpp matches across thread counts", {
  dat <- make_scanpy_data(n_genes = 12, n_cells = 20, n_neighbors = 5, seed = 3)
  residual <- dat$unspliced - dat$spliced
  vg1 <- scanpy_velocity_graph_cpp(
    dat$spliced,
    dat$unspliced,
    residual,
    dat$knn_idx,
    n_neighbors_velo = -1L,
    softmax_scale = 4.0,
    sqrt_transform = TRUE,
    n_recurse_neighbors = 1L,
    n_threads = 1L
  )
  vg2 <- scanpy_velocity_graph_cpp(
    dat$spliced,
    dat$unspliced,
    residual,
    dat$knn_idx,
    n_neighbors_velo = -1L,
    softmax_scale = 4.0,
    sqrt_transform = TRUE,
    n_recurse_neighbors = 1L,
    n_threads = 2L
  )
  expect_identical(vg1, vg2)
})

test_that("native scVelo does not require Python to fit dynamics", {
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) stop("Unexpected Python setup"),
    .package = "scop"
  )
  data("pancreas_sub")
  srt <- pancreas_sub[, seq(1L, ncol(pancreas_sub), by = 3L)]
  s <- GetAssayData5(srt, assay = "spliced", layer = "counts")
  u <- GetAssayData5(srt, assay = "unspliced", layer = "counts")
  genes <- intersect(rownames(s), rownames(u))
  supported <- Matrix::rowSums(s[genes, ] > 0) + Matrix::rowSums(u[genes, ] > 0)
  genes <- intersect(
    names(head(sort(supported, decreasing = TRUE), 100L)),
    rownames(srt)
  )
  srt <- srt[genes, ]
  counts <- GetAssayData5(srt, assay = "RNA", layer = "counts")
  reduced <- stats::prcomp(t(as.matrix(counts)), rank. = 5L)$x
  colnames(reduced) <- paste0("PC_", seq_len(ncol(reduced)))
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    reduced,
    key = "PC_",
    assay = "RNA"
  )
  out <- RunSCVELO(
    srt,
    backend = "cpp",
    mode = "dynamical",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    cores = 1L,
    n_neighbors = 15L,
    filter_genes = FALSE,
    show_plot = FALSE,
    verbose = FALSE
  )
  fit <- out@tools$SCVELO$dynamical
  expect_identical(out@tools$SCVELO$backend, "cpp")
  expect_gt(fit$n_fitted, 1)
  expect_identical(colnames(fit$velocity), colnames(srt))
  expect_identical(dimnames(fit$velocity), dimnames(fit$unspliced_velocity))
  expect_identical(
    rowSums(!is.na(fit$velocity)) > 0,
    !is.na(setNames(fit$alpha, rownames(fit$velocity)))
  )
})

test_that("unfitted genes retain missing velocity in the native dynamics stage", {
  n <- 64L
  t <- seq(0.02, 6, length.out = n)
  s <- rbind(1 + 10 * (1 - exp(-.2 * t)), 1 + log1p(t), rep(8, n))
  u <- rbind(1 + 4 * exp(-.7 * t), 1 + 3 * t * exp(-t), rep(0, n))
  a <- scanpy_dynamical_fit_cpp(s, u, 1:3)
  s[3L, ] <- s[3L, ] + seq_len(n)
  b <- scanpy_dynamical_fit_cpp(s, u, 1:3)
  expect_identical(a$fitted, c(TRUE, TRUE, FALSE))
  expect_true(all(is.na(a$velocity[3L, ])))
  expect_identical(a$velocity, b$velocity)
  expect_identical(a$unspliced_velocity, b$unspliced_velocity)
})
