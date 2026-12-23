make_palantir_mock <- function(
  n_cells = 30,
  n_dims = 5,
  n_neighbors = 8,
  seed = 42
) {
  set.seed(seed)
  embedding <- matrix(
    stats::rnorm(n_cells * n_dims, sd = 2),
    nrow = n_cells,
    ncol = n_dims
  )
  storage.mode(embedding) <- "double"

  knn_idx <- matrix(NA_integer_, nrow = n_cells, ncol = n_neighbors)
  knn_dist <- matrix(NA_real_, nrow = n_cells, ncol = n_neighbors)
  for (i in seq_len(n_cells)) {
    dists <- sqrt(colSums((t(embedding) - embedding[i, ])^2))
    dists[i] <- Inf
    ord <- order(dists)[seq_len(n_neighbors)]
    knn_idx[i, ] <- ord
    knn_dist[i, ] <- dists[ord]
  }

  list(
    embedding = embedding,
    knn_idx = knn_idx,
    knn_dist = knn_dist,
    n_cells = n_cells,
    n_dims = n_dims,
    n_neighbors = n_neighbors
  )
}


test_that("palantir_compute_kernel_cpp preserves structure, responds to alpha and is deterministic", {
  dat <- make_palantir_mock()
  out <- palantir_compute_kernel_cpp(
    data = dat$embedding,
    knn_idx = dat$knn_idx,
    knn_dist = dat$knn_dist,
    knn = dat$n_neighbors,
    alpha = 0.0
  )

  expect_type(out, "list")
  expect_true(all(c("i", "j", "x", "n", "adaptive_std") %in% names(out)))
  expect_equal(out$n, dat$n_cells)
  expect_length(out$adaptive_std, dat$n_cells)
  expect_true(all(out$adaptive_std > 0))
  expect_true(all(is.finite(out$x)))
  expect_true(all(out$x > 0))
  expect_true(all(out$i >= 1 & out$i <= dat$n_cells))
  expect_true(all(out$j >= 1 & out$j <= dat$n_cells))
  non_self <- out$i != out$j
  expect_gt(sum(non_self), 0)

  out2 <- palantir_compute_kernel_cpp(
    data = dat$embedding,
    knn_idx = dat$knn_idx,
    knn_dist = dat$knn_dist,
    knn = dat$n_neighbors,
    alpha = 0.0
  )
  expect_equal(out, out2)

  out1 <- palantir_compute_kernel_cpp(
    data = dat$embedding,
    knn_idx = dat$knn_idx,
    knn_dist = dat$knn_dist,
    knn = dat$n_neighbors,
    alpha = 0.5
  )
  expect_false(isTRUE(all.equal(out$x, out1$x)))
})

test_that("palantir_compute_kernel_cpp handles all-zero embedding", {
  n_cells <- 10
  n_dims <- 3
  embedding <- matrix(0, nrow = n_cells, ncol = n_dims)
  storage.mode(embedding) <- "double"
  knn_idx <- matrix(NA_integer_, nrow = n_cells, ncol = 3)
  knn_dist <- matrix(0, nrow = n_cells, ncol = 3)
  for (i in seq_len(n_cells)) {
    candidates <- setdiff(seq_len(n_cells), i)
    knn_idx[i, ] <- head(candidates, 3)
    knn_dist[i, ] <- rep(0, 3)
  }

  out <- palantir_compute_kernel_cpp(
    data = embedding,
    knn_idx = knn_idx,
    knn_dist = knn_dist,
    knn = n_cells - 1,
    alpha = 0.0
  )
  expect_true(all(out$adaptive_std >= 1e-10))
  expect_true(all(out$x > 0))
  expect_true(all(is.finite(out$x)))
})

test_that("palantir_normalize_kernel_cpp returns correct structure", {
  dat <- make_palantir_mock()
  kernel <- palantir_compute_kernel_cpp(
    data = dat$embedding,
    knn_idx = dat$knn_idx,
    knn_dist = dat$knn_dist,
    knn = dat$n_neighbors,
    alpha = 0.0
  )
  norm <- palantir_normalize_kernel_cpp(
    kernel_i = as.integer(kernel$i),
    kernel_j = as.integer(kernel$j),
    kernel_x = as.numeric(kernel$x),
    n = as.integer(kernel$n)
  )

  expect_type(norm, "list")
  expect_true(all(
    c("T_i", "T_j", "T_x", "L_i", "L_j", "L_x", "n", "row_sum") %in% names(norm)
  ))
  expect_equal(norm$n, dat$n_cells)
  expect_length(norm$row_sum, dat$n_cells)
  expect_true(all(norm$row_sum > 0))
  expect_true(all(is.finite(norm$T_x)))
  expect_true(all(norm$T_x > 0))
})

test_that("palantir_normalize_kernel_cpp produces row-stochastic T matrix", {
  dat <- make_palantir_mock(n_cells = 10)
  kernel <- palantir_compute_kernel_cpp(
    data = dat$embedding,
    knn_idx = dat$knn_idx,
    knn_dist = dat$knn_dist,
    knn = dat$n_neighbors,
    alpha = 0.0
  )
  norm <- palantir_normalize_kernel_cpp(
    kernel_i = as.integer(kernel$i),
    kernel_j = as.integer(kernel$j),
    kernel_x = as.numeric(kernel$x),
    n = as.integer(kernel$n)
  )

  T_mat <- Matrix::sparseMatrix(
    i = norm$T_i,
    j = norm$T_j,
    x = norm$T_x,
    dims = c(norm$n, norm$n)
  )
  row_sums <- Matrix::rowSums(T_mat)
  expect_equal(row_sums, rep(1, norm$n), tolerance = 1e-10)
})

test_that("palantir_normalize_kernel_cpp handles uniform kernel", {
  n <- 5
  kernel_i <- as.integer(c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5))
  kernel_j <- as.integer(c(2, 3, 1, 4, 1, 5, 2, 5, 3, 4))
  kernel_x <- rep(1.0, 10)

  norm <- palantir_normalize_kernel_cpp(
    kernel_i = kernel_i,
    kernel_j = kernel_j,
    kernel_x = kernel_x,
    n = n
  )

  expect_equal(norm$n, n)
  expect_true(all(is.finite(norm$T_x)))
})


test_that("palantir_multiscale_space_cpp returns correct dimensions", {
  n <- 20
  n_eigs <- 8
  set.seed(1)
  eigvecs <- matrix(rnorm(n * n_eigs), nrow = n, ncol = n_eigs)
  eigvecs <- apply(eigvecs, 2, function(x) x / sqrt(sum(x^2)))
  eigvals <- seq(0.99, 0.5, length.out = n_eigs)

  ms <- palantir_multiscale_space_cpp(eigvecs, eigvals)

  expect_true(is.matrix(ms))
  expect_equal(nrow(ms), n)
  expect_gte(ncol(ms), 2)
  expect_lte(ncol(ms), n_eigs - 1)
  expect_true(all(is.finite(ms)))
})

test_that("palantir_multiscale_space_cpp scaling formula", {
  n <- 10
  n_eigs <- 5
  set.seed(2)
  eigvecs <- matrix(rnorm(n * n_eigs), nrow = n, ncol = n_eigs)
  eigvecs <- apply(eigvecs, 2, function(x) x / sqrt(sum(x^2)))
  eigvals <- c(0.95, 0.8, 0.6, 0.4, 0.2)

  ms <- palantir_multiscale_space_cpp(eigvecs, eigvals)

  manual <- eigvecs[, 2] * eigvals[2] / (1.0 - eigvals[2])
  expect_equal(ms[, 1], manual, tolerance = 1e-10)
})

test_that("palantir_multiscale_space_cpp handles edge case: all equal eigenvalues", {
  n <- 15
  eigvecs <- matrix(rnorm(n * 5), nrow = n, ncol = 5)
  eigvecs <- apply(eigvecs, 2, function(x) x / sqrt(sum(x^2)))
  eigvals <- rep(0.9, 5)

  ms <- palantir_multiscale_space_cpp(eigvecs, eigvals)
  expect_true(is.matrix(ms))
  expect_true(all(is.finite(ms)))
})


test_that("palantir_numpy_random_sample_cpp returns in [0, 1]", {
  out <- palantir_numpy_random_sample_cpp(100, seed = 42)
  expect_length(out, 100)
  expect_true(all(out >= 0))
  expect_true(all(out < 1))
  expect_type(out, "double")
})

test_that("palantir_numpy_random_sample_cpp is reproducible", {
  out1 <- palantir_numpy_random_sample_cpp(50, seed = 42)
  out2 <- palantir_numpy_random_sample_cpp(50, seed = 42)
  expect_equal(out1, out2)
})

test_that("palantir_numpy_random_sample_cpp different seeds differ", {
  out1 <- palantir_numpy_random_sample_cpp(100, seed = 1)
  out2 <- palantir_numpy_random_sample_cpp(100, seed = 2)
  expect_false(isTRUE(all.equal(out1, out2)))
})


test_that("palantir_maxmin_waypoints_cpp returns valid indices", {
  n <- 50
  n_dims <- 4
  set.seed(1)
  ms_data <- matrix(rnorm(n * n_dims), nrow = n, ncol = n_dims)

  wp <- palantir_maxmin_waypoints_cpp(ms_data, num_waypoints = 10, seed = 42)
  expect_true(all(wp >= 1))
  expect_true(all(wp <= n))
  expect_true(all(wp == as.integer(wp)))
})

test_that("palantir_maxmin_waypoints_cpp respects minimum waypoints", {
  n <- 20
  ms_data <- matrix(rnorm(n * 3), nrow = n, ncol = 3)

  wp <- palantir_maxmin_waypoints_cpp(ms_data, num_waypoints = 2, seed = 42)
  expect_gte(length(wp), 3)
})

test_that("palantir_maxmin_waypoints_cpp is deterministic", {
  n <- 30
  ms_data <- matrix(rnorm(n * 4), nrow = n, ncol = 4)

  wp1 <- palantir_maxmin_waypoints_cpp(ms_data, num_waypoints = 8, seed = 42)
  wp2 <- palantir_maxmin_waypoints_cpp(ms_data, num_waypoints = 8, seed = 42)
  expect_equal(wp1, wp2)
})


test_that("palantir_pseudotime_cpp returns valid structure", {
  n <- 20
  d <- 3
  set.seed(1)
  ms_data <- matrix(rnorm(n * d), nrow = n, ncol = d)

  out <- palantir_pseudotime_cpp(
    ms_data = ms_data,
    start_cell = 0,
    waypoints = as.integer(c(1, 5, 10, 15, 20)),
    knn = 5,
    max_iterations = 10,
    n_jobs = 1
  )

  expect_type(out, "list")
  expect_true(all(c("pseudotime", "W") %in% names(out)))
  expect_length(out$pseudotime, n)
  expect_true(all(is.finite(out$pseudotime)))
  expect_gte(min(out$pseudotime), 0)
  expect_lte(max(out$pseudotime), 1)
})

test_that("palantir_pseudotime_cpp start_cell has minimum pseudotime", {
  n <- 15
  d <- 3
  set.seed(2)
  ms_data <- matrix(rnorm(n * d), nrow = n, ncol = d)

  start_cell <- 0
  out <- palantir_pseudotime_cpp(
    ms_data = ms_data,
    start_cell = start_cell,
    waypoints = as.integer(seq(1, n, by = 3)),
    knn = 4,
    max_iterations = 10,
    n_jobs = 1
  )

  expect_equal(out$pseudotime[start_cell + 1], 0, tolerance = 0.05)
})

test_that("palantir_pseudotime_cpp rejects invalid start_cell", {
  ms_data <- matrix(rnorm(30), nrow = 10, ncol = 3)
  expect_error(
    palantir_pseudotime_cpp(
      ms_data = ms_data,
      start_cell = -1,
      waypoints = as.integer(c(1, 5)),
      knn = 3,
      max_iterations = 5
    ),
    "start_cell out of range",
    ignore.case = TRUE
  )
  expect_error(
    palantir_pseudotime_cpp(
      ms_data = ms_data,
      start_cell = 100,
      waypoints = as.integer(c(1, 5)),
      knn = 3,
      max_iterations = 5
    ),
    "start_cell out of range",
    ignore.case = TRUE
  )
})

test_that("palantir_pseudotime_cpp bridges disconnected waypoint graphs", {
  cluster_a <- cbind(seq(0, 0.05, length.out = 6), 0)
  cluster_b <- cbind(seq(10, 10.05, length.out = 6), 10)
  ms_data <- rbind(cluster_a, cluster_b)

  res <- palantir_pseudotime_cpp(
    ms_data = ms_data,
    start_cell = 0L,
    waypoints = as.integer(c(1, 4, 7, 10)),
    knn = 3L,
    max_iterations = 5L
  )
  expect_true(all(is.finite(res$pseudotime)))
  expect_equal(length(res$pseudotime), nrow(ms_data))
})

test_that("Palantir bridge reproduces an explicitly connected graph", {
  position <- matrix(c(0, 1, 2, 10, 11, 12), ncol = 1L)
  neighbors <- matrix(c(2L, 3L, 0L, 5L, 6L, 0L), ncol = 1L)
  distance <- matrix(c(1, 1, 0, 1, 1, 0), ncol = 1L)
  run <- function(idx, dst, waypoints) {
    palantir_pseudotime_cpp(
      position,
      0L,
      waypoints,
      1L,
      knn_idx = idx,
      knn_dist = dst
    )
  }
  connected <- neighbors
  connected[3L, 1L] <- 4L
  connected_distance <- distance
  connected_distance[3L, 1L] <- 8
  missing <- neighbors
  missing[missing == 0L] <- NA_integer_
  for (waypoints in list(c(1L, 3L, 5L), c(2L, 4L, 6L))) {
    expected <- run(connected, connected_distance, waypoints)
    expect_identical(run(neighbors, distance, waypoints), expected)
    expect_identical(run(missing, distance, waypoints), expected)
  }
})

test_that("Palantir distances are invariant to dominated edges and tied queue order", {
  position <- matrix(seq_len(5L), ncol = 1L)
  neighbors <- rbind(
    c(2L, 3L, 5L),
    c(4L, 0L, 0L),
    c(2L, 4L, 0L),
    c(0L, 0L, 0L),
    c(2L, 4L, 0L)
  )
  distance <- rbind(c(4, 1, 1), c(0, 0, 0), c(1, 4, 0), c(0, 0, 0), c(1, 1, 0))
  pruned <- neighbors
  pruned[1L, 1L] <- pruned[3L, 2L] <- 0L
  run <- function(index, weight, start) {
    palantir_pseudotime_cpp(
      position,
      start,
      seq_len(5L),
      3L,
      knn_idx = index,
      knn_dist = weight
    )
  }
  order <- c(3L, 2L, 1L)
  for (start in 0:4) {
    expected <- run(pruned, distance, start)
    expect_identical(run(neighbors, distance, start), expected)
    expect_identical(
      run(neighbors[, order], distance[, order], start),
      expected
    )
  }
})

test_that("Palantir Python wrapper normalizes singleton terminal cells", {
  python_source <- readLines(
    system.file("python", "functions.py", package = "scop"),
    warn = FALSE
  )
  expect_true(any(grepl(
    "terminal_cells = as_list(terminal_cells)",
    python_source,
    fixed = TRUE
  )))
})

test_that("palantir_pseudotime_cpp is deterministic", {
  n <- 12
  d <- 2
  set.seed(3)
  ms_data <- matrix(rnorm(n * d), nrow = n, ncol = d)

  args <- list(
    ms_data = ms_data,
    start_cell = 0L,
    waypoints = as.integer(c(1, 4, 8, 12)),
    knn = 4,
    max_iterations = 10,
    n_jobs = 1
  )
  out1 <- do.call(palantir_pseudotime_cpp, args)
  out2 <- do.call(palantir_pseudotime_cpp, args)
  expect_equal(out1, out2)
})


test_that("palantir_markov_chain_cpp returns correct structure", {
  n <- 15
  d <- 3
  set.seed(1)
  wp_data <- matrix(rnorm(n * d), nrow = n, ncol = d)
  pseudotime <- seq(0, 1, length.out = n)

  out <- palantir_markov_chain_cpp(
    wp_data = wp_data,
    knn = 5,
    pseudotime = pseudotime
  )

  expect_type(out, "list")
  expect_true(all(c("T_i", "T_j", "T_x", "n") %in% names(out)))
  expect_equal(out$n, n)
  expect_true(all(is.finite(out$T_x)))
  T_mat <- Matrix::sparseMatrix(
    i = out$T_i,
    j = out$T_j,
    x = out$T_x,
    dims = c(n, n)
  )
  row_sums <- Matrix::rowSums(T_mat)
  expect_equal(row_sums, rep(1, n), tolerance = 1e-10)
})

test_that("Palantir transitions omit zero distances and cap adaptive rank", {
  z <- c(0, 0, seq_len(104L))
  out <- palantir_markov_chain_cpp(
    matrix(z, ncol = 1L),
    100L,
    rep(0, length(z))
  )
  expect_true(all(z[out$T_i] != z[out$T_j]))
  expect_equal(as.numeric(tapply(out$T_x, out$T_i, sum)), rep(1, length(z)))
  ids <- c(3L, 17L)
  row <- which(out$T_i == 1L)
  weights <- out$T_x[row[match(ids, out$T_j[row])]]
  sigma <- vapply(c(1L, ids), function(i) sort(abs(z - z[i]))[31L], numeric(1))
  expected <- exp(-0.5 * (z[ids] - z[1L])^2 * (sigma[1L]^-2 + sigma[-1L]^-2))
  expect_equal(weights[1L] / weights[2L], expected[1L] / expected[2L])
})

test_that("Palantir with one neighbor keeps a single valid transition per waypoint", {
  for (gap in c(0, 1e-12, 1e-6)) {
    out <- palantir_markov_chain_cpp(
      matrix(c(0, 0, 1), ncol = 1L),
      1L,
      c(0, gap, 1)
    )
    expect_identical(out$T_i, 1:3)
    expect_identical(out$T_j, c(1L, if (gap > 1e-10) 2L else 1L, 3L))
    expect_identical(out$T_x, rep(1, 3))
  }
})


test_that("palantir_markov_chain_cpp handles single cell", {
  wp_data <- matrix(rnorm(3), nrow = 1, ncol = 3)
  pseudotime <- 0.5

  out <- palantir_markov_chain_cpp(
    wp_data = wp_data,
    knn = 3,
    pseudotime = pseudotime
  )

  expect_equal(out$n, 1)
  expect_true(all(out$T_i == 1))
  expect_true(all(out$T_j == 1))
  expect_equal(out$T_x, 1.0)
})


test_that("palantir_row_entropy_cpp matches Palantir branch post-processing", {
  probabilities <- matrix(
    c(
      1,
      0,
      0,
      0.5,
      0.5,
      0,
      -0.2,
      0.8,
      0.4,
      NA_real_,
      0.7,
      0.3
    ),
    nrow = 4,
    byrow = TRUE
  )
  legacy <- apply(probabilities, 1, function(p) {
    p <- p[p > 0]
    if (length(p) < 2L) 0 else -sum(p * log(p))
  })

  expect_equal(
    palantir_row_entropy_cpp(probabilities),
    legacy,
    tolerance = 1e-12
  )
})

test_that("Palantir retains pseudotime when automatic selection finds no terminal state", {
  skip_if_not_installed("BiocNeighbors")
  withr::local_seed(2)
  cells <- paste0("cell", 1:24)
  embedding <- matrix(
    stats::rnorm(24 * 5),
    24,
    dimnames = list(cells, paste0("PC_", 1:5))
  )
  counts <- Matrix::Matrix(
    1L,
    4L,
    24L,
    sparse = TRUE,
    dimnames = list(paste0("gene", 1:4), cells)
  )
  x <- SeuratObject::CreateSeuratObject(counts)
  x[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "PC_",
    assay = "RNA"
  )
  out <- suppressWarnings(RunPalantir(
    x,
    early_cell = cells[1],
    linear_reduction = "pca",
    backend = "cpp",
    n_pcs = 5L,
    num_waypoints = 10L,
    n_neighbors = 8L,
    dm_n_components = 5L,
    cores = 1L,
    return_seurat = TRUE,
    verbose = FALSE
  ))
  expect_identical(colnames(out), cells)
  expect_length(out$palantir_pseudotime, length(cells))
  expect_true(all(is.finite(out$palantir_pseudotime)))
  fit <- out@tools[["Palantir"]]
  expect_length(fit$terminal_states, 0L)
  expect_identical(dim(fit$branch_probs), c(length(cells), 0L))
  expect_identical(rownames(fit$branch_probs), cells)
  expect_true(all(fit$entropy == 0))
})

test_that("Palantir snaps to the closest boundary in scaled diffusion coordinates", {
  skip_if_not_installed("BiocNeighbors")
  dat <- make_palantir_mock(
    n_cells = 24L,
    n_dims = 5L,
    n_neighbors = 8L,
    seed = 4L
  )
  cells <- paste0("cell", seq_len(dat$n_cells))
  embedding <- dat$embedding / 2
  dimnames(embedding) <- list(cells, paste0("PC_", seq_len(dat$n_dims)))
  counts <- Matrix::Matrix(
    1L,
    4L,
    dat$n_cells,
    sparse = TRUE,
    dimnames = list(paste0("gene", 1:4), cells)
  )
  x <- SeuratObject::CreateSeuratObject(counts)
  x[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "PC_",
    assay = "RNA"
  )
  withr::local_seed(581)
  out <- suppressWarnings(RunPalantir(
    x,
    early_cell = cells[1],
    linear_reduction = "pca",
    backend = "cpp",
    n_pcs = 5L,
    num_waypoints = 10L,
    n_neighbors = 8L,
    dm_n_components = 5L,
    scale_components = TRUE,
    use_early_cell_as_start = FALSE,
    cores = 1L,
    return_seurat = TRUE,
    verbose = FALSE
  ))
  fit <- out@tools[["Palantir"]]
  z <- fit$diffusion_components
  boundary <- unique(c(apply(z, 2, which.max), apply(z, 2, which.min)))
  distance <- rowSums(sweep(z[boundary, , drop = FALSE], 2, z[1, ], "-")^2)
  expect_identical(fit$start_cell, boundary[which.min(distance)])
  expect_identical(fit$waypoints[1], fit$start_cell)
})

test_that("Palantir retains explicitly requested start cells as terminal states", {
  skip_if_not_installed("BiocNeighbors")
  dat <- make_palantir_mock(
    n_cells = 24L,
    n_dims = 5L,
    n_neighbors = 8L,
    seed = 4L
  )
  cells <- paste0("cell", seq_len(dat$n_cells))
  embedding <- dat$embedding / 2
  dimnames(embedding) <- list(cells, paste0("PC_", seq_len(dat$n_dims)))
  counts <- Matrix::Matrix(
    1L,
    4L,
    dat$n_cells,
    sparse = TRUE,
    dimnames = list(paste0("gene", 1:4), cells)
  )
  x <- SeuratObject::CreateSeuratObject(counts)
  x[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "PC_",
    assay = "RNA"
  )
  run <- function(terminal = NULL, force = TRUE, waypoints = 10L) {
    withr::local_seed(581)
    out <- suppressWarnings(RunPalantir(
      x,
      early_cell = cells[1],
      terminal_cells = terminal,
      linear_reduction = "pca",
      backend = "cpp",
      n_pcs = 5L,
      num_waypoints = waypoints,
      n_neighbors = 8L,
      dm_n_components = 5L,
      use_early_cell_as_start = force,
      cores = 1L,
      return_seurat = TRUE,
      verbose = FALSE
    ))
    out@tools[["Palantir"]]
  }

  direct <- run(cells[1])
  expect_identical(cells[direct$terminal_states], cells[1])
  expect_identical(
    colnames(direct$branch_probs),
    paste0("TerminalState_", cells[1])
  )
  expect_true(all(direct$branch_probs == 1))

  snapped <- run(force = FALSE)$start_cell
  expect_false(identical(snapped, 1L))
  for (terminal in list(cells[1], cells[snapped], cells[c(snapped, 2L)])) {
    fit <- run(terminal, force = FALSE)
    expect_identical(fit$start_cell, snapped)
    expect_identical(cells[fit$terminal_states], terminal)
    expect_identical(
      colnames(fit$branch_probs),
      paste0("TerminalState_", terminal)
    )
  }

  all <- run(rev(cells), waypoints = 60L)
  expect_identical(cells[all$terminal_states], rev(cells))
  expect_identical(
    colnames(all$branch_probs),
    paste0("TerminalState_", rev(cells))
  )
  expect_equal(unname(rowSums(all$branch_probs)), rep(1, length(cells)))
})

test_that("adjusting Palantir termini matches fitting the selected cells directly", {
  skip_if_not_installed("BiocNeighbors")
  withr::local_seed(581L)
  cells <- paste0("cell", seq_len(25L))
  embedding <- matrix(
    rnorm(125L),
    ncol = 5L,
    dimnames = list(cells, paste0("PC_", seq_len(5L)))
  )
  counts <- Matrix::Matrix(
    1L,
    4L,
    25L,
    sparse = TRUE,
    dimnames = list(paste0("gene", seq_len(4L)), cells)
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  object[["pca"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "PC_",
    assay = "RNA"
  )
  object$group <- rep(c("Early", "A", "B", "A", "B"), 5L)
  run <- function(force, ...) {
    withr::local_seed(11L)
    suppressWarnings(RunPalantir(
      object,
      group.by = "group",
      linear_reduction = "pca",
      backend = "cpp",
      n_pcs = 5L,
      n_neighbors = 8L,
      dm_n_components = 5L,
      num_waypoints = 11L,
      cores = 1L,
      use_early_cell_as_start = force,
      return_seurat = TRUE,
      verbose = FALSE,
      ...
    ))
  }
  for (force in c(FALSE, TRUE)) {
    initial <- run(
      force,
      early_cell = cells[[1L]],
      early_group = "Early",
      terminal_groups = c("A", "B")
    )
    time <- initial$palantir_pseudotime
    origin <- which(object$group == "Early")
    targets <- split(
      seq_along(cells),
      factor(object$group, levels = c("A", "B"))
    )
    direct <- run(
      force,
      early_cell = cells[origin[which.min(time[origin])]],
      terminal_cells = vapply(
        targets,
        function(i) cells[i[which.max(time[i])]],
        character(1L)
      )
    )
    adjusted <- run(
      force,
      early_cell = cells[[1L]],
      early_group = "Early",
      terminal_groups = c("A", "B"),
      adjust_early_cell = TRUE,
      adjust_terminal_cells = TRUE
    )
    expect_identical(adjusted@meta.data, direct@meta.data)
    fit <- adjusted@tools$Palantir
    expect_true(
      fit$parameters$adjust_early_cell && fit$parameters$adjust_terminal_cells
    )
    fit$parameters$adjust_early_cell <- fit$parameters$adjust_terminal_cells <- FALSE
    expect_identical(fit, direct@tools$Palantir)
  }
})

test_that("Palantir Markov chain uses the reference bandwidth and start state", {
  set.seed(9)
  n <- 40L
  n_dims <- 4L
  wp_data <- matrix(stats::rnorm(n * n_dims), nrow = n)
  pseudotime <- as.numeric(scale(rowSums(wp_data)))
  knn <- 12L

  actual <- palantir_markov_chain_cpp(wp_data, knn, pseudotime)

  dists <- as.matrix(stats::dist(wp_data))
  idx <- t(apply(dists, 1L, order))[, seq_len(knn), drop = FALSE]
  d <- matrix(
    dists[cbind(rep(seq_len(n), each = knn), as.vector(t(idx)))],
    nrow = n,
    byrow = TRUE
  )
  adaptive_k <- max(1L, min(as.integer(floor(knn / 3)) - 1L, knn - 1L))
  adaptive_std <- apply(d, 1L, function(row) sort(row)[adaptive_k + 1L])

  reference_i <- integer()
  reference_j <- integer()
  reference_x <- numeric()
  for (i in seq_len(n)) {
    cutoff <- pseudotime[i] - adaptive_std[i]
    keep <- which(pseudotime[idx[i, ]] >= cutoff & d[i, ] > 0)
    if (length(keep) == 0L) {
      reference_i <- c(reference_i, i)
      reference_j <- c(reference_j, i)
      reference_x <- c(reference_x, 1)
      next
    }
    nb <- idx[i, keep]
    w <- exp(
      -0.5 * d[i, keep]^2 * (1 / adaptive_std[i]^2 + 1 / adaptive_std[nb]^2)
    )
    reference_i <- c(reference_i, rep(i, length(nb)))
    reference_j <- c(reference_j, nb)
    reference_x <- c(reference_x, w / sum(w))
  }

  order_actual <- order(actual$T_i, actual$T_j)
  order_reference <- order(reference_i, reference_j)
  expect_identical(
    actual$T_i[order_actual],
    as.integer(reference_i[order_reference])
  )
  expect_identical(
    actual$T_j[order_actual],
    as.integer(reference_j[order_reference])
  )
  expect_close_to_reference(
    actual$T_x[order_actual],
    reference_x[order_reference],
    atol = 1e-12,
    rtol = 1e-10
  )
})
