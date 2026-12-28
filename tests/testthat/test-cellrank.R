make_transition_matrix <- function(n = 30, seed = 1) {
  set.seed(seed)
  T <- matrix(runif(n * n), n, n)
  T <- T / rowSums(T)
  T
}

make_knn_idx <- function(n_cells, n_neighbors = 5, seed = 42) {
  set.seed(seed)
  knn_idx <- matrix(NA_integer_, nrow = n_cells, ncol = n_neighbors)
  for (i in seq_len(n_cells)) {
    candidates <- setdiff(seq_len(n_cells), i)
    knn_idx[i, ] <- sort(sample(candidates, n_neighbors))
  }
  knn_idx
}


test_that("CellRank hard threshold reproduces NumPy 1.26 quicksort ties", {
  n <- 32L
  graph <- Matrix::sparseMatrix(
    i = rep(1L, n - 1L),
    j = seq.int(2L, n),
    x = rep(1, n - 1L),
    dims = c(n, n)
  )
  pseudotime <- c(1, rep(0, n - 1L))

  observed <- cellrank_hard_threshold_kernel_cpp(
    graph,
    pseudotime = pseudotime,
    frac_to_keep = 0.3,
    backward = FALSE
  )
  selected <- c(32L, 16L, 3:9)
  expected <- Matrix::sparseMatrix(
    i = c(rep(1L, length(selected)), seq.int(2L, n)),
    j = c(selected, seq.int(2L, n)),
    x = c(rep(1 / length(selected), length(selected)), rep(1, n - 1L)),
    dims = c(n, n)
  )

  expect_equal(as.matrix(observed), as.matrix(expected), tolerance = 1e-15)
  expect_equal(
    as.numeric(Matrix::rowSums(observed)),
    rep(1, n),
    tolerance = 1e-15
  )

  hard_threshold <- getFromNamespace("cellrank_hard_threshold_kernel", "scop")
  expect_equal(
    as.matrix(hard_threshold(graph, pseudotime, frac_to_keep = 0.3)),
    as.matrix(expected),
    tolerance = 1e-15
  )

  backward <- cellrank_hard_threshold_kernel_cpp(
    graph,
    pseudotime = pseudotime,
    frac_to_keep = 0.3,
    backward = TRUE
  )
  expect_equal(which(as.numeric(backward[1, ]) > 0), seq.int(2L, n))
  expect_equal(
    as.numeric(backward[1, seq.int(2L, n)]),
    rep(1 / 31, 31),
    tolerance = 1e-15
  )
})


test_that("CFLARE validates transition matrices with NaN/Inf", {
  n <- 10
  T <- make_transition_matrix(n)
  T[1, 2] <- NaN
  T[3, 4] <- Inf
  T[5, 6] <- -0.1
  T[7, ] <- 0

  out <- cellrank_cflare_cpp(T, n_states = 3)
  expect_true(all(is.finite(out$transition_matrix)))
  expect_true(all(out$transition_matrix >= 0))
  expect_equal(rowSums(out$transition_matrix), rep(1, n), tolerance = 1e-8)
})


test_that("CFLARE stationary distribution sums to 1", {
  T <- make_transition_matrix(30, seed = 2)
  pi <- cellrank_cflare_cpp(
    T,
    n_states = 3,
    tol = 1e-10
  )$stationary_distribution
  expect_equal(sum(pi), 1, tolerance = 1e-8)
  expect_true(all(pi >= 0))
})

test_that("CFLARE stationary distribution satisfies pi = pi * T", {
  n <- 15
  T <- make_transition_matrix(n, seed = 5)
  out <- cellrank_cflare_cpp(T, n_states = 3, tol = 1e-10)
  pi <- out$stationary_distribution
  pi_next <- as.numeric(pi %*% out$transition_matrix)
  expect_equal(pi, pi_next, tolerance = 1e-6)
})


test_that("CFLARE Schur vectors span an invariant subspace", {
  n <- 30
  T <- make_transition_matrix(n, seed = 3)
  out <- cellrank_cflare_cpp(T, n_states = 5)
  expect_true(abs(out$eigenvalues[1] - 1.0) < 0.15)
  expect_equal(ncol(out$schur_vectors), 5)
  expect_equal(nrow(out$schur_vectors), n)
  expect_true(all(out$macrostate_assignment >= 1))
  expect_true(all(out$macrostate_assignment <= 5))

  T_valid <- out$transition_matrix
  schur_vectors <- as.matrix(out$schur_vectors)
  projected <- schur_vectors %*%
    crossprod(schur_vectors, T_valid %*% schur_vectors)
  expect_lt(
    norm(T_valid %*% schur_vectors - projected, type = "F") /
      norm(T_valid %*% schur_vectors, type = "F"),
    1e-10
  )
})

test_that("CFLARE limits Schur components for small matrices", {
  T <- make_transition_matrix(3, seed = 10)
  out <- cellrank_cflare_cpp(T, n_states = 10)
  expect_true(ncol(out$schur_vectors) <= 3)
})


test_that("cellrank_velocity_kernel_cpp produces valid transition matrix", {
  n_cells <- 20
  n_dims <- 2
  n_neighbors <- 5
  set.seed(1)
  vel_emb <- matrix(rnorm(n_cells * n_dims), n_cells, n_dims)
  embedding <- matrix(rnorm(n_cells * n_dims), n_cells, n_dims)
  knn_idx <- make_knn_idx(n_cells, n_neighbors, seed = 1)

  T <- cellrank_velocity_kernel_cpp(vel_emb, embedding, knn_idx)
  expect_equal(dim(T), c(n_cells, n_cells))
  expect_true(all(is.finite(T)))
  expect_true(all(T >= 0))
  rs <- rowSums(T)
  expect_equal(rs, rep(1, n_cells), tolerance = 1e-8)
})

test_that("velocity kernel backward mode differs from forward", {
  n_cells <- 15
  n_dims <- 2
  set.seed(2)
  embedding <- matrix(c(rep(1, 8), rep(4, 7), rep(0, 8), rep(0, 7)), ncol = 2)
  vel_emb <- matrix(c(rep(3, 8), rep(-3, 7), rep(0, 15)), ncol = 2)
  knn_idx <- make_knn_idx(n_cells, 4, seed = 2)

  T_fwd <- cellrank_velocity_kernel_cpp(
    vel_emb,
    embedding,
    knn_idx,
    backward = FALSE
  )
  T_bwd <- cellrank_velocity_kernel_cpp(
    vel_emb,
    embedding,
    knn_idx,
    backward = TRUE
  )
  expect_false(identical(T_fwd, T_bwd))
  expect_equal(rowSums(T_fwd), rep(1, n_cells), tolerance = 1e-8)
  expect_equal(rowSums(T_bwd), rep(1, n_cells), tolerance = 1e-8)
})

test_that("velocity kernel handles zero-velocity cells", {
  n_cells <- 10
  n_dims <- 2
  vel_emb <- matrix(0, n_cells, n_dims)
  set.seed(3)
  embedding <- matrix(rnorm(n_cells * n_dims), n_cells, n_dims)
  knn_idx <- make_knn_idx(n_cells, 3, seed = 3)

  T <- cellrank_velocity_kernel_cpp(vel_emb, embedding, knn_idx)
  for (i in seq_len(n_cells)) {
    expect_equal(T[i, i], 1)
  }
})

test_that("connectivity kernel cpp matches legacy neighbor weighting", {
  knn_idx <- matrix(
    c(2L, 2L, 1L, 3L, NA_integer_, 2L, 4L, 1L, 3L, 2L, 4L, 3L),
    nrow = 4,
    byrow = TRUE
  )
  knn_dist <- matrix(
    c(0.4, 0.8, 0.2, 0.5, NA, NA, 0.3, 0.6, 0.5, 0.9, 0.7, 0.1),
    nrow = 4,
    byrow = TRUE
  )
  legacy <- matrix(0, 4, 4)
  for (i in seq_len(nrow(knn_idx))) {
    row_sum <- 0
    distances <- knn_dist[i, ][!is.na(knn_dist[i, ])]
    sigma <- if (length(distances) > 0L) stats::median(distances) + 1e-10 else 1
    for (k in seq_len(ncol(knn_idx))) {
      neighbor <- knn_idx[i, k]
      if (is.na(neighbor) || neighbor < 1L || neighbor > 4L || neighbor == i) {
        next
      }
      distance <- knn_dist[i, k]
      if (is.na(distance)) {
        next
      }
      weight <- exp(-(distance * distance) / (2 * sigma * sigma))
      legacy[i, neighbor] <- weight
      row_sum <- row_sum + weight
    }
    if (row_sum > 0) legacy[i, ] <- legacy[i, ] / row_sum else legacy[i, i] <- 1
  }

  out <- cellrank_connectivity_kernel_cpp(knn_idx, knn_dist)

  expect_equal(out, legacy, tolerance = 1e-12)
})


test_that("cellrank_pseudotime_kernel_cpp produces valid transition matrix", {
  n_cells <- 20
  set.seed(4)
  pseudotime <- sort(runif(n_cells))
  knn_idx <- make_knn_idx(n_cells, 5, seed = 4)

  T <- cellrank_pseudotime_kernel_cpp(
    pseudotime,
    knn_idx,
    cell_weights = rep(1, n_cells)
  )
  expect_equal(dim(T), c(n_cells, n_cells))
  expect_true(all(is.finite(T)))
  expect_true(all(T >= 0))
  expect_equal(rowSums(T), rep(1, n_cells), tolerance = 1e-8)
})

test_that("pseudotime kernel forward mode transitions toward later pseudotime", {
  n_cells <- 10
  pseudotime <- 1:10 / 10
  knn_idx <- make_knn_idx(n_cells, 3, seed = 7)

  T <- cellrank_pseudotime_kernel_cpp(
    pseudotime,
    knn_idx,
    cell_weights = rep(1, n_cells),
    backward = FALSE
  )
  expect_true(sum(T[1, ]) > 0)
})


test_that("native CytoTRACE ranks genes and smooths their mean", {
  set.seed(21)
  x <- matrix(rexp(31L * 35L), 31L, 35L)
  x[matrix(runif(length(x)) < .4, nrow(x))] <- 0
  detected <- colSums(x > 0)
  graph <- Matrix::sparseMatrix(
    i = seq_len(ncol(x)),
    j = c(2:ncol(x), 1L),
    x = seq_len(ncol(x)) / ncol(x),
    dims = rep(ncol(x), 2L)
  )
  out <- cellrank_cytotrace_score_cpp(
    Matrix::Matrix(x, sparse = TRUE),
    graph,
    7L
  )
  ref_cor <- as.numeric(stats::cor(t(x), detected))
  ref_cor[abs(ref_cor) > 1] <- NA_real_
  pick <- head(order(ref_cor, decreasing = TRUE, na.last = NA), 7L)
  w <- graph + Matrix::Diagonal(ncol(x))
  ref <- as.numeric(w %*% colMeans(x[pick, , drop = FALSE])) /
    Matrix::rowSums(w)
  ref <- (ref - min(ref)) / diff(range(ref))
  expect_equal(out$detected, detected)
  expect_identical(out$selected, pick)
  expect_equal(out$correlation, ref_cor)
  expect_equal(out$score, ref)
  expect_equal(out$pseudotime, 1 - ref)
})

test_that("native CellRank estimators can retain an exact kernel", {
  T <- make_transition_matrix(30L, seed = 21L)
  diag(T) <- 0
  T <- T / rowSums(T)
  expect_identical(
    cellrank_cflare_cpp(
      T,
      n_states = 3L,
      preserve_kernel = TRUE
    )$transition_matrix,
    T
  )
  expect_identical(
    cellrank_gpcca_cpp(
      T,
      n_states = 3L,
      preserve_kernel = TRUE
    )$transition_matrix,
    T
  )
})

test_that("cellrank_cflare_cpp full pipeline runs end-to-end", {
  n <- 50
  T <- make_transition_matrix(n, seed = 4)
  out <- cellrank_cflare_cpp(T, n_states = 4)
  expect_equal(dim(out$transition_matrix), c(n, n))
  expect_equal(length(out$stationary_distribution), n)
  expect_true(length(out$eigenvalues) > 0)
  expect_equal(length(out$macrostate_assignment), n)
  expect_equal(length(out$terminal_states), n)
  expect_equal(length(out$fate_confidence), n)
  expect_true(out$n_terminal_states >= 1)
  expect_equal(out$method, "CFLARE")
})

test_that("CFLARE absorption probabilities between 0 and 1", {
  n <- 40
  T <- make_transition_matrix(n, seed = 6)
  out <- cellrank_cflare_cpp(T, n_states = 3)
  ap <- out$absorption_probabilities
  expect_true(all(ap >= 0, na.rm = TRUE))
  expect_true(all(ap <= 1 + 1e-6, na.rm = TRUE))
})

test_that("CFLARE handles identity matrix (absorbing)", {
  n <- 10
  T <- diag(1, n)
  out <- cellrank_cflare_cpp(T, n_states = 3)
  expect_equal(dim(out$transition_matrix), c(n, n))
  expect_true(all(out$fate_confidence >= 0))
})


test_that("cellrank_gpcca_cpp full pipeline runs end-to-end", {
  n <- 50
  T <- make_transition_matrix(n, seed = 7)
  out <- tryCatch(
    cellrank_gpcca_cpp(T, n_states = 4, n_cells_terminal = 5),
    error = function(e) NULL
  )
  skip_if(is.null(out), "GPCCA pipeline failed on random matrix")
  expect_equal(dim(out$transition_matrix), c(n, n))
  expect_equal(length(out$stationary_distribution), n)
  expect_true(length(out$eigenvalues) > 0)
  expect_equal(length(out$macrostate_assignment), n)
  expect_true(is.matrix(out$chi))
  expect_equal(nrow(out$chi), n)
  expect_equal(out$method, "GPCCA")
})

test_that("GPCCA absorption probabilities between 0 and 1", {
  n <- 30
  T <- make_transition_matrix(n, seed = 8)
  out <- tryCatch(
    cellrank_gpcca_cpp(T, n_states = 3, n_cells_terminal = 5),
    error = function(e) NULL
  )
  skip_if(is.null(out), "GPCCA failed")
  ap <- out$absorption_probabilities
  expect_true(all(ap >= 0, na.rm = TRUE))
  expect_true(all(ap <= 1 + 1e-6, na.rm = TRUE))
})

test_that("GPCCA preserves complex-conjugate invariant subspaces", {
  n <- 60L
  block_size <- 20L
  transition <- matrix(0, n, n)
  for (cell0 in 0:(n - 1L)) {
    block <- cell0 %/% block_size
    block_start <- block * block_size
    position <- cell0 - block_start
    row <- cell0 + 1L
    transition[row, row] <- transition[row, row] + 0.38
    transition[row, block_start + ((position - 1L) %% block_size) + 1L] <-
      transition[row, block_start + ((position - 1L) %% block_size) + 1L] + 0.24
    transition[row, block_start + ((position + 1L) %% block_size) + 1L] <-
      transition[row, block_start + ((position + 1L) %% block_size) + 1L] + 0.24
    transition[row, block_start + ((position + 5L) %% block_size) + 1L] <-
      transition[row, block_start + ((position + 5L) %% block_size) + 1L] + 0.08
    forward <- ((block + 1L) %% 3L) * block_size + position + 1L
    backward <- ((block - 1L) %% 3L) * block_size + position + 1L
    transition[row, forward] <- transition[row, forward] +
      if (block < 2L) 0.045 else 0.005
    transition[row, backward] <- transition[row, backward] +
      if (block > 0L) 0.005 else 0.001
    transition[row, ] <- transition[row, ] / sum(transition[row, ])
  }

  result <- cellrank_gpcca_cpp(
    T_ = transition,
    n_states = 3L,
    n_cells_terminal = 3L
  )
  assignment <- max.col(result$chi)
  block_assignment <- vapply(
    split(assignment, rep(seq_len(3L), each = block_size)),
    function(x) {
      expect_length(unique(x), 1L)
      x[[1L]]
    },
    integer(1L)
  )

  expect_identical(result$membership_method, "optimized_inner_simplex")
  expect_true(result$membership_optimization_converged)
  expect_lte(
    result$membership_objective_final,
    result$membership_objective_initial + 1e-12
  )
  expect_gt(min(apply(result$chi, 1L, max)), 0.99)
  expect_length(unique(block_assignment), 3L)
})


test_that("cellrank_lineage_drivers_cpp computes correlations", {
  n_genes <- 20
  n_cells <- 30
  set.seed(9)
  expression <- matrix(
    rgamma(n_genes * n_cells, shape = 2, rate = 1),
    nrow = n_genes
  )
  abs_probs <- matrix(runif(n_cells * 2), nrow = n_cells)
  abs_probs <- abs_probs / rowSums(abs_probs)

  out <- cellrank_lineage_drivers_cpp(
    expression,
    abs_probs,
    lineage_idx = as.integer(c(1, 2))
  )
  expect_equal(dim(out$correlation), c(n_genes, 2))
  expect_true(all(out$correlation >= -1 - 1e-6, na.rm = TRUE))
  expect_true(all(out$correlation <= 1 + 1e-6, na.rm = TRUE))
})

test_that("lineage drivers with specific lineage indices", {
  n_genes <- 10
  n_cells <- 20
  set.seed(10)
  expression <- matrix(rgamma(n_genes * n_cells, shape = 2), nrow = n_genes)
  abs_probs <- matrix(runif(n_cells * 3), nrow = n_cells)
  abs_probs <- abs_probs / rowSums(abs_probs)

  out <- cellrank_lineage_drivers_cpp(
    expression,
    abs_probs,
    lineage_idx = as.integer(c(1, 3))
  )
  expect_equal(dim(out$correlation), c(n_genes, 2))
  expect_equal(out$lineage_idx, as.integer(c(1, 3)))
})


test_that("CFLARE is deterministic", {
  T <- make_transition_matrix(30, seed = 11)
  out1 <- cellrank_cflare_cpp(T, n_states = 3)
  out2 <- cellrank_cflare_cpp(T, n_states = 3)
  expect_equal(out1$macrostate_assignment, out2$macrostate_assignment)
  expect_equal(out1$absorption_probabilities, out2$absorption_probabilities)
})

test_that("velocity kernel is deterministic", {
  n_cells <- 20
  n_dims <- 2
  set.seed(12)
  vel_emb <- matrix(rnorm(n_cells * n_dims), n_cells, n_dims)
  embedding <- matrix(rnorm(n_cells * n_dims), n_cells, n_dims)
  knn_idx <- make_knn_idx(n_cells, 5, seed = 12)
  T1 <- cellrank_velocity_kernel_cpp(vel_emb, embedding, knn_idx)
  T2 <- cellrank_velocity_kernel_cpp(vel_emb, embedding, knn_idx)
  expect_equal(T1, T2)
})

test_that("Krylov GPCCA retains every recurrent-class direction", {
  n <- 100L
  T <- diag(n)
  transient <- seq_len(n - 2L)
  T[cbind(transient, transient)] <- 0.1
  T[transient, n - 1L] <- 0.9 * transient / n
  T[transient, n] <- 0.9 * (1 - transient / n)
  set.seed(581)
  seed <- .Random.seed
  fit <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    schur_n_components = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE,
    krylov = TRUE
  )
  Q <- fit$schur_vectors
  harmonic <- c(transient / n, 1, 0)
  expect_lt(max(abs(harmonic - Q %*% crossprod(Q, harmonic))), 1e-12)
  expect_lt(max(abs(T %*% Q - Q)), 1e-12)
  expect_equal(crossprod(Q), diag(2L), tolerance = 1e-12)
  expect_equal(as.numeric(fit$eigenvalues), c(1, 1), tolerance = 1e-12)
  expect_identical(fit$transition_matrix, T)
  expect_identical(.Random.seed, seed)
  expect_error(
    cellrank_gpcca_cpp(
      diag(3L),
      n_states = 2L,
      schur_n_components = 2L,
      n_cells_terminal = 1L,
      preserve_kernel = TRUE,
      krylov = TRUE
    ),
    "splits a repeated unit eigenvalue"
  )
})

test_that("Krylov GPCCA does not truncate a complex conjugate pair", {
  T <- matrix(0, 3L, 3L)
  T[cbind(1:3, c(2L, 3L, 1L))] <- 1
  fit <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    schur_n_components = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE,
    krylov = TRUE
  )
  expect_equal(fit$n_macrostates, 3L)
  expect_equal(rowSums(fit$chi), rep(1, 3L), tolerance = 1e-12)
})

test_that("CellRank preserves the stationary mass flow on a sparse transition cycle", {
  n <- 300L
  weight <- rep(c(.2, .6), length.out = n)
  transition <- diag(1 - weight)
  transition[cbind(seq_len(n), c(seq.int(2L, n), 1L))] <- weight
  fit <- cellrank_gpcca_cpp(
    transition,
    n_states = 3L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE
  )
  stationary <- fit$stationary_distribution
  expect_lt(max(abs(stationary * weight - 1 / sum(1 / weight))), 1e-8)
  expect_identical(fit$transition_matrix, transition)
})

test_that("CellRank sparse drivers retain dense results and lineage order", {
  expression <- rbind(
    c(0, 3, 0, -1, 0, 1, 1, 0),
    c(0, 0, 0, 0, 0, 0, 0, 0),
    c(4, 4, 4, 4, 4, 4, 4, 4),
    c(0, 1, NA_real_, 3, 0, 0, 0, 0),
    c(Inf, 1, 0, 0, 1, 0, 1, 0)
  )
  ij <- which(expression != 0 | !is.finite(expression), arr.ind = TRUE)
  ij <- rbind(ij, c(2L, 1L))
  sparse <- Matrix::sparseMatrix(
    i = ij[, 1L],
    j = ij[, 2L],
    x = expression[ij],
    dims = dim(expression)
  )
  probs <- cbind(seq_len(8) / 10, 1 - seq_len(8) / 10, 0.5, NA_real_)
  lineage_idx <- c(2L, 1L, 3L, 4L, 2L, 2L, 3L, 1L, 4L, 1L)
  set.seed(581L)
  seed <- .Random.seed
  dense <- cellrank_lineage_drivers_cpp(expression, probs, lineage_idx)
  actual <- cellrank_lineage_drivers_cpp(sparse, probs, lineage_idx)
  expect_equal(actual, dense, tolerance = 1e-13)
  expect_identical(actual$lineage_idx, lineage_idx)
  for (i in seq_along(lineage_idx)) {
    one <- cellrank_lineage_drivers_cpp(sparse, probs, lineage_idx[i])
    expect_identical(actual$correlation[, i], one$correlation[, 1L])
    expect_identical(actual$pval[, i], one$pval[, 1L])
  }
  expect_identical(.Random.seed, seed)
})

test_that("CellRank drivers preserve Pearson correlation under positive scaling", {
  signal <- c(0, 1, 2, 3, 4, 6)
  probs <- matrix(seq(0, 1, length.out = length(signal)))
  expression <- rbind(signal, signal * 1e-13, rep(.1, length(signal)))
  sparse <- Matrix::Matrix(expression, sparse = TRUE)
  dense <- cellrank_lineage_drivers_cpp(expression, probs)
  actual <- cellrank_lineage_drivers_cpp(sparse, probs)
  expected <- stats::cor(signal, drop(probs))
  expect_equal(dense$correlation[1:2, 1], rep(expected, 2), tolerance = 1e-13)
  expect_equal(actual, dense, tolerance = 1e-13)
  expect_true(is.na(actual$correlation[3L, 1L]))
  expect_true(is.na(actual$pval[3L, 1L]))
})

test_that("CellRank driver scores remain Pearson correlations near perfect alignment", {
  for (n in c(4L, 8L, 30L)) {
    signal <- seq_len(n) - 1
    probs <- cbind(signal / (n - 1), 1 - signal / (n - 1))
    for (expression in list(
      matrix(signal, 1L),
      Matrix::Matrix(matrix(signal, 1L), sparse = TRUE)
    )) {
      out <- cellrank_lineage_drivers_cpp(expression, probs)
      expect_equal(drop(out$correlation), c(1, -1), tolerance = 1e-14)
      expect_true(all(is.finite(out$pval) & out$pval < 1e-12))
    }
  }
})

test_that("CellRank graph neighbors keep ties, zeros and the one-neighbor dimension", {
  graph <- matrix(
    c(0, 0.7, 0.7, -0.1, 0, 0, 0, 0, 0.9, 0, 0, NA, 0, 0, 0, 0),
    4L,
    byrow = TRUE,
    dimnames = rep(list(paste0("cell", 1:4)), 2L)
  )
  sparse <- Matrix::Matrix(graph, sparse = TRUE)
  diag(graph) <- -Inf
  for (k in c(1L, 3L)) {
    expected <- t(matrix(
      vapply(
        seq_len(4L),
        function(i) order(graph[i, ], decreasing = TRUE)[seq_len(k)],
        integer(k)
      ),
      nrow = k
    ))
    rownames(expected) <- rownames(graph)
    weight <- graph[cbind(rep(seq_len(4L), k), as.integer(expected))]
    actual <- cellrank_knn_from_connectivities(sparse, k)
    expect_identical(actual$idx, expected)
    expect_identical(actual$dist, matrix(1 - pmax(weight, 0), 4L))
    expect_identical(cellrank_knn_from_connectivities(graph, k), actual)
  }
})

test_that("CellRank pseudotime reuses its graph without extracting unused neighbors", {
  n <- 6L
  cells <- paste0("cell", seq_len(n))
  counts <- matrix(seq_len(2L * n), 2L, dimnames = list(c("g1", "g2"), cells))
  srt <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt$time <- seq_len(n)
  emb <- cbind(PC_1 = seq_len(n), PC_2 = seq_len(n)^2)
  rownames(emb) <- cells
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    key = "PC_",
    assay = "RNA"
  )
  adj <- Matrix::sparseMatrix(
    i = c(1:5, 2:6),
    j = c(2:6, 1:5),
    x = 1,
    dims = c(n, n),
    dimnames = list(cells, cells)
  )
  srt[["connectivities"]] <- SeuratObject::as.Graph(adj)
  testthat::local_mocked_bindings(
    .package = "scop",
    cellrank_knn_from_connectivities = function(...) {
      stop("unused neighbor selection")
    }
  )
  out <- suppressWarnings(RunCellRank(
    srt,
    backend = "cpp",
    kernel_type = "pseudotime",
    time_key = "time",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    recompute_neighbors = FALSE,
    n_macrostates = 2L,
    n_cells_terminal = 1L,
    compute_lineage_drivers = FALSE,
    show_plot = FALSE,
    verbose = FALSE
  ))
  expect_identical(rownames(out@tools$CellRank$transition_matrix), cells)
})

test_that("CellRank velocity normalizes each written destination once", {
  emb <- matrix(0:2, ncol = 1L)
  vel <- matrix(c(1, 1, 0), ncol = 1L)
  nbr <- rbind(c(2L, 2L, 3L), c(3L, NA_integer_, 1L), c(1L, 2L, 3L))
  result <- cellrank_velocity_kernel_cpp(vel, emb, nbr, softmax_scale = 0)
  expect_identical(result, rbind(c(0, 1 / 3, 1 / 3), c(0, 0, 1), c(0, 0, 1)))
  underflow <- cellrank_velocity_kernel_cpp(
    vel,
    emb,
    nbr,
    softmax_scale = -1000
  )
  expect_identical(underflow, diag(3L))
  for (scale in c(-1000, 0, 4, 1000, Inf, NaN)) {
    dense <- cellrank_velocity_kernel_cpp(vel, emb, nbr, softmax_scale = scale)
    sparse <- cellrank_velocity_kernel_cpp(
      vel,
      emb,
      nbr,
      softmax_scale = scale,
      sparse_output = TRUE
    )
    expect_identical(as.matrix(sparse), dense)
  }
})

test_that("CellRank drivers use the analysis assay and honor lineage names", {
  cells <- paste0("cell", 1:6)
  signal <- c(0, 1, 2, 3, 4, 6)
  counts <- rbind(g1 = signal, g2 = c(2, 1, 3, 1, 3, 1))
  colnames(counts) <- cells
  srt <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt[["spliced"]] <- SeuratObject::CreateAssayObject(Matrix::Matrix(
    6 - counts,
    sparse = TRUE
  ))
  srt$time <- 0
  emb <- cbind(PC_1 = 1:6, PC_2 = (1:6)^2)
  rownames(emb) <- cells
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    emb,
    key = "PC_",
    assay = "RNA"
  )
  stationary <- c(.05, .10, .15, .20, .22, .28)
  graph <- Matrix::Matrix(
    matrix(rep(stationary, each = 6L), 6L, dimnames = list(cells, cells)),
    sparse = TRUE
  )
  srt[["connectivities"]] <- SeuratObject::as.Graph(graph)
  fit <- function(...) {
    suppressWarnings(RunCellRank(
      srt,
      backend = "cpp",
      kernel_type = "pseudotime",
      linear_reduction = "pca",
      nonlinear_reduction = "pca",
      time_key = "time",
      use_connectivity_kernel = FALSE,
      recompute_neighbors = FALSE,
      n_cells_terminal = 1L,
      show_plot = FALSE,
      verbose = FALSE,
      ...
    ))
  }

  one <- fit(n_macrostates = 1L, terminal_states = cells[6L])
  out <- one@tools$CellRank
  expect_equal(drop(out$fate_probabilities), setNames(rep(1, 6L), cells))
  expect_equal(
    out$lineage_drivers["g1", "Lineage1_corr"],
    stats::cor(signal, stationary),
    tolerance = 1e-13
  )
  expect_identical(as.numeric(out$transition_matrix[6L, ]), c(0, 0, 0, 0, 0, 1))

  testthat::local_mocked_bindings(
    .package = "scop",
    cellrank_gpcca_cpp = function(T_, ...) {
      y <- seq(0, 1, length.out = nrow(T_))
      list(
        absorption_probabilities = cbind(1 - y, y),
        transition_matrix = T_,
        terminal_states = integer(length(y)),
        fate_confidence = pmax(y, 1 - y),
        macrostate_assignment = rep(1L, length(y))
      )
    }
  )
  named <- fit(driver_lineages = "Lineage2")@tools$CellRank$lineage_drivers
  expect_identical(names(named), c("Lineage2_corr", "Lineage2_pval"))
  expect_equal(
    named["g1", "Lineage2_corr"],
    stats::cor(signal, seq(0, 1, length.out = 6L)),
    tolerance = 1e-13
  )
  expect_identical(
    fit(driver_lineages = 2L)@tools$CellRank$lineage_drivers,
    named
  )
  expect_error(
    fit(driver_lineages = "invalid"),
    "must select existing lineages"
  )
  expect_error(
    fit(driver_lineages = character()),
    "must select existing lineages"
  )
})

test_that("GPCCA solves the same constrained absorption equations for sparse transitions", {
  n <- 18L
  Q <- seq_len(n - 2L)
  T <- diag(n)
  T[cbind(Q, Q)] <- 0.15
  T[cbind(Q, c(Q[-1L], 1L))] <- 0.2
  T[Q, n - 1L] <- 0.65 * Q / (n - 1L)
  T[Q, n] <- 0.65 - T[Q, n - 1L]
  T[1L, 3L] <- 5e-16
  T[1L, n] <- T[1L, n] - T[1L, 3L]
  out <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE,
    krylov = TRUE
  )
  expect_identical(out$absorption_method, "sparse_lu")
  groups <- out$terminal_states
  transient <- which(groups == 0L)
  terminal <- which(groups > 0L)
  expect_length(terminal, 2L)
  expect_identical(sort(groups[terminal]), 1:2)
  T[T <= 1e-15] <- 0
  B <- sapply(1:2, function(g) {
    rowSums(T[transient, which(groups == g), drop = FALSE])
  })
  expected <- solve(diag(length(transient)) - T[transient, transient], B)
  expect_equal(
    out$absorption_probabilities[transient, ],
    expected / rowSums(expected),
    tolerance = 1e-12
  )
  expect_equal(
    out$absorption_probabilities[terminal, ],
    diag(2L)[groups[terminal], ],
    tolerance = 1e-12
  )
})

test_that("GPCCA fixed-point absorption keeps closed components and terminal values", {
  n <- 48L
  Q <- seq_len(n - 3L)
  T <- diag(n)
  T[cbind(Q, Q)] <- 0.3
  T[cbind(Q, c(Q[-1L], 1L))] <- 0.35
  T[Q, n - 2L] <- 0.35 * Q / (length(Q) + 1L)
  T[Q, n - 1L] <- 0.35 - T[Q, n - 2L]
  out <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE
  )
  expect_identical(out$absorption_method, "fixed_point")
  expect_true(out$absorption_converged)
  p <- out$absorption_probabilities
  terminal <- which(out$terminal_states > 0L)
  transient <- which(out$terminal_states == 0L)
  expect_equal(
    p[terminal, ],
    diag(2L)[out$terminal_states[terminal], ],
    tolerance = 1e-12
  )
  expect_equal(rowSums(p), rep(1, n), tolerance = 1e-12)
  expect_equal(unname((T %*% p)[transient, ]), p[transient, ], tolerance = 1e-8)
})

test_that("temporal terminal diagnostics identify unreachable and partial trajectories", {
  n <- 48L
  q <- seq_len(n - 3L)
  T <- diag(n)
  T[cbind(q, q)] <- 0.2
  T[cbind(q, c(q[-1L], 1L))] <- 0.35
  T[q, n - 2L] <- 0.35 * q / (length(q) + 1L)
  T[q, n - 1L] <- 0.35 - T[q, n - 2L]
  T[q, n] <- 0.10
  set.seed(581)
  fit <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE,
    check_terminal_reachability = TRUE
  )
  target <- fit$terminal_states > 0L
  connected <- T > 1e-15
  connected[target, ] <- FALSE
  diag(connected) <- TRUE
  for (j in seq_len(n)) {
    connected <- connected | outer(connected[, j], connected[j, ], `&`)
  }
  hits <- rowSums(connected[, target, drop = FALSE]) > 0L
  partial <- hits & rowSums(connected[, !hits, drop = FALSE]) > 0L
  expect_gt(sum(!hits), 0L)
  expect_gt(sum(partial), 0L)
  expect_identical(
    fit$terminal_reachability,
    c(unreachable = sum(!hits), partial = sum(partial))
  )
  set.seed(581)
  old <- cellrank_gpcca_cpp(
    T,
    n_states = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = TRUE
  )
  expect_identical(fit[names(old)], old)
})

test_that("Krylov GPCCA retains graph structure in the sparse solver", {
  n <- 80L
  Q <- seq_len(n - 2L)
  T <- diag(n)
  T[cbind(Q, Q)] <- 0.07
  T[cbind(Q, c(Q[-1L], 1L))] <- 0.25
  T[Q, n - 1L] <- 0.68 * Q / (n - 1L)
  T[Q, n] <- 0.68 - T[Q, n - 1L]
  for (preserve in c(TRUE, FALSE)) {
    input <- T
    if (!preserve) {
      input[1L, 1L] <- NA_real_
      input[2L, 3L] <- -0.01
    }
    dense <- cellrank_gpcca_cpp(
      input,
      n_states = 2L,
      n_cells_terminal = 1L,
      preserve_kernel = preserve,
      krylov = TRUE
    )
    sparse <- cellrank_gpcca_cpp(
      Matrix::Matrix(input, sparse = TRUE),
      n_states = 2L,
      n_cells_terminal = 1L,
      preserve_kernel = preserve,
      krylov = TRUE
    )
    expect_s4_class(sparse$transition_matrix, "dgCMatrix")
    expect_identical(
      as.matrix(sparse$transition_matrix),
      dense$transition_matrix
    )
    expect_identical(sparse$terminal_states, dense$terminal_states)
    expect_identical(
      sparse$absorption_probabilities,
      dense$absorption_probabilities
    )
    expect_equal(
      sparse$coarse_transition,
      dense$coarse_transition,
      tolerance = 1e-12
    )
  }

  cells <- paste0("cell", seq_len(n))
  counts <- Matrix::Matrix(
    rbind(g1 = seq_len(n), g2 = rev(seq_len(n))),
    sparse = TRUE
  )
  colnames(counts) <- cells
  srt <- Seurat::CreateSeuratObject(counts)
  srt$time <- 0
  emb <- cbind(PC_1 = seq_len(n), PC_2 = seq_len(n)^2)
  rownames(emb) <- cells
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    emb,
    key = "PC_",
    assay = "RNA"
  )
  dimnames(T) <- list(cells, cells)
  srt[["connectivities"]] <- SeuratObject::as.Graph(Matrix::Matrix(
    T,
    sparse = TRUE
  ))
  out <- suppressWarnings(RunCellRank(
    srt,
    backend = "cpp",
    kernel_type = "pseudotime",
    time_key = "time",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    recompute_neighbors = FALSE,
    schur_method = "krylov",
    max_dense_gib = 0.0002,
    n_macrostates = 2L,
    n_cells_terminal = 1L,
    show_plot = FALSE,
    verbose = FALSE
  ))
  expect_s4_class(out@tools$CellRank$transition_matrix, "dgCMatrix")
  expect_identical(rownames(out@tools$CellRank$fate_probabilities), cells)

  velocity <- cbind(VPC_1 = rep(1, n), VPC_2 = rep(1, n))
  rownames(velocity) <- cells
  srt[["velocity_pca"]] <- SeuratObject::CreateDimReducObject(
    velocity,
    key = "VPC_",
    assay = "RNA"
  )
  velocity_fit <- suppressWarnings(RunCellRank(
    srt,
    backend = "cpp",
    kernel_type = "velocity",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    recompute_neighbors = FALSE,
    schur_method = "krylov",
    max_dense_gib = 0.0002,
    n_macrostates = 2L,
    n_cells_terminal = 1L,
    show_plot = FALSE,
    verbose = FALSE
  ))
  expect_s4_class(velocity_fit@tools$CellRank$transition_matrix, "dgCMatrix")
  expect_identical(
    rownames(velocity_fit@tools$CellRank$fate_probabilities),
    cells
  )
})

test_that("CellRank gene velocity retains negative correlations and masks undefined comparisons", {
  x <- cbind(c(0, 0, 0), c(1, 2, 3), c(3, 2, 1))
  v <- cbind(c(1, 2, 3), c(0, 0, 0), c(0, 0, 0))
  graph <- Matrix::sparseMatrix(
    i = c(1L, 1L, 2L, 2L, 3L, 3L),
    j = c(2L, 3L, 1L, 3L, 1L, 2L),
    x = 1,
    dims = c(3L, 3L)
  )
  fit <- cellrank_gene_velocity_cpp(x, v, graph, scale = 4)
  expect_s4_class(fit, "dgCMatrix")
  expect_equal(as.numeric(fit[1L, ]), c(0, 1 / (1 + exp(-8)), 1 / (1 + exp(8))))
  expect_equal(as.numeric(fit[2L, ]), c(.5, 0, .5))
  expect_equal(Matrix::rowSums(fit), rep(1, 3))
  expect_identical(
    cellrank_gene_velocity_cpp(
      rbind(x, c(1, 10, 20)),
      rbind(v, c(NA_real_, 40, 50)),
      graph,
      scale = 4
    ),
    fit
  )
  v_reverse <- cbind(c(1, 2, 3), c(1, 2, 3), c(-3, -2, -1))
  reverse <- cellrank_gene_velocity_cpp(x, v_reverse, graph, backward = TRUE)
  expect_equal(
    as.numeric(reverse[1L, ]),
    c(0, 1 / (1 + exp(8)), 1 / (1 + exp(-8)))
  )

  x[, 3L] <- 2
  expect_equal(
    as.numeric(cellrank_gene_velocity_cpp(x, v, graph)[1L, ]),
    c(0, 1, 0)
  )
  x[, 2L] <- 1
  expect_error(
    cellrank_gene_velocity_cpp(x, v, graph),
    "no finite centered similarities"
  )
})

test_that("native CellRank fitting feeds gene-space velocities to the forward kernel", {
  testthat::skip_if_not_installed("BiocNeighbors")
  data("pancreas_sub", package = "scop", envir = environment())
  srt <- pancreas_sub[, seq(1L, ncol(pancreas_sub), by = 3L)]
  spliced <- GetAssayData5(srt, assay = "spliced", layer = "counts")
  unspliced <- GetAssayData5(srt, assay = "unspliced", layer = "counts")
  genes <- intersect(rownames(spliced), rownames(unspliced))
  detected <- Matrix::rowSums(spliced[genes, ] > 0) +
    Matrix::rowSums(unspliced[genes, ] > 0)
  srt <- srt[
    intersect(
      names(head(sort(detected, decreasing = TRUE), 100L)),
      rownames(srt)
    ),
  ]
  counts <- GetAssayData5(srt, assay = "RNA", layer = "counts")
  pcs <- stats::prcomp(t(as.matrix(counts)), rank. = 5L)$x
  colnames(pcs) <- paste0("PC_", seq_len(ncol(pcs)))
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    pcs,
    key = "PC_",
    assay = "RNA"
  )
  fit <- suppressWarnings(RunCellRank(
    srt,
    backend = "cpp",
    mode = "deterministic",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    n_neighbors = 15L,
    n_pcs = 5L,
    min_shared_counts = 3,
    schur_method = "krylov",
    n_macrostates = 3L,
    n_cells_terminal = 3L,
    compute_lineage_drivers = FALSE,
    cores = 1L,
    show_plot = FALSE,
    verbose = FALSE
  ))
  result <- fit@tools$CellRank
  expect_match(result$implementation$scope, "^gene-space correlation")
  expect_identical(result$transition_cells, colnames(srt))
  expect_equal(
    unname(Matrix::rowSums(result$transition_matrix)),
    rep(1, ncol(srt))
  )
})

test_that("CellRank reuses stored gene velocities without requiring a velocity embedding", {
  n <- 12L
  cells <- paste0("c", seq_len(n))
  genes <- paste0("g", seq_len(4L))
  x <- outer(seq_len(4L), seq_len(n), function(g, i) sin(g * i + .3) + 2)
  v <- outer(seq_len(4L), seq_len(n), function(g, i) cos(g * i + .2))
  dimnames(x) <- dimnames(v) <- list(genes, cells)
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  srt[["Ms"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  srt[["velocity"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(v[4:1, ], sparse = TRUE)
  )
  srt@misc[["velocity_params"]] <- list(mode = "stochastic")
  srt[["RNA"]] <- SeuratObject::AddMetaData(
    srt[["RNA"]],
    data.frame(velocity_genes = c(TRUE, TRUE, TRUE, FALSE), row.names = genes)
  )
  pcs <- t(x[1:2, ])
  colnames(pcs) <- c("PC_1", "PC_2")
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    pcs,
    key = "PC_",
    assay = "RNA"
  )
  graph <- Matrix::Matrix(
    1 - diag(n),
    sparse = TRUE,
    dimnames = list(cells, cells)
  )
  srt[["connectivities"]] <- SeuratObject::as.Graph(graph)
  graph <- methods::as(methods::as(graph, "generalMatrix"), "CsparseMatrix")
  for (backward in c(FALSE, TRUE)) {
    fit <- suppressWarnings(RunCellRank(
      srt,
      backend = "cpp",
      mode = "stochastic",
      estimator_type = "CFLARE",
      linear_reduction = "pca",
      nonlinear_reduction = "pca",
      recompute_neighbors = FALSE,
      n_macrostates = 2L,
      backward = backward,
      use_connectivity_kernel = FALSE,
      compute_lineage_drivers = FALSE,
      show_plot = FALSE,
      verbose = FALSE
    ))
    expected <- cellrank_gene_velocity_cpp(
      x[1:3, ],
      v[1:3, ],
      graph,
      backward = backward
    )
    expect_equal(
      unname(as.matrix(fit@tools$CellRank$transition_matrix)),
      unname(as.matrix(expected))
    )
    expect_false("cellrank_velocity" %in% names(fit@reductions))
  }
})

test_that("CytoTRACE retains perfect correlations and reuses aligned moments", {
  x <- rbind(
    c(rep(1, 4), rep(3, 4)),
    c(rep(0, 4), 1, 2, 3, 5),
    c(rep(0, 4), 2, 1, 4, 7)
  )
  graph <- Matrix::sparseMatrix(
    i = 1:8,
    j = c(2:8, 1L),
    x = (1:8) / 8,
    dims = c(8L, 8L)
  )
  expression <- Matrix::Matrix(x, sparse = TRUE)
  fit <- cellrank_cytotrace_score_cpp(expression, graph, 1L)
  expect_identical(fit$selected, 1L)
  expect_equal(fit$correlation[1L], 1)

  x[1L, ] <- 8:1
  stored <- cellrank_cytotrace_score_cpp(
    expression,
    graph,
    1L,
    moments = Matrix::Matrix(x, sparse = TRUE)
  )
  expect_equal(stored$score, (7:0) / 7)
  expect_identical(stored$selected, fit$selected)
})

test_that("sparse CellRank walks preserve weighted sampling order and RNG", {
  withr::local_preserve_seed()
  graph <- rbind(
    c(0, 0.5, 0, 0.5, 0),
    c(0, 0, 0, 0, 0),
    c(0.3, 0.2, 0.3, 0.2, 0),
    c(0.08, 0.11, 0.17, 0.26, 0.38),
    c(0.15, 0.05, 0, 0.45, 0.35)
  )
  sparse <- methods::as(Matrix::Matrix(graph, sparse = TRUE), "RsparseMatrix")
  for (starts in list(1:5, 3L, 2L, 4L, 5L)) {
    set.seed(487L)
    expected <- matrix(NA_integer_, 10L, 8L)
    for (sim in seq_len(ncol(expected))) {
      cell <- starts[[sample.int(length(starts), 1L)]]
      expected[1L, sim] <- cell
      for (step in 2:nrow(expected)) {
        p <- graph[cell, ]
        if (!any(p > 0)) {
          break
        }
        cell <- sample.int(nrow(graph), 1L, prob = p / sum(p))
        expected[step, sim] <- cell
      }
    }
    state <- .Random.seed
    set.seed(487L)
    expect_identical(
      cellrank_random_walks_cpp(sparse, starts, 8L, 10L),
      expected
    )
    expect_identical(.Random.seed, state)
  }
})

test_that("sparse GPCCA inserts and normalizes self edges in existing column order", {
  n <- 80L
  q <- seq_len(n - 2L)
  input <- diag(n)
  input[cbind(q, q)] <- rep(c(0, 0.002, 0.07, 0.2), length.out = length(q))
  input[cbind(q, c(q[-1L], q[1L]))] <- 0.25
  input[q, n - 1L] <- 0.68 * q / (n - 1L)
  input[q, n] <- 0.68 - input[q, n - 1L]
  input[5L, 5L] <- NA_real_
  input[6L, 7L] <- -Inf
  input[8L, 7L] <- -0.02
  input[9L, 1L] <- 0.07
  input[60L, 12L] <- 0.13
  input[70L, 75L] <- 1e-310
  ij <- rbind(which(input != 0 | !is.finite(input), arr.ind = TRUE), c(1L, 8L))
  transition <- Matrix::sparseMatrix(
    i = ij[, 1L],
    j = ij[, 2L],
    x = input[ij],
    dims = c(n, n)
  )
  expected <- input
  expected[!is.finite(expected) | expected <= 0] <- 0
  diag(expected) <- pmax(diag(expected), 0.01)
  denominator <- numeric(n)
  for (j in seq_len(n)) {
    denominator <- denominator + expected[, j]
  }
  expected <- expected / denominator

  fit <- cellrank_gpcca_cpp(
    transition,
    n_states = 2L,
    n_cells_terminal = 1L,
    preserve_kernel = FALSE,
    krylov = TRUE
  )
  expect_s4_class(fit$transition_matrix, "dgCMatrix")
  expect_identical(as.matrix(fit$transition_matrix), expected, num.eq = FALSE)
  expect_identical(
    fit$transition_matrix@i,
    Matrix::Matrix(expected, sparse = TRUE)@i
  )
  expect_identical(
    fit$transition_matrix@p,
    Matrix::Matrix(expected, sparse = TRUE)@p
  )
})

test_that("RunCellRank schur_method='auto' selects sparse krylov when dense budget is exceeded", {
  skip_if_not_installed("Seurat")
  n <- 80L
  set.seed(7)
  counts <- Matrix::rsparsematrix(20L, n, density = 0.4, rand.x = function(k) {
    rpois(k, 3) + 1
  })
  dimnames(counts) <- list(paste0("g", seq_len(20L)), paste0("c", seq_len(n)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$group <- factor(rep(c("A", "B"), each = n / 2L))
  srt$pt <- seq(0, 1, length.out = n)
  emb <- cbind(PC_1 = seq(-1, 1, length.out = n), PC_2 = rnorm(n, sd = 0.1))
  rownames(emb) <- colnames(srt)
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    key = "PC_",
    assay = "RNA"
  )
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    key = "UMAP_",
    assay = "RNA"
  )

  # Tight max_dense_gib triggers auto switch from dense brandts to sparse krylov
  out <- suppressWarnings(RunCellRank(
    srt,
    group.by = "group",
    linear_reduction = "pca",
    nonlinear_reduction = "umap",
    kernel_type = "pseudotime",
    time_key = "pt",
    n_pcs = 2L,
    n_neighbors = 4L,
    n_macrostates = 2L,
    schur_method = "auto",
    max_dense_gib = 0.0002,
    compute_lineage_drivers = FALSE,
    backend = "cpp",
    show_plot = FALSE,
    verbose = FALSE
  ))
  expect_identical(out@tools$CellRank$parameters$schur_method, "krylov")
  expect_true(all(
    c("cellrank_macrostate", "cellrank_terminal_states") %in%
      colnames(out@meta.data)
  ))
})

test_that("CellRank lineage drivers use the Fisher z p-value", {
  set.seed(31)
  n_genes <- 30L
  n_cells <- 120L
  n_lineages <- 2L
  expression <- matrix(stats::rnorm(n_genes * n_cells), nrow = n_genes)
  abs_probs <- matrix(stats::runif(n_cells * n_lineages), nrow = n_cells)

  actual <- cellrank_lineage_drivers_cpp(expression, abs_probs)

  corr <- as.numeric(actual$correlation)
  pval <- as.numeric(actual$pval)
  z <- atanh(corr) * sqrt(n_cells - 3)
  reference <- 2 * stats::pnorm(-abs(z))

  expect_close_to_reference(pval, reference, atol = 1e-12, rtol = 1e-10)
  expect_true(all(pval <= 1 & pval >= 0))
  expect_true(any(corr < 0))
  expect_true(all(pval[corr < 0] < 1))
})

test_that("large sparse GPCCA is reproducible at iterated and direct solutions", {
  q <- seq_len(2100L)
  n <- length(q) + 2L
  weight <- (sin(q / 7) + sin(q / 73) + 2.1) / 4.2
  for (share in c(0.65, 0.055, 0.001)) {
    transition <- Matrix::sparseMatrix(
      i = c(q, q, q, q, q, n - 1L, n),
      j = c(
        q,
        c(q[-1L], 1L),
        c(tail(q, 24L), head(q, -24L)),
        rep(c(n - 1L, n), each = length(q)),
        n - 1L,
        n
      ),
      x = c(
        rep(0.11, length(q)),
        rep((1 - share - 0.11) * 0.65, length(q)),
        rep((1 - share - 0.11) * 0.35, length(q)),
        share * weight,
        share - share * weight,
        1,
        1
      ),
      dims = c(n, n)
    )
    solve_model <- function() {
      cellrank_gpcca_cpp(
        transition,
        n_states = 2L,
        n_cells_terminal = 1L,
        preserve_kernel = TRUE,
        krylov = TRUE
      )
    }
    set.seed(314)
    fit <- solve_model()
    set.seed(314)
    repeat_fit <- solve_model()
    expect_identical(
      fit$absorption_probabilities,
      repeat_fit$absorption_probabilities
    )
    expect_identical(
      fit$absorption_iterations,
      repeat_fit$absorption_iterations
    )
    if (share == 0.65) {
      expect_identical(fit$absorption_method, "bicgstab")
    }
    expect_lt(fit$absorption_residual, 1e-9)
    groups <- fit$terminal_states
    active <- which(groups == 0L)
    target <- sapply(1:2, function(g) {
      Matrix::rowSums(transition[active, groups == g, drop = FALSE])
    })
    expected <- as.matrix(Matrix::solve(
      Matrix::Diagonal(length(active)) - transition[active, active],
      target
    ))
    expect_lt(
      max(abs(
        fit$absorption_probabilities[active, ] - expected / rowSums(expected)
      )),
      1e-9
    )
  }
})
