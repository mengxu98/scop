reference_ssgsea_scores <- function(
  expr,
  gene_sets,
  alpha = 0.25,
  normalize = FALSE
) {
  n_genes <- nrow(expr)
  n_cells <- ncol(expr)
  scores <- matrix(NA_real_, n_cells, length(gene_sets))
  min_score <- Inf
  max_score <- -Inf

  for (cell in seq_len(n_cells)) {
    value_by_gene <- rep(0, n_genes)
    col <- expr[, cell]
    nonzero <- which(col != 0 & is.finite(col))
    value_by_gene[nonzero] <- col[nonzero]

    rank_by_gene <- integer(n_genes)
    rank_weight_by_gene <- numeric(n_genes)
    order_by_value <- order(value_by_gene, seq_len(n_genes), decreasing = FALSE)
    tie_start <- 1L
    while (tie_start <= n_genes) {
      tie_end <- tie_start
      tie_value <- value_by_gene[order_by_value[tie_start]]
      while (
        tie_end < n_genes &&
          value_by_gene[order_by_value[tie_end + 1L]] == tie_value
      ) {
        tie_end <- tie_end + 1L
      }
      rank_value <- as.integer((tie_start + tie_end) / 2)
      tied_genes <- order_by_value[tie_start:tie_end]
      rank_by_gene[tied_genes] <- rank_value
      rank_weight_by_gene[tied_genes] <- abs(rank_value)^alpha
      tie_start <- tie_end + 1L
    }

    ranking <- order(-rank_by_gene, seq_len(n_genes), decreasing = FALSE)
    position_by_gene <- integer(n_genes)
    position_by_gene[ranking] <- seq_len(n_genes)

    for (set_i in seq_along(gene_sets)) {
      set <- sort(unique(gene_sets[[set_i]]))
      set_size <- length(set)
      if (set_size <= 0 || set_size >= n_genes) {
        next
      }

      inverse_position <- n_genes - position_by_gene[set] + 1
      gene_weight <- rank_weight_by_gene[set]
      in_weight_sum <- sum(gene_weight)
      if (in_weight_sum <= 0) {
        next
      }

      total_position_sum <- n_genes * (n_genes + 1) / 2
      score <- sum(gene_weight * inverse_position) /
        in_weight_sum -
        (total_position_sum - sum(inverse_position)) / (n_genes - set_size)
      scores[cell, set_i] <- score
      if (is.finite(score)) {
        min_score <- min(min_score, score)
        max_score <- max(max_score, score)
      }
    }
  }

  if (isTRUE(normalize)) {
    scores <- scores / (max_score - min_score)
  }
  scores
}

reference_plage_scores <- function(
  expr,
  gene_sets,
  min_size = 1L,
  max_size = .Machine$integer.max
) {
  n_genes <- nrow(expr)
  n_cells <- ncol(expr)
  scores <- matrix(NA_real_, n_cells, length(gene_sets))
  z <- matrix(0, nrow = n_genes, ncol = n_cells)
  row_valid <- logical(n_genes)
  for (gene in seq_len(n_genes)) {
    values <- expr[gene, ]
    if (sum(is.finite(values)) <= 1L) {
      next
    }
    nonzero <- values[is.finite(values) & values != 0]
    if (length(nonzero) > 0L && min(nonzero) == max(nonzero)) {
      next
    }
    scaled <- scale(values)
    if (all(is.finite(scaled))) {
      z[gene, ] <- scaled
      row_valid[gene] <- TRUE
    }
  }
  orient_mean <- rowMeans(expr)
  orient_sd <- apply(expr, 1L, stats::sd)
  orient_valid <- is.finite(orient_sd) & orient_sd > 0

  for (set_i in seq_along(gene_sets)) {
    set <- sort(unique(gene_sets[[set_i]]))
    set <- set[set >= 1L & set <= n_genes]
    valid <- set[row_valid[set]]
    effective_size <- length(valid)
    if (
      effective_size < min_size || effective_size > max_size || n_cells <= 1L
    ) {
      next
    }

    first_v <- svd(z[valid, , drop = FALSE], nu = 0, nv = 1)$v[, 1]
    orient <- set[orient_valid[set]]
    ref <- colMeans(
      (expr[orient, , drop = FALSE] - orient_mean[orient]) / orient_sd[orient]
    )
    direction <- if (sum(first_v * ref) < 0) -1 else 1
    scores[, set_i] <- direction * first_v
  }

  scores
}

test_that("ssGSEA sparse ranking matches full ranking with negative values", {
  expr <- matrix(
    c(
      -2,
      0,
      0,
      2,
      0,
      3,
      0,
      0,
      4,
      0,
      0,
      0,
      0,
      -1,
      0,
      2,
      2,
      0,
      4,
      0,
      0,
      0,
      3,
      0
    ),
    nrow = 6,
    byrow = TRUE
  )
  gene_sets <- list(c(1L, 3L, 5L), c(2L, 4L, 6L), c(1L, 2L, 6L))

  cpp <- ssgsea_rank_dense(
    methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix"),
    gene_sets,
    alpha = 0.25,
    normalize = FALSE
  )
  ref <- reference_ssgsea_scores(
    expr,
    gene_sets,
    alpha = 0.25,
    normalize = FALSE
  )

  expect_equal(cpp, ref, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("PLAGE gene-gene covariance path matches right singular vector scores", {
  set.seed(42)
  expr <- matrix(stats::rpois(40 * 320, lambda = 0.8), nrow = 40)
  expr[expr < 2] <- 0
  gene_sets <- list(1:8, 5:20, 1:35)

  cpp <- plage_dense(
    methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix"),
    gene_sets,
    min_size = 1L,
    max_size = 500L,
    dense_standardize = TRUE
  )
  ref <- reference_plage_scores(expr, gene_sets, min_size = 1L, max_size = 500L)

  expect_equal(cpp, ref, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("PLAGE leading-eigen path is deterministic and matches full SVD", {
  set.seed(20260810)
  expr <- matrix(stats::rpois(120 * 360, lambda = 0.8), nrow = 120)
  expr[expr < 2] <- 0
  gene_sets <- list(1:80, 21:110, c(1:45, 76:120))
  expr_sparse <- methods::as(
    Matrix::Matrix(expr, sparse = TRUE),
    "dgCMatrix"
  )

  first <- plage_dense(
    expr_sparse,
    gene_sets,
    min_size = 1L,
    max_size = 500L,
    dense_standardize = TRUE
  )
  second <- plage_dense(
    expr_sparse,
    gene_sets,
    min_size = 1L,
    max_size = 500L,
    dense_standardize = TRUE
  )
  reference <- reference_plage_scores(
    expr,
    gene_sets,
    min_size = 1L,
    max_size = 500L
  )

  expect_identical(first, second)
  expect_equal(first, reference, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("GSVA compatibility probes preserve installed version behavior", {
  local_mocked_bindings(
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      expect_identical(packages, "GSVA")
      expect_false(install)
      expect_false(verbose)
      list(GSVA = TRUE)
    },
    .package = "scop"
  )
  version <- "2.5.9"
  local_mocked_bindings(
    packageVersion = function(pkg, lib.loc = NULL) {
      expect_identical(pkg, "GSVA")
      numeric_version(version)
    },
    .package = "utils"
  )

  expect_false(gsva_standardize())
  expect_true(gsva_uses_legacy_sparse_walk())
  expect_false(gsva_uses_reciprocal_walk())
  for (version in c("2.6.0", "2.7.0")) {
    expect_true(gsva_standardize())
    expect_false(gsva_uses_legacy_sparse_walk())
    expect_false(gsva_uses_reciprocal_walk())
  }
  version <- "3.0.0"
  expect_false(gsva_uses_legacy_sparse_walk())
  expect_true(gsva_uses_reciprocal_walk())
})

test_that("RunGSVA cpp zscore and PLAGE score sparse counts without GSVA", {
  local_mocked_bindings(
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      expect_identical(packages, "GSVA")
      expect_false(install)
      expect_false(verbose)
      list(GSVA = FALSE)
    },
    .package = "scop"
  )
  package_version <- utils::packageVersion
  local_mocked_bindings(
    packageVersion = function(pkg, lib.loc = NULL) {
      expect_false(identical(pkg, "GSVA"))
      package_version(pkg, lib.loc = lib.loc)
    },
    .package = "utils"
  )

  expect_true(gsva_standardize())
  expect_false(gsva_uses_legacy_sparse_walk())
  counts <- rbind(
    g1 = c(0, 2, 4, 0, 1, 3),
    g2 = c(3, 0, 1, 5, 0, 2),
    g3 = c(1, 4, 0, 2, 3, 0),
    g4 = c(0, 3, 2, 0, 5, 1),
    g5 = c(2, 1, 0, 4, 0, 3),
    g6 = c(4, 0, 3, 1, 2, 0)
  )
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  gene_sets <- list(a = c("g1", "g2", "g3"), b = c("g4", "g5", "g6"))
  standardized <- t(scale(t(counts)))

  for (method in c("zscore", "plage")) {
    out <- RunGSVA(
      object,
      features = gene_sets,
      method = method,
      backend = "cpp",
      layer = "counts",
      minGSSize = 1L,
      min.sz = 1L,
      new_assay = FALSE,
      store_metadata = FALSE,
      verbose = FALSE
    )
    scores <- out@tools[[paste0("GSVA_cell_", method)]]$scores
    reference <- t(vapply(
      gene_sets,
      function(genes) {
        z <- standardized[genes, , drop = FALSE]
        if (identical(method, "zscore")) {
          return(colSums(z) / sqrt(length(genes)))
        }
        score <- svd(z, nu = 0, nv = 1)$v[, 1]
        if (sum(score * colMeans(z)) < 0) -score else score
      },
      numeric(ncol(counts))
    ))
    colnames(reference) <- colnames(counts)

    expect_true(all(is.finite(scores)))
    expect_identical(dimnames(scores), dimnames(reference))
    expect_equal(as.numeric(scores), as.numeric(reference), tolerance = 1e-10)
  }
})

test_that("PLAGE sparse standardization matches GSVA", {
  skip_if_not_installed("GSVA")
  set.seed(20260711)
  expr <- matrix(stats::rpois(18 * 41, lambda = 0.9), nrow = 18)
  expr[expr < 2] <- 0
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  expr <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  gene_sets <- list(a = rownames(expr)[1:7], b = rownames(expr)[5:15])

  cpp <- t(run_plage_scores(
    expr,
    gene_sets,
    min_gs_size = 1L,
    max_gs_size = 50L,
    dense_standardize = gsva_standardize()
  ))
  reference <- GSVA::gsva(
    GSVA::plageParam(
      exprData = expr,
      geneSets = gene_sets,
      minSize = 1L,
      maxSize = 50L
    ),
    verbose = FALSE
  )
  correlations <- vapply(
    rownames(reference),
    function(term) {
      stats::cor(cpp[term, ], reference[term, ])
    },
    numeric(1L)
  )

  expect_equal(
    unname(abs(correlations)),
    rep(1, length(correlations)),
    tolerance = 1e-12
  )
})

test_that("PLAGE dense standardization matches the CellScoring GSVA contract", {
  skip_if_not_installed("GSVA")
  set.seed(20260714)
  expr <- matrix(stats::rpois(20 * 47, lambda = 0.8), nrow = 20)
  expr[expr < 2] <- 0
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  gene_sets <- list(a = rownames(expr)[1:8], b = rownames(expr)[6:16])

  cpp <- t(run_plage_scores(
    methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix"),
    gene_sets,
    min_gs_size = 1L,
    max_gs_size = 50L,
    dense_standardize = TRUE
  ))
  expect_equal(
    orient_plage_scores(cpp, expr, gene_sets),
    cpp,
    tolerance = 1e-12
  )
  reference <- GSVA::gsva(
    GSVA::plageParam(
      exprData = expr,
      geneSets = gene_sets,
      minSize = 1L,
      maxSize = 50L
    ),
    verbose = FALSE
  )
  reference <- orient_plage_scores(reference, expr, gene_sets)

  expect_identical(dim(cpp), dim(reference))
  expect_equal(as.numeric(cpp), as.numeric(reference), tolerance = 1e-10)
})

test_that("z-score sparse standardization matches the RunGSVA GSVA contract", {
  skip_if_not_installed("GSVA")
  set.seed(20260714)
  expr <- matrix(stats::rpois(20 * 47, lambda = 0.8), nrow = 20)
  expr[expr < 2] <- 0
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  expr_sparse <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  gene_sets <- list(a = rownames(expr)[1:8], b = rownames(expr)[6:16])

  cpp <- t(run_zscore_scores(
    expr_sparse,
    gene_sets,
    min_gs_size = 1L,
    max_gs_size = 50L,
    sparse_standardize = !gsva_standardize(),
    sparse_standardize_full = gsva_standardize()
  ))
  reference <- GSVA::gsva(
    GSVA::zscoreParam(
      exprData = expr_sparse,
      geneSets = gene_sets,
      minSize = 1L,
      maxSize = 50L
    ),
    verbose = FALSE
  )

  expect_identical(dim(cpp), dim(reference))
  expect_equal(as.numeric(cpp), as.numeric(reference), tolerance = 1e-10)
})

test_that("GSVA sparse delegated kernel preserves the GSVA default contract", {
  skip_if_not_installed("GSVA")
  set.seed(20260714)
  expr <- matrix(stats::rpois(20 * 31, lambda = 0.8), nrow = 20)
  expr[expr < 2] <- 0
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  expr_sparse <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  gene_sets <- list(a = rownames(expr)[1:8], b = rownames(expr)[6:16])

  delegated <- t(run_gsva_scores(
    expr_sparse,
    gene_sets,
    kcdf = "Gaussian",
    min_gs_size = 1L,
    max_gs_size = 50L,
    kernel = "delegated"
  ))
  args <- list(
    exprData = expr_sparse,
    geneSets = gene_sets,
    minSize = 1L,
    maxSize = 50L,
    kcdf = "Gaussian"
  )
  if ("rowNorm" %in% names(formals(GSVA::gsvaParam))) {
    args$rowNorm <- "ecdf"
  }
  reference <- GSVA::gsva(do.call(GSVA::gsvaParam, args), verbose = FALSE)

  expect_identical(dim(delegated), dim(reference))
  expect_equal(as.numeric(delegated), as.numeric(reference), tolerance = 1e-10)
})

test_that("Gaussian GSVA preserves cell order when repeated values affect rank ties", {
  skip_if_not_installed("GSVA")
  x <- rbind(
    g1 = c(2, 4, 1, 8, 3, 4, 1, 2),
    g2 = c(2, 2, 1, 4, 3, 8, 1, 4),
    g3 = c(300, 3, 300, 3, 6, 300, 3, 5),
    g4 = c(300, 8, 5, 0, 2, 3, 300, 7),
    g5 = c(3, 300, 300, 7, 7, 0, 3, 8),
    g6 = c(1, 5, 5, 1, 8, 0, 7, 5),
    g7 = c(7, 4, 5, 2, 5, 0, 0, 1),
    g8 = c(1, 300, 7, 5, 3, 2, 4, 2)
  )
  colnames(x) <- paste0("c", seq_len(ncol(x)))
  x <- methods::as(x, "dgCMatrix")
  groups <- list(A = c("g2", "g3", "g5"), B = c("g1", "g4", "g5", "g7"))
  path <- tempfile("gsva-order-")
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  disk <- write_disk_matrix(x, path, block_cols = 3L)
  score <- function(m, kernel) {
    run_gsva_scores(m, groups, "Gaussian", min_gs_size = 2L, kernel = kernel)
  }
  for (cells in list(seq_len(ncol(x)), rev(seq_len(ncol(x))))) {
    expected <- score(x[, cells], "delegated")
    memory <- score(x[, cells], "native")
    observed <- score(disk[, cells], "native")
    expect_identical(observed, memory)
    expect_identical(dimnames(memory), dimnames(expected))
    expect_identical(as.numeric(memory), as.numeric(expected))
  }
})

test_that("weighted GSVA matches the installed scorer for shuffled gene sets", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("GSVA")
  set.seed(907)
  x <- matrix(sample(c(0, 0, 0, 1:9), 48L * 33L, replace = TRUE), 48L)
  x[, 2L] <- 0
  x[, 5:6] <- rep(1:2, each = nrow(x))
  dimnames(x) <- list(paste0("g", seq_len(48)), paste0("c", seq_len(33)))
  x <- methods::as(x, "dgCMatrix")
  sets <- list(a = sample(rownames(x)[1:18]), b = sample(rownames(x)[13:42]))
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  dm <- thismatrix::write_disk_matrix(x, path, block_cols = 7L)
  cols <- sample(ncol(x))
  for (kernel in c("none", "Poisson", "Gaussian")) {
    args <- list(
      exprData = x[, cols],
      geneSets = sets,
      kcdf = kernel,
      minSize = 10L,
      maxSize = 500L,
      tau = 0.71,
      sparse = TRUE
    )
    if ("rowNorm" %in% names(formals(GSVA::gsvaParam))) {
      args$rowNorm <- "ecdf"
    }
    reference <- GSVA::gsva(do.call(GSVA::gsvaParam, args), verbose = FALSE)
    disk <- run_gsva_scores(
      dm[, cols, drop = FALSE],
      sets,
      kernel,
      tau = 0.71,
      cores = 2L
    )
    memory <- run_gsva_scores(x[, cols], sets, kernel, tau = 0.71, cores = 1L)
    expect_identical(disk, memory)
    expect_identical(dimnames(disk), rev(dimnames(reference)))
    expect_identical(as.numeric(disk), as.numeric(t(reference)))
    if (kernel != "Gaussian") {
      expect_identical(attr(disk, "geneSets"), attr(reference, "geneSets"))
    }
  }
})

test_that("native Gaussian GSVA is an opt-in result-compatible kernel", {
  skip_if_not_installed("GSVA")
  set.seed(20260714)
  expr <- matrix(stats::rlnorm(48 * 72, meanlog = -1, sdlog = 0.7), nrow = 48)
  expr[expr < 0.5] <- 0
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  expr_sparse <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  gene_sets <- list(a = rownames(expr)[1:12], b = rownames(expr)[14:32])

  native <- run_gsva_scores(
    expr_sparse,
    gene_sets,
    kcdf = "Gaussian",
    min_gs_size = 1L,
    max_gs_size = 50L,
    sparse = TRUE,
    kernel = "native"
  )
  delegated <- run_gsva_scores(
    expr_sparse,
    gene_sets,
    kcdf = "Gaussian",
    min_gs_size = 1L,
    max_gs_size = 50L,
    sparse = TRUE,
    kernel = "delegated"
  )

  expect_identical(dim(native), dim(delegated))
  expect_equal(as.numeric(native), as.numeric(delegated), tolerance = 1e-12)
  expect_error(
    run_gsva_scores(
      expr_sparse,
      gene_sets,
      kcdf = "Poisson",
      min_gs_size = 1L,
      max_gs_size = 50L,
      kernel = "native"
    ),
    "Gaussian"
  )
})

test_that("native Gaussian GSVA matches the reference for sparse edge cases", {
  skip_if_not_installed("GSVA")
  set.seed(20260821)
  expr <- matrix(stats::rlnorm(60 * 45, meanlog = -1, sdlog = 0.7), nrow = 60)
  expr[expr < 0.5] <- 0
  expr[, ncol(expr)] <- seq_len(nrow(expr)) / nrow(expr)
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  colnames(expr) <- paste0("c", seq_len(ncol(expr)))
  expr_sparse <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  expr_sparse@x[seq_len(20L)] <- 0
  expect_gt(sum(expr_sparse@x == 0), 0)

  set.seed(11)
  gene_sets <- list(
    shuffled = sample(rownames(expr)[1:30]),
    overlapping = sample(rownames(expr)[20:50]),
    duplicated = rownames(expr)[c(1:12, 3L, 5L, 40:44)]
  )
  args <- list(
    expr_counts = expr_sparse,
    gene_sets = gene_sets,
    kcdf = "Gaussian",
    min_gs_size = 1L,
    max_gs_size = 100L,
    sparse = TRUE
  )

  native <- do.call(run_gsva_scores, c(args, list(kernel = "native")))
  delegated <- do.call(run_gsva_scores, c(args, list(kernel = "delegated")))

  expect_identical(dim(native), dim(delegated))
  expect_equal(as.numeric(native), as.numeric(delegated), tolerance = 1e-12)
})

test_that("RunGSVA selects the native Gaussian kernel through backend", {
  set.seed(20260714)
  counts <- matrix(
    stats::rpois(50 * 30, lambda = 1),
    nrow = 50,
    dimnames = list(paste0("g", seq_len(50)), paste0("c", seq_len(30)))
  )
  srt <- Seurat::CreateSeuratObject(counts = methods::as(counts, "dgCMatrix"))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)

  out <- RunGSVA(
    srt,
    features = list(a = rownames(srt)[1:15], b = rownames(srt)[16:30]),
    method = "gsva",
    backend = "cpp",
    kcdf = "Gaussian",
    new_assay = FALSE,
    store_metadata = TRUE,
    verbose = FALSE
  )

  expect_true(all(c("GSVA_a", "GSVA_b") %in% colnames(out[[]])))
})

test_that("OpenMP kernels honour n_threads and match across thread counts", {
  set.seed(7)
  n_genes <- 40L
  n_cells <- 25L
  mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.3)
  mat@x <- abs(mat@x)
  rownames(mat) <- paste0("g", seq_len(n_genes))
  colnames(mat) <- paste0("c", seq_len(n_cells))
  sets <- list(
    a = as.integer(sample(n_genes, 8L)),
    b = as.integer(sample(n_genes, 8L))
  )

  auc1 <- aucell_auc_sparse(mat, sets, 8L, TRUE, 1L, 1L, 0L, 1L)
  auc2 <- aucell_auc_sparse(mat, sets, 8L, TRUE, 1L, 1L, 0L, 2L)
  expect_equal(auc1, auc2, tolerance = 1e-12)

  gaussian1 <- gsva_gaussian_dense(mat, sets, TRUE, FALSE, 1, 0L, 1L)
  gaussian2 <- gsva_gaussian_dense(mat, sets, TRUE, FALSE, 1, 0L, 2L)
  expect_equal(gaussian1, gaussian2, tolerance = 1e-12)

  dgc <- mat
  dgc@x <- dgc@x + 0
  log_normalize_dgc(dgc, 1e4, 100L, 1L)
  one <- dgc@x
  dgc <- mat
  dgc@x <- dgc@x + 0
  log_normalize_dgc(dgc, 1e4, 100L, 2L)
  expect_equal(one, dgc@x, tolerance = 1e-12)
})

test_that("GSVA constant-row filtering considers only stored values", {
  x <- Matrix::sparseMatrix(
    i = c(2L, 2L, 3L, 3L, 4L, 4L, 5L, 5L, 6L, 6L),
    j = rep(1:2, 5L),
    x = c(2, 2, 1, 2, Inf, Inf, 1, NA_real_, Inf, NaN),
    dims = c(6L, 3L)
  )
  expect_identical(
    gsva_constant_stored_rows(x),
    c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)
  )
})

test_that("Gaussian GSVA preserves scores when gathering many overlapping sets", {
  x <- Matrix::sparseMatrix(
    i = c(1L, 2L, 4L, 1L, 3L, 5L, 2L, 3L, 4L),
    j = rep(1:3, each = 3L),
    x = c(1, 2, 2, 3, 1, 0, 1, 2, 3),
    dims = c(9L, 3L)
  )
  x[, 3L] <- seq_len(nrow(x))
  sets <- list(c(1L, 3L, 8L), c(2L, 1L, 2L, 6L), 6:9, integer(), 1:9)
  for (tau in c(1, 1.7)) {
    for (abs_ranking in c(FALSE, TRUE)) {
      direct <- gsva_gaussian_dense(x, sets, TRUE, abs_ranking, tau, 0L, 1L)
      bulk <- gsva_gaussian_dense(
        x,
        rep(sets, 16L),
        TRUE,
        abs_ranking,
        tau,
        0L,
        1L
      )
      expect_identical(bulk, direct[, rep(seq_along(sets), 16L), drop = FALSE])
    }
  }
})

test_that("Gaussian GSVA grid-accelerated KDE preserves exact continuous CDF scores", {
  set.seed(123)
  n_genes <- 40L
  n_cells <- 420L
  mat <- Matrix::rsparsematrix(
    n_genes,
    n_cells,
    density = 0.85,
    rand.x = function(n) abs(stats::rnorm(n, mean = 3, sd = 1)) + 0.1
  )
  rownames(mat) <- paste0("g", seq_len(n_genes))
  colnames(mat) <- paste0("c", seq_len(n_cells))
  sets <- list(s1 = 1:12, s2 = 15:28, s3 = 25:40)

  obs <- gsva_gaussian_dense(mat, sets, TRUE, FALSE, 1, 0L, 1L)
  expect_true(all(is.finite(obs)))
  expect_equal(dim(obs), c(n_cells, length(sets)))
  # Deterministic single-thread output
  obs2 <- gsva_gaussian_dense(mat, sets, TRUE, FALSE, 1, 0L, 1L)
  expect_identical(obs, obs2)
})

test_that("CellScoring retains tied maxima and assay cell order", {
  x <- Matrix::Matrix(
    rbind(
      A = c(8, 0, 8, 0, 0, 7),
      B = c(0, 8, 8, 0, 0, 1),
      C = c(3, 3, 3, 8, 8, 5),
      D = c(2, 2, 2, 5, 5, 2),
      E = c(1, 1, 1, 3, 3, 1)
    ),
    sparse = TRUE
  )
  colnames(x) <- c("b", "f", "e", "c", "d", "a")
  o <- SeuratObject::CreateSeuratObject(x)
  o$sample <- c("B", "A", "B", "A", "B", "A")
  out <- suppressWarnings(CellScoring(
    o,
    features = list(Alpha = "A", Beta = "B"),
    method = "UCell",
    layer = "counts",
    backend = "cpp",
    name = "Score",
    new_assay = TRUE,
    store_metadata = TRUE,
    split.by = "sample",
    maxRank = 3L,
    cores = 1L,
    verbose = FALSE
  ))
  expect_identical(
    unname(out$Score_classification),
    c("Score_Alpha", "Score_Beta", NA, NA, NA, "Score_Alpha")
  )
  assay <- SeuratObject::LayerData(out[["Score"]], layer = "data")
  expect_identical(colnames(assay), colnames(x))
  expect_equal(
    unname(as.matrix(assay)),
    unname(t(as.matrix(out@meta.data[, c("Score_Alpha", "Score_Beta")])))
  )
  tied <- suppressWarnings(CellScoring(
    o,
    features = list(Alpha = "A", Beta = "A"),
    method = "UCell",
    layer = "counts",
    backend = "cpp",
    name = "Score",
    maxRank = 3L,
    cores = 1L,
    verbose = FALSE
  ))
  expect_identical(unname(tied$Score_classification), rep(NA, ncol(x)))
})

test_that("UCell preserves signed infinities and ranks NA and NaN separately", {
  values <- c(4, 3, Inf, -Inf, 0, 0, NaN, NA_real_, NA_real_, NaN, 3)
  ids <- paste0("g", seq_along(values))
  x <- Matrix::Matrix(
    cbind(original = values, reversed = rev(values)),
    sparse = TRUE,
    dimnames = list(ids, c("original", "reversed"))
  )
  markers <- stats::setNames(as.list(ids), ids)
  rank_rules <- list(
    average = c(2, 3.5, 1, 7, 5.5, 5.5, 8.5, 10.5, 10.5, 8.5, 3.5),
    min = c(2, 3, 1, 7, 5, 5, 8, 10, 10, 8, 3),
    max = c(2, 4, 1, 7, 6, 6, 9, 11, 11, 9, 4),
    dense = c(2, 3, 1, 5, 4, 4, 6, 7, 7, 6, 3),
    first = c(2, 3, 1, 7, 5, 6, 8, 10, 11, 9, 4),
    last = c(2, 4, 1, 7, 6, 5, 9, 11, 10, 8, 3)
  )
  for (rule in names(rank_rules)) {
    ranks <- rank_rules[[rule]]
    reversed <- if (rule == "first") {
      rank_rules$last
    } else if (rule == "last") {
      rank_rules$first
    } else {
      ranks
    }
    result <- run_ucell_scores(
      x,
      markers,
      max_rank = 10L,
      ties_method = rule,
      cores = 1L
    )
    expect_identical(
      unname(result),
      unname(1 - (pmin(rbind(ranks, rev(reversed)), 10) - 1) / 9)
    )
  }
  degenerate <- run_ucell_scores(x, markers, max_rank = 1L, cores = 1L)
  expect_true(all(is.nan(degenerate)))
})

test_that("centered expression does not lose GSVA genes through cancellation", {
  x <- rbind(
    A = c(-2, 1, 2, -1),
    B = c(0, -2, 0, 2),
    C = c(3, -3, 1, -1),
    D = c(2, 1, -2, -1),
    Zero = c(0, 0, 0, 0)
  )
  colnames(x) <- c("s3", "s1", "s4", "s2")
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(abs(x), sparse = TRUE))
  SeuratObject::LayerData(srt[["RNA"]], layer = "scale.data") <- x
  groups <- list(One = c("A", "B"), Two = c("C", "D"))
  got <- RunGSVA(
    srt,
    features = groups,
    layer = "scale.data",
    method = "zscore",
    backend = "cpp",
    minGSSize = 2L,
    min.sz = 2L,
    new_assay = FALSE,
    store_metadata = FALSE,
    cores = 1L,
    verbose = FALSE
  )
  observed <- got@tools[["GSVA_cell_zscore"]]
  expected <- vapply(
    groups,
    function(i) colSums(t(scale(t(x[i, , drop = FALSE])))) / sqrt(length(i)),
    numeric(ncol(x))
  )
  expect_identical(rownames(observed$input), rownames(x)[1:4])
  expect_identical(rownames(observed$scores), names(groups))
  expect_identical(colnames(observed$scores), colnames(x))
  expect_equal(unname(observed$scores), unname(t(expected)), tolerance = 1e-12)
})

test_that("GSVA feature metadata stays aligned when a term matches an assay row key", {
  x <- rbind(A = c(2, 1, 1), B = c(1, 2, 1), C = c(1, 1, 2), D = c(3, 1, 2))
  colnames(x) <- c("s1", "s2", "s3")
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  SeuratObject::LayerData(srt[["RNA"]], layer = "data") <- Matrix::Matrix(
    x,
    sparse = TRUE
  )
  groups <- list(One = c("A", "B"), "GSVA-One" = c("C", "D"))
  got <- suppressWarnings(RunGSVA(
    srt,
    features = groups,
    method = "zscore",
    backend = "cpp",
    minGSSize = 2L,
    min.sz = 2L,
    cores = 1L,
    verbose = FALSE
  ))
  m <- got[["GSVA"]][[]]
  scores <- got@tools[["GSVA_cell_zscore"]]$scores
  expect_identical(rownames(m), rownames(got[["GSVA"]]))
  expect_identical(m$termnames, rownames(scores))
  expect_identical(
    unname(as.matrix(GetAssayData5(got, assay = "GSVA", layer = "data"))),
    unname(scores)
  )
})

test_that("CellScoring retains expressed signed rows for z-score scoring", {
  x <- rbind(A = c(-4, -2, -3, -1), B = c(4, 2, 3, 1), Zero = c(0, 0, 0, 0))
  colnames(x) <- c("c3", "c4", "c1", "c2")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(abs(x), sparse = TRUE))
  SeuratObject::LayerData(obj[["RNA"]], layer = "scale.data") <- x
  got <- CellScoring(
    obj,
    features = list(A = "A", B = "B"),
    name = "Signed",
    method = "zscore",
    layer = "scale.data",
    backend = "cpp",
    minGSSize = 1L,
    classification = FALSE,
    new_assay = FALSE,
    store_metadata = TRUE,
    cores = 1L,
    verbose = FALSE
  )[[]]
  expect_identical(rownames(got), colnames(x))
  expect_equal(
    got[["Signed_A"]],
    as.numeric(scale(x["A", ])),
    tolerance = 1e-12
  )
  expect_equal(
    got[["Signed_B"]],
    as.numeric(scale(x["B", ])),
    tolerance = 1e-12
  )
})

test_that("ssGSEA preserves descending tie positions on either side of zero", {
  x <- Matrix::Matrix(
    cbind(
      c(-2, 2, 0, -2, 2, 0, -1, 2),
      c(0, -3, 1, 1, 0, -3, 0, 1),
      rep(0, 8),
      c(2, 1, 1, -1, 3, 2, -1, 4)
    ),
    sparse = TRUE
  )
  x@x[2L] <- 0
  sets <- list(c(1L, 3L, 4L, 5L), c(2L, 3L, 7L), c(6L, 7L, 8L))
  reference <- t(apply(as.matrix(x), 2L, function(v) {
    ranks <- as.integer(rank(v, ties.method = "average"))
    order_desc <- order(-ranks, seq_along(ranks))
    vapply(
      sets,
      function(ids) {
        inside <- order_desc %in% ids
        weights <- ranks[order_desc[inside]]^0.25
        descending_steps <- rev(seq_along(ranks))
        sum(descending_steps[inside] * weights) /
          sum(weights) -
          mean(descending_steps[!inside])
      },
      numeric(1)
    )
  }))
  expect_equal(
    ssgsea_rank_dense(x, sets, alpha = 0.25, normalize = FALSE),
    reference,
    tolerance = 1e-12
  )
})

test_that("RunGSVA ssGSEA ranks genes outside the requested signatures", {
  x <- rbind(A = c(4, 1), B = c(3, 2), C = c(2, 3), D = c(1, 4))
  colnames(x) <- c("c2", "c1")
  get_scores <- function(x, sets, backend = "cpp") {
    obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
    out <- RunGSVA(
      obj,
      layer = "counts",
      features = sets,
      method = "ssgsea",
      backend = backend,
      minGSSize = 2L,
      min.sz = 2L,
      tau = 0,
      ssgsea.norm = FALSE,
      new_assay = FALSE,
      store_metadata = TRUE,
      verbose = FALSE
    )
    expect_identical(rownames(out[[]]), colnames(x))
    out@tools[["GSVA_cell_ssgsea"]]$scores
  }
  signature <- list(Target = c("A", "B"))
  augmented <- c(signature, list(Other = c("C", "D")))
  target <- get_scores(x, signature)
  expect_identical(unname(target["Target", ]), c(2, -2))
  expect_identical(get_scores(x, augmented)["Target", ], target["Target", ])
  zero_background <- get_scores(rbind(x, Zero = c(0, 0)), signature)
  expect_equal(unname(zero_background["Target", ]), c(2.5, -5 / 6))
  expect_identical(colnames(target), colnames(x))
})

test_that("RunGSVA Gaussian ranks keep the input expression background", {
  x <- rbind(
    A = c(5, 1, 2, 3),
    B = c(4, 2, 3, 1),
    C = c(2, 4, 5, 1),
    D = c(1, 3, 2, 5)
  )
  colnames(x) <- c("c2", "c1", "c4", "c3")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  score <- function(object, sets) {
    fit <- RunGSVA(
      object,
      layer = "counts",
      features = sets,
      method = "gsva",
      backend = "cpp",
      kcdf = "Gaussian",
      minGSSize = 2L,
      min.sz = 2L,
      new_assay = FALSE,
      store_metadata = TRUE,
      cores = 1L,
      verbose = FALSE
    )
    fit@tools[["GSVA_cell_gsva"]]$scores
  }
  sets <- list(Target = c("A", "B"))
  ans <- score(obj, sets)
  expect_identical(colnames(ans), colnames(x))
  expect_equal(unname(ans["Target", ]), c(1, -1, 0, -0.5), tolerance = 1e-12)
  expect_identical(
    ans["Target", ],
    score(obj, c(sets, list(Other = c("C", "D"))))["Target", ]
  )
})

test_that("grouped RunGSVA uses summed counts for each group", {
  x <- rbind(
    A = c(4, 4, 1),
    B = c(3, 3, 2),
    C = c(2, 2, 3),
    D = c(1, 1, 4)
  )
  colnames(x) <- c("c2", "c3", "c1")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  obj$group <- c("Repeat", "Repeat", "Singleton")
  fit <- RunGSVA(
    obj,
    group.by = "group",
    features = list(Target = c("A", "B")),
    method = "ssgsea",
    backend = "cpp",
    minGSSize = 2L,
    min.sz = 2L,
    tau = 0,
    ssgsea.norm = FALSE,
    verbose = FALSE
  )
  result <- fit@tools[["GSVA_group_ssgsea"]]
  expect_equal(
    as.matrix(result$input),
    cbind(Repeat = 2 * x[, 1L], Singleton = x[, 3L])
  )
  expect_identical(unname(result$scores["Target", ]), c(2, -2))
})

test_that("Rank-based pathway scores reuse the background without pooling database cutoffs", {
  x <- rbind(
    A = c(5, 1, 2, 3),
    B = c(4, 2, 3, 1),
    C = c(2, 4, 5, 1),
    D = c(1, 3, 2, 5),
    E = 1
  )
  colnames(x) <- c("c2", "c1", "c4", "c3")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  database <- function(sets, prefix) {
    ids <- as.character(seq_along(sets))
    list(
      TERM2GENE = data.frame(
        Term = rep(ids, lengths(sets)),
        symbol = unlist(sets)
      ),
      TERM2NAME = data.frame(Term = ids, Name = paste(prefix, ids)),
      version = "test"
    )
  }
  annotations <- list(
    Ordinary = database(
      list(c("A", "B"), c("C", "D"), c("A", "E")),
      "ordinary"
    ),
    TF = database(list("A", c("B", "D"), c("C", "E")), "tf")
  )
  testthat::local_mocked_bindings(
    PrepareDB = function(...) list(Homo_sapiens = annotations),
    .package = "scop"
  )
  run <- function(db, method, normalized) {
    RunGSVA(
      obj,
      layer = "counts",
      db = db,
      method = method,
      backend = "cpp",
      ssgsea.norm = normalized,
      kcdf = "Gaussian",
      minGSSize = 2L,
      min.sz = 2L,
      maxGSSize = 3L,
      max.sz = 3L,
      new_assay = FALSE,
      store_metadata = TRUE,
      cores = 1L,
      verbose = FALSE
    )
  }
  for (method in c("gsva", "ssgsea")) {
    for (normalized in if (method == "ssgsea") c(FALSE, TRUE) else TRUE) {
      key <- paste0("GSVA_cell_", method)
      full <- run(names(annotations), method, normalized)
      observed <- full@tools[[key]]
      expect_identical(names(observed$results), names(annotations))
      expect_identical(
        dim(observed$results$Ordinary),
        c(if (method == "gsva") 2L else 3L, 4L)
      )
      expect_identical(dim(observed$results$TF), c(3L, 4L))
      for (db in names(annotations)) {
        separate <- run(db, method, normalized)@tools[[key]]
        expect_identical(observed$results[[db]], separate$scores)
        entries <- observed$enrichment[
          observed$enrichment$Database == db,
          ,
          drop = FALSE
        ]
        rownames(entries) <- NULL
        expect_identical(entries, separate$enrichment)
      }
      expect_identical(rownames(full[[]]), colnames(x))
    }
  }
})

test_that("ssGSEA applies the size limit to genes present in the assay", {
  x <- rbind(A = c(4, 1), B = c(3, 2), C = c(2, 3), D = c(1, 4))
  colnames(x) <- c("c2", "c1")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  before_mapping <- list(
    Target = c("A", "B", "unmeasured"),
    TooLarge = c("A", "C", "D")
  )
  out <- RunGSVA(
    obj,
    layer = "counts",
    features = before_mapping,
    method = "ssgsea",
    backend = "cpp",
    minGSSize = 2L,
    min.sz = 2L,
    maxGSSize = 2L,
    max.sz = 2L,
    tau = 0,
    ssgsea.norm = FALSE,
    new_assay = FALSE,
    verbose = FALSE
  )
  score <- out@tools[["GSVA_cell_ssgsea"]]$scores
  expect_identical(rownames(score), "Target")
  expect_identical(unname(score["Target", ]), c(2, -2))
})

test_that("split CellScoring ssGSEA keeps the full assay gene background", {
  x <- rbind(
    A = c(4, 1, 6, 5),
    B = c(3, 2, 5, 7),
    C = c(2, 3, 0, 1),
    D = c(1, 4, 0, 0),
    E = c(0, 0, 0, 2)
  )
  colnames(x) <- c("c2", "c1", "c4", "c3")
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  obj$group <- c("A", "A", "B", "B")
  sets <- list(Target = c("A", "B"), Zeros = c("D", "E"))
  score <- function(groups) {
    CellScoring(
      obj,
      layer = "counts",
      features = sets,
      method = "ssGSEA",
      split.by = groups,
      backend = "cpp",
      minGSSize = 2L,
      ssgsea.norm = FALSE,
      tau = 0,
      classification = FALSE,
      name = "Rank",
      store_metadata = TRUE,
      verbose = FALSE,
      cores = 1L
    )[[]][, c("Rank_Target", "Rank_Zeros"), drop = FALSE]
  }
  split <- score("group")
  expect_identical(split, score(NULL))
  expect_identical(rownames(split), colnames(x))
  expect_equal(split$Rank_Target, c(2.5, -5 / 6, 2.5, 2.5))
})

test_that("CellScoring keeps distinct sets and labels through filtering and splitting", {
  x <- rbind(
    A = c(1, 2, 4, 8, 16, 9),
    B = c(6, 4, 1, 9, 14, 32),
    C = c(4, 6, 7, 10, 8, 3),
    D = c(2, 3, 8, 9, 3, 4),
    Zero = rep(0, 6)
  )
  colnames(x) <- paste0("c", seq_len(ncol(x)))
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  srt$batch <- rep(c("one", "two"), each = 3)
  signatures <- setNames(
    list("Zero", "A", "B", "C", "D"),
    c("Same", "Same", "Same", "A+B", "A.B")
  )
  score <- function(sets) {
    suppressWarnings(CellScoring(
      srt,
      features = sets,
      name = "Score",
      method = "zscore",
      layer = "counts",
      split.by = "batch",
      backend = "cpp",
      minGSSize = 1L,
      classification = TRUE,
      new_assay = TRUE,
      store_metadata = TRUE,
      cores = 1L,
      verbose = FALSE
    ))
  }

  expected <- vapply(
    seq_len(4L),
    function(i) {
      unlist(
        lapply(split(x[i, ], srt$batch), function(v) as.numeric(scale(v))),
        use.names = FALSE
      )
    },
    numeric(ncol(x))
  )
  result <- score(signatures)
  keys <- c("Score_Same", "Score_Same.1", "Score_A.B", "Score_A.B.1")
  expect_equal(unname(as.matrix(result[[]][keys])), expected, tolerance = 1e-12)
  expect_identical(
    result[["Score"]][[]]$termnames,
    c("Same", "Same", "A+B", "A.B")
  )
  record <- tail(result@misc$CellScoring$records, 1)[[1]]
  expect_identical(names(record$features), c("Same", "Same.1", "A+B", "A.B"))
  expect_identical(unname(record$features), keys)
  expect_identical(result[[]]["c6", "Score_classification"], "Score_Same.1")
})

test_that("public UCell distinguishes absent genes from assayed zero rows", {
  x <- Matrix::Matrix(
    rbind(
      A = c(3, 2),
      B = c(2, 3),
      C = c(1, 1),
      Z = c(0, 0),
      Y = c(0, 0)
    ),
    sparse = TRUE
  )
  colnames(x) <- c("b", "a")
  srt <- SeuratObject::CreateSeuratObject(x)
  sets <- list(
    Partial = c("A", "absent"),
    Signed = c("A+", "B-", "absent-"),
    Measured = "Z",
    Absent = "absent",
    Complete = c("A", "C")
  )
  score <- function(policy, backend) {
    out <- CellScoring(
      srt,
      features = sets,
      method = "UCell",
      layer = "counts",
      backend = backend,
      maxRank = 5L,
      missing_genes = policy,
      name = "Score",
      classification = FALSE,
      cores = 1L,
      verbose = FALSE
    )
    expect_identical(rownames(out@meta.data), colnames(x))
    unname(as.matrix(out@meta.data[, paste0("Score_", names(sets))]))
  }
  impute <- cbind(
    c(4 / 7, 3 / 7),
    c(4 / 7, 5 / 28),
    rep(1 / 8, 2),
    c(0, 0),
    c(6 / 7, 5 / 7)
  )
  skip <- cbind(
    c(1, 3 / 4),
    c(1 / 4, 0),
    rep(1 / 8, 2),
    c(0, 0),
    c(6 / 7, 5 / 7)
  )
  expect_equal(score("impute", "cpp"), impute)
  expect_equal(score("skip", "cpp"), skip)
  if (rlang::is_installed("UCell")) {
    expect_equal(score("impute", "r"), impute)
    expect_equal(score("skip", "r"), skip)
  }
})
