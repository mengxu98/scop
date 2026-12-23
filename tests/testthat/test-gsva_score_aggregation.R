test_that("absolute GSVA score cutoffs keep signed, missing, and all-missing rows", {
  scores <- matrix(
    c(-3, 0, NA, -Inf, 1, 0, NaN, Inf),
    nrow = 4L,
    dimnames = list(letters[1:4], c("A", "B"))
  )
  for (cutoff in c(0, 2, -2, Inf, NA_real_)) {
    expected <- matrixStats::rowMaxs(abs(scores), na.rm = TRUE) >= abs(cutoff)
    expect_identical(gsva_plot_score_cutoff_keep(scores, cutoff), expected)
  }
})

test_that("GSVA score means preserve base rowMeans and exclude only missing values", {
  skip_if_not(capabilities("long.double"))
  scores <- rbind(
    c(1e30, -1e30, 1, NA_real_, -1, 8),
    c(0, -0, -5, NaN, 12, 0),
    c(Inf, -Inf, 3, 7, -9, 8),
    c(NA_real_, NaN, NA_real_, NaN, NA_real_, NaN)
  )
  for (columns in list(1:6, c(2L, 6L, 1L, 4L, 1L, 3L), c(4L, 2L, 5L))) {
    group <- rep(1:2, length.out = length(columns))
    expected <- vapply(
      1:2,
      function(g) {
        rowMeans(scores[, columns[group == g], drop = FALSE], na.rm = TRUE)
      },
      numeric(nrow(scores))
    )
    observed <- gsva_group_means_cpp(scores, columns, group, 2L)
    expect_identical(observed, expected, num.eq = FALSE)
  }
})

test_that("GSVA sample aggregation retains cell order, missingness and repeated columns", {
  scores <- rbind(
    c(1e30, -1e30, 1, NA_real_, -1, 8),
    c(0, -0, -5, NaN, 12, 0),
    c(Inf, -Inf, 3, 7, -9, 8),
    c(NA_real_, NaN, NA_real_, NaN, NA_real_, NaN)
  )
  for (columns in list(1:6, c(2L, 6L, 1L, 4L, 1L, 3L), c(4L, 2L, 5L))) {
    sample <- rep(c("S2", "S1"), length.out = length(columns))
    group <- factor(sample, levels = unique(sample))
    legacy <- rowsum(
      t(scores[, columns, drop = FALSE]),
      group,
      reorder = FALSE,
      na.rm = TRUE
    )
    observed <- t(gsva_sample_sums_cpp(
      scores,
      columns,
      as.integer(group),
      nlevels(group)
    ))
    expect_identical(observed, unname(legacy), num.eq = FALSE)
  }
})

test_that("ssGSEA truncates tied average ranks like GSVA::ssgsea", {
  set.seed(5)
  expr <- matrix(0, nrow = 30L, ncol = 12L)
  expr[1:10, ] <- rep(c(0, 1, 1, 2, 2, 2), each = 10)[seq_len(10)]
  expr[11:30, ] <- matrix(stats::rpois(20L * 12L, 3), nrow = 20L)
  expr <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  sets <- list(c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L))

  actual <- ssgsea_rank_dense(expr, sets, alpha = 1, normalize = FALSE)

  n_genes <- nrow(expr)
  x <- as.numeric(expr[, 1L])
  set <- sets[[1L]]
  ord <- order(x, seq_len(n_genes))
  rank_by_gene <- numeric(n_genes)
  weight_by_gene <- numeric(n_genes)
  i <- 1L
  while (i <= n_genes) {
    j <- i
    while (j < n_genes && x[ord[j + 1L]] == x[ord[i]]) {
      j <- j + 1L
    }
    rv <- as.integer((i + j) / 2)
    rank_by_gene[ord[i:j]] <- rv
    weight_by_gene[ord[i:j]] <- abs(rv)^1
    i <- j + 1L
  }
  ranking <- order(-rank_by_gene, seq_len(n_genes))
  position <- integer(n_genes)
  position[ranking] <- seq_len(n_genes)
  inv <- n_genes - position[set] + 1L
  reference <- sum(weight_by_gene[set] * inv) /
    sum(weight_by_gene[set]) -
    (n_genes * (n_genes + 1) / 2 - sum(inv)) / (n_genes - length(set))

  expect_close_to_reference(
    actual[1L, 1L],
    reference,
    atol = 1e-12,
    rtol = 1e-10
  )
})

test_that("the ssGSEA walk keeps the GSVA integer rank convention", {
  set.seed(9)
  expr <- matrix(stats::rpois(40L * 8L, 2), nrow = 40L)
  expr[1:20, ] <- rep(c(0, 1, 1, 2), each = 10)[seq_len(20)]
  expr <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  rownames(expr) <- paste0("g", seq_len(nrow(expr)))
  sets <- list(c(1L, 3L, 5L, 9L, 15L, 21L, 33L))
  actual <- ssgsea_rank_dense(expr, sets, alpha = 1, normalize = FALSE)

  n_genes <- nrow(expr)
  x <- as.numeric(expr[, 1L])
  ord <- order(x, seq_len(n_genes))
  rank_by_gene <- integer(n_genes)
  i <- 1L
  while (i <= n_genes) {
    j <- i
    while (j < n_genes && x[ord[j + 1L]] == x[ord[i]]) {
      j <- j + 1L
    }
    rank_by_gene[ord[i:j]] <- as.integer((i + j) / 2)
    i <- j + 1L
  }
  ranking <- order(-rank_by_gene, seq_len(n_genes))
  position <- integer(n_genes)
  position[ranking] <- seq_len(n_genes)
  inv <- n_genes - position[sets[[1L]]] + 1L
  w <- abs(rank_by_gene[sets[[1L]]])
  reference <- sum(w * inv) /
    sum(w) -
    (n_genes * (n_genes + 1) / 2 - sum(inv)) / (n_genes - length(sets[[1L]]))

  expect_close_to_reference(
    actual[1L, 1L],
    reference,
    atol = 1e-12,
    rtol = 1e-10
  )
})
