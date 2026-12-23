test_that("FitDevo returns the original raw Pearson score with supplied binary weights", {
  mat <- matrix(
    c(1, 3, 2, 4, 5, 2, 7, 1, 4, 6, 1, 2),
    4L,
    dimnames = list(paste0("Gene", 1:4), paste0("cell", 1:3))
  )
  bgw <- setNames(c(0, 1, 0, 1), toupper(rownames(mat)))
  expected <- setNames(as.numeric(stats::cor(mat, bgw)), colnames(mat))
  for (backend in c("r", "cpp")) {
    out <- RunFitDevo(
      mat,
      bgw = bgw,
      normalize = FALSE,
      sample.specific = FALSE,
      backend = backend,
      verbose = FALSE
    )
    expect_equal(out$scores, expected, tolerance = 1e-13)
    expect_identical(out$weights, bgw)
  }
  expect_error(
    RunFitDevo(mat, bgw = bgw, reference.by = "stage"),
    "not an input"
  )
})

test_that("FitDevo and FWP write scores in Seurat cell order", {
  withr::local_seed(7)
  counts <- matrix(
    rpois(80L * 40L, 3),
    80L,
    dimnames = list(paste0("Gene", 1:80), paste0("cell", 1:40))
  )
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  bgw <- setNames(rep(c(0, 1), 40L), toupper(rownames(counts)))
  out <- RunFitDevo(srt, bgw = bgw, sample.specific = FALSE, verbose = FALSE)
  expect_identical(out$FitDevo_Score, out@tools$FitDevo$scores[colnames(out)])
  expect_identical(
    out$FitDevo_Relative,
    out@tools$FitDevo$relative[colnames(out)]
  )

  srt$condition <- rep(c("A", "B"), each = 20L)
  log_expr <- log1p(sweep(counts, 2L, colSums(counts), "/") * 10000)
  SeuratObject::LayerData(srt[["RNA"]], layer = "data") <- Matrix::Matrix(
    log_expr,
    sparse = TRUE
  )
  y <- as.integer(srt$condition == "B")
  raw <- as.vector(stats::cor(t(log_expr), y))
  density <- stats::density(raw)
  weights <- setNames(raw - density$x[which.max(density$y)], rownames(log_expr))
  original_seed <- .Random.seed
  supervised <- RunFWP(
    srt,
    phenotype.by = "condition",
    positive = "B",
    verbose = FALSE
  )
  external <- RunFWP(log_expr, weights = weights, verbose = FALSE)
  duplicated_weights <- c(weights, setNames(100, names(weights)[1L]))
  expect_identical(
    RunFWP(log_expr, weights = duplicated_weights, verbose = FALSE)$score,
    external$score
  )
  expect_identical(.Random.seed, original_seed)
  expect_equal(supervised@tools$FWP$weights, weights, tolerance = 1e-14)
  expect_equal(
    supervised$FWP_Score,
    external$score[colnames(srt)],
    tolerance = 1e-12
  )
  expect_equal(
    unname(external$original),
    as.numeric(stats::cor(log_expr, weights)),
    tolerance = 1e-14
  )
  expect_equal(
    unname(external$score),
    unname(
      stats::lm.fit(
        cbind(1, external$global, external$local),
        external$original
      )$fitted.values
    ),
    tolerance = 1e-14
  )
})

test_that("VECTOR stores quantile polarization separately from graph pseudotime", {
  withr::local_seed(50)
  xy <- as.matrix(expand.grid(x = 0:4, y = 0:4))
  ids <- paste0("cell", seq_len(nrow(xy)))
  rownames(xy) <- ids
  colnames(xy) <- paste0("EMB_", 1:2)
  pcs <- matrix(
    rnorm(length(ids) * 4L),
    length(ids),
    4L,
    dimnames = list(ids, paste0("PC_", 1:4))
  )
  x <- SeuratObject::CreateSeuratObject(
    Matrix::Matrix(
      matrix(1, 4L, length(ids), dimnames = list(paste0("Gene", 1:4), ids)),
      sparse = TRUE
    )
  )
  x[["pca"]] <- SeuratObject::CreateDimReducObject(
    pcs,
    key = "PC_",
    assay = "RNA"
  )
  x[["embedding"]] <- SeuratObject::CreateDimReducObject(
    xy,
    key = "EMB_",
    assay = "RNA"
  )
  out <- RunVECTOR(x, reduction = "embedding", grid.n = 3L, verbose = FALSE)
  actual <- out@tools$VECTOR
  expected_time <- c(
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    2,
    2,
    2,
    2,
    2,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    0,
    0,
    1
  )
  expect_equal(unname(out$VECTOR_Pseudotime), expected_time, tolerance = 0)
  expect_identical(actual$summit, c(8L, 12L))
  expect_true(all(out$VECTOR_Score >= 0 & out$VECTOR_Score <= 0.5))
  expect_equal(
    vector_quantile_polarization(pcs),
    vector_quantile_polarization(-pcs),
    tolerance = 1e-15
  )
  expect_identical(names(actual$score), ids)
  expect_true(all(
    is.finite(actual$arrows$xend) & is.finite(actual$arrows$yend)
  ))
})

test_that("FitDevo samples training cells before Seurat evaluates the subset", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("withr")
  withr::local_seed(64)
  mat <- matrix(
    stats::rpois(40L * 50L, lambda = 4),
    nrow = 40L,
    dimnames = list(paste0("G", seq_len(40L)), paste0("CELL", seq_len(50L)))
  )
  mat <- Matrix::Matrix(mat, sparse = TRUE)
  bgw <- stats::setNames(seq_len(nrow(mat)) %% 2, rownames(mat))
  expected <- withr::with_seed(734L, colnames(mat)[sample.int(ncol(mat), 27L)])
  ref <- SeuratObject::CreateSeuratObject(mat, project = "ALL")
  ref <- Seurat::NormalizeData(ref, verbose = FALSE)
  ref <- subset(ref, cells = expected)
  ref <- Seurat::FindVariableFeatures(ref, nfeatures = 25L, verbose = FALSE)
  vars <- SeuratObject::VariableFeatures(ref)
  ref <- Seurat::ScaleData(ref, features = vars, verbose = FALSE)
  ref <- Seurat::RunPCA(
    ref,
    features = vars,
    npcs = 3L,
    seed.use = 734L,
    verbose = FALSE
  )
  genes <- sort(names(bgw))
  train <- SeuratObject::LayerData(ref, assay = "RNA", layer = "data")
  coefficients <- stats::cor(
    t(as.matrix(train[genes, , drop = FALSE])),
    SeuratObject::Embeddings(ref, "pca")
  )
  coefficients[is.na(coefficients)] <- 0
  predictors <- as.data.frame(coefficients)
  predictors$background <- unname(bgw[genes])
  model <- stats::glm(
    background ~ .,
    data = predictors,
    family = stats::binomial()
  )
  expected_weights <- bgw[genes] +
    as.integer(stats::predict(model, type = "link") > 0)
  state <- .Random.seed
  result <- suppressWarnings(RunFitDevo(
    mat,
    bgw = bgw,
    nfeatures = 25L,
    sample.specific = TRUE,
    pc.num = 3L,
    max.cells = 27L,
    seed = 734L,
    verbose = FALSE
  ))
  expect_identical(result$weights, expected_weights)
  expect_identical(names(result$scores), colnames(mat))
  expect_identical(.Random.seed, state)
})

test_that("VECTOR ranks preserve ties and reject undefined polarization", {
  pcs <- cbind(PC1 = c(3, 1, 1, 2, 4), PC2 = c(2, -1, 2, 0, 1))
  rownames(pcs) <- paste0("cell", seq_len(nrow(pcs)))
  ranks <- apply(pcs, 2L, rank, ties.method = "average")
  bounds <- apply(ranks, 2L, range)
  expected <- rowMeans(abs(
    sweep(
      sweep(ranks, 2L, bounds[1L, ], "-"),
      2L,
      bounds[2L, ] - bounds[1L, ],
      "/"
    ) -
      0.5
  ))
  expect_identical(vector_rank_components(pcs)$ranked, ranks)
  expect_identical(vector_quantile_polarization(pcs), expected)
  expect_error(vector_rank_components(cbind(pcs, constant = 1)), "constant")
  pcs[1L, 1L] <- Inf
  expect_error(vector_rank_components(pcs), "finite")
})

test_that("FWP influence reduction preserves the original column arithmetic", {
  withr::local_seed(17L)
  compare <- function(m, w) {
    w <- w - mean(w)
    ss <- sum(w^2)
    reference <- apply(m, 2L, function(x) {
      x <- x - mean(x)
      products <- x * w
      xy <- sum(products)
      n <- sum(x^2)
      baseline <- xy / sqrt(n * ss)
      change <- ((xy + products) / sqrt((n + x^2) * (ss + w^2)) - baseline) /
        ((1 - baseline^2) / (length(x) - 1L))
      change[is.na(change) | change < 0] <- 0
      change
    })
    expect_identical(
      fwp_peak_change_cpp(m, w, ss, capabilities("long.double")),
      apply(reference, 1L, max)
    )
  }
  x <- matrix(rnorm(72L), 12L)
  x[, 2L] <- 2
  compare(x, x[, 1L])
  compare(x, rep(1, nrow(x)))
  compare(matrix(sample.int(100L, 72L, replace = TRUE), 12L), rnorm(12L))
  compare(x > 0, rnorm(12L))
})
