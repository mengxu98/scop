test_that("RunAugur writes per-cell AUC metadata from factor cell types", {
  counts <- matrix(
    c(
      5,
      0,
      4,
      0,
      0,
      3,
      0,
      2,
      2,
      1,
      3,
      1
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:3), paste0("Cell", 1:4))
  )
  srt <- Seurat::CreateSeuratObject(
    counts = methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  )
  srt$celltype <- factor(c("alpha", "beta", "alpha", "beta"))
  srt$tech <- factor(c("A", "A", "B", "B"))

  testthat::local_mocked_bindings(
    augur_cpp = function(...) {
      list(
        AUC = data.frame(
          cell_type = c("alpha", "beta"),
          auc = c(0.8, 0.6)
        )
      )
    }
  )

  out <- RunAugur(
    srt,
    celltype.by = "celltype",
    label.by = "tech",
    n_subsamples = 1,
    subsample_size = 2,
    min_cells = 1,
    verbose = FALSE
  )

  expect_true("augur_auc" %in% colnames(out@meta.data))
  expect_true("augur_rank" %in% colnames(out@meta.data))
  expect_equal(unname(out$augur_auc), c(0.8, 0.6, 0.8, 0.6))
  expect_equal(unname(out$augur_rank), c(1, 2, 1, 2))
})

test_that("Augur sparse subsampling matches the dense variable-gene reference", {
  mat <- methods::as(
    Matrix::Matrix(
      matrix(
        c(
          0,
          0,
          0,
          0,
          0,
          0,
          1,
          0,
          1,
          0,
          1,
          0,
          2,
          2,
          2,
          2,
          2,
          2,
          0,
          4,
          0,
          4,
          0,
          4,
          5,
          1,
          5,
          1,
          2,
          1
        ),
        nrow = 5,
        byrow = TRUE,
        dimnames = list(paste0("Gene", 1:5), paste0("Cell", 1:6))
      ),
      sparse = TRUE
    ),
    "dgCMatrix"
  )
  selected <- c(1L, 3L, 5L)
  dense <- t(as.matrix(mat[, selected, drop = FALSE]))
  expected <- dense[,
    apply(dense, 2L, function(x) any(x != x[[1L]])),
    drop = FALSE
  ]

  actual <- augur_subsample_cpp(mat, selected)
  expect_identical(actual, expected)
})

test_that("Augur retains a feature named label alongside the classification labels", {
  for (pkg in c(
    "rsample",
    "yardstick",
    "sparseMatrixStats",
    "randomForest",
    "lmtest"
  )) {
    testthat::skip_if_not_installed(pkg)
  }

  cells <- paste0("cell", seq_len(48L))
  counts <- Matrix::Matrix(
    rbind(
      label = rep(c(1, 6), each = 24L),
      Gene2 = rep(c(1, 3, 5, 2), 12L),
      Gene3 = rep(c(0, 2, 1), 16L)
    ),
    sparse = TRUE
  )
  colnames(counts) <- cells
  counts <- methods::as(counts, "dgCMatrix")
  meta <- data.frame(
    cell_type = factor(rep("alpha", length(cells))),
    label = factor(rep(c("A", "B"), each = 24L)),
    row.names = cells
  )
  run <- function(counts) {
    set.seed(581)
    augur_cpp(
      counts,
      meta,
      n_subsamples = 2L,
      subsample_size = 12L,
      cores = 1L,
      verbose = FALSE,
      rf_params = list(trees = 15L, mtry = 2L, importance = "accuracy")
    )
  }
  expected <- counts
  rownames(expected)[1L] <- "label1"
  expect_warning(actual <- run(counts), "Renaming")
  reference <- run(expected)
  expect_identical(actual, reference)
  expect_true("label1" %in% actual$feature_importance$gene)
})

test_that("early selection of cells keeps Augur feature order and values", {
  x <- Matrix::sparseMatrix(
    i = c(1L, 3L, 1L, 4L, 4L, 1001L),
    j = c(1L, 1L, 3L, 2L, 4L, 4L),
    x = c(1, 0, 3, 2, 5, 2),
    dims = c(1001L, 4L),
    dimnames = list(paste0("g", seq_len(1001L)), paste0("c", 1:4))
  )
  cells <- c(4L, 1L, 3L)
  set.seed(33L)
  before <- augur_subsample_cpp(augur_select_random(x, 0.5), cells)
  rng <- .Random.seed
  set.seed(33L)
  after <- augur_subsample_cpp(
    augur_select_random(x[, cells, drop = FALSE], 0.5),
    seq_along(cells)
  )
  expect_identical(after, before)
  expect_identical(.Random.seed, rng)
})

test_that("numeric fold matrices preserve forest votes, importance, and RNG", {
  skip_if_not_installed("randomForest")
  dat <- data.frame(g1 = rep(0:5, 4L), g2 = rep(c(4, 1, 2, 0), 6L))
  y <- factor(rep(c("a", "b", "c"), each = 8L))
  run <- function(x, test) {
    set.seed(18L)
    model <- randomForest::randomForest(
      x = x,
      y = y,
      ntree = 12L,
      importance = TRUE
    )
    list(
      pred = stats::predict(model, test),
      prob = stats::predict(model, test, type = "prob"),
      importance = model$importance,
      rng = .Random.seed
    )
  }
  test <- dat[c(4, 8, 3, 1, 2), , drop = FALSE]
  expect_identical(run(data.matrix(dat), data.matrix(test)), run(dat, test))
})

test_that("Augur fold indices preserve stratification and predictor names", {
  skip_if_not_installed("rsample")
  for (classes in c(2L, 3L)) {
    y <- factor(
      rep(letters[seq_len(classes)], each = 12L),
      levels = rev(letters[seq_len(classes)])
    )
    dat <- data.frame(
      `a-b` = rep(0:5, length.out = length(y)),
      x = rep(c(0, 1, 4, 0), length.out = length(y)),
      label = y,
      check.names = FALSE
    )
    for (named in c(FALSE, TRUE)) {
      row.names(dat) <- if (named) {
        paste0("cell-", rev(seq_len(nrow(dat))))
      } else {
        NULL
      }
      predictors <- data.matrix(dat[, names(dat) != "label", drop = FALSE])
      set.seed(67L)
      full <- rsample::vfold_cv(dat, v = 3, strata = "label")
      rng <- .Random.seed
      set.seed(67L)
      slim <- rsample::vfold_cv(
        dat[, "label", drop = FALSE],
        v = 3,
        strata = "label"
      )
      expect_identical(.Random.seed, rng)
      expect_identical(full$id, slim$id)
      for (fold in seq_along(full$splits)) {
        for (type in c("analysis", "assessment")) {
          ref <- as.data.frame(full$splits[[fold]], data = type)
          label <- as.data.frame(slim$splits[[fold]], data = type)
          idx <- as.integer(slim$splits[[fold]], data = type)
          got <- predictors[idx, , drop = FALSE]
          rownames(got) <- if (.row_names_info(label) > 0L) {
            row.names(label)
          } else {
            NULL
          }
          expect_identical(
            got,
            data.matrix(ref[, names(ref) != "label", drop = FALSE])
          )
          expect_identical(label$label, ref$label)
        }
      }
    }
  }
})

test_that("the Augur C++ entry retains disk views until cell type selection", {
  x <- Matrix::sparseMatrix(
    i = 1:4,
    j = 1:4,
    x = 1:4,
    dimnames = list(letters[1:4], LETTERS[1:4])
  )
  s <- SeuratObject::CreateSeuratObject(thismatrix::write_disk_matrix(
    x,
    tempfile()
  ))
  s$pop <- c("aa", "aa", "bb", "bb")
  s$label <- c("a", "b", "a", "b")
  local_mocked_bindings(
    augur_cpp = function(expr, ...) list(X = expr),
    .package = "scop"
  )
  out <- RunAugur(
    s,
    celltype.by = "pop",
    label.by = "label",
    backend = "cpp",
    add_meta = FALSE,
    verbose = FALSE
  )
  expect_s4_class(out@tools$Augur$X, "DiskMatrix")
  expect_identical(as.matrix(out@tools$Augur$X), as.matrix(x))
})
