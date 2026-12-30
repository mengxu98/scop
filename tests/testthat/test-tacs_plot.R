test_that("GetSimilarFeatures min/max aggregation matches legacy apply", {
  correlations <- rbind(
    GeneA = c(0.2, -0.5, 0.4),
    GeneB = c(NA_real_, NA_real_, NA_real_),
    GeneC = c(0.8, 0.1, -0.2)
  )

  expect_identical(
    get_similar_features_aggregate(correlations, "min"),
    apply(correlations, 1, min)
  )
  expect_identical(
    get_similar_features_aggregate(correlations, "max"),
    apply(correlations, 1, max)
  )
})

test_that("GetSimilarFeatures preserves feature names", {
  expression <- rbind(
    Query = c(1, 2, 3, 4, 5),
    Similar = c(1, 2, 3, 4, 5),
    Different = c(5, 1, 4, 2, 3),
    Opposite = c(5, 4, 3, 2, 1)
  )
  colnames(expression) <- paste0("Cell", seq_len(ncol(expression)))
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(expression, sparse = TRUE)
  )
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)

  similar <- GetSimilarFeatures(
    srt,
    features = "Query",
    n = 2,
    assay = "RNA",
    layer = "data",
    verbose = FALSE
  )

  expect_type(similar, "character")
  expect_length(similar, 2)
  expect_true(all(similar %in% setdiff(rownames(srt), "Query")))

  similar_multiple <- GetSimilarFeatures(
    srt,
    features = c("Query", "Different"),
    n = 1,
    assay = "RNA",
    layer = "data",
    verbose = FALSE
  )

  expect_type(similar_multiple, "character")
  expect_length(similar_multiple, 1)
  expect_true(all(
    similar_multiple %in% setdiff(rownames(srt), c("Query", "Different"))
  ))
})

test_that("GetSimilarFeatures multi-query normalizes query SDs and FetchDataZero forwards cells", {
  set.seed(7)
  n_cells <- 40L
  q_small <- rnorm(n_cells, sd = 0.01) + 5
  q_big <- rnorm(n_cells, sd = 10) + 50
  c_small <- q_small * 2 + rnorm(n_cells, sd = 0.001)
  c_big <- q_big * 0.5 + rnorm(n_cells, sd = 4)
  const_gene <- rep(3, n_cells)
  mat <- rbind(
    QSmall = q_small,
    QBig = q_big,
    CSmall = c_small,
    CBig = c_big,
    Const = const_gene
  )
  colnames(mat) <- paste0("C", seq_len(n_cells))
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(abs(mat), sparse = TRUE)
  )
  SeuratObject::LayerData(srt[["RNA"]], layer = "data") <- Matrix::Matrix(
    mat,
    sparse = TRUE
  )

  res <- GetSimilarFeatures(
    srt,
    features = c("QSmall", "QBig"),
    n = 5L,
    aggregator = "max",
    verbose = FALSE
  )
  expect_identical(res[[1L]], "CSmall")
  expect_false(anyNA(res))

  sub_cells <- paste0("C", 1:10)
  fd <- FetchDataZero(
    srt,
    c("QSmall", "MissingGene"),
    cells = sub_cells,
    verbose = FALSE
  ) |>
    suppressWarnings()
  expect_identical(rownames(fd), sub_cells)
  expect_true(all(fd$MissingGene == 0))
  expect_error(
    FetchDataZero(srt, "QSmall", bogus_arg = 1, verbose = FALSE),
    "Unsupported"
  )
})
