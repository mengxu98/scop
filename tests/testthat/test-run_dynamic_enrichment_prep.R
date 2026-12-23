test_that("RunDynamicEnrichment avoids unused raw matrices and layer retrieval", {
  counts <- Matrix::Matrix(
    matrix(
      c(2, 0, 1, 3, 1, 4),
      nrow = 2,
      dimnames = list(c("Gene1", "Gene2"), paste0("Cell", 1:3))
    ),
    sparse = TRUE
  )
  srt <- Seurat::CreateSeuratObject(counts)
  srt@tools$DynamicFeatures_L1 <- list(
    DynamicFeatures = data.frame(
      features = "Gene1",
      exp_ncells = 10,
      r.sq = 1,
      dev.expl = 1,
      padjust = 0.001,
      row.names = "Gene1"
    )
  )
  observed_features <- observed_sets <- observed_size <- NULL

  testthat::local_mocked_bindings(
    CellScoring = function(object, name, features, minGSSize, maxGSSize, ...) {
      observed_sets <<- features
      observed_size <<- c(minGSSize, maxGSSize)
      srt <- object
      srt[[name]] <- SeuratObject::CreateAssayObject(counts = counts)
      srt
    },
    RunDynamicFeatures = function(object, features, ...) {
      srt <- object
      observed_features <<- features
      srt
    },
    GetAssayData5 = function(...) {
      stop(
        "RunDynamicEnrichment should not retrieve the score layer only for row names"
      )
    },
    .package = "scop"
  )

  expect_no_error(
    out <- RunDynamicEnrichment(
      srt,
      lineages = "L1",
      score_method = "AUCell",
      features = list(Set1 = c("Gene1", "Gene2")),
      minGSSize = 1,
      maxGSSize = 10,
      backend = "r",
      verbose = FALSE
    )
  )
  expect_s4_class(out, "Seurat")
  expect_identical(observed_features, c("Gene1", "Gene2"))
  srt@tools$DynamicFeatures_L1$DynamicFeatures <- data.frame(
    features = c("Gene1", "Gene2"),
    exp_ncells = 30,
    r.sq = 1,
    dev.expl = 1,
    padjust = 0.001
  )
  expect_no_error(RunDynamicEnrichment(
    srt,
    lineages = "L1",
    score_method = "AUCell",
    TERM2GENE = data.frame(id = c("t1", "t2"), gene = c("Gene1", "Gene2")),
    TERM2NAME = data.frame(id = c("t1", "t2"), name = "Shared label"),
    minGSSize = 1,
    maxGSSize = 1,
    backend = "r",
    verbose = FALSE
  ))
  expect_identical(
    observed_sets,
    setNames(list("Gene1", "Gene2"), rep("Shared label", 2))
  )
  expect_identical(observed_size, c(1, 1))
})

test_that("dynamic UCell admits observed genes without shortening the scored set", {
  genes <- paste0("Gene", 1:9)
  y <- outer(1:9, 1:48, function(i, j) (i * j + i^2) %% 19 + 1)
  dimnames(y) <- list(genes, paste0("Cell", seq_len(ncol(y))))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(y, sparse = TRUE))
  object$L1 <- seq(0, 1, length.out = ncol(y))
  object@tools$DynamicFeatures_L1 <- list(
    DynamicFeatures = data.frame(
      features = genes[1:4],
      exp_ncells = 48,
      r.sq = 1,
      dev.expl = 1,
      padjust = 0.001
    )
  )
  features <- list(Partial = c(paste0(genes[1:3], "+"), "absent"))
  out <- suppressWarnings(RunDynamicEnrichment(
    object,
    lineages = "L1",
    score_method = "UCell",
    features = features,
    layer = "counts",
    minGSSize = 3L,
    maxGSSize = 3L,
    cores = 1L,
    verbose = FALSE
  ))
  result <- SeuratObject::LayerData(out[["custom"]], layer = "data")
  expected <- run_ucell_scores(
    Matrix::Matrix(y, sparse = TRUE),
    features,
    cores = 1L
  )
  skipped <- run_ucell_scores(
    Matrix::Matrix(y, sparse = TRUE),
    features,
    missing_genes = "skip",
    cores = 1L
  )
  expect_identical(colnames(result), colnames(y))
  expect_identical(rownames(result), "custom-Partial")
  expect_identical(unname(as.numeric(result)), unname(as.numeric(expected)))
  expect_false(identical(as.numeric(result), as.numeric(skipped)))
})
