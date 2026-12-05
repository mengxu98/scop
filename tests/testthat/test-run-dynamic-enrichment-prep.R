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
    GetAssayData5 = function(...) stop("RunDynamicEnrichment should not retrieve the score layer only for row names"),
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
    features = c("Gene1", "Gene2"), exp_ncells = 30,
    r.sq = 1, dev.expl = 1, padjust = 0.001
  )
  expect_no_error(RunDynamicEnrichment(srt,
    lineages = "L1", score_method = "AUCell",
    TERM2GENE = data.frame(id = c("t1", "t2"), gene = c("Gene1", "Gene2")),
    TERM2NAME = data.frame(id = c("t1", "t2"), name = "Shared label"),
    minGSSize = 1, maxGSSize = 1, backend = "r", verbose = FALSE
  ))
  expect_identical(observed_sets, setNames(list("Gene1", "Gene2"), rep("Shared label", 2)))
  expect_identical(observed_size, c(1, 1))

})
