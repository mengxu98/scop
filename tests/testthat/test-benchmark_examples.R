test_that("real examples cover every task and preserve scores on replay", {
  cache <- Sys.getenv("SCOP_TEST_DATA_CACHE")
  skip_if(!nzchar(cache), "Requires the local example data cache")
  cases <- list(
    c(
      "annotation",
      "sc_mixology",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c(
      "annotation",
      "pbmc_facs",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c("deconvolution", "sc_mixology", "RMSE", "Mean", "NNLS"),
    c(
      "annotation",
      "panc8_celseq",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c(
      "annotation",
      "panc8_celseq2",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c(
      "annotation",
      "panc8_fluidigmc1",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c(
      "annotation",
      "panc8_smartseq2",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c(
      "annotation",
      "panc8_sub",
      "accuracy",
      "Majority",
      "SciBet",
      "KNNPredict"
    ),
    c("deconvolution", "pancreas_sub", "RMSE", "Mean", "NNLS"),
    c("integration", "panc8_sub", "overall", "Uncorrected", "Harmony"),
    c("integration", "sc_mixology", "overall", "Uncorrected", "Harmony"),
    c(
      "spatial_domain",
      "visium_human_pancreas_sub",
      "ARI",
      "KMeans",
      "SmoothClust"
    ),
    c("grn", "panc8_sub", "AUPRC", "Correlation", "PPCOR"),
    c("ccc", "panc8_sub", "F1", "ExpressionSupport"),
    c("cnv", "GSE70630", "balanced_accuracy", "ReferenceState", "fastCNV"),
    c("metabolism", "islet_bulk", "top_k_recovery", "MeanExpression", "AUCell"),
    c("atac", "pbmcmultiome_sub", "celltype_purity", "StreamingLSI"),
    c("multiome", "pbmcmultiome_sub", "top1", "Cosine", "Pearson")
  )
  fitted <- tuned <- 0L
  for (case in cases) {
    input <- PrepareDB(
      db = "Benchmark",
      dataset = case[2],
      task = case[1],
      seed = 1L,
      cache_dir = cache,
      offline = TRUE,
      verbose = FALSE
    )$Benchmark
    if (case[2] == "panc8_celseq") {
      folds <- RunBenchmark(
        input,
        methods = "Majority",
        split = list(strategy = "kfold", k = 2L),
        seed = 1L,
        verbose = FALSE
      )
      for (combined in list(c(folds), EvaluateBenchmark(c(folds)))) {
        expect_identical(combined$provenance$source, folds$provenance$source)
        expect_identical(combined$predictions, folds$predictions)
      }
    }
    for (method in case[-(1:3)]) {
      fit <- RunBenchmark(
        input,
        methods = method,
        seed = 1L,
        skip_failed = FALSE,
        keep_object = FALSE,
        verbose = FALSE
      )
      expect_identical(fit$runs$evaluation_status, "success")
      expect_true(is.finite(fit$summary[[case[3]]]))
      scores <- function(x) {
        x$metrics[
          x$metrics$category != "efficiency",
          c(
            "method",
            "metric",
            "value",
            "direction",
            "ranking",
            "comparable",
            "n_evaluated"
          )
        ]
      }
      expect_equal(
        scores(EvaluateBenchmark(fit)),
        scores(fit),
        tolerance = 1e-12
      )
      fitted <- fitted + 1L
      if (
        (startsWith(case[2], "panc8_") &&
          case[2] != "panc8_sub" &&
          method != "Majority") ||
          (case[2] == "sc_mixology" && method == "KNNPredict")
      ) {
        grid <- if (case[2] == "sc_mixology") {
          c(100L, 500L, 2000L)
        } else {
          c(100L, 500L, 1000L)
        }
        search <- TuneBenchmark(
          input,
          method = method,
          parameters = list(nfeatures = grid),
          metric = case[3],
          seed = 1L,
          verbose = FALSE
        )
        expect_identical(search$status, "success")
        expect_equal(nrow(as.data.frame(search)), 3L)
        best <- search$test_results$tuned
        replay <- EvaluateBenchmark(best)
        expect_identical(replay$provenance$parameter_set, "tuned")
        expect_equal(scores(replay), scores(best), tolerance = 1e-12)
        tuned <- tuned + 1L
      }
    }
  }
  expect_equal(c(fitted, tuned), c(41L, 9L))
})
