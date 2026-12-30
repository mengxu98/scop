test_that("GRN benchmark metrics compute exact AUROC, AUPRC, EPR, and F1", {
  gold <- data.frame(
    source = c("TF1", "TF1", "TF2", "TF2"),
    target = c("G1", "G2", "G3", "G4"),
    stringsAsFactors = FALSE
  )
  edges_perfect <- data.frame(
    source = c("TF1", "TF1", "TF2", "TF2", "TF1", "TF1", "TF2", "TF2"),
    target = c("G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8"),
    score = c(0.95, 0.90, 0.88, 0.85, 0.20, 0.15, 0.10, 0.05),
    stringsAsFactors = FALSE
  )
  ev <- benchmark_compute_grn_metrics(edges_perfect, gold)
  expect_equal(ev$summary[["AUROC"]], 1)
  expect_equal(ev$summary[["AUPRC"]], 1)
  expect_equal(ev$summary[["F1_topK"]], 1)
  expect_equal(ev$summary[["EPR"]], 2)

  edges_inverted <- edges_perfect
  edges_inverted$score <- rev(edges_perfect$score)
  ev_bad <- benchmark_compute_grn_metrics(edges_inverted, gold)
  expect_equal(ev_bad$summary[["AUROC"]], 0)
  expect_equal(ev_bad$summary[["F1_topK"]], 0)
  expect_equal(ev_bad$summary[["EPR"]], 0)
})

test_that("Deconvolution benchmark metrics handle proportions, percentages, and JSD bounds", {
  truth <- matrix(
    c(0.7, 0.2, 0.1, 0.1, 0.6, 0.3, 0.2, 0.3, 0.5),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("S", 1:3), c("Alpha", "Beta", "Ductal"))
  )
  ev_perf <- benchmark_compute_deconvolution_metrics(truth, truth)
  expect_equal(ev_perf$summary[["Pearson"]], 1)
  expect_equal(ev_perf$summary[["RMSE"]], 0)
  expect_equal(ev_perf$summary[["MAE"]], 0)
  expect_equal(ev_perf$summary[["JSD"]], 0)

  noisy <- pmax(
    truth +
      matrix(
        c(-0.1, 0.05, 0.05, 0.1, -0.1, 0, -0.05, 0.05, 0),
        nrow = 3,
        byrow = TRUE
      ),
    0
  )
  ev_noisy <- benchmark_compute_deconvolution_metrics(noisy, truth)
  expect_true(
    ev_noisy$summary[["Pearson"]] < 1 && ev_noisy$summary[["Pearson"]] > 0.8
  )
  expect_true(ev_noisy$summary[["JSD"]] > 0 && ev_noisy$summary[["JSD"]] <= 1)
  expect_identical(nrow(ev_noisy$per_celltype), 3L)

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      counts = matrix(1, 2, 3, dimnames = list(c("G1", "G2"), paste0("S", 1:3)))
    ),
    colData = S4Vectors::DataFrame(
      Alpha = truth[, 1] * 100,
      Beta = truth[, 2] * 100,
      Ductal = truth[, 3] * 100,
      row.names = paste0("S", 1:3)
    )
  )
  fractions <- matrix(
    c(.03, .62, .35, .03, .52, .45, .03, .66, .31),
    nrow = 3,
    byrow = TRUE,
    dimnames = dimnames(truth)
  )
  fractions[1L, 2L] <- fractions[1L, 2L] + .Machine$double.eps
  tied <- benchmark_resolve_deconv_truth(se, fractions)
  expect_identical(as.numeric(tied), as.numeric(fractions))
  expect_identical(length(unique(tied[, 1L])), 1L)
  counts <- round(fractions * 100)
  expect_equal(
    as.numeric(benchmark_resolve_deconv_truth(se, counts, "abundance")),
    as.numeric(counts / 100)
  )
  resolved <- benchmark_resolve_deconv_truth(se, c("Alpha", "Beta", "Ductal"))
  expect_equal(rowSums(resolved), stats::setNames(rep(1, 3), paste0("S", 1:3)))
})

test_that("RunBenchmark and BenchmarkPlot work end-to-end across annotation, deconvolution, GRN, and CCC", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        rpois(60, 5),
        nrow = 6,
        dimnames = list(paste0("G", 1:6), paste0("C", 1:10))
      ),
      sparse = TRUE
    )
  )
  srt$CellType <- rep(c("T", "B", "Mono", "NK", "DC"), each = 2)

  expected <- as.character(srt$CellType)
  reference <- SeuratObject::RenameCells(srt, add.cell.id = "ref")
  testthat::local_mocked_bindings(
    RunCellAnnotation = function(
      object,
      method,
      label_col = ".scop_bench_label",
      score_col = ".scop_bench_score",
      ...
    ) {
      expect_false("CellType" %in% colnames(object[[]]))
      pred <- expected
      if (identical(method, "SciBet")) {
        pred[c(9, 10)] <- "Mono"
      } else if (identical(method, "KNNPredict")) {
        pred[c(7, 8, 9, 10)] <- "B"
      }
      object[[label_col]] <- pred
      object[[score_col]] <- if (identical(method, "SingleR")) 0.92 else 0.78
      object
    },
    RunSpatialDeconvolution = function(
      object,
      method,
      tool_name = method,
      ...
    ) {
      truth <- matrix(
        c(rep(c(0.6, 0.3, 0.1), 5), rep(c(0.2, 0.5, 0.3), 5)),
        nrow = 10,
        byrow = TRUE,
        dimnames = list(colnames(object), c("Alpha", "Beta", "Ductal"))
      )
      shift <- if (identical(method, "RCTD")) 0.02 else 0.15
      mat <- pmax(truth + shift, 0.01)
      mat <- sweep(mat, 1L, rowSums(mat), "/")
      object@tools[[tool_name]] <- list(proportions = mat)
      object
    },
    spatial_deconvolution_matrix = function(
      srt,
      tool_name,
      check_coordinates = FALSE
    ) {
      srt@tools[[tool_name]]$proportions
    },
    RunGRN = function(object, methods, ...) {
      if (identical(methods, "PPCOR")) {
        data.frame(
          source = c("G1", "G1", "G2", "G2", "G3", "G3"),
          target = c("G2", "G3", "G4", "G5", "G6", "G1"),
          score = c(0.9, 0.8, 0.7, 0.2, 0.15, 0.1),
          stringsAsFactors = FALSE
        )
      } else {
        data.frame(
          source = c("G1", "G1", "G2", "G2", "G3", "G3"),
          target = c("G2", "G3", "G4", "G5", "G6", "G1"),
          score = c(0.3, 0.2, 0.85, 0.75, 0.65, 0.1),
          stringsAsFactors = FALSE
        )
      }
    },
    RunCCC = function(object, group.by, methods, ...) {
      tbl <- if (identical(methods, "CellChat")) {
        data.frame(
          sender = c("T", "B", "Mono"),
          receiver = c("B", "T", "T"),
          ligand = c("L1", "L2", "L3"),
          receptor = c("R1", "R2", "R3"),
          stringsAsFactors = FALSE
        )
      } else {
        data.frame(
          sender = c("T", "B", "NK"),
          receiver = c("B", "T", "DC"),
          ligand = c("L1", "L2", "L4"),
          receptor = c("R1", "R2", "R4"),
          stringsAsFactors = FALSE
        )
      }
      object@tools[["CCC"]] <- list(long_table = tbl)
      object
    }
  )

  res_ann <- RunBenchmark(
    srt,
    task = "annotation",
    gold_standard = "CellType",
    methods = c("SingleR", "SciBet", "KNNPredict"),
    reference = reference,
    reference_label = "CellType",
    keep_object = TRUE,
    verbose = FALSE
  )
  expect_s3_class(res_ann, "annotation_benchmark_result")
  expect_null(res_ann$object@tools$AnnotationBenchmark$object)
  expect_identical(
    benchmark_get_result(res_ann$object, task = "annotation")$task,
    "annotation"
  )
  expect_s3_class(BenchmarkPlot(res_ann, plot_type = "overview"), "patchwork")
  expect_s3_class(BenchmarkPlot(res_ann, plot_type = "confusion"), "ggplot")
  expect_s3_class(BenchmarkPlot(res_ann, plot_type = "per_class"), "ggplot")
  expect_s3_class(BenchmarkPlot(res_ann, plot_type = "heatmap"), "ggplot")

  truth_prop <- matrix(
    c(rep(c(0.6, 0.3, 0.1), 5), rep(c(0.2, 0.5, 0.3), 5)),
    nrow = 10,
    byrow = TRUE,
    dimnames = list(colnames(srt), c("Alpha", "Beta", "Ductal"))
  )
  res_dec <- RunBenchmark(
    srt,
    task = "deconvolution",
    gold_standard = truth_prop,
    methods = c("RCTD", "CARD"),
    reference = reference,
    reference_label = "CellType",
    verbose = FALSE
  )
  expect_s3_class(res_dec, "deconvolution_benchmark_result")
  ord_dec <- benchmark_plot_method_levels(
    res_dec,
    c("Pearson", "RMSE", "JSD"),
    "quality"
  )
  expect_identical(ord_dec[[1L]], "RCTD")
  expect_s3_class(BenchmarkPlot(res_dec, plot_type = "overview"), "patchwork")
  expect_s3_class(BenchmarkPlot(res_dec, plot_type = "correlation"), "ggplot")
  expect_s3_class(
    BenchmarkPlot(res_dec, plot_type = "celltype_error"),
    "ggplot"
  )
  expect_s3_class(BenchmarkPlot(res_dec, plot_type = "heatmap"), "ggplot")

  gold_grn <- data.frame(
    source = c("G1", "G1", "G2"),
    target = c("G2", "G3", "G4"),
    stringsAsFactors = FALSE
  )
  res_grn <- RunBenchmark(
    srt,
    task = "grn",
    gold_standard = gold_grn,
    methods = c("PPCOR", "GNIPLR"),
    verbose = FALSE
  )
  expect_s3_class(res_grn, "grn_benchmark_result")
  expect_s3_class(BenchmarkPlot(res_grn, plot_type = "overview"), "patchwork")
  expect_s3_class(BenchmarkPlot(res_grn, plot_type = "pr_roc"), "patchwork")
  expect_s3_class(BenchmarkPlot(res_grn, plot_type = "overlap"), "ggplot")
  expect_s3_class(BenchmarkPlot(res_grn, plot_type = "heatmap"), "ggplot")

  gold_ccc <- data.frame(
    sender = c("T", "B"),
    receiver = c("B", "T"),
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    stringsAsFactors = FALSE
  )
  res_ccc <- RunBenchmark(
    srt,
    task = "ccc",
    group.by = "CellType",
    methods = c("CellChat", "LIANA"),
    gold_standard = gold_ccc,
    verbose = FALSE
  )
  expect_s3_class(res_ccc, "ccc_benchmark_result")
  expect_s3_class(BenchmarkPlot(res_ccc, plot_type = "overview"), "patchwork")
  expect_s3_class(
    BenchmarkPlot(res_ccc, plot_type = "concordance"),
    "patchwork"
  )
  expect_s3_class(BenchmarkPlot(res_ccc, plot_type = "heatmap"), "ggplot")
})
