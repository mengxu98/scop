make_p0_benchmark_result <- function(
  task = "spatial_domain",
  ari = c(0.84, 0.65, 0.45),
  nmi = c(0.81, 0.66, 0.48),
  rt = c(40, 1.5, 8.2),
  seed = 1L
) {
  methods <- c("STAGATE", "BayesSpace", "BANKSY")
  sm <- data.frame(
    method = methods,
    ARI = ari,
    NMI = nmi,
    runtime_s = rt,
    peak_memory_mb = c(1800, 210, 680),
    status = "success",
    stringsAsFactors = FALSE
  )
  mt <- rbind(
    data.frame(
      method = methods,
      metric = "ARI",
      value = ari,
      direction = "higher",
      category = "accuracy",
      status = "success",
      stringsAsFactors = FALSE
    ),
    data.frame(
      method = methods,
      metric = "NMI",
      value = nmi,
      direction = "higher",
      category = "accuracy",
      status = "success",
      stringsAsFactors = FALSE
    ),
    data.frame(
      method = methods,
      metric = "runtime_s",
      value = rt,
      direction = "lower",
      category = "efficiency",
      status = "success",
      stringsAsFactors = FALSE
    )
  )
  new_benchmark_result(
    task = task,
    summary = sm,
    metrics = mt,
    parameters = list(seed = seed)
  )
}

test_that("GRN metrics do not inflate sparse 1-edge predictions over full gold space", {
  gold <- data.frame(
    source = rep(paste0("TF", 1:10), each = 10),
    target = paste0("G", seq_len(100)),
    stringsAsFactors = FALSE
  )
  sparse_one <- data.frame(
    source = "TF1",
    target = "G1",
    score = 0.99,
    stringsAsFactors = FALSE
  )
  ev_sparse <- benchmark_compute_grn_metrics(sparse_one, gold)
  expect_equal(ev_sparse$summary[["coverage"]], 0.01)
  expect_equal(ev_sparse$summary[["AUPRC"]], 0.01)
  expect_true(is.na(ev_sparse$summary[["AUROC"]]))
  expect_equal(ev_sparse$summary[["precision_topK"]], 0.01)
  expect_equal(ev_sparse$summary[["recall_topK"]], 0.01)
  expect_equal(ev_sparse$summary[["F1_topK"]], 0.01)
  expect_identical(ev_sparse$n_expected, 100L)
  expect_identical(ev_sparse$n_evaluated, 1L)

  sparse_with_negs <- rbind(
    sparse_one,
    data.frame(
      source = "TF1",
      target = paste0("NEG", 1:99),
      score = seq(0.5, 0.01, length.out = 99),
      stringsAsFactors = FALSE
    )
  )
  ev_neg <- benchmark_compute_grn_metrics(sparse_with_negs, gold)
  expect_equal(ev_neg$summary[["AUPRC"]], 0.01)
  expect_equal(ev_neg$summary[["AUROC"]], 0.01)
  expect_equal(ev_neg$summary[["coverage"]], 0.01)
})

test_that("Annotation and deconvolution metrics account for unassigned cells and missing cell types", {
  truth <- rep(c("A", "B"), each = 5)
  pred_reject <- c("A", "A", rep(NA_character_, 8))
  ev_ann <- benchmark_compute_annotation_metrics(pred_reject, truth)
  expect_equal(ev_ann$summary[["coverage"]], 0.2)
  expect_equal(ev_ann$summary[["unassigned_rate"]], 0.8)
  expect_equal(ev_ann$summary[["accuracy"]], 0.2)
  expect_identical(ev_ann$n_expected, 10L)
  expect_identical(ev_ann$n_evaluated, 2L)

  truth_mat <- matrix(
    c(0.5, 0.3, 0.2, 0.2, 0.5, 0.3, 0.1, 0.2, 0.7),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("S", 1:3), c("Alpha", "Beta", "Ductal"))
  )
  pred_missing_ct <- truth_mat[, c("Alpha", "Beta"), drop = FALSE]
  ev_dec <- benchmark_compute_deconvolution_metrics(pred_missing_ct, truth_mat)
  expect_equal(ev_dec$summary[["celltype_coverage"]], 2 / 3)
  expect_equal(ev_dec$summary[["spot_coverage"]], 1)
  expect_gt(ev_dec$summary[["RMSE"]], 0.15)
  expect_identical(nrow(ev_dec$per_celltype), 3L)
  expect_identical(
    ev_dec$per_celltype$present,
    c(TRUE, TRUE, FALSE)
  )
})

test_that("CCC benchmark unifies comparison granularity and separates concordance from accuracy", {
  tbl_lr <- data.frame(
    sender = c("T", "B"),
    receiver = c("B", "T"),
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    stringsAsFactors = FALSE
  )
  tbl_iname <- data.frame(
    sender = c("T", "B"),
    receiver = c("B", "T"),
    interaction_name = c("L1_R1", "L2_R2"),
    stringsAsFactors = FALSE
  )
  gran <- benchmark_ccc_resolve_granularity(list(A = tbl_lr, B = tbl_iname))
  expect_identical(gran, "interaction")
  k1 <- benchmark_ccc_interaction_keys(tbl_lr, granularity = gran)
  k2 <- benchmark_ccc_interaction_keys(tbl_iname, granularity = gran)
  expect_identical(k1, k2)
  ev <- benchmark_compute_ccc_metrics(list(A = k1, B = k2))
  expect_equal(ev$jaccard["A", "B"], 1)

  ccc <- EvaluateBenchmark(list(A = tbl_lr, B = tbl_iname), "ccc", tbl_lr)
  ann <- EvaluateBenchmark(
    c(x = "A", y = "B"),
    "annotation",
    c(x = "A", y = "B")
  )
  wanted <- c(
    "F1",
    "mean_jaccard",
    "consensus_rate",
    "mean_confidence",
    "coverage",
    "runtime_s"
  )
  spec <- rbind(ccc$metrics, ann$metrics)
  spec <- spec[match(wanted, spec$metric), ]
  expect_identical(
    spec$category,
    c(
      "accuracy",
      "concordance",
      "concordance",
      "diagnostic",
      "completeness",
      "efficiency"
    )
  )
  expect_identical(spec$ranking, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("Metric normalization handles target direction and scale-invariant sorting", {
  expect_error(benchmark_normalize_metric(c(1, 2, 3), "target"), "target")
  norm_t <- benchmark_normalize_metric(c(0, 1, 2), "target", target = 1)
  expect_equal(norm_t, c(0, 1, 0))

  sm <- data.frame(
    method = c("M_high_auc", "M_high_epr", "M_incomplete"),
    AUROC = c(0.95, 0.55, 0.99),
    AUPRC = c(0.90, 0.50, NA_real_),
    EPR = c(2.0, 6.0, 2.0),
    status = "success",
    stringsAsFactors = FALSE
  )
  mt <- rbind(
    data.frame(
      method = sm$method,
      metric = "AUROC",
      value = sm$AUROC,
      direction = "higher",
      category = "accuracy",
      status = "success"
    ),
    data.frame(
      method = sm$method,
      metric = "AUPRC",
      value = sm$AUPRC,
      direction = "higher",
      category = "accuracy",
      status = "success"
    ),
    data.frame(
      method = sm$method,
      metric = "EPR",
      value = sm$EPR,
      direction = "higher",
      category = "accuracy",
      status = "success"
    )
  )
  res <- new_benchmark_result(task = "grn", summary = sm, metrics = mt)
  ord <- benchmark_plot_method_levels(
    res,
    c("AUROC", "AUPRC", "EPR"),
    "quality"
  )
  expect_identical(ord[[1L]], "M_high_auc")

  expect_error(
    RunBenchmark(
      suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
        1:4,
        2,
        dimnames = list(c("G1", "G2"), c("C1", "C2"))
      ))),
      task = c("spatial_domain", "integration")
    ),
    "single"
  )
})

test_that("S3 summary and as.data.frame work on benchmark_result", {
  res <- make_p0_benchmark_result()
  sm <- summary(res, metrics = "ARI")
  expect_s3_class(sm, "data.frame")
  expect_true(all(c("method", "status", "ARI", "runtime_s") %in% colnames(sm)))
  df_m <- as.data.frame(res, what = "metrics")
  expect_s3_class(df_m, "data.frame")
  expect_true("task" %in% colnames(df_m))
  expect_identical(nrow(df_m), nrow(res$metrics))
})

test_that("ListMethods, ListResults, and GetResult provide unified discovery and access", {
  all_m <- ListMethods()
  expect_s3_class(all_m, "data.frame")
  expect_true(all(
    c(
      "task",
      "method",
      "analysis_hub",
      "runner",
      "benchmark",
      "plot_hub",
      "result_type"
    ) %in%
      colnames(all_m)
  ))
  ccc <- ListMethods("ccc")
  expect_identical(
    ccc$plot_hub,
    ifelse(ccc$method == "ExpressionSupport", "BenchmarkPlot", "CCCPlot")
  )
  expect_true(all(ListMethods(benchmark_only = TRUE)$benchmark))
  expect_error(ListMethods("unknown_task"), "Unknown")

  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))
  res_b <- make_p0_benchmark_result()
  srt@tools$SpatialBenchmark <- benchmark_strip_object(res_b)
  srt@tools$CellChat <- list(
    long_table = data.frame(sender = "A", receiver = "B")
  )
  srt@tools$ESTIMATE <- list(scores = data.frame(StromalScore = c(1, 2)))

  listed <- ListResults(srt)
  expect_s3_class(listed, "data.frame")
  expect_setequal(listed$task, c("benchmark", "ccc", "estimate"))
  expect_identical(nrow(ListResults(srt, task = "benchmark")), 1L)

  got_b <- GetResult(srt, task = "benchmark", method = "spatial_domain")
  expect_s3_class(got_b, "benchmark_result")
  expect_true(inherits(got_b$object, "Seurat"))
  got_c <- GetResult(srt, task = "ccc", method = "CellChat")
  expect_true(is.list(got_c))
  got_e <- GetResult(srt, task = "estimate")
  expect_true(is.list(got_e))
})

test_that("benchmark_combine aggregates hierarchically (Dataset -> Seed -> Method) and plots cleanly", {
  r_d1_s1 <- make_p0_benchmark_result(
    ari = c(0.80, 0.60, 0.40),
    nmi = c(0.78, 0.62, 0.42),
    seed = 1L
  )
  r_d1_s2 <- make_p0_benchmark_result(
    ari = c(0.84, 0.64, 0.44),
    nmi = c(0.82, 0.66, 0.46),
    seed = 2L
  )
  r_d2_s1 <- make_p0_benchmark_result(
    ari = c(0.70, 0.74, 0.50),
    nmi = c(0.68, 0.72, 0.52),
    seed = 1L
  )
  r_d3_s1 <- make_p0_benchmark_result(
    ari = c(0.90, 0.68, 0.48),
    nmi = c(0.88, 0.70, 0.50),
    seed = 1L
  )

  combined <- benchmark_combine(
    list(r_d1_s1, r_d1_s2, r_d2_s1, r_d3_s1),
    dataset = c("D1", "D1", "D2", "D3"),
    seed = c(1, 2, 1, 1)
  )
  expect_s3_class(combined, "benchmark_collection")
  expect_identical(combined$datasets, c("D1", "D2", "D3"))

  ds_sum <- summary(combined, by = "dataset", metrics = "ARI")
  d1_stagate <- ds_sum[ds_sum$dataset == "D1" & ds_sum$method == "STAGATE", ]
  expect_identical(d1_stagate$n_seeds, 2L)
  expect_equal(d1_stagate$value_median, 0.82)

  m_sum <- summary(combined, by = "method", metrics = "ARI")
  st_row <- m_sum[m_sum$method == "STAGATE", ]
  expect_identical(st_row$n_datasets, 3L)
  expect_equal(st_row$median, stats::median(c(0.82, 0.70, 0.90)))
  expect_equal(st_row$mean_rank, mean(c(1, 2, 1)))

  pw <- summary(combined, by = "pairwise", metrics = "ARI")
  pair_sb <- pw[pw$method_1 == "STAGATE" & pw$method_2 == "BayesSpace", ]
  expect_identical(pair_sb$n_paired, 3L)
  expect_equal(pair_sb$win_rate, 2 / 3)
  expect_true(all(c("ci_low", "ci_high", "p_value", "p_adj") %in% colnames(pw)))
  expect_true(is.finite(pair_sb$ci_low) && is.finite(pair_sb$ci_high))
  expect_true(pair_sb$ci_low <= pair_sb$median_diff)
  expect_true(pair_sb$ci_high >= pair_sb$median_diff)
  expect_true(is.finite(pair_sb$p_value) && is.finite(pair_sb$p_adj))

  small_comb <- benchmark_combine(
    list(r_d1_s1, r_d2_s1),
    dataset = c("D1", "D2")
  )
  pw_small <- summary(small_comb, by = "pairwise", metrics = "ARI")
  expect_true(all(is.na(pw_small$ci_low)))
  expect_true(all(is.na(pw_small$p_value)))

  expect_s3_class(as.data.frame(combined, what = "runs"), "data.frame")
  expect_s3_class(as.data.frame(combined, what = "method"), "data.frame")
  expect_s3_class(BenchmarkPlot(combined, plot_type = "bar"), "ggplot")
  p_hm <- BenchmarkPlot(
    combined,
    plot_type = "heatmap",
    metrics = c("ARI", "NMI", "runtime_s")
  )
  expect_s3_class(p_hm, "ggplot")
  expect_true(
    inherits(p_hm$coordinates, "CoordFixed") ||
      isTRUE(p_hm$coordinates$ratio == 1)
  )
  expect_true(inherits(p_hm$theme$axis.ticks, "element_blank"))
  p_rank <- BenchmarkPlot(
    combined,
    plot_type = "rank",
    metrics = c("ARI", "NMI", "runtime_s")
  )
  expect_s3_class(p_rank, "ggplot")
  st_ranks <- p_rank$data$rank[p_rank$data$method == "STAGATE"]
  expect_equal(mean(st_ranks), mean(c(1, 2, 1)))
  expect_s3_class(BenchmarkPlot(combined, plot_type = "paired"), "ggplot")
  p_forest <- BenchmarkPlot(
    combined,
    plot_type = "forest",
    metrics = c("ARI", "NMI")
  )
  expect_s3_class(p_forest, "ggplot")
  p_trade <- BenchmarkPlot(
    combined,
    plot_type = "tradeoff",
    metrics = c("ARI", "NMI", "runtime_s")
  )
  expect_s3_class(p_trade, "ggplot")
  expect_s3_class(
    BenchmarkPlot(
      combined,
      plot_type = "overview",
      metrics = c("ARI", "NMI", "runtime_s")
    ),
    "patchwork"
  )
  expect_s3_class(
    BenchmarkPlot(
      combined,
      plot_type = c("bar", "rank", "paired", "heatmap", "forest", "tradeoff"),
      metrics = c("ARI", "NMI", "runtime_s"),
      ncol = 2
    ),
    "patchwork"
  )

  r_other_task <- make_p0_benchmark_result(task = "annotation")
  expect_error(benchmark_combine(list(r_d1_s1, r_other_task)), "share one")
})

test_that("unified benchmark execution supports isolated subprocesses, provenance, and fit/eval timing split", {
  skip_if_not_installed("callr")
  skip_if_not_installed("ps")

  set.seed(11)
  expr <- matrix(
    stats::rpois(6 * 12, lambda = 12),
    nrow = 6,
    ncol = 12,
    dimnames = list(paste0("G", 1:6), paste0("C", 1:12))
  )
  expr[2, ] <- expr[1, ] + stats::rpois(12, 2)
  expr[4, ] <- expr[3, ] + stats::rpois(12, 2)
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = expr))
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  gold <- data.frame(
    source = c("G1", "G3"),
    target = c("G2", "G4"),
    stringsAsFactors = FALSE
  )

  res_in <- RunBenchmark(
    srt,
    task = "grn",
    methods = "PPCOR",
    gold_standard = gold,
    directed = FALSE,
    execution = "in_process",
    seed = 42L,
    verbose = FALSE
  )
  expect_s3_class(res_in, "benchmark_result")
  expect_identical(res_in$provenance$execution, "in_process")
  expect_false(isTRUE(res_in$provenance$isolated))
  expect_true(nzchar(res_in$provenance$r_version))
  expect_true(all(
    c(
      "seed",
      "requested_seed",
      "effective_seed",
      "fit_time_s",
      "extraction_time_s",
      "evaluation_time_s",
      "wall_time_s",
      "memory_method"
    ) %in%
      colnames(res_in$runs)
  ))
  expect_identical(res_in$runs$seed[[1L]], 42L)
  expect_true(is.na(res_in$runs$peak_memory_mb[[1L]]))

  res_iso <- RunBenchmark(
    srt,
    task = "grn",
    methods = "PPCOR",
    gold_standard = gold,
    directed = FALSE,
    execution = "isolated",
    seed = 42L,
    timeout = 120,
    poll_interval = 0.05,
    verbose = FALSE
  )
  expect_s3_class(res_iso, "benchmark_result")
  expect_identical(res_iso$provenance$execution, "isolated")
  expect_true(isTRUE(res_iso$provenance$isolated))
  expect_identical(res_iso$runs$status[[1L]], "success")
  if (isTRUE(ps::ps_memory_info()[["rss"]] > 0)) {
    expect_true(is.finite(res_iso$runs$peak_memory_mb[[1L]]))
    expect_gt(res_iso$runs$peak_memory_mb[[1L]], 0)
  } else {
    expect_true(is.na(res_iso$runs$peak_memory_mb[[1L]]))
  }
  expect_true("peak_memory_mb" %in% res_iso$metrics$metric)
  expect_equal(res_iso$summary$AUPRC, res_in$summary$AUPRC)
})

test_that("RunIntegration supports canonical object and methods aliases safely", {
  expect_error(
    RunIntegration(
      srt_merge = list(),
      object = list(),
      batch = "tech"
    ),
    "Supply only one"
  )
  expect_error(
    RunIntegration(
      object = list(),
      batch = "tech",
      integration_methods = "Uncorrected",
      methods = "Harmony"
    ),
    "Supply only one"
  )

  set.seed(7)
  counts <- matrix(
    stats::rpois(40 * 30, lambda = 8),
    nrow = 40,
    ncol = 30,
    dimnames = list(paste0("G", seq_len(40)), paste0("C", seq_len(30)))
  )
  counts[1:15, 1:15] <- counts[1:15, 1:15] + 10L
  counts[16:30, 16:30] <- counts[16:30, 16:30] + 10L
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts))
  srt$batch <- rep(c("b1", "b2"), length.out = 30)
  srt$celltype <- rep(c("T1", "T2"), each = 15)

  int_res <- suppressWarnings(RunIntegration(
    object = srt,
    batch = "batch",
    methods = "Uncorrected",
    nHVF = 25,
    linear_reduction_dims = 6,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2,
    neighbor_k = 5,
    verbose = FALSE
  ))
  expect_s4_class(int_res, "Seurat")
  expect_true("Uncorrectedpca" %in% SeuratObject::Reductions(int_res))

  bench_int <- suppressWarnings(RunBenchmark(
    object = srt,
    task = "integration",
    batch = "batch",
    celltype = "celltype",
    methods = "Uncorrected",
    execution = "in_process",
    seed = 11L,
    nHVF = 25,
    linear_reduction_dims = 6,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2,
    neighbor_k = 5,
    perplexity = 5,
    k_graph = 5,
    verbose = FALSE
  ))
  expect_s3_class(bench_int, "benchmark_result")
  expect_true(all(
    c("fit_time_s", "evaluation_time_s", "runtime_s", "seed") %in%
      colnames(bench_int$runs)
  ))
  expect_equal(bench_int$runs$runtime_s[[1L]], bench_int$runs$fit_time_s[[1L]])
  expect_true(is.finite(bench_int$runs$evaluation_time_s[[1L]]))
  expect_identical(bench_int$provenance$execution, "in_process")

  skip_if_not_installed("callr")
  skip_if_not_installed("ps")
  bench_int_iso <- suppressWarnings(RunBenchmark(
    object = srt,
    task = "integration",
    batch = "batch",
    celltype = "celltype",
    methods = "Uncorrected",
    execution = "isolated",
    seed = 11L,
    timeout = 120,
    nHVF = 25,
    linear_reduction_dims = 6,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2,
    neighbor_k = 5,
    perplexity = 5,
    k_graph = 5,
    verbose = FALSE
  ))
  expect_s3_class(bench_int_iso, "benchmark_result")
  expect_identical(bench_int_iso$provenance$execution, "isolated")
  expect_true(isTRUE(bench_int_iso$provenance$isolated))
  expect_identical(bench_int_iso$runs$status[[1L]], "success")
  if (isTRUE(ps::ps_memory_info()[["rss"]] > 0)) {
    expect_true(is.finite(bench_int_iso$runs$peak_memory_mb[[1L]]))
    expect_gt(bench_int_iso$runs$peak_memory_mb[[1L]], 0)
  } else {
    expect_true(is.na(bench_int_iso$runs$peak_memory_mb[[1L]]))
  }
  expect_identical(length(SeuratObject::Reductions(srt)), 0L)
  expect_true(
    "Uncorrectedpca" %in% SeuratObject::Reductions(bench_int_iso$object)
  )
})

test_that("isolated execution enforces timeouts and spatial_domain accepts in_process mode", {
  skip_if_not_installed("callr")
  skip_if_not_installed("ps")

  to_res <- benchmark_execute_method_call(
    fun_name = "Sys.sleep",
    args = list(time = 5),
    execution = "isolated",
    timeout = 0.25,
    poll_interval = 0.05
  )
  expect_identical(to_res$status, "timeout")
  expect_match(to_res$error, "Timed out|timeout", ignore.case = TRUE)
  expect_true(is.na(to_res$fit_time_s))
  expect_true(is.finite(to_res$wall_time_s))

  set.seed(19)
  counts <- matrix(
    stats::rpois(30 * 16, lambda = 6),
    nrow = 30,
    ncol = 16,
    dimnames = list(paste0("G", seq_len(30)), paste0("S", seq_len(16)))
  )
  sp <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts))
  sp$x <- rep(1:4, each = 4)
  sp$y <- rep(1:4, times = 4)
  sp$domain <- rep(c("D1", "D2"), each = 8)

  sp_res <- suppressWarnings(RunBenchmark(
    object = sp,
    task = "spatial_domain",
    gold_standard = "domain",
    methods = "SmoothClust",
    method_params = list(
      SmoothClust = list(
        layer = "counts",
        min_spots = 1,
        coord.cols = c("x", "y"),
        seed = 99L
      )
    ),
    execution = "in_process",
    seed = 7L,
    install_missing = FALSE,
    verbose = FALSE
  ))
  expect_s3_class(sp_res, "benchmark_result")
  expect_identical(sp_res$provenance$execution, "in_process")
  expect_false(isTRUE(sp_res$provenance$isolated))
  expect_true(sp_res$runs$status[[1L]] %in% c("success", "unavailable"))
  expect_true(all(
    c(
      "seed",
      "requested_seed",
      "effective_seed",
      "seed_source",
      "fit_time_s",
      "extraction_time_s",
      "evaluation_time_s",
      "wall_time_s"
    ) %in%
      colnames(sp_res$runs)
  ))
  expect_identical(sp_res$runs$requested_seed[[1L]], 7L)
  expect_identical(sp_res$runs$effective_seed[[1L]], 99L)
  expect_identical(sp_res$runs$seed_source[[1L]], "method_params")
})

test_that("GRN counterexamples: fixed-candidate EPR stability and order-invariant ties", {
  gold <- data.frame(
    source = c("TF1", "TF2"),
    target = c("G1", "G2"),
    stringsAsFactors = FALSE
  )
  cand <- data.frame(
    source = c("TF1", "TF2", "TF1", "TF2"),
    target = c("G1", "G2", "G3", "G4"),
    stringsAsFactors = FALSE
  )
  edges_a <- data.frame(
    source = c("TF1", "TF1"),
    target = c("G1", "G3"),
    score = c(0.9, 0.5),
    stringsAsFactors = FALSE
  )
  edges_b <- rbind(
    edges_a,
    data.frame(
      source = paste0("TFX", seq_len(97)),
      target = paste0("GX", seq_len(97)),
      score = seq(0.4, 0.01, length.out = 97),
      stringsAsFactors = FALSE
    )
  )
  ev_a <- benchmark_compute_grn_metrics(
    edges_a,
    gold,
    top_k = 2L,
    candidate_edges = cand
  )
  ev_b <- benchmark_compute_grn_metrics(
    edges_b,
    gold,
    top_k = 2L,
    candidate_edges = cand
  )
  expect_equal(ev_a$summary[["EPR"]], ev_b$summary[["EPR"]])
  expect_equal(ev_a$summary[["AUPRC"]], ev_b$summary[["AUPRC"]])
  expect_equal(ev_a$summary[["AUROC"]], ev_b$summary[["AUROC"]])

  gold1 <- data.frame(source = "TF1", target = "G1", stringsAsFactors = FALSE)
  tied_pos_first <- data.frame(
    source = c("TF1", "TF1"),
    target = c("G1", "G2"),
    score = c(0.5, 0.5),
    stringsAsFactors = FALSE
  )
  tied_neg_first <- tied_pos_first[c(2, 1), , drop = FALSE]
  ev_t1 <- benchmark_compute_grn_metrics(tied_pos_first, gold1, top_k = 1L)
  ev_t2 <- benchmark_compute_grn_metrics(tied_neg_first, gold1, top_k = 1L)
  expect_equal(ev_t1$summary[["AUROC"]], 0.5)
  expect_equal(ev_t2$summary[["AUROC"]], 0.5)
  expect_equal(ev_t1$summary[["precision_topK"]], 0.5)
  expect_equal(ev_t2$summary[["precision_topK"]], 0.5)
  expect_equal(ev_t1$summary[["AUPRC"]], ev_t2$summary[["AUPRC"]])
  expect_identical(length(ev_t1$top_edges), 1L)

  gold_100 <- data.frame(
    source = rep(paste0("TF", 1:10), each = 10),
    target = paste0("G", seq_len(100)),
    stringsAsFactors = FALSE
  )
  cand_101 <- rbind(
    gold_100,
    data.frame(source = "TF1", target = "FALSE_1", stringsAsFactors = FALSE)
  )
  pred_1pos <- data.frame(
    source = "TF1",
    target = "G1",
    score = 0.99,
    stringsAsFactors = FALSE
  )
  pred_1pos_1neg <- rbind(
    pred_1pos,
    data.frame(
      source = "TF1",
      target = "FALSE_1",
      score = 0.01,
      stringsAsFactors = FALSE
    )
  )
  ev_101a <- benchmark_compute_grn_metrics(
    pred_1pos,
    gold_100,
    candidate_edges = cand_101
  )
  ev_101b <- benchmark_compute_grn_metrics(
    pred_1pos_1neg,
    gold_100,
    candidate_edges = cand_101
  )
  expect_equal(ev_101a$summary[["AUPRC"]], 0.01)
  expect_equal(ev_101b$summary[["AUPRC"]], 0.01)
})

test_that("Annotation and deconvolution counterexamples: zero-recall Macro-F1, NA spots, and bulk extraction", {
  ev_collapse <- benchmark_compute_annotation_metrics(
    prediction = c("A", "A", "A", "A"),
    truth = c("A", "A", "B", "B")
  )
  expect_equal(ev_collapse$summary[["accuracy"]], 0.5)
  expect_equal(ev_collapse$summary[["macro_f1"]], 1 / 3, tolerance = 1e-12)

  ev_singleton_na <- benchmark_compute_annotation_metrics(
    prediction = c("A", "A", "B", "B", NA_character_),
    truth = c("A", "A", "B", "B", "C")
  )
  expect_equal(ev_singleton_na$summary[["accuracy"]], 0.8)
  expect_equal(ev_singleton_na$summary[["macro_f1"]], 2 / 3, tolerance = 1e-12)
  expect_equal(ev_singleton_na$summary[["ARI"]], 0.8)
  expect_equal(ev_singleton_na$summary[["NMI"]], 0.8)

  ev_neg_ari <- benchmark_compute_annotation_metrics(
    prediction = c("A", "B", "A", "B", NA_character_),
    truth = c("A", "A", "B", "B", "C")
  )
  expect_equal(ev_neg_ari$summary[["ARI"]], -0.5, tolerance = 1e-12)

  ev_partial <- benchmark_compute_annotation_metrics(
    prediction = c("A", "A", "B", "B", NA_character_, NA_character_),
    truth = c("A", "A", "B", "B", "C", "C")
  )
  expect_equal(ev_partial$summary[["macro_f1"]], 2 / 3, tolerance = 1e-12)
  expect_lt(ev_partial$summary[["ARI"]], 1)
  expect_lt(ev_partial$summary[["NMI"]], 1)

  srt_ann_miss <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))
  srt_ann_miss$.scop_bench_label <- c("A", "B")
  expect_error(
    benchmark_extract_task_output(
      srt_ann_miss,
      extract_mode = "annotation",
      extract_opts = list(cells = c("C1", "C2", "C3"))
    ),
    "missing"
  )

  truth_mat <- matrix(
    c(0.6, 0.4, 0.3, 0.7),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(c("S1", "S2"), c("T1", "T2"))
  )
  pred_na_spot <- matrix(
    c(0.6, 0.4, NA_real_, NA_real_),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(c("S1", "S2"), c("T1", "T2"))
  )
  ev_na <- benchmark_compute_deconvolution_metrics(pred_na_spot, truth_mat)
  expect_equal(ev_na$summary[["spot_coverage"]], 0.5)
  expect_identical(ev_na$n_evaluated, 1L)

  se_mock <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      counts = matrix(
        1:12,
        nrow = 4L,
        ncol = 3L,
        dimnames = list(paste0("G", 1:4), c("Sample1", "Sample2", "Sample3"))
      )
    )
  )
  prop_mat <- matrix(
    c(0.7, 0.3, 0.2, 0.8, 0.5, 0.5),
    nrow = 3L,
    ncol = 2L,
    byrow = TRUE,
    dimnames = list(c("Sample1", "Sample2", "Sample3"), c("CT_A", "CT_B"))
  )
  S4Vectors::metadata(se_mock)[["Deconvolution"]] <- list(
    status = list(status = "ok", reason = ""),
    active_method = "deconv_CIBERSORT",
    methods = list(
      deconv_CIBERSORT = list(
        status = "ok",
        details = list(proportion_matrix = prop_mat)
      )
    )
  )
  extracted <- benchmark_extract_task_output(
    se_mock,
    extract_mode = "deconvolution_bulk",
    extract_opts = list(method = "CIBERSORT")
  )
  expect_identical(dim(extracted), c(3L, 2L))
  expect_equal(extracted, prop_mat)

  S4Vectors::metadata(se_mock)[["Deconvolution"]]$status$status <- "failed"
  expect_error(
    benchmark_extract_task_output(
      se_mock,
      extract_mode = "deconvolution_bulk",
      extract_opts = list(method = "CIBERSORT")
    ),
    "Bulk deconvolution"
  )
})

test_that("CCC positive filtering, lr_only granularity, incompatible gold, and SpatialDM guard", {
  raw_ccc <- data.frame(
    sender = c("A", "A", "B"),
    receiver = c("B", "B", "A"),
    ligand = c("L1", "L2", "L3"),
    receptor = c("R1", "R2", "R3"),
    native_retained = c(TRUE, FALSE, TRUE),
    pvalue = c(0.01, 0.99, 0.02),
    stringsAsFactors = FALSE
  )
  filt <- benchmark_ccc_filter_positives(raw_ccc, thresh = 0.05)
  expect_identical(nrow(filt), 2L)
  expect_false("L2" %in% filt$ligand)

  liana_cons <- data.frame(
    sender = c("A", "A", "B"),
    receiver = c("B", "B", "A"),
    ligand = c("L1", "L2", "L3"),
    receptor = c("R1", "R2", "R3"),
    interaction_name = c(NA_character_, NA_character_, NA_character_),
    pvalue = c(0.01, 0.04, 0.50),
    pvalue_type = "specificity_rank_not_pvalue",
    significance_basis = "not_tested",
    significant = NA,
    stringsAsFactors = FALSE
  )
  filt_liana <- benchmark_ccc_filter_positives(liana_cons, thresh = 0.05)
  expect_identical(nrow(filt_liana), 2L)
  keys_inter <- benchmark_ccc_interaction_keys(
    filt_liana,
    granularity = "interaction"
  )
  expect_setequal(keys_inter, c("A|B|L1_R1", "A|B|L2_R2"))

  gold_lr <- data.frame(
    ligand = c("L1", "L3"),
    receptor = c("R1", "R3"),
    stringsAsFactors = FALSE
  )
  gran <- benchmark_ccc_resolve_granularity(
    tables = list(M1 = filt),
    gold_standard = gold_lr,
    granularity = "auto"
  )
  expect_identical(gran, "lr_only")

  gold_bad <- data.frame(foo = "X", bar = "Y", stringsAsFactors = FALSE)
  expect_error(
    benchmark_ccc_resolve_granularity(
      tables = list(M1 = filt),
      gold_standard = gold_bad,
      granularity = "auto"
    ),
    "granularity"
  )

  srt_ccc <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:12,
    nrow = 3L,
    dimnames = list(c("G1", "G2", "G3"), c("C1", "C2", "C3", "C4"))
  )))
  srt_ccc$grp <- c("A", "A", "B", "B")
  res_sdm <- RunBenchmark(
    srt_ccc,
    task = "ccc",
    group.by = "grp",
    methods = c("SpatialDM", "spatialdm"),
    skip_failed = TRUE,
    verbose = FALSE
  )
  expect_true(all(res_sdm$runs$status == "unavailable"))
})

test_that("Integration counterexamples: BBKNN graph guard, 0-based factor preservation, and cLISI direction", {
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    stats::rpois(40, lambda = 10),
    nrow = 4L,
    ncol = 10L,
    dimnames = list(paste0("G", 1:4), paste0("C", 1:10))
  )))
  emb <- matrix(
    rnorm(20),
    nrow = 10L,
    ncol = 2L,
    dimnames = list(colnames(srt), c("PC_1", "PC_2"))
  )
  srt[["BBKNNpca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    key = "BBKNNpca_",
    assay = "RNA"
  )
  expect_true(is.na(resolve_integration_latent_reduction(
    srt,
    method = "BBKNN",
    linear_reduction = "pca"
  )))

  perm_cells <- rev(colnames(srt))
  fac_col <- factor(
    rep(c("0", "2"), length.out = 10L),
    levels = c("0", "2")
  )
  extracted <- list(
    reductions = list(),
    graphs = list(),
    neighbors = list(),
    meta = data.frame(
      BBKNNclusters = fac_col,
      row.names = perm_cells,
      stringsAsFactors = FALSE
    ),
    tools = list()
  )
  merged <- benchmark_merge_integration_outputs(srt, extracted)
  expect_true(is.factor(merged@meta.data$BBKNNclusters))
  expect_identical(levels(merged@meta.data$BBKNNclusters), c("0", "2"))
  expect_identical(
    as.character(merged@meta.data[perm_cells, "BBKNNclusters"]),
    as.character(fac_col)
  )

  srt$batch <- rep(c("b1", "b2"), length.out = 10L)
  srt$celltype <- rep(c("T1", "T2"), each = 5L)
  raw_int_df <- data.frame(
    metric = c("batch_LISI_mean", "celltype_LISI_mean"),
    value = c(1.8, 1.1),
    stringsAsFactors = FALSE
  )
  fmt <- format_integration_metrics(
    raw_df = raw_int_df,
    srt = srt,
    batch_col = "batch",
    celltype_col = "celltype",
    method = "Harmony"
  )
  clisi_dir <- fmt$direction[fmt$metric == "cLISI"]
  expect_identical(clisi_dir, "lower")

  srt_one_ct <- srt
  srt_one_ct$celltype <- rep("OnlyType", 10L)
  fmt_one <- format_integration_metrics(
    raw_df = raw_int_df,
    srt = srt_one_ct,
    batch_col = "batch",
    celltype_col = "celltype",
    method = "Harmony"
  )
  expect_true(is.na(fmt_one$scaled[fmt_one$metric == "cLISI"]))

  g_mat <- Matrix::Matrix(0, nrow = 10L, ncol = 10L, sparse = TRUE)
  rownames(g_mat) <- colnames(srt)
  colnames(g_mat) <- colnames(srt)
  g_mat[1:5, 1:5] <- 1
  g_mat[6:10, 6:10] <- 1
  Matrix::diag(g_mat) <- 0
  srt@graphs$BBKNN_snn <- SeuratObject::as.Graph(g_mat)
  g_eval <- collect_integration_graph_metrics(
    srt = srt,
    graph_name = "BBKNN_snn",
    batch_col = "batch",
    celltype_col = "celltype"
  )
  expect_true("iLISI" %in% g_eval$metrics$metric)
  expect_true("cLISI" %in% g_eval$metrics$metric)
  expect_equal(
    g_eval$metrics$value[
      g_eval$metrics$metric == "celltype_graph_connectivity"
    ],
    1.0
  )

  expect_identical(
    names(formals(RunBenchmark))[1:4],
    c("object", "task", "methods", "...")
  )
  expect_true(all(
    c(
      "batch",
      "celltype",
      "linear_reduction",
      "nHVF",
      "linear_reduction_dims",
      "linear_reduction_dims_use",
      "nonlinear_reduction",
      "perplexity",
      "k_graph",
      "bio_weight",
      "batch_weight",
      "skip_failed",
      "tool_name",
      "verbose"
    ) %in%
      names(formals(benchmark_run_integration_core))
  ))
})

test_that("benchmark_combine counterexamples: failed runs, exact sign-flip test, target metric, duplicate keys, and plots", {
  make_target_res <- function(
    vals,
    rt = c(1, 2, 3, 4),
    st = rep("success", 4),
    seed = 1L
  ) {
    meths <- c("A", "B", "C", "D")
    sm <- data.frame(
      method = meths,
      k_ratio = ifelse(st == "success", vals, NA_real_),
      runtime_s = rt,
      status = st,
      stringsAsFactors = FALSE
    )
    mt <- rbind(
      data.frame(
        method = meths,
        metric = "k_ratio",
        value = sm$k_ratio,
        direction = "target",
        target = 1.0,
        category = "accuracy",
        status = st,
        stringsAsFactors = FALSE
      ),
      data.frame(
        method = meths,
        metric = "runtime_s",
        value = rt,
        direction = "lower",
        target = NA_real_,
        category = "efficiency",
        status = st,
        stringsAsFactors = FALSE
      )
    )
    new_benchmark_result(
      task = "spatial_domain",
      summary = sm,
      metrics = mt,
      parameters = list(seed = seed)
    )
  }

  r1 <- make_target_res(
    c(1.0, 0.5, 1.5, 2.0),
    rt = c(0.1, 6, 3, 4),
    st = c("failed", "success", "success", "success"),
    seed = 1L
  )
  r2 <- make_target_res(
    c(1.0, 0.5, 1.5, 2.0),
    rt = c(10.0, 6, 3, 4),
    st = rep("success", 4),
    seed = 2L
  )
  comb_fail <- benchmark_combine(
    list(r1, r2),
    dataset = c("D1", "D1"),
    seed = c(1, 2)
  )
  ds_rt <- summary(comb_fail, by = "dataset", metrics = "runtime_s")
  expect_equal(ds_rt$value_median[ds_rt$method == "A"], 10.0)
  expect_gt(ds_rt$rank[ds_rt$method == "A"], ds_rt$rank[ds_rt$method == "B"])

  expect_error(
    benchmark_combine(list(r1, r2), dataset = c("D1", "D1"), seed = c(1, 1)),
    "Duplicate"
  )
  expect_error(
    benchmark_combine(list(r1, r2), dataset = c("D1", "D2"), conf_level = 1.2),
    "conf_level"
  )
  expect_error(
    benchmark_combine(list(r1, r2), dataset = c("D1", "D2"), n_bootstrap = -5),
    "n_bootstrap"
  )
  expect_error(
    benchmark_combine(
      list(r1, r2),
      dataset = c("D1", "D2"),
      n_bootstrap = 2^31
    ),
    "n_bootstrap"
  )
  expect_error(
    benchmark_combine(
      list(r1, r2),
      dataset = c("D1", "D2"),
      bootstrap_seed = 2^31
    ),
    "bootstrap_seed"
  )

  r_fp <- make_target_res(c(1.0, 0.9, 1.1, 2.0), seed = 1L)
  r_fp2 <- make_target_res(c(1.0, 7.0, 2.0, 2.0), seed = 1L)
  comb_fp <- benchmark_combine(list(r_fp, r_fp2), dataset = c("D1", "D2"))
  ds_fp <- summary(comb_fp, by = "dataset", metrics = "k_ratio")
  d1_fp <- ds_fp[ds_fp$dataset == "D1", ]
  expect_equal(d1_fp$rank[d1_fp$method == "B"], d1_fp$rank[d1_fp$method == "C"])
  pw_fp <- summary(comb_fp, by = "pairwise", metrics = "k_ratio")
  bc_fp <- pw_fp[pw_fp$method_1 == "B" & pw_fp$method_2 == "C", ]
  expect_equal(bc_fp$tie_rate, 0.5)
  expect_equal(
    benchmark_normalize_metric(c(0.9, 1.1), "target", target = 1.0),
    c(0.5, 0.5)
  )
  p_single_hm <- BenchmarkPlot(r_fp, plot_type = "heatmap", metrics = "k_ratio")
  expect_s3_class(p_single_hm, "ggplot")
  expect_equal(
    p_single_hm$data$score[
      p_single_hm$data$method == "B" & p_single_hm$data$metric == "k_ratio"
    ],
    p_single_hm$data$score[
      p_single_hm$data$method == "C" & p_single_hm$data$metric == "k_ratio"
    ]
  )

  r_t1 <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 1L)
  r_t2 <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 1L)
  r_t3 <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 1L)
  r_t4 <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 1L)
  r_t5 <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 1L)
  comb_t <- benchmark_combine(
    list(r_t1, r_t2, r_t3, r_t4, r_t5),
    dataset = paste0("D", 1:5),
    conf_level = 0.90,
    n_bootstrap = 200L
  )
  ms_t <- summary(comb_t, by = "method", metrics = "k_ratio")
  expect_equal(ms_t$mean_rank[ms_t$method == "A"], 1.0)
  expect_equal(ms_t$mean_rank[ms_t$method == "B"], 2.5)
  expect_equal(ms_t$mean_rank[ms_t$method == "C"], 2.5)
  expect_equal(ms_t$mean_rank[ms_t$method == "D"], 4.0)

  pw_t <- summary(comb_t, by = "pairwise", metrics = "k_ratio")
  ad <- pw_t[pw_t$method_1 == "A" & pw_t$method_2 == "D", ]
  expect_equal(ad$median_diff, 1.0)
  expect_equal(ad$p_value, 2 / 32, tolerance = 1e-12)
  expect_identical(ad$p_method, "exact_signed_rank")
  bc <- pw_t[pw_t$method_1 == "B" & pw_t$method_2 == "C", ]
  expect_equal(bc$median_diff, 0.0)
  expect_equal(bc$tie_rate, 1.0)
  expect_equal(bc$win_rate_1, 0.0)
  expect_equal(bc$win_rate_2, 0.0)
  expect_equal(bc$p_value, 1.0)

  p_forest_90 <- BenchmarkPlot(
    comb_t,
    plot_type = "forest",
    metrics = "k_ratio"
  )
  expect_match(p_forest_90$labels$title, "90% CI")
  p_rank_sub <- BenchmarkPlot(
    comb_t,
    plot_type = "rank",
    metrics = "k_ratio",
    methods = c("B", "D")
  )
  expect_true(all(p_rank_sub$data$rank >= 1 & p_rank_sub$data$rank <= 2))
  p_hm_t <- BenchmarkPlot(comb_t, plot_type = "heatmap", metrics = "k_ratio")
  expect_equal(p_hm_t$data$scaled[p_hm_t$data$method == "A"], 1)
  expect_equal(p_hm_t$data$scaled[p_hm_t$data$method == "D"], 0)

  runs_tbl <- as.data.frame(comb_t, what = "runs")
  metrics_tbl <- as.data.frame(comb_t, what = "metrics")
  expect_false("metric" %in% colnames(runs_tbl))
  expect_true("metric" %in% colnames(metrics_tbl))

  r_seed_exp <- make_target_res(c(1.0, 0.5, 1.5, 2.0), seed = 42L)
  r_seed_na <- make_target_res(c(1.0, 0.6, 1.4, 2.0), seed = NULL)
  comb_seed <- benchmark_combine(
    list(r_seed_exp, r_seed_na),
    dataset = c("D1", "D1")
  )
  expect_true("42" %in% comb_seed$seeds)
  expect_identical(length(unique(comb_seed$seeds)), 2L)

  r_d1_all <- make_target_res(
    c(1.1, 1.0, 1.5, 2.0),
    st = rep("success", 4),
    seed = 1L
  )
  r_d2_miss <- make_target_res(
    c(1.0, NA_real_, 1.5, 2.0),
    st = c("success", "failed", "success", "success"),
    seed = 1L
  )
  r_d3_miss <- make_target_res(
    c(1.0, NA_real_, 1.5, 2.0),
    st = c("success", "failed", "success", "success"),
    seed = 1L
  )
  comb_miss <- benchmark_combine(
    list(r_d1_all, r_d2_miss, r_d3_miss),
    dataset = c("D1", "D2", "D3")
  )
  ms_miss <- summary(comb_miss, by = "method", metrics = "k_ratio")
  expect_lt(
    ms_miss$penalized_mean_rank[ms_miss$method == "A"],
    ms_miss$penalized_mean_rank[ms_miss$method == "B"]
  )
  expect_identical(ms_miss$n_datasets_evaluable[ms_miss$method == "B"], 1L)
  expect_identical(ms_miss$n_datasets_attempted[ms_miss$method == "B"], 3L)
})

test_that("DiscoveryHub dynamically aligns with actual hubs and completes ListResults -> GetResult round-trips", {
  int_formals <- as.character(eval(formals(RunIntegration)$integration_methods))
  int_reg <- ListMethods("integration")
  expect_true(all(int_formals %in% int_reg$method))

  grn_reg <- ListMethods("grn")
  expect_true(all(
    c("RegDiffusion", "scSGL", "PPCOR", "GENIE3") %in% grn_reg$method
  ))

  ccc_reg <- ListMethods("ccc")
  expect_identical(ccc_reg$analysis_hub[ccc_reg$method == "SpaTalk"], "RunCCC")
  expect_identical(ccc_reg$analysis_hub[ccc_reg$method == "COMMOT"], "RunCCC")
  expect_false(ccc_reg$benchmark[ccc_reg$method == "SpatialDM"])

  dec_reg <- ListMethods("deconvolution")
  expect_true(all(
    c("MuSiC", "BisqueRNA", "BayesPrism", "CIBERSORT") %in% dec_reg$method
  ))
  expect_false(dec_reg$benchmark[dec_reg$method == "STdeconvolve"])

  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:12,
    nrow = 3L,
    dimnames = list(c("G1", "G2", "G3"), c("C1", "C2", "C3", "C4"))
  )))
  grn_a <- structure(
    list(schema_version = "1.0", method = "ppcor", groups = list()),
    class = "GRNResult"
  )
  grn_b <- structure(
    list(schema_version = "1.0", method = "genie3", groups = list()),
    class = "GRNResult"
  )
  srt@tools$GRN_ppcor <- grn_a
  srt@tools$GRN_genie3 <- grn_b
  srt@tools$Nichenetr <- list(
    long_table = data.frame(sender = "A", receiver = "B")
  )
  srt[["scFEAflux"]] <- SeuratObject::CreateAssayObject(
    counts = matrix(
      1:8,
      nrow = 2L,
      dimnames = list(c("M1", "M2"), colnames(srt))
    )
  )
  srt$scPagwas.TRS <- c(0.1, 0.2, 0.3, 0.4)

  expect_identical(
    int_reg$runner[int_reg$method == "PeakVI"],
    "scVI_integrate"
  )
  expect_identical(
    int_reg$runner[int_reg$method == "PoissonVI"],
    "scVI_integrate"
  )

  srt_imp <- srt
  srt_imp@tools <- list()
  srt_imp@tools$GENIE3 <- structure(
    list(schema_version = "1.0", method = "ppcor", groups = list()),
    class = "GRNResult"
  )
  expect_error(
    GetResult(srt_imp, task = "grn", method = "GENIE3"),
    "No stored GRN"
  )

  got_ppcor <- GetResult(srt, task = "grn", method = "PPCOR")
  expect_s3_class(got_ppcor, "GRNResult")
  expect_identical(got_ppcor$method, "ppcor")
  expect_error(
    GetResult(srt, task = "grn", method = "GRNBoost2"),
    "No stored GRN"
  )
  expect_error(
    GetResult(srt, task = "grn", method = "PPCOR", tool_name = "GRN_genie3"),
    "conflicts"
  )

  got_niche <- GetResult(srt, task = "ccc", method = "NicheNet")
  expect_true(is.list(got_niche))
  got_scfea <- GetResult(srt, task = "metabolism", method = "scFEA")
  expect_true(inherits(got_scfea, "Assay") || inherits(got_scfea, "Assay5"))
  got_gwas <- GetResult(srt, task = "gwas", method = "scPagwas")
  expect_s3_class(got_gwas, "data.frame")
  expect_true("scPagwas.TRS" %in% colnames(got_gwas))
})

test_that("prediction fields do not hide other methods and changed labels fail all readers", {
  truth <- c(a = "N", b = "N", c = "T", d = "T")
  for (key in c("prediction", "graph", "task", "cell_info", "embedding")) {
    values <- setNames(list(truth, truth), c(key, "other"))
    result <- EvaluateBenchmark(values, "cnv", truth, positive = "T")
    expect_identical(result$runs$method, names(values))
  }
  x <- EvaluateBenchmark(list(M = truth), "annotation", truth)
  x$artifacts$evaluation_labels[1] <- "different"
  expect_false(ListResults(x)$valid)
  expect_error(summary(x), "labels have changed")
  expect_error(c(x), "labels have changed")
  expect_error(
    BenchmarkReport(x, tempfile(fileext = ".html")),
    "labels have changed"
  )
  expect_error(EvaluateBenchmark(x), "labels have changed")
  expect_s3_class(
    EvaluateBenchmark(x, gold_standard = truth),
    "benchmark_result"
  )
})
