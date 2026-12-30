test_that("target utilities precede aggregation in tables, paired tests and plot layers", {
  make <- function(values, seed) {
    methods <- c("A", "B")
    runs <- data.frame(
      method = methods,
      status = "success",
      error = "",
      requested_seed = seed,
      effective_seed = 42L,
      backend_seed = 42L,
      seed_source = "method_params",
      runtime_s = c(1, 2),
      peak_memory_mb = c(15, 25)
    )
    mt <- data.frame(
      method = methods,
      metric = "ratio",
      value = values,
      direction = "target",
      target = 1,
      category = "quality"
    )
    new_benchmark_result(
      "spatial_domain",
      runs[c("method", "status", "error", "runtime_s", "peak_memory_mb")],
      mt,
      runs = runs,
      parameters = list(seed = seed)
    )
  }
  a <- make(c(0, 1.1), 11L)
  b <- make(c(2, 1.1), 12L)
  r <- benchmark_combine(
    list(a, b),
    dataset = c("trial", "trial"),
    seed = c("r1", "r2")
  )
  m <- summary(r, metrics = "ratio")
  expect_equal(m$median, c(1, 1.1))
  expect_equal(m$utility_median, c(-1, -.1), tolerance = 1e-12)
  expect_equal(m$mean_rank, c(2, 1))
  d <- summary(r, by = "dataset", metrics = "ratio")
  expect_equal(d$n_seed_labels, c(2L, 2L))
  expect_equal(d$n_effective_seeds, c(1L, 1L))
  expect_equal(d$n_seeds, c(1L, 1L))
  expect_equal(d$rank, c(2, 1))
  expect_equal(unique(r$metrics_long$effective_seed), 42L)
  expect_equal(unique(r$metrics_long$requested_seed), c(11L, 12L))
  expect_equal(unique(r$metrics_long$seed), c("r1", "r2"))
  expect_equal(unique(r$metrics_long$seed_source), "method_params")
  expect_equal(unique(r$runs$backend_seed), 42L)
  pairs <- summary(r, by = "pairwise", metrics = "ratio")
  expect_equal(pairs$median_diff, -.9)
  expect_equal(pairs$n_paired, 1)
  expect_equal(pairs$losses, 1)
  expect_equal(pairs$win_rate, 0)
  expect_equal(summary(r, by = "quality")$rank, c(2, 1))
  expect_equal(summary(r, by = "availability")$completion_rate, c(1, 1))
  expect_setequal(
    summary(r, by = "efficiency")$metric,
    c("runtime_s", "peak_memory_mb")
  )
  heat <- BenchmarkPlot(r, plot_type = "heatmap", metrics = "ratio")
  expect_equal(heat$data$scaled[heat$data$method == "B"], 1)
  bar <- BenchmarkPlot(r, plot_type = "bar", metrics = "ratio")
  expect_equal(bar$data$median[bar$data$method == "A"], 1)
  expect_equal(bar$data$median[bar$data$method == "B"], .1)
  trade <- BenchmarkPlot(
    r,
    plot_type = "tradeoff",
    metrics = c("ratio", "runtime_s")
  )
  expect_equal(trade$data$utility_acc[trade$data$method == "A"], -1)
  expect_equal(trade$data$utility_acc[trade$data$method == "B"], -.1)
  expect_equal(trade$data$median_acc[trade$data$method == "B"], .1)
  paired <- BenchmarkPlot(r, plot_type = "paired", metrics = "ratio")
  expect_equal(paired$data$value_median[paired$data$method == "B"], .1)
  withr::local_seed(109)
  before <- .Random.seed
  large <- benchmark_combine(
    rep(list(a, b), 5),
    dataset = rep(letters[1:5], each = 2),
    n_bootstrap = 100L
  )
  expect_identical(.Random.seed, before)
  cmp <- summary(large, "pairwise", "ratio")
  expect_equal(cmp$n_paired, 5L)
  expect_equal(cmp$p_value, 2 / 32)
  expect_equal(cmp$ci_low, -.9)
  expect_equal(cmp$ci_high, -.9)
  expect_equal(summary(large, metrics = "ratio")$rank_ci_low, c(2, 1))
  expect_equal(summary(large, metrics = "ratio")$rank_ci_high, c(2, 1))
  expect_equal(
    abs(
      BenchmarkPlot(
        large,
        plot_type = "forest",
        metrics = "ratio"
      )$data$median_diff
    ),
    .9
  )
})

test_that("evaluation policies split incompatible conditions and keep measured evidence separate", {
  links <- data.frame(source = "g1", target = paste0("g", 2:11), weight = 10:1)
  gold <- links[c(4, 8), 1:2]
  fit <- function(k, ref = gold, candidates = links[1:2]) {
    EvaluateBenchmark(
      links,
      "grn",
      ref,
      methods = "X",
      directed = TRUE,
      candidate_edges = candidates,
      top_k = k
    )
  }
  a <- fit(1)
  b <- fit(10)
  expect_equal(a$summary$precision_topK, 0)
  expect_equal(b$summary$precision_topK, .2)
  expect_error(
    benchmark_combine(list(a, b), dataset = c("D", "D"), seed = c(1, 2)),
    "k_requested"
  )
  out <- benchmark_combine(
    list(a, b),
    dataset = c("D", "D"),
    conflicts = "split"
  )
  expect_length(out, 2L)
  expect_true("k_requested" %in% attr(out, "conflicts"))
  expect_equal(
    vapply(
      unname(out),
      function(r) summary(r, metrics = "precision_topK")$median,
      numeric(1)
    ),
    c(0, .2)
  )
  larger <- rbind(links[1:2], data.frame(source = "g1", target = "g12"))
  c <- fit(1, candidates = larger)
  expect_error(
    benchmark_combine(list(a, c), dataset = c("D", "D"), seed = c(1, 2)),
    "candidate_hash"
  )
  expect_s3_class(
    benchmark_combine(list(a, c), dataset = c("D1", "D2")),
    "benchmark_collection"
  )
  expect_error(
    benchmark_combine(
      list(a, fit(1, ref = links[c(1, 7), 1:2])),
      dataset = c("D", "D"),
      seed = 1:2
    ),
    "solution"
  )
  y <- stats::setNames(c("A", "B", "C", "A"), letters[1:4])
  r <- EvaluateBenchmark(y, "annotation", y, rare_threshold = .1)
  other <- EvaluateBenchmark(y, "annotation", y, rare_threshold = .3)
  expect_error(benchmark_combine(list(r, other)), "rare_threshold")
  altered <- r
  altered$provenance$evaluation_policy$metric_version <- "2.0"
  expect_error(benchmark_combine(list(r, altered)), "metric_version")
  altered <- r
  altered$provenance$parameter_set <- "tuned"
  expect_error(benchmark_combine(list(r, altered)), "parameter_set")
  altered <- r
  altered$metrics$direction[altered$metrics$metric == "accuracy"] <- "lower"
  expect_error(
    benchmark_combine(list(r, altered)),
    "accuracy.direction|metric values, direction"
  )
})

test_that("biological units have equal weight and missing methods cannot hide hard cases", {
  make <- function(values) {
    methods <- names(values)
    sm <- data.frame(
      method = methods,
      score = as.numeric(values),
      status = "success",
      runtime_s = 1
    )
    mt <- data.frame(
      method = methods,
      metric = "score",
      value = as.numeric(values),
      direction = "higher",
      category = "quality"
    )
    new_benchmark_result("annotation", sm, mt)
  }
  x <- make(c(A = 0, B = 1))
  y <- make(c(A = 1, B = 0))
  panel <- list(x, x, x, y)
  samples <- c("donor-1", "donor-1", "donor-1", "donor-2")
  run <- function(...) {
    benchmark_combine(
      panel,
      dataset = rep("D", 4),
      sample_id = samples,
      seed = 1:4,
      ...
    )
  }
  grouped <- run()
  expect_equal(summary(grouped, metrics = "score")$median, c(.5, .5))
  expect_equal(
    summary(grouped, by = "dataset", metrics = "score")$n_samples,
    c(2L, 2L)
  )
  expect_equal(
    summary(grouped, by = "pairwise", metrics = "score")$n_paired,
    1L
  )
  expect_equal(
    summary(
      run(inference_unit = "sample"),
      by = "pairwise",
      metrics = "score"
    )$n_paired,
    2L
  )
  expect_equal(nrow(summary(grouped, by = "sample", metrics = "score")), 4)
  expect_error(
    benchmark_combine(panel, inference_unit = "sample"),
    "biological sample"
  )
  cases <- list(
    make(c(A = .2, B = .5, C = NA)),
    make(c(A = .9, B = .2, C = .4)),
    make(c(A = .5, B = NA, C = .3))
  )
  z <- benchmark_combine(cases, dataset = letters[1:3])
  available <- summary(z, metrics = "score")
  common <- summary(z, metrics = "score", scope = "common")
  expect_equal(available$n_datasets_evaluable, c(3L, 2L, 2L))
  expect_equal(available$n_datasets_common, rep(1L, 3))
  expect_equal(common$median, c(.9, .2, .4))
  expect_equal(available$common_mean_rank, c(1, 3, 2))
  expect_equal(summary(z, "pairwise", "score")$n_paired, c(2, 2, 1))
  expect_equal(
    summary(z, "pairwise", "score", scope = "common")$n_paired,
    c(1, 1, 1)
  )
  expect_equal(available$metric_success_rate, c(1, 2 / 3, 2 / 3))
  shared <- benchmark_combine(cases, dataset = rep("D", 3), seed = 1:3)
  expect_equal(
    summary(shared, metrics = "score", scope = "common")$median,
    c(.9, .2, .4)
  )
  expect_equal(
    summary(shared, "pairwise", "score")$median_diff,
    c(.2, .35, -.2),
    tolerance = 1e-12
  )
})

test_that("a composite score needs fixed anchors and remains stable as methods are added", {
  y <- stats::setNames(c("A", "A", "B", "B"), letters[1:4])
  pred <- list(
    A = y,
    B = stats::setNames(c("A", "B", "A", "B"), names(y)),
    C = rev(y)[names(y)]
  )
  r <- function(p) EvaluateBenchmark(p, "annotation", y)
  weights <- c(accuracy = .7, macro_f1 = .3)
  bounds <- list(
    accuracy = c(worst = 0, best = 1),
    macro_f1 = c(worst = 0, best = 1)
  )
  fit <- function(p) {
    benchmark_combine(list(r(p)), weights = weights, bounds = bounds)
  }
  expect_error(
    benchmark_combine(list(r(pred)), weights = weights),
    "fixed bounds"
  )
  expect_error(
    benchmark_combine(
      list(r(pred)),
      weights = weights,
      bounds = lapply(bounds, function(v) -v)
    ),
    "Inverted"
  )
  expect_false(
    "weighted_score" %in% benchmark_combine(list(r(pred)))$metrics_long$metric
  )
  a <- summary(fit(pred[1:2]), metrics = "weighted_score")
  b <- summary(fit(pred), metrics = "weighted_score")
  expect_equal(a$median, c(1, .5))
  expect_equal(b$median[1:2], a$median)
})

test_that("recorded identities, grouping and independent CV repetitions survive combination", {
  withr::local_seed(34)
  m <- matrix(
    stats::rpois(24 * 40, 3),
    24,
    dimnames = list(paste0("g", 1:24), paste0("c", 1:40))
  )
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  x$sample <- rep(letters[1:4], each = 10)
  x$truth <- rep(c("A", "B"), 20)
  fit <- function(k, seed, field = NULL) {
    RunBenchmark(
      x,
      "annotation",
      "Majority",
      gold_standard = "truth",
      split = list(strategy = "kfold", k = k, group.by = field),
      seed = seed,
      verbose = FALSE,
      skip_failed = FALSE
    )
  }
  a <- fit(2, 12)
  b <- fit(3, 23)
  c <- fit(2, 34, "sample")
  expect_error(benchmark_combine(list(a, b)), "protocol")
  expect_error(benchmark_combine(list(a, c)), "protocol")
  expect_length(benchmark_combine(list(a, b, c), conflicts = "split"), 3L)
  expect_error(benchmark_combine(a, fold = "1", replicate_id = "q"), "recorded")
  invalid <- a
  invalid$results <- rev(invalid$results)
  expect_error(benchmark_combine(invalid), "does not match")
  z <- benchmark_combine(list(One = a, Two = fit(2, 25)))
  expect_length(z$datasets, 1)
  expect_equal(summary(z, "dataset", "accuracy")$n_folds, 4L)
  expect_equal(summary(z, "dataset", "accuracy")$n_replicates, 2L)
  expect_true(is.na(summary(z, metrics = "accuracy")$seed_sd_median))
  expect_equal(nrow(summary(z, "stability")), 0L)
  aliases <- benchmark_combine(stats::setNames(a$results, c("X", "Y")))
  expect_length(aliases$datasets, 1L)
  expect_equal(aliases$design$dataset_label, c("X", "Y"))
  same <- a$split
  same$fold_seed <- 12L
  tied <- RunBenchmark(
    x,
    "annotation",
    "Majority",
    gold_standard = "truth",
    split = same,
    verbose = FALSE
  )
  expect_equal(length(unique(tied$runs$fold)), 2L)
  expect_equal(summary(tied, "dataset", "accuracy")$n_folds, 2L)
  expect_equal(nrow(summary(tied, "stability")), 0L)
  expect_error(
    benchmark_combine(
      rep(list(a$results[[1L]]), 6L),
      sample_id = letters[1:6],
      seed = 1:6,
      inference_unit = "sample"
    ),
    "recorded"
  )
})

test_that("technical repetition, seed variation and biological variation are distinct", {
  make <- function(x, seed = 1L) {
    sm <- data.frame(
      method = "A",
      status = "success",
      ratio = x,
      runtime_s = .05
    )
    mt <- data.frame(
      method = "A",
      metric = "ratio",
      value = x,
      direction = "target",
      target = 1,
      category = "quality"
    )
    runs <- sm
    runs$effective_seed <- seed
    new_benchmark_result(
      "spatial_domain",
      sm,
      mt,
      runs = runs,
      parameters = list(seed = seed)
    )
  }
  values <- list(make(1, 1L), make(1, 2L), make(2, 3L))
  r <- benchmark_combine(values, dataset = rep("D", 3), fold = c(1, 1, 2))
  d <- summary(r, "dataset", "ratio")
  expect_equal(d$n_folds, 2L)
  expect_equal(d$n_replicates, 1L)
  expect_equal(d$utility_mean, -.5)
  expect_equal(d$utility_median, -.5)
  expect_equal(d$seed_sd, 0)
  expect_equal(summary(r, "stability", "ratio")$rank, 1)
  z <- benchmark_combine(
    lapply(c(1, .5, 0), make),
    dataset = rep("D", 3),
    sample_id = letters[1:3],
    inference_unit = "sample"
  )
  expect_true(is.na(summary(z, metrics = "ratio")$seed_sd_median))
  expect_true(is.finite(summary(z, metrics = "ratio")$utility_ci_low))
  expect_equal(nrow(summary(z, "stability")), 0)
  expect_equal(summary(z, "dataset", "ratio")$value_sd, .5)
  expect_equal(summary(z, "dataset", "ratio")$n_effective_seeds, 1L)
})

test_that("available timings use execution evidence and corrupt evaluation results fail closed", {
  withr::local_seed(18)
  m <- matrix(
    stats::rpois(12 * 24, 2),
    12,
    dimnames = list(paste0("g", 1:12), paste0("c", 1:24))
  )
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  x$truth <- rep(c("A", "B"), 12)
  result <- RunBenchmark(
    x[, 13:24],
    "annotation",
    "Majority",
    reference = x[, 1:12],
    reference_label = "truth",
    gold_standard = "truth",
    execution = "in_process",
    verbose = FALSE,
    skip_failed = FALSE
  )
  check <- function(x) {
    z <- benchmark_combine(x)
    expect_equal(
      summary(z, "dataset", "runtime_s")$value_median,
      result$runs$runtime_s
    )
    expect_equal(summary(z, "efficiency", "runtime_s")$rank, 1)
    expect_identical(
      benchmark_objective(x, "accuracy", list(runtime_s = 1e6))$violations,
      ""
    )
  }
  check(result)
  check(EvaluateBenchmark(result))
  wrong <- result
  wrong$runs$evaluation_status <- wrong$summary$evaluation_status <- "failed"
  expect_error(benchmark_combine(wrong), "Inconsistent|Failed")
  missing <- result
  missing$provenance$evaluation_policy$rare_threshold <- NULL
  other <- result
  other$provenance$evaluation_policy$rare_threshold <- .37
  for (cases in list(
    list(missing, result, other),
    list(other, missing, result)
  )) {
    expect_error(benchmark_combine(cases, seed = 1:3), "rare_threshold")
    expect_length(benchmark_combine(cases, seed = 1:3, conflicts = "split"), 3L)
  }
})

test_that("sample effects, ranks and intervals estimate the same unit even for unequal cohorts", {
  make <- function(value) {
    sm <- data.frame(
      method = c("A", "B"),
      status = "success",
      score = c(value, .3)
    )
    mt <- data.frame(
      method = sm$method,
      metric = "score",
      value = sm$score,
      direction = "higher",
      category = "quality"
    )
    new_benchmark_result("annotation", sm, mt)
  }
  panel <- lapply(c(1, rep(0, 10)), make)
  fit <- function(unit) {
    benchmark_combine(
      panel,
      dataset = c("first", rep("second", 10)),
      sample_id = letters[seq_along(panel)],
      n_bootstrap = 100L,
      inference_unit = unit
    )
  }
  r <- fit("sample")
  expect_equal(
    summary(fit("dataset"), metrics = "score")$utility_median,
    c(.5, .3)
  )
  for (scope in c("common", "available")) {
    stat <- summary(r, metrics = "score", scope = scope)
    expect_equal(stat$n_units, c(11L, 11L))
    expect_equal(stat$n_datasets, c(2L, 2L))
    expect_equal(stat$utility_median, c(0, .3))
    expect_equal(stat$utility_ci_low, stat$utility_median)
    expect_equal(stat$mean_rank, c(21, 12) / 11)
    expect_equal(summary(r, "pairwise", "score", scope = scope)$n_paired, 11L)
    expect_equal(summary(r, "pairwise", "score", scope = scope)$wins, 1)
    expect_equal(nrow(summary(r, "sample", "score", scope = scope)), 22)
  }
  expect_equal(summary(r, "quality", "score")$rank, c(2, 1))
  expect_identical(benchmark_combine(r, n_bootstrap = 0L)$design, r$design)
  truth <- stats::setNames(rep(c("A", "B"), 2), letters[1:4])
  x <- EvaluateBenchmark(
    list(A = truth, B = stats::setNames(rev(unname(truth)), names(truth))),
    "annotation",
    truth
  )
  expect_error(
    benchmark_combine(
      rep(list(x), 6),
      dataset = rep("D", 6),
      sample_id = letters[1:6],
      inference_unit = "sample"
    ),
    "same saved result"
  )
  expect_error(
    benchmark_combine(stats::setNames(rep(list(x), 6), letters[1:6])),
    "same saved result"
  )
})

test_that("group definitions and user supplied allocations are compared independently of the seed", {
  withr::local_seed(4)
  m <- matrix(
    stats::rpois(12 * 32, 3),
    12,
    dimnames = list(paste0("g", 1:12), paste0("c", 1:32))
  )
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  x$sample <- rep(letters[1:4], each = 8)
  x$donor <- rep(letters[1:4], 8)
  x$truth <- rep(c("A", "B"), 16)
  fit <- function(split, seed) {
    RunBenchmark(
      x,
      "annotation",
      "Majority",
      gold_standard = "truth",
      seed = seed,
      split = split,
      verbose = FALSE,
      skip_failed = FALSE
    )
  }
  run <- function(field, seed) {
    fit(list(strategy = "kfold", k = 2L, group.by = field), seed)
  }
  a <- run(x$sample, 12)
  expect_error(benchmark_combine(list(a, run(x$donor, 32))), "grouping_hash")
  expect_s3_class(
    benchmark_combine(list(a, run(x$sample, 32))),
    "benchmark_collection"
  )
  u <- fit(list(test = colnames(x)[1:4]), 11)
  v <- fit(list(test = colnames(x)[13:16]), 42)
  expect_error(benchmark_combine(list(u, v)), "allocation_hash")
  expect_length(benchmark_combine(list(u, v), conflicts = "split"), 2L)
  r <- benchmark_combine(list(u, fit(list(test = colnames(x)[1:4]), 42)))
  expect_equal(summary(r, "dataset", "accuracy")$seed_sd, 0)
})

test_that("disjoint method jobs form a paired comparison without duplicating run opportunities", {
  truth <- c(a = "x", b = "y", c = "x", d = "y")
  predictions <- list(
    first = truth,
    second = c(a = "y", b = "y", c = "x", d = "y")
  )
  fit <- function(x) {
    EvaluateBenchmark(x, "annotation", gold_standard = truth, verbose = FALSE)
  }
  separate <- lapply(1:2, function(i) fit(predictions[i]))
  combined <- benchmark_combine(separate, dataset = c("D", "D"), seed = c(5, 5))
  together <- benchmark_combine(list(fit(predictions)), dataset = "D", seed = 5)
  expect_equal(combined$runs$result_id, 1:2)
  expect_equal(combined$runs$panel_id, c(1L, 1L))
  for (by in c("method", "dataset", "pairwise")) {
    a <- summary(combined, by = by, metrics = "accuracy", scope = "common")
    b <- summary(together, by = by, metrics = "accuracy", scope = "common")
    expect_equal(a, b)
  }
  expect_equal(
    summary(benchmark_combine(list(combined)), "pairwise", "accuracy")$n_paired,
    1L
  )
  for (obj in list(combined, as.data.frame(combined, what = "metrics"))) {
    coverage <- BenchmarkPlot(obj, plot_type = "coverage", metrics = "accuracy")
    expect_equal(coverage$data$n_total, c(1L, 1L))
    expect_equal(coverage$data$fraction, c(1, 1))
  }
  expect_error(
    benchmark_combine(
      c(separate, separate[1]),
      dataset = rep("D", 3),
      seed = rep(5, 3)
    ),
    "Duplicate"
  )
  expect_error(
    benchmark_combine(
      list(fit(predictions), separate[[1]]),
      dataset = c("D", "D"),
      seed = c(5, 5)
    ),
    "Duplicate"
  )
  inconsistent <- as.data.frame(combined, what = "metrics")
  inconsistent$seed[inconsistent$result_id == 1L] <- 7L
  expect_error(
    BenchmarkPlot(inconsistent, plot_type = "coverage", metrics = "accuracy"),
    "panel"
  )
})

test_that("paired single-method runs require the same expression and reference", {
  build <- function(prefix, swap = FALSE) {
    values <- matrix(c(11, 2, 3, 2, 11, 3), nrow = 3)
    m <- values[, rep(if (swap) 2:1 else 1:2, each = 10)]
    dimnames(m) <- list(paste0("G", 1:3), paste0(prefix, 1:20))
    x <- SeuratObject::CreateSeuratObject(
      counts = Matrix::Matrix(m, sparse = TRUE)
    )
    x$label <- rep(c("A", "B"), each = 10)
    Seurat::NormalizeData(x, verbose = FALSE)
  }
  fit <- function(method, query = build("q"), reference = build("r")) {
    RunBenchmark(
      query,
      task = "annotation",
      methods = method,
      reference = reference,
      reference_label = "label",
      gold_standard = "label",
      seed = 31,
      verbose = FALSE,
      method_params = if (method == "KNNPredict") {
        list(KNNPredict = list(features = paste0("G", 1:3), k = 3L))
      } else {
        list()
      }
    )
  }
  first <- fit("Majority")
  pair <- function(other) {
    benchmark_combine(list(first, other), dataset = c("D", "D"))
  }
  both <- pair(fit("KNNPredict"))
  expect_equal(both$runs$panel_id, c(1L, 1L))
  expect_equal(summary(both, "pairwise", "accuracy")$n_paired, 1L)
  expect_error(
    pair(fit("KNNPredict", query = build("q", TRUE))),
    "identical inputs"
  )
  expect_error(
    pair(fit("KNNPredict", reference = build("r", TRUE))),
    "identical inputs"
  )
  root <- withr::local_tempdir()
  disk_copy <- function(x, columns) {
    counts <- x@assays$RNA@layers$counts
    x@assays$RNA@layers$counts <- thismatrix::write_disk_matrix(
      counts,
      tempfile(tmpdir = root),
      block_cols = columns
    )
    x
  }
  disk_query <- disk_copy(build("q"), 3L)
  disk_reference <- disk_copy(build("r"), 7L)
  alternate <- pair(fit("KNNPredict", disk_query, disk_reference))
  expect_identical(alternate$runs$panel_id, both$runs$panel_id)
  expect_identical(alternate$runs$input_hash, both$runs$input_hash)
  first_disk <- fit("Majority", disk_query, disk_reference)
  second_disk <- fit(
    "KNNPredict",
    disk_copy(build("q"), 5L),
    disk_copy(build("r"), 3L)
  )
  pooled <- benchmark_combine(
    list(first_disk, second_disk),
    dataset = c("D", "D")
  )
  expect_identical(pooled$runs$panel_id, both$runs$panel_id)
  expect_identical(pooled$runs$input_hash, both$runs$input_hash)
  expect_error(
    pair(fit("KNNPredict", disk_copy(build("q", TRUE), 5L), disk_reference)),
    "identical inputs"
  )
  for (field in c(
    "input_hash",
    "allocation_hash",
    "partition_hash",
    "replicate_id",
    "panel_id"
  )) {
    data <- as.data.frame(both, what = "metrics")
    data[[field]][data$result_id == 1L] <- if (field == "panel_id") {
      2L
    } else {
      "changed"
    }
    expect_error(
      BenchmarkPlot(data, plot_type = "coverage", metrics = "accuracy"),
      "panel"
    )
    if (field == "panel_id") {
      next
    }
    data$panel_id <- NULL
    expect_error(
      BenchmarkPlot(data, plot_type = "paired", metrics = "accuracy"),
      "panel"
    )
    data$result_id <- NULL
    expect_error(
      BenchmarkPlot(data, plot_type = "paired", metrics = "accuracy"),
      "panel"
    )
  }
})

test_that("named repeats and alternate training labels cannot create independent evidence", {
  x <- matrix(
    rep(c(9, 1, 1, 9), 6),
    2,
    dimnames = list(c("a", "b"), letters[1:12])
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  s$label <- rep(c("A", "B"), 6)
  s$copy <- s$label
  s$reverse <- rev(unname(s$label))
  run <- function(seed, label = "label", query = s[, 7:12]) {
    RunBenchmark(
      query,
      "annotation",
      "Majority",
      reference = s[, 1:6],
      reference_label = label,
      gold_standard = "label",
      seed = seed,
      allow_overlap = TRUE,
      verbose = FALSE
    )
  }
  query <- s[, 7:12]
  query$note <- "unrelated"
  expect_error(
    c(
      D = run(1),
      D = run(2, query = query),
      sample_id = c("a", "b"),
      inference_unit = "sample"
    ),
    "independent samples"
  )
  fits <- lapply(1:6, run)
  expect_length(benchmark_combine(fits)$datasets, 1L)
  expect_error(benchmark_combine(setNames(fits, letters[1:6])), "independent")
  expect_error(
    benchmark_combine(list(run(1), run(2)), sample_id = c("a", "b")),
    "independent"
  )
  expect_identical(
    run(1)$provenance$reference$training_labels,
    run(1, "copy")$provenance$reference$training_labels
  )
  expect_false(identical(
    run(1)$provenance$reference$training_labels,
    run(1, "reverse")$provenance$reference$training_labels
  ))
  expect_error(
    benchmark_combine(list(run(1), run(2, "reverse"))),
    "training_labels"
  )
  overlap <- run(1, query = s)
  for (z in list(overlap, EvaluateBenchmark(overlap))) {
    expect_equal(nrow(summary(benchmark_combine(z), "quality")), 0)
    expect_true(is.finite(z$summary$accuracy))
    expect_error(benchmark_objective(z, "accuracy", list()), "non-comparable")
  }
})

test_that("matrix comparisons require identical measured elements", {
  truth <- matrix(1:16, 4, dimnames = list(LETTERS[1:4], letters[1:4]))
  first <- truth[1:2, 1:2]
  last <- truth[3:4, 3:4] + 4
  for (run in list(
    function(x) EvaluateBenchmark(x, "metabolism", truth, scenario = "flux"),
    function(x) {
      EvaluateBenchmark(
        x,
        "atac",
        list(rna = truth),
        scenario = "gene_activity",
        genome = "hg38"
      )
    },
    function(x) {
      EvaluateBenchmark(
        x,
        "multiome",
        truth,
        scenario = "prediction",
        pairing = "same_cell",
        direction = "atac_to_rna"
      )
    }
  )) {
    for (other in list(last, truth)) {
      y <- run(list(A = first, B = other))
      expect_false(any(y$metrics$ranking))
      expect_equal(
        nrow(summary(benchmark_combine(y), metrics = "RMSE", scope = "common")),
        0L
      )
    }
    expect_error(
      benchmark_combine(
        list(run(list(A = first)), run(list(B = last))),
        dataset = c("d", "d")
      ),
      "profile_support"
    )
    z <- run(list(A = first, B = first[2:1, 2:1]))
    expect_equal(
      summary(benchmark_combine(z), metrics = "RMSE")$mean_rank,
      c(1.5, 1.5)
    )
  }
})
