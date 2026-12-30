roundtrip_query <- function() {
  ids <- paste0("cell", seq_len(48))
  m <- matrix(
    seq_len(60L * 48L) %% 7L,
    60L,
    dimnames = list(paste0("gene", 1:60), ids)
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  s$label <- rep(c("A", "B"), each = 24)
  s
}

roundtrip_folds <- function(x, seed, ...) {
  RunBenchmark(
    x,
    "annotation",
    "Majority",
    gold_standard = "label",
    split = list(strategy = "kfold", k = 3L),
    seed = seed,
    verbose = FALSE,
    skip_failed = FALSE,
    ...
  )
}

roundtrip_score <- function(id) {
  truth <- setNames(rep(c("A", "B"), each = 4), paste0(id, 1:8))
  wrong <- setNames(rev(unname(truth)), names(truth))
  EvaluateBenchmark(list(correct = truth, other = wrong), "annotation", truth)
}

test_that("changing folds or metadata does not create independent observations", {
  x <- roundtrip_query()
  a <- roundtrip_folds(list(A = x), 1L)
  x$note <- "unrelated"
  b <- roundtrip_folds(list(B = x[, rev(colnames(x))]), 2L)
  expect_error(c(a, b), "independent")
  expect_equal(length(roundtrip_folds(x, 1:2)$results), 6L)
})

test_that("consistent edits to scores and reversal of ranking rules are detected", {
  x <- roundtrip_score("a")
  rows <- x$metrics$metric == "accuracy"
  flipped <- x
  flipped$metrics$direction[rows] <- "lower"
  expect_error(c(flipped), "direction")
  x$metrics$value[rows & x$metrics$method == "correct"] <- 0.23
  x$summary$accuracy[1] <- 0.23
  expect_error(BenchmarkReport(x, tempfile(fileext = ".html")), "metric values")
})

test_that("all consumers reject changed evidence and discover valid collections", {
  x <- roundtrip_score("a")
  expect_error(summary(x, by = "nonsense"))
  expect_error(GetResult(x, what = "bad"), "Unused")
  expect_equal(nrow(summary(x, by = "pairwise", metrics = "accuracy")), 1L)
  z <- c(x)
  expect_true(ListResults(z)$valid)
  expect_identical(GetResult(z), z)
  x$predictions$prediction[1] <- "B"
  expect_false(ListResults(x)$valid)
  for (f in list(
    GetResult,
    summary,
    as.data.frame,
    BenchmarkPlot,
    EvaluateBenchmark,
    c
  )) {
    expect_error(f(x), "prediction table")
  }
  z <- roundtrip_folds(roundtrip_query(), 1L)
  z$predictions$prediction[1] <- "altered"
  expect_error(summary(z), "predictions")
  expect_false(ListResults(z)$valid)
})

test_that("combined folds retain indexed assignments and settings", {
  z <- roundtrip_folds(roundtrip_query(), 1:2)
  expect_equal(nrow(z$folds), 6L)
  expect_equal(nrow(z$split), 288L)
  expect_equal(nrow(z$predictions), 96L)
  expect_equal(length(unique(z$split$result_id)), 6L)
  expect_equal(nrow(benchmark_report_collection(z)$tables$folds$rows), 6L)
  expect_identical(c(z)$split, z$split)
  a <- roundtrip_score("a")
  b <- roundtrip_score("b")
  expect_identical(c(Site = a, b)$datasets, c("Site", "Dataset_2"))
  expect_identical(c(seed = a, Site = b)$datasets, c("seed", "Site"))
  expect_identical(c(Site = a, task = b)$datasets, c("Site", "task"))
  settings <- c(
    A = a,
    B = b,
    n_bootstrap = 0L,
    conf_level = .8,
    bootstrap_seed = 15L
  )
  f <- BenchmarkReport(list(settings), tempfile(fileext = ".html"))
  text <- paste(readLines(f, warn = FALSE), collapse = "")
  expect_match(
    text,
    '"conf_level":0.8,"n_bootstrap":0,"bootstrap_seed":15',
    fixed = TRUE
  )
})

test_that("external method names cannot silently discard other predictions", {
  truth <- setNames(rep(c("A", "B"), each = 4), letters[1:8])
  for (id in c("prediction", "task", "graph", "feature", "embedding")) {
    predictions <- setNames(list(truth, truth), c(id, "second"))
    fit <- EvaluateBenchmark(predictions, "annotation", truth)
    expect_identical(fit$runs$method, names(predictions))
  }
})

test_that("collections and tuning results replay without refitting", {
  z <- roundtrip_folds(roundtrip_query(), 1:2)
  y <- EvaluateBenchmark(z)
  expect_identical(y$stats_config, z$stats_config)
  expect_identical(y$split, z$split)
  expect_identical(y$predictions, z$predictions)
  expect_identical(y$design$dataset, z$design$dataset)
  input <- PrepareDB(
    db = "Benchmark",
    dataset = "panc8_sub",
    task = "annotation",
    offline = TRUE
  )$Benchmark
  t <- TuneBenchmark(
    input,
    method = "KNNPredict",
    parameters = list(k = c(3L, 5L)),
    method_params = list(KNNPredict = list(ref_collapsing = FALSE)),
    metric = "accuracy",
    verbose = FALSE
  )
  expect_identical(GetResult(t), t)
  expect_true(ListResults(t)$valid)
  replay <- EvaluateBenchmark(t)
  expect_equal(summary(replay)$value, summary(t)$value)
  expect_identical(replay$search_history, t$search_history)
  expect_identical(replay$best_params, t$best_params)
})

test_that("interrupted runs reuse only intact successful method fits", {
  path <- withr::local_tempdir()
  seen <- 0L
  fit <- function() {
    seen <<- seen + 1L
    list(status = "success", value = seen)
  }
  run <- function() {
    benchmark_saved_run("input", list(seed = 42L), path, TRUE, function() {
      z <- benchmark_saved_method("first", fit())
      stopifnot(z$value == 1L)
      stop("interrupted")
    })
  }
  before <- getOption("scop.benchmark.checkpoint")
  expect_error(run(), "interrupted")
  expect_error(run(), "interrupted")
  expect_equal(seen, 1L)
  expect_identical(getOption("scop.benchmark.checkpoint"), before)
  expect_length(list.files(path, recursive = TRUE, all.files = TRUE), 1L)
})

test_that("collection replay selects disjoint jobs and applies metric filters", {
  truth <- c(a = "N", b = "N", c = "T", d = "T")
  a <- EvaluateBenchmark(list(M = truth), "annotation", truth)
  b <- EvaluateBenchmark(list(N = truth), "annotation", truth)
  z <- c(D = a, D = b, seed = c(1, 1))
  expect_warning(
    y <- EvaluateBenchmark(z, methods = "N"),
    "without selected methods"
  )
  expect_identical(y$runs$method, "N")
  expect_identical(GetResult(y), y)
  expect_error(EvaluateBenchmark(z, methods = "missing"), "Unknown")
  expect_identical(
    unique(as.data.frame(z, metrics = "accuracy")$metric),
    "accuracy"
  )
  expect_identical(
    unique(as.data.frame(a, metrics = "accuracy")$metric),
    "accuracy"
  )
  expect_error(as.data.frame(a, ignored = TRUE), "metrics")
  expect_error(as.data.frame(z, ignored = TRUE), "metrics")
  expect_error(summary(z, "availability", "missing"), "Unknown")
  expect_error(summary(z, "availability", "accuracy"), "filtering")
})

test_that("checkpoint versions follow configured backend distributions", {
  env <- withr::local_tempdir()
  lib <- file.path(env, "lib", "python3.11", "site-packages")
  dir.create(lib, recursive = TRUE)
  args <- list(method_params = list(scVI = list(envname = env)))
  before <- benchmark_checkpoint_versions(args)
  dir.create(file.path(lib, "scvi_tools-1.0.dist-info"))
  expect_false(identical(before, benchmark_checkpoint_versions(args)))
})

test_that("CCC method names stay distinct from stored communication tables", {
  x <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2"),
    receptor = "R",
    score = c(.1, .9),
    pvalue = c(.1, .01),
    method = "LIANA"
  )
  gold <- x[2, 1:4]
  run <- function(input) {
    EvaluateBenchmark(input, "ccc", gold, score_threshold = .2)
  }
  pair <- run(list(long_table = x, other = x))
  expect_identical(pair$runs$method, c("long_table", "other"))
  expect_identical(
    run(list(method = "LIANA", long_table = x))$runs$method,
    "LIANA"
  )
  expect_identical(
    run(list(long_table = x, primary_table = x))$runs$method,
    "LIANA"
  )
})
