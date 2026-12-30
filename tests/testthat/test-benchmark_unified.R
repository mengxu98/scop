test_that("the five benchmark functions accept native and prepared inputs", {
  exports <- getNamespaceExports("scop")
  expect_setequal(
    grep("Benchmark", exports, value = TRUE),
    c(
      "RunBenchmark",
      "EvaluateBenchmark",
      "TuneBenchmark",
      "BenchmarkPlot",
      "BenchmarkReport"
    )
  )
  input <- PrepareDB(
    db = "Benchmark",
    dataset = "panc8_celseq",
    offline = TRUE
  )$Benchmark
  run <- RunBenchmark(
    input,
    methods = "Majority",
    keep_object = TRUE,
    verbose = FALSE
  )
  saved <- GetResult(run$object, task = "benchmark", method = "annotation")
  expect_identical(saved$metrics, run$metrics)
  expect_identical(EvaluateBenchmark(saved)$metrics, run$metrics)
  expect_s3_class(plot(run), "ggplot")
})

test_that("raw batches keep requested objects and invalidate changed inputs", {
  x <- PrepareDB(
    db = "Benchmark",
    dataset = "panc8_sub",
    task = "annotation",
    offline = TRUE
  )$Benchmark
  q <- x$object
  q$truth <- unname(x$arguments$gold_standard[colnames(q)])
  inputs <- list(A = q[, 1:80], B = q[, 81:160])
  path <- withr::local_tempdir()
  run <- function(inputs) {
    RunBenchmark(
      inputs,
      task = "annotation",
      methods = "Majority",
      reference = x$arguments$reference,
      reference_label = x$arguments$reference_label,
      gold_standard = "truth",
      keep_object = TRUE,
      save_dir = path,
      seed = 42L,
      verbose = FALSE,
      skip_failed = FALSE
    )
  }
  z <- run(inputs)
  expect_identical(z, run(inputs))
  inputs$A@misc$tag <- "changed"
  updated <- run(inputs)
  expect_length(list.files(path), 3L)
  expect_identical(updated$results[[1]]$object@misc$tag, "changed")
  expect_identical(updated$results[[2]], z$results[[2]])
})

test_that("batches and saved fits retain the independent unit and settings", {
  inputs <- lapply(c(A = "panc8_celseq", B = "panc8_celseq2"), function(id) {
    PrepareDB(db = "Benchmark", dataset = id, offline = TRUE)$Benchmark
  })
  path <- withr::local_tempdir()
  run <- function(seed = 1:2, ...) {
    RunBenchmark(
      inputs,
      methods = c("Majority", "SciBet"),
      seed = seed,
      save_dir = path,
      verbose = FALSE,
      skip_failed = FALSE,
      ...
    )
  }
  z <- run()
  expect_length(z$results, 4L)
  expect_equal(summary(z, "pairwise", "accuracy")$n_paired, 2L)
  expect_identical(run(), z)
  expect_length(list.files(path), 4L)
  writeLines("truncated", list.files(path, full.names = TRUE)[1L])
  expect_warning(rebuilt <- run(), "invalid checkpoint")
  expect_equal(
    summary(rebuilt, "pairwise", "accuracy"),
    summary(z, "pairwise", "accuracy")
  )
  expect_identical(rebuilt, run())
  expect_error(run(c(1L, 1L)), "distinct")
  expect_error(run(c(1, 2.1)), "invalid")
  expect_error(RunBenchmark(unname(inputs)), "named list")
  expect_error(
    RunBenchmark(
      list(A = inputs$A, B = inputs$A),
      methods = "Majority",
      verbose = FALSE
    ),
    "Duplicate|independent"
  )
  expect_length(run(3L)$results, 2L)
  expect_length(list.files(path), 6L)
  combined <- do.call(c, z$results)
  expect_equal(
    summary(combined, "pairwise", "accuracy"),
    summary(z, "pairwise", "accuracy")
  )
  expect_equal(
    summary(combined, "pairwise", "accuracy", n_bootstrap = 0L)$n_paired,
    2L
  )
  expect_error(summary(combined, unknown = TRUE), "named inference")
  expect_equal(c(combined)$design, combined$design)
})

test_that("plain lists, c and direct method evaluation use the same comparisons", {
  score <- function(id) {
    truth <- setNames(rep(c("A", "B"), each = 3), paste0(id, 1:6))
    EvaluateBenchmark(list(One = truth, Two = rev(truth)), "annotation", truth)
  }
  a <- score("x")
  b <- score("y")
  fits <- list(X = a, Y = b)
  x <- c(X = a, Y = b, n_bootstrap = 0L)
  expect_equal(x$datasets, names(fits))
  expect_equal(summary(x, "pairwise", "accuracy")$n_paired, 2L)
  expect_equal(c(x)$stats_config, x$stats_config)
  expect_length(c(a, b, conflicts = "split"), 1L)
  expect_s3_class(
    BenchmarkPlot(fits, plot_type = "rank", metrics = "accuracy"),
    "ggplot"
  )
  f <- withr::local_tempfile(fileext = ".html")
  expect_true(file.exists(BenchmarkReport(fits, f)))
  a$summary$accuracy[1] <- 0.3
  expect_error(c(a, b), "disagrees")
})
