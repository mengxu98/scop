test_that("offline reports are verified before writing and contain only scoped information", {
  withr::local_seed(62)
  d <- withr::local_tempdir()
  truth <- stats::setNames(c("A", "B", "A", "B"), paste0("PRIVATE_cell_", 1:4))
  methods <- list(truth, truth)
  names(methods) <- c("</script><script>stop()</script>", "second")
  x <- EvaluateBenchmark(methods, "annotation", truth)
  x$parameters$model <- "../PRIVATE/path.rds"
  x$parameters$features <- c("PRIVATE_marker")
  x$parameters$assay <- "PRIVATE/instance"
  x$parameters$sample <- 847925L
  x$parameters$foo <- 7653261L
  x$runs$parameters[[1]] <- list(
    model = "PRIVATE/model",
    token = "PRIVATE_token",
    k = 3L,
    subject = 912304L
  )
  x$runs$error <- "PRIVATE_error"
  x$runs$reason <- "PRIVATE_reason"
  f <- file.path(d, "result.html")
  before <- .Random.seed
  testthat::local_mocked_bindings(benchmark_execute_method_call = function(
    ...
  ) {
    stop("Unexpected fit")
  })
  expect_equal(BenchmarkReport(x, f), normalizePath(f))
  expect_identical(.Random.seed, before)
  html <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_true(grepl("Content-Security-Policy", html, fixed = TRUE))
  expect_false(grepl(
    "PRIVATE|847925|912304|7653261|</script><script>stop|https?://",
    html
  ))
  json <- strsplit(
    strsplit(html, 'id="measurements">', fixed = TRUE)[[1]][2],
    "</script>",
    fixed = TRUE
  )[[1]][1]
  report <- jsonlite::fromJSON(json)
  expect_equal(
    report$tables$metrics$rows$value,
    x$metrics$value,
    tolerance = 1e-12
  )
  expect_setequal(report$methods, x$runs$method)
  raw <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_equal(raw$settings$runs[[1L]]$parameters$k, 3L)
  expect_true(startsWith(report$figures$main$png, "iVBOR"))
  expect_error(BenchmarkReport(x, f), "already exists")
  expect_error(BenchmarkReport(x, file.path(d, "wrong.rds")), "HTML file")
  original <- tools::md5sum(f)
  bad <- x
  bad$summary$accuracy[1] <- .03
  expect_error(BenchmarkReport(bad, f, overwrite = TRUE), "disagrees")
  bad <- x
  bad$predictions <- bad$predictions[-1L, ]
  expect_error(BenchmarkReport(bad, f, overwrite = TRUE), "prediction table")
  expect_equal(tools::md5sum(f), original)
  expect_equal(list.files(d, all.files = TRUE, no.. = TRUE), "result.html")
  expect_equal(BenchmarkReport(x, f, overwrite = TRUE), normalizePath(f))
})

test_that("report tables retain anonymous inference units, repeated seeds and missing scores", {
  truth <- stats::setNames(rep(c("A", "B"), each = 5), letters[1:10])
  fit <- function(n, sample) {
    names(truth) <- paste0(sample, "_", names(truth))
    pred <- truth
    pred[seq_len(n)] <- rev(truth)[seq_len(n)]
    EvaluateBenchmark(list(A = pred, B = truth), "annotation", truth)
  }
  x <- benchmark_combine(
    Map(fit, c(9, 9, 9, 0, 0), c("x", "x", "x", "y", "z")),
    dataset = rep("PRIVATE_study", 5),
    sample_id = c(rep("PRIVATE_x", 3), "PRIVATE_y", "PRIVATE_z"),
    seed = c(1, 2, 3, 1, 1),
    inference_unit = "sample",
    n_bootstrap = 0L
  )
  report <- benchmark_report_collection(x)
  expect_false(grepl("PRIVATE", benchmark_report_json(report)))
  mt <- report$tables$metrics$rows
  expect_equal(unique(mt$inference_unit), "sample")
  expect_setequal(mt$sample_id, report$tables$units$rows$sample_id)
  expect_setequal(mt$sample_id, report$tables$outcomes$rows$sample_id)
  expect_setequal(mt$sample_id, report$tables$resources$rows$sample_id)
  derived <- benchmark_table_frame(mt)
  expect_equal(summary(derived, metrics = "accuracy")$median, c(1, 1))
  expect_equal(summary(derived, metrics = "accuracy")$n_units, c(3, 3))
  x$results[[1]]$metrics$value[1] <- 4
  expect_error(benchmark_report_collection(x), "design")
  partial <- EvaluateBenchmark(
    list(ok = truth, bad = c(unknown = "A")),
    "annotation",
    truth,
    skip_failed = TRUE
  )
  other <- benchmark_report_collection(benchmark_combine(
    partial,
    n_bootstrap = 0L
  ))
  expect_equal(
    other$tables$outcomes$rows$evaluation_status,
    partial$runs$evaluation_status
  )
  expect_true("bad" %in% other$tables$missing$rows$method)
  expect_true(all(!is.finite(other$tables$missing$rows$value)))
})

test_that("report settings preserve technical parameters and reject damaged diagnostics", {
  settings <- benchmark_report_settings(list(
    nfeatures = 80L,
    k = 7L,
    features = "private",
    model = "directory/model",
    filename = "data.rds",
    params = list(n_pcs = 16L, query_cells = letters[1:4]),
    token = "x"
  ))
  expect_identical(
    settings,
    list(nfeatures = 80L, k = 7L, params = list(n_pcs = 16L))
  )
  truth <- c(a = "A", b = "B")
  p <- rbind(a = c(A = .8, B = .2), b = c(A = .1, B = .9))
  result <- EvaluateBenchmark(
    list(cells = names(truth), prediction = truth, probabilities = p),
    "annotation",
    truth
  )
  x <- benchmark_combine(result, n_bootstrap = 0L)
  x$results[[1]]$artifacts$calibration$accuracy[1] <- .45
  expect_error(benchmark_report_collection(x), "diagnostic evidence")
  expect_error(
    BenchmarkPlot(x$results[[1]], plot_type = "calibration"),
    "diagnostic evidence"
  )
  old <- result
  old$provenance$diagnostic_hash <- NULL
  old$artifacts$calibration$accuracy[1] <- 4
  expect_error(benchmark_validate_evidence(old), "calibration")
})

test_that("cross-validation never exports custom partition identifiers", {
  m <- matrix(
    seq_len(720),
    20,
    dimnames = list(paste0("g", 1:20), paste0("PRIVATE_cell", 1:36))
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  s$label <- rep(c("A", "B"), each = 18)
  sp <- do.call(
    rbind,
    lapply(1:2, function(i) {
      data.frame(
        unit_id = colnames(s),
        role = ifelse((1:36) %% 2 == i - 1, "test", "train"),
        fold = paste0("PRIVATE_patient", i),
        replicate_id = "9286754"
      )
    })
  )
  fit <- RunBenchmark(
    s,
    "annotation",
    "Majority",
    gold_standard = "label",
    split = sp,
    seed = 9,
    verbose = FALSE
  )
  report <- benchmark_report_collection(fit)
  expect_false(grepl("PRIVATE|9286754", benchmark_report_json(report)))
  expect_equal(report$tables$folds$rows$fold, report$tables$outcomes$rows$fold)
  expect_equal(report$tables$folds$rows$n_test, c(18L, 18L))
  fit$folds$n_test[1] <- 10L
  expect_error(benchmark_report_collection(fit), "fold counts")
})
