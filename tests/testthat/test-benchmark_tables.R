test_that("long data and collections plot the same guarded tables and layers", {
  make <- function(ari, seed) {
    sm <- data.frame(
      method = c("A", "B"),
      status = "success",
      ARI = c(ari, .5),
      NMI = c(.6, .75),
      runtime_s = c(1, 2)
    )
    mt <- data.frame(
      method = rep(sm$method, 2),
      metric = rep(c("ARI", "NMI"), each = 2),
      value = c(sm$ARI, sm$NMI),
      direction = "higher",
      category = "quality"
    )
    runs <- sm
    runs$effective_seed <- seed
    new_benchmark_result(
      "spatial_domain",
      sm,
      mt,
      runs = runs,
      parameters = list(seed = seed, metrics = "ARI"),
      provenance = list(
        input_dimensions = list(n_spots = 100 * seed, n_features = 20)
      )
    )
  }
  a <- make(.8, 1L)
  b <- make(.9, 2L)
  x <- benchmark_combine(list(D1 = a, D2 = b))
  tbl <- as.data.frame(x)
  expect_equal(unique(as.character(BenchmarkPlot(a)$data$metric)), "ARI")
  expect_equal(unique(as.character(BenchmarkPlot(x)$data$metric)), "ARI")
  p <- BenchmarkPlot(tbl, methods = "A")
  expect_equal(as.character(p$data$method), "A")
  expect_equal(p$data$value, .85)
  expect_equal(p$data$q25, .825)
  expect_equal(p$data$q75, .875)
  expect_equal(ggplot2::ggplot_build(p)$data[[2L]]$x, .85)
  raw <- tbl[c("dataset", "method", "metric", "value")]
  expect_equal(
    BenchmarkPlot(raw, methods = "A", metrics = "ARI")$data$median,
    .85
  )
  expect_equal(
    BenchmarkPlot(raw[c(1, 1, 1), ], metrics = "ARI")$data$median,
    .8
  )
  plots <- c(
    "bar",
    "quality",
    "heatmap",
    "rank",
    "paired",
    "forest",
    "tradeoff",
    "coverage",
    "scaling",
    "failure"
  )
  for (type in plots) {
    f <- function(obj) {
      BenchmarkPlot(obj, plot_type = type, metrics = c("ARI", "NMI"))
    }
    q <- f(x)
    v <- f(tbl)
    expect_s3_class(q, "ggplot")
    expect_equal(v$data, q$data, ignore_attr = TRUE)
    expect_s3_class(ggplot2::ggplotGrob(v), "gtable")
  }
  expect_error(
    BenchmarkPlot(x, plot_type = "forest", reference_method = "absent"),
    "reference_method"
  )
  expect_error(
    BenchmarkPlot(
      tbl,
      plot_type = "forest",
      methods = "A",
      reference_method = "B"
    ),
    "reference_method"
  )
  expect_error(BenchmarkPlot(tbl, methods = "absent"), "Unknown")
  expect_error(BenchmarkPlot(a, metrics = c("ARI", "bad")), "Unknown")
  expect_error(BenchmarkPlot(tbl, task = "annotation"), "task")
  expect_error(BenchmarkPlot(tbl, methods = character()), "non-empty")
  expect_error(BenchmarkPlot(rbind(tbl, tbl)), "Duplicated")
  changed <- x
  changed$method_summary$median[1] <- .99
  expect_error(BenchmarkPlot(changed), "changed")
  changed <- tbl
  changed$direction[1L] <- "lower"
  expect_error(BenchmarkPlot(changed), "Conflicting")
  changed <- tbl
  changed$comparison_hash[1L] <- "another"
  expect_error(BenchmarkPlot(changed), "Incompatible")
  changed <- tbl
  changed$utility <- 500
  changed$usable <- FALSE
  expect_equal(BenchmarkPlot(changed, methods = "A")$data$median, .85)
  r <- benchmark_combine(list(a, b), dataset = c("D", "D"))
  z <- BenchmarkPlot(r, plot_type = "stability")
  expect_equal(z$data$seed_sd, c(stats::sd(c(.8, .9)), 0))
  expect_error(BenchmarkPlot(x, plot_type = "stability"), "two recorded seeds")
  expect_equal(
    BenchmarkPlot(x, plot_type = "tradeoff", show_pareto = TRUE)$data$frontier,
    c(TRUE, FALSE)
  )
  tr <- BenchmarkPlot(x, plot_type = "tradeoff", metrics = c("ARI", "NMI"))$data
  expect_setequal(tr$metric, c("ARI", "NMI"))
  expect_equal(tr$median_acc[tr$metric == "ARI" & tr$method == "A"], .85)
  expect_equal(tr$median_acc[tr$metric == "NMI" & tr$method == "A"], .6)
  expect_equal(
    BenchmarkPlot(x, plot_type = "rank", metrics = c("ARI", "NMI"))$data$rank,
    c(1, 2, 2, 1, 1, 2, 2, 1)
  )
})

test_that("failures and missing predictions cannot leak unselected methods into panels", {
  truth <- stats::setNames(rep(c("T", "B"), 3), letters[1:6])
  a <- EvaluateBenchmark(
    list(ok = truth, bad = stats::setNames(c("T", "B"), c("x", "y"))),
    "annotation",
    truth,
    skip_failed = TRUE
  )
  expect_true(a$runs$evaluation_status[2] %in% c("failed", "unscorable"))
  z <- benchmark_combine(a)
  out <- BenchmarkPlot(z, plot_type = "failure", methods = "bad")
  expect_equal(unique(as.character(out$data$method)), "bad")
  expect_equal(sum(out$data$n), 1)
  p <- BenchmarkPlot(
    z,
    plot_type = "coverage",
    metrics = "accuracy",
    methods = "bad"
  )
  expect_equal(p$data$fraction, 0)
  expect_error(
    BenchmarkPlot(z, methods = "bad", metrics = "accuracy"),
    "finite"
  )
  mat <- matrix(1, 1, 1, dimnames = list("A", "A"))
  p <- benchmark_jaccard_heatmap_panel(
    mat,
    "missing",
    "Overlap",
    "Shared",
    theme_use = "theme_scop",
    theme_args = list()
  )
  expect_false(is.data.frame(p$data) && nrow(p$data) > 0L)
  bad <- a
  bad$runs$status[2L] <- bad$summary$status[2L] <- "failed"
  bad$runs$execution_status[2L] <- bad$summary$execution_status[2L] <- "failed"
  bad$runs$evaluation_status[2L] <- bad$summary$evaluation_status[
    2L
  ] <- "not_run"
  sel <- bad$metrics$method == "bad"
  bad$metrics$status[sel] <- bad$metrics$execution_status[sel] <- "failed"
  bad$metrics$evaluation_status[sel] <- "not_run"
  bad$provenance$metric_values_hash <- benchmark_metric_values_hash(bad$metrics)
  expect_error(
    BenchmarkPlot(bad, methods = "bad", plot_type = "confusion"),
    "successful"
  )
})

test_that("paired resource panels exclude unmatched observations and respect cost direction", {
  df <- expand.grid(
    method = c("M", "N"),
    metric = c("loss", "runtime_s"),
    dataset = c("one", "two"),
    stringsAsFactors = FALSE
  )
  df$value <- c(.12, .4, 2, 4, NA, .2, 120, 6)
  df$category <- ifelse(df$metric == "loss", "quality", "efficiency")
  df$direction <- "lower"
  tr <- BenchmarkPlot(df, plot_type = "tradeoff", metrics = "loss")$data
  expect_equal(tr$median_rt[tr$method == "M"], 2)
  expect_equal(tr$median_rt[tr$method == "N"], 5)
  front <- BenchmarkPlot(
    df,
    plot_type = "tradeoff",
    metrics = "loss",
    show_pareto = TRUE
  )$data
  expect_equal(front$median_rt, c(2, 4))
  expect_equal(front$utility_acc, c(-.12, -.4))
  expect_equal(front$frontier, c(TRUE, FALSE))
  df$value <- c(.4, .4, 2, 2, .4, .4, 2, 2)
  expect_true(all(
    BenchmarkPlot(
      df,
      plot_type = "tradeoff",
      metrics = "loss",
      show_pareto = TRUE
    )$data$frontier
  ))
})

test_that("method filters preserve coverage and pairwise plots never fabricate pairs", {
  x <- data.frame(
    method = c("A", "B", "B", "B", "C"),
    metric = "accuracy",
    value = c(.2, .4, .5, .7, .1),
    dataset = c("X", "X", "X", "Y", "Y"),
    result_id = c(1, 1, 2, 3, 3),
    category = "accuracy",
    direction = "higher"
  )
  covered <- BenchmarkPlot(x, methods = "A", plot_type = "coverage")$data
  expect_identical(covered$dataset, c("X", "Y"))
  expect_equal(covered$n_success, c(1L, 0L))
  expect_equal(covered$n_total, c(2L, 1L))
  expect_equal(covered$fraction, c(.5, 0))
  pairs <- x[c(1, 2, 1, 2), ]
  pairs$result_id <- pairs$seed <- c(1, 1, 2, 2)
  pairs$value <- c(0, .4, 1, NA)
  paired <- BenchmarkPlot(pairs, plot_type = "paired")
  expect_equal(paired$data$value_median, c(0, .4))
  expect_equal(
    abs(BenchmarkPlot(pairs, plot_type = "forest")$data$median_diff),
    .4
  )
  pairs$value <- c(.8, NA, NA, .7)
  expect_error(BenchmarkPlot(pairs, plot_type = "paired"), "jointly")
  pairs$evaluation_status <- c("success", "failed", "unscorable", "success")
  failed <- BenchmarkPlot(pairs, plot_type = "failure")
  expect_setequal(
    failed$data$state,
    c("success", "unscorable", "Evaluation failed")
  )
  expect_equal(sum(failed$data$n[failed$data$state == "success"]), 2L)
  raw <- data.frame(
    method = rep(c("A", "B"), each = 4),
    metric = rep(c("accuracy", "runtime_s"), each = 2, times = 2),
    value = c(1, NA, 2, 100, .8, .8, 4, 4),
    direction = rep(c("higher", "lower"), each = 2, times = 2),
    category = rep(c("accuracy", "efficiency"), each = 2, times = 2)
  )
  for (type in c("tradeoff", "paired", "forest")) {
    expect_error(BenchmarkPlot(raw, plot_type = type), "result_id")
  }
  raw$result_id <- rep(1:2, 4)
  for (z in list(raw, raw[c(1, 2, 4, 3, 5:8), ])) {
    front <- BenchmarkPlot(z, plot_type = "tradeoff", show_pareto = TRUE)$data
    expect_equal(front$median_rt, c(2, 4))
    expect_equal(front$frontier, c(TRUE, FALSE))
  }
})

test_that("sample-level panels respect saved statistical units, metric selection and integrity", {
  make <- function(v, seed) {
    runs <- data.frame(
      method = c("A", "B"),
      status = "success",
      ratio = c(v, 1.1),
      runtime_s = c(1, 2),
      effective_seed = seed
    )
    mt <- data.frame(
      method = runs$method,
      metric = "ratio",
      value = runs$ratio,
      direction = "target",
      target = 1,
      category = "quality"
    )
    new_benchmark_result(
      "spatial_domain",
      runs,
      mt,
      runs = runs,
      parameters = list(seed = seed)
    )
  }
  x <- benchmark_combine(
    list(make(0, 1), make(2, 2), make(0, 3), make(2, 4)),
    dataset = rep("D", 4),
    sample_id = rep(c("s1", "s2"), each = 2),
    inference_unit = "sample"
  )
  heat <- BenchmarkPlot(x, plot_type = "heatmap", metrics = "ratio")
  expect_equal(heat$data$median, c(1, .1))
  expect_equal(heat$data$raw_median, c(1, 1.1))
  expect_equal(heat$data$scaled, c(0, 1))
  expect_match(as.character(heat$data$metric_label[1]), "absolute error")
  expect_match(BenchmarkPlot(x, plot_type = "rank")$labels$x, "sample")
  expect_match(
    BenchmarkPlot(x, plot_type = "overview")[[2]]$labels$title,
    "samples"
  )
  seed <- BenchmarkPlot(x, plot_type = "stability")$data
  expect_equal(nrow(seed), 4)
  expect_equal(seed$seed_sd[seed$method == "A"], rep(sqrt(2), 2))
  u <- make(.5, 1L)
  u$runs$evaluation_status[1L] <- u$summary$evaluation_status[
    1L
  ] <- "unscorable"
  expect_error(BenchmarkPlot(u, methods = "A", metrics = "ratio"), "finite")
  expect_equal(
    nrow(
      BenchmarkPlot(
        u,
        plot_type = "heatmap",
        metrics = "runtime_s",
        include_resources = FALSE
      )$data
    ),
    2L
  )
  expect_equal(
    nrow(BenchmarkPlot(u, plot_type = "heatmap", metrics = "runtime_s")$data),
    4L
  )
  u$runs$evaluation_status[1L] <- u$summary$evaluation_status[1L] <- "partial"
  u$metrics$evaluation_status[1L] <- "unscorable"
  u$provenance$metric_values_hash <- benchmark_metric_values_hash(u$metrics)
  for (obj in list(
    u,
    benchmark_combine(u),
    as.data.frame(benchmark_combine(u))
  )) {
    expect_error(BenchmarkPlot(obj, methods = "A", metrics = "ratio"), "finite")
  }
})

test_that("partial provenance cannot introduce pairings in unrelated datasets", {
  raw <- data.frame(
    dataset = rep(paste0("D", 1:6), each = 2),
    result_id = 1:12,
    method = rep(c("A", "B"), 6),
    metric = "accuracy",
    direction = "higher",
    category = "accuracy",
    value = rep(c(.7, .5), 6),
    seed = NA_integer_,
    input_hash = NA_character_
  )
  extra <- data.frame(
    dataset = "D7",
    result_id = 13,
    method = "C",
    metric = "accuracy",
    direction = "higher",
    category = "accuracy",
    value = .3,
    seed = 9L,
    input_hash = "present"
  )
  for (x in list(
    raw,
    rbind(raw, extra),
    transform(raw, seed = 1L),
    transform(raw, seed = 1L, input_hash = "")
  )) {
    expect_equal(nrow(benchmark_table_frame(x)$pairwise), 0L)
    expect_error(
      BenchmarkPlot(x, methods = c("A", "B"), plot_type = "forest"),
      "paired"
    )
  }
  one <- transform(
    raw,
    seed = c(1L, 1L, rep(NA_integer_, 10)),
    input_hash = "present"
  )
  expect_equal(benchmark_table_frame(one)$pairwise$n_paired, 1L)
  good <- transform(
    raw[1:6, ],
    seed = 1L,
    input_hash = rep(letters[1:3], each = 2),
    value = c(1, 0, 1, 0, 0, 1)
  )
  third <- transform(
    good[c(1, 3), ],
    result_id = 7:8,
    method = "C",
    input_hash = NA_character_
  )
  for (x in list(good, rbind(good, third), rbind(third, good))) {
    plot <- BenchmarkPlot(
      x,
      methods = c("A", "B"),
      reference_method = "B",
      plot_type = "forest"
    )
    expect_equal(plot$data$n_paired, 3L)
    expect_equal(plot$data$median_diff, 1)
  }
})

test_that("table readers and discovery reject stale results", {
  y <- setNames(c("A", "B"), c("a", "b"))
  z <- EvaluateBenchmark(list(A = y, B = y), "annotation", y)
  x <- benchmark_combine(z)
  x$method_summary$mean[1] <- 123
  expect_error(summary(x), "changed")
  expect_error(print(x), "changed")
  expect_error(benchmark_combine(x), "changed")
  expect_error(as.data.frame(x, what = "method"), "changed")
  expect_error(BenchmarkPlot(x), "changed")
  expect_error(benchmark_report_collection(x), "changed")
  z$summary$accuracy[1] <- 123
  expect_false(ListResults(z)$valid)
  expect_error(GetResult(z, task = "benchmark"), "disagrees")
})

test_that("numerical ties agree across dataset, method and paired tables", {
  x <- matrix(1:16, 4, dimnames = list(letters[1:4], LETTERS[1:4]))
  z <- benchmark_combine(EvaluateBenchmark(
    list(A = x, B = x + 4e-14),
    "metabolism",
    x,
    scenario = "flux"
  ))
  expect_equal(summary(z, "pairwise", "RMSE")$ties, 1)
  for (by in c("quality", "dataset")) {
    expect_equal(summary(z, by, "RMSE")$rank, c(1.5, 1.5))
  }
})
