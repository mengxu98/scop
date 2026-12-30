test_that("parameter choices, finite adaptive search and target objectives have explicit semantics", {
  withr::local_seed(31)
  space <- benchmark_parameter_space(list(
    k = 1:2,
    features = list(c("a", "b"), "d")
  ))
  expect_identical(space$size, 4L)
  expect_identical(space$get(2L), list(k = 2L, features = c("a", "b")))
  expect_setequal(space$neighbors(2), c(1L, 4L))
  expect_identical(
    benchmark_parameter_space(data.frame(k = 1:3, mode = letters[1:3]))$get(2),
    list(k = 2L, mode = "b")
  )
  expect_equal(
    benchmark_parameter_space(list(list(k = 2), list(k = 3)))$get(1),
    list(k = 2)
  )
  for (search in c("grid", "random", "adaptive")) {
    seen <- integer()
    for (i in 1:4) {
      j <- benchmark_search_next(space, search, seen, if (length(seen)) seen[1])
      if (search == "adaptive" && i == 2L) {
        expect_true(j %in% space$neighbors(seen[1]))
      }
      seen <- c(seen, j)
    }
    expect_setequal(seen, 1:4)
  }
  for (bad in list(
    list(k = c(1, 1)),
    list(k = numeric()),
    list(seed = 1:2),
    list(reference = "a"),
    list(group.by = "donor"),
    list(),
    list(list(k = 1), list(k = 1))
  )) {
    expect_error(benchmark_parameter_space(bad))
  }
  expect_error(
    benchmark_parameter_space(list(sig_matrix = list(matrix(1, 2, 2)))),
    "fixed|inputs"
  )
  expect_error(
    benchmark_parameter_space(list(list(sig_matrix = "data.csv"))),
    "training inputs"
  )
  expect_error(
    benchmark_parameter_space(list(resources = "some_input")),
    "training inputs"
  )
  expect_error(
    benchmark_parameter_space(list(list(k = 1L, other = diag(2)))),
    "fixed"
  )
  expect_error(benchmark_tuning_constraints(list(a = c(2, 1))), "Inverted")
  expect_error(benchmark_tuning_constraints(list(a = c(at = 1))), "bounds")
  objective <- function(x) {
    benchmark_objective(
      list(
        metrics = data.frame(
          metric = c("fold_change", "error", "coverage"),
          value = c(x, .05, .95),
          direction = c("target", "lower", "higher"),
          target = c(1, NA, NA),
          comparable = TRUE,
          evaluation_status = "success"
        )
      ),
      "fold_change",
      benchmark_tuning_constraints(list(error = .1, coverage = c(min = .9)))
    )$utility
  }
  expect_gt(objective(1.1), mean(c(objective(0), objective(2))))
  expect_equal(objective(1.1), -.1, tolerance = 1e-12)
})

test_that("validation is blind to final labels, failures remain visible and parameters can be reused", {
  withr::local_seed(49)
  ids <- paste0("u", seq_len(48))
  m <- matrix(
    stats::rpois(80 * 48, 2),
    80,
    dimnames = list(paste0("g", 1:80), ids)
  )
  m[1:6, seq(1, 48, 2)] <- 16
  m[7:12, seq(2, 48, 2)] <- 16
  s <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE)),
    verbose = FALSE
  )
  s$label <- rep(c("A", "B"), 24)
  part <- list(train = ids[1:24], validation = ids[25:36], test = ids[37:48])
  fixed <- list(features = rownames(s)[1:24], ref_collapsing = FALSE)
  run <- function(x = s, params = list(k = 1:2), ...) {
    TuneBenchmark(
      x,
      "annotation",
      "KNNPredict",
      parameters = params,
      metric = "accuracy",
      gold_standard = "label",
      seed = 12,
      method_params = list(KNNPredict = fixed),
      split = part,
      verbose = FALSE,
      ...
    )
  }
  expect_error(
    TuneBenchmark(
      s,
      "annotation",
      "KNNPredict",
      parameters = list(k = 1:2),
      metric = "accuracy",
      gold_standard = "label",
      seed = 12,
      split = part,
      verbose = FALSE
    ),
    "ref_collapsing"
  )
  expect_error(run(params = list(nfeatures = c(10, 20))), "fixed features")
  direct <- benchmark_execute_method_call
  queries <- list()
  testthat::local_mocked_bindings(benchmark_execute_method_call = function(
    fun_name,
    args,
    ...
  ) {
    queries[[length(queries) + 1L]] <<- colnames(args$object)
    direct(fun_name, args, ...)
  })
  before <- .Random.seed
  q <- run(constraints = list(coverage = 1, accuracy = c(.5, 1)))
  expect_identical(before, .Random.seed)
  expect_s3_class(q, "benchmark_tuning")
  expect_identical(q$status, "success")
  report <- benchmark_report_tuning(q)
  expect_equal(
    report$tables$search$rows$validation_score,
    q$search_history$validation_score
  )
  expect_equal(report$tables$metrics$rows$value, q$test_summary$value)
  expect_equal(
    vapply(report$settings$attempted, function(z) z$k, integer(1)),
    1:2
  )
  expect_equal(report$settings$parameters$k, q$best_params$k)
  expect_equal(length(queries), 4)
  expect_setequal(queries[[1]], part$validation)
  expect_setequal(queries[[2]], part$validation)
  expect_setequal(queries[[3]], part$test)
  expect_setequal(queries[[4]], part$test)
  expect_equal(q$search_history$validation_score, c(1, 1))
  expect_equal(q$best_validation_score, 1)
  expect_equal(q$best_params$k, 1)
  expect_identical(q$best_params$feature_source, "ref")
  expect_identical(
    q$provenance$validation_hashes,
    vapply(q$validation_split, rlang::hash, character(1))
  )
  expect_identical(
    q$test_results$tuned$provenance$tuning$validation_hash,
    rlang::hash(q$validation_split[[1]])
  )
  replay <- lapply(q$test_results, function(x) {
    EvaluateBenchmark(EvaluateBenchmark(x))
  })
  for (arm in c("default", "tuned")) {
    expect_identical(replay[[arm]]$provenance$parameter_set, arm)
    expect_identical(
      replay[[arm]]$provenance$tuning,
      q$test_results[[arm]]$provenance$tuning
    )
  }
  expect_error(benchmark_combine(replay), "parameter_set")
  restored <- unserialize(serialize(q, NULL))
  expect_s3_class(BenchmarkPlot(restored), "ggplot")
  altered <- q
  altered$search_history$validation_score[1] <- 99
  expect_error(BenchmarkPlot(altered), "changed")
  altered <- q
  altered$validation_split[[1]]$role[1] <- "test"
  expect_error(BenchmarkPlot(altered), "changed")
  expect_equal(q$best_params$features, fixed$features)
  expect_equal(q$test_summary$seed, c(12, 12))
  expect_equal(q$test_summary$requested_seed, c(12, 12))
  expect_equal(q$test_summary$effective_seed, c(12, 12))
  expect_equal(q$test_summary$parameter_set, c("default", "tuned"))
  expect_identical(summary(q), q$test_summary)
  expect_equal(as.data.frame(q), q$search_history)
  expect_s3_class(plot(q), "ggplot")
  expect_error(summary(altered), "changed")
  manual <- function(result, object) {
    unname(vapply(
      result$test_results,
      function(f) {
        tab <- f$predictions
        mean(tab$prediction == object[[]][tab$cell_id, "label"])
      },
      numeric(1)
    ))
  }
  expect_equal(q$test_summary$value, manual(q, s))
  expect_true(all(q$runtime$best_model_fit_time_s >= 0))
  expect_true(q$runtime$total_time_s >= q$runtime$search_time_s)
  x <- s
  x$label[37:48] <- rep(c("B", "A"), 6)
  changed <- run(x)
  expect_identical(changed$best_params, q$best_params)
  expect_equal(changed$search_history$utility, q$search_history$utility)
  expect_equal(changed$test_summary$value, manual(changed, x))
  expect_equal(changed$test_summary$value, 1 - q$test_summary$value)
  for (arm in c("default", "tuned")) {
    expect_identical(
      changed$test_results[[arm]]$predictions$prediction,
      q$test_results[[arm]]$predictions$prediction
    )
  }
  fitted <- do.call(
    RunKNNPredict,
    c(
      list(
        srt_query = s[, part$test],
        srt_ref = s[, part$train],
        ref_group = "label",
        verbose = FALSE
      ),
      q$best_params
    )
  )
  evaluated <- q$test_results$tuned$predictions
  expect_equal(
    as.character(fitted[[]][evaluated$cell_id, "KNNPredict_classification"]),
    evaluated$prediction
  )
  failed <- run(params = list(distance_metric = c("wrong_distance", "cosine")))
  expect_equal(nrow(failed$search_history), 2)
  expect_false(failed$search_history$status[1] == "success")
  expect_true(nzchar(failed$search_history$error[1]))
  expect_equal(failed$best_params$distance_metric, "cosine")
  no <- run(constraints = list(coverage = c(min = 1.1)))
  expect_equal(no$status, "no_selection")
  expect_null(no$best_params)
  expect_equal(no$test_summary$status, rep("not_run", 2))
  expect_true(all(no$search_history$status == "constrained"))
  expired <- run(budget_s = 0)
  expect_equal(expired$search_history$status, "budget_exhausted")
  empty_report <- benchmark_report_tuning(expired)
  expect_equal(empty_report$tables$missing$rows$status, c("not_run", "not_run"))
  expect_equal(empty_report$completed, 0L)
  expect_true(all(expired$test_summary$status == "not_run"))
  expect_error(run(memory_limit_mb = 1, execution = "in_process"), "isolated")
  chart <- BenchmarkPlot(
    q,
    plot_type = c("search", "stability", "test"),
    combine = FALSE
  )
  expect_equal(names(chart), c("search", "stability", "test"))
  expect_equal(
    ggplot2::ggplot_build(chart$search)$data[[1]]$y,
    q$search_history$validation_score
  )
  expect_equal(
    ggplot2::ggplot_build(chart$test)$data[[1]]$y,
    q$test_summary$value
  )
  expect_equal(
    ggplot2::ggplot_build(chart$stability)$data[[1]]$y,
    q$stability$selection_rate
  )
  expect_equal(
    nrow(ggplot2::ggplot_build(BenchmarkPlot(expired))$data[[1]]),
    1L
  )
  expect_error(BenchmarkPlot(q, metrics = "not_requested"), "tuned metric")
})

test_that("nested splits exclude entire test donors from every validation attempt", {
  withr::local_seed(42)
  ids <- paste0("u", 1:36)
  m <- matrix(
    stats::rpois(40 * 36, 4),
    40,
    dimnames = list(paste0("g", 1:40), ids)
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  s$label <- rep(c("A", "B"), 18)
  s$donor <- rep(LETTERS[1:6], each = 6)
  run <- function(...) {
    TuneBenchmark(
      s,
      "annotation",
      "Majority",
      metric = "accuracy",
      gold_standard = "label",
      parameters = data.frame(ref_assay = c("RNA", "invalid")),
      seed = 4L,
      verbose = FALSE,
      ...
    )
  }
  design <- list(strategy = "kfold", k = 3, group.by = "donor")
  q <- run(
    split = design,
    search = "random",
    nested = TRUE,
    validation_split = list(strategy = "kfold", k = 2)
  )
  expect_identical(q$status, "success")
  expect_equal(nrow(q$search_history), 6)
  expect_equal(nrow(q$validation_results), 12)
  expect_equal(nrow(q$test_summary), 6)
  expect_equal(q$stability$selection_rate, c(1, 0))
  expect_equal(q$best_params, list(ref_assay = "RNA"))
  for (i in 1:3) {
    held <- q$split$group[q$split$role == "test" & q$split$fold == i]
    valid <- q$validation_split[[i]]
    expect_length(intersect(valid$group, held), 0)
    expect_setequal(valid$role, c("train", "validation"))
    for (j in unique(valid$fold)) {
      part <- valid[valid$fold == j, ]
      expect_length(
        intersect(
          part$group[part$role == "train"],
          part$group[part$role == "validation"]
        ),
        0
      )
    }
    expect_equal(q$test_results[[i]]$tuned$summary$accuracy, .5)
  }
  expect_error(
    run(split = design, method_params = list(Majority = list(seed = 3))),
    "seed"
  )
  alias <- run(
    split = list(train = ids[1:24], validation = ids[25:30], test = ids[31:36]),
    method_params = list(majority = list(query_assay = "RNA"))
  )
  expect_equal(alias$best_params$query_assay, "RNA")
  expect_error(
    run(split = design, validation_split = list(test = ids[1:36])),
    "disjoint|overlap|unknown"
  )
  expect_error(
    run(split = list(train = ids[1:6], test = ids[7:36], group.by = "donor")),
    "independent"
  )
  expect_error(
    run(
      split = list(
        train = ids[1:24],
        validation = ids[25:30],
        test = ids[31:36]
      ),
      validation_split = "random"
    ),
    "already"
  )
})

test_that("inner validation keeps outer spatial distance constraints", {
  withr::local_seed(16)
  ids <- paste0("spot", 1:96)
  m <- matrix(
    stats::rpois(20 * 96, 4),
    20,
    dimnames = list(paste0("g", 1:20), ids)
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  s$x <- rep(seq_len(12), 8)
  s$y <- rep(1:8, each = 12)
  s$label <- rep(c("A", "B"), 48)
  outer <- list(
    strategy = "spatial_block",
    block_size = c(4, 2),
    buffer = 1,
    fold = 1
  )
  plan <- function(inner) {
    benchmark_tuning_plan(
      s,
      "spatial_domain",
      "KMeans",
      list(gold_standard = "label"),
      outer,
      inner,
      12L,
      TRUE
    )
  }
  p <- plan(list(strategy = "kfold", k = 2L))
  inner <- p$inner[[1L]]
  for (i in 1:2) {
    f <- inner[inner$fold == i, ]
    xy <- s[[]][f$unit_id, c("x", "y")]
    dist <- as.matrix(stats::dist(xy))
    expect_true(min(dist[f$role == "train", f$role == "test"]) > 1)
  }
  expect_error(
    plan(list(strategy = "spatial_block", k = 2L, buffer = 0)),
    "buffer"
  )
  expect_error(plan("random"), "buffer")
})

test_that("stored feature rankings cannot enter held-out folds or override an explicit size", {
  set.seed(81)
  counts <- matrix(
    stats::rpois(8000, 2),
    100,
    80,
    dimnames = list(paste0("g", 1:100), paste0("c", 1:80))
  )
  cells <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)),
    verbose = FALSE
  )
  cells$lab <- rep(c("A", "B"), each = 40)
  stored <- Seurat::FindVariableFeatures(cells, nfeatures = 30, verbose = FALSE)
  original <- SeuratObject::VariableFeatures(stored)
  train <- c(1:20, 41:60)
  left <- benchmark_split_object(stored, colnames(stored)[train])
  expect_length(SeuratObject::VariableFeatures(left), 0)
  expect_identical(SeuratObject::VariableFeatures(stored), original)
  evaluate <- function(x) {
    TuneBenchmark(
      x,
      "annotation",
      "KNNPredict",
      parameters = list(nfeatures = c(10, 50)),
      metric = "accuracy",
      gold_standard = "lab",
      split = list(strategy = "kfold", k = 2, fold = 2L, replicate_id = 1L),
      seed = 31,
      validation_split = list(strategy = "kfold", k = 2),
      nested = TRUE,
      verbose = FALSE
    )
  }
  clean <- evaluate(cells)
  prior <- evaluate(stored)
  expect_identical(prior$search_history$status, c("success", "success"))
  expect_identical(
    prior$search_history$validation_score,
    clean$search_history$validation_score
  )
  expect_identical(prior$test_summary$value, clean$test_summary$value)
  fit <- function(...) {
    result <- RunKNNPredict(
      srt_query = stored[, -train],
      srt_ref = stored[, train],
      ref_group = "lab",
      feature_source = "ref",
      verbose = FALSE,
      ...
    )
    result@tools$KNNPredict_classification$features
  }
  expect_setequal(fit(), original)
  expect_length(fit(nfeatures = 10L), 10L)
  expect_length(fit(nfeatures = 50L), 50L)
})
