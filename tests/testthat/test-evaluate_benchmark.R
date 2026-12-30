evaluation_example <- function() {
  withr::local_seed(502)
  x <- matrix(
    rpois(40 * 40, 3),
    40,
    dimnames = list(paste0("g", 1:40), paste0("c", 1:40))
  )
  x[1:10, 1:20] <- x[1:10, 1:20] + 8L
  x[11:20, 21:40] <- x[11:20, 21:40] + 8L
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  object$label <- rep(c("A", "B"), each = 20)
  object$batch <- rep(c("d1", "d2"), 20)
  Seurat::NormalizeData(object, verbose = FALSE)
}

evaluation_compare <- function(original, rescored) {
  first <- original$metrics
  second <- rescored$metrics
  keep <- function(x) {
    x[
      x$category != "efficiency",
      c("method", "metric", "value", "direction", "category")
    ]
  }
  expect_equal(keep(first), keep(second), tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(rescored$provenance$producer, "EvaluateBenchmark")
  expect_true(all(rescored$runs$evaluation_time_s >= 0))
  expect_true(all(rescored$runs$execution_status == "success"))
}

test_that("test labels, copies and active identities are isolated from annotation methods", {
  x <- evaluation_example()
  q <- x[, c(1:6, 21:26)]
  ref <- x[, setdiff(colnames(x), colnames(q))]
  q$duplicate <- factor(q$label)
  SeuratObject::Idents(q) <- "label"
  q$.scop_bench_score <- 300
  original <- q
  fit <- RunCellAnnotation(
    q,
    "knn",
    ref,
    "label",
    features = rownames(x),
    ref_collapsing = FALSE,
    k = 3L,
    verbose = FALSE
  )
  calls <- 0L
  runner <- RunCellAnnotation
  testthat::local_mocked_bindings(
    RunCellAnnotation = function(object, ...) {
      calls <<- calls + 1L
      expect_false(any(
        c("label", "duplicate", ".scop_bench_score") %in% names(object[[]])
      ))
      expect_identical(
        unique(as.character(SeuratObject::Idents(object))),
        "query"
      )
      runner(object, ...)
    },
    .package = "scop"
  )
  b <- RunBenchmark(
    q,
    "annotation",
    "knn",
    reference = ref,
    reference_label = "label",
    gold_standard = "label",
    features = rownames(x),
    k = 3L,
    ref_collapsing = FALSE,
    keep_object = TRUE,
    seed = 42,
    verbose = FALSE
  )
  expect_identical(q, original)
  expect_identical(b$object$label, original$label)
  expect_setequal(
    b$provenance$withheld,
    c("label", "duplicate", ".scop_bench_score")
  )
  expect_identical(b$predictions$prediction, unname(fit$annotation_label))
  expect_identical(b$predictions$score, unname(fit$annotation_score))
  evaluation_compare(
    b,
    EvaluateBenchmark(fit, "annotation", "label", tool_name = "CellAnnotation")
  )
  rerun <- EvaluateBenchmark(unserialize(serialize(b, NULL)))
  evaluation_compare(b, rerun)
  expect_identical(rerun$runs$fit_time_s, b$runs$fit_time_s)
  expect_identical(rerun$runs$effective_seed, 42L)
  expect_identical(calls, 1L)
  expect_error(
    RunBenchmark(
      q,
      "annotation",
      "knn",
      gold_standard = "label",
      reference = q,
      reference_label = "label"
    ),
    "share"
  )
  expect_error(
    RunBenchmark(
      q,
      "annotation",
      "knn",
      gold_standard = "label",
      reference = ref,
      reference_label = "label",
      query_group = "duplicate",
      verbose = FALSE
    ),
    "Test truth"
  )
  expect_error(EvaluateBenchmark(b, "grn"), "conflicts")
})

test_that("full GRN predictions can be re-evaluated at multiple cutoffs without fitting", {
  x <- evaluation_example()[1:8, ]
  gold <- data.frame(source = c("g1", "g1", "g2"), target = c("g2", "g3", "g5"))
  candidates <- expand.grid(
    source = rownames(x),
    target = rownames(x),
    stringsAsFactors = FALSE
  )
  fit <- RunGRN(x, methods = "PPCOR", return_type = "result", verbose = FALSE)
  run <- function(keep) {
    RunBenchmark(
      x,
      "grn",
      "ppcor",
      gold_standard = gold,
      candidate_edges = candidates,
      directed = FALSE,
      top_k = 3L,
      retain_predictions = keep,
      verbose = FALSE
    )
  }
  a <- run(TRUE)
  compact <- run(FALSE)
  testthat::local_mocked_bindings(
    RunGRN = function(...) stop("Unexpected refit"),
    .package = "scop"
  )
  score <- function(x, k) {
    EvaluateBenchmark(
      x,
      task = "grn",
      gold_standard = gold,
      candidate_edges = candidates,
      directed = FALSE,
      top_k = k
    )
  }
  evaluation_compare(a, score(fit, 3L))
  evaluation_compare(a, score(a, 3L))
  expect_identical(score(a, 5L)$artifacts$k_used, 5L)
  expect_identical(score(a, 5L)$runs$fit_time_s, a$runs$fit_time_s)
  expect_identical(
    score(list(A = fit, B = fit), 3L)$summary$method,
    c("A", "B")
  )
  expect_error(score(compact, 3L), "Complete predictions")
  bad <- a
  bad$artifacts$raw_predictions$PPCOR$edges <- head(
    bad$artifacts$raw_predictions$PPCOR$edges,
    1L
  )
  expect_error(score(bad, 5L), "truncated")
  expect_error(score(structure(gold, truncated = TRUE), 5L), "Truncated")
  attr(fit$groups[[1L]]$native$edges, "truncated") <- TRUE
  expect_error(score(fit, 5L), "Truncated")
})

test_that("bulk composition and raw interaction scoring preserve complete inputs", {
  withr::local_seed(123)
  sig <- matrix(
    sample(1:50, 300, replace = TRUE),
    ncol = 3L,
    dimnames = list(paste0("g", 1:100), c("A", "B", "C"))
  )
  truth <- rbind(
    s1 = c(.8, .1, .1),
    s2 = c(.1, .7, .2),
    s3 = c(.25, .25, .5),
    s4 = c(.1, .5, .4)
  )
  colnames(truth) <- colnames(sig)
  object <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = round(10 * sig %*% t(truth)))
  )
  fit <- RunDeconvolution(
    object,
    method = "CIBERSORT",
    sig_matrix = sig,
    backend = "cpp",
    perm = 0L,
    verbose = FALSE
  )
  b <- RunBenchmark(
    object,
    "deconvolution",
    "CIBERSORT",
    gold_standard = truth,
    sig_matrix = sig,
    backend = "cpp",
    perm = 0L,
    verbose = FALSE
  )
  evaluation_compare(b, EvaluateBenchmark(b))
  evaluation_compare(b, EvaluateBenchmark(fit, "deconvolution", truth))
  evaluation_compare(b, EvaluateBenchmark(b, gold_standard = truth))
  evaluation_compare(
    b,
    EvaluateBenchmark(b$artifacts$raw_predictions, "deconvolution", truth)
  )
  for (scale in c("percent", "abundance")) {
    z <- if (scale == "percent") truth * 100 else truth * c(10, 20, 3, 50)
    SummarizedExperiment::colData(object) <- S4Vectors::DataFrame(
      z,
      duplicate = z[, 1],
      normalized = truth[, 2],
      batch = 1:4
    )
    for (labels in list(colnames(z), z)) {
      masked <- RunBenchmark(
        object,
        "deconvolution",
        "CIBERSORT",
        gold_standard = labels,
        sig_matrix = sig,
        truth_scale = scale,
        backend = "cpp",
        perm = 0L,
        verbose = FALSE
      )
      expect_setequal(
        masked$provenance$withheld,
        c(colnames(z), "duplicate", "normalized")
      )
      expect_equal(masked$summary$RMSE, b$summary$RMSE)
    }
  }
  tbl <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    pvalue = c(.02, .08)
  )
  items <- list(One = tbl, Two = tbl[1, , drop = FALSE])
  edges <- EvaluateBenchmark(items, "ccc", tbl, thresh = 0.05)
  evaluation_compare(edges, EvaluateBenchmark(edges, gold_standard = tbl))
  expect_equal(
    EvaluateBenchmark(
      edges,
      gold_standard = tbl,
      thresh = 0.1
    )$summary$n_interactions,
    c(2, 1)
  )
})

test_that("stored spatial domains and embeddings share scoring with fitted results", {
  x <- evaluation_example()
  x$x <- rep(seq_len(8), each = 5)
  x$y <- rep(seq_len(5), 8)
  params <- list(
    SmoothClust = list(
      layer = "counts",
      min_spots = 1L,
      coord.cols = c("x", "y"),
      seed = 22L
    )
  )
  if (requireNamespace("smoothclust", quietly = TRUE)) {
    b <- RunBenchmark(
      x,
      "spatial",
      "SmoothClust",
      gold_standard = "label",
      method_params = params,
      execution = "in_process",
      keep_objects = TRUE,
      verbose = FALSE
    )
    expect_identical(b$runs$status, "success")
    evaluation_compare(b, EvaluateBenchmark(b))
    evaluation_compare(
      b,
      EvaluateBenchmark(b$objects$SmoothClust, "spatial_domain", x$label)
    )
  }
  a <- suppressMessages(RunBenchmark(
    x,
    "integration",
    "Uncorrected",
    batch = "batch",
    celltype = "label",
    nHVF = 25,
    linear_reduction_dims = 6,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction_dims = 2,
    neighbor_k = 5,
    perplexity = 5,
    k_graph = 5,
    retain_predictions = TRUE,
    verbose = FALSE
  ))
  expect_identical(a$runs$status, "success")
  expect_true("label" %in% a$provenance$withheld)
  testthat::local_mocked_bindings(
    RunIntegration = function(...) stop("Unexpected refit"),
    .package = "scop"
  )
  evaluation_compare(a, EvaluateBenchmark(a))
  evaluation_compare(
    a,
    EvaluateBenchmark(
      a$object,
      "integration",
      batch = "batch",
      celltype = "label",
      methods = "Uncorrected",
      perplexity = 5,
      k_graph = 5
    )
  )
  a$object <- NULL
  evaluation_compare(a, EvaluateBenchmark(a))
})

test_that("external values distinguish unscorable predictions and failed evaluations", {
  truth <- c(a = "A", b = "A", c = "B", d = "B")
  a <- EvaluateBenchmark(
    list(
      aligned = rev(truth),
      disjoint = c(x = "A", y = "B"),
      malformed = unname(truth)
    ),
    "annotation",
    truth,
    skip_failed = TRUE
  )
  expect_identical(a$summary$accuracy[1], 1)
  expect_identical(a$runs$execution_status, rep("success", 3))
  expect_identical(a$runs$evaluation_status[2:3], c("unscorable", "failed"))
  expect_true(is.na(a$summary$accuracy[2]) && is.na(a$summary$accuracy[3]))
  expect_true(all(is.na(a$runs$fit_time_s)))
  expect_error(
    EvaluateBenchmark(truth, "annotation", truth, unknown_option = 1),
    "Unsupported"
  )
  expect_error(
    EvaluateBenchmark(list(truth, truth), "annotation", truth),
    "named list"
  )
})

test_that("replayed scores keep candidate spaces, prediction identity and the actual evaluation labels", {
  g <- data.frame(source = rep("A", 5), target = LETTERS[2:6], weight = 5:1)
  gold <- g[c(1, 3), 1:2]
  x <- EvaluateBenchmark(g, "grn", gold, candidate_edges = g[1:3, 1:2])
  y <- EvaluateBenchmark(x, gold_standard = gold)
  expect_equal(EvaluateBenchmark(x)$summary$AUPRC, y$summary$AUPRC)
  changed <- x
  changed$artifacts$evaluation_reference <- NULL
  expect_error(EvaluateBenchmark(changed), "reference is missing or changed")
  expect_equal(y$artifacts$n_universe, 3)
  expect_equal(x$summary$AUPRC, y$summary$AUPRC)
  x$artifacts$candidate_edges <- g[2:3, 1:2]
  expect_error(EvaluateBenchmark(x, gold_standard = gold), "candidate space")
  labels <- c(a = "A", b = "A", c = "B", d = "B")
  fit <- EvaluateBenchmark(
    labels,
    "annotation",
    labels,
    retain_predictions = FALSE
  )
  fit$provenance$withheld <- "truth"
  retry <- EvaluateBenchmark(EvaluateBenchmark(fit))
  expect_identical(retry$provenance$withheld, "truth")
  expect_identical(retry$provenance$fitted_by, "external")
  expect_identical(retry$provenance$solution, fit$provenance$solution)
  changed <- EvaluateBenchmark(fit, gold_standard = c(a = "B", labels[-1]))
  expect_false(identical(changed$provenance$solution, fit$provenance$solution))
  fit$predictions <- fit$predictions[1:2, ]
  expect_error(EvaluateBenchmark(fit), "truncated")
  expect_error(
    EvaluateBenchmark(
      list(cells = names(labels), prediction = rev(labels)),
      "annotation",
      labels
    ),
    "identifiers"
  )
  for (bad in list(
    c(x = "A"),
    unname(labels),
    structure(labels, truncated = TRUE)
  )) {
    both <- EvaluateBenchmark(
      list(invalid = bad, valid = labels),
      "annotation",
      labels,
      skip_failed = TRUE
    )
    again <- EvaluateBenchmark(both, skip_failed = TRUE)
    expect_identical(again$runs$evaluation_status, both$runs$evaluation_status)
    expect_equal(again$summary$accuracy[2], 1)
  }
  expect_error(
    EvaluateBenchmark(
      list(prediction = labels, assigned = TRUE),
      "annotation",
      labels
    ),
    "assignment"
  )
  pred <- matrix(.5, 2, 2, dimnames = list(c("a", "b"), c("X", "Y")))
  dup <- pred
  rownames(dup) <- c("a", "a")
  expect_error(EvaluateBenchmark(dup, "deconvolution", pred), "unique")
  expect_error(EvaluateBenchmark(pred, "deconvolution", dup), "unique")
  ints <- data.frame(sender = "A", receiver = "B", pvalue = .01)
  mixed <- EvaluateBenchmark(
    list(Good = ints, Bad = data.frame(other = 1)),
    "ccc",
    ints,
    skip_failed = TRUE
  )
  expect_identical(mixed$runs$evaluation_status, c("success", "failed"))
  expect_true(is.na(mixed$summary$F1[2]))
  expect_equal(mixed$summary$F1[1], 1)
  expect_identical(names(mixed$artifacts$interaction_sets), "Good")
})

test_that("a missing evaluation range preserves reusable spatial labels", {
  pred <- c(a = NA, b = NA, c = "A", d = "B")
  truth <- c(a = "A", b = "A", c = NA, d = NA)
  fit <- EvaluateBenchmark(pred, "spatial", truth)
  expect_identical(fit$runs$execution_status, "success")
  expect_identical(fit$runs$evaluation_status, "unscorable")
  expect_equal(nrow(fit$predictions), 4)
  expect_identical(
    EvaluateBenchmark(
      fit,
      gold_standard = c(a = "A", b = "B", c = "A", d = "B")
    )$summary$ARI,
    1
  )
  fit$predictions$prediction[3] <- "B"
  expect_error(EvaluateBenchmark(fit), "changed")
})

test_that("integration scores use the current outputs and protect evaluation columns", {
  x <- evaluation_example()
  x$copy <- x$label
  expect_error(
    RunBenchmark(
      x,
      "integration",
      "Uncorrected",
      batch = "copy",
      celltype = "label",
      verbose = FALSE
    ),
    "same metadata"
  )
  m <- matrix(
    seq_len(ncol(x) * 3),
    ncol(x),
    dimnames = list(colnames(x), paste0("UC_", 1:3))
  )
  x[["Uncorrected"]] <- SeuratObject::CreateDimReducObject(
    embeddings = m,
    key = "UC_",
    assay = "RNA"
  )
  x$Uncorrectedpcaclusters <- rep(c("A", "B", "B", "A"), 10)
  fit <- suppressMessages(RunBenchmark(
    x,
    "integration",
    "Uncorrected",
    batch = "batch",
    celltype = "label",
    nHVF = 25,
    linear_reduction_dims = 6,
    linear_reduction_dims_use = 1:5,
    nonlinear_reduction = NULL,
    neighbor_k = 5,
    perplexity = 5,
    k_graph = 5,
    retain_predictions = TRUE,
    verbose = FALSE
  ))
  expect_equal(unname(fit$artifacts$reductions), "Uncorrectedpca")
  expect_equal(
    fit$object@tools$Integration_Uncorrected$outputs$reductions,
    "Uncorrectedpca"
  )
  expect_error(
    EvaluateBenchmark(fit, gold_standard = x$batch, celltype = "label"),
    "Conflicting"
  )
  bad <- m
  bad[1, 1] <- NA
  duplicate <- m
  rownames(duplicate)[2] <- rownames(m)[1]
  r <- EvaluateBenchmark(
    list(ok = m, broken = bad, duplicate = duplicate),
    "integration",
    metadata = x[[]],
    batch = "batch",
    celltype = "label",
    skip_failed = TRUE,
    perplexity = 5,
    k_graph = 5
  )
  expect_identical(r$runs$evaluation_status[2:3], c("failed", "failed"))
  expect_identical(r$provenance$solution, fit$provenance$solution)
  for (entries in list(
    list(small = m[1:25, ], full = m),
    list(full = m, small = m[1:25, ])
  )) {
    evaluated <- EvaluateBenchmark(
      entries,
      "integration",
      metadata = x[[]],
      batch = "batch",
      celltype = "label",
      skip_failed = TRUE,
      perplexity = 5,
      k_graph = 5
    )
    expect_identical(
      evaluated$runs$evaluation_status[evaluated$runs$method == "small"],
      "failed"
    )
    expect_identical(
      EvaluateBenchmark(evaluated, skip_failed = TRUE)$runs$evaluation_status,
      evaluated$runs$evaluation_status
    )
  }
  recovered <- local({
    testthat::local_mocked_bindings(
      collect_integration_metrics = function(...) stop("intentional"),
      .package = "scop"
    )
    expect_warning(
      retry <- EvaluateBenchmark(fit, skip_failed = TRUE),
      "intentional"
    )
    retry
  })
  expect_identical(recovered$runs$evaluation_status, "failed")
  expect_identical(recovered$metrics$raw_value, recovered$metrics$value)
  expect_identical(recovered$metrics$scaled, recovered$metrics$value)
  evaluation_compare(fit, EvaluateBenchmark(recovered))
})

test_that("explicit process limits terminate workers and leave the parent unchanged", {
  skip_if_not_installed("callr")
  skip_if_not_installed("ps")
  x <- evaluation_example()
  opts <- getOption("scop.benchmark.memory_limit_mb")
  run <- function(...) {
    RunBenchmark(
      x,
      "grn",
      "PPCOR",
      gold_standard = data.frame(source = "g1", target = "g2"),
      directed = FALSE,
      verbose = FALSE,
      ...
    )
  }
  expect_error(run(memory_limit_mb = -1), "memory_limit_mb")
  expect_error(run(memory_limit_mb = 1, execution = "in_process"), "isolated")
  failed <- run(memory_limit_mb = 1)
  if (isTRUE(ps::ps_memory_info()[["rss"]] > 0)) {
    expect_identical(failed$runs$reason, "memory_limit")
  } else {
    expect_identical(failed$runs$reason, "memory_unavailable")
    expect_true(is.na(failed$runs$peak_memory_mb))
  }
  expect_true("peak_memory_mb" %in% failed$metrics$metric)
  expect_identical(
    failed$metrics$value[failed$metrics$metric == "peak_memory_mb"],
    failed$runs$peak_memory_mb
  )
  expect_identical(failed$runs$evaluation_status, "not_run")
  expect_identical(failed$runs$execution_status, "failed")
  expect_identical(getOption("scop.benchmark.memory_limit_mb"), opts)
  expect_identical(run(timeout = 0)$runs$execution_status, "timeout")
  x@tools$Other <- list(value = 123)
  expect_error(run(tool_name = "Other", keep_object = TRUE), "another result")
})

test_that("an isolated worker cannot start or continue with an unobservable memory budget", {
  withr::local_options(list(scop.benchmark.memory_limit_mb = 1))
  monitor <- function(samples, serializing = FALSE) {
    directory <- withr::local_tempdir()
    file <- function(name) file.path(directory, name)
    file.create(file("ready"))
    killed <- FALSE
    sample <- 0L
    process <- list(
      is_alive = function() !killed,
      get_pid = function() 1L,
      wait = function(timeout) NULL
    )
    testthat::local_mocked_bindings(
      benchmark_process_tree_rss = function(pid) {
        sample <<- sample + 1L
        if (serializing && sample == 2L) {
          file.create(file("done"))
        }
        if (sample > length(samples)) {
          stop("Worker continued beyond budget")
        }
        samples[[sample]]
      },
      benchmark_kill_process_tree = function(process) killed <<- TRUE,
      .package = "scop"
    )
    result <- benchmark_monitor_child(
      process,
      file("ready"),
      file("go"),
      file("done"),
      file("result"),
      file("err"),
      file("out"),
      30,
      0.05
    )
    expect_true(killed)
    expect_identical(result$status, "failed")
    expect_identical(file.exists(file("go")), length(samples) > 1L)
    result
  }
  expect_identical(monitor(2 * 1024^2)$reason, "memory_limit")
  expect_identical(monitor(c(1000, 2 * 1024^2))$reason, "memory_limit")
  for (reading in c(0, -1, NA_real_, Inf)) {
    bad <- monitor(reading)
    expect_identical(bad$reason, "memory_unavailable")
    expect_true(is.na(bad$peak))
    expect_identical(monitor(c(1000, reading))$reason, "memory_unavailable")
    expect_identical(
      monitor(c(1000, reading), serializing = TRUE)$reason,
      "memory_unavailable"
    )
  }
})

test_that("composition references are replayed in the original units and checked before use", {
  x <- matrix(c(.2, .9, .8, .1), 2, dimnames = list(c("a", "b"), c("A", "B")))
  for (scale in c("proportion", "percent", "abundance")) {
    truth <- x * switch(scale, percent = 100, abundance = c(52, 17), 1)
    b <- EvaluateBenchmark(x, "deconvolution", truth, truth_scale = scale)
    replay <- EvaluateBenchmark(unserialize(serialize(b, NULL)))
    expect_identical(replay$parameters$truth_scale, scale)
    expect_identical(replay$artifacts$evaluation_reference, truth)
    expect_equal(EvaluateBenchmark(replay)$metrics, b$metrics)
    b$artifacts$evaluation_reference <- truth[2:1, ]
    expect_error(EvaluateBenchmark(b), "reference is missing or changed")
    expect_equal(
      EvaluateBenchmark(b, gold_standard = truth)$metrics,
      replay$metrics
    )
  }
  lean <- EvaluateBenchmark(x, "deconvolution", x, retain_predictions = FALSE)
  expect_null(lean$artifacts$evaluation_reference)
  expect_null(lean$provenance$evaluation_policy$evaluation_reference_hash)
  expect_error(EvaluateBenchmark(lean), "Complete predictions")
})

test_that("coordinate-based evidence is replayed without converting the original starts twice", {
  bed <- data.frame(
    cell = "a",
    chr = "chr1",
    start = c(0, 5),
    end = c(5, 10),
    state = c("gain", "loss")
  )
  pred <- transform(bed, start = c(0, 4), end = c(4, 10))
  for (task in c("cnv", "atac")) {
    b <- if (task == "cnv") {
      EvaluateBenchmark(
        list(segments = pred),
        task,
        list(segments = bed),
        genome = "hg38",
        coordinate_system = "0-based-half-open"
      )
    } else {
      EvaluateBenchmark(
        pred,
        task,
        bed,
        scenario = "peak_calling",
        genome = "hg38",
        coordinate_system = "0-based-half-open"
      )
    }
    z <- EvaluateBenchmark(EvaluateBenchmark(b))
    expect_identical(z$artifacts$intervals, b$artifacts$intervals)
    expect_equal(z$metrics, b$metrics)
    expect_error(EvaluateBenchmark(b, genome = "mm10"), "recorded genome")
    expect_error(
      EvaluateBenchmark(b, coordinate_system = "1-based-closed"),
      "recorded coordinate"
    )
    b$artifacts$evaluation_reference <- NULL
    expect_error(EvaluateBenchmark(b), "reference is missing or changed")
  }
})

test_that("an isolated result must be complete and the worker must exit cleanly", {
  withr::local_options(list(scop.benchmark.memory_limit_mb = 8))
  monitor <- function(
    published = TRUE,
    exit = 0L,
    last = 0,
    released = FALSE,
    lag = 0
  ) {
    path <- withr::local_tempdir()
    file <- function(name) file.path(path, name)
    file.create(file("ready"))
    alive <- TRUE
    killed <- FALSE
    process <- list(
      is_alive = function() alive,
      get_pid = function() 1L,
      get_exit_status = function() exit,
      wait = function(timeout) {
        if (file.exists(file("result")) && !is.null(exit) && timeout >= lag) {
          alive <<- FALSE
        }
      }
    )
    testthat::local_mocked_bindings(
      benchmark_worker_released_memory = function(pid) released,
      benchmark_process_tree_rss = function(pid) {
        if (!file.exists(file("go"))) {
          return(1024)
        }
        if (published) {
          benchmark_save_child_result(
            list(ok = TRUE),
            file("done"),
            file("result")
          )
        } else {
          file.create(file("done"), file("result.partial"))
        }
        last
      },
      benchmark_kill_process_tree = function(process) {
        killed <<- TRUE
        alive <<- FALSE
      },
      .package = "scop"
    )
    result <- benchmark_monitor_child(
      process,
      file("ready"),
      file("go"),
      file("done"),
      file("result"),
      file("err"),
      file("out"),
      5,
      0.01
    )
    if (published) {
      expect_identical(readRDS(file("result")), list(ok = TRUE))
      expect_false(file.exists(file("result.partial")))
    }
    expect_identical(
      killed,
      is.null(exit) ||
        !published ||
        isTRUE(last > 8 * 1024^2) ||
        (!released && lag > 100)
    )
    result
  }
  for (last in c(0, NA_real_)) {
    result <- monitor(last = last)
    expect_identical(result$status, "success")
    expect_identical(result$peak, 1024)
    expect_identical(monitor(exit = 1L, last = last)$reason, "process_error")
    expect_identical(
      monitor(exit = NULL, last = last)$reason,
      "memory_unavailable"
    )
    expect_identical(
      monitor(published = FALSE, last = last)$reason,
      "memory_unavailable"
    )
  }
  expect_identical(monitor(last = 9 * 1024^2)$reason, "memory_limit")
  expect_identical(monitor(lag = 500)$reason, "memory_unavailable")
  expect_identical(monitor(lag = 500, released = TRUE)$status, "success")
  expect_identical(
    monitor(lag = 500, released = TRUE, exit = 1L)$reason,
    "process_error"
  )
  expect_identical(
    monitor(lag = 500, released = TRUE, published = FALSE)$reason,
    "memory_unavailable"
  )
  expect_identical(
    monitor(lag = 500, released = TRUE, exit = NULL)$reason,
    "memory_unavailable"
  )
  expect_false(benchmark_worker_released_memory(Sys.getpid()))
})

test_that("missing workers and inaccessible workers have different exit evidence", {
  skip_if_not_installed("ps")
  signal <- function(type) {
    testthat::local_mocked_bindings(
      ps_handle = function(...) {
        condition <- simpleError(type)
        class(condition) <- c(type, class(condition))
        stop(condition)
      },
      .package = "ps"
    )
    benchmark_worker_released_memory(42L)
  }
  expect_true(signal("no_such_process"))
  expect_false(signal("access_denied"))
  expect_false(signal("unknown_error"))
  testthat::local_mocked_bindings(
    is_windows = function() TRUE,
    .package = "scop"
  )
  testthat::local_mocked_bindings(
    ps_status = function(...) "running",
    ps_memory_info = function(...) c(rss = 0, vms = 0),
    .package = "ps"
  )
  expect_false(benchmark_worker_released_memory(Sys.getpid()))
})
