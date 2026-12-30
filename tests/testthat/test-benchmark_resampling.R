test_that("grouped folds preserve independent units, balance strata and replay from the saved table", {
  withr::local_seed(8)
  ids <- paste0("cell", seq_len(36))
  expr <- matrix(
    stats::rpois(40 * 36, 2),
    40,
    dimnames = list(paste0("g", 1:40), ids)
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(expr, sparse = TRUE))
  s$donor <- rep(paste0("d", 1:6), each = 6)
  s$label <- rep(c("X", "Y", "Z"), 12)
  s$batch <- rep(c("a", "b"), 18)
  s$sample_id <- rep(1:9, each = 4)
  args <- list(gold_standard = "label")
  make <- function(split, x = s, seed = 18) {
    benchmark_make_splits(x, "annotation", args, split, seed)
  }
  rng <- .Random.seed
  folds <- list(
    strategy = "repeated_kfold",
    k = 3L,
    repeats = 2L,
    strata = "label",
    group.by = "donor"
  )
  a <- make(folds)
  expect_identical(.Random.seed, rng)
  expect_identical(a, make(folds, s[, rev(ids)]))
  expect_identical(a, make(a))
  selected <- a[a$fold == 2L & a$replicate_id == 2L, ]
  rownames(selected) <- NULL
  expect_identical(selected, make(c(folds, list(fold = 2L, replicate_id = 2L))))
  expect_identical(
    selected,
    make(list(assignments = a, fold = "2", replicate_id = "2"))
  )
  expect_equal(nrow(make(c(folds, list(replicate_id = 2L)))), 108L)
  expect_error(make(c(folds, list(replicate_id = c(2L, 2L)))), "replicate_id")
  expect_error(make(c(folds, list(fold = 0L))), "fold")
  expect_error(make(c(folds, list(replicate_id = TRUE))), "replicate_id")
  partial <- a[a$fold != 3L | a$replicate_id != 1L, ]
  expect_error(
    make(list(assignments = partial, replicate_id = 1:2, fold = 1:3)),
    "incomplete"
  )
  backup <- a[, c("unit_id", "role", "group", "fold", "replicate_id")]
  backup$fold_seed_backup <- 999L
  expect_identical(a, make(backup[nrow(backup):1, ]))
  one <- backup[backup$replicate_id == 1L, ]
  one$replicate_id_backup <- "x"
  one$replicate_id <- NULL
  expect_identical(make(one), a[a$replicate_id == 1L, ])
  expect_false(identical(a$role, make(folds, seed = 31)$role))
  expect_equal(nrow(a), 216)
  expect_equal(as.numeric(table(a$unit_id[a$role == "test"])), rep(2, 36))
  for (i in benchmark_split_rows(a)) {
    part <- a[i, ]
    expect_equal(length(unique(part$group[part$role == "test"])), 2)
    expect_false(anyDuplicated(unique(part[c("group", "role")])$group) > 0)
  }
  for (unit in c("batch", "donor", "sample")) {
    p <- make(paste0("leave_one_", unit, "_out"))
    expected <- s[[]][[if (unit == "sample") "sample_id" else unit]]
    expect_equal(length(unique(p$fold)), length(unique(expected)))
    expect_equal(
      nrow(unique(p[p$role == "test", c("group", "fold")])),
      length(unique(expected))
    )
  }
  v <- make(list(strategy = "stratified", test_fraction = .25))
  expect_equal(
    as.numeric(table(s[[]][v$unit_id[v$role == "test"], "label"])),
    rep(3, 3)
  )
  expect_equal(sum(make("random")$role == "test"), 7)
  expect_error(make(list(strategy = "kfold", k = 7, group.by = "donor")), "k")
  expect_error(
    make(list(strategy = "kfold", k = 3, repeats = .Machine$integer.max)),
    "too large"
  )
  expect_error(
    make(list(strategy = "random", test_fraction = 1)),
    "test_fraction"
  )
  expect_error(make(list(strategy = "random", test = ids[1])), "custom")
  expect_error(make(list(strategy = "random", buffer = 1)), "Spatial")
  expect_error(make(list(test = ids[1:4], validation = ids[4:6])), "disjoint")
  expect_error(make(list(test = ids[1:3], group.by = "donor")), "overlap")
  expect_error(make(list(assignments = a, group.by = "batch")), "disagree")
  bad <- a
  bad$role[1] <- if (bad$role[1] == "test") "train" else "test"
  expect_error(make(bad), "overlap")
  expect_error(make(a[-1, ]), "one assignment")
  a$fold_seed[1] <- 20L
  expect_error(make(a), "fold_seed")
})

test_that("each annotation fold matches a direct fit and is independent from its test labels", {
  withr::local_seed(42)
  ids <- paste0("u", 1:48)
  m <- matrix(
    stats::rpois(60 * 48, 3),
    60,
    dimnames = list(paste0("g", 1:60), ids)
  )
  m[1:6, 1:24] <- 21
  m[7:12, 25:48] <- 21
  s <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE)),
    verbose = FALSE
  )
  s$label <- rep(c("T", "B"), each = 24)
  s$donor <- rep(LETTERS[1:3], 16)
  s$label[1:3] <- "new"
  params <- list(KNNPredict = list(features = rownames(m)[1:24], k = 3L))
  fit <- function(object, split, ...) {
    RunBenchmark(
      object,
      "annotation",
      c("Majority", "KNNPredict"),
      gold_standard = "label",
      split = split,
      seed = 4L,
      method_params = params,
      skip_failed = FALSE,
      verbose = FALSE,
      ...
    )
  }
  before <- .Random.seed
  r <- fit(s, "leave_one_donor_out")
  expect_identical(.Random.seed, before)
  expect_s3_class(r, "benchmark_collection")
  expect_equal(r$folds$n_test, rep(16, 3))
  expect_equal(length(r$results), 3)
  expect_equal(nrow(r$predictions), 96)
  expect_equal(length(unique(r$metrics_long$fold)), 3)
  for (i in 1:3) {
    part <- r$split[r$split$fold == i, ]
    train <- part$unit_id[part$role == "train"]
    test <- part$unit_id[part$role == "test"]
    pred <- r$predictions[r$predictions$fold == i, ]
    expect_equal(as.numeric(table(pred$cell_id, pred$method)), rep(1, 32))
    expect_setequal(pred$cell_id, test)
    y <- RunBenchmark(
      s[, test],
      "annotation",
      c("Majority", "KNNPredict"),
      reference = s[, train],
      reference_label = "label",
      gold_standard = "label",
      method_params = params,
      seed = part$fold_seed[1],
      verbose = FALSE,
      skip_failed = FALSE
    )
    expect_equal(r$results[[i]]$predictions, y$predictions)
    automated <- r$results[[i]]$metrics
    expect_equal(
      automated[names(automated) != "value"],
      y$metrics[names(y$metrics) != "value"]
    )
    scientific <- automated$category != "efficiency"
    expect_equal(automated$value[scientific], y$metrics$value[scientific])
    expect_true(all(automated$value[automated$metric == "runtime_s"] >= 0))
    rownames(part) <- NULL
    expect_identical(r$results[[i]]$artifacts$resampling, part)
  }
  fold <- r$split[r$split$fold == 2, ]
  x <- fit(s, fold)
  expect_equal(x$results[[1]]$predictions, r$results[[2]]$predictions)
  expect_identical(
    x$results[[1]]$provenance$resampling$partition_hash,
    r$results[[2]]$provenance$resampling$partition_hash
  )
  f <- x$results[[1]]
  expect_identical(
    EvaluateBenchmark(f)$provenance$resampling,
    f$provenance$resampling
  )
  expect_identical(
    EvaluateBenchmark(f)$artifacts$resampling,
    f$artifacts$resampling
  )
  f$artifacts$resampling$role[1] <- "changed"
  expect_error(EvaluateBenchmark(f), "resampling")
  f <- x$results[[1]]
  f$provenance$resampling$fold <- "changed"
  expect_error(EvaluateBenchmark(f), "resampling")
  expect_error(
    fit(list(left = s, right = s), "leave_one_dataset_out"),
    "Duplicated"
  )
  single <- s
  single$label[1] <- "donor"
  one <- RunBenchmark(
    single,
    "annotation",
    "Majority",
    gold_standard = "label",
    split = list(test = ids[1]),
    verbose = FALSE
  )
  expect_identical(one$predictions$gold_standard, "donor")
  v <- list(train = ids[7:48], validation = ids[4:6], test = ids[1:3])
  a <- fit(s, v)
  expect_equal(a$folds$unseen_classes[[1]], "new")
  expect_equal(a$folds$n_validation, 3L)
  expect_equal(a$results[[1]]$summary$unseen_recall, c(0, 0))
  s$label[1:6] <- "changed"
  b <- fit(s, v)
  expect_equal(a$predictions$prediction, b$predictions$prediction)
  expect_equal(a$predictions$score, b$predictions$score)
  expect_error(fit(s, v, reference = s), "one annotated")
  samples <- benchmark_sample_table(
    ids,
    role = c(rep("test", 3), rep("validation", 3), rep("train", 42))
  )
  metadata <- list(
    dataset_id = "local",
    dataset_version = "1",
    species = "Homo_sapiens",
    tissue = "test",
    technology = "RNA",
    modality = "scRNA",
    reference_genome = "hg38",
    input_description = "integer counts",
    ground_truth = "known",
    split_definition = "fixed",
    evaluation_scope = "transfer",
    source = "local",
    license = "private",
    citation = "local",
    independence = "separate",
    limitations = "small"
  )
  d <- benchmark_annotation_data(
    s,
    stats::setNames(s$label, ids),
    samples,
    metadata
  )
  d$task <- "annotation"
  d <- benchmark_prepare_data(d)
  expect_error(
    RunBenchmark(
      d,
      methods = "Majority",
      reference = d$object,
      split = "kfold"
    ),
    "fixed training"
  )
  expect_error(
    RunBenchmark(
      d,
      methods = "Majority",
      reference_label = "changed",
      split = "kfold"
    ),
    "fixed training"
  )
  outer <- RunBenchmark(
    d,
    methods = "Majority",
    split = list(strategy = "kfold", k = 2),
    verbose = FALSE
  )
  expect_setequal(outer$split$unit_id, ids[7:48])
  expect_true(all(
    c("donor_id", "sample_id", "batch") %in%
      names(outer$results[[1]]$artifacts$dataset$samples)
  ))
  z <- fit(list(left = s[, 1:24], right = s[, 25:48]), "leave_one_dataset_out")
  expect_equal(z$folds$n_test, c(24, 24))
  expect_equal(
    unlist(z$folds$held_out_units, use.names = FALSE),
    c("left", "right")
  )
})

test_that("spatial buffers and independent TF evidence are applied before fitting", {
  withr::local_seed(51)
  counts <- matrix(
    stats::rpois(30 * 72, 2),
    30,
    dimnames = list(paste0("g", 1:30), paste0("c", 1:72))
  )
  x <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)),
    verbose = FALSE
  )
  x$x <- rep(1:6, 12)
  x$y <- rep(1:12, each = 6)
  x$domain <- rep(c("a", "b"), each = 36)
  s <- list(strategy = "spatial_block", block_size = c(3, 12), buffer = 1)
  r <- RunBenchmark(
    x,
    "spatial",
    "KMeans",
    gold_standard = "domain",
    split = s,
    seed = 12L,
    verbose = FALSE,
    skip_failed = FALSE
  )
  expect_equal(r$folds$n_excluded, c(12, 12))
  expect_equal(r$folds$n_train, c(24, 24))
  for (i in 1:2) {
    part <- r$split[r$split$fold == i, ]
    coord <- x[[]][part$unit_id, "x"]
    expect_true(
      min(abs(outer(
        coord[part$role == "test"],
        coord[part$role == "train"],
        "-"
      ))) >
        1
    )
  }
  expect_error(
    RunBenchmark(
      x,
      "spatial",
      "KMeans",
      gold_standard = "domain",
      split = list(strategy = "spatial_block", block_size = 1, group.by = "x")
    ),
    "either"
  )
  single <- RunBenchmark(
    x,
    "spatial_domain",
    "KMeans",
    n_clusters = 2,
    gold_standard = "domain",
    split = list(strategy = "spatial_block", block_size = c(6, 6)),
    seed = 2,
    verbose = FALSE,
    skip_failed = FALSE
  )
  expect_equal(single$folds$n_test, c(36L, 36L))
  expect_equal(
    EvaluateBenchmark(single$results[[1]])$metrics,
    single$results[[1]]$metrics
  )
  edges <- data.frame(source = paste0("g", 1:8), target = paste0("g", 11:18))
  candidate <- list(regulators = edges$source, targets = edges$target)
  run <- function(candidates = candidate, ...) {
    suppressWarnings(RunBenchmark(
      x,
      "grn",
      "Correlation",
      gold_standard = edges,
      candidate_edges = candidates,
      top_k = 4L,
      directed = TRUE,
      split = list(strategy = "held_out_tf", k = 2L),
      verbose = FALSE,
      skip_failed = FALSE,
      ...
    ))
  }
  g <- run()
  expect_equal(g$folds$n_test, c(4, 4))
  expect_equal(g$folds$scope, rep("held_out_regulator_evidence", 2L))
  f <- g$results[[1L]]
  held <- f$artifacts$resampling
  ref <- edges[
    edges$source %in% held$unit_id[held$role == "test"],
    ,
    drop = FALSE
  ]
  expect_error(
    EvaluateBenchmark(f, gold_standard = ref, prior_edges = edges),
    "prior"
  )
  expect_error(
    EvaluateBenchmark(f, gold_standard = edges, candidate_edges = candidate),
    "held-out"
  )
  expect_identical(
    suppressWarnings(EvaluateBenchmark(
      f,
      gold_standard = ref
    ))$provenance$resampling,
    f$provenance$resampling
  )
  expect_error(run(NULL), "independently")
  expect_error(run(prior_edges = edges), "prior")
})

test_that("pre- and post-scoring aggregation align held-out samples and wrapped profiles", {
  withr::local_seed(584)
  ids <- sprintf("c%02d", 1:16)
  m <- matrix(
    stats::rpois(20 * 16, 5),
    20,
    dimnames = list(paste0("G", 1:20), ids)
  )
  s <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m, sparse = TRUE))
  s$donor <- rep(letters[1:4], each = 4)
  genes <- list(alpha = rownames(m)[1:6], beta = rownames(m)[7:12])
  truth <- sapply(unique(s$donor), function(d) {
    vapply(genes, function(g) mean(m[g, s$donor == d]), numeric(1))
  })
  run <- function(y, split = list(strategy = "kfold", k = 2), ...) {
    RunBenchmark(
      s,
      "metabolism",
      "MeanExpression",
      gold_standard = y,
      gene_sets = genes,
      minGSSize = 1L,
      verbose = FALSE,
      skip_failed = FALSE,
      split = split,
      ...
    )
  }
  a <- run(truth, group.by = "donor")
  b <- run(list(activity = truth), sample_map = "donor")
  nested <- run(
    truth,
    method_params = list(MeanExpression = list(group.by = "donor"))
  )
  expect_identical(nested$split, a$split)
  expect_identical(nested$predictions, a$predictions)
  s$other <- rep(letters[1:4], 4)
  expect_error(
    run(
      truth,
      group.by = "donor",
      method_params = list(MeanExpression = list(group.by = "other"))
    ),
    "same grouping"
  )
  expect_identical(a$split, b$split)
  expect_error(
    EvaluateBenchmark(a$results[[1]], gold_standard = truth),
    "held-out profiles"
  )
  expect_error(
    EvaluateBenchmark(b$results[[1]], gold_standard = list(scores = truth)),
    "held-out profiles"
  )
  for (f in a$results) {
    y <- truth[, f$provenance$resampling$scored_units, drop = FALSE]
    expect_equal(EvaluateBenchmark(f, gold_standard = y)$metrics, f$metrics)
  }
  for (f in c(a$results, b$results)) {
    expect_equal(f$summary$feature_spearman, 1)
    expect_equal(f$summary$n_expected, 2)
    expect_equal(f$summary$sample_coverage, 1)
  }
  expect_error(run(truth, list(test = ids[1:3]), group.by = "donor"), "overlap")
})
