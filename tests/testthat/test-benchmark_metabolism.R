test_that("metabolic activity uses aligned pathway identifiers, contrasts and independent recovery labels", {
  mat <- matrix(
    c(1, 2, 3, 4, 4, 2, 1, 4, 4, 2, 1, 4),
    4,
    dimnames = list(LETTERS[1:4], c("control", "case", "repeat"))
  )
  changes <- matrix(
    c(1, 0, 1, 0),
    4,
    dimnames = list(LETTERS[1:4], "case vs control")
  )
  p <- list(
    scores = mat[4:1, 3:1],
    input_sizes = c(A = 5, B = 5, C = 10, D = 4, E = 6),
    matched_sizes = c(A = 4, B = 5, C = 8, D = 4)
  )
  res <- EvaluateBenchmark(
    p,
    "metabolism",
    mat,
    changed = changes,
    top_k = 2L,
    contrasts = data.frame(case = "case", control = "control"),
    replicate_pairs = data.frame(first = "case", second = "repeat"),
    strata = c(control = "healthy", case = "treated", "repeat" = "treated")
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(res, plot_type = "pathway")),
    "gtable"
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(res, plot_type = "replicates")),
    "gtable"
  )
  for (m in c(
    "sample_spearman",
    "feature_spearman",
    "direction_agreement",
    "replicate_correlation",
    "AUROC",
    "AUPRC",
    "top_k_recovery",
    "change_spearman"
  )) {
    expect_equal(res$summary[[m]], 1)
  }
  expect_equal(res$summary$gene_set_coverage, .8)
  expect_equal(res$summary$gene_coverage, .7)
  expect_equal(nrow(res$artifacts$per_stratum), 2L)
  expect_equal(nrow(res$artifacts$per_feature), 4L)
  expect_equal(nrow(res$artifacts$per_sample), 3L)
  expect_equal(res$metrics, EvaluateBenchmark(res)$metrics)
  expect_equal(res$metrics, EvaluateBenchmark(res, gold_standard = mat)$metrics)
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, scenario = "flux"),
    "flux"
  )
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, scenario = "balance"),
    "balance"
  )
  expect_error(
    EvaluateBenchmark(
      p,
      "metabolism",
      mat,
      replicate_pairs = data.frame(first = "case", second = "case")
    ),
    "pair"
  )
  expect_error(
    EvaluateBenchmark(
      p,
      "metabolism",
      mat,
      contrasts = data.frame(case = "case", control = "missing")
    ),
    "pair"
  )
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, changed = changes),
    "binary"
  )
  expect_error(EvaluateBenchmark(p, "metabolism", mat, top_k = 0), "top_k")
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, feature_map = c(A = "A", B = "A")),
    "one-to-one"
  )
})

test_that("flux, balance and internal residuals have separate meanings and units", {
  mat <- matrix(
    c(-1, 0, 2, 2, 3, 1),
    3,
    dimnames = list(LETTERS[1:3], c("a", "b"))
  )
  p <- list(flux = mat * 2, balance = -mat, residual = mat)
  f <- EvaluateBenchmark(
    p,
    "metabolism",
    mat,
    scenario = "flux",
    baseline = 0,
    top_k = 1L
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(f, plot_type = "flux")),
    "gtable"
  )
  expect_equal(f$summary$feature_pearson, 1)
  expect_equal(f$summary$RMSE, sqrt(mean(mat^2)))
  expect_equal(f$summary$MAE, mean(abs(mat)))
  expect_equal(f$summary$direction_agreement, 1)
  expect_false("constraint_residual" %in% f$metrics$metric)
  b <- EvaluateBenchmark(f, gold_standard = mat, scenario = "balance")
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(b, plot_type = "balance")),
    "gtable"
  )
  expect_equal(b$summary$feature_pearson, -1)
  expect_equal(b$summary$direction_agreement, 0)
  expect_false(any(b$metrics$ranking[
    b$metrics$metric == "constraint_residual"
  ]))
  expect_equal(b$summary$constraint_residual, mean(abs(mat)))
  expect_false(
    "direction_agreement" %in%
      EvaluateBenchmark(mat, "metabolism", mat)$metrics$metric
  )
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, scenario = "activity"),
    "activity"
  )
  expect_error(
    EvaluateBenchmark(p, "metabolism", mat, scenario = "other"),
    "flux"
  )
  expect_error(
    EvaluateBenchmark(
      p,
      "metabolism",
      list(scenario = "activity", flux = mat),
      scenario = "flux"
    ),
    "scenarios"
  )
})

test_that("sample means use cell identity, fractional top-k gives tie credit and comparison scope is explicit", {
  mat <- matrix(
    c(2, 1, 0, 0, 2, 1),
    3,
    dimnames = list(letters[1:3], c("x", "y"))
  )
  counts <- cbind(mat, mat[, 1])
  colnames(counts) <- paste0("cell", 1:3)
  map <- c(cell3 = "x", cell1 = "x", cell2 = "y")
  res <- EvaluateBenchmark(
    counts,
    "metabolism",
    mat,
    sample_map = map,
    top_k = 1
  )
  expect_equal(res$summary$sample_spearman, 1)
  expect_equal(res$summary$n_evaluated, 2)
  expect_equal(res$summary$top_k_recovery, 1)
  counts[,] <- 1
  expect_equal(
    EvaluateBenchmark(
      counts,
      "metabolism",
      mat,
      sample_map = map,
      top_k = 1
    )$summary$top_k_recovery,
    1 / 3
  )
  expect_error(
    EvaluateBenchmark(counts, "metabolism", mat, sample_map = map[-1]),
    "sample_map"
  )
  expect_error(EvaluateBenchmark(counts, "metabolism", mat), "common")
})

test_that("RunMetabolism and RunBenchmark accept fixed local pathways with no database lookup", {
  data(pancreas_sub, package = "scop")
  s <- pancreas_sub[, 1:24]
  features <- rownames(s)[
    Matrix::rowSums(GetAssayData5(s, layer = "counts")) > 5
  ]
  genes <- split(
    features[1:60],
    rep(c("Path-A", "Path-B", "Path-C"), each = 20)
  )
  genes$absent <- c("missing_1", "missing_2")
  set.seed(44)
  original <- .Random.seed
  obj <- RunMetabolism(s, method = "AUCell", gene_sets = genes, verbose = FALSE)
  expect_identical(.Random.seed, original)
  bundle <- GetResult(obj, "metabolism", "AUCell")
  ref <- bundle$scores
  rownames(ref) <- bundle$pathway_ids
  expect_setequal(rownames(ref), names(genes)[1:3])
  a <- RunBenchmark(
    s,
    "metabolism",
    "AUCell",
    gold_standard = ref,
    gene_sets = genes,
    top_k = 1,
    verbose = FALSE
  )
  b <- EvaluateBenchmark(obj, "metabolism", ref, top_k = 1)
  expect_equal(a$summary$gene_set_coverage, 3 / 4)
  expect_equal(a$summary$gene_coverage, 60 / 62)
  expect_equal(a$summary$sample_spearman, 1)
  expect_equal(a$summary$feature_spearman, 1)
  expect_equal(a$summary$top_k_recovery, b$summary$top_k_recovery)
  expect_equal(a$summary$feature_spearman, b$summary$feature_spearman)
  expect_error(
    RunMetabolism(s, gene_sets = list(c("a", "b")), verbose = FALSE),
    "named list"
  )
  expect_error(
    RunMetabolism(s, gene_sets = genes["absent"], verbose = FALSE),
    "No metabolic"
  )
  expect_error(
    RunBenchmark(
      s,
      "metabolism",
      "AUCell",
      scenario = "flux",
      gold_standard = ref
    ),
    "Invalid method"
  )
  expect_error(
    RunBenchmark(
      s,
      "metabolism",
      "scFEA",
      scenario = "activity",
      gold_standard = ref
    ),
    "Invalid method"
  )
})

test_that("metabolic recovery denominators and renewed references are independent of predictions", {
  m <- matrix(
    c(5:1, 2 * (5:1)),
    5,
    dimnames = list(LETTERS[1:5], c("s1", "s2"))
  )
  changed <- 1 * (m >= m[1, col(m)])
  r <- EvaluateBenchmark(
    m,
    "metabolism",
    list(activity = m, changed = changed),
    top_k = 1
  )
  expect_equal(r$summary$AUROC, 1)
  expect_equal(EvaluateBenchmark(r)$metrics, r$metrics)
  expect_equal(
    EvaluateBenchmark(
      r,
      gold_standard = list(activity = m, changed = 1 - changed)
    )$summary$AUROC,
    0
  )
  expect_false(
    "AUROC" %in% EvaluateBenchmark(r, gold_standard = m)$metrics$metric
  )
  expect_error(
    EvaluateBenchmark(r, gold_standard = m, scenario = "flux"),
    "reinterpreted"
  )
  expect_equal(
    EvaluateBenchmark(
      m[-1, ],
      "metabolism",
      m,
      top_k = 1
    )$summary$top_k_recovery,
    0
  )
  missing <- EvaluateBenchmark(
    m[-1, ],
    "metabolism",
    list(activity = m, changed = 1 * (m >= m[2, col(m)])),
    top_k = 1
  )
  expect_equal(missing$summary$top_k_recovery, .5)
  expect_true(is.na(missing$summary$AUROC))
  expect_error(
    EvaluateBenchmark(
      list(flux = m, unit = "mmol/h"),
      "metabolism",
      list(flux = m, unit = "umol/h"),
      scenario = "flux"
    ),
    "units"
  )
  expect_error(
    EvaluateBenchmark(
      list(scores = m, input_sizes = c(A = 2), matched_sizes = c(A = 10)),
      "metabolism",
      m
    ),
    "exceed"
  )
  p <- list(task = "metabolism", scores = m, pathway_ids = rownames(m))
  rownames(p$scores) <- tolower(rownames(m))
  expect_equal(
    EvaluateBenchmark(p, gold_standard = m)$summary$sample_spearman,
    1
  )
})

test_that("metabolic truth copies are withheld and legacy scFEA assays remain evaluable", {
  data(pancreas_sub, package = "scop")
  q <- pancreas_sub[, 1:8]
  m <- matrix(1:24, 3, dimnames = list(LETTERS[1:3], colnames(q)))
  ch <- 1 * (m > 12)
  q$binary <- ch[1, ]
  q$continuous <- m[1, ]
  SeuratObject::Idents(q) <- "binary"
  q[["scFEAflux"]] <- SeuratObject::CreateAssayObject(counts = m)
  expect_equal(
    EvaluateBenchmark(q, "metabolism", m, scenario = "flux")$summary$RMSE,
    0
  )
  testthat::local_mocked_bindings(
    benchmark_execute_method_call = function(fun, args, ...) {
      expect_false(any(c("binary", "continuous") %in% names(args$object[[]])))
      expect_true(all(
        as.character(SeuratObject::Idents(args$object)) == "query"
      ))
      list(status = "success", value = list(activity = m))
    },
    .package = "scop"
  )
  r <- RunBenchmark(
    q,
    "metabolism",
    "AUCell",
    gold_standard = list(activity = m, changed = ch),
    verbose = FALSE
  )
  expect_setequal(r$provenance$withheld, c("binary", "continuous"))
})

test_that("failed scFEA benchmarks leave thread environment settings in place", {
  data(pancreas_sub, package = "scop")
  q <- pancreas_sub[, 1:8]
  m <- matrix(1:24, 3, dimnames = list(LETTERS[1:3], colnames(q)))
  withr::local_envvar(OMP_NUM_THREADS = "7", NUMEXPR_NUM_THREADS = "9")
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) stop("Missing Python dependencies: torch"),
    .package = "scop"
  )
  x <- RunBenchmark(
    q,
    "metabolism",
    "scFEA",
    gold_standard = m,
    scenario = "flux",
    verbose = FALSE
  )
  expect_equal(x$runs$status, "unavailable")
  expect_equal(Sys.getenv("OMP_NUM_THREADS"), "7")
  expect_equal(Sys.getenv("NUMEXPR_NUM_THREADS"), "9")
})
