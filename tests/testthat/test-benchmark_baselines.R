test_that("benchmark controls are discoverable and quality checks cannot enter ranking", {
  baselines <- c(
    annotation = "Majority",
    integration = "Uncorrected",
    spatial_domain = "KMeans",
    deconvolution = "NNLS",
    grn = "Correlation",
    ccc = "ExpressionSupport",
    cnv = "ReferenceState",
    metabolism = "MeanExpression",
    atac = "PeakSupport",
    multiome = "RNAOnly"
  )
  for (task in names(baselines)) {
    expect_true(baselines[[task]] %in% ListMethods(task, TRUE)$method)
  }
  expect_true("Mean" %in% ListMethods("bulk_deconvolution", TRUE)$method)
  expect_true("NNLS" %in% ListMethods("spatial_deconvolution", TRUE)$method)
  expect_false(any(
    tolower(ListMethods(benchmark_only = TRUE)$method) %in%
      c("truth", "oracle", "ideal")
  ))
})

test_that("Majority uses only observed reference classes and breaks ties reproducibly", {
  counts <- matrix(1:24, 3, dimnames = list(LETTERS[1:3], letters[1:8]))
  reference <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(counts[, 1:4], sparse = TRUE)
  )
  reference$label <- factor(c("Y", "X", "Y", "X"), levels = c("Y", "X", "Z"))
  query <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(counts[, 5:8], sparse = TRUE)
  )
  query$truth <- c("X", "Y", "X", "Z")
  fit <- RunBenchmark(
    query,
    "annotation",
    "Majority",
    reference = reference,
    reference_label = "label",
    gold_standard = "truth",
    verbose = FALSE,
    skip_failed = FALSE
  )
  expect_equal(fit$summary$accuracy, .5)
  expect_equal(fit$summary$Brier, .75)
  expect_equal(fit$summary$ECE, 0)
  expect_equal(fit$summary$unseen_recall, 0)
  for (param in list(NULL, "RNA")) {
    explicit <- RunBenchmark(
      query,
      "annotation",
      "Majority",
      reference = reference,
      reference_label = "label",
      gold_standard = "truth",
      query_assay = param,
      method_params = list(Majority = list(ref_assay = "RNA")),
      verbose = FALSE,
      skip_failed = FALSE
    )
    expect_equal(explicit$summary$accuracy, fit$summary$accuracy)
  }
  invalid <- RunBenchmark(
    query,
    "annotation",
    "Majority",
    reference = reference,
    reference_label = "label",
    gold_standard = "truth",
    method_params = list(Majority = list(query_assay = "missing")),
    verbose = FALSE
  )
  expect_identical(invalid$runs$execution_status, "failed")
  expect_match(invalid$runs$error, "query assay")
  expect_equal(fit$summary$mean_confidence, .5)
  expect_equal(fit$metrics, EvaluateBenchmark(fit)$metrics)
  expect_error(
    RunBenchmark(
      query,
      "annotation",
      "Majority",
      gold_standard = "truth",
      verbose = FALSE,
      skip_failed = FALSE
    ),
    "reference"
  )
  expect_error(
    RunBenchmark(
      query,
      "annotation",
      "Majority",
      gold_standard = "truth",
      reference = query,
      reference_label = "truth",
      verbose = FALSE
    ),
    "share"
  )
})

test_that("expression clustering has no access to spatial coordinates or labels", {
  x <- rbind(A = c(11:16, rep(0, 6)), B = c(rep(0, 6), 11:16), C = rep(1, 12))
  colnames(x) <- letters[1:12]
  s <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  s$truth <- rep(c("X", "Y"), each = 6)
  s$x <- seq_len(12)
  s$y <- 12:1
  withr::local_seed(12)
  before <- .Random.seed
  run <- function(q) {
    RunBenchmark(
      q,
      "spatial",
      "KMeans",
      gold_standard = "truth",
      n_clusters = 2L,
      method_params = list(KMeans = list(nfeatures = 2L)),
      execution = "in_process",
      seed = 1L,
      skip_failed = FALSE,
      verbose = FALSE
    )
  }
  result <- run(s)
  expect_identical(before, .Random.seed)
  expect_equal(result$summary$ARI, 1)
  s$x <- 99
  s$truth <- rep(c("X", "Y"), 6L)
  expect_equal(result$predictions$prediction, run(s)$predictions$prediction)
  expect_false("KMeans_cluster" %in% colnames(s[[]]))
})

test_that("Mean and NNLS return cell proportions for independent spots and mixtures", {
  skip_if_not_installed("nnls")
  skip_if_not_installed("SummarizedExperiment")
  m <- rbind(G1 = c(12, 0), G2 = c(0, 12), G3 = c(3, 3))
  colnames(m) <- c("B", "A")
  ref <- m[, c(1, 2, 2, 2)]
  colnames(ref) <- LETTERS[1:4]
  r <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(ref, sparse = TRUE)
  )
  r$label <- c("B", "A", "A", "A")
  truth <- matrix(
    c(1, 0, .25, .75, .5, .5, 0, 1),
    4,
    byrow = TRUE,
    dimnames = list(letters[1:4], c("A", "B"))
  )
  mixtures <- m %*% t(truth[, colnames(m)])
  for (object in list(
    SeuratObject::CreateSeuratObject(
      counts = Matrix::Matrix(mixtures, sparse = TRUE)
    ),
    SummarizedExperiment::SummarizedExperiment(assays = list(counts = mixtures))
  )) {
    fit <- RunBenchmark(
      object,
      "deconvolution",
      c("Mean", "NNLS"),
      gold_standard = truth,
      reference = r,
      reference_label = "label",
      skip_failed = FALSE,
      verbose = FALSE
    )
    expect_equal(
      fit$summary$RMSE,
      c(sqrt(mean((truth[, "A"] - .75)^2)), 0),
      tolerance = 1e-12
    )
    expect_equal(fit$summary$Pearson[2], 1)
    expect_equal(
      fit$metrics,
      EvaluateBenchmark(fit, gold_standard = truth)$metrics
    )
    direct <- RunBenchmark(
      object,
      "deconvolution",
      "NNLS",
      gold_standard = truth,
      sig_matrix = m[3:1, ],
      verbose = FALSE,
      skip_failed = FALSE
    )
    expect_equal(direct$summary$MAE, 0, tolerance = 1e-12)
    with_design <- RunBenchmark(
      object,
      "deconvolution",
      c("Mean", "NNLS"),
      reference = r,
      reference_label = "label",
      gold_standard = truth,
      sig_matrix = m,
      verbose = FALSE,
      skip_failed = FALSE
    )
    expect_equal(
      subset(fit$metrics, category != "efficiency"),
      subset(with_design$metrics, category != "efficiency")
    )
    expect_error(
      RunBenchmark(
        object,
        "deconvolution",
        "NNLS",
        gold_standard = truth,
        sig_matrix = m,
        prediction_scale = "percent",
        verbose = FALSE,
        skip_failed = FALSE
      ),
      "proportion"
    )
    expect_error(
      EvaluateBenchmark(
        fit,
        gold_standard = truth,
        prediction_scale = "percent",
        skip_failed = FALSE
      ),
      "proportion"
    )
    expect_error(
      RunBenchmark(
        object,
        "deconvolution",
        "NNLS",
        gold_standard = truth,
        sig_matrix = m * 0,
        verbose = FALSE,
        skip_failed = FALSE
      ),
      "independent"
    )
  }
})

test_that("Pearson edges and interaction support agree with independent arithmetic", {
  x <- rbind(
    TF = c(1:3, 0, 0, 0),
    B = c(0, 0, 0, 1:3),
    C = c(1, 0, 0, 0, 1, 0),
    D = 3
  )
  colnames(x) <- letters[1:6]
  s <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  s$group <- rep(c("X", "Y"), each = 3)
  space <- expand.grid(
    source = c("TF", "B"),
    target = c("TF", "B", "C", "D"),
    stringsAsFactors = FALSE
  )
  space <- subset(space, source != target)
  expect_warning(
    r <- RunBenchmark(
      s,
      "grn",
      "Correlation",
      gold_standard = space[1, , drop = FALSE],
      candidate_edges = space,
      top_k = 2,
      retain_predictions = TRUE,
      directed = TRUE,
      verbose = FALSE,
      skip_failed = FALSE
    ),
    "Undirected"
  )
  out <- r$artifacts$raw_predictions$Correlation$edges
  expect_equal(nrow(out), 4L)
  expect_false(any(out$regulator == out$target))
  expected <- stats::cor(t(x[1:3, ]))
  expect_equal(
    out$weight,
    as.numeric(expected[cbind(out$regulator, out$target)]),
    tolerance = 1e-12
  )
  expect_warning(
    replayed <- EvaluateBenchmark(r, gold_standard = space[1, , drop = FALSE]),
    "Undirected"
  )
  expect_equal(r$metrics, replayed$metrics)
  expect_error(
    benchmark_grn_candidates(
      list(genes = paste0("g", 1:5000)),
      TRUE,
      10,
      space[1, , drop = FALSE]
    ),
    "too large"
  )
  candidates <- list(regulators = c("TF", "absent"), targets = c("B", "C"))
  a <- RunBenchmark(
    s,
    "grn",
    "Correlation",
    gold_standard = space[2, , drop = FALSE],
    candidate_edges = candidates,
    directed = FALSE,
    retain_predictions = TRUE,
    skip_failed = FALSE,
    verbose = FALSE
  )
  edge_list <- expand.grid(
    source = candidates$targets,
    target = candidates$regulators,
    stringsAsFactors = FALSE
  )
  b <- RunBenchmark(
    s,
    "grn",
    "Correlation",
    gold_standard = space[2, , drop = FALSE],
    candidate_edges = edge_list,
    directed = FALSE,
    retain_predictions = TRUE,
    skip_failed = FALSE,
    verbose = FALSE
  )
  expect_equal(nrow(a$artifacts$raw_predictions$Correlation$edges), 2)
  expect_equal(
    a$artifacts$raw_predictions$Correlation,
    b$artifacts$raw_predictions$Correlation
  )
  expect_equal(a$summary$candidate_coverage, .5)
  expect_equal(
    subset(a$metrics, category != "efficiency"),
    subset(b$metrics, category != "efficiency")
  )
  lr <- data.frame(ligand = c("TF", "C"), receptor = "B")
  ref <- data.frame(sender = "X", receiver = "Y", ligand = "TF", receptor = "B")
  p <- RunBenchmark(
    s,
    "ccc",
    "ExpressionSupport",
    gold_standard = ref,
    lr_pairs = lr,
    group.by = "group",
    min_fraction = .5,
    retain_predictions = TRUE,
    skip_failed = FALSE,
    verbose = FALSE
  )
  expect_equal(p$summary$F1, 1)
  expect_equal(p$metrics, EvaluateBenchmark(p, gold_standard = ref)$metrics)
  table <- p$artifacts$raw_predictions$ExpressionSupport
  expect_equal(table$score[table$native_retained], 2)
  expect_equal(sum(table$native_retained), 1)
  expect_error(
    benchmark_expression_support(s, "group", rbind(lr, lr)),
    "distinct"
  )
})

test_that("reference state excludes training cells and pathway scores retain exact ties", {
  x <- matrix(1:60, nrow = 6, dimnames = list(LETTERS[1:6], letters[1:10]))
  s <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  s$role <- c(rep("train", 2), rep("query", 8))
  labels <- stats::setNames(
    rep(c("diploid", "aneuploid"), each = 5),
    colnames(s)
  )
  a <- RunBenchmark(
    s,
    "cnv",
    "ReferenceState",
    gold_standard = labels,
    reference.by = "role",
    reference = "train",
    skip_failed = FALSE,
    verbose = FALSE
  )
  expect_equal(a$artifacts$excluded_reference_cells, letters[1:2])
  expect_equal(a$summary$accuracy, 3 / 8)
  expect_equal(a$summary$balanced_accuracy, .5)
  expect_equal(a$metrics, EvaluateBenchmark(a, gold_standard = labels)$metrics)
  y <- rbind(left = colMeans(x[1:3, ]), right = colMeans(x[4:6, ]))
  sets <- list(left = c("A", "B", "C", "B"), right = c("D", "E", "F", "G"))
  p <- RunBenchmark(
    s,
    "metabolism",
    "MeanExpression",
    gold_standard = y,
    gene_sets = sets,
    minGSSize = 1,
    skip_failed = FALSE,
    verbose = FALSE
  )
  expect_equal(p$summary$feature_spearman, 1)
  expect_equal(p$summary$sample_spearman, 1)
  expect_equal(p$summary$gene_coverage, 6 / 7)
  expect_equal(p$metrics, EvaluateBenchmark(p, gold_standard = y)$metrics)
})

test_that("accessibility support is restricted to the measured candidate intervals", {
  skip_if_not_installed("Signac")
  skip_if_not_installed("GenomicRanges")
  ranges <- GenomicRanges::GRanges(
    "chr1",
    IRanges::IRanges(c(1, 11, 21), c(10, 20, 30))
  )
  counts <- Matrix::Matrix(
    rbind(c(1, 1, 1), c(1, 1, 0), c(1, 0, 0)),
    sparse = TRUE,
    dimnames = list(
      paste0("chr1-", c(1, 11, 21), "-", c(10, 20, 30)),
      letters[1:3]
    )
  )
  s <- ReadATACData(counts, ranges = ranges, genome = "toy", verbose = FALSE)
  run <- function(cutoff) {
    RunBenchmark(
      s,
      "atac",
      "PeakSupport",
      gold_standard = ranges[1:2],
      min_cells = cutoff,
      skip_failed = FALSE,
      verbose = FALSE
    )
  }
  expect_equal(run(2)$summary$F1, 1)
  alias <- RunBenchmark(
    s,
    "atac",
    "peak_support",
    gold_standard = ranges[1:2],
    min_cells = 2,
    skip_failed = FALSE,
    verbose = FALSE
  )
  expect_equal(alias$summary$method, "PeakSupport")
  expect_equal(alias$summary$F1, 1)
  expect_equal(run(4)$summary$F1, 0)
  expect_equal(run(1)$summary$precision, 2 / 3)
})

test_that("spatial expression ties are stable under unit and feature permutations", {
  u <- c(1, 2, 5, 6, 1, 2, 5, 6)
  v <- u[c(4, 1, 2, 6, 7, 8, 5, 3)]
  m <- rbind(A = u, B = v, C = 7 - u, D = 7 - v)
  colnames(m) <- letters[1:8]
  cluster <- function(m) {
    s <- SeuratObject::CreateSeuratObject(
      counts = Matrix::Matrix(m, sparse = TRUE)
    )
    fit <- benchmark_kmeans(s, 2, nfeatures = 1)
    stats::setNames(fit$KMeans_cluster, colnames(s))[letters[1:8]]
  }
  expect_identical(cluster(m), cluster(m[4:1, c(6:8, 4, 1:3, 5)]))
  expect_equal(length(unique(cluster(m)[u < 3])), 1L)
})

test_that("grouped pathway averages preserve the selected layer and group sizes", {
  x <- rbind(
    L = c(4, 4, 3, 3, 3, 3),
    R = c(1, 1, 2, 2, 2, 2),
    A = c(3, 3, 1, 1, 1, 1),
    B = c(1, 1, 2, 2, 2, 2)
  )
  colnames(x) <- letters[1:6]
  s <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  s$group <- rep(c("X", "Y"), c(2, 4))
  SeuratObject::LayerData(s, layer = "data") <- 10 *
    Matrix::Matrix(x, sparse = TRUE)
  sets <- list(First = c("L", "A"), Second = c("R", "B"))
  truth <- rbind(First = c(X = 3.5, Y = 2), Second = c(X = 1, Y = 2))
  score <- function(layer, method = "MeanExpression") {
    result <- RunBenchmark(
      s,
      "metabolism",
      method,
      gold_standard = truth,
      gene_sets = sets,
      minGSSize = 1,
      group.by = "group",
      layer = layer,
      skip_failed = FALSE,
      verbose = FALSE
    )
    result$artifacts$raw_predictions[[method]]$activity
  }
  expect_equal(as.matrix(score("counts")), truth)
  expect_equal(as.matrix(score("data")), 10 * truth)
  expect_error(score("missing"), "layer")
  expect_error(score("counts", "AUCell"), "21 measured genes")
})
