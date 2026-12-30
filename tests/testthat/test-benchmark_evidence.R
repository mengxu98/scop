test_that("probability calibration evaluates full class distributions before rejection", {
  y <- c(a = "A", b = "B", c = "C", d = "A")
  p <- rbind(
    a = c(A = .8, B = .2),
    b = c(A = .25, B = .75),
    c = c(A = .4, B = .6),
    d = c(A = .2, B = .8)
  )
  x <- list(
    cells = letters[1:4],
    prediction = c("A", "B", "unknown", "B"),
    assigned = c(TRUE, TRUE, FALSE, TRUE),
    probabilities = p
  )
  evaluate <- function(v) {
    EvaluateBenchmark(
      v,
      "annotation",
      y,
      known_classes = c("A", "B"),
      calibration_bins = 5
    )
  }
  out <- evaluate(x)
  expect_equal(out$summary$Brier, mean(c(.08, .125, 1.52, 1.28)))
  expect_equal(out$summary$ECE, .2375)
  expect_equal(sum(out$artifacts$calibration$n), 4)
  expect_equal(out$summary$open_set_accuracy, .75)
  expect_equal(out$summary$unseen_precision, 1)
  expect_equal(out$summary$unseen_recall, 1)
  expect_equal(EvaluateBenchmark(out)$summary$Brier, out$summary$Brier)
  x$probabilities <- p[4:1, 2:1]
  expect_equal(evaluate(x)$summary$Brier, out$summary$Brier)
  x$score_type <- "similarity"
  expect_error(evaluate(x), "similarity")
  x$probabilities <- NULL
  expect_true(is.na(evaluate(x)$summary$Brier))
  x$score_type <- "probability"
  x$probabilities <- p * 2
  expect_error(evaluate(x), "probabilities")
  x$probabilities <- p[c(1, 1, 2, 3), ]
  expect_error(evaluate(x), "unique")
  missing <- evaluate(c(a = "A", b = "B", d = "A"))
  expect_equal(missing$summary$unseen_recall, 0)
})

test_that("shared geometry separates slices, boundaries, holes and replicate stability", {
  ids <- paste0("s", 1:12)
  coords <- cbind(x = rep(1:6, 2), y = 0)
  rownames(coords) <- ids
  label <- function(x) stats::setNames(x, ids)
  y <- label(rep(c("L", "R"), each = 3, times = 2))
  p <- label(rep(c(1, 1, 1, 1, 2, 2), 2))
  spatial <- list(
    coordinates = coords,
    slice = label(rep(c("S1", "S2"), each = 6)),
    radius = 1.1,
    unit = "um",
    resolution = 1,
    boundary_tolerance = 1,
    alignment = label(rep(letters[1:6], 2)),
    edge_type = label(rep(
      c("edge", "inside", "hole", "inside", "inside", "edge"),
      2
    ))
  )
  r <- EvaluateBenchmark(
    p,
    "spatial",
    y,
    spatial = spatial,
    replicates = list(Prediction = list(other = p))
  )
  boundary <- BenchmarkPlot(r, plot_type = "boundary")
  expect_match(boundary$labels$subtitle, "tolerance")
  expect_equal(sum(boundary$data$status == "Both"), 0)
  expect_equal(sum(boundary$data$status == "Prediction only"), 2)
  expect_equal(
    BenchmarkPlot(r, plot_type = "fragmentation")$data$outside,
    rep(0, 4)
  )
  expect_equal(nrow(r$artifacts$boundaries), 10L)
  expect_true("hole" %in% r$artifacts$boundaries$region_a)
  expect_equal(r$summary$boundary_F1, 0)
  expect_equal(r$summary$tolerant_boundary_F1, 1)
  expect_equal(r$summary$replicate_stability, 1)
  expect_equal(r$summary$slice_consistency, 1)
  expect_equal(r$summary$continuity, 1)
  expect_equal(r$summary$same_domain_fraction, .8)
  expect_equal(EvaluateBenchmark(r)$summary, r$summary)
  r$artifacts$spatial_graph$edges$i[1] <- 4L
  expect_error(BenchmarkPlot(r, plot_type = "boundary"), "geometry")
  expect_error(EvaluateBenchmark(r), "geometry")
  a <- diag(12)
  a[cbind(1:11, 2:12)] <- 1
  dimnames(a) <- list(ids, ids)
  spatial$radius <- NULL
  spatial$adjacency <- a
  expect_error(
    EvaluateBenchmark(y, "spatial", y, spatial = spatial),
    "different slices"
  )
  spatial$adjacency[6, 7] <- 0
  ideal <- EvaluateBenchmark(y, "spatial", y, spatial = spatial)
  expect_equal(ideal$summary$boundary_F1, 1)
  expect_equal(ideal$summary$n_components, 4)
  fragmented <- EvaluateBenchmark(
    label(rep(c("A", "B"), 6)),
    "spatial",
    y,
    spatial = spatial
  )
  expect_equal(fragmented$summary$fragmentation, 1)
  expect_equal(fragmented$summary$n_components, 12)
})

test_that("integration measures local and expression preservation separately from trajectory coverage", {
  withr::local_seed(45)
  ids <- paste0("c", 1:80)
  x <- matrix(rnorm(800), 80, dimnames = list(ids, paste0("f", 1:10)))
  meta <- data.frame(
    batch = rep(1:2, each = 40),
    type = rep(1:4, each = 20),
    row.names = ids
  )
  trajectory <- stats::setNames(seq_along(ids), ids)
  g <- matrix(0, 80, 80, dimnames = list(ids, ids))
  g[cbind(1:79, 2:80)] <- 1
  g <- g + t(g)
  shuffled <- x[sample(1:80), ]
  rownames(shuffled) <- ids
  fit <- function(z) {
    EvaluateBenchmark(
      z,
      "integration",
      batch = "batch",
      celltype = "type",
      metadata = meta,
      original = x,
      hvg_n = 4,
      trajectory = trajectory,
      k_graph = 6,
      perplexity = 5
    )
  }
  r <- fit(list(
    origin = list(feature = x),
    shuffled = list(feature = shuffled),
    network = list(graph = g)
  ))
  lisi <- BenchmarkPlot(
    r,
    plot_type = "lisi",
    methods = "origin",
    metrics = "cLISI"
  )
  expect_equal(unique(lisi$data$index), "Cell type LISI")
  expect_equal(lisi$data$LISI, r$artifacts$lisi_scores$origin[, 2])
  expect_error(
    BenchmarkPlot(r, plot_type = "lisi", metrics = "bio"),
    "LISI metrics"
  )
  conservation <- BenchmarkPlot(r, plot_type = "conservation")
  expect_gt(max(ggplot2::ggplot_build(conservation)$layout$layout$ROW), 1)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "batch_mixing")),
    "gtable"
  )
  expect_equal(r$summary$neighborhood_preservation[1], 1)
  expect_equal(r$summary$expression_conservation[1], 1)
  expect_equal(r$summary$HVG_conservation[1], 1)
  expect_lt(r$summary$neighborhood_preservation[2], .3)
  expect_equal(r$summary$trajectory_conservation[3], 1)
  expect_true(is.na(r$summary$HVG_conservation[3]))
  expect_equal(
    EvaluateBenchmark(r)$summary$isolated_label_recall,
    r$summary$isolated_label_recall
  )
  g[40, 41] <- g[41, 40] <- 0
  expect_equal(fit(list(graph = g))$summary$trajectory_coverage, .5)
})

test_that("independent network evidence includes missed positives and excludes direct priors", {
  e <- data.frame(
    source = rep(c("T", "U"), each = 3),
    target = rep(c("A", "B", "C"), 2),
    weight = c(-6, 5, -4, 3, -2, 1)
  )
  g <- e[c(1, 2, 4), 1:2]
  r <- rbind(data.frame(source = "T", target = "X", weight = 100), e)
  binding <- r[c(1, 2, 4, 5), 1:2]
  perturbation <- transform(
    r,
    response = -weight,
    direction = -1,
    responsive = abs(weight) >= 5
  )
  run <- function(...) EvaluateBenchmark(list(Net = e), "grn", g, ...)
  for (can in list(NULL, r)) {
    z <- run(
      candidate_edges = can,
      prior_edges = e[3, ],
      binding = binding,
      perturbation = perturbation,
      holdout_regulators = "T",
      top_k = 2
    )
    expect_s3_class(
      ggplot2::ggplotGrob(BenchmarkPlot(z, plot_type = "evidence")),
      "gtable"
    )
    expect_s3_class(
      ggplot2::ggplotGrob(BenchmarkPlot(z, plot_type = "per_tf")),
      "gtable"
    )
    expect_equal(z$summary$binding_recall, 1 / 3)
    expect_equal(z$summary$response_coverage, 2 / 3)
    expect_equal(z$summary$response_recall, 2 / 3)
    expect_equal(z$summary$response_direction_agreement, 1)
    expect_equal(z$summary$response_rank_correlation, 1)
    expect_equal(z$artifacts$response_audit$n_prior, 1L)
    expect_equal(EvaluateBenchmark(z, gold_standard = g)$summary, z$summary)
  }
  expect_true(is.na(
    run(
      directed = FALSE,
      perturbation = perturbation
    )$summary$response_direction_agreement
  ))
  z <- run(
    replicates = list(
      Net = list(R1 = e[6:1, ], R2 = transform(e, weight = -weight))
    ),
    top_k = 2
  )
  expect_equal(z$summary$direction_stability, .5)
  expect_equal(z$summary$top_edge_jaccard, 1)
  expect_equal(z$summary$regulon_jaccard, 1)
  expect_equal(
    run(
      replicates = list(Net = list(R = r)),
      top_k = 1
    )$summary$top_edge_jaccard,
    0
  )
  expect_error(
    run(replicates = list(Net = list(R = structure(r, truncated = TRUE)))),
    "Truncated"
  )
  expect_error(
    run(replicates = list(Net = list(R = structure(r, directed = FALSE)))),
    "undirected"
  )
})

test_that("communication permutations are restricted to slices and preserve the caller seed", {
  ids <- paste0("c", 1:8)
  pos <- cbind(x = 1:8, y = 0)
  rownames(pos) <- ids
  groups <- stats::setNames(rep(c("A", "B"), each = 4), ids)
  x <- rbind(L = c(1, 1, 0, 1, 1, 0, 0, 0), R = c(1, 1, 1, 0, 1, 0, 0, 0))
  colnames(x) <- ids
  geo <- list(coordinates = pos, radius = 1.1, unit = "micron", resolution = 1)
  z <- data.frame(
    sender = c("A", "B", "C"),
    receiver = c("B", "A", "A"),
    ligand = "L",
    receptor = "R",
    pvalue = .001
  )
  withr::local_seed(47)
  saved <- .Random.seed
  r <- EvaluateBenchmark(
    z,
    "ccc",
    z,
    spatial = geo,
    cell_groups = groups,
    expression = x,
    distance_breaks = c(.5, 1.5),
    permutations = 99,
    permutation_seed = 162,
    replicates = list(Prediction = list(R1 = z[1:2, ]))
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "distance")),
    "gtable"
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "colocalization")),
    "gtable"
  )
  expect_identical(saved, .Random.seed)
  set.seed(162)
  null <- replicate(99, {
    v <- groups[sample.int(8)]
    sum(v[1:7] != v[2:8])
  })
  expect_equal(r$summary$proximity_enrichment, 2 / (mean(null) + 1))
  expect_equal(r$summary$adjacency_support, 1)
  expect_equal(r$summary$spatial_group_coverage, 2 / 3)
  expect_equal(r$summary$LR_colocalization, .5)
  expect_equal(r$summary$replicate_jaccard, 2 / 3)
  expect_equal(r$artifacts$distance_support$n_edges, c(0, 7, 0))
  expect_equal(EvaluateBenchmark(r, gold_standard = z)$summary, r$summary)
  geo$slice <- stats::setNames(rep(c("a", "b"), each = 4), ids)
  blocked <- EvaluateBenchmark(
    z,
    "ccc",
    z,
    spatial = geo,
    cell_groups = groups,
    permutations = 19
  )
  expect_equal(blocked$summary$adjacency_support, 0)
  expect_equal(blocked$artifacts$spatial_pairs$null_mean, c(0, 0))
  expect_error(
    EvaluateBenchmark(
      transform(z, method = "LIANA"),
      "ccc",
      z,
      replicates = list(
        Prediction = list(R1 = transform(z, method = "CellChat"))
      )
    ),
    "same method"
  )
})

test_that("mixtures use disjoint cells and match user inputs by sample", {
  withr::local_seed(31)
  counts <- matrix(
    sample.int(8, 600, replace = TRUE),
    15,
    dimnames = list(paste0("gene", 1:15), paste0("cell", 1:40))
  )
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  x$label <- rep(c("A", "B"), each = 20)
  x@tools$prior <- list(task = "annotation", labels = x$label)
  f <- function(...) {
    benchmark_simulate_mixtures(
      x,
      "label",
      n_samples = 3,
      cells_per_sample = 10,
      seed = 5,
      ...
    )
  }
  before <- .Random.seed
  z <- f()
  expect_identical(before, .Random.seed)
  expect_length(intersect(z$source_cells, z$reference_cells), 0)
  expect_null(z$reference@tools$prior)
  expect_equal(z$gold_standard, f()$gold_standard)
  observed <- SummarizedExperiment::assay(z$object)
  expect_equal(
    as.matrix(observed),
    as.matrix(counts[, z$source_cells] %*% z$allocation)
  )
  expect_equal(
    z$gold_standard,
    t(rowsum(as.matrix(z$allocation), x$label[rownames(z$allocation)])) / 10
  )
  named <- f(depth = c(bulk3 = 30, bulk1 = 10, bulk2 = 20))
  expect_equal(unname(named$parameters$depth), c(10, 20, 30))
  fixed <- f(
    spatial = TRUE,
    regions = c(spot3 = "right", spot1 = "left", spot2 = "left"),
    proportions = rbind(left = c(A = 1, B = 0), right = c(A = 0, B = 1))
  )
  expect_equal(unname(fixed$gold_standard[, "A"]), c(1, 1, 0))
  expect_false("region" %in% names(fixed$object[[]]))
  expect_error(
    f(
      proportions = matrix(
        .5,
        3,
        2,
        dimnames = list(c("bulk1", "bulk1", "bulk2"), c("A", "B"))
      )
    ),
    "unique"
  )
  selected <- f(missing_types = "A")
  expect_false(any(selected$reference$label == "A"))
  manual <- benchmark_simulate_mixtures(
    x,
    x$label,
    n_samples = 3,
    cells_per_sample = 10
  )
  expect_setequal(names(manual$reference_labels), colnames(manual$reference))
})

test_that("re-evaluation keeps fitted identities and isolates invalid replicate evidence", {
  y <- c(a = "A", b = "B", c = "novel")
  x <- list(
    prediction = c(a = "A", b = "B", c = NA_character_),
    reference_classes = c("A", "B")
  )
  out <- EvaluateBenchmark(x, "annotation", y, retain_predictions = FALSE)
  expect_equal(out$summary$unseen_recall, 0)
  expect_equal(EvaluateBenchmark(out)$summary$unseen_recall, 0)
  x$assigned <- c(TRUE, TRUE, TRUE)
  expect_error(EvaluateBenchmark(x, "annotation", y), "assigned cell")
  x$prediction[3] <- " "
  expect_error(EvaluateBenchmark(x, "annotation", y), "assigned cell")
  x$assigned[3] <- FALSE
  expect_equal(EvaluateBenchmark(x, "annotation", y)$summary$unseen_recall, 1)
  expect_error(
    EvaluateBenchmark(out, known_classes = c("A", "B", "novel")),
    "conflict"
  )
  groups <- c(a = "A", b = "A", c = "B", d = "B")
  coords <- cbind(x = stats::setNames(1:4, letters[1:4]), y = 0)
  z <- EvaluateBenchmark(
    list(A = groups, B = groups),
    "spatial",
    groups,
    spatial = coords,
    replicates = list(A = list(R1 = unname(groups)), B = list(R1 = groups)),
    skip_failed = TRUE
  )
  expect_identical(z$runs$evaluation_status, c("failed", "success"))
  expect_equal(z$summary$replicate_stability[2], 1)
  z$artifacts$partitions$B$R1[1] <- "B"
  expect_error(EvaluateBenchmark(z), "changed")
  expect_error(
    EvaluateBenchmark(
      groups,
      "spatial",
      groups,
      spatial = coords,
      replicates = list(Prediction = list(R1 = groups, R1 = groups))
    ),
    "unique"
  )
})

test_that("joint integration truth cannot leak a factor or an automatic trajectory root", {
  ids <- paste0("cell", 1:40)
  x <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(rep(1:20, 40), 20, dimnames = list(paste0("g", 1:20), ids)),
    sparse = TRUE
  ))
  x$batch <- rep(1:2, 20)
  x$label <- factor(rep(c("A", "B"), each = 20))
  x$copy <- x$label
  x$time <- x$duplicate <- seq_along(ids)
  SeuratObject::Idents(x) <- "label"
  testthat::local_mocked_bindings(
    benchmark_execute_method_call = function(args, ...) {
      z <- args$srt_merge
      expect_false(any(
        c("time", "label", "copy", "duplicate") %in% names(z[[]])
      ))
      expect_identical(unique(as.character(SeuratObject::Idents(z))), "query")
      stop("captured")
    },
    .package = "scop"
  )
  expect_error(
    RunBenchmark(
      x,
      "integration",
      "Uncorrected",
      batch = "batch",
      celltype = "label",
      trajectory = "time",
      verbose = FALSE
    ),
    "captured"
  )
  graph <- matrix(0, 40, 40, dimnames = list(ids, ids))
  graph[cbind(1:39, 2:40)] <- 1
  graph <- graph + t(graph)
  y <- stats::setNames(1:40, ids)
  f <- function(v) {
    EvaluateBenchmark(
      list(graph = graph),
      "integration",
      batch = x$batch,
      celltype = x$label,
      trajectory = v,
      k_graph = 4,
      perplexity = 4
    )
  }
  initial <- f(y)
  expect_equal(
    EvaluateBenchmark(initial, trajectory = -y)$summary$trajectory_conservation,
    f(-y)$summary$trajectory_conservation
  )
})

test_that("network recovery excludes declared priors from the primary universe", {
  edges <- data.frame(source = "T", target = LETTERS[1:6], weight = 6:1)
  gold <- edges[1:2, 1:2]
  run <- function(prior) {
    EvaluateBenchmark(
      list(Net = edges),
      "grn",
      gold,
      candidate_edges = edges,
      prior_edges = prior,
      binding = gold,
      top_k = 2
    )
  }
  z <- run(gold)
  expect_true(is.na(z$summary$AUPRC))
  expect_equal(nrow(summary(benchmark_combine(z), "quality")), 0L)
  expect_equal(z$artifacts$n_universe, 4)
  expect_equal(z$parameters$prior_audit$excluded_positive, 2)
  half <- run(gold[1, ])
  expect_equal(half$parameters$prior_audit$independent_positive, 1)
  expect_equal(half$summary$precision_topK, 0.5)
  expect_equal(EvaluateBenchmark(half)$summary, half$summary)
})
