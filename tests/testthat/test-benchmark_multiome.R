test_that("matching ranks are ID-aligned, tie-aware and restricted to blinded biological pairs", {
  pairs <- c(r1 = "a2", r2 = "a1", r3 = "a3", r4 = "a4")
  keys <- list(names(pairs), unname(pairs))
  d <- matrix(1, 4, 4, dimnames = keys)
  diag(d) <- 0
  run <- function(x, y = pairs, ...) {
    EvaluateBenchmark(
      x,
      "multiome",
      y,
      scenario = "matching",
      pairing = "same_nucleus",
      identity_masked = TRUE,
      top_k = 2,
      ...
    )
  }
  r <- run(
    d[4:1, c(2, 1, 4, 3)],
    list(pairs = pairs, celltype = c(r1 = "A", r2 = "A", r3 = "B", r4 = "B")),
    block_size = 3
  )
  expect_s3_class(r, "multiome_benchmark_result")
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "bar")),
    "gtable"
  )
  expect_equal(r$summary$top1, 1)
  expect_equal(r$summary$topK, 1)
  expect_equal(r$summary$FOSCTTM, 0)
  expect_equal(r$summary$MRR, 1)
  expect_equal(r$summary$paired_distance, 0)
  expect_equal(r$artifacts$per_celltype$top1, c(1, 1))
  expect_equal(EvaluateBenchmark(r, block_size = 1)$metrics, r$metrics)
  expect_equal(EvaluateBenchmark(r, top_k = 3L)$summary$topK, 1)
  expect_error(EvaluateBenchmark(r, identity_masked = FALSE), "Cannot change")
  expect_error(EvaluateBenchmark(r, pairing = "same_donor"), "Cannot change")
  reversed <- run(1 - d)
  expect_equal(reversed$summary$FOSCTTM, 1)
  expect_equal(reversed$summary$MRR, 1 / 4)
  expect_equal(reversed$summary$topK, 0)
  tied <- run(d * 0)
  expect_equal(tied$summary$top1, .25)
  expect_equal(tied$summary$topK, .5)
  expect_equal(tied$summary$FOSCTTM, .5)
  expect_equal(tied$summary$FOSCTTM_strict, 0)
  expect_equal(tied$summary$MRR, mean(1 / (1:4)))
  expect_false(tied$metrics$ranking[tied$metrics$metric == "paired_distance"])
  expect_equal(run(pairs)$summary$top1, 1)
  expect_equal(run(list(a = pairs, b = d))$summary$top1, c(1, 1))
  expect_error(run(d[-1, ]), "exactly")
  expect_error(run(-d), "non-negative")
  expect_error(run(d, c(r1 = "a1", r2 = "a1")), "one-to-one")
  expect_error(run(list(distances = d, identity_masked = FALSE)), "Unmasked")
  expect_error(
    run(list(distances = structure(d, truncated = TRUE))),
    "Truncated"
  )
  expect_error(run(list(distances = d, identity_masked = 0)), "Unmasked")
  expect_error(
    run(list(distances = structure(d, pairing = "same_donor"))),
    "Conflicting"
  )
  expect_error(run(d, list(pairs = pairs, pairing = "unpaired")), "Conflicting")
  strata <- c(r1 = "X", r2 = "Y", r3 = "X", r4 = "Y")
  split_score <- run(d, strata = strata)
  expect_equal(
    EvaluateBenchmark(
      split_score,
      gold_standard = pairs
    )$artifacts$per_celltype,
    split_score$artifacts$per_celltype
  )
  expect_error(
    EvaluateBenchmark(
      d,
      "multiome",
      pairs,
      scenario = "matching",
      pairing = "same_cell"
    ),
    "identity_masked"
  )
  for (p in c("same_donor", "unpaired", "cross_cohort")) {
    expect_error(
      EvaluateBenchmark(
        d,
        "multiome",
        pairs,
        scenario = "matching",
        pairing = p,
        identity_masked = TRUE
      ),
      "same_cell"
    )
  }
  corrupted <- r
  corrupted$artifacts$evaluation_reference$pairs <- rev(pairs)
  expect_error(EvaluateBenchmark(corrupted), "reference has changed")
  set.seed(107)
  sampled <- replicate(
    200,
    run(stats::setNames(sample(pairs), names(pairs)))$summary$top1
  )
  expect_equal(mean(sampled), .25, tolerance = .055, scale = 1)
})

test_that("cross-modal predictions separate continuous and sparse references and guard holdouts", {
  y <- matrix(
    c(1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0),
    3,
    dimnames = list(LETTERS[1:3], letters[1:4])
  )
  run <- function(x, dir = "atac_to_rna", ref = y, ...) {
    EvaluateBenchmark(
      x,
      "multiome",
      ref,
      pairing = "same_cell",
      scenario = "prediction",
      direction = dir,
      ...
    )
  }
  r <- run(y[3:1, 4:1])
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "prediction")),
    "gtable"
  )
  expect_equal(r$summary$RMSE, 0)
  expect_equal(r$summary$feature_Pearson, 1)
  expect_equal(r$summary$sample_Spearman, 1)
  expect_equal(EvaluateBenchmark(r)$metrics, r$metrics)
  b <- run(y * .9 + .05, "rna_to_atac")
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(b, plot_type = "prediction")),
    "gtable"
  )
  expect_equal(b$summary$feature_AUROC, 1)
  expect_equal(b$summary$sample_AUPRC, 1)
  expect_equal(run(1 - y, "rna_to_atac")$summary$feature_AUROC, 0)
  expect_equal(
    run(1 - y, "rna_to_atac")$summary$sample_AUPRC,
    mean(colMeans(y))
  )
  expect_equal(run(y * 0 + .1, "rna_to_atac")$summary$sample_AUROC, .5)
  expect_error(run(y * 2, "rna_to_atac"), "probabilities")
  expect_error(run(y, "rna_to_atac", y + .1), "binary")
  expect_error(
    run(list(prediction = y, direction = "rna_to_atac")),
    "direction"
  )
  expect_error(
    run(list(
      prediction = y,
      split = list(train_cells = "b", test_cells = letters[1:4])
    )),
    "held-out"
  )
  expect_error(run(y, ref = y[, 1:3]), "outside")
  expect_error(EvaluateBenchmark(r, direction = "rna_to_atac"), "Cannot change")
  expect_equal(run(y[1:2, ])$summary$feature_coverage, 2 / 3)
})

test_that("external predictions retain split identity and independent genomic coordinates", {
  y <- matrix(
    c(1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0),
    3,
    dimnames = list(c("chr1-1-10", "chr1-11-20", "chr1-21-30"), letters[1:4])
  )
  split <- list(
    train_cells = c("e", "f"),
    test_cells = letters[1:4],
    split_by = "donor",
    train_groups = "D",
    test_groups = "E"
  )
  run <- function(x, ref = y) {
    EvaluateBenchmark(
      x,
      "multiome",
      ref,
      scenario = "prediction",
      direction = "rna_to_atac",
      pairing = "same_nucleus",
      genome = "hg38",
      coordinate_system = "1-based-closed"
    )
  }
  b <- y
  rownames(b) <- c("1-0-10", "1-10-20", "1-20-30")
  bed <- list(
    prediction = b,
    coordinate_system = "0-based-half-open",
    split = split,
    genome = "hg38"
  )
  z <- run(bed)
  expect_equal(z$summary$feature_AUROC, 1)
  expect_equal(z$artifacts$split$features, rownames(y))
  alt <- within(bed, split$features <- rownames(b))
  expect_equal(run(alt)$summary$feature_AUROC, 1)
  alias <- list(
    atac = b,
    genome = "GRCh38",
    coordinate_system = "0-based-half-open"
  )
  expect_equal(
    EvaluateBenchmark(z, gold_standard = alias)$summary$feature_AUROC,
    1
  )
  alias_split <- within(bed, split$features <- rownames(y))
  expect_equal(
    EvaluateBenchmark(
      run(alias_split),
      gold_standard = alias
    )$summary$feature_AUROC,
    1
  )
  plain <- run(list(
    prediction = y,
    split = c(split, list(features = rownames(y)))
  ))
  expect_equal(
    EvaluateBenchmark(plain, gold_standard = alias)$summary$feature_AUROC,
    1
  )
  expect_error(EvaluateBenchmark(z, genome = "mm10"), "recorded genome")
  expect_error(
    EvaluateBenchmark(z, coordinate_system = "0-based-half-open"),
    "recorded coordinate"
  )
  declared <- function(build) {
    structure(y, genome = build, coordinate_system = "1-based-closed")
  }
  expect_error(
    EvaluateBenchmark(
      list(prediction = declared("mm10")),
      "multiome",
      list(atac = declared("hg38")),
      scenario = "prediction",
      pairing = "same_nucleus",
      direction = "rna_to_atac"
    ),
    "mismatch"
  )
  mixed <- EvaluateBenchmark(
    list(A = bed, B = within(bed, split$train_groups <- "E")),
    "multiome",
    y,
    scenario = "prediction",
    pairing = "same_nucleus",
    direction = "rna_to_atac",
    genome = "hg38",
    coordinate_system = "1-based-closed",
    skip_failed = TRUE
  )
  expect_equal(mixed$runs$evaluation_status, c("success", "failed"))
  bad <- within(bed, {
    genome <- "mm10"
    split$train_cells <- "wrong"
  })
  for (pair in list(
    list(A = bed, B = bad),
    list(B = bad, A = bed),
    list(B = bad, A = y)
  )) {
    run_mix <- EvaluateBenchmark(
      pair,
      "multiome",
      y,
      scenario = "prediction",
      pairing = "same_nucleus",
      direction = "rna_to_atac",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      skip_failed = TRUE
    )
    expect_equal(
      run_mix$runs$evaluation_status[match(c("A", "B"), run_mix$runs$method)],
      c("success", "failed")
    )
    expect_equal(
      run_mix$artifacts$split$train_cells,
      if (is.list(pair$A)) split$train_cells
    )
    expect_equal(
      EvaluateBenchmark(run_mix, skip_failed = TRUE)$metrics,
      run_mix$metrics
    )
  }
  expect_equal(z$metrics, EvaluateBenchmark(z)$metrics)
  expect_error(
    EvaluateBenchmark(z, gold_standard = y[1:2, ]),
    "target features"
  )
  expect_error(
    run(bed, list(atac = structure(y, truncated = TRUE))),
    "Truncated"
  )
  expect_error(
    run(bed, list(atac = structure(y, genome = "mm10"), genome = "hg38")),
    "mismatch"
  )
  expect_error(
    run(within(
      bed,
      prediction <- structure(prediction, coordinate_system = "1-based-closed")
    )),
    "Conflicting coordinate"
  )
  expect_error(run(within(bed, split$train_groups <- "E")), "non-overlapping")
  expect_error(run(within(bed, split$test_cells <- c("e", "f"))), "held-out")
  expect_error(run(within(bed, split$test_groups <- NULL)), "non-overlapping")
  expect_error(
    run(list(a = bed, b = within(bed, split$train_cells <- "g"))),
    "Incompatible held-out"
  )
})

test_that("joint representation uses modality and donor metadata without assuming paired identities", {
  m <- cbind(x = c(0, .1, .2, 5, 5.1, 5.2), y = 0)
  rownames(m) <- letters[1:6]
  labels <- stats::setNames(rep(c("A", "B"), each = 3), letters[1:6])
  batch <- stats::setNames(rep(letters[1:3], 2), letters[1:6])
  mod <- stats::setNames(rep(c("RNA", "ATAC"), 3), letters[1:6])
  v <- list(
    celltype = labels,
    donor = labels,
    modality = mod,
    batch = batch,
    original = m
  )
  r <- EvaluateBenchmark(
    m[6:1, ],
    "multiome",
    v,
    pairing = "unpaired",
    scenario = "joint_embedding",
    k_graph = 2,
    rare_threshold = .5
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "joint_embedding")),
    "gtable"
  )
  expect_equal(r$summary$celltype_purity, 1)
  expect_equal(r$summary$rare_group_purity, 1)
  expect_equal(r$summary$neighborhood_preservation, 1)
  expect_true(all(
    c("modality_mixing", "donor_mixing", "batch_mixing") %in% r$metrics$metric
  ))
  expect_false(r$metrics$ranking[r$metrics$metric == "donor_mixing"])
  expect_equal(EvaluateBenchmark(r)$metrics, r$metrics)
  expect_error(
    EvaluateBenchmark(
      m,
      "multiome",
      v,
      pairing = "same_donor",
      scenario = "joint_embedding",
      methods = "WNN"
    ),
    "same cells"
  )
  expect_error(
    EvaluateBenchmark(
      list(embedding = m, modality_weights = m),
      "multiome",
      v,
      pairing = "same_cell",
      scenario = "joint_embedding"
    ),
    "weights"
  )
})

test_that("peak-gene association recovery controls distance, priors and independent evidence", {
  ids <- paste0("chr1-", 1:6, "-", 1:6)
  cand <- data.frame(
    peak = ids,
    gene = "g1",
    distance = c(-1, 2, 4, 10, 11, 15)
  )
  truth <- transform(cand[c(1, 4), ], sign = c(-1, 1))
  p <- transform(cand, score = c(-10, 8, 1, 9, 7, 6))
  run <- function(x = p, ...) {
    EvaluateBenchmark(
      x,
      "multiome",
      truth,
      scenario = "peak_gene",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      pairing = "same_cell",
      candidate_edges = cand,
      top_k = 2,
      ...
    )
  }
  r <- run(
    distance_breaks = c(0, 10, Inf),
    binding = truth,
    replicates = list(Prediction = list(rep1 = p))
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "peak_gene")),
    "gtable"
  )
  expect_equal(r$summary$distance_matched_enrichment, 3)
  expect_equal(r$summary$distance_matched_coverage, 1)
  expect_equal(r$summary$AUPRC, 1)
  expect_equal(r$summary$sign_agreement, 1)
  expect_equal(r$summary$binding_recall, 1)
  expect_equal(r$summary$direction_stability, 1)
  expect_equal(r$summary$n_edges, 6)
  expect_equal(r$artifacts$distance_background$expected, c(1 / 3, 1 / 3))
  expect_equal(r$metrics, EvaluateBenchmark(r)$metrics)
  expect_equal(r$metrics, EvaluateBenchmark(r, gold_standard = truth)$metrics)
  z <- run(prior_edges = truth[1, ], distance_breaks = c(0, 10, Inf))
  expect_equal(z$summary$distance_matched_coverage, .5)
  expect_equal(z$summary$distance_matched_enrichment, 3)
  expect_error(run(distance_breaks = c(0, 3, 2, Inf)), "increasing")
  expect_error(run(transform(p, genome = "mm10")), "mismatch")
  expect_error(run(structure(p, directed = FALSE)), "directed")
  receipt <- list(n_links = nrow(p), output_hash = rlang::hash(p))
  expect_error(
    run(list(links = p[-1, ], receipt = receipt)),
    "missing or have changed"
  )
  expect_error(
    run(list(links = p[nrow(p):1, ], receipt = receipt)),
    "missing or have changed"
  )
  expect_error(run(list(links = p, pairing = "unpaired")), "Conflicting")
  expect_error(run(p, replicates = list(Wrong = list(a = p))), "keyed")
  expect_error(run(transform(p, layer = "tf_gene")), "layer")
  expect_error(run(network_layer = "tf_gene"), "layer")
  expect_error(
    EvaluateBenchmark(
      p,
      "multiome",
      truth,
      scenario = "peak_gene",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      pairing = "same_cell"
    ),
    "candidate"
  )
})

test_that("multiome regulatory evidence remains separate for each directed layer", {
  ids <- paste0("chr1-", 1:3, "-", 1:3)
  layers <- list(
    tf_gene = data.frame(
      source = "TF",
      target = c("g1", "g2", "g3"),
      score = 3:1
    ),
    tf_region = data.frame(source = "TF", target = ids, score = 3:1),
    region_gene = data.frame(source = ids, target = "g1", score = 3:1),
    regulon = data.frame(
      source = "TF(+)",
      target = c("g1", "g2", "g3"),
      score = 3:1
    )
  )
  p <- list(
    layers = layers,
    genome = "hg38",
    coordinate_system = "1-based-closed"
  )
  run <- function(layer) {
    EvaluateBenchmark(
      p,
      "multiome",
      layers[[layer]][1, ],
      scenario = "regulatory_network",
      pairing = "same_nucleus",
      network_layer = layer,
      genome = "hg38",
      coordinate_system = "1-based-closed",
      candidate_edges = layers[[layer]],
      top_k = 1L
    )
  }
  for (key in names(layers)) {
    res <- run(key)
    expect_s3_class(
      ggplot2::ggplotGrob(BenchmarkPlot(res, plot_type = "regulatory_network")),
      "gtable"
    )
    expect_equal(res$summary$AUPRC, 1)
    expect_equal(res$provenance$evaluation_policy$network_layer, key)
    expect_equal(EvaluateBenchmark(res)$metrics, res$metrics)
    expect_equal(
      EvaluateBenchmark(res, gold_standard = layers[[key]][1, ])$metrics,
      res$metrics
    )
  }
  e <- layers$tf_gene
  assess <- function(x, ...) {
    EvaluateBenchmark(
      x,
      "multiome",
      e[1, ],
      scenario = "regulatory_network",
      pairing = "same_nucleus",
      candidate_edges = e,
      ...
    )
  }
  expect_error(
    assess(list(layers = list(tf_gene = transform(e, pairing = "unpaired")))),
    "Conflicting"
  )
  expect_error(
    assess(list(layers = list(tf_gene = structure(e, pairing = "same_donor")))),
    "Conflicting"
  )
  expect_error(
    assess(
      list(layers = list(tf_gene = transform(e, group = "B")), group = "A"),
      group = "A"
    ),
    "requested group"
  )
  expect_error(
    assess(e, replicates = list(Prediction = list(r1 = e, r1 = e))),
    "keyed"
  )
  grouped <- list(edges = e, group = "A")
  expect_error(assess(grouped, group = "B"), "requested group")
  expect_error(
    assess(
      grouped,
      group = "A",
      replicates = list(Prediction = list(r1 = list(edges = e, group = "B")))
    ),
    "requested group"
  )
  expect_equal(assess(grouped, group = "A")$summary$AUPRC, 1)
  z <- run("tf_gene")
  expect_error(
    EvaluateBenchmark(
      z,
      gold_standard = layers$tf_region[1, ],
      network_layer = "tf_region"
    ),
    "candidates"
  )
  expect_error(
    EvaluateBenchmark(
      z,
      network_layer = "tf_region",
      candidate_edges = layers$tf_region
    ),
    "gold_standard"
  )
  switched <- EvaluateBenchmark(
    z,
    gold_standard = layers$tf_region[1, ],
    network_layer = "tf_region",
    candidate_edges = layers$tf_region
  )
  expect_equal(switched$summary$precision_topK, 1)
})

test_that("fitters receive anonymous matching inputs and training targets only", {
  skip_if_not_installed("Signac")
  skip_if_not_installed("GenomicRanges")
  withr::local_seed(43)
  ids <- paste0("privatecell", 1:12)
  feats <- paste0("secretgene", 1:12)
  peaks <- paste0("chr1-", seq(1, 111, 10), "-", seq(10, 120, 10))
  counts <- Matrix::Matrix(
    1 + diag(12) * 10,
    sparse = TRUE,
    dimnames = list(peaks, ids)
  )
  ranges <- GenomicRanges::GRanges(
    "chr1",
    IRanges::IRanges(seq(1, 111, 10), seq(10, 120, 10))
  )
  s <- ReadATACData(counts, ranges = ranges, genome = "toy", verbose = FALSE)
  y <- counts
  rownames(y) <- feats
  s[["RNA"]] <- SeuratObject::CreateAssayObject(counts = y)
  s$donor <- rep(letters[1:3], each = 4)
  s$celltype <- rep(c("A", "B"), 6)
  map <- stats::setNames(feats, peaks)
  original <- benchmark_execute_method_call
  inputs <- list()
  testthat::local_mocked_bindings(benchmark_execute_method_call = function(
    fun_name,
    args,
    ...
  ) {
    inputs[[length(inputs) + 1L]] <<- args
    original(fun_name, args, ...)
  })
  run <- function(method, ...) {
    RunBenchmark(
      s,
      "multiome",
      method,
      pairing = "same_nucleus",
      seed = 33L,
      verbose = FALSE,
      skip_failed = FALSE,
      ...
    )
  }
  seed <- .Random.seed
  r <- run(
    c("Cosine", "Pearson", "Euclidean"),
    feature_map = map,
    top_k = 2,
    strata = "celltype",
    block_size = 4L
  )
  expect_identical(.Random.seed, seed)
  expect_equal(r$summary$top1, rep(1, 3))
  expect_equal(r$summary$FOSCTTM, rep(0, 3))
  expect_equal(r$metrics, EvaluateBenchmark(r)$metrics)
  expect_equal(
    r$provenance$evaluation_policy$identity_source,
    "independent_permutations_and_anonymous_matrices"
  )
  expect_length(inputs, 3L)
  for (args in inputs) {
    expect_setequal(names(args), c("rna", "atac", "method"))
    expect_false(any(colnames(args$rna) %in% c(ids, colnames(args$atac))))
    expect_false(any(
      c(colnames(args$atac), rownames(args$rna), rownames(args$atac)) %in%
        c(ids, feats, peaks)
    ))
    expect_false(identical(as.matrix(args$atac)[1, ], as.matrix(args$rna)[1, ]))
    expect_false(identical(
      unname(as.matrix(args$atac)),
      unname(as.matrix(args$rna))
    ))
  }
  replay_inputs <- length(inputs)
  expect_equal(
    EvaluateBenchmark(r, methods = "Pearson", top_k = 1)$summary$MRR,
    1
  )
  expect_length(inputs, replay_inputs)
  a <- run(
    c("KNN", "Mean"),
    direction = "atac_to_rna",
    split.by = "donor",
    test_groups = "c",
    block_size = 2,
    keep_object = TRUE
  )
  expect_equal(a$artifacts$split$test_cells, ids[9:12])
  expect_equal(a$artifacts$split$train_groups, c("a", "b"))
  expect_equal(benchmark_get_result(a$object, "multiome")$metrics, a$metrics)
  expect_equal(EvaluateBenchmark(a)$metrics, a$metrics)
  expect_equal(
    a$summary$RMSE[2],
    sqrt(mean((as.matrix(y[, 9:12]) - Matrix::rowMeans(y[, 1:8]))^2))
  )
  for (args in inputs[4:5]) {
    expect_setequal(colnames(args$query), ids[9:12])
    expect_setequal(colnames(args$response), ids[1:8])
    expect_equal(args$response, y[, 1:8])
    expect_false(any(c("object", "srt", "gold_standard") %in% names(args)))
  }
  expect_error(
    run(
      "Cosine",
      feature_map = map,
      gold_standard = stats::setNames(rev(ids), ids)
    ),
    "conflicts"
  )
  expect_error(
    EvaluateBenchmark(r, gold_standard = stats::setNames(rev(ids), ids)),
    "conflicts"
  )
  expect_error(
    run(
      "Cosine",
      feature_map = structure(map, coordinate_system = "0-based-half-open")
    ),
    "1-based-closed"
  )
  cv <- run(
    c("KNN", "Mean"),
    direction = "atac_to_rna",
    split.by = "donor",
    split = list(strategy = "held_out_modality", k = 3L)
  )
  expect_equal(cv$folds$n_test, rep(4L, 3))
  for (v in cv$results) {
    part <- v$artifacts$resampling
    expect_setequal(
      part$unit_id[part$role == "test"],
      v$artifacts$split$test_cells
    )
    expect_setequal(
      part$unit_id[part$role == "train"],
      v$artifacts$split$train_cells
    )
    expect_length(
      intersect(v$artifacts$split$train_groups, v$artifacts$split$test_groups),
      0L
    )
    expect_equal(EvaluateBenchmark(v)$metrics, v$metrics)
  }
  b <- run(
    c("KNN", "Mean"),
    direction = "rna_to_atac",
    split.by = "donor",
    test_groups = "c"
  )
  expect_equal(EvaluateBenchmark(b)$metrics, b$metrics)
  expect_error(
    EvaluateBenchmark(
      b,
      gold_standard = b$artifacts$evaluation_reference[1:3, ]
    ),
    "target features"
  )
  expect_error(
    EvaluateBenchmark(
      b,
      gold_standard = list(
        atac = b$artifacts$evaluation_reference,
        genome = "mm10"
      )
    ),
    "mismatch"
  )
  b$artifacts$split <- NULL
  expect_error(EvaluateBenchmark(b), "split has changed")
  expect_error(run("Cosine", feature_map = c(map, map[1])), "Duplicated")
  expect_error(
    run(
      "KNN",
      direction = "rna_to_atac",
      split.by = "donor",
      test_cells = ids[1:2]
    ),
    "overlap"
  )
  expect_error(
    run(
      "KNN",
      direction = "rna_to_atac",
      train_cells = ids[1:3],
      test_cells = ids[2:4]
    ),
    "disjoint"
  )
  expect_error(run("KNN", direction = "rna_to_atac"), "held-out")
  expect_error(
    RunBenchmark(
      s,
      "multiome",
      "KNN",
      test_cells = ids[1:2],
      direction = "atac_to_rna"
    ),
    "pairing"
  )
  expect_error(
    RunBenchmark(
      s,
      "multiome",
      "Cosine",
      feature_map = map,
      pairing = "same_donor"
    ),
    "same_cell"
  )
  expect_error(
    run(
      "KNN",
      direction = "atac_to_rna",
      test_cells = ids[9:12],
      method_params = list(KNN = list(response = y))
    ),
    "Reserved"
  )
  expect_error(run(c("KNN", "WNN")), "single multiome scenario")
  expect_true(all(
    c("WNN", "LinkPeaks", "Pando", "SCENIC+", "LINGER", "Mean", "Cosine") %in%
      ListMethods("multiome", TRUE)$method
  ))
  expect_false(any(grepl("Benchmark", names(s@tools))))
})
