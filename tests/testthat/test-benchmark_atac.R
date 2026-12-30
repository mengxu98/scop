test_that("ATAC peak matching maximizes one-to-one matches and enforces build and coordinates", {
  truth <- data.frame(
    chr = c("1", "1", "2"),
    start = c(1, 11, 1),
    end = c(10, 20, 10)
  )
  p <- data.frame(chr = "chr1", start = c(1, 2), end = c(20, 9))
  evaluate <- function(x, ...) {
    EvaluateBenchmark(
      x,
      "atac",
      truth,
      scenario = "peak_calling",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      ...
    )
  }
  res <- evaluate(p, min_overlap = .4, replicates = list(Prediction = list(p)))
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(res, plot_type = "peaks")),
    "gtable"
  )
  expect_equal(res$summary$precision, 1)
  expect_equal(res$summary$recall, 2 / 3)
  expect_equal(res$summary$F1, .8)
  expect_equal(res$summary$mean_IoU, 1.3 / 3)
  expect_equal(res$summary$replicate_F1, 1)
  expect_equal(nrow(res$artifacts$intervals), 2L)
  expect_equal(res$metrics, EvaluateBenchmark(res)$metrics)
  expect_equal(
    res$metrics,
    EvaluateBenchmark(res, gold_standard = truth)$metrics
  )
  expect_equal(evaluate(p[1, ])$summary$recall, 1 / 3)
  expect_equal(evaluate(p[0, ])$summary$F1, 0)
  expect_error(evaluate(rbind(p, p)), "Duplicate")
  expect_error(evaluate(transform(p, genome = "hg19")), "mismatch")
  expect_error(evaluate(transform(p, start = -1)), "non-negative")
  expect_error(
    EvaluateBenchmark(
      p,
      "atac",
      truth,
      scenario = "peak_calling",
      genome = "hg38"
    ),
    "coordinate_system"
  )
  bed <- list(
    peaks = transform(truth, start = start - 1),
    genome = "GRCh38",
    coordinate_system = "0-based-half-open"
  )
  expect_equal(evaluate(bed)$summary$F1, 1)
  expect_error(
    EvaluateBenchmark(res, gold_standard = truth, scenario = "quantification"),
    "cannot change"
  )
})

test_that("matched interval counts preserve sample identity and missing peaks affect agreement", {
  t <- matrix(
    c(1, 4, 0, 2, 5, 1, 3, 2, 0),
    3,
    dimnames = list(c("chr1-1-10", "chr1-20-30", "chr2-1-5"), letters[1:3])
  )
  p <- t[3:1, 3:1]
  rownames(p) <- sub("^chr", "", rownames(p))
  eval <- function(x, truth = t) {
    EvaluateBenchmark(
      x,
      "atac",
      truth,
      scenario = "quantification",
      genome = "hg38",
      coordinate_system = "1-based-closed"
    )
  }
  r <- eval(p)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "quantification")),
    "gtable"
  )
  expect_equal(r$summary$recount_agreement, 1)
  expect_equal(r$summary$feature_Pearson, 1)
  expect_equal(r$summary$RMSE, 0)
  expect_equal(r$summary$sample_Spearman, 1)
  expect_equal(eval(p[-1, ])$summary$recount_agreement, 2 / 3)
  expect_equal(eval(p[, -2])$summary$sample_coverage, 2 / 3)
  expect_error(eval(p + .5), "integers")
  expect_error(
    eval(
      list(counts = p, sample = c(a = "s1", b = "s2", c = "s3")),
      list(counts = t, sample = c(a = "s2", b = "s1", c = "s3"))
    ),
    "Sample identities"
  )
  expect_error(eval(list(counts = p, genome = "mm10")), "mismatch")
  expect_error(
    eval(list(counts = p, coordinate_system = "0-based-half-open")),
    "common"
  )
  r <- EvaluateBenchmark(
    list(activity = t),
    "atac",
    list(rna = t),
    scenario = "gene_activity",
    genome = "hg38"
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "gene_activity")),
    "gtable"
  )
  expect_equal(r$summary$feature_Spearman, 1)
  expect_equal(r$summary$feature_coverage, 1)
})

test_that("DAR, motif and footprint recovery use explicit independent labels", {
  ids <- paste0("chr1-", 1:4, "-", 1:4)
  ref <- data.frame(
    peak = ids,
    positive = c(1, 0, 1, 0),
    effect = c(1, 0, -1, 0)
  )
  pred <- data.frame(
    peak = ids,
    avg_log2FC = c(1, 1, 1, -1),
    p_val = c(.001, .01, .1, .9),
    p_val_BH = c(.004, .02, .134, .9)
  )
  x <- EvaluateBenchmark(
    pred,
    "atac",
    ref,
    scenario = "dar",
    genome = "hg38",
    coordinate_system = "1-based-closed",
    top_k = 2,
    replicates = list(Prediction = list(pred[4:1, ]))
  )
  expect_equal(x$summary$precision, .5)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(x, plot_type = "dar")),
    "gtable"
  )
  expect_equal(x$summary$recall, .5)
  expect_equal(x$summary$FDR, .5)
  expect_equal(x$summary$direction_agreement, .5)
  expect_equal(x$summary$AUROC, .75)
  expect_equal(x$summary$AUPRC, 5 / 6)
  expect_equal(x$summary$replicate_spearman, 1)
  expect_equal(x$metrics, EvaluateBenchmark(x)$metrics)
  expect_equal(x$metrics, EvaluateBenchmark(x, gold_standard = ref)$metrics)
  truth <- data.frame(motif = c("M1", "M2", "M3"), positive = c(1, 0, 0))
  native <- list(
    results = data.frame(motif = c("M2", "M3", "M1"), pvalue = c(.2, .8, .001)),
    receipt = list(genome = "hg38")
  )
  z <- EvaluateBenchmark(native, "atac", truth, scenario = "motif", top_k = 1)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(z, plot_type = "motif")),
    "gtable"
  )
  expect_equal(z$summary$F1, 1)
  expect_equal(z$summary$AUROC, 1)
  expect_equal(z$summary$precision_topK, 1)
  fp <- EvaluateBenchmark(
    c(M1 = 2, M2 = 1, M3 = .5),
    "atac",
    truth,
    scenario = "footprint",
    genome = "hg38",
    score_threshold = 1.5
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(fp, plot_type = "footprint")),
    "gtable"
  )
  expect_equal(fp$summary$F1, 1)
  expect_equal(fp$summary$AUROC, 1)
  expect_error(
    EvaluateBenchmark(
      native,
      "atac",
      truth[, "motif", drop = FALSE],
      scenario = "motif"
    ),
    "binary"
  )
  expect_error(
    EvaluateBenchmark(native, "atac", rbind(truth, truth), scenario = "motif"),
    "unique"
  )
})

test_that("Cicero edges use a fixed unordered candidate space", {
  peaks <- paste0("chr1-", 1:4, "-", 1:4)
  e <- data.frame(
    Peak1 = peaks[c(1, 2, 3)],
    Peak2 = peaks[c(2, 3, 4)],
    coaccess = c(.9, .3, .1)
  )
  truth <- data.frame(source = peaks[2], target = peaks[1])
  run <- function(...) {
    EvaluateBenchmark(
      list(connections = e, genome = "hg38"),
      "atac",
      truth,
      scenario = "coaccessibility",
      coordinate_system = "1-based-closed",
      top_k = 1,
      ...
    )
  }
  res <- run(candidate_edges = e, replicates = list(Prediction = list(e)))
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(res, plot_type = "coaccessibility")),
    "gtable"
  )
  expect_s3_class(res, "atac_benchmark_result")
  expect_equal(res$summary$AUPRC, 1)
  expect_equal(res$summary$AUROC, 1)
  expect_equal(res$summary$precision_topK, 1)
  expect_equal(res$summary$top_edge_jaccard, 1)
  expect_equal(res$metrics, EvaluateBenchmark(res)$metrics)
  expect_equal(
    res$metrics,
    EvaluateBenchmark(res, gold_standard = truth)$metrics
  )
  expect_error(run(), "candidate")
})

test_that("ATAC representation measures are identity-aligned and independent of source order", {
  m <- cbind(x = c(0, .1, .2, 5, 5.1, 5.2), y = 0)
  rownames(m) <- letters[1:6]
  truth <- list(
    celltype = stats::setNames(rep(c("A", "B"), each = 3), letters[1:6]),
    batch = stats::setNames(rep(1:2, 3), letters[1:6]),
    original = m
  )
  r <- EvaluateBenchmark(
    m[6:1, ],
    "atac",
    truth,
    scenario = "reduction",
    genome = "toy",
    k_graph = 2,
    rare_threshold = .5
  )
  expect_equal(r$summary$celltype_purity, 1)
  expect_equal(r$summary$rare_group_purity, 1)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(r, plot_type = "reduction")),
    "gtable"
  )
  expect_equal(r$summary$neighborhood_preservation, 1)
  expect_equal(r$summary$neighbor_coverage, 1)
  expect_error(
    EvaluateBenchmark(
      m[-1, ],
      "atac",
      truth,
      scenario = "reduction",
      genome = "toy"
    ),
    "Unaligned"
  )
})

test_that("ATAC import aligns unlabeled ranges using unique genomic IDs without permuting counts", {
  skip_if_not_installed("Signac")
  data(pbmcmultiome_sub, package = "scop")
  m <- GetAssayData5(pbmcmultiome_sub, assay = "peaks", layer = "counts")[
    1:200,
    1:30
  ]
  ranges <- Signac::granges(pbmcmultiome_sub[["peaks"]])
  ranges <- ranges[match(rev(rownames(m)), atac_range_ids(ranges))]
  names(ranges) <- NULL
  s <- ReadATACData(m, ranges = ranges, genome = "hg38", verbose = FALSE)
  expect_true(CheckATACData(s)$valid)
  expect_identical(rownames(s), rownames(m))
  expect_equal(as.matrix(GetAssayData5(s, layer = "counts")), as.matrix(m))
  expect_error(
    ReadATACData(
      m,
      ranges = GenomicRanges::shift(ranges, 1),
      genome = "hg38",
      verbose = FALSE
    ),
    "coordinates"
  )
  z <- m
  rownames(z) <- sub("-([0-9]+)-([0-9]+)$", ":\\1-\\2", rownames(m))
  s2 <- ReadATACData(z, ranges = ranges, genome = "hg38", verbose = FALSE)
  expect_equal(as.matrix(GetAssayData5(s2, layer = "counts")), as.matrix(m))
  s$truth <- rep(letters[1:2], 15)
  s$sample <- rep(letters[1:3], 10)
  expect_error(
    EvaluateBenchmark(
      s,
      "atac",
      list(
        counts = m,
        sample = stats::setNames(rep("wrong", ncol(m)), colnames(m))
      ),
      methods = "Peaks",
      coordinate_system = "1-based-closed"
    ),
    "Sample identities"
  )
  expect_equal(
    EvaluateBenchmark(
      s,
      "atac",
      list(counts = m, sample = s$sample),
      methods = "Peaks",
      sample.by = "sample",
      coordinate_system = "1-based-closed"
    )$summary$recount_agreement,
    1
  )
  x <- RunBenchmark(
    s,
    "atac",
    "StreamingLSI",
    gold_standard = "truth",
    n = 5L,
    k_graph = 3L,
    seed = 11L,
    verbose = FALSE,
    skip_failed = FALSE
  )
  native <- RunStreamingLSI(s, n = 5L, seed = 11L, verbose = FALSE)
  z <- EvaluateBenchmark(
    native,
    "atac",
    "truth",
    methods = "StreamingLSI",
    k_graph = 3L
  )
  expect_equal(x$summary$celltype_purity, z$summary$celltype_purity)
  expect_equal(x$provenance$withheld, "truth")
  expect_equal(EvaluateBenchmark(x, gold_standard = "truth")$metrics, x$metrics)
  expect_equal(EvaluateBenchmark(x)$metrics, x$metrics)
  results <- EvaluateBenchmark(
    native,
    "atac",
    "truth",
    methods = c("StreamingLSI", "LSI"),
    k_graph = 3L,
    skip_failed = TRUE
  )
  expect_match(results$summary$status[2], "failed")
  other <- native
  other$sample <- rev(unname(other$sample))
  for (sources in list(
    list(a = native, b = other),
    list(a = other, b = native)
  )) {
    expect_error(
      EvaluateBenchmark(
        sources,
        "atac",
        "truth",
        tool_name = ListResults(native, "atac")$key[
          ListResults(native, "atac")$method == "StreamingLSI"
        ],
        batch = "sample",
        skip_failed = TRUE
      ),
      "Conflicting evaluation field"
    )
  }
  corrupted <- x
  corrupted$artifacts$evaluation_labels$celltype[1] <- "changed"
  expect_error(EvaluateBenchmark(corrupted), "labels have changed")
  expect_equal(
    dim(x$artifacts$raw_predictions$StreamingLSI$embedding),
    c(30, 5)
  )
  expect_true(all(
    c(
      "MACS2",
      "Recount",
      "StreamingLSI",
      "LSI",
      "GeneActivity",
      "edgeR",
      "MotifEnrichment",
      "Footprint",
      "Cicero"
    ) %in%
      ListMethods("atac", benchmark_only = TRUE)$method
  ))
})

test_that("ATAC evaluation respects nested identity, coordinate systems and replicate failures", {
  x <- data.frame(
    chr = "chr1",
    start = 1,
    end = 20,
    coordinate_system = "0-based-half-open"
  )
  y <- transform(x, coordinate_system = "1-based-closed")
  r <- EvaluateBenchmark(
    x,
    "atac",
    y,
    scenario = "peak_calling",
    genome = "hg38",
    min_overlap = 1
  )
  expect_equal(r$summary$recall, 0)
  peaks <- paste0("chr1-", 1:4, "-", 1:4)
  p <- data.frame(
    peak = rev(peaks),
    score = 4:1,
    chr = "1",
    start = 1:4,
    end = 1:4
  )
  labels <- stats::setNames(c(1, 1, 0, 0), peaks)
  expect_error(
    EvaluateBenchmark(
      p,
      "atac",
      labels,
      scenario = "dar",
      genome = "hg38",
      coordinate_system = "1-based-closed"
    ),
    "contradict"
  )
  z <- matrix(1:12, 4, dimnames = list(peaks, letters[1:3]))
  eval <- function(a, b = z, ...) {
    EvaluateBenchmark(
      a,
      "atac",
      b,
      scenario = "quantification",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      ...
    )
  }
  expect_error(eval(list(counts = structure(z, genome = "hg19"))), "mismatch")
  expect_error(eval(list(counts = structure(z, truncated = TRUE))), "Truncated")
  expect_error(
    eval(list(counts = z, sample = c(a = "1", b = "2", b = "3"))),
    "unique"
  )
  expect_error(eval(z, replicates = list(Prediction = list(z))), "not used")
  e <- data.frame(
    Peak1 = peaks[1:3],
    Peak2 = peaks[2:4],
    coaccess = c(.9, .3, .1)
  )
  run <- function(p, ...) {
    EvaluateBenchmark(
      p,
      "atac",
      e[1, ],
      scenario = "coaccessibility",
      genome = "hg38",
      coordinate_system = "1-based-closed",
      candidate_edges = e,
      top_k = 1,
      skip_failed = TRUE,
      ...
    )
  }
  fail <- transform(e, Peak1 = "bad")
  for (tested in list(
    run(list(ok = e, bad = fail)),
    run(list(ok = e, bad = e), replicates = list(bad = list(fail))),
    run(list(ok = e, bad = list(connections = e, scenario = "dar")))
  )) {
    expect_equal(tested$summary$AUPRC[1], 1)
    expect_true(is.na(tested$summary$AUPRC[2]))
    expect_match(tested$summary$status[2], "failed")
  }
})

test_that("ATAC thresholds and single-class references have explicit scoring semantics", {
  p <- data.frame(
    feature = c("x", "y", "z"),
    score = c(.9, .2, .1),
    pvalue = c(.01, .02, .9)
  )
  y <- c(x = 1, y = 0, z = 0)
  res <- EvaluateBenchmark(
    p,
    "atac",
    y,
    scenario = "motif",
    genome = "hg38",
    score_threshold = .8
  )
  expect_equal(res$summary$precision, 1)
  expect_equal(
    EvaluateBenchmark(
      res,
      gold_standard = y,
      score_threshold = 1
    )$summary$recall,
    0
  )
  f <- EvaluateBenchmark(
    c(A = .1),
    "atac",
    c(A = 1),
    scenario = "footprint",
    genome = "hg38"
  )
  expect_false(any(f$metrics$ranking))
  expect_equal(f$summary$evaluation_status, "unscorable")
})

test_that("sample assignments, nested coordinates and replicate groups survive re-evaluation", {
  ids <- paste0("chr1-", seq(1, 31, 10), "-", seq(10, 40, 10))
  m <- matrix(1:16, 4, dimnames = list(ids, letters[1:4]))
  ev <- function(p, y, kind = "quantification", ...) {
    EvaluateBenchmark(
      p,
      "atac",
      y,
      scenario = kind,
      genome = "hg38",
      coordinate_system = "1-based-closed",
      top_k = 1,
      ...
    )
  }
  samples <- c(a = "x", b = "x", c = "y", d = "y")
  ref <- list(counts = m, sample = samples)
  bad <- list(
    counts = m,
    sample = stats::setNames(rev(samples), names(samples))
  )
  expect_error(ev(bad, ref, sample.by = samples), "Sample identities")
  x <- ev(m, ref, sample.by = samples)
  expect_error(EvaluateBenchmark(x, gold_standard = bad), "Sample identities")
  expect_equal(
    EvaluateBenchmark(x, gold_standard = ref)$summary$recount_agreement,
    1
  )
  expect_error(
    ev(list(counts = structure(m, coordinate_system = "0-based-half-open")), m),
    "common"
  )
  y <- data.frame(peak = ids, positive = c(1, 0, 1, 0))
  p <- data.frame(peak = ids, score = 4:1)
  expect_error(
    ev(transform(p, coordinate_system = "0-based-half-open"), y, "dar"),
    "matching"
  )
  bed <- paste0("chr1-", seq(0, 30, 10), "-", seq(10, 40, 10))
  bed_scores <- structure(
    stats::setNames(4:1, bed),
    coordinate_system = "0-based-half-open"
  )
  expect_equal(ev(bed_scores, y, "dar")$summary$feature_coverage, 1)
  names(bed_scores) <- ids
  expect_error(ev(bed_scores, y, "dar"), "matching")
  expect_error(
    ev(
      transform(
        p,
        coordinate_system = rep(c("1-based-closed", "0-based-half-open"), 2)
      ),
      y,
      "dar"
    ),
    "Conflicting"
  )
  pr <- list(results = p, scenario = "dar", receipt = list(group = "B"))
  for (z in list(
    within(pr, scenario <- "motif"),
    within(pr, receipt <- list(group = "T"))
  )) {
    expect_error(
      ev(pr, y, "dar", replicates = list(Prediction = list(z))),
      "replicate"
    )
  }
  skip_if_not_installed("GenomicRanges")
  gr <- GenomicRanges::GRanges(
    "chr1",
    IRanges::IRanges(seq(1, 31, 10), seq(10, 40, 10))
  )
  expect_error(
    ev(
      list(counts = m, ranges = gr, coordinate_system = "0-based-half-open"),
      m
    ),
    "Conflicting"
  )
})
