test_that("CNV classification separates rejected calls, continuous scores, clones and reference cells", {
  truth <- data.frame(
    cell = letters[1:5],
    label = c("N", "N", "T", "T", "N"),
    clone = c("a", "a", "b", "b", "c")
  )
  p <- list(
    cell_info = data.frame(
      cell = letters[4:1],
      prediction = c("gain", "gain", NA, "neutral"),
      score = c(4, 3, 2, 1),
      cluster = c(2, 2, 1, 1)
    ),
    reference_cells = "e"
  )
  x <- EvaluateBenchmark(
    list(full = p, hard = c(a = "N", b = "N", c = "T", d = "T")),
    "cnv",
    truth,
    positive = "T",
    class_map = c(gain = "T", neutral = "N")
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(x, plot_type = "cnv_heatmap")),
    "gtable"
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(x, plot_type = "clones")),
    "gtable"
  )
  expect_equal(x$summary$accuracy, c(.75, 1))
  expect_equal(x$summary$unclassified_rate, c(.25, 0))
  expect_equal(x$summary$macro_f1, c(5 / 6, 1))
  expect_equal(x$summary$balanced_accuracy, c(.75, 1))
  expect_equal(x$summary$AUROC, c(1, NA))
  expect_equal(x$summary$AUPRC, c(1, NA))
  expect_equal(x$summary$clone_ARI, c(1, NA))
  expect_equal(x$summary$clone_NMI, c(1, NA))
  expect_equal(x$summary$n_expected, c(4, 4))
  expect_equal(x$artifacts$excluded_reference_cells, "e")
  expect_equal(x$metrics, EvaluateBenchmark(x)$metrics)
  expect_equal(x$metrics, EvaluateBenchmark(x, gold_standard = truth)$metrics)
  expect_false(any(
    x$metrics$category %in% c("region", "breakpoint", "profile")
  ))
  expect_error(
    EvaluateBenchmark(p, "cnv", truth[5, ]),
    "No shared CNV cell identifiers"
  )
  expect_error(
    EvaluateBenchmark(
      list(prediction = c(e = "N"), reference_cells = "e"),
      "cnv",
      truth[5, ]
    ),
    "No test cells"
  )
  expect_error(EvaluateBenchmark(c(a = "x", a = "y"), "cnv", truth), "unique")
  expect_error(EvaluateBenchmark(p, "cnv", truth, class_map = "N"), "mapping")
  p$cell_info$score <- c(1, 1, 0, 0)
  expect_false("AUROC" %in% EvaluateBenchmark(p, "cnv", truth)$metrics$metric)
  expect_equal(
    unname(benchmark_binary_ranking(
      c(1, 1, 2, 2),
      c(TRUE, FALSE, FALSE, TRUE)
    )),
    c(.5, .5)
  )
})

test_that("CNV state recovery uses common genomic bases and contiguous events", {
  truth <- data.frame(
    cell = "a",
    chr = "chr1",
    start = c(1, 6),
    end = c(5, 10),
    state = c("gain", "loss")
  )
  pred <- list(
    segments = data.frame(
      cell = "a",
      chr = "1",
      start = c(0, 4),
      end = c(4, 10),
      state = c("gain", "loss")
    ),
    genome = "GRCh38",
    coordinate_system = "0-based-half-open"
  )
  run <- function(p, ...) {
    EvaluateBenchmark(
      p,
      "cnv",
      truth,
      genome = "hg38",
      coordinate_system = "1-based-closed",
      ...
    )
  }
  x <- run(pred, breakpoint_tolerance = 1)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(x, plot_type = "segments")),
    "gtable"
  )
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(x, plot_type = "cnv_heatmap")),
    "gtable"
  )
  expect_equal(x$summary$length_weighted_agreement, .9)
  expect_equal(x$summary$segment_overlap, (.8 + 5 / 6) / 2)
  expect_equal(x$summary$gain_F1, 8 / 9)
  expect_equal(x$summary$loss_F1, 10 / 11)
  expect_equal(x$summary$breakpoint_F1, 1)
  expect_equal(x$summary$breakpoint_distance, 1)
  expect_equal(run(pred)$summary$breakpoint_F1, 0)
  expect_equal(x$summary$region_coverage, 1)
  expect_equal(x$metrics, EvaluateBenchmark(x)$metrics)
  expect_equal(x$metrics, EvaluateBenchmark(x, gold_standard = truth)$metrics)
  pred$segments$start[2] <- 5
  y <- run(pred)
  expect_equal(y$summary$region_coverage, .9)
  expect_true(is.na(y$summary$breakpoint_distance))
  expect_equal(y$summary$breakpoint_recall, 0)
  pred$segments$start[2] <- 3
  expect_error(run(pred), "Overlapping")
  pred$genome <- "hg19"
  expect_error(run(pred), "mismatch")
  expect_error(
    EvaluateBenchmark(truth, "cnv", truth, genome = "hg38"),
    "coordinate_system"
  )
  expect_error(
    EvaluateBenchmark(
      truth,
      "cnv",
      truth,
      coordinate_system = "1-based-closed"
    ),
    "genome"
  )
  expect_error(run(transform(truth, cell = "b")), "shared")
  truth <- transform(truth, start = 1, end = 1500000000, chr = c(1, 2))
  z <- run(truth)
  expect_equal(
    z$metrics$n_evaluated[z$metrics$metric == "length_weighted_agreement"],
    3e9
  )
})

test_that("CNV profiles require named aligned bins, build and explicit state thresholds", {
  m <- matrix(
    c(-1, 0, 1, 1, 0, -1),
    3,
    dimnames = list(LETTERS[1:3], letters[1:2])
  )
  bins <- data.frame(
    chr = 1,
    start = c(1, 11, 21),
    end = c(10, 20, 30),
    bin_id = LETTERS[1:3]
  )
  x <- list(cnv_matrix = m[3:1, 2:1], bin_info = bins, genome = "hg38")
  truth <- list(profile = m, genome = "hg38")
  y <- EvaluateBenchmark(x, "cnv", truth)
  expect_equal(y$summary$profile_correlation, 1)
  expect_s3_class(
    ggplot2::ggplotGrob(BenchmarkPlot(y, plot_type = "cnv_heatmap")),
    "gtable"
  )
  expect_equal(y$summary$profile_coverage, 1)
  expect_false("gain_F1" %in% y$metrics$metric)
  truth$segments <- transform(
    bins,
    cell = "a",
    state = c("loss", "neutral", "gain")
  )
  z <- EvaluateBenchmark(
    x,
    "cnv",
    truth,
    thresholds = c(-.5, .5),
    coordinate_system = "1-based-closed"
  )
  expect_equal(z$summary$length_weighted_agreement, 1)
  expect_equal(z$summary$breakpoint_F1, 1)
  x$genome <- "mm10"
  expect_error(
    EvaluateBenchmark(x, "cnv", list(profile = m, genome = "hg19")),
    "mismatch"
  )
})

test_that("names and reference identities cannot silently alter CNV cohorts", {
  y <- c(a = "diploid", b = "diploid", c = "aneuploid", d = "aneuploid")
  p <- list(
    cell = names(y),
    prediction = rev(y),
    score = c(d = .9, c = .8, b = .1, a = 0),
    cluster = c(c = 2, b = 1, a = 1, d = 2)
  )
  z <- EvaluateBenchmark(
    p,
    "cnv",
    list(prediction = y, cluster = c(a = 1, b = 1, c = 2, d = 2))
  )
  expect_equal(z$summary$AUROC, 1)
  expect_equal(z$summary$accuracy, 1)
  expect_equal(z$summary$clone_ARI, 1)
  expect_error(
    EvaluateBenchmark(list(cell = names(y), prediction = y[1:2]), "cnv", y),
    "one prediction"
  )
  expect_error(
    EvaluateBenchmark(
      list(prediction = y, score = c(c = 1, b = 2, b = 3, d = 4)),
      "cnv",
      y
    ),
    "unique"
  )
  bad <- list(prediction = y, reference_cells = names(y), score = "wrong")
  result <- EvaluateBenchmark(
    list(ok = y, bad = bad),
    "cnv",
    y,
    skip_failed = TRUE
  )
  expect_equal(result$summary$n_expected[1], 4)
  expect_equal(result$runs$evaluation_status, c("success", "failed"))
  good <- list(prediction = y, reference_cells = c("a", "b"))
  result <- EvaluateBenchmark(list(ok = y, good = good), "cnv", y)
  expect_equal(
    EvaluateBenchmark(
      result,
      gold_standard = y,
      methods = "ok"
    )$summary$n_expected,
    2
  )
  result$artifacts$excluded_reference_cells <- "c"
  expect_error(EvaluateBenchmark(result, gold_standard = y), "selection")
})

test_that("CNV breakpoints respect evaluable intervals and profile coordinates", {
  sg <- data.frame(
    chr = "chr1",
    start = c(1, 51),
    end = c(50, 100),
    cell = "a",
    state = c("gain", "loss")
  )
  run <- function(p) {
    EvaluateBenchmark(
      p,
      "cnv",
      sg,
      genome = "hg38",
      coordinate_system = "1-based-closed",
      breakpoint_tolerance = 101
    )
  }
  expect_equal(
    run(rbind(sg, transform(sg, chr = "chr2")))$summary$breakpoint_F1,
    1
  )
  expect_equal(
    run(transform(
      sg,
      start = start + 101,
      end = end + 101
    ))$summary$breakpoint_F1,
    0
  )
  mat <- matrix(1:5, 5, dimnames = list(LETTERS[1:5], "a"))
  b <- data.frame(bin_id = rownames(mat), chr = 1, start = 1:5, end = 1:5)
  expect_error(
    EvaluateBenchmark(
      list(profile = mat, bin_info = transform(b, chr = 2)),
      "cnv",
      list(profile = mat, bin_info = b),
      genome = "hg38",
      coordinate_system = "1-based-closed"
    ),
    "bin coordinates"
  )
})

test_that("a coordinate failure cannot change the common CNV testing cohort", {
  mat <- matrix(1:12, 3, dimnames = list(LETTERS[1:3], letters[1:4]))
  bins <- data.frame(bin_id = rownames(mat), chr = 1, start = 1:3, end = 1:3)
  ok <- list(
    profile = mat,
    bin_info = bins,
    genome = "hg38",
    coordinate_system = "1-based-closed"
  )
  bad <- utils::modifyList(
    ok,
    list(bin_info = transform(bins, chr = 2), reference_cells = colnames(mat))
  )
  z <- EvaluateBenchmark(
    list(ok = ok, bad = bad),
    "cnv",
    ok,
    skip_failed = TRUE
  )
  expect_equal(z$summary$n_expected[1], 4)
  expect_equal(z$runs$evaluation_status, c("success", "failed"))
  expect_equal(
    EvaluateBenchmark(z, gold_standard = ok, methods = "ok")$summary$n_expected,
    4
  )
  ok$bin_info$chr[1] <- NA_real_
  expect_error(EvaluateBenchmark(ok, "cnv", ok), "Incomplete CNV bin")
})

test_that("segment IoU is clipped at gaps and boundaries of the independent reference", {
  ref <- data.frame(
    cell = "a",
    chr = 1,
    start = c(1, 6),
    end = c(5, 10),
    state = c("gain", "loss")
  )
  score <- function(x) {
    EvaluateBenchmark(
      x,
      "cnv",
      ref,
      genome = "hg38",
      coordinate_system = "1-based-closed"
    )$summary$segment_overlap
  }
  expect_equal(score(transform(ref, end = c(5, 100))), 1)
  expect_equal(score(transform(ref[1, ], end = 100)), .25)
  ref <- transform(ref, start = c(1, 51), end = c(5, 55), state = "gain")
  expect_equal(score(transform(ref[1, ], end = 55)), 1)
})
