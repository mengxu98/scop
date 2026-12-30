test_that("diagnostic matrices distinguish abstentions from observed labels", {
  y <- c(a = "A", b = "A", c = "B", d = "B")
  call <- list(
    cells = names(y),
    prediction = c("A", "A", "Unassigned", "B"),
    assigned = c(TRUE, FALSE, TRUE, TRUE)
  )
  result <- EvaluateBenchmark(call, "annotation", y)
  tab <- BenchmarkPlot(result, plot_type = "confusion")$data
  diagonal <- as.character(tab$truth) == as.character(tab$predicted)
  expect_equal(tab$proportion[diagonal], c(.5, .5))
  expect_equal(sum(tab$proportion[tab$predicted == "Unassigned"]), .5)
  expect_equal(sum(tab$proportion[tab$predicted == "Unassigned.1"]), .5)
  expect_equal(sum(tab$proportion), 2)
  expect_equal(mean(tab$proportion[diagonal]), result$summary$accuracy)
  call$assigned <- NULL
  tab <- BenchmarkPlot(
    EvaluateBenchmark(call, "annotation", y),
    plot_type = "confusion"
  )$data
  expect_equal(sum(tab$proportion[tab$predicted == "Unassigned"]), .5)

  truth <- data.frame(
    cell = letters[1:4],
    label = c("N", "N", "T", "T"),
    clone = c("a", "a", "b", "b")
  )
  x <- list(
    cell_info = data.frame(
      cell = truth$cell,
      prediction = truth$label,
      cluster = c("Unassigned", NA, "2", "2")
    )
  )
  r <- EvaluateBenchmark(x, "cnv", truth, positive = "T")
  d <- BenchmarkPlot(r, plot_type = "clones")$data
  expect_equal(d$Freq[d$reference == "a" & d$clone == "Unassigned"], 1L)
  expect_equal(d$Freq[d$reference == "a" & d$clone == "Unassigned.1"], 1L)
  expect_equal(sum(d$Freq), nrow(truth))
})

test_that("probability and class panels report only their measured support", {
  y <- c(a = "A", b = "B", c = "B", d = "A")
  p <- rbind(
    a = c(A = .8, B = .2),
    b = c(A = .25, B = .75),
    c = c(A = .4, B = .6),
    d = c(A = .2, B = .8)
  )
  x <- list(
    cells = names(y),
    prediction = c("A", "B", "B", "B"),
    probabilities = p
  )
  r <- EvaluateBenchmark(
    list(calibrated = x, labels = y),
    "annotation",
    y,
    calibration_bins = 5
  )
  plot <- BenchmarkPlot(r, plot_type = "calibration")
  expect_equal(sum(plot$data$n), 4)
  expect_match(plot$labels$caption, "labels")
  expect_equal(unique(as.character(plot$data$method)), "calibrated")
  expect_equal(
    with(plot$data, weighted.mean(abs(accuracy - confidence), n)),
    r$summary$ECE[1]
  )
  expect_error(
    BenchmarkPlot(r, plot_type = "calibration", methods = "labels"),
    "calibration"
  )
  by_class <- BenchmarkPlot(
    r,
    plot_type = "per_class",
    per_class_metric = "recall",
    top_n = 1L,
    show_values = FALSE
  )
  expect_equal(nrow(by_class$data), 2L)
  expect_length(by_class$layers, 1L)
  expect_match(by_class$labels$subtitle, "1 of 2")
  expect_error(
    BenchmarkPlot(r, plot_type = "per_class", top_n = 0),
    "top_n"
  )
})

test_that("network panels require finite panel data and preserve threshold-based average precision", {
  edges <- data.frame(source = "TF", target = c("G1", "G2", "G3"), weight = 3:1)
  score <- function(i) {
    EvaluateBenchmark(
      list(Net = edges),
      "grn",
      edges[i, 1:2],
      candidate_edges = edges,
      top_k = 2
    )
  }
  r <- score(1:3)
  expect_error(BenchmarkPlot(r, plot_type = "roc"), "evaluable ROC")
  expect_s3_class(
    patchwork::patchworkGrob(BenchmarkPlot(r, plot_type = "pr_roc")),
    "gtable"
  )
  mixed <- score(2:3)
  pr <- BenchmarkPlot(mixed, plot_type = "pr")
  expect_true(any(vapply(
    pr$layers,
    function(x) inherits(x$geom, "GeomStep"),
    logical(1)
  )))
  expect_equal(
    sum(diff(pr$data$recall) * pr$data$precision[-1]),
    mixed$summary$AUPRC
  )
  expect_equal(mixed$summary$AUPRC, 7 / 12)
  top <- BenchmarkPlot(mixed, plot_type = "top_k", metrics = "recall_topK")
  expect_equal(top$data$value, mixed$summary$recall_topK)
  expect_error(
    BenchmarkPlot(mixed, plot_type = "top_k", metrics = "AUPRC"),
    "metrics"
  )
})

test_that("spatial composition panels keep sample alignment and track missing estimates", {
  truth <- rbind(
    first = c(A = .8, B = .2),
    second = c(A = .1, B = .9),
    third = c(A = .55, B = .45)
  )
  pred <- truth
  pred[1, 1] <- NA
  r <- EvaluateBenchmark(pred, "deconvolution", truth)
  xy <- rbind(
    third = c(x = 7, y = 2),
    first = c(x = 3, y = 0),
    second = c(x = 5, y = 8)
  )
  spatial <- function(coords) {
    BenchmarkPlot(
      r,
      plot_type = "spatial",
      coordinates = coords,
      cell_type = "A"
    )
  }
  plot <- spatial(xy)
  expect_equal(plot$data$x, c(3, 5, 7))
  expect_equal(plot$data$predicted, c(NA, .1, .55))
  expect_error(spatial(xy[-2, ]), "coordinates")
  expect_error(spatial(xy * NA_real_), "finite")
  expect_error(BenchmarkPlot(r, plot_type = "spatial"), "cell_type")
  residual <- BenchmarkPlot(r, plot_type = "residual")
  expect_equal(residual$data$residual[1], -.8)
  expect_match(residual$labels$caption, "missing")
  comp <- BenchmarkPlot(r, plot_type = "composition", top_n = 2)
  expect_equal(nrow(comp$data), 8L)
  expect_equal(sum(comp$data$predicted[comp$data$method == "Reference"]), 2)
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
})

test_that("multiome diagnostics show matching scores and do not presume a held-out design", {
  pairs <- c(r1 = "a3", r2 = "a1", r3 = "a2")
  r <- EvaluateBenchmark(
    pairs,
    "multiome",
    pairs,
    scenario = "matching",
    pairing = "same_nucleus",
    identity_masked = TRUE
  )
  plot <- BenchmarkPlot(r, plot_type = "bar")
  expect_true("top1" %in% as.character(plot$data$metric))
  expect_equal(plot$data$value[as.character(plot$data$metric) == "top1"], 1)
  expect_error(
    BenchmarkPlot(r, plot_type = "prediction"),
    "prediction scenario"
  )
  y <- matrix(1:9, 3, dimnames = list(LETTERS[1:3], letters[1:3]))
  predicted <- EvaluateBenchmark(
    y,
    "multiome",
    y,
    pairing = "same_cell",
    scenario = "prediction",
    direction = "atac_to_rna"
  )
  recovery <- BenchmarkPlot(predicted, plot_type = "prediction")
  expect_false(grepl("held.out", recovery$labels$title, ignore.case = TRUE))
  expect_equal(recovery$data$Spearman, rep(1, 3))
})
