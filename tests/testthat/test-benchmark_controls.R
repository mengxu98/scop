test_that("balanced random labels and cell states score near their known null probabilities", {
  withr::local_seed(101)
  ids <- paste0("cell", seq_len(400L))
  y <- stats::setNames(rep(LETTERS[1:4], each = 100), ids)
  pred <- stats::setNames(sample(y), ids)
  z <- EvaluateBenchmark(
    list(exact = rev(y), random = pred, wrong = stats::setNames(rev(y), ids)),
    "annotation",
    y
  )
  expect_equal(z$summary$accuracy[c(1, 3)], c(1, 0))
  expect_equal(z$summary$accuracy[2], mean(pred == y))
  expect_lt(abs(z$summary$accuracy[2] - .25), 4 * sqrt(.25 * .75 / length(y)))
  spatial <- EvaluateBenchmark(
    list(exact = rev(y), random = pred),
    "spatial",
    y
  )
  expect_equal(spatial$summary$ARI[1], 1)
  expect_lt(abs(spatial$summary$ARI[2]), .03)
  crossed <- stats::setNames(rep(LETTERS[1:4], 100), ids)
  expect_lt(EvaluateBenchmark(crossed, "spatial", y)$summary$ARI, 0)
  state <- stats::setNames(rep(c("diploid", "aneuploid"), each = 200), ids)
  guesses <- stats::setNames(sample(state), ids)
  fit <- EvaluateBenchmark(
    list(
      exact = rev(state),
      random = guesses,
      opposite = stats::setNames(rev(state), ids)
    ),
    "cnv",
    state
  )
  expect_equal(fit$summary$balanced_accuracy[c(1, 3)], c(1, 0))
  expect_equal(fit$summary$accuracy[2], mean(guesses == state))
  expect_lt(
    abs(fit$summary$balanced_accuracy[2] - .5),
    4 * sqrt(.25 / length(state))
  )
})

test_that("random mixtures and independent pathway signals have lower agreement than exact reconstructions", {
  withr::local_seed(102)
  ids <- paste0("sample", seq_len(120L))
  generate <- function() {
    x <- matrix(stats::rexp(120 * 8), 120L, dimnames = list(ids, LETTERS[1:8]))
    x / rowSums(x)
  }
  x <- generate()
  y <- generate()
  deconv <- EvaluateBenchmark(
    list(exact = x[120:1, 8:1], random = y),
    "deconvolution",
    x
  )
  expect_equal(
    deconv$summary$RMSE,
    c(0, sqrt(mean((x - y)^2))),
    tolerance = 1e-12
  )
  expect_lt(abs(deconv$summary$Pearson[2]), .2)
  swapped <- cbind(A = seq(0, 1, length.out = 120))
  swapped <- cbind(swapped, B = 1 - swapped[, 1])
  rownames(swapped) <- ids
  expect_equal(
    EvaluateBenchmark(1 - swapped, "deconvolution", swapped)$summary$Pearson,
    -1
  )
  a <- t(x)
  shuffled <- t(y)
  activity <- EvaluateBenchmark(
    list(exact = a[8:1, 120:1], random = shuffled, opposite = -a),
    "metabolism",
    a
  )
  expect_equal(activity$summary$feature_spearman[c(1, 3)], c(1, -1))
  expect_lt(abs(activity$summary$feature_spearman[2]), .2)
  expect_lt(abs(activity$summary$sample_spearman[2]), .2)
})

test_that("network and communication controls recover known prevalence and overlap", {
  withr::local_seed(103)
  n <- 500L
  full <- data.frame(source = "TF", target = paste0("gene", seq_len(n)))
  positive <- seq_len(100L)
  gold <- full[positive, ]
  score <- seq_len(n)
  random <- sample(score)
  pred <- list(
    exact = transform(full, score = rev(score)),
    random = transform(full, score = random),
    inverted = transform(full, score = score),
    tied = transform(full, score = 1)
  )
  fit <- EvaluateBenchmark(
    pred,
    "grn",
    gold,
    candidate_edges = full,
    top_k = length(positive)
  )
  expect_equal(fit$summary$AUROC[c(1, 3, 4)], c(1, 0, .5))
  expect_equal(fit$summary$AUPRC[4], length(positive) / n)
  expect_equal(
    fit$summary$AUROC[2],
    mean(outer(random[positive], random[-positive], ">"))
  )
  expect_lt(
    abs(fit$summary$AUROC[2] - .5),
    4 * sqrt((n + 1) / (12 * 100 * 400))
  )
  lr <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = full$target,
    receptor = "R"
  )
  draw <- sample.int(n, length(positive))
  r <- EvaluateBenchmark(
    list(
      exact = lr[rev(positive), ],
      random = lr[draw, ],
      unrelated = lr[positive + 100L, ]
    ),
    "ccc",
    lr[positive, ]
  )
  expect_equal(r$summary$F1, c(1, mean(draw %in% positive), 0))
  expect_lt(abs(r$summary$F1[2] - .2), 4 * sqrt(.2 * .8 / 100 * 400 / 499))
})

test_that("matched width null peaks and shuffled pairs keep their evaluation universe", {
  withr::local_seed(104)
  n <- 100L
  start <- seq(1L, by = 1000L, length.out = n)
  intervals <- data.frame(
    chr = "1",
    start = start,
    end = start + sample(40:120, n, TRUE)
  )
  shift <- sample(200:600, n, TRUE)
  wrong <- transform(intervals, start = start + shift, end = end + shift)
  peak <- EvaluateBenchmark(
    list(exact = intervals[n:1, ], random = wrong),
    "atac",
    intervals,
    scenario = "peak_calling",
    genome = "hg38",
    coordinate_system = "1-based-closed"
  )
  expect_equal(peak$summary$F1, c(1, 0))
  pool <- data.frame(chr = "1", start = 1:500 * 1000, end = 1:500 * 1000 + 100)
  selected <- sample.int(500, 100)
  draw <- sample.int(500, 100)
  null <- EvaluateBenchmark(
    pool[draw, ],
    "atac",
    pool[selected, ],
    scenario = "peak_calling",
    genome = "hg38",
    coordinate_system = "1-based-closed"
  )
  expect_equal(null$summary$F1, mean(draw %in% selected))
  expect_lt(abs(null$summary$F1 - .2), 4 * sqrt(.2 * .8 / 100 * 400 / 499))
  cells <- stats::setNames(paste0("a", 1:n), paste0("r", 1:n))
  d <- 1 - diag(n)
  dimnames(d) <- list(names(cells), unname(cells))
  permutation <- sample.int(n)
  shuffled <- d[, permutation]
  colnames(shuffled) <- colnames(d)
  fit <- EvaluateBenchmark(
    list(exact = d[n:1, n:1], random = shuffled),
    "multiome",
    cells,
    scenario = "matching",
    pairing = "same_nucleus",
    identity_masked = TRUE,
    top_k = 5
  )
  expect_equal(fit$summary$top1, c(1, mean(permutation == seq_len(n))))
  expect_lte(fit$summary$top1[2], .05)
  expect_equal(fit$summary$FOSCTTM[1], 0)
  expect_lt(abs(fit$summary$FOSCTTM[2] - .5), .05)
})

test_that("label-separated embeddings lose type structure after shuffling", {
  withr::local_seed(105)
  x <- matrix(
    stats::rnorm(240L, sd = .01),
    120L,
    dimnames = list(paste0("cell", 1:120), c("x", "y"))
  )
  meta <- data.frame(
    type = rep(1:3, each = 40),
    batch = rep(1:2, 60),
    row.names = rownames(x)
  )
  x[, 1] <- x[, 1] + meta$type
  shuffled <- x[sample.int(nrow(x)), ]
  rownames(shuffled) <- rownames(x)
  confounded <- x
  confounded[, 1] <- meta$batch * 10 + x[, 2]
  fit <- EvaluateBenchmark(
    list(
      exact = list(embedding = x),
      random = list(embedding = shuffled),
      separated = list(embedding = confounded)
    ),
    "integration",
    metadata = meta,
    batch = "batch",
    celltype = "type",
    perplexity = 5,
    k_graph = 5
  )
  expect_gt(fit$summary$celltype_ASW[1], .95)
  expect_lt(fit$summary$celltype_ASW[2], .6)
  expect_lt(fit$summary$batch_ASW_mixing[3], .05)
  expect_gt(fit$summary$batch_ASW_mixing[1], .9)
})
