test_that("annotation distinguishes genuine class names from rejected assignments", {
  sample_cells <- function(n, prefix) {
    x <- cbind(
      matrix(rep(c(90, 3, 1, 1, 1, 1), n[1]), 6),
      matrix(rep(c(2, 90, 1, 1, 1, 1), n[2]), 6)
    )
    dimnames(x) <- list(paste0("g", 1:6), paste0(prefix, seq_len(ncol(x))))
    s <- SeuratObject::CreateSeuratObject(
      counts = Matrix::Matrix(x, sparse = TRUE)
    )
    s$label <- rep(c("unreliable", "unknown"), n)
    Seurat::NormalizeData(s, verbose = FALSE)
  }
  ref <- sample_cells(c(3, 3), "r")
  q <- sample_cells(c(3, 1), "q")
  fit <- function(n) {
    RunBenchmark(
      q,
      "annotation",
      "knn",
      reference = ref,
      reference_label = "label",
      gold_standard = "label",
      k = 1,
      features = rownames(q),
      filter_lowfreq = n,
      verbose = FALSE
    )
  }
  ok <- fit(0)
  bad <- fit(5)
  expect_equal(ok$summary$accuracy, 1)
  expect_equal(ok$summary$coverage, 1)
  expect_equal(bad$summary$unassigned_rate, 1)
  expect_equal(bad$summary$coverage, 0)
  expect_equal(bad$summary$accuracy, 0)
  expect_equal(bad$summary$balanced_accuracy, 0)
  expect_equal(bad$summary$weighted_f1, 0)
  expect_equal(EvaluateBenchmark(bad)$summary$accuracy, 0)
  expect_equal(sum(bad$artifacts$confusion[[1]]), 4)
  truth <- c(a = "A", b = "A", c = "B", d = "C")
  partial <- EvaluateBenchmark(
    c(a = "A", b = "B", d = "C"),
    "annotation",
    truth,
    rare_threshold = .3
  )
  expect_equal(partial$summary$weighted_f1, 7 / 12)
  expect_equal(partial$summary$balanced_accuracy, .5)
  expect_equal(partial$summary$rare_recall, .5)
  no_match <- EvaluateBenchmark(
    c(x = "A"),
    "annotation",
    truth,
    retain_predictions = FALSE
  )
  expect_identical(
    EvaluateBenchmark(no_match)$runs$evaluation_status,
    "unscorable"
  )
  native <- RunCellAnnotation(
    q,
    "knn",
    ref,
    "label",
    k = 1,
    features = rownames(q),
    tool_name = "K",
    verbose = FALSE
  )
  native@tools$K$assigned[1] <- FALSE
  expect_error(
    GetResult(native, task = "annotation", tool_name = "K"),
    "assignment|invalid|usable|stale"
  )
})

test_that("reordering composition axes leaves scores and aligned estimates identical", {
  truth <- rbind(
    s1 = c(A = .8, B = .1, C = .1),
    s2 = c(A = .1, B = .7, C = .2),
    s3 = c(A = .25, B = .25, C = .5),
    s4 = c(A = .1, B = .5, C = .4)
  )
  pred <- truth
  pred[, 1:2] <- pred[, 1:2] +
    rep(c(.013, -.025, -.011, .035), 2) *
      rep(c(1, -1), each = 4)
  score <- function(x, y, scale) {
    EvaluateBenchmark(
      x,
      "deconvolution",
      y,
      prediction_scale = scale,
      truth_scale = scale
    )
  }
  for (scale in c("proportion", "abundance")) {
    sizes <- if (scale == "abundance") c(3.75, 82.6, 72, 107.21) else 1
    x <- pred * sizes
    y <- truth * sizes
    ref <- score(x, y, scale)
    permuted <- y[c(3, 2, 4, 1), 3:1]
    alt <- score(x[4:1, c(2, 3, 1)], permuted, scale)
    expect_identical(alt$artifacts$evaluation_reference, permuted)
    expect_identical(alt$provenance$solution, ref$provenance$solution)
    expect_identical(alt$metrics$value, ref$metrics$value)
    expect_identical(alt$predictions, ref$predictions)
    expect_identical(EvaluateBenchmark(alt)$metrics$value, ref$metrics$value)
  }
})

test_that("deconvolution checks mass before matching and preserves both JS definitions", {
  truth <- rbind(x = c(A = .8, B = .2), y = c(A = .8, B = .2))
  pred <- truth[, 2:1]
  colnames(pred) <- colnames(truth)
  score <- function(p, ...) EvaluateBenchmark(p, "deconvolution", truth, ...)
  swapped <- score(pred)
  expect_equal(swapped$summary$RMSE, .6)
  expect_equal(swapped$summary$JSD, .278071905112638, tolerance = 1e-13)
  expect_equal(swapped$summary$celltype_JS_distance, 0)
  expect_equal(score(truth[2:1, 2:1])$summary$RMSE, 0)
  expect_equal(score(100 * truth, prediction_scale = "percent")$summary$RMSE, 0)
  abundance <- truth * c(30, 80)
  ab <- EvaluateBenchmark(
    abundance,
    "deconvolution",
    abundance,
    prediction_scale = "abundance",
    truth_scale = "abundance"
  )
  expect_equal(EvaluateBenchmark(ab, gold_standard = abundance)$summary$RMSE, 0)
  expect_error(score(cbind(truth, extra = 1)), "mass")
  expect_error(score(-truth), "non-negative")
  expect_error(score(t(truth)), "transposed|mass")
  expect_error(score(truth[c(1, 1), ]), "unique")
  expect_error(score(truth, sample_map = c(x = "y")), "one-to-one")
  pred[1, 1] <- pred[2, 2] <- NA_real_
  partial <- score(pred)
  expect_equal(partial$summary$coverage, .5)
  expect_equal(partial$summary$spot_coverage, 1)
  expect_equal(partial$summary$celltype_coverage, 1)
  pred <- truth
  pred[1, ] <- 0
  zero <- score(pred)
  expect_equal(zero$metrics$n_evaluated[zero$metrics$metric == "JSD"], 1)
  expect_equal(zero$runs$evaluation_status, "partial")
})

test_that("fixed and verified GRN candidate spaces survive independent re-evaluation", {
  e <- data.frame(source = "TF", target = LETTERS[1:5], weight = 10:6)
  gold <- e[c(1, 3), 1:2]
  fit <- function(x = e, ...) {
    EvaluateBenchmark(x, "grn", gold, candidate_edges = e, ...)
  }
  for (k in c(-1, 0, 1.5, Inf, NA)) {
    expect_error(fit(top_k = k), "top_k")
  }
  expect_equal(fit()$summary$AUPRC, 5 / 6)
  expect_equal(fit(transform(e, weight = factor(weight)))$summary$AUPRC, 5 / 6)
  expect_equal(fit(e[5:1, ])$summary$AUPRC, 5 / 6)
  expect_error(fit(transform(e, weight = "bad")), "numeric")
  expect_error(fit(negative_edges = gold), "both positive")
  initial <- fit(negative_edges = e[c(2, 4), ])
  neg <- e[5, ]
  replay <- EvaluateBenchmark(
    initial,
    gold_standard = gold,
    negative_edges = neg
  )
  direct <- fit(negative_edges = neg)
  expect_equal(replay$artifacts$n_universe, 3)
  expect_equal(replay$summary$AUROC, direct$summary$AUROC)
  expect_equal(replay$summary$EPR, 1.5)
  no_gold <- EvaluateBenchmark(e, "grn", gold, candidate_edges = e[c(2, 4), ])
  expect_identical(no_gold$runs$evaluation_status, "unscorable")
  expect_equal(no_gold$summary$candidate_coverage, 1)
  expect_equal(no_gold$summary$n_scored_edges, 2)
  expect_equal(fit(e[1:2, ], top_k = 4)$summary$precision_topK, .25)
  withr::local_seed(320)
  for (i in seq_len(12)) {
    y <- seq_len(12) %in% sample(1:12, 5)
    v <- sample(1:4, 12, TRUE)
    edges <- data.frame(
      source = "TF",
      target = as.character(seq_len(12)),
      weight = v
    )
    out <- benchmark_compute_grn_metrics(edges, edges[y, 1:2], top_k = 5)
    diff <- outer(v[y], v[!y], "-")
    auc <- mean((diff > 0) + .5 * (diff == 0))
    ap <- mean(vapply(which(y), function(j) mean(y[v >= v[j]]), numeric(1)))
    k <- sort(v, decreasing = TRUE)[5]
    count <- sum(y & v > k) + (5 - sum(v > k)) * mean(y[v == k])
    expect_equal(
      unname(out$summary[c("AUROC", "AUPRC", "precision_topK")]),
      c(auc, ap, count / 5),
      tolerance = 1e-14
    )
  }
})

test_that("CCC honors native exclusions, evidence type and usable interaction resolution", {
  gold <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    interaction_name = c("L1_R1", "L2_R2"),
    pvalue = .01,
    score = c(3, 2)
  )
  pred <- gold
  pred$ligand[2] <- NA_character_
  score <- function(x, ...) EvaluateBenchmark(x, "ccc", gold, ...)
  expect_equal(score(pred)$summary$F1, 1)
  lr <- score(pred, granularity = "lr_pair")
  expect_equal(lr$summary$F1, 2 / 3)
  expect_equal(lr$artifacts$filtering$n_missing_keys, 1L)
  expect_equal(
    score(
      transform(pred, native_retained = c(FALSE, TRUE)),
      score_threshold = 1
    )$summary$F1,
    2 / 3
  )
  expect_error(score(transform(pred, pvalue = "invalid")), "numeric")
  expect_error(
    score(transform(pred, pvalue = NA_real_, significance_basis = "pvalue")),
    "No usable"
  )
  expect_error(score(transform(pred, method = c("MDIC3", "LIANA"))), "separate")
  md <- score(transform(pred, method = "MDIC3"))
  expect_true(is.na(md$summary$F1))
  expect_identical(md$runs$evaluation_status, "unscorable")
  expect_identical(md$runs$reason, "association_scores_require_score_threshold")
  ranks <- transform(
    pred,
    specificity_rank = c(.03, .9),
    significance_basis = "not_tested",
    native_retained = TRUE
  )
  expect_equal(score(ranks)$summary$F1, 2 / 3)
  multi <- score(list(A = pred, B = pred), score_threshold = c(A = 1, B = 3))
  expect_equal(
    EvaluateBenchmark(multi, methods = "B", gold_standard = gold)$summary$F1,
    2 / 3
  )
})

test_that("domain matching is label invariant, and fitted K cannot be rewritten", {
  ids <- letters[1:8]
  truth <- stats::setNames(c("x", "x", "x", "y", "y", "x", "x", "y"), ids)
  score <- function(x, y = truth, ...) {
    EvaluateBenchmark(stats::setNames(x, ids), "spatial", y, ...)
  }
  a <- score(rep(c("A", "B"), c(5, 3)), k_mode = "known_k")
  b <- score(rep(c("B", "A"), c(5, 3)))
  expect_equal(a$summary$matched_accuracy, .5)
  expect_equal(a$summary$matched_macro_f1, .5)
  expect_equal(a$summary$matched_macro_f1, b$summary$matched_macro_f1)
  expect_error(EvaluateBenchmark(a, n_clusters = 99), "change")
  expect_error(score(truth, k_mode = "inferred_k", n_clusters = 2), "inferred")
  rescore <- EvaluateBenchmark(
    a,
    gold_standard = stats::setNames(rep(1:4, 2), ids)
  )
  expect_false(any(rescore$metrics$ranking))
  expect_identical(rescore$runs$k_supplied, 2L)
  truth[7:8] <- NA
  z <- score(rep(1:3, c(3, 3, 2)), truth, n_clusters = 3)
  expect_equal(z$summary$n_clusters, 3)
  expect_equal(z$provenance$evaluation_policy$n_clusters, 3)
  z$metrics$execution_status[1] <- "timeout"
  expect_error(validate_benchmark_result(z), "disagrees")
})

test_that("integration aggregates use actual finite components and support", {
  ids <- paste0("c", 1:40)
  g <- matrix(0, 40, 40, dimnames = list(ids, ids))
  diag(g) <- 9
  g[cbind(1:40, (1:40 %% 40) + 1)] <- 2
  g[cbind(1:40, ((1:40 + 1) %% 40) + 1)] <- 1
  batch <- stats::setNames(rep(1:2, 20), ids)
  celltype <- stats::setNames(rep(1:2, each = 20), ids)
  score <- function(..., x = list(graph = g)) {
    EvaluateBenchmark(
      x,
      "integration",
      batch = batch,
      celltype = celltype,
      k_graph = 5,
      perplexity = 5,
      ...
    )
  }
  s <- score(bio_weight = 7, batch_weight = 3)
  expect_equal(s$summary$batch, .8)
  expect_equal(s$summary$bio, .98)
  expect_equal(s$summary$overall, .926)
  expect_error(score(batch_weight = -1))
  expect_error(score(batch_weight = 0, bio_weight = 0))
  withr::local_seed(7654)
  x <- matrix(rnorm(160), 40, dimnames = list(ids, NULL))
  mixed <- score(
    x = list(
      embedding_method = x,
      graph_method = list(graph = g),
      feature_method = list(feature = x)
    )
  )
  expect_false(any(mixed$metrics$ranking))
  expect_equal(mixed$summary$overall[1], mixed$summary$overall[3])
  two <- list(One = x, Two = x + .1)
  combined <- score(x = c(two, list(Graph = list(graph = g))))
  panels <- benchmark_combine(combined, conflicts = "split")
  expect_length(panels, 2)
  expect_setequal(panels[[1]]$runs$method, names(two))
  expect_equal(
    summary(panels[[1]], "quality"),
    summary(benchmark_combine(score(x = two)), "quality")
  )
  expect_equal(
    EvaluateBenchmark(panels[[1]]$results[[1]])$summary$overall,
    combined$summary$overall[1:2]
  )
  g[1:34, ] <- 0
  sparse <- score()
  expect_equal(sparse$metrics$n_evaluated[sparse$metrics$metric == "batch"], 6)
  expect_true(is.na(sparse$metrics$n_evaluated[
    sparse$metrics$metric == "overall"
  ]))
})

test_that("communication metrics respect a measured panel and retain the complete predictions", {
  edges <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2", "L3", "L4"),
    receptor = "R"
  )
  panel <- edges[1:3, ]
  truth <- edges[1:2, ]
  prediction <- edges[c(1, 3, 4, 4), ]
  score <- function(x, ...) {
    EvaluateBenchmark(
      prediction,
      "ccc",
      truth,
      candidate_edges = x,
      replicates = list(Prediction = list(a = edges[c(1, 4), ])),
      ...
    )
  }
  limited <- score(panel)
  expect_equal(limited$summary$F1, 0.5)
  expect_equal(limited$summary$precision, 0.5)
  expect_equal(limited$summary$replicate_jaccard, 0.5)
  expect_equal(limited$artifacts$filtering$n_outside_panel, 1)
  expect_equal(limited$artifacts$filtering$n_duplicates, 1)
  expect_equal(limited$artifacts$filtering$n_valid, 2)
  expect_equal(limited$parameters$n_candidates, 3)
  expect_identical(
    score(panel[3:1, ])$parameters$candidate_hash,
    limited$parameters$candidate_hash
  )
  replay <- EvaluateBenchmark(limited, gold_standard = truth)
  expect_equal(replay$metrics, limited$metrics)
  extended <- EvaluateBenchmark(
    limited,
    gold_standard = truth,
    candidate_edges = edges
  )
  expect_equal(extended$summary$precision, 1 / 3)
  expect_equal(extended$summary$replicate_jaccard, 2 / 3)
  expect_error(score(edges[2:4, ]), "outside")
  expect_error(
    score(transform(panel, sender = NA_character_), granularity = "lr_pair"),
    "candidate identifiers"
  )
  expect_error(score(edges[0, ]), "non-empty")
  altered <- limited
  altered$artifacts$evidence_inputs$candidate_edges$sender[1] <- "other"
  expect_error(EvaluateBenchmark(altered, gold_standard = truth), "changed")
})

test_that("LIANA preserves native scores and evaluates consensus ranks without pooling methods", {
  pairs <- data.frame(
    source = "A",
    target = "B",
    ligand = c("L1", "L2"),
    receptor = "R"
  )
  natmi <- transform(pairs, ligand.expr = 8, edge_specificity = c(.01, .2))
  logfc <- transform(pairs, ligand.expr = 8, logfc_comb = c(-1.5, .7))
  connection <- transform(pairs, ligand.expr = 8, weight_sc = c(2.1, .3))
  input <- standardize_liana_result(list(
    natmi = natmi,
    logfc = logfc,
    connectome = connection
  ))
  expect_equal(input$score, c(.01, .2, -1.5, .7, 2.1, .3))
  expect_true(all(is.na(input$pvalue)))
  expect_true(all(is.na(input$significant)))
  expect_identical(unique(input$significance_basis), "not_tested")
  likelihood <- standardize_liana_result(
    transform(pairs, lr.mean = 4, pvalue = c(.01, .06)),
    "cellphonedb"
  )
  expect_equal(likelihood$significant, c(TRUE, FALSE))
  gold <- input[2L, c("sender", "receiver", "ligand", "receptor")]
  assess <- function(x, ...) {
    EvaluateBenchmark(list(LIANA = x), "ccc", gold, ...)
  }
  expect_identical(
    assess(input, score_threshold = .1)$runs$evaluation_status,
    "unscorable"
  )
  single <- standardize_liana_result(natmi, "natmi")
  expect_identical(unique(single$liana_method), "natmi")
  fit <- assess(single)
  expect_identical(fit$runs$reason, "untested_scores_require_score_threshold")
  expect_true(is.na(fit$summary$F1))
  expect_equal(EvaluateBenchmark(fit, score_threshold = .1)$summary$F1, 1)
  changed <- fit
  changed$artifacts$evaluation_reference$ligand <- "L1"
  expect_error(
    EvaluateBenchmark(changed, score_threshold = .1),
    "reference is missing or changed"
  )
  supplied <- EvaluateBenchmark(
    changed,
    score_threshold = .1,
    gold_standard = gold
  )
  expect_equal(supplied$summary$F1, 1)
  expect_null(
    assess(single, retain_predictions = FALSE)$artifacts$evaluation_reference
  )
  consensus <- liana_standardize_consensus(
    transform(pairs, magnitude_rank = c(.3, .9), specificity_rank = c(.1, .01)),
    "Consensus",
    "rank"
  )
  entry <- list(method = "LIANA", long_table = input, primary_table = consensus)
  expect_identical(benchmark_ccc_predictions(entry), consensus)
  expect_equal(assess(benchmark_ccc_predictions(entry))$summary$F1, 1)
  entry$consensus_table <- consensus
  entry$primary_table <- input
  expect_identical(benchmark_ccc_predictions(entry), consensus)
  expect_error(
    assess(transform(consensus, specificity_rank = NA_real_)),
    "usable normalized"
  )
})

test_that("CCC respects full complexes, explicit rank types and row-specific evidence", {
  table <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L",
    receptor = c("R", "R", "X", "Y", "R", "Z", NA),
    receptor.complex = c("R_S", "R_T", "X", NA, "R_T", "Z", NA),
    pvalue = c(.01, .02, .02, .8, .02, .01, .03)
  )
  gold <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L",
    receptor = c("R_S", "R_T")
  )
  panel <- rbind(gold, transform(gold[1, ], receptor = "X"))
  evaluate <- function(x, ...) {
    EvaluateBenchmark(
      x,
      "ccc",
      gold,
      candidate_edges = panel,
      granularity = "lr_pair",
      ...
    )
  }
  fit <- evaluate(table, replicates = list(Prediction = list(one = table)))
  expect_equal(fit$summary$F1, .8)
  expect_equal(fit$summary$replicate_jaccard, 1)
  expect_identical(fit$artifacts$raw_predictions$Prediction, table)
  expect_identical(fit$artifacts$excluded_rows$Prediction$filtered, 4L)
  expect_identical(
    fit$artifacts$excluded_rows$Prediction$lr_pair,
    list(missing_key = 7L, duplicate = 5L, outside_panel = 6L)
  )
  expect_equal(nrow(fit$artifacts$matching), 5L)
  expect_equal(subset(fit$artifacts$matching, selected)$n_valid, 3L)
  expect_equal(EvaluateBenchmark(fit)$summary$F1, .8)
  expect_null(
    evaluate(table, retain_predictions = FALSE)$artifacts$excluded_rows
  )
  mixed <- transform(
    table,
    significance_basis = c("pvalue", "pvalue", rep("not_tested", 5))
  )
  expect_equal(evaluate(mixed)$summary$F1, 1)
  rank <- transform(
    table,
    significance_basis = "not_tested",
    pvalue_type = "aggregate_rank_not_pvalue",
    specificity_rank = .7,
    aggregate_rank = c(.01, .04, rep(.7, 5))
  )
  expect_equal(evaluate(rank)$summary$F1, 1)
  expect_error(
    evaluate(transform(rank, aggregate_rank = 1.1)),
    "normalized ranks"
  )
  expect_error(
    evaluate(transform(table, score = NA_real_), score_threshold = 0),
    "finite"
  )
  exact <- transform(table, receptor_complex = table$receptor.complex)
  exact$receptor.complex <- NULL
  exact$receptor <- NULL
  expect_equal(evaluate(exact)$summary$F1, .8)
})

test_that("older LIANA objects recover original scores without interpreting placeholder tests", {
  native <- data.frame(
    source = "A",
    target = "B",
    ligand = c("L", "L2"),
    receptor = "R",
    ligand.expr = 40,
    edge_specificity = c(.09, .01)
  )
  old <- list(
    method = "LIANA",
    results = list(natmi = native),
    parameters = list(method = "natmi"),
    long_table = transform(native, score = 40, pvalue = 1)
  )
  rebuilt <- benchmark_ccc_predictions(old)
  expect_identical(rebuilt$score, native$edge_specificity)
  expect_true(all(is.na(rebuilt$pvalue)))
  expect_identical(unique(rebuilt$significance_basis), "not_tested")
  expect_equal(old$long_table$score, c(40, 40))
})

test_that("communication separates unsupported candidates from measured negatives", {
  edges <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2", "L3"),
    receptor = "R",
    score = c(-1, 1, 1)
  )
  reference <- edges[1, 1:4]
  panel <- edges[1:2, 1:4]
  score <- function(x) {
    EvaluateBenchmark(
      x,
      "ccc",
      reference,
      candidate_edges = panel,
      score_threshold = 0
    )
  }
  miss <- score(edges[3, , drop = FALSE])
  expect_identical(miss$runs$execution_status, "success")
  expect_identical(miss$runs$evaluation_status, "unscorable")
  expect_identical(miss$runs$reason, "no_candidate_overlap")
  expect_equal(miss$artifacts$filtering$n_outside_panel, 1)
  expect_true(is.na(miss$summary$F1))
  expect_true(all(is.na(miss$metrics$value[miss$metrics$ranking])))
  expect_identical(EvaluateBenchmark(miss)$runs$reason, "no_candidate_overlap")
  expect_equal(
    EvaluateBenchmark(miss, candidate_edges = edges[, 1:4])$summary$F1,
    0
  )
  measured <- score(edges[c(1, 3), ])
  expect_identical(measured$runs$evaluation_status, "success")
  expect_equal(measured$summary$F1, 0)
  joint <- score(list(
    not_measured = edges[3, , drop = FALSE],
    measured = edges[1:2, ]
  ))
  expect_equal(joint$summary$F1, c(NA_real_, 0))
  expect_true(all(is.na(joint$summary$mean_jaccard)))
  panel_scores <- benchmark_combine(joint, dataset = "Panel", n_bootstrap = 0L)
  quality <- summary(panel_scores, by = "quality", metrics = "F1")
  expect_true(is.na(quality$rank[quality$method == "not_measured"]))
  expect_equal(quality$rank[quality$method == "measured"], 1)
  expect_identical(
    panel_scores$metrics_long$usable[panel_scores$metrics_long$metric == "F1"],
    c(FALSE, TRUE)
  )
})

test_that("scoring and plotting resolve unambiguous method aliases consistently", {
  edge <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L", "Q"),
    receptor = "R",
    score = c(1, .3)
  )
  gold <- edge[1, 1:4]
  x <- EvaluateBenchmark(
    list(Nichenetr = edge, Other = edge),
    "ccc",
    gold,
    score_threshold = c(NicheNet = .5, Other = .1),
    replicates = list(NicheNet = list(first = edge))
  )
  expect_equal(x$summary$F1, c(1, 2 / 3))
  expect_equal(x$summary$replicate_jaccard[1], 1)
  selected <- EvaluateBenchmark(x, methods = "NicheNet")
  expect_identical(selected$runs$method, "Nichenetr")
  expect_equal(selected$summary$F1, 1)
  expect_equal(
    EvaluateBenchmark(
      x,
      methods = "niche_net",
      score_threshold = c(NicheNet = 0)
    )$summary$F1,
    2 / 3
  )
  expect_error(
    EvaluateBenchmark(x, methods = c("NicheNet", "Nichenetr")),
    "distinct"
  )
  expect_error(
    EvaluateBenchmark(x, score_threshold = c(NicheNet = .5, Nichenetr = .1)),
    "threshold"
  )
  expect_error(
    EvaluateBenchmark(
      x,
      replicates = list(NicheNet = list(a = edge), Nichenetr = list(b = edge))
    ),
    "replicate"
  )
  expect_no_error(BenchmarkPlot(
    x,
    methods = "NicheNet",
    metrics = "F1",
    plot_type = "bar"
  ))
  collection <- benchmark_combine(x, dataset = "Study", n_bootstrap = 0L)
  expect_no_error(BenchmarkPlot(
    collection,
    methods = "NicheNet",
    metrics = "F1",
    plot_type = "bar"
  ))
  truth <- c(a = "A", b = "B", c = "B")
  predictions <- list(KNNPredict = truth, Other = rev(truth))
  fit <- EvaluateBenchmark(predictions, "annotation", truth, methods = "knn")
  expect_identical(
    EvaluateBenchmark(fit, methods = "RunKNNPredict")$runs$method,
    "KNNPredict"
  )
  expect_no_error(BenchmarkPlot(
    fit,
    methods = "knn",
    metrics = "accuracy",
    plot_type = "bar"
  ))
  many <- list(KNNPredict = truth, knn = truth)
  expect_error(
    EvaluateBenchmark(many, "annotation", truth, methods = "RunKNNPredict"),
    "Ambiguous"
  )
  expect_identical(
    EvaluateBenchmark(many, "annotation", truth, methods = "knn")$runs$method,
    "knn"
  )
})

test_that("spatial comparison groups preserve known and inferred cluster counts", {
  truth <- setNames(rep(1:2, 4), letters[1:8])
  fits <- lapply(
    c(A = "known_k", B = "known_k", C = "inferred_k"),
    function(mode) {
      list(
        status = "success",
        value = truth,
        k_mode = mode,
        k_supplied = if (mode == "known_k") 2L else NA_integer_,
        function_name = "stored"
      )
    }
  )
  for (i in names(fits)) {
    fits[[i]]$method <- i
  }
  for (retain in c(TRUE, FALSE)) {
    z <- benchmark_evaluate_spatial(
      fits,
      list(labels = truth, source = "external"),
      list(retain_predictions = retain)
    )
    panels <- benchmark_combine(z, conflicts = "split", n_bootstrap = 0)
    expect_length(panels, 2L)
    expect_setequal(unique(summary(panels[[1]], "quality")$method), c("A", "B"))
    expect_identical(unique(summary(panels[[2]], "quality")$method), "C")
    if (retain) {
      for (a in panels) {
        expect_true(all(EvaluateBenchmark(a$results[[1]])$summary$ARI == 1))
      }
    }
  }
})
