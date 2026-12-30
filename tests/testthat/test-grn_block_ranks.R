test_that("GRN target limits preserve sorted tied edges and group order", {
  set.seed(77)
  for (labels in list(
    c("B", "A", "10", "2"),
    factor(c("a", "b", "c"), levels = c("b", "c", "a"))
  )) {
    data <- data.frame(
      target = sample(labels, 100, TRUE),
      TF = sample(LETTERS, 100, TRUE),
      importance = sample(c(0:4, NA), 100, TRUE)
    )
    ranked <- subset(data, is.finite(importance) & importance > 0)
    ranked <- ranked[
      order(ranked$target, -ranked$importance, ranked$TF),
      ,
      drop = FALSE
    ]
    for (limit in c(1L, 3L, 100L)) {
      ref <- do.call(
        rbind,
        lapply(split(ranked, ranked$target), utils::head, limit)
      )
      rownames(ref) <- NULL
      ref <- ref[order(-ref$importance, ref$TF, ref$target), , drop = FALSE]
      expect_identical(cap_grn_edges_per_target(data, limit), ref)
    }
  }
})

test_that("GRN rank reuse matches pairwise Spearman with ties", {
  set.seed(713)
  x <- matrix(
    sample(0:5, 40 * 103, TRUE),
    103,
    dimnames = list(NULL, paste0("g", 1:40))
  )
  x[, 3] <- 1
  reg <- colnames(x)[1:7]
  target <- colnames(x)[8:40]
  adj <- data.frame(TF = reg, target = target[1:7], importance = 1:7)
  for (missing in c(FALSE, TRUE)) {
    if (missing) {
      x[1:5, 9] <- NA_real_
    }
    fit <- fill_grnboost_edges(
      adj,
      x,
      reg,
      target,
      boost_weight = 0,
      covariance_weight = 0,
      correlation_weight = 1,
      correlation_method = "spearman"
    )
    ref <- abs(suppressWarnings(stats::cor(
      log1p(x[, reg]),
      log1p(x[, target]),
      use = "pairwise.complete.obs",
      method = "spearman"
    )))
    ref <- ref / max(ref, na.rm = TRUE)
    expect_identical(fit$importance, unname(ref[cbind(fit$TF, fit$target)]))
    expect_equal(nrow(fit), sum(ref > 0, na.rm = TRUE))
  }
})

test_that("GRN block limits preserve global scaling and ties", {
  set.seed(901)
  x <- matrix(
    sample(0:7, 18 * 2053, TRUE),
    18,
    dimnames = list(NULL, paste0("g", 1:2053))
  )
  x[, 2:4] <- x[, 1]
  reg <- colnames(x)[c(5:2, 1)]
  targets <- rev(colnames(x))
  adj <- data.frame(
    TF = reg,
    target = targets[c(1, 2, 3, 2048, 2049)],
    importance = c(2, 1, 4, 8, 12)
  )
  full <- fill_grnboost_edges(adj, x, reg, targets, Inf)
  limited <- fill_grnboost_edges(adj, x, reg, targets, 2)
  expect_identical(limited, cap_grn_edges_per_target(full, 2))
  expect_false(any(limited$TF == limited$target))
  expect_identical(max(as.integer(table(limited$target))), 2L)
})
