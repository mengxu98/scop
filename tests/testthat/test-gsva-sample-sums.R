test_that("GSVA sample aggregation retains cell order, missingness and repeated columns", {
  scores <- rbind(
    c(1e30, -1e30, 1, NA_real_, -1, 8),
    c(0, -0, -5, NaN, 12, 0),
    c(Inf, -Inf, 3, 7, -9, 8),
    c(NA_real_, NaN, NA_real_, NaN, NA_real_, NaN)
  )
  for (columns in list(1:6, c(2L, 6L, 1L, 4L, 1L, 3L), c(4L, 2L, 5L))) {
    sample <- rep(c("S2", "S1"), length.out = length(columns))
    group <- factor(sample, levels = unique(sample))
    legacy <- rowsum(t(scores[, columns, drop = FALSE]), group,
      reorder = FALSE, na.rm = TRUE)
    observed <- t(gsva_sample_sums_cpp(
      scores, columns, as.integer(group), nlevels(group)
    ))
    expect_identical(observed, unname(legacy), num.eq = FALSE)
  }
})
