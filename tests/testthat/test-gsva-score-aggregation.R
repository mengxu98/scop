test_that("absolute GSVA score cutoffs keep signed, missing, and all-missing rows", {
  scores <- matrix(c(-3, 0, NA, -Inf, 1, 0, NaN, Inf),
    nrow = 4L, dimnames = list(letters[1:4], c("A", "B"))
  )
  for (cutoff in c(0, 2, -2, Inf, NA_real_)) {
    expected <- matrixStats::rowMaxs(abs(scores), na.rm = TRUE) >= abs(cutoff)
    expect_identical(gsva_plot_score_cutoff_keep(scores, cutoff), expected)
  }
})

test_that("GSVA score means preserve base rowMeans and exclude only missing values", {
  skip_if_not(capabilities("long.double"))
  scores <- rbind(
    c(1e30, -1e30, 1, NA_real_, -1, 8),
    c(0, -0, -5, NaN, 12, 0),
    c(Inf, -Inf, 3, 7, -9, 8),
    c(NA_real_, NaN, NA_real_, NaN, NA_real_, NaN)
  )
  for (columns in list(1:6, c(2L, 6L, 1L, 4L, 1L, 3L), c(4L, 2L, 5L))) {
    group <- rep(1:2, length.out = length(columns))
    expected <- vapply(1:2, function(g) {
      rowMeans(scores[, columns[group == g], drop = FALSE], na.rm = TRUE)
    }, numeric(nrow(scores)))
    observed <- gsva_group_means_cpp(scores, columns, group, 2L)
    expect_identical(observed, expected, num.eq = FALSE)
  }
})
