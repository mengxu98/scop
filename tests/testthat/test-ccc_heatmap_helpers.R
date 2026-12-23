test_that("ccc_pivot_matrix aggregates numeric interaction tables in place", {
  table <- data.frame(
    sender = factor(
      c("B", "A", "B", "A"),
      levels = c("A", "B", "unused")
    ),
    receiver = c("X", "Y", "X", "Y"),
    score = c(1.5, 2, 3.5, 4),
    stringsAsFactors = FALSE
  )

  out <- ccc_pivot_matrix(table, "sender", "receiver", "score")

  expect_identical(rownames(out), c("A", "B"))
  expect_identical(colnames(out), c("X", "Y"))
  expect_equal(
    out,
    matrix(c(NA, 5, 6, NA), 2, 2, dimnames = list(c("A", "B"), c("X", "Y")))
  )
})

test_that("ccc_pivot_matrix preserves legacy missing-value accumulation", {
  table <- data.frame(
    sender = c("A", "A", "A", "B"),
    receiver = c("X", "X", "X", "Y"),
    score = c(2, NA_real_, 5, 7),
    stringsAsFactors = FALSE
  )

  out <- ccc_pivot_matrix(table, "sender", "receiver", "score")

  expect_equal(out["A", "X"], 5)
  expect_equal(out["B", "Y"], 7)
})

test_that("ccc_ligand_target_matrix preserves ordered finite pair sums", {
  table <- data.frame(
    ligand = c("L2", "L1", "L2", "missing"),
    target = c("T1", "T2", "T1", "T2"),
    weight = c(1, 2, 3, Inf),
    stringsAsFactors = FALSE
  )

  out <- ccc_ligand_target_matrix(
    table,
    ligand_levels = c("L1", "L2"),
    target_levels = c("T1", "T2")
  )

  expect_equal(
    out,
    matrix(c(NA, 4, 2, NA), 2, 2, dimnames = list(c("L1", "L2"), c("T1", "T2")))
  )
})

test_that("communication heatmap hides tiny labels without changing values", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  heatmap <- ComplexHeatmap::Heatmap
  seen <- cell_labels <- NULL
  local_mocked_bindings(
    Heatmap = function(matrix, col, na_col, cell_fun, ...) {
      seen <<- matrix
      cell_labels <<- cell_fun
      heatmap(
        matrix = matrix,
        col = col,
        na_col = na_col,
        cell_fun = cell_fun,
        ...
      )
    },
    .package = "ComplexHeatmap"
  )
  values <- matrix(
    c(0, NA_real_, 0.008, -0.009, 0.01, -0.015, 611.2, 2.5, 1),
    3L,
    dimnames = list(LETTERS[1:3], LETTERS[1:3])
  )
  ccc_matrix_heatmap_plot(values, compact = TRUE, x_text_angle = 0)
  expect_identical(seen, values)

  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  grid::grid.newpage()
  u <- grid::unit(0.5, "npc")
  for (j in seq_len(ncol(values))) {
    for (i in seq_len(nrow(values))) {
      cell_labels(j, i, u, u, u, u, "white")
    }
  }
  grobs <- grid::grid.ls(print = FALSE)$name
  expect_identical(
    vapply(
      grobs,
      function(x) grid::grid.get(x)$label,
      character(1),
      USE.NAMES = FALSE
    ),
    c("0.01", "-0.015", "610", "2.5", "1")
  )
})
