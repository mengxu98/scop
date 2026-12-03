spatial_parity_cells <- function(n = 60L, seed = 11L) {
  set.seed(seed)
  data.frame(
    cell = paste0("c", seq_len(n)),
    x = stats::runif(n, 0, 10),
    y = stats::runif(n, 0, 10),
    group = rep(c("A", "B", "C"), length.out = n),
    sample = "s1",
    condition = "all",
    subject = "s1",
    stringsAsFactors = FALSE
  )
}

with_parity_graph <- function(code) {
  local_mocked_bindings(
    spatial_graph_compute = function(coords, method, k = NULL, radius = NULL,
                                     directed = TRUE, weight = "binary") {
      expect_identical(method, "knn")
      n <- nrow(coords)
      k <- min(k, n - 1L)
      from <- rep(seq_len(n), each = k)
      to <- ((from + rep(seq_len(k), times = n) - 1L) %% n) + 1L
      list(edges = data.frame(from = from, to = to, distance = rep(1, length(from))))
    },
    get_namespace_fun = function(package, name, ...) {
      stop("Unexpected optional namespace lookup: ", package, "/", name)
    },
    .package = "scop"
  )
  force(code)
}

test_that("spatial neighborhood cpp and r backends return identical pair tables", {
  with_parity_graph({
    cells <- spatial_parity_cells()
    observed <- getFromNamespace("spatial_neighborhood_observed_pairs", "scop")
    cpp <- observed(cells = cells, k = 6L, backend = "cpp")
    ref <- observed(cells = cells, k = 6L, backend = "r")

    expect_identical(cpp$edge_table, ref$edge_table)
    expect_identical(cpp$pair_table, ref$pair_table)
    expect_identical(rownames(cpp$pair_table), rownames(ref$pair_table))
  })
})

test_that("spatial neighborhood pair table rows are deterministically ordered", {
  with_parity_graph({
    cells <- spatial_parity_cells()
    observed <- getFromNamespace("spatial_neighborhood_observed_pairs", "scop")
    ref <- observed(cells = cells, k = 6L, backend = "r")

    pt <- ref$pair_table
    expect_identical(
      pt,
      pt[order(pt$sample, pt$condition, pt$subject, pt$from, pt$to), , drop = FALSE]
    )
    expect_identical(rownames(pt), as.character(seq_len(nrow(pt))))
  })
})

test_that("a radius cap keeps each source's first neighbors in graph order", {
  cells <- spatial_parity_cells(n = 6L)
  local_mocked_bindings(
    spatial_graph_compute = function(...) {
      list(edges = data.frame(
        from = c(1L, 1L, 1L, 3L, 3L, 5L),
        to = c(3L, 4L, 2L, 2L, 6L, 1L),
        distance = c(1, 1, 2, 1, 2, 1)
      ))
    },
    .package = "scop"
  )
  out <- spatial_neighborhood_observed_pairs(cells, radius = 2, k = 2L)
  expect_identical(out$edge_table$cell, cells$cell[c(1L, 1L, 3L, 3L, 5L)])
  expect_identical(out$edge_table$neighbor, cells$cell[c(3L, 4L, 2L, 6L, 1L)])
})
