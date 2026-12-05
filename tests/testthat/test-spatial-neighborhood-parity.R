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

test_that("a radius cap keeps the first neighbors of every source in graph order", {
  withr::local_seed(1L)
  local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(package, name) switch(name,
      KmknnParam = function() NULL,
      findNeighbors = function(x, threshold, ...) {
        d <- as.matrix(stats::dist(x))
        indexes <- lapply(seq_len(nrow(x)), function(i) {
          rev(which(seq_len(nrow(x)) != i & d[i, ] <= threshold))
        })
        list(index = indexes, distance = Map(function(i, j) d[i, j], seq_len(nrow(x)), indexes))
      }
    ),
    .package = "scop"
  )
  for (n in c(2L, 5L, 9L)) {
    cells <- spatial_parity_cells(n)
    i <- rev(seq_len(n)) - 1L
    cells$x <- i %% 3L
    cells$y <- i %/% 3L
    for (radius in c(0.5, 1, 10)) {
      uncapped <- spatial_neighborhood_observed_pairs(cells, radius = radius, backend = "r")$edge_table
      from <- match(uncapped$cell, cells$cell)
      expect_identical(order(from, uncapped$distance, uncapped$neighbor), seq_len(nrow(uncapped)))
      for (k in c(1L, 2L, n + 1L)) {
        keep <- as.integer(sort(unlist(lapply(split(seq_len(nrow(uncapped)), from), utils::head, n = k))))
        expected <- uncapped[keep, , drop = FALSE]
        rownames(expected) <- NULL
        out <- spatial_neighborhood_observed_pairs(cells, radius = radius, k = k, backend = "r")
        expect_identical(out$edge_table, expected)
      }
    }
  }
})
