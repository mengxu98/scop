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
    spatial_graph_compute = function(
      coords,
      method,
      k = NULL,
      radius = NULL,
      directed = TRUE,
      weight = "binary"
    ) {
      expect_identical(method, "knn")
      n <- nrow(coords)
      k <- min(k, n - 1L)
      from <- rep(seq_len(n), each = k)
      to <- ((from + rep(seq_len(k), times = n) - 1L) %% n) + 1L
      list(
        edges = data.frame(
          from = from,
          to = to,
          distance = rep(1, length(from))
        )
      )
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
      pt[
        order(pt$sample, pt$condition, pt$subject, pt$from, pt$to),
        ,
        drop = FALSE
      ]
    )
    expect_identical(rownames(pt), as.character(seq_len(nrow(pt))))
  })
})

test_that("a radius cap keeps the first neighbors of every source in graph order", {
  withr::local_seed(1L)
  local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(package, name) {
      switch(
        name,
        KmknnParam = function() NULL,
        findNeighbors = function(x, threshold, ...) {
          d <- as.matrix(stats::dist(x))
          indexes <- lapply(seq_len(nrow(x)), function(i) {
            rev(which(seq_len(nrow(x)) != i & d[i, ] <= threshold))
          })
          list(
            index = indexes,
            distance = Map(function(i, j) d[i, j], seq_len(nrow(x)), indexes)
          )
        }
      )
    },
    .package = "scop"
  )
  for (n in c(2L, 5L, 9L)) {
    cells <- spatial_parity_cells(n)
    i <- rev(seq_len(n)) - 1L
    cells$x <- i %% 3L
    cells$y <- i %/% 3L
    for (radius in c(0.5, 1, 10)) {
      uncapped <- spatial_neighborhood_observed_pairs(
        cells,
        radius = radius,
        backend = "r"
      )$edge_table
      from <- match(uncapped$cell, cells$cell)
      expect_identical(
        order(from, uncapped$distance, uncapped$neighbor),
        seq_len(nrow(uncapped))
      )
      for (k in c(1L, 2L, n + 1L)) {
        keep <- as.integer(sort(unlist(lapply(
          split(seq_len(nrow(uncapped)), from),
          utils::head,
          n = k
        ))))
        expected <- uncapped[keep, , drop = FALSE]
        rownames(expected) <- NULL
        out <- spatial_neighborhood_observed_pairs(
          cells,
          radius = radius,
          k = k,
          backend = "r"
        )
        expect_identical(out$edge_table, expected)
      }
    }
  }
})

test_that("observed pair counts are invariant to edge order", {
  withr::local_seed(29)
  vocabulary <- c(
    NA_character_,
    "",
    "A",
    "a",
    "A/B",
    "A B",
    "\u9752",
    "\u00e9",
    iconv("\u00e9", to = "latin1")
  )
  for (n in c(0L, 1L, 12L, 60L, 120L)) {
    fields <- replicate(
      5,
      sample(vocabulary, n, replace = TRUE),
      simplify = FALSE
    )
    reference <- do.call(spatial_pair_count_cpp, fields)
    permutation <- sample.int(n)
    expect_identical(
      do.call(spatial_pair_count_cpp, lapply(fields, `[`, permutation)),
      reference
    )
    complete <- Reduce(`&`, lapply(fields, Negate(is.na)))
    expect_equal(sum(reference$count), sum(complete))
  }
})

test_that("observed pair counts accept deferred string columns", {
  n <- 80L
  deferred <- as.character(seq_len(n))
  expected <- sprintf("%d", seq_len(n))
  fixed <- rep("label", n)
  result <- spatial_pair_count_cpp(fixed, fixed, fixed, deferred, fixed)
  order <- base::order(expected, method = "radix")
  expect_identical(result$from, expected[order])
  expect_identical(result$count, rep.int(1L, n))
  expect_identical(
    result,
    spatial_pair_count_cpp(fixed, fixed, fixed, expected, fixed)
  )
})

test_that("spatial neighborhood heatmaps have square cells in rectangular panels", {
  for (rows in c(1L, 2L, 7L)) {
    for (cols in c(1L, 3L, 8L)) {
      tab <- expand.grid(
        from = paste0("source-", seq_len(rows)),
        to = paste0("target-", seq_len(cols)),
        stringsAsFactors = FALSE
      )
      tab$estimate <- seq_len(nrow(tab)) / nrow(tab)
      built <- ggplot2::ggplot_build(spatial_neighborhood_heatmap_plot(
        tab,
        "estimate"
      ))
      panel <- built$layout$panel_params[[1L]]
      expect_equal(
        built$layout$coord$aspect(panel),
        diff(panel$y.range) / diff(panel$x.range)
      )
    }
  }
})

test_that("sample names cannot be interpreted as edge-binding arguments", {
  with_parity_graph({
    reserved <- c(
      "make.row.names",
      "deparse.level",
      "stringsAsFactors",
      "factor.exclude"
    )
    for (labels in c(
      lapply(reserved, c, "other"),
      list(reserved, "make.row.names")
    )) {
      cells <- spatial_parity_cells(12L)
      cells$sample <- rep(labels, length.out = nrow(cells))
      result <- spatial_neighborhood_observed_pairs(cells, k = 2L)
      baseline <- cells
      baseline$sample <- paste0("sample:", cells$sample)
      reference <- spatial_neighborhood_observed_pairs(baseline, k = 2L)
      reference$edge_table$sample <- sub(
        "^sample:",
        "",
        reference$edge_table$sample
      )
      expect_identical(result$edge_table, reference$edge_table)
      expect_equal(nrow(result$edge_table), 2L * nrow(cells))
    }

    singletons <- spatial_parity_cells(4L)
    singletons$sample <- c("make.row.names", "deparse.level", "x", "y")
    expect_equal(
      nrow(spatial_neighborhood_observed_pairs(singletons, k = 2L)$edge_table),
      0L
    )
  })
})

test_that("neighborhood counts and fractions default to a sequential heatmap scale", {
  d <- data.frame(
    from = c("a", "b", "b"),
    to = c("b", "a", "b"),
    count = c(0, 1, NA),
    fraction = c(0, .1, NA),
    estimate = c(-1, 1, NA)
  )
  colour_scale <- function(value, palette = NULL) {
    p <- spatial_neighborhood_heatmap_plot(d, value, palette = palette)
    ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")
  }
  at <- c(0, .5, 1)
  for (value in c("count", "fraction", "estimate")) {
    expected <- if (identical(value, "estimate")) "RdBu" else "Reds"
    expect_identical(
      colour_scale(value)$palette(at),
      colour_scale(value, expected)$palette(at)
    )
    expect_identical(colour_scale(value)$na.value, "white")
  }
  expect_false(identical(
    colour_scale("count")$palette(at),
    colour_scale("count", "RdBu")$palette(at)
  ))
})

test_that("bounded radius search retains distance ties and threshold boundaries", {
  skip_if_not_installed("BiocNeighbors")
  withr::local_seed(71L)
  xy <- matrix(runif(216L), ncol = 2L)
  xy[1:4, ] <- rbind(c(.2, .2), c(.4, .2), c(.2, .4), c(0, .2))
  ids <- sample(sprintf("spot%03d", seq_len(nrow(xy))))
  coordinates <- data.frame(x = xy[, 1L], y = xy[, 2L], cell_id = ids)
  for (radius in c(.2, .3, .7)) {
    k <- 3L
    raw <- spatial_graph_compute(
      coordinates,
      "radius",
      radius = radius,
      directed = TRUE
    )$edges
    rows <- sequence(tabulate(raw$from, nbins = nrow(xy))) <= k
    expected <- raw[rows, , drop = FALSE]
    rownames(expected) <- NULL
    candidate <- spatial_graph_radius_top(
      xy,
      radius,
      k,
      8 * .Machine$double.eps,
      BiocNeighbors::KmknnParam()
    )
    expect_false(is.null(candidate))
    ord <- order(candidate$from, candidate$distance, ids[candidate$to])
    from <- candidate$from[ord]
    keep <- ord[sequence(tabulate(from, nbins = nrow(xy))) <= k]
    expect_identical(candidate$from[keep], expected$from)
    expect_identical(candidate$to[keep], expected$to)
    expect_identical(candidate$distance[keep], expected$distance)
  }
})

test_that("observed estimates use a fraction scale while signed estimates keep their scale", {
  d <- data.frame(
    from = c("a", "b"),
    to = c("b", "a"),
    estimate = c(0.2, 0.4),
    direction = "observed"
  )
  observed <- spatial_neighborhood_heatmap_plot(d, "estimate")
  explicit <- spatial_neighborhood_heatmap_plot(
    d,
    "estimate",
    palette = "RdBu",
    legend.title = "Custom"
  )
  d$direction <- c("depleted", "enriched")
  d$estimate[1L] <- -.2
  signed <- spatial_neighborhood_heatmap_plot(d, "estimate")
  at <- c(0, .5, 1)
  colors <- function(p) {
    ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")$palette(at)
  }
  expect_identical(
    colors(observed),
    colors(spatial_neighborhood_heatmap_plot(d, "estimate", palette = "Reds"))
  )
  expect_identical(colors(signed), colors(explicit))
  expect_identical(observed$labels$fill, "Fraction")
  expect_identical(explicit$labels$fill, "Custom")
  expect_identical(signed$labels$fill, "estimate")
})

test_that("native spatial pair aggregation agrees with aggregate", {
  count_native <- getFromNamespace("spatial_pair_count_cpp", "scop")
  set.seed(29)
  edges <- data.frame(
    sample = sample(c("s1", "s2"), 300, TRUE),
    condition = sample(c("control", "case"), 300, TRUE),
    subject = sample(c("p1", "p2", "p3"), 300, TRUE),
    from = sample(LETTERS[1:4], 300, TRUE),
    to = sample(LETTERS[1:4], 300, TRUE),
    distance = runif(300),
    stringsAsFactors = FALSE
  )
  native <- count_native(
    edges$sample,
    edges$condition,
    edges$subject,
    edges$from,
    edges$to
  )
  reference <- stats::aggregate(
    distance ~ sample + condition + subject + from + to,
    data = edges,
    FUN = length
  )
  colnames(reference)[colnames(reference) == "distance"] <- "count"
  keys <- c("sample", "condition", "subject", "from", "to")
  order_rows <- function(x) {
    out <- x[do.call(order, x[keys]), c(keys, "count"), drop = FALSE]
    rownames(out) <- NULL
    out
  }
  expect_equal(order_rows(native), order_rows(reference))
})
