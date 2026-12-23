test_that("genomic tracks preserve exact intervals and order peak-to-gene routes", {
  chains <- data.frame(
    TF = c("TF1", "TF2", "TF1", "TF3", "TF2"),
    Region = c("chr1:3-5", "chr1:3-5", "chr1:6-8", "chr1:9-10", "chr2:3-5"),
    Gene = c("G1", "G1", "G1", "G1", "G2"),
    triplet_rank = c(4, 2, 1, 3, 5)
  )
  p <- GRNPlot(chains, type = "genomic")
  a <- attr(p, "grn_data")
  expect_identical(a$chains, chains)
  expect_identical(a$peaks$Region, unique(chains$Region))
  expect_equal(a$peaks$midpoint, c(4, 7, 9.5, 4))
  expect_equal(nrow(unique(a$tf_paths[c("lane", "TF", "Region")])), 5)
  expect_equal(nrow(unique(a$gene_paths[c("lane", "Region", "Gene")])), 4)
  expect_equal(
    a$peaks$xmax - a$peaks$xmin,
    (a$peaks$end - a$peaks$start) /
      unname(vapply(
        a$peaks$chrom,
        function(x) diff(a$windows[[x]]),
        numeric(1)
      ))
  )
  built <- ggplot2::ggplot_build(p)$data
  expect_equal(built[[1]]$x, built[[1]]$xend)
  expect_equal(built[[1]]$yend, rep(.1, 4))
  expect_true(all(built[[1]]$linetype == "23"))
  expect_true(all(built[[3]]$linetype == "solid"))
  expect_true(all(built[[4]]$linetype == "solid"))
  expect_true(all(a$gene_paths$y > .1 & a$gene_paths$y < min(a$tf_paths$y)))
  right <- split(
    subset(a$gene_paths, lane == 1),
    subset(a$gene_paths, lane == 1)$key
  )
  for (i in seq_len(length(right) - 1L)) {
    for (j in seq.int(i + 1L, length(right))) {
      x <- seq(
        max(min(right[[i]]$x), min(right[[j]]$x)),
        1.035,
        length.out = 100
      )
      expect_true(all(
        stats::approx(right[[i]]$x, right[[i]]$y, x)$y <
          stats::approx(right[[j]]$x, right[[j]]$y, x)$y
      ))
    }
  }
  expect_identical(
    attr(GRNPlot(chains, type = "genomic", top_n = 1), "grn_data")$chains,
    chains[3, , drop = FALSE]
  )
  expect_error(
    GRNPlot(transform(chains, Region = "chr1:10-3"), type = "genomic"),
    "increasing"
  )
  expect_error(
    GRNPlot(transform(chains, Region = "chr1:10-10"), type = "genomic"),
    "increasing"
  )
  expect_error(
    GRNPlot(chains[c("TF", "Region", "Gene")], type = "genomic", top_n = 1),
    "triplet_rank"
  )
  expect_error(GRNPlot(chains), "GRNResult")
})

test_that("genomic routes order nested peaks by midpoint and break ties consistently", {
  chains <- data.frame(
    TF = c("TF1", "TF2", "TF3"),
    Region = c("chr1:100-900", "chr1:200-300", "chr1:450-550"),
    Gene = "G1"
  )
  plot_data <- function(x) attr(GRNPlot(x, type = "genomic"), "grn_data")
  drawn <- plot_data(chains)
  peaks <- drawn$peaks
  expect_identical(drawn$chains, chains)
  expect_identical(peaks$Region, chains$Region[c(2, 1, 3)])
  expect_equal(peaks$start, c(200, 100, 450))
  expect_equal(peaks$end, c(300, 900, 550))
  expect_equal(peaks$midpoint, c(250, 500, 500))

  routes <- split(drawn$gene_paths, drawn$gene_paths$key)
  expect_equal(
    vapply(routes, function(x) x$x[1], numeric(1), USE.NAMES = FALSE),
    peaks$x
  )
  for (i in seq_len(length(routes) - 1L)) {
    for (j in seq.int(i + 1L, length(routes))) {
      x <- seq(max(routes[[i]]$x[1], routes[[j]]$x[1]), 1.035, length.out = 101)
      lower <- stats::approx(routes[[i]]$x, routes[[i]]$y, x)$y
      upper <- stats::approx(routes[[j]]$x, routes[[j]]$y, x)$y
      if (peaks$midpoint[i] == peaks$midpoint[j]) {
        expect_equal(lower[1], upper[1])
        expect_true(all(lower[-1] < upper[-1]))
      } else {
        expect_true(all(lower < upper))
      }
    }
  }
  shuffled <- plot_data(chains[c(3, 2, 1), , drop = FALSE])
  rownames(drawn$gene_paths) <- rownames(shuffled$gene_paths) <- NULL
  expect_identical(drawn$gene_paths, shuffled$gene_paths)
})
