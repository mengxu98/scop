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
  expect_equal(a$peaks$xmax - a$peaks$xmin, (a$peaks$end - a$peaks$start) / unname(vapply(a$peaks$chrom, function(x) diff(a$windows[[x]]), numeric(1))))
  built <- ggplot2::ggplot_build(p)$data
  expect_equal(built[[1]]$x, built[[1]]$xend)
  expect_equal(built[[1]]$yend, rep(.1, 4))
  expect_true(all(built[[1]]$linetype == "23"))
  expect_true(all(built[[3]]$linetype == "solid"))
  expect_true(all(built[[4]]$linetype == "solid"))
  expect_true(all(a$gene_paths$y > .1 & a$gene_paths$y < min(a$tf_paths$y)))
  right <- split(subset(a$gene_paths, lane == 1), subset(a$gene_paths, lane == 1)$key)
  for (i in seq_len(length(right) - 1L)) {
    for (j in seq.int(i + 1L, length(right))) {
      x <- seq(max(min(right[[i]]$x), min(right[[j]]$x)), 1.035, length.out = 100)
      expect_true(all(stats::approx(right[[i]]$x, right[[i]]$y, x)$y <
        stats::approx(right[[j]]$x, right[[j]]$y, x)$y))
    }
  }
  expect_identical(attr(GRNPlot(chains, type = "genomic", top_n = 1), "grn_data")$chains, chains[3, , drop = FALSE])
  expect_error(GRNPlot(transform(chains, Region = "chr1:10-3"), type = "genomic"), "increasing")
  expect_error(GRNPlot(transform(chains, Region = "chr1:10-10"), type = "genomic"), "increasing")
  expect_error(GRNPlot(chains[c("TF", "Region", "Gene")], type = "genomic", top_n = 1), "triplet_rank")
  expect_error(GRNPlot(chains), "GRNResult")
})
