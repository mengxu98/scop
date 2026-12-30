test_that("fold plots preserve effects and counts across cell types", {
  d <- data.frame(
    motif = rep(c("a", "b", "c"), 2),
    motif.name = rep(c("X", "Y", "Z"), 2),
    observed = 1:6,
    Group = rep(c("A", "B"), each = 3),
    fold.enrichment = c(2, .5, 0, .25, 4, NA),
    p.adjust = c(0, .8, 1, .6, .01, 1)
  )
  p <- EnrichmentPlot(res = d, plot_type = "scatter")
  expect_equal(p$data$Count, c(1, 5))
  expect_true(all(is.finite(ggplot2::ggplot_build(p)$data[[1]]$y)))
  e <- EnrichmentPlot(
    res = d,
    plot_type = "effect",
    group_use = c("B", "A"),
    topTerm = 1
  )
  expect_equal(levels(e$data$Groups), c("B", "A"))
  expect_equal(levels(e$data$term), c("X", "Y"))
  expect_equal(e$data$effect, c(2, -2, 1, -1))
  expect_equal(sum(e$data$pass), 2)
  expect_s3_class(ggplot2::ggplotGrob(e), "gtable")
  one <- EnrichmentPlot(
    res = list(results = d[1:3, -4]),
    plot_type = "effect",
    id_use = c("b", "a")
  )
  expect_equal(one$data$effect, e$data$effect[e$data$Groups == "A"])
  expect_equal(levels(one$data$term), levels(e$data$term))
  expect_error(
    EnrichmentPlot(res = d, plot_type = "scatter", group_use = "C"),
    "group_use"
  )
  expect_error(
    EnrichmentPlot(res = rbind(d, d), plot_type = "effect"),
    "unique"
  )
})
test_that("pathway fold plots accept ordinary enrichment results", {
  d <- data.frame(
    ID = c("a", "b"),
    Description = c("X", "Y"),
    Groups = "A",
    Database = "GO_BP",
    FoldEnrichment = c(1.1, 2),
    Count = c(6, 2),
    p.adjust = c(.01, .02)
  )
  p <- EnrichmentPlot(
    res = list(enrichment = d),
    plot_type = "scatter",
    combine = FALSE,
    topTerm = 1
  )
  expect_equal(p$scatter$layers[[2]]$data$ID, "a")
  expect_s3_class(ggplot2::ggplotGrob(p$scatter), "gtable")
  expect_error(
    EnrichmentPlot(
      res = list(enrichment = d),
      plot_type = "effect",
      id_use = "z"
    ),
    "id_use"
  )
})
