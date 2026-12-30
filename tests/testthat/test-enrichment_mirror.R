mirror_fixture <- function() {
  tab <- expand.grid(
    ID = c("one", "two", "three"),
    Database = c("GO_BP", "GO_CC"),
    Groups = c("A", "B"),
    stringsAsFactors = FALSE
  )
  tab$Description <- paste("Complete pathway", tab$ID)
  tab$p.adjust <- rep(c(0.001, 0.01, 0.03), 4)
  tab$p.adjust[tab$Groups == "B"] <- tab$p.adjust[tab$Groups == "B"]^2
  tab$Count <- 3L
  tab$geneID <- "G1/G2/G3"
  list(enrichment = tab)
}

test_that("mirror results preserve ranking, full labels, colors and numeric geometry", {
  p <- EnrichmentPlot(
    plot_type = "mirror",
    res = mirror_fixture(),
    group_use = c("A", "B"),
    db = c("GO_CC", "GO_BP"),
    topTerm = 2,
    palcolor = c(B = "red", A = "blue")
  )
  expect_equal(nrow(p$data), 8)
  expect_equal(p$data$.term, p$data$Description)
  expect_equal(p$data$.xmax - p$data$.xmin, -log10(p$data$p.adjust))
  expect_true(all(p$data$.xmin[p$data$Groups == "A"] < 0))
  expect_true(all(p$data$.xmax[p$data$Groups == "B"] > 0))
  expect_false(any(vapply(
    p$layers,
    function(x) inherits(x$geom, "GeomPoint"),
    logical(1)
  )))
  built <- ggplot2::ggplot_build(p)
  bars <- built$data[[1]]
  values <- built$data[[4]]
  expect_equal(bars$xmax - bars$xmin, p$data$.score)
  expect_equal(values$colour, bars$fill)
  expect_equal(values$label, rep("n=3", 8))
  expect_true(all(values$x * p$data$.side > p$data$.score))
  expect_true(all(p$data$.text_x * p$data$.side < 0))
  expect_true(all(bars$fill[p$data$Groups == "A"] == "blue"))
  expect_true(all(bars$fill[p$data$Groups == "B"] == "red"))
  expect_false(anyDuplicated(p$data$.y) > 0)
  for (db in unique(p$data$Database)) {
    rows <- subset(p$data, Database == db)
    expect_gt(
      min(rows$.y[rows$Groups == "B"]),
      max(rows$.y[rows$Groups == "A"])
    )
  }
  expect_true(all(p$data$.genes == ""))
  expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
})

test_that("mirror axes and group order adapt without changing result values", {
  p <- EnrichmentPlot(
    plot_type = "mirror",
    res = mirror_fixture(),
    group_use = c("B", "A"),
    db = "GO"
  )
  expect_true(all(p$data$.xmin[p$data$Groups == "B"] < 0))
  q <- EnrichmentPlot(
    plot_type = "mirror",
    res = mirror_fixture(),
    group_use = c("B", "A"),
    db = "GO",
    symmetric_axis = TRUE,
    term_size = 4
  )
  expect_equal(p$data$.score, q$data$.score)
  lims <- q$scales$get_scales("x")$limits
  expect_equal(lims[2], -lims[1])
})

test_that("mirror handles zero, missing and unbalanced database results", {
  res <- mirror_fixture()
  res$enrichment$p.adjust[1] <- 0
  res$enrichment$p.adjust[2] <- NA_real_
  res$enrichment <- subset(
    res$enrichment,
    !(Groups == "B" & Database == "GO_CC")
  )
  expect_warning(
    p <- EnrichmentPlot(
      plot_type = "mirror",
      res = res,
      group_use = c("A", "B"),
      db = "GO"
    ),
    "missing adjusted"
  )
  expect_true(all(is.finite(p$data$.score)))
  expect_equal(max(p$data$.score), -log10(.Machine$double.xmin))
  expect_error(
    EnrichmentPlot(plot_type = "mirror", res = res, group_use = "A"),
    "exactly two"
  )
  expect_error(
    EnrichmentPlot(
      plot_type = "mirror",
      res = mirror_fixture(),
      group_use = c("A", "C"),
      db = "GO"
    ),
    "Both selected"
  )
  expect_error(
    EnrichmentPlot(
      plot_type = "mirror",
      res = mirror_fixture(),
      group_use = c("A", "B"),
      band_gap = -1
    ),
    "band_gap"
  )
})

test_that("mirror reads the saved object key and permits custom result lists", {
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(1:12, 3, dimnames = list(letters[1:3], paste0("c", 1:4))),
    sparse = TRUE
  ))
  object@tools$Enrichment_custom_wilcox <- mirror_fixture()
  p <- EnrichmentPlot(
    object,
    plot_type = "mirror",
    group_use = c("A", "B"),
    db = "GO"
  )
  expect_equal(nrow(p$data), 12)
  expect_error(
    EnrichmentPlot(
      object,
      plot_type = "mirror",
      group.by = "wrong",
      group_use = c("A", "B")
    ),
    "No enrichment result"
  )
})

test_that("mirror plots use finite display labels for missing descriptions", {
  res <- mirror_fixture()
  res$enrichment$Description[1:2] <- c(NA_character_, "  ")
  original <- res
  p <- EnrichmentPlot(
    plot_type = "mirror",
    res = res,
    group_use = c("A", "B"),
    db = "GO_BP"
  )
  expect_identical(res, original)
  missing <- is.na(p$data$Description) | !nzchar(trimws(p$data$Description))
  expect_equal(p$data$.term[missing], p$data$ID[missing])
  expect_true(all(is.finite(p$scales$get_scales("x")$limits)))
})

test_that("mirror defaults place legend at bottom and scale right extent for long labels", {
  res <- mirror_fixture()
  res$enrichment$p.adjust[res$enrichment$Groups == "A"] <- 1e-40
  res$enrichment$p.adjust[res$enrichment$Groups == "B"] <- 1e-8
  res$enrichment$Description[res$enrichment$Groups == "B"] <-
    "regulation of trans-synaptic signaling and plasticity"
  p_default <- EnrichmentPlot(
    plot_type = "mirror",
    res = res,
    group_use = c("A", "B"),
    db = "GO_BP"
  )
  expect_equal(p_default$theme$legend.position, "bottom")
  expect_equal(p_default$theme$legend.direction, "horizontal")
  xlims <- p_default$scales$get_scales("x")$limits
  expect_gt(xlims[2], 8 * 1.5)

  p_none <- EnrichmentPlot(
    plot_type = "mirror",
    res = res,
    group_use = c("A", "B"),
    db = "GO_BP",
    legend.position = "none"
  )
  expect_equal(p_none$theme$legend.position, "none")
})

test_that("mirror selects available GO branches and respects explicit limits", {
  res <- mirror_fixture()
  p <- EnrichmentPlot(res = res, plot_type = "mirror", group_use = c("A", "B"))
  expect_setequal(p$data$Database, c("GO_BP", "GO_CC"))
  expect_equal(nrow(p$data), 12L)
  expect_error(
    EnrichmentPlot(
      res = res,
      plot_type = "mirror",
      group_use = c("A", "B"),
      pvalueCutoff = 0.01
    ),
    "padjustCutoff"
  )
  expect_false(any(grepl(
    "enrichment.*mirror",
    getNamespaceExports("scop"),
    ignore.case = TRUE
  )))
})

test_that("mirror plots can omit genes and keep complete gene symbols", {
  res <- mirror_fixture()
  p <- EnrichmentPlot(
    res = res,
    plot_type = "mirror",
    group_use = c("A", "B"),
    show_genes = TRUE,
    gene_width = 6
  )
  expect_true(all(p$data$.genes == "G1 (2)"))
  expect_true(all(p$data$.count == ""))
  both <- EnrichmentPlot(
    res = res,
    plot_type = "mirror",
    group_use = c("A", "B"),
    show_genes = TRUE,
    show_count = TRUE
  )
  expect_true(all(both$data$.count == "n=3"))
  res$enrichment$geneID <- NULL
  q <- EnrichmentPlot(
    res = res,
    plot_type = "mirror",
    group_use = c("A", "B"),
    show_genes = FALSE
  )
  expect_true(all(q$data$.genes == ""))
  expect_equal(p$data$.score, q$data$.score)
  expect_s3_class(ggplot2::ggplotGrob(q), "gtable")
  expect_error(
    EnrichmentPlot(
      res = res,
      plot_type = "mirror",
      group_use = c("A", "B"),
      show_genes = TRUE
    ),
    "geneID"
  )
})

test_that("mirror counts are optional and default colors follow group order", {
  res <- mirror_fixture()
  res$enrichment$Count <- NULL
  res$enrichment$geneID <- NULL
  p <- EnrichmentPlot(res = res, plot_type = "mirror", group_use = c("B", "A"))
  expect_true(all(p$data$.count == ""))
  expect_equal(
    unname(p$scales$get_scales("fill")$palette(2)),
    unname(thisplot::palette_colors(
      n = 2,
      type = "discrete",
      palette = "Chinese"
    ))
  )
  q <- EnrichmentPlot(
    res = mirror_fixture(),
    plot_type = "mirror",
    group_use = c("A", "B"),
    show_count = FALSE
  )
  expect_true(all(q$data$.count == ""))
})

test_that("mirror bar outlines and panel frames are independent", {
  draw <- function(...) {
    EnrichmentPlot(
      plot_type = "mirror",
      res = mirror_fixture(),
      group_use = c("A", "B"),
      db = "GO_BP",
      ...
    )
  }
  framed <- draw()
  plain <- draw(border = FALSE)
  open <- draw(theme_use = ggplot2::theme_classic)
  expect_s3_class(framed$theme$panel.border, "element_rect")
  expect_identical(framed$theme$panel.border, plain$theme$panel.border)
  expect_s3_class(open$theme$panel.border, "element_blank")
  expect_identical(framed$data, plain$data)
  expect_identical(framed$layers[[1]]$aes_params$colour, "black")
  expect_true(is.na(plain$layers[[1]]$aes_params$colour))
  expect_identical(
    ggplot2::ggplot_build(framed)$data,
    ggplot2::ggplot_build(open)$data
  )
  expect_s3_class(
    draw(
      theme_args = list(panel.border = ggplot2::element_blank())
    )$theme$panel.border,
    "element_blank"
  )
  expect_identical(framed$theme$panel.grid.major.x$linetype, "dashed")
  expect_error(draw(border = NA), "border")
})
