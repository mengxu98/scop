enrichment_bar_fixture <- function() {
  tab <- expand.grid(
    term = 1:3,
    Database = c("GO_BP", "GO_CC"),
    Groups = c("A", "B"),
    stringsAsFactors = FALSE
  )
  tab$ID <- paste0("term", tab$term)
  tab$Description <- "Repeated description"
  tab$p.adjust <- c(0.001, 0.02, 0.04)[tab$term]
  tab$pvalue <- tab$p.adjust / 2
  tab$Count <- tab$term + 1
  tab$geneID <- c("A/B", "C/D/E", NA_character_)[tab$term]
  list(enrichment = tab)
}

test_that("bars select terms per database and preserve duplicate labels", {
  plots <- EnrichmentPlot(
    res = enrichment_bar_fixture(),
    db = c("GO_CC", "GO_BP"),
    plot_type = "bar",
    show_genes = TRUE,
    split_by = "Groups",
    topTerm = 2,
    combine = FALSE,
    color_by = "Database",
    palcolor = c(GO_BP = "blue", GO_CC = "red")
  )
  expect_length(plots, 2)
  for (p in plots) {
    expect_s3_class(p, "ggplot")
    expect_equal(
      as.character(p$data$Database),
      rep(c("GO_CC", "GO_BP"), each = 2)
    )
    expect_equal(p$data$ID, rep(c("term1", "term2"), 2))
    expect_equal(length(unique(p$data$.key)), 4)
    expect_equal(p$data$.genes, rep(c("A, B", "C, D, E"), 2))
    expect_equal(p$data$metric, -log10(p$data$p.adjust))
    expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
    built <- ggplot2::ggplot_build(p)
    expect_equal(
      unname(built$plot$scales$get_scales("fill")$map(c("GO_CC", "GO_BP"))),
      c(
        "red",
        "blue"
      )
    )
  }
  expect_equal(
    plots[[1]]$scales$get_scales("y")$limits,
    plots[[2]]$scales$get_scales("y")$limits
  )
})

test_that("bars honor explicit IDs, metrics and panel splitting", {
  res <- enrichment_bar_fixture()
  plots <- EnrichmentPlot(
    res = res,
    db = "GO",
    plot_type = "bar",
    show_genes = TRUE,
    id_use = list(B = "term3"),
    padjustCutoff = NULL,
    pvalueCutoff = 0.001,
    split_by = c("Database", "Groups"),
    combine = FALSE
  )
  expect_length(plots, 2)
  expect_true(all(vapply(plots, function(p) nrow(p$data) == 1L, logical(1))))
  expect_equal(plots[[1]]$data$ID, "term3")
  expect_equal(plots[[1]]$data$.genes, "")
  expect_equal(plots[[1]]$labels$y, "-log10(pvalue)")
  expect_s3_class(
    EnrichmentPlot(
      res = res,
      db = "GO",
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups"
    ),
    "patchwork"
  )
})

test_that("bars handle zero, missing and invalid values explicitly", {
  res <- enrichment_bar_fixture()
  res$enrichment$p.adjust[1:2] <- c(0, NA_real_)
  expect_warning(
    p <- EnrichmentPlot(
      res = res,
      db = "GO_BP",
      group_use = "A",
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups"
    ),
    "missing p-values"
  )
  expect_true(all(is.finite(p$data$metric)))
  expect_equal(p$data$metric[1], -log10(.Machine$double.xmin))
  res$enrichment$p.adjust[1] <- -1
  expect_error(
    EnrichmentPlot(
      res = res,
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups"
    ),
    "between 0 and 1"
  )
  res$enrichment$p.adjust[] <- 1
  expect_error(
    EnrichmentPlot(
      res = res,
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups"
    ),
    "No term enriched"
  )
  expect_error(
    EnrichmentPlot(
      res = enrichment_bar_fixture(),
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups",
      topTerm = 0
    ),
    "positive integer"
  )
})

test_that("optional annotations do not require unused columns", {
  res <- enrichment_bar_fixture()
  res$enrichment$geneID <- res$enrichment$Count <- NULL
  expect_error(
    EnrichmentPlot(
      res = res,
      plot_type = "bar",
      show_genes = TRUE,
      split_by = "Groups"
    ),
    "Missing enrichment columns"
  )
  p <- EnrichmentPlot(
    res = res,
    plot_type = "bar",
    split_by = "Groups",
    group_use = "A",
    show_genes = FALSE,
    show_count = FALSE,
    character_width = 8
  )
  expect_true(all(gsub("\n", " ", p$data$.term) == p$data$Description))
  expect_true(all(grepl("\n", p$data$.term)))
  expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
})

test_that("bars read the established Seurat enrichment result key", {
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    matrix(
      1:12,
      3,
      dimnames = list(
        c(
          "a",
          "b",
          "c"
        ),
        paste0("cell", 1:4)
      )
    ),
    sparse = TRUE
  ))
  object@tools$Enrichment_celltype_wilcox <- enrichment_bar_fixture()
  p <- EnrichmentPlot(
    object,
    group.by = "celltype",
    group_use = "B",
    db = "GO",
    plot_type = "bar",
    show_genes = TRUE,
    split_by = "Groups"
  )
  expect_equal(unique(as.character(p$data$Groups)), "B")
  expect_equal(nrow(p$data), 6)
})

test_that("short bars retain the entire term and omit a redundant database band", {
  res <- enrichment_bar_fixture()
  res$enrichment$p.adjust[1] <- 1e-40
  p <- EnrichmentPlot(
    res = res,
    group_use = "A",
    db = "GO_BP",
    plot_type = "bar",
    show_genes = TRUE,
    split_by = "Groups"
  )
  expect_equal(p$data$.term, p$data$Description)
  expect_false(any(vapply(
    p$layers,
    function(x) inherits(x$geom, "GeomShadowText"),
    logical(1)
  )))
  expect_true(all(ggplot2::ggplot_build(p)$data[[1]]$alpha %in% c(NA_real_, 1)))
})

test_that("gene labels show only the remaining number and keep metrics unchanged", {
  r <- enrichment_bar_fixture()
  r$enrichment$GeneRatio <- "3/9"
  r$enrichment$BgRatio <- "3/15"
  r$enrichment$geneID <- rep(c("A/B/C/D/E/F", "A/B/C/D", NA_character_), 4)
  for (kind in c("bar", "dot", "lollipop")) {
    draw <- function(...) {
      EnrichmentPlot(
        res = r,
        group_use = "A",
        db = "GO_BP",
        plot_type = kind,
        ...
      )
    }
    off <- draw()
    on <- draw(show_genes = TRUE)
    expect_equal(
      on$theme$panel.border$linewidth * 2,
      off$theme$panel.border$linewidth
    )
    plain <- draw(border = FALSE)
    expect_identical(plain$theme$panel.border, off$theme$panel.border)
    expect_true(any(vapply(
      plain$layers,
      function(layer) isTRUE(is.na(layer$aes_params$colour)),
      logical(1)
    )))
    expect_s3_class(
      draw(
        show_genes = TRUE,
        theme_args = list(panel.border = ggplot2::element_blank())
      )$theme$panel.border,
      "element_blank"
    )
    expect_identical(on$coordinates$clip, "off")
    expect_identical(off$coordinates$clip, "on")
    expect_identical(on$data$ID, off$data$ID)
    expect_identical(on$data$metric, off$data$metric)
    expect_equal(on$data$.genes, c("A, B, C, D (2)", "A, B, C, D", ""))
    expect_s3_class(ggplot2::ggplotGrob(on), "gtable")
    expect_equal(
      draw(show_genes = TRUE, gene_nlabel = 1)$data$.genes[1],
      "A (5)"
    )
    expect_equal(
      draw(show_genes = TRUE, gene_nlabel = Inf, gene_width = Inf)$data$.genes[
        1
      ],
      "A, B, C, D, E, F"
    )
    expect_error(draw(show_genes = TRUE, gene_nlabel = 0), "gene_nlabel")
    if (kind == "bar") {
      expect_length(off$layers, 2)
      expect_length(on$layers, 3)
      expect_identical(
        on$layers[[2]]$geom_params$offset_x_pt,
        on$layers[[3]]$geom_params$offset_x_pt
      )
      expect_false(any(grepl(
        "  $",
        ggplot2::ggplot_build(on)$data[[2]]$label
      )))
      both <- draw(show_genes = TRUE, show_count = TRUE)
      expect_equal(ggplot2::ggplot_build(both)$data[[2]]$label, both$data$Count)
    }
  }
})

test_that("gene width leaves complete names and counts hidden entries", {
  r <- enrichment_bar_fixture()
  r$enrichment$geneID[1:3] <- c("A/B", "A/B/C/D/E", " / /")
  plot <- function(width) {
    EnrichmentPlot(
      res = r,
      plot_type = "bar",
      group_use = "A",
      db = "GO_BP",
      show_genes = TRUE,
      gene_width = width
    )
  }
  expect_equal(plot(4)$data$.genes, c("A, B", "(5)", ""))
  expect_equal(plot(8)$data$.genes[2], "A, B (3)")
})
