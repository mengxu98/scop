mirror_fixture <- function() {
  tab <- expand.grid(
    ID = c("one", "two", "three"), Database = c("GO_BP", "GO_CC"),
    Groups = c("A", "B"), stringsAsFactors = FALSE
  )
  tab$Description <- paste("Complete pathway", tab$ID)
  tab$p.adjust <- rep(c(0.001, 0.01, 0.03), 4)
  tab$p.adjust[tab$Groups == "B"] <- tab$p.adjust[tab$Groups == "B"]^2
  tab$geneID <- "G1/G2/G3"
  list(enrichment = tab)
}

test_that("mirror results preserve ranking, full labels, colors and numeric geometry", {
  p <- EnrichmentMirrorPlot(
    res = mirror_fixture(), group_use = c("A", "B"),
    db = c("GO_CC", "GO_BP"), topTerm = 2, palcolor = c(B = "red", A = "blue")
  )
  expect_identical(p$theme$legend.position, "right")
  expect_equal(nrow(p$data), 8)
  expect_equal(p$data$.term, p$data$Description)
  expect_equal(p$data$.xmax - p$data$.xmin, -log10(p$data$p.adjust))
  expect_true(all(p$data$.xmin[p$data$Groups == "A"] < 0))
  expect_true(all(p$data$.xmax[p$data$Groups == "B"] > 0))
  expect_false(any(vapply(p$layers, function(x) inherits(x$geom, "GeomPoint"), logical(1))))
  built <- ggplot2::ggplot_build(p)
  expect_true(all(built$data[[5]]$colour %in% c("black", "white")))
  expect_equal(built$data[[5]]$colour[1L], "white")
  expect_equal(built$data[[5]]$colour[which.max(p$data$.score)], "black")
  expect_equal(built$data[[4]]$fill, built$data[[6]]$colour)
  expect_equal(built$data[[4]]$alpha, built$data[[6]]$alpha)
  expect_equal(built$data[[4]]$fill[p$data$Groups == "A"], rep("blue", 4))
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("mirror axes and group order adapt without changing result values", {
  p <- EnrichmentMirrorPlot(res = mirror_fixture(), group_use = c("B", "A"), db = "GO")
  expect_true(all(p$data$.xmin[p$data$Groups == "B"] < 0))
  q <- EnrichmentMirrorPlot(
    res = mirror_fixture(), group_use = c("B", "A"),
    db = "GO", symmetric_axis = TRUE, term_size = 4
  )
  expect_equal(p$data$.score, q$data$.score)
  expect_equal(q$layers[[7]]$data$x, -q$layers[[8]]$data$x)
  expect_no_warning(ggplot2::ggplotGrob(q))
})

test_that("mirror handles zero, missing and unbalanced database results", {
  res <- mirror_fixture()
  res$enrichment$p.adjust[1] <- 0
  res$enrichment$p.adjust[2] <- NA_real_
  res$enrichment <- subset(res$enrichment, !(Groups == "B" & Database == "GO_CC"))
  expect_warning(p <- EnrichmentMirrorPlot(res = res, group_use = c("A", "B"), db = "GO"), "missing adjusted")
  expect_true(all(is.finite(p$data$.score)))
  expect_equal(max(p$data$.score), -log10(.Machine$double.xmin))
  expect_no_warning(ggplot2::ggplotGrob(p))
  expect_error(EnrichmentMirrorPlot(res = res, group_use = "A"), "exactly two")
  expect_error(EnrichmentMirrorPlot(res = mirror_fixture(), group_use = c("A", "C"), db = "GO"), "Both selected")
  expect_error(EnrichmentMirrorPlot(res = mirror_fixture(), group_use = c("A", "B"), band_gap = -1), "band_gap")
})

test_that("mirror reads the saved object key and permits custom result lists", {
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(matrix(1:12, 3,
    dimnames = list(letters[1:3], paste0("c", 1:4))
  ), sparse = TRUE))
  object@tools$Enrichment_custom_wilcox <- mirror_fixture()
  p <- EnrichmentMirrorPlot(object, group_use = c("A", "B"), db = "GO")
  expect_equal(nrow(p$data), 12)
  expect_error(EnrichmentMirrorPlot(object, group.by = "wrong", group_use = c("A", "B")), "Missing saved")
})


test_that("mirror plots use finite display labels for missing descriptions", {
  res <- mirror_fixture()
  res$enrichment$Description[1:2] <- c(NA_character_, "  ")
  original <- res
  p <- EnrichmentMirrorPlot(res = res, group_use = c("A", "B"), db = "GO_BP")
  expect_identical(res, original)
  missing <- is.na(p$data$Description) | !nzchar(trimws(p$data$Description))
  expect_equal(p$data$.term[missing], p$data$ID[missing])
  expect_true(all(is.finite(p$scales$get_scales("x")$limits)))
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("mirror plots show group labels without repeating them in a title", {
  res <- mirror_fixture()
  res$enrichment$Database <- "custom"
  p <- EnrichmentMirrorPlot(res = res, group_use = c("A", "B"), db = "custom")
  expect_null(p$labels$title)
  expect_null(p$labels$subtitle)
  expect_null(p$labels$caption)
  p <- EnrichmentMirrorPlot(res = res, group_use = c("A", "B"), db = "custom", title = "My comparison")
  expect_equal(p$labels$title, "My comparison")
})

test_that("mirror term text follows displayed fill without truncating long names", {
  res <- mirror_fixture()
  res$enrichment$p.adjust <- rep(c(0.001, 0.01, 0.03), 4)
  res$enrichment$Groups <- factor(res$enrichment$Groups, levels = c("B", "A"))
  res$enrichment$Description <- paste(rep("Complete pathway name", 4), collapse = " ")
  original <- res
  p <- EnrichmentMirrorPlot(
    res = res, group_use = c("A", "B"), db = "GO",
    palcolor = c(A = "black", B = "white"), alpha_range = c(0.1, 1)
  )
  layers <- ggplot2::ggplot_build(p)$data
  expect_equal(layers[[5]]$colour[which.max(p$data$.score[p$data$Groups == "A"])], "white")
  expect_true(all(layers[[5]]$colour[p$data$Groups == "B"] == "black"))
  expect_true(all(layers[[5]]$alpha == 1))
  expect_equal(layers[[5]]$label, p$data$Description)
  expect_identical(res, original)
  expect_no_warning(ggplot2::ggplotGrob(p))
})
