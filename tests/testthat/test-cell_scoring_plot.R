make_scoreplot_srt <- function(n_cells = 24L, n_genes = 6L) {
  counts <- matrix(rpois(n_genes * n_cells, lambda = 5), nrow = n_genes)
  rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt$celltype <- factor(rep(c("A", "B", "C"), length.out = n_cells))
  srt$AUC_one <- seq(0.01, 0.49, length.out = n_cells)
  srt$AUC_two <- rev(srt$AUC_one)
  angle <- seq(0, 2 * pi, length.out = n_cells + 1L)[-1L]
  embedding <- cbind(UMAP_1 = cos(angle), UMAP_2 = sin(angle))
  rownames(embedding) <- colnames(srt)
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = SeuratObject::DefaultAssay(srt)
  )
  srt
}

test_that("CellScoringPlot returns group/feature component pairs", {
  srt <- make_scoreplot_srt()
  original_meta <- srt@meta.data

  plots <- CellScoringPlot(
    srt,
    features = c("Program one" = "AUC_one", "Program two" = "AUC_two"),
    group.by = "celltype",
    reduction = "umap",
    add_bar = FALSE,
    point.fraction = 1,
    combine = FALSE,
    verbose = FALSE
  )

  expect_length(plots, 6L)
  expect_named(
    plots,
    c(
      "group_umap",
      "group_legend",
      "umap_Program one",
      "umap_Program two",
      "stats_Program one",
      "stats_Program two"
    )
  )
  expect_true(all(vapply(plots, inherits, logical(1), what = "ggplot")))
  expect_equal(
    nrow(ggplot2::layer_data(plots[["stats_Program one"]], 2)),
    ncol(srt)
  )
  expect_identical(srt@meta.data, original_meta)

  combined <- CellScoringPlot(
    srt,
    features = c("AUC_one", "AUC_two"),
    group.by = "celltype",
    reduction = "umap",
    thresholds = 0.25,
    ncol = 3,
    nrow = 2,
    verbose = FALSE
  )
  expect_s3_class(combined, "patchwork")
})

test_that("CellScoringPlot infers highlights without redundant display parameters", {
  args <- names(formals(CellScoringPlot))
  expect_true("method" %in% args)
  expect_false("highlight.groups" %in% args)
  expect_false("theme.base.size" %in% args)
  expect_false("feature.palette" %in% args)
  expect_false("feature.palcolor" %in% args)
  expect_false("legend.labels" %in% args)
  expect_false(any(
    c(
      "auc",
      "auc_palette",
      "auc_palcolor",
      "show.auc.legend"
    ) %in%
      args
  ))
  expect_true(all(
    c(
      "scores",
      "score.palette",
      "score.palcolor",
      "show.score.legend"
    ) %in%
      args
  ))
  expect_true(all(c("bar.text.size", "bar.text.color") %in% args))

  highlights <- scoreplot_highlights(
    labels = c("Display A", "B", "Unmatched"),
    sources = c("A", "score_b", "score_c"),
    groups = c("A", "B", "C")
  )
  expect_identical(
    highlights,
    list("Display A" = "A", "B" = "B", "Unmatched" = character())
  )

  groups <- factor(rep(c("A", "B", "C"), c(1000, 20, 3)))
  expect_identical(
    scoreplot_group_labels(
      groups,
      labels = c("Display A", "B"),
      sources = c("A", "score_b")
    ),
    c(A = "Display A (n = 1,000)", B = "B (n = 20)", C = "C (n = 3)")
  )
})

test_that("CellScoringPlot discovers the latest CellScoring AUCell result", {
  srt <- make_scoreplot_srt(n_genes = 120L)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  programs <- list(
    "Program A" = paste0("gene", 1:35),
    "Program B" = paste0("gene", 36:70)
  )
  scored <- suppressWarnings(CellScoring(
    srt,
    features = programs,
    method = "AUCell",
    backend = "cpp",
    classification = FALSE,
    name = "score",
    verbose = FALSE
  ))

  record <- tail(scored@misc$CellScoring$records, 1L)[[1L]]
  expect_identical(record$method, "AUCell")
  expect_identical(
    record$features,
    c("Program A" = "score_Program.A", "Program B" = "score_Program.B")
  )

  plots <- CellScoringPlot(
    scored,
    group.by = "celltype",
    reduction = "umap",
    add_box = FALSE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )
  expect_named(
    plots,
    c(
      "group_umap",
      "group_legend",
      "umap_Program A",
      "umap_Program B",
      "stats_Program A",
      "stats_Program B"
    )
  )
  expect_identical(plots[["umap_Program A"]]$labels$title, "Program A")

  assay_scored <- suppressWarnings(CellScoring(
    srt,
    features = programs,
    method = "AUCell",
    backend = "cpp",
    classification = FALSE,
    name = "program_auc",
    new_assay = TRUE,
    store_metadata = FALSE,
    verbose = FALSE
  ))
  expect_false(any(
    c("program_auc_Program.A", "program_auc_Program.B") %in%
      colnames(assay_scored@meta.data)
  ))
  assay_plots <- CellScoringPlot(
    assay_scored,
    group.by = "celltype",
    reduction = "umap",
    add_box = FALSE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )
  expect_true(all(
    c("umap_Program A", "umap_Program B") %in%
      names(
        assay_plots
      )
  ))
})

test_that("CellScoringPlot selects and labels the requested scoring method", {
  srt <- make_scoreplot_srt(n_genes = 120L)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  programs <- list(
    "Program A" = paste0("gene", 1:35),
    "Program B" = paste0("gene", 36:70)
  )
  scored <- suppressWarnings(CellScoring(
    srt,
    features = programs,
    method = c("AUCell", "Seurat"),
    backend = "cpp",
    classification = FALSE,
    name = "score",
    verbose = FALSE
  ))

  plots <- CellScoringPlot(
    scored,
    method = "Seurat",
    group.by = "celltype",
    reduction = "umap",
    add_box = TRUE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )
  expect_true(all(c("umap_Program A", "umap_Program B") %in% names(plots)))
  expect_identical(plots[["umap_Program A"]]$labels$colour, "Seurat")
  expect_identical(plots[["stats_Program A"]]$labels$y, "Seurat")

  explicit_scores <- as.matrix(scored@meta.data[,
    unname(
      tail(scored@misc$CellScoring$records, 1L)[[1L]]$features
    ),
    drop = FALSE
  ])
  explicit_plots <- CellScoringPlot(
    scored,
    method = "Seurat",
    scores = explicit_scores,
    group.by = "celltype",
    reduction = "umap",
    add_box = FALSE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )
  expect_identical(
    explicit_plots[["umap_score_Seurat_Program.A"]]$labels$colour,
    "Seurat"
  )

  expect_error(
    CellScoringPlot(
      scored,
      method = "Seurat",
      group.by = "celltype",
      reduction = "umap",
      add_bar = TRUE,
      combine = FALSE,
      verbose = FALSE
    ),
    "Automatic thresholds are only available for AUCell"
  )
})

test_that("CellScoringPlot preserves the number of cells and numeric scores", {
  srt <- make_scoreplot_srt()
  plots <- CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    reduction = "umap",
    thresholds = 0.25,
    show.score.legend = TRUE,
    combine = FALSE,
    verbose = FALSE
  )

  score_umap <- plots[["umap_A"]]
  expect_equal(score_umap$labels$title, "A")
  expect_equal(score_umap$labels$colour, "AUC")
  expect_match(score_umap$theme$plot.title$colour, "^#[0-9A-Fa-f]{6}$")
  expect_gte(length(score_umap$layers), 2L)
  expect_false(any(vapply(
    score_umap$layers,
    function(x) grepl("Text|Label", class(x$geom)[[1]]),
    logical(1)
  )))
  score_layers <- ggplot2::ggplot_build(score_umap)$data
  score_scattermore <- vapply(
    score_umap$layers,
    function(layer) inherits(layer$geom, "GeomScattermore"),
    logical(1)
  )
  expect_false(any(score_scattermore))
  score_point_layers <- vapply(
    score_umap$layers,
    function(layer) inherits(layer$geom, "GeomPoint"),
    logical(1)
  )
  expect_true(any(score_point_layers))
  expect_equal(
    sum(vapply(score_layers[score_point_layers], nrow, integer(1))),
    ncol(srt)
  )
  expect_true(is.numeric(score_umap$data$group.by))
  ids <- rownames(score_umap$data)
  expect_setequal(ids, colnames(srt))
  expect_equal(score_umap$data$group.by, unname(srt$AUC_one[ids]))
  expect_equal(
    score_umap$data$x,
    unname(SeuratObject::Embeddings(srt, "umap")[ids, 1])
  )
  expect_equal(
    score_umap$scales$get_scales("colour")$limits,
    range(srt$AUC_one)
  )
  expect_gt(
    length(unique(score_layers[[which(score_point_layers)[1]]]$colour)),
    1L
  )
})

test_that("CellScoringPlot accepts both score-matrix orientations", {
  srt <- make_scoreplot_srt()
  feature_by_cell <- rbind(program_a = srt$AUC_one, program_b = srt$AUC_two)
  colnames(feature_by_cell) <- colnames(srt)

  from_columns <- CellScoringPlot(
    srt,
    scores = feature_by_cell,
    features = c("A" = "program_a", "B" = "program_b"),
    group.by = "celltype",
    thresholds = 0.25,
    combine = FALSE,
    verbose = FALSE
  )
  from_rows <- CellScoringPlot(
    srt,
    scores = t(feature_by_cell),
    features = c("A" = "program_a", "B" = "program_b"),
    group.by = "celltype",
    thresholds = 0.25,
    combine = FALSE,
    verbose = FALSE
  )

  expect_equal(
    ggplot2::layer_data(from_columns[["stats_A"]], 1)$middle,
    ggplot2::layer_data(from_rows[["stats_A"]], 1)$middle
  )
})

test_that("CellScoringPlot controls box and threshold bar independently", {
  srt <- make_scoreplot_srt()

  box_only <- CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    thresholds = 0.25,
    add_box = TRUE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )[["stats_A"]]
  expect_s3_class(box_only, "ggplot")
  mean_layer <- box_only$layers[[length(box_only$layers)]]
  mean_grob <- mean_layer$geom_params$grob
  expect_s3_class(mean_layer$geom, "GeomCustomAnn")
  expect_equal(mean_grob$x, grid::unit(5, "pt"))
  expect_equal(mean_grob$y, grid::unit(1, "npc") - grid::unit(5, "pt"))
  expect_equal(mean_grob$just, c("left", "top"))
  expect_equal(mean_grob$gp$col, "grey50")

  bar_only <- CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    thresholds = 0.25,
    add_box = FALSE,
    add_bar = TRUE,
    combine = FALSE,
    verbose = FALSE
  )[["stats_A"]]
  expect_s3_class(bar_only, "ggplot")
  expect_equal(bar_only$labels$y, "Proportion")

  neither <- CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    add_box = FALSE,
    add_bar = FALSE,
    combine = FALSE,
    verbose = FALSE
  )[["stats_A"]]
  expect_s3_class(neither, "spacer")

  skip_if_not_installed("AUCell")
  auto_bar <- suppressWarnings(CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    add_box = FALSE,
    combine = FALSE,
    verbose = FALSE
  )[["stats_A"]])
  explicit_auto_bar <- suppressWarnings(CellScoringPlot(
    srt,
    features = c("A" = "AUC_one"),
    group.by = "celltype",
    thresholds = "auto",
    add_box = FALSE,
    combine = FALSE,
    verbose = FALSE
  )[["stats_A"]])
  expect_s3_class(auto_bar, "ggplot")
  expect_equal(
    ggplot2::layer_data(auto_bar, 1)$y,
    ggplot2::layer_data(explicit_auto_bar, 1)$y
  )
})
