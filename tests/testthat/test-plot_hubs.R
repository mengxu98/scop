plot_hub_ccc_fixture <- function() {
  cells <- paste0("cell", seq_len(6))
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    seq_len(12),
    nrow = 2L,
    dimnames = list(c("G1", "G2"), cells)
  )))
  groups <- c("Ductal", "Ngn3-high-EP", "Pre-endocrine")
  object@tools$MDIC3 <- list(
    long_table = data.frame(
      sender = factor(groups[c(1, 2, 3, 1)], levels = groups),
      receiver = factor(groups[c(2, 3, 2, 1)], levels = groups),
      ligand = c("L1", "L2", "L3", "L4"),
      receptor = c("R1", "R2", "R3", "R4"),
      interaction_name = c("L1_R1", "L2_R2", "L3_R3", "L4_R4"),
      pathway_name = c("P1", "P1", "P2", "P2"),
      pvalue = 0.01,
      score = c(0.3, 0.4, 0.2, 0.8),
      stringsAsFactors = FALSE
    )
  )
  object
}

plot_hub_grn_fixture <- function() {
  tf_gene <- data.frame(
    regulator = c("TF1", "TF2", "TF1"),
    target = c("G1", "G2", "G2"),
    weight = c(0.9, -0.8, 0.4),
    beta = c(0.2, -0.3, 0.1),
    stringsAsFactors = FALSE
  )
  spec <- list(
    status = "computed",
    table_path = "tf_gene",
    source = "regulator",
    target = "target",
    score = "weight",
    source_type = "tf",
    target_type = "gene",
    score_type = "coefficient",
    directed = TRUE,
    sign_column = "beta",
    sign_basis = "coefficient",
    rank_by = "absolute_score"
  )
  structure(
    list(
      schema_version = "1.0",
      method = "fixture",
      implementation = "fixture",
      package_versions = character(),
      parameters = list(),
      input_summary = list(),
      resources = list(),
      execution = list(status = "completed"),
      groups = list(
        A = list(
          cells = c("C1", "C2"),
          native = list(tf_gene = tf_gene),
          layer_specs = list(tf_gene = spec),
          diagnostics = list()
        )
      )
    ),
    class = "GRNResult"
  )
}

test_that("CCCPlot dispatches core CCC heatmap, network, and stat views", {
  x <- plot_hub_ccc_fixture()

  p_auto <- CCCPlot(x, plot_type = "auto")
  expect_true(inherits(p_auto, c("ggplot", "patchwork", "Heatmap", "grob")))

  p_dot <- CCCPlot(x, plot_type = "dot")
  expect_true(inherits(p_dot, c("ggplot", "patchwork")))

  p_bar <- CCCPlot(x, plot_type = "bar")
  expect_s3_class(p_bar, "ggplot")

  p_pw <- CCCPlot(x, plot_type = "pathway_summary")
  expect_s3_class(p_pw, "ggplot")

  p_bip <- CCCPlot(x, plot_type = "bipartite")
  expect_s3_class(p_bip, "ggplot")

  expect_error(
    CCCPlot(x, plot_type = "unknown_plot_type"),
    "Unsupported"
  )
  expect_error(
    CCCPlot(list()),
    "Seurat"
  )
})

test_that("CCCPlot auto-detects and dispatches spatial CCC package backends", {
  x <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))
  x@tools$COMMOT <- list(dummy = TRUE)
  x@tools$MistyR <- list(dummy = TRUE)
  x@tools$SpaTalk <- list(dummy = TRUE)
  x@tools$SpatialCellChat <- list(dummy = TRUE)
  x@tools$SpatialDM <- list(dummy = TRUE)
  x@tools$StatialKontextual <- list(dummy = TRUE)

  captured <- list()
  testthat::local_mocked_bindings(
    COMMOTPlot = function(object, plot_type, ...) {
      captured$commot <<- plot_type
      "commot_ok"
    },
    MistyRPlot = function(object, type, top_n = 20, ...) {
      captured$misty <<- list(type = type, top_n = top_n)
      "misty_ok"
    },
    SpaTalkPlot = function(object, plot_type, ...) {
      captured$spatalk <<- plot_type
      "spatalk_ok"
    },
    SpatialCellChatPlot = function(
      object,
      result.name = NULL,
      sample = NULL,
      plot_type = c(
        "spatial_network",
        "lr_spatial",
        "pathway",
        "incoming",
        "outgoing"
      ),
      signaling = NULL,
      pairLR.use = NULL,
      direction = c("outgoing", "incoming"),
      top_n = 30,
      pt.size = 1.5,
      point.size = NULL,
      palette = "RdBu",
      palcolor = NULL,
      title = NULL
    ) {
      captured$scc <<- plot_type
      "scc_ok"
    },
    SpatialDMPlot = function(object, plot_type, ...) {
      captured$sdm <<- plot_type
      "sdm_ok"
    },
    StatialKontextualPlot = function(object, ...) {
      captured$sk <<- TRUE
      "sk_ok"
    }
  )

  expect_identical(CCCPlot(x, method = "commot"), "commot_ok")
  expect_identical(captured$commot, "network")

  expect_identical(
    CCCPlot(x, method = "MistyR", plot_type = "contributions", top_n = 10),
    "misty_ok"
  )
  expect_identical(captured$misty$type, "contributions")
  expect_equal(captured$misty$top_n, 10)

  expect_identical(
    CCCPlot(x, method = "spatalk", plot_type = "pathway"),
    "spatalk_ok"
  )
  expect_identical(captured$spatalk, "pathway")

  expect_identical(CCCPlot(x), "scc_ok")
  expect_identical(captured$scc, "spatial_network")

  expect_identical(
    CCCPlot(x, method = "spatialdm", plot_type = "local"),
    "sdm_ok"
  )
  expect_identical(captured$sdm, "local")

  expect_identical(CCCPlot(x, method = "StatialKontextual"), "sk_ok")
  expect_true(isTRUE(captured$sk))
  expect_error(
    CCCPlot(x, method = "StatialKontextual", plot_type = "network"),
    "auto"
  )
})

test_that("removed redundant CCC plot_type aliases are rejected", {
  x <- plot_hub_ccc_fixture()
  for (alias in c(
    "matrix_dot",
    "source_target_dot",
    "source_target_tile",
    "bubble_lr",
    "role_network",
    "role_network_marsilea"
  )) {
    expect_error(CCCHeatmap(x, method = "MDIC3", plot_type = alias))
  }
  for (alias in c(
    "scatter",
    "role_scatter",
    "role_network",
    "role_network_marsilea"
  )) {
    expect_error(CCCStatPlot(x, method = "MDIC3", plot_type = alias))
  }
})

test_that("GRNPlot supports plot_type alias and specialized GRN backend dispatch", {
  grn <- plot_hub_grn_fixture()
  p <- GRNPlot(grn, plot_type = "network")
  expect_s3_class(p, "ggplot")
  expect_error(
    GRNPlot(grn, type = "network", plot_type = "layered"),
    "Conflicting"
  )

  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))
  srt@tools$SCENIC <- list(dummy = TRUE)

  captured <- list()
  testthat::local_mocked_bindings(
    SCENICPlot = function(
      object,
      group.by = NULL,
      tool_name = "SCENIC",
      plot_type = "rss_rank",
      ...
    ) {
      captured$scenic <<- list(
        group.by = group.by,
        tool_name = tool_name,
        plot_type = plot_type
      )
      "scenic_ok"
    },
    SCENICPlusPlot = function(
      object,
      group.by = NULL,
      tool_name = "SCENICPlus",
      plot_type = "heatmap_dotplot",
      ...
    ) {
      captured$scenicplus <<- plot_type
      "scenicplus_ok"
    },
    DorotheaPlot = function(
      object,
      group.by = NULL,
      tool_name = "Dorothea",
      plot_type = "bar",
      top_n = 30,
      ...
    ) {
      captured$dorothea <<- list(
        group.by = group.by,
        plot_type = plot_type,
        top_n = top_n
      )
      "dorothea_ok"
    },
    CellOraclePlot = function(
      object,
      tool_name = "CellOracle",
      plot_type = "quiver",
      cluster = NULL,
      ...
    ) {
      captured$celloracle <<- list(plot_type = plot_type, cluster = cluster)
      "celloracle_ok"
    },
    scTenifoldKnkPlot = function(
      object,
      tool_name = "scTenifoldKnk",
      plot_type = "qq",
      ...
    ) {
      captured$knk <<- plot_type
      "knk_ok"
    },
    scTenifoldNetPlot = function(
      object,
      tool_name = "scTenifoldNet",
      plot_type = "qq",
      ...
    ) {
      captured$net <<- plot_type
      "net_ok"
    }
  )

  expect_identical(GRNPlot(srt, group = "CellType"), "scenic_ok")
  expect_identical(captured$scenic$group.by, "CellType")
  expect_identical(captured$scenic$plot_type, "rss_rank")

  expect_error(GRNPlot(srt, method = "SCENIC+"), "No stored GRN")
  for (key in c(
    "SCENICPlus",
    "Dorothea",
    "CellOracle",
    "scTenifoldKnk",
    "scTenifoldNet"
  )) {
    srt@tools[[key]] <- list(source = key)
    expect_identical(GetResult(srt, "grn", key), srt@tools[[key]])
  }
  expect_error(GRNPlot(srt), "Multiple stored results")

  expect_identical(
    GRNPlot(srt, method = "SCENIC+", plot_type = "rss_heatmap"),
    "scenicplus_ok"
  )
  expect_identical(captured$scenicplus, "rss_heatmap")

  expect_identical(
    GRNPlot(
      srt,
      method = "dorothea",
      group = "CellType",
      plot_type = "lollipop",
      top_n = 15
    ),
    "dorothea_ok"
  )
  expect_identical(captured$dorothea$plot_type, "lollipop")
  expect_equal(captured$dorothea$top_n, 15)

  expect_identical(
    GRNPlot(srt, method = "CellOracle", group = "C1", plot_type = "flow"),
    "celloracle_ok"
  )
  expect_identical(captured$celloracle$cluster, "C1")
  expect_identical(captured$celloracle$plot_type, "flow")

  expect_identical(
    GRNPlot(srt, method = "scTenifoldKnk", plot_type = "effect"),
    "knk_ok"
  )
  expect_identical(captured$knk, "effect")

  expect_identical(
    GRNPlot(srt, method = "scTenifoldNet", plot_type = "manifold"),
    "net_ok"
  )
  expect_identical(captured$net, "manifold")

  expect_error(GRNPlot(srt, method = "NoSuchMethod"), "Unsupported")
})

test_that("SpatialDeconvolutionPlot, MetabolismPlot, EstimatePlot, and scPagwasPlot hubs dispatch cleanly", {
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))

  captured <- list()
  testthat::local_mocked_bindings(
    Cell2locationPlot = function(object, plot_type, tool_name, ...) {
      captured$c2l <<- list(plot_type = plot_type, tool_name = tool_name)
      "c2l_ok"
    },
    STdeconvolvePlot = function(object, tool_name, plot_type, ...) {
      captured$std <<- list(plot_type = plot_type, tool_name = tool_name)
      "std_ok"
    },
    scFEAHeatmap = function(object, group.by = NULL, ...) {
      captured$scfea_hm <<- group.by
      "scfea_hm_ok"
    },
    scFEAVolcanoPlot = function(object, group.by = NULL, ...) {
      captured$scfea_vol <<- group.by
      "scfea_vol_ok"
    },
    scFEABalanceBarPlot = function(object, group.by = NULL, ...) {
      captured$scfea_bal <<- group.by
      "scfea_bal_ok"
    },
    EstimateScorePlot = function(object = NULL, plot_type = "violin", ...) {
      captured$est_score <<- plot_type
      "est_score_ok"
    },
    EstimateGenePlot = function(
      object = NULL,
      features,
      plot_type = "violin",
      ...
    ) {
      captured$est_gene <<- list(features = features, plot_type = plot_type)
      "est_gene_ok"
    }
  )

  expect_identical(
    SpatialDeconvolutionPlot(
      srt,
      method = "cell2location",
      plot_type = "point"
    ),
    "c2l_ok"
  )
  expect_identical(captured$c2l$plot_type, "proportion")
  expect_identical(captured$c2l$tool_name, "Cell2location")

  expect_identical(
    SpatialDeconvolutionPlot(srt, method = "STdeconvolve", plot_type = "pie"),
    "std_ok"
  )
  expect_identical(captured$std$plot_type, "pie")

  expect_identical(
    MetabolismPlot(srt, method = "scFEA", group.by = "CellType"),
    "scfea_hm_ok"
  )
  expect_identical(captured$scfea_hm, "CellType")

  expect_identical(
    MetabolismPlot(
      srt,
      method = "scFEA",
      plot_type = "volcano",
      group.by = "CellType"
    ),
    "scfea_vol_ok"
  )
  expect_identical(captured$scfea_vol, "CellType")

  expect_identical(
    MetabolismPlot(
      srt,
      method = "scFEA",
      plot_type = "balance",
      group.by = "CellType"
    ),
    "scfea_bal_ok"
  )
  expect_identical(captured$scfea_bal, "CellType")

  expect_identical(EstimatePlot(srt, plot_type = "box"), "est_score_ok")
  expect_identical(captured$est_score, "box")

  expect_identical(
    EstimatePlot(srt, features = "G1", plot_type = "scatter"),
    "est_gene_ok"
  )
  expect_identical(captured$est_gene$features, "G1")
  expect_identical(captured$est_gene$plot_type, "scatter")

  expect_true(is.function(scPagwasPlot))
  expect_false("PlotscPagwas" %in% getNamespaceExports("scop"))
})

test_that("GRNPlot, MetabolismPlot, SpatialDeconvolutionPlot, and EstimateScorePlot enforce exact method and NA contracts", {
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:12,
    nrow = 3L,
    dimnames = list(c("G1", "G2", "G3"), c("C1", "C2", "C3", "C4"))
  )))
  grn_ppcor <- plot_hub_grn_fixture()
  grn_ppcor$method <- "ppcor"
  grn_genie <- plot_hub_grn_fixture()
  grn_genie$method <- "genie3"
  srt@tools$GRN_ppcor <- grn_ppcor
  srt@tools$GRN_genie3 <- grn_genie

  p_ppcor <- GRNPlot(srt, method = "PPCOR", plot_type = "network")
  expect_s3_class(p_ppcor, "ggplot")
  expect_error(GRNPlot(srt, method = "GRNBoost2"), "No stored GRN")
  expect_error(
    GRNPlot(srt, method = "PPCOR", tool_name = "GRN_genie3"),
    "conflicts"
  )

  srt_met <- srt
  srt_met@tools$Metabolism_AUCell <- list(
    scores = matrix(
      1,
      nrow = 2,
      ncol = 4,
      dimnames = list(c("P1", "P2"), colnames(srt_met))
    ),
    db = "AUCell_DB"
  )
  srt_met@tools$Metabolism_GSVA <- list(
    scores = matrix(
      2,
      nrow = 2,
      ncol = 4,
      dimnames = list(c("P1", "P2"), colnames(srt_met))
    ),
    db = "GSVA_DB"
  )
  seen_met <- NULL
  testthat::local_mocked_bindings(
    GSVAPlot = function(res, assay_name = "METABOLISM", ...) {
      seen_met <<- res
      "gsva_ok"
    }
  )
  expect_identical(MetabolismPlot(srt_met, method = "GSVA"), "gsva_ok")
  expect_identical(seen_met$db, "GSVA_DB")
  expect_error(MetabolismPlot(srt_met, method = "VISION"), "VISION")

  expect_identical(
    names(formals(MetabolismPlot)),
    c(
      "object",
      "res",
      "group.by",
      "assay_name",
      "verbose",
      "method",
      "plot_type",
      "..."
    )
  )

  expect_error(
    SpatialDeconvolutionPlot(srt, method = "RCTD", plot_type = "abundance"),
    "Cell2location"
  )
  expect_error(
    SpatialDeconvolutionPlot(srt, tool_name = "RCTD", plot_type = "abundance"),
    "Cell2location"
  )
  srt_met_grp <- srt
  srt_met_grp@tools$Metabolism_GSVA <- list(
    scores = matrix(
      1,
      nrow = 2,
      ncol = 4,
      dimnames = list(c("P1", "P2"), colnames(srt_met_grp))
    ),
    db = "GSVA_Ungrouped"
  )
  srt_met_grp@tools$Metabolism_GroupA_GSVA <- list(
    scores = matrix(
      2,
      nrow = 2,
      ncol = 4,
      dimnames = list(c("P1", "P2"), colnames(srt_met_grp))
    ),
    db = "GSVA_GroupA"
  )
  expect_error(
    MetabolismPlot(srt_met_grp, group.by = "MissingGroup", method = "GSVA"),
    "GSVA"
  )
  srt_impostor <- srt
  srt_impostor@tools <- list()
  grn_imp <- plot_hub_grn_fixture()
  grn_imp$method <- "ppcor"
  srt_impostor@tools$GENIE3 <- grn_imp
  expect_error(GRNPlot(srt_impostor, method = "GENIE3"), "No stored GRN")
  srt_std <- srt
  srt_std@tools$STdeconvolve <- list(
    theta = matrix(
      c(0.8, 0.2, 0.3, 0.7, 0.9, 0.1, 0.4, 0.6),
      nrow = 4L,
      byrow = TRUE,
      dimnames = list(colnames(srt_std), c("Topic1", "Topic2"))
    )
  )
  theta_mat <- spatial_deconvolution_matrix(
    srt_std,
    tool_name = "STdeconvolve",
    check_coordinates = FALSE
  )
  expect_identical(dim(theta_mat), c(4L, 2L))
  expect_equal(theta_mat["C1", "Topic1"], 0.8)

  score_mat <- data.frame(
    StromalScore = c(1, 2, 3, 4),
    ImmuneScore = c(5, 5, 5, 5),
    row.names = c("S1", "S2", "S3", "S4")
  )
  p_cor <- suppressWarnings(EstimateScorePlot(
    score.data = score_mat,
    scores = c("StromalScore", "ImmuneScore"),
    plot_type = "cor"
  ))
  expect_s3_class(p_cor, "ggplot")
  off_diag <- p_cor$data[
    p_cor$data$score_type_1 != p_cor$data$score_type_2,
    "cor"
  ]
  expect_true(all(is.na(off_diag)))
})

test_that("CCCPlot and GRNPlot forward valid hub args and reject unsupported backend args", {
  x <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:4,
    nrow = 2L,
    dimnames = list(c("G1", "G2"), c("C1", "C2"))
  )))
  for (key in c(
    "COMMOT",
    "MistyR",
    "SpaTalk",
    "SpatialCellChat",
    "SpatialDM",
    "StatialKontextual",
    "SCENIC",
    "SCENICPlus",
    "CellOracle",
    "scTenifoldKnk",
    "scTenifoldNet"
  )) {
    x@tools[[key]] <- list(dummy = TRUE)
  }

  captured <- list()
  testthat::local_mocked_bindings(
    COMMOTPlot = function(object, plot_type, ...) {
      captured$commot <<- list(plot_type = plot_type, dots = list(...))
      "commot_ok"
    },
    SpaTalkPlot = function(object, plot_type, ...) {
      captured$spatalk <<- list(plot_type = plot_type, dots = list(...))
      "spatalk_ok"
    },
    SCENICPlot = function(object, plot_type = "rss_rank", ...) {
      captured$scenic <<- list(plot_type = plot_type, dots = list(...))
      "scenic_ok"
    }
  )

  expect_identical(
    CCCPlot(x, method = "COMMOT", plot_type = "matrix", palette = "Set1"),
    "commot_ok"
  )
  expect_identical(captured$commot$dots$palette, "Set1")
  expect_error(
    CCCPlot(x, method = "COMMOT", plot_type = "matrix", top_n = 5),
    "Unsupported argument"
  )
  expect_error(
    CCCPlot(x, method = "COMMOT", condition = "A"),
    "Unsupported argument"
  )

  expect_identical(
    CCCPlot(
      x,
      method = "SpaTalk",
      plot_type = "bubble",
      top_n = 8,
      palette = "Set2"
    ),
    "spatalk_ok"
  )
  expect_equal(captured$spatalk$dots$top_n, 8)
  expect_identical(captured$spatalk$dots$palette, "Set2")
  expect_error(
    CCCPlot(x, method = "SpaTalk", plot_type = "tf", top_n = 8),
    "Unsupported argument"
  )

  expect_error(
    CCCPlot(x, method = "MistyR", signaling = "TGFb"),
    "Unsupported argument"
  )
  expect_error(
    CCCPlot(x, method = "MistyR", palette = "Set1"),
    "Unsupported argument"
  )
  expect_error(
    CCCPlot(x, method = "SpatialCellChat", condition = "A"),
    "Unsupported argument"
  )
  expect_error(
    CCCPlot(x, method = "SpatialDM", top_n = 10),
    "Unsupported argument"
  )
  expect_error(
    CCCPlot(x, method = "StatialKontextual", top_n = 10),
    "Unsupported argument"
  )

  expect_identical(
    GRNPlot(x, method = "SCENIC", top_n = 7, title = "Regulons"),
    "scenic_ok"
  )
  expect_equal(captured$scenic$dots$top_n, 7)
  expect_identical(captured$scenic$dots$title, "Regulons")
  expect_error(
    GRNPlot(x, method = "SCENIC", type = "network"),
    "Unsupported argument"
  )
  expect_error(
    GRNPlot(x, method = "SCENIC", layout = "fr"),
    "Unsupported argument"
  )
  expect_error(
    GRNPlot(x, method = "SCENIC", compare = x),
    "Unsupported argument"
  )
  expect_error(
    GRNPlot(x, method = "CellOracle", title = "Oracle"),
    "Unsupported argument"
  )
  expect_error(
    GRNPlot(x, method = "scTenifoldKnk", group = "CellType"),
    "Unsupported argument"
  )
  expect_error(
    GRNPlot(x, method = "scTenifoldNet", group = "CellType"),
    "Unsupported argument"
  )
})
