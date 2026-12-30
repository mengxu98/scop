ccc_layout_fixture <- function() {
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
      score = c(.3, .4, .2, .8)
    )
  )
  object
}

test_that("pathway hierarchy preserves sender/receiver scores and shared positions", {
  x <- ccc_layout_fixture()
  original <- x@tools
  p <- CCCNetworkPlot(
    x,
    method = "MDIC3",
    plot_type = "pathway",
    layout = "hierarchy",
    signaling = c("P1", "P2")
  )
  expect_length(p, 2L)
  expect_s3_class(p[[1]], "ggplot")
  expect_equal(sort(p[[1]]$data$weight), c(.3, .4))
  expect_equal(sort(p[[2]]$data$weight), c(.2, .8))
  expect_equal(
    p[[2]]$data$weight[p[[2]]$data$sender == p[[2]]$data$receiver],
    .8
  )
  expect_identical(
    p[[1]]$layers[[2]]$data[c("x", "y", "color")],
    p[[2]]$layers[[2]]$data[c("x", "y", "color")]
  )
  expect_identical(p[[1]]$scales$get_scales("linewidth")$limits, c(0, .8))
  expect_identical(p[[2]]$scales$get_scales("linewidth")$limits, c(0, .8))
  expect_false(is.null(p[[1]]$layers[[1]]$geom_params$arrow))

  filtered <- CCCNetworkPlot(
    x,
    method = "MDIC3",
    plot_type = "pathway",
    layout = "hierarchy",
    signaling = "P1",
    receiver.use = "Pre-endocrine",
    directed = FALSE,
    link_curvature = 0
  )
  expect_identical(filtered$data$receiver, "Pre-endocrine")
  expect_equal(filtered$data$weight, .4)
  expect_null(filtered$layers[[1]]$geom_params$arrow)
  expect_identical(x@tools, original)
})

test_that("separate CellChat panels retain the requested native condition", {
  x <- ccc_layout_fixture()
  native <- function(sender, receiver, weight) {
    data.frame(
      source = sender,
      target = receiver,
      ligand = "L",
      receptor = "R",
      interaction_name = "L_R",
      interaction_name_2 = "L - R",
      pathway_name = "P1",
      prob = weight,
      pval = .01
    )
  }
  native_result <- methods::setClass(
    "CCCConditionPlotFixture",
    slots = c(idents = "factor", table = "data.frame"),
    where = environment()
  )
  native_all <- native_result(
    idents = factor(c("A", "B")),
    table = native("B", "A", .90)
  )
  native_b <- native_result(
    idents = factor(c("A", "B")),
    table = native("A", "B", .30)
  )
  local_mocked_bindings(
    subset_cc_table = function(
      object,
      slot.name,
      signaling,
      pairLR.use,
      sources.use,
      targets.use,
      thresh,
      dataset
    ) {
      rows <- object@table
      if (!is.null(dataset)) {
        rows$dataset <- dataset
      }
      rows
    },
    .package = "scop"
  )
  x@tools$CellChat <- list(
    results = list(
      ALL = list(cellchat_object = native_all),
      ConditionB = list(cellchat_object = native_b)
    )
  )
  cellchat <- ccc_bundle_long_table(x, "CellChat")
  expect_identical(cellchat$condition, c("ALL", "ConditionB"))
  cellchat$condition <- NA_character_
  mdic <- transform(
    standardize_long_df(native("A", "B", .45)),
    condition = "ConditionB",
    method = "MDIC3"
  )
  x@tools$CCC <- list(
    methods = c("CellChat", "MDIC3"),
    long_table = ccc_bind_long_tables(list(cellchat, mdic))
  )
  condition <- "ConditionB"
  separated <- CCCNetworkPlot(
    x,
    method = "CCC",
    plot_type = "pathway",
    layout = "hierarchy",
    condition = condition,
    signaling = "P1"
  )
  reference <- CCCNetworkPlot(
    x,
    method = "CellChat",
    plot_type = "pathway",
    layout = "hierarchy",
    condition = condition,
    signaling = "P1"
  )
  edges <- function(p) {
    if (!inherits(p, "ggplot")) {
      p <- p[[1L]]
    }
    p$data[c("sender", "receiver", "weight")]
  }
  expect_equal(edges(separated$CellChat), edges(reference))
  expect_equal(edges(separated$MDIC3)$weight, .45)

  bubble <- CCCHeatmap(
    x,
    method = "CCC",
    plot_type = "bubble",
    condition = condition,
    return.data = TRUE
  )
  expect_equal(bubble$CellChat$prob, .30)
  stat <- CCCStatPlot(
    x,
    method = "CCC",
    plot_type = "pathway_summary",
    condition = condition,
    signaling = "P1"
  )
  expect_equal(stat$CellChat$data$total_strength, .30)
  expect_equal(stat$MDIC3$data$total_strength, .45)

  names(x@tools$CellChat$results)[1L] <- "ConditionA"
  no_all <- CCCNetworkPlot(
    x,
    method = "CCC",
    plot_type = "pathway",
    layout = "hierarchy",
    condition = condition,
    signaling = "P1"
  )
  expect_equal(edges(no_all$CellChat), edges(reference))
  x@tools$CCC$long_table$sample <- ifelse(
    x@tools$CCC$long_table$method == "CellChat",
    "S1",
    "S2"
  )
  expect_error(
    CCCNetworkPlot(
      x,
      method = "CCC",
      plot_type = "pathway",
      sample = "S1",
      signaling = "P1"
    ),
    "do not support"
  )
  generic <- CCCNetworkPlot(
    x,
    method = "CCC",
    plot_type = "pathway",
    layout = "hierarchy",
    sample = "S2",
    signaling = "P1"
  )
  expect_named(generic, "MDIC3")
  expect_equal(edges(generic$MDIC3)$weight, .45)
})

test_that("CellChat bubbles preserve raw values and the significance boundaries", {
  x <- ccc_layout_fixture()
  x@tools$CellChat <- list(results = list(ALL = list()))
  records <- data.frame(
    source = "Ductal",
    target = "Ngn3-high-EP",
    interaction_name = paste0("L", seq_len(6), "-R"),
    interaction_name_2 = paste0("L", seq_len(6), "  - R"),
    prob = c(.2, .2, .1, .1, .05, .05),
    pval = c(0, .01, .010001, .05, .08, NA)
  )
  local_mocked_bindings(
    subset_cc_table = function(...) records,
    .package = "scop"
  )
  args <- list(
    object = x,
    method = "CellChat",
    plot_type = "bubble",
    thresh = .1
  )
  p <- do.call(CCCHeatmap, args)
  built <- ggplot2::ggplot_build(p)
  layer <- built$data[[1L]]
  expect_identical(p$data[names(records)], records)
  expect_identical(as.integer(p$data$pvalue_band), c(1L, 1L, 2L, 2L, 3L, NA))
  expect_equal(layer$size[c(1L, 3L, 5L, 6L)], c(5.4, 4.1, 2.8, 1.5))
  expect_true(all(layer$shape == 21))
  expect_identical(layer$fill[1L], layer$fill[2L])
  expect_identical(
    as.character(built$layout$panel_params[[1L]]$x$get_labels()),
    paste0("L", seq_len(6), " - R")
  )
  expect_identical(
    built$layout$panel_params[[1L]]$y$get_labels(),
    "Ductal \u2192 Ngn3-high-EP"
  )
  expect_equal(ggplot2::calc_element("axis.text.x", p$theme)$angle, 45)

  q <- do.call(
    CCCHeatmap,
    c(
      args,
      list(
        bubble_color.by = "pval",
        x_text_angle = 35,
        legend.position = "bottom",
        bubble_size.range = c(1, 6)
      )
    )
  )
  q_layer <- ggplot2::ggplot_build(q)$data[[1L]]
  expect_identical(q_layer$fill[1L], q_layer$fill[2L])
  expect_length(unique(q_layer$fill[1:5]), 3L)
  expect_equal(max(q_layer$size), 6)
  expect_equal(ggplot2::calc_element("axis.text.x", q$theme)$angle, 35)
  expect_identical(
    do.call(CCCHeatmap, c(args, list(return.data = TRUE))),
    records
  )

  records$pval[] <- 0
  p <- do.call(CCCHeatmap, args)
  expect_true(all(ggplot2::ggplot_build(p)$data[[1L]]$size == 5.4))
})

test_that("CellChat returns scores by comparison condition", {
  x <- ccc_layout_fixture()
  x@tools$CellChat <- list(
    comparisons = list(
      ConditionA_vs_ConditionB = list(
        object.list = list(ConditionA = list(), ConditionB = list())
      )
    )
  )
  records <- data.frame(
    source = "Ductal",
    target = "Ngn3-high-EP",
    interaction_name = c("L1-R1", "L2-R2"),
    prob = c(.2, .1),
    pval = c(0, .02)
  )
  local_mocked_bindings(
    subset_cc_table = function(object, ..., dataset) {
      transform(
        records,
        dataset = dataset,
        prob = prob * if (dataset == "ConditionA") 1 else .5
      )
    },
    .package = "scop"
  )
  args <- list(
    object = x,
    method = "CellChat",
    plot_type = "bubble",
    condition = "ConditionA_vs_ConditionB",
    comparison = c(2, 1)
  )
  result <- do.call(CCCHeatmap, c(args, list(return.data = TRUE)))
  expect_identical(names(result), c("ConditionB", "ConditionA"))
  expect_identical(result$ConditionA$prob, records$prob)
  expect_identical(result$ConditionB$prob, records$prob * .5)
})

test_that("dense pathway summaries retain ranks on a shared numeric axis", {
  x <- ccc_layout_fixture()
  records <- x@tools$MDIC3$long_table
  records <- records[rep(1L, 20L), ]
  records$pathway_name <- paste0("Pathway ", seq_len(20L))
  records$score <- seq_len(20L)
  p <- ccc_pathway_summary_plot(records)
  expect_equal(p$data$total_strength, 20:1)
  expect_false("section" %in% names(p$data))
  built <- ggplot2::ggplot_build(p)
  expect_length(built$layout$panel_params, 1L)
  expect_gt(attr(p, "size")$height, 20 * 4)
  expect_identical(p$labels$x, "Total pathway communication strength")
  sparse <- ccc_pathway_summary_plot(records, top_n = 8, value = "count")
  expect_false("section" %in% names(sparse$data))
  expect_identical(sparse$labels$x, "Significant interactions")
})

test_that("statistical plots classify records once at the supplied cutoff", {
  x <- ccc_layout_fixture()
  records <- x@tools$MDIC3$long_table[c(1, 1, 3), ]
  records$interaction_name <- c("L1_R1", "L5_R5", "L3_R3")
  records$ligand <- c("L1", "L5", "L3")
  records$receptor <- c("R1", "R5", "R3")
  records$pvalue <- c(.005, .02, .02)
  records$score <- c(0, .7, .5)
  x@tools$MDIC3$long_table <- records
  args <- list(object = x, method = "MDIC3", thresh = .01)
  p <- do.call(CCCStatPlot, c(args, list(plot_type = "pathway_summary")))
  expect_identical(p$data$label, c("1/2 sig", "0/1 sig"))
  q <- do.call(
    CCCStatPlot,
    c(args, list(plot_type = "pathway_summary", value = "count"))
  )
  expect_equal(q$data$total_strength, c(1, 0))
  for (display in c("interaction", "aggregation")) {
    bar <- do.call(
      CCCStatPlot,
      c(args, list(stat_type = "count", display_by = display))
    )
    expect_equal(sum(bar$data$value), 1)
  }
  loose <- CCCStatPlot(x, method = "MDIC3", stat_type = "count", thresh = .05)
  expect_equal(sum(loose$data$value), 3)
})

test_that("CellChat comparison applies plot selectors without changing the cached default", {
  skip_if_not_installed("CellChat")
  x <- ccc_layout_fixture()
  groups <- c("A", "B", "C")
  pairs <- c("L1_R1", "L2_R2", "L3_R3")
  prob <- array(0, rep(3, 3), dimnames = list(groups, groups, pairs))
  pval <- prob + 1
  prob["A", "B", 1] <- .3
  prob["A", "C", 2] <- .7
  prob["A", "A", 3] <- .2
  pval["A", "B", 1] <- .005
  pval["A", "C", 2] <- .02
  pval["A", "A", 3] <- .006
  lr <- data.frame(
    interaction_name = pairs,
    pathway_name = c("P1", "P2", "P1"),
    ligand = paste0("L", 1:3),
    receptor = paste0("R", 1:3),
    row.names = pairs
  )
  obj <- methods::new(
    "CellChat",
    net = list(prob = prob, pval = pval),
    LR = list(LRsig = lr),
    idents = factor(groups),
    options = list(mode = "single")
  )
  obj <- CellChat::aggregateNet(obj, thresh = .01)
  x@tools$CellChat <- list(
    parameters = list(thresh = .01),
    comparisons = list(A_vs_B = list(object.list = list(A = obj, B = obj)))
  )
  args <- list(object = x, method = "CellChat", plot_type = "comparison")
  score <- function(...) do.call(CCCStatPlot, c(args, list(...)))$data$value
  expect_equal(score(), c(2, 2))
  expect_equal(score(thresh = .05), c(3, 3))
  expect_equal(score(signaling = "P2"), c(0, 0))
  native <- CellChat::subsetCommunication(obj, targets.use = "B", thresh = .01)
  expect_equal(sum(native$prob), .3)
  expect_equal(
    score(receiver.use = "B", measure = "weight"),
    rep(sum(native$prob), 2)
  )
  expect_equal(
    score(
      ligand.use = "L1",
      pairLR.use = data.frame(interaction_name = pairs[1])
    ),
    c(1, 1)
  )
  p <- do.call(
    CCCStatPlot,
    c(args, list(compare_by = "celltype", measure = "weight"))
  )
  expect_equal(p$data$value[p$data$celltype == "A"], c(.5, .5))
  expect_length(ggplot2::ggplot_build(p)$layout$panel_params, 1L)
})

test_that("continuous p-value views distinguish reported zeros from missing values", {
  x <- ccc_layout_fixture()
  records <- x@tools$MDIC3$long_table[c(2L, 1L, 3L), ]
  records$sender <- "A"
  records$receiver <- "B"
  records$pvalue <- c(.005, 0, NA_real_)
  records$dataset <- "ConditionA"
  x@tools$MDIC3$long_table <- records
  pair <- ccc_plot_tables(records)$pair_df
  expect_identical(pair$pvalue, 0)
  expect_true(is.finite(pair$specificity))
  for (kind in c("dot", "sample_dot", "tile")) {
    args <- list(
      object = x,
      method = "MDIC3",
      plot_type = kind,
      display_by = "interaction",
      sample_key = "dataset",
      color.by = "pvalue",
      verbose = FALSE
    )
    complete <- do.call(CCCHeatmap, c(args, list(top_n = 3L)))
    fill <- ggplot2::ggplot_build(complete)$data[[1L]]$fill
    label <- as.character(complete$data$interaction_label)
    expect_setequal(label, c("L1 - R1", "L2 - R2", "L3 - R3"))
    expect_true(all(fill[label == "L3 - R3"] == "white"))
    expect_true(all(fill[label == "L1 - R1"] != "white"))
    top <- do.call(CCCHeatmap, c(args, list(top_n = 1L)))
    expect_identical(
      unique(as.character(top$data$interaction_label)),
      "L1 - R1"
    )
  }
})

test_that("source and target tiles summarize each displayed cell once", {
  x <- ccc_layout_fixture()
  n <- rep(seq_len(3L), each = 2L)
  x@tools$MDIC3$long_table <- data.frame(
    sender = c("A", "A", "B", "C", "A", "A"),
    receiver = c("B", "C", "A", "A", "B", "C"),
    ligand = paste0("L", n),
    receptor = paste0("R", n),
    interaction_name = paste0("L", n, "_R", n),
    pathway_name = "P",
    score = c(.7, .2, .4, .8, .1, .3),
    pvalue = c(0, NA, 0, .005, NA, NA)
  )
  args <- list(
    object = x,
    method = "MDIC3",
    plot_type = "tile",
    display_by = "interaction",
    verbose = FALSE
  )
  p <- do.call(CCCHeatmap, c(args, list(color.by = "pvalue")))
  q <- do.call(CCCHeatmap, c(args, list(color.by = "score")))
  for (plot in list(p, q)) {
    layer <- ggplot2::ggplot_build(plot)$data[[1L]]
    expect_equal(nrow(layer), 9L)
    expect_equal(anyDuplicated(layer[c("PANEL", "x", "y")]), 0L)
  }
  cell <- function(plot, side, interaction) {
    plot$data$plot_metric[with(
      plot$data,
      type == side & cell_type == "A" & interaction_label == interaction
    )]
  }
  expect_gt(cell(p, "Source ligand", "L1 - R1"), -log10(.005))
  expect_gt(cell(p, "Target receptor", "L2 - R2"), -log10(.005))
  expect_identical(cell(p, "Source ligand", "L3 - R3"), NA_real_)
  expect_equal(cell(q, "Source ligand", "L1 - R1"), .7)
  expect_equal(cell(q, "Target receptor", "L2 - R2"), .8)
  expect_equal(cell(q, "Source ligand", "L3 - R3"), .3)
  args$object@tools$MDIC3$long_table <- args$object@tools$MDIC3$long_table[
    6:1,
  ]
  expect_identical(
    p$data,
    do.call(CCCHeatmap, c(args, list(color.by = "pvalue")))$data
  )
})

test_that("sample dots keep repeated sample names separate across conditions", {
  x <- ccc_layout_fixture()
  records <- x@tools$MDIC3$long_table[c(1L, 1L), ]
  records$sample <- "ALL"
  records$condition <- c("Control", "Case")
  records$pvalue <- c(0, .05)
  records$study_key <- c("Sample control", "Sample case")
  x@tools$MDIC3$long_table <- records
  args <- list(
    object = x,
    method = "MDIC3",
    plot_type = "sample_dot",
    color.by = "pvalue",
    verbose = FALSE
  )
  p <- do.call(CCCHeatmap, args)
  built <- ggplot2::ggplot_build(p)
  expect_identical(p$data$sample, rep("ALL", 2L))
  expect_identical(p$data$pvalue, c(0, .05))
  expect_setequal(
    built$layout$panel_params[[1L]]$x$get_labels(),
    c("ALL (Case)", "ALL (Control)")
  )
  expect_equal(anyDuplicated(built$data[[1L]][c("PANEL", "x", "y")]), 0L)
  expect_equal(ggplot2::calc_element("axis.text.x", p$theme)$angle, 45)

  q <- do.call(CCCHeatmap, c(args, list(sample_key = "study_key")))
  expect_setequal(
    ggplot2::ggplot_build(q)$layout$panel_params[[1L]]$x$get_labels(),
    c("Sample case", "Sample control")
  )
  single <- do.call(CCCHeatmap, c(args, list(condition = "Case")))
  expect_identical(
    ggplot2::ggplot_build(single)$layout$panel_params[[1L]]$x$get_labels(),
    "ALL"
  )
})

test_that("CellChat differential networks honor separate sender and receiver filters", {
  x <- ccc_layout_fixture()
  native <- methods::setClass(
    "CCCDifferenceNetworkFixture",
    slots = c(net = "list"),
    where = environment()
  )
  a <- matrix(
    c(1, 0, 1, 2),
    nrow = 2L,
    dimnames = list(c("A", "B"), c("A", "B"))
  )
  b <- a
  b["A", "B"] <- 4
  b <- b[2:1, 2:1]
  x@tools$CellChat <- list(
    comparisons = list(
      ConditionA_vs_ConditionB = list(
        object.list = list(
          ConditionA = native(net = list(count = a)),
          ConditionB = native(net = list(count = b))
        )
      )
    )
  )
  args <- list(
    srt = x,
    condition = "ConditionA_vs_ConditionB",
    sender.use = "A",
    receiver.use = "B"
  )
  edges <- do.call(ccc_cellchat_diff_network_data, args)$edge_df
  expect_equal(
    edges[c("sender", "receiver", "diff")],
    data.frame(sender = "A", receiver = "B", diff = 3)
  )
})

test_that("CellChat pathway comparison ranks information flow differences", {
  x <- ccc_layout_fixture()
  paths <- paste("Pathway", seq_len(29L))
  x@tools$CellChat <- list(
    comparisons = list(
      ConditionA_vs_ConditionB = list(
        object.list = list(ConditionA = 1, ConditionB = 2)
      )
    )
  )
  local_mocked_bindings(
    ccc_cellchat_pathway_summary_df = function(
      object,
      dataset,
      signaling,
      ...
    ) {
      df <- data.frame(
        dataset = dataset,
        pathway = paths,
        value = object * seq_along(paths)
      )
      if (is.null(signaling)) {
        df
      } else {
        df[df$pathway %in% signaling, , drop = FALSE]
      }
    },
    .package = "scop"
  )
  args <- list(
    object = x,
    method = "CellChat",
    plot_type = "ranknet",
    condition = "ConditionA_vs_ConditionB"
  )
  raw <- do.call(CCCStatPlot, c(args, list(return.data = TRUE)))
  expect_identical(raw$pathway, rev(paths))
  expect_equal(raw$diff, 29:1)
})

test_that("ligand-receptor contribution plots preserve percentages and a common axis", {
  x <- ccc_layout_fixture()
  p <- x@tools$MDIC3$long_table
  rownames(p) <- NULL
  p$score <- c(.75, .25, .6, .4)
  p$pathway_name <- rep(c("P1", "P2"), each = 2L)
  x@tools$CellChat <- list(results = list(ALL = list(cellchat_object = p)))
  local_mocked_bindings(
    subset_cc_table = function(object, signaling, ...) {
      object[object$pathway_name %in% signaling, , drop = FALSE]
    },
    .package = "scop"
  )
  args <- list(
    object = x,
    method = "CellChat",
    plot_type = "lr_contribution",
    signaling = c("P1", "P2")
  )
  raw <- do.call(CCCStatPlot, c(args, list(return.data = TRUE)))
  expect_equal(raw$contribution, c(.75, .25, .6, .4))
  p <- do.call(CCCStatPlot, c(args, list(combine = FALSE)))
  built <- lapply(p, ggplot2::ggplot_build)
  expect_identical(
    built[[1L]]$layout$panel_params[[1L]]$x.range,
    built[[2L]]$layout$panel_params[[1L]]$x.range
  )
  expect_identical(built[[1L]]$data[[2L]]$label, c("75.0%", "25.0%"))
  expect_identical(p[[1L]]$labels$x, "Contribution share")
  limited <- do.call(CCCStatPlot, c(args, list(top_n = 1, return.data = TRUE)))
  expect_equal(limited$contribution, c(1, 1))
})

test_that("communication distributions keep their scores", {
  x <- ccc_layout_fixture()
  args <- list(
    object = x,
    method = "MDIC3",
    plot_type = "box",
    facet_by = "sender"
  )
  p <- do.call(CCCStatPlot, args)
  expect_equal(sort(p$data$score), sort(x@tools$MDIC3$long_table$score))
  args$plot_type <- "violin"
  v <- do.call(CCCStatPlot, args)
  expect_no_warning(built <- ggplot2::ggplot_build(v))
  expect_equal(sort(built$data[[3L]]$y), sort(p$data$score))
  expect_equal(nrow(built$data[[1L]]), 0L)
})

test_that("role changes retain all pathway rows", {
  x <- ccc_layout_fixture()
  paths <- paste0("P", seq_len(16L))
  base <- matrix(seq_len(16L), ncol = 1L, dimnames = list(paths, "Ductal"))
  x@tools$CellChat <- list(
    comparisons = list(
      ConditionA_vs_ConditionB = list(
        object.list = list(ConditionA = base, ConditionB = 2 * base)
      )
    )
  )
  local_mocked_bindings(
    ccc_cellchat_role_components = function(object, signaling = NULL) {
      x <- if (is.null(signaling)) object else object[signaling, , drop = FALSE]
      list(outgoing = x, incoming = x)
    },
    .package = "scop"
  )
  args <- list(
    object = x,
    method = "CellChat",
    plot_type = "role_change",
    condition = "ConditionA_vs_ConditionB",
    idents.use = "Ductal"
  )
  p <- do.call(CCCStatPlot, args)
  expect_identical(
    p$data,
    do.call(CCCStatPlot, c(args, list(return.data = TRUE)))
  )
  expect_identical(p$data$signaling, paths)
})

test_that("communication gene plots forward grouping and stacking exactly once", {
  x <- ccc_layout_fixture()
  x$cell_type <- rep(c("A", "B"), each = 3L)
  x@tools$MDIC3$long_table$ligand <- "G1"
  x@tools$MDIC3$long_table$receptor <- "G2"
  seen <- list()
  local_mocked_bindings(
    FeatureStatPlot = function(object, stat.by, group.by, stack, ...) {
      seen[[length(seen) + 1L]] <<- list(
        features = stat.by,
        grouping = group.by,
        stacked = stack
      )
      ggplot2::ggplot()
    },
    .package = "scop"
  )
  CCCStatPlot(
    x,
    method = "MDIC3",
    plot_type = "gene",
    group.by = "cell_type",
    stack = FALSE
  )
  expect_true(length(seen) > 0L)
  expect_setequal(unlist(lapply(seen, `[[`, "features")), c("G1", "G2"))
  expect_true(all(vapply(
    seen,
    function(x) identical(x$grouping, "cell_type"),
    logical(1)
  )))
  expect_false(any(vapply(seen, `[[`, logical(1), "stacked")))
})

test_that("native CellChat plots reject unrepresentable sample or resource selectors", {
  x <- ccc_layout_fixture()
  x@tools$CellChat <- list(
    long_table = transform(x@tools$MDIC3$long_table, sample = "Observed")
  )
  pattern <- "Native CellChat plots do not support"
  expect_error(
    CCCHeatmap(
      x,
      method = "CellChat",
      plot_type = "bubble",
      sample = "Unknown",
      return.data = TRUE
    ),
    pattern
  )
  expect_error(
    CCCNetworkPlot(
      x,
      method = "CellChat",
      plot_type = "pathway",
      signaling = "P1",
      layout = "hierarchy",
      sample = "Unknown"
    ),
    pattern
  )
  expect_error(
    CCCStatPlot(
      x,
      method = "CellChat",
      plot_type = "gene",
      resource = "Unknown",
      return.data = TRUE
    ),
    pattern
  )
  expect_error(
    CCCStatPlot(
      x,
      method = "CellChat",
      plot_type = "comparison",
      sample = "Observed"
    ),
    pattern
  )
})

test_that("CCC gene ranking counts each subunit once in each interaction", {
  genes <- c("L1_L1_L2", "L2_L3", NA, "L3", "", "L2")
  counts <- ccc_rank_token_table(genes)
  expect_identical(counts$gene, c("L2", "L3", "L1"))
  expect_identical(counts$weight, c(3, 2, 1))
  weighted <- ccc_rank_token_table(genes, c(0.5, -1, 99, 3, 99, NA_real_))
  expect_identical(weighted$gene, c("L3", "L1", "L2"))
  expect_identical(weighted$weight, c(2, .5, -.5))
  none <- ccc_rank_token_table(c(NA, ""))
  expect_identical(none, data.frame(gene = character(), weight = numeric()))
})

test_that("network labels follow cell identities without changing communication data", {
  x <- ccc_layout_fixture()
  colors <- c(
    "Pre-endocrine" = "#1772B4",
    Ductal = "#CB0E4B",
    "Ngn3-high-EP" = "#0E916C"
  )
  draw <- function(...) {
    CCCNetworkPlot(
      x,
      method = "MDIC3",
      plot_type = "arrow",
      cell_palcolor = colors,
      ...
    )
  }
  labels <- function(p) {
    layers <- ggplot2::ggplot_build(p)$data
    Filter(
      function(d) "label" %in% names(d) && any(d$label %in% names(colors)),
      layers
    )[[1L]]
  }
  before <- draw()
  after <- draw(label.fg = "cell")
  expect_identical(before$data, after$data)
  expect_identical(labels(before), labels(draw(label.fg = NULL)))
  cells <- labels(after)
  expect_equal(cells$colour, unname(colors[as.character(cells$label)]))
  custom <- labels(draw(label.fg = c(Ductal = "navy")))
  expect_equal(
    custom$colour,
    ifelse(custom$label == "Ductal", "navy", "grey15")
  )
  expect_true(all(labels(draw(label.fg = "black"))$colour == "black"))
  expect_true(all(
    labels(draw(
      label.fg = "auto",
      label.bg = "black",
      label.bg.r = 0
    ))$colour ==
      "black"
  ))
  expect_error(draw(label.fg = c("red", "blue")), "label.fg")
  expect_error(draw(label.bg.r = -1), "label.bg.r")
})

test_that("cell text modes preserve neutral genes and use contrasting outlines", {
  colors <- c(A = "#808080", B = "#FFFFFF")
  expect_identical(
    ccc_label_colors("cell_dark", "A", colors, "black"),
    "#606060FF"
  )
  expect_identical(ccc_label_colors("cell", NULL, NULL, "grey20"), "grey20")
  expect_identical(
    ccc_label_colors("auto", "A", colors, "black", "black"),
    "white"
  )
  expect_identical(
    ccc_label_colors(
      c(A = "red"),
      c("B", "A", "B"),
      colors,
      unname(colors[c("B", "A", "B")])
    ),
    c("#FFFFFF", "red", "#FFFFFF")
  )
})

test_that("chord label placement handles wraparound, density and device scale", {
  angles <- c(359, 300, 250, 200, 150, 100, 50, 1)
  sparse <- ccc_chord_labels(angles, 1, 0.01, 0.01)
  expect_false(any(sparse$move))
  mixed <- ccc_chord_labels(angles, 1, 0.03, 0.02)
  expect_identical(which(mixed$move), c(1L, 8L))
  expect_equal(mixed$target[!mixed$move], angles[!mixed$move])
  expect_false(ccc_chord_labels(90, 1, 0.1, 0.1)$move)
  groups <- c(0:6, 90, 180, 270)
  dense <- ccc_chord_labels(groups, 1, 0.06, 0.02)
  expect_false(any(dense$move[8:10]))
  expect_true(all(dense$move[c(1:3, 5:7)]))
  expect_equal(dense$target[4], 3)
  expect_true(all(diff(dense$target) >= 0.08 * 180 / pi))
  expect_equal(
    ccc_chord_labels(rev(groups), 1, 0.06, 0.02)$target,
    rev(dense$target)
  )
  full <- ccc_chord_labels(1:90, 1, 0.12, 0.04)
  expect_equal(diff(full$target), rep(4, 89))
})

test_that("CCCStatPlot rejects removed scatter and role_scatter plot types", {
  x <- ccc_layout_fixture()
  expect_error(
    CCCStatPlot(x, method = "MDIC3", plot_type = "scatter"),
    "should be one of"
  )
  expect_error(
    CCCStatPlot(x, method = "MDIC3", plot_type = "role_scatter"),
    "should be one of"
  )
})
