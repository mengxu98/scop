ccc_pair_table <- function(
  srt,
  method,
  condition = NULL,
  dataset = 1,
  slot.name = "net",
  signaling = NULL,
  pairLR.use = NULL,
  sources.use = NULL,
  targets.use = NULL,
  thresh = 0.05,
  backend = c("cpp", "r")
) {
  backend <- match.arg(backend)
  method <- detect_method(srt = srt, method = method)
  df <- ccc_long_table_for_method(
    srt = srt,
    method = method,
    condition = condition,
    dataset = dataset,
    slot.name = slot.name,
    signaling = signaling,
    pairLR.use = pairLR.use,
    sources.use = sources.use,
    targets.use = targets.use,
    thresh = thresh
  )
  df <- standardize_long_df(df)
  df <- filter_long_df(
    df = df,
    sender.use = sources.use,
    receiver.use = targets.use,
    signaling = signaling,
    pairLR.use = pairLR.use
  )
  df <- ccc_mark_significance(df, thresh = thresh)
  aggregate_ccc_long(df, backend = backend)
}

test_that("DoCellChat preserves an existing C0 identity when remapping zero", {
  counts <- Matrix::sparseMatrix(
    i = c(1L, 2L),
    j = c(1L, 2L),
    x = c(1, 1),
    dims = c(2L, 2L),
    dimnames = list(c("gene1", "gene2"), c("cell1", "cell2"))
  )
  srt <- SeuratObject::CreateSeuratObject(counts = counts)
  SeuratObject::Idents(srt) <- factor(c("0", "C0"), levels = c("0", "C0"))
  captured <- NULL
  testthat::local_mocked_bindings(
    get_namespace_fun = function(package, name) {
      expect_identical(package, "CellChat")
      expect_identical(name, "createCellChat")
      function(object, meta, group.by) {
        captured <<- meta
        stop("captured CellChat metadata")
      }
    },
    .package = "scop"
  )

  expect_warning(
    expect_error(
      DoCellChat(
        srt,
        layer = "counts",
        species = "Homo_sapiens"
      ),
      "captured CellChat metadata"
    ),
    'remapped to "C0_"'
  )
  expect_identical(captured$label, c("C0_", "C0"))
  expect_identical(length(unique(captured$label)), 2L)
})

test_that("aggregate_ccc_long cpp backend matches the R backend", {
  df <- data.frame(
    sender = c("B", "A", "A", "B", NA, "A"),
    receiver = c("Y", "X", "X", "Y", "Z", NA),
    score = c(1, 2, NA, 4, 5, 6),
    pvalue = c(0.01, 0.2, 0.03, NA, 0.04, 0.001),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp backend falls back for R edge-case labels", {
  df <- data.frame(
    sender = c("AA", "A\nB"),
    receiver = c("", "Z"),
    score = c(4, 5),
    pvalue = c(0.01, 0.02),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp backend handles empty-string sender gracefully", {
  df <- data.frame(
    sender = c("", "A", "A"),
    receiver = c("X", "Y", "Y"),
    score = c(1, 2, 3),
    pvalue = c(0.1, 0.2, 0.3),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp backend handles NA-only rows", {
  df <- data.frame(
    sender = c(NA, "A", NA),
    receiver = c(NA, "X", "Y"),
    score = c(1, 2, 3),
    pvalue = c(0.1, 0.2, 0.3),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp backend handles empty data frame", {
  df <- data.frame(
    sender = character(0),
    receiver = character(0),
    score = numeric(0),
    pvalue = numeric(0),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  expect_equal(nrow(r_out), 0)
  expect_equal(nrow(cpp_out), 0)
})

test_that("chord edge selection when top cell groups have no internal edge", {
  pair_plot <- data.frame(
    sender = c("S1", "S2"),
    receiver = c("R1", "R2"),
    sum = c(10, 9),
    stringsAsFactors = FALSE
  )
  strength_df <- data.frame(
    cell = c("S1", "S2", "R1", "R2"),
    strength = c(20, 18, 10, 9),
    stringsAsFactors = FALSE
  )

  reduced <- getFromNamespace("ccc_reduce_chord_pairs", "scop")(
    pair_plot = pair_plot,
    strength_df = strength_df,
    max.groups = 2
  )

  expect_equal(nrow(reduced$pair_plot), 2)
  expect_equal(reduced$pair_plot$sender, pair_plot$sender)
  expect_equal(reduced$pair_plot$receiver, pair_plot$receiver)
  expect_setequal(reduced$strength_df$cell, c("S1", "S2", "R1", "R2"))
})

test_that("aggregate_ccc_long cpp backend lumped NA as string group", {
  df <- data.frame(
    sender = c("A", NA, "A"),
    receiver = c("X", "Y", NA),
    score = c(1, 2, 3),
    pvalue = c(0.1, 0.2, 0.3),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(nrow(r_out), 3)
  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp backend matches R backend on larger data", {
  skip_on_cran()
  n <- 50000L
  set.seed(42)
  groups <- paste0("G", sample(1:100, n, replace = TRUE))
  df <- data.frame(
    sender = groups,
    receiver = paste0("R", sample(1:80, n, replace = TRUE)),
    score = runif(n),
    pvalue = runif(n),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(cpp_out$sender, r_out$sender)
  expect_equal(cpp_out$receiver, r_out$receiver)
  expect_equal(cpp_out$sum, r_out$sum, tolerance = 1e-10)
  expect_equal(cpp_out$count, r_out$count, tolerance = 1e-10)
})

test_that("LIANA C++ aggregation preserves custom sample key and non-empty fallback", {
  df <- data.frame(
    source = c("A", "A", "A", "B"),
    target = c("X", "X", "X", "Y"),
    ligand_complex = c("L1", "L1", "L1", "L2"),
    receptor_complex = c("R1", "R1", "R1", "R2"),
    batch_id = c("batch1", "batch1", "batch2", "batch1"),
    score = c(1, 2, 3, 4),
    pvalue = c(0.2, 0.1, 0.3, 0.4),
    classification = c("", "Signal", "Other", "ClassB"),
    method = c("m1", "m2", "m1", "m1"),
    liana_method = c("l1", "l2", "l1", "l1"),
    resource = c("r1", "r2", "r1", "r1"),
    stringsAsFactors = FALSE
  )
  r_out <- getFromNamespace("ccc_aggregate_liana_table", "scop")(
    df,
    sample_col = "batch_id",
    backend = "r"
  )
  cpp_out <- getFromNamespace("ccc_aggregate_liana_table", "scop")(
    df,
    sample_col = "batch_id",
    backend = "cpp"
  )
  expect_identical(names(cpp_out), names(r_out))
  expect_equal(cpp_out, r_out, tolerance = 1e-12)
})

test_that("LIANA C++ aggregation supports method as a large-table sample key", {
  n <- 1000L
  df <- data.frame(
    source = rep(c("A", "B"), length.out = n),
    target = rep(c("X", "Y"), length.out = n),
    ligand_complex = paste0("L", seq_len(n)),
    receptor_complex = paste0("R", seq_len(n)),
    score = seq_len(n) / n,
    pvalue = rep(c(0.01, 0.02), length.out = n),
    classification = "Signal",
    method = "CellChat",
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("ccc_aggregate_liana_table", "scop")(
    df,
    sample_col = "method",
    backend = "r"
  )
  cpp_out <- getFromNamespace("ccc_aggregate_liana_table", "scop")(
    df,
    sample_col = "method",
    backend = "cpp"
  )

  expect_true(all(names(r_out) %in% names(cpp_out)))
  expect_equal(cpp_out[, names(r_out), drop = FALSE], r_out, tolerance = 1e-12)
})

test_that("aggregate_ccc_long cpp backend handles mismatched vector lengths with error", {
  df <- data.frame(
    sender = c("A", "B"),
    receiver = c("X"),
    score = c(1, 2),
    pvalue = c(0.1, 0.2),
    stringsAsFactors = FALSE
  )
  expect_error(
    getFromNamespace("ccc_aggregate_long_cpp", "scop")(
      sender = c("A", "B"),
      receiver = c("X"),
      score = c(1, 2),
      significant = c(1, 1)
    ),
    "same length"
  )
})

test_that("aggregate_ccc_long cpp handles single-row data frame", {
  df <- data.frame(
    sender = "A",
    receiver = "X",
    score = 1.5,
    pvalue = 0.01,
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  expect_equal(nrow(r_out), 1)
  expect_equal(nrow(cpp_out), 1)
  expect_equal(cpp_out$sender, "A")
  expect_equal(cpp_out$receiver, "X")
  expect_equal(cpp_out$sum, 1.5)
  expect_equal(cpp_out$max, 1.5)
  expect_equal(cpp_out$mean, 1.5)
  expect_equal(cpp_out, r_out)
})

test_that("aggregate_ccc_long cpp handles duplicate sender-receiver pairs", {
  df <- data.frame(
    sender = c("A", "A", "A", "B", "B"),
    receiver = c("X", "X", "Y", "X", "X"),
    score = c(1, 3, 5, 2, 4),
    pvalue = c(0.01, 0.05, 0.1, 0.02, 0.03),
    stringsAsFactors = FALSE
  )

  r_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "r")
  cpp_out <- getFromNamespace("aggregate_ccc_long", "scop")(df, backend = "cpp")

  r_out <- r_out[order(r_out$sender, r_out$receiver), , drop = FALSE]
  cpp_out <- cpp_out[order(cpp_out$sender, cpp_out$receiver), , drop = FALSE]
  rownames(r_out) <- NULL
  rownames(cpp_out) <- NULL

  expect_equal(cpp_out, r_out)

  ax_row <- cpp_out[cpp_out$sender == "A" & cpp_out$receiver == "X", ]
  expect_equal(ax_row$sum, 4)
  expect_equal(ax_row$max, 3)
})

test_that("CCC aggregation preserves repeated pairs and missing labels across input orders", {
  aggregate <- getFromNamespace("aggregate_ccc_long", "scop")
  df <- data.frame(
    sender = rep(c("B", "A", NA, "NA"), each = 16L),
    receiver = rep(c("X", "Y", "X", "X"), each = 16L),
    score = rep(
      c(NA_real_, -2, 0, 1, 2, 0, -4, 3, 0, 1, -3, 4, NA_real_, -1, 0, 2),
      each = 4L
    ),
    significant = rep(c(1, 0, 0, 1), length.out = 64L)
  )
  sort_pairs <- function(x) {
    x <- x[order(x$sender, x$receiver), , drop = FALSE]
    rownames(x) <- NULL
    x
  }
  expected <- sort_pairs(data.frame(
    sender = c("A", "B", "NA"),
    receiver = c("Y", "X", "X"),
    sum = c(4, -4, 12),
    mean = c(0.25, -0.25, 0.375),
    max = c(3, 1, 4),
    count = c(8, 8, 16)
  ))
  indexes <- matrix(seq_len(nrow(df)), ncol = 4L)
  for (index in list(
    seq_len(nrow(df)),
    as.vector(t(indexes)),
    rev(seq_len(nrow(df)))
  )) {
    expect_identical(
      sort_pairs(aggregate(df[index, ], backend = "cpp")),
      expected
    )
    expect_identical(
      sort_pairs(aggregate(df[index, ], backend = "r")),
      expected
    )
  }
})

test_that("CCC aggregate means agree with the analytical non-dyadic mean", {
  aggregate <- getFromNamespace("aggregate_ccc_long", "scop")
  df <- data.frame(
    sender = "B",
    receiver = "X",
    score = rep(c(NA_real_, -2, 0, 1), length.out = 17L)
  )
  expected <- -4 / 17
  ulp <- .Machine$double.eps * 2^floor(log2(abs(expected)))
  for (backend in c("cpp", "r")) {
    for (index in list(seq_len(nrow(df)), rev(seq_len(nrow(df))))) {
      expect_lte(
        abs(aggregate(df[index, ], backend = backend)$mean - expected),
        2 * ulp
      )
    }
  }
})

test_that("RunCCC dispatches methods, forwards backend, and rebuilds unified CCC", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("Sender", "Receiver")

  seen <- list()
  mock_method <- function(method_name, score) {
    function(
      object,
      group.by,
      backend = c("cpp", "r", "python"),
      verbose = TRUE,
      ...
    ) {
      srt <- object
      backend <- match.arg(backend)
      seen[[method_name]] <<- list(
        group.by = group.by,
        backend = backend,
        args = list(...)
      )
      long_table <- data.frame(
        sender = "Sender",
        receiver = "Receiver",
        ligand = paste0("L_", method_name),
        receptor = paste0("R_", method_name),
        interaction_name = paste0("L_", method_name, "_R_", method_name),
        score = score,
        pvalue = 0.01,
        method = method_name,
        stringsAsFactors = FALSE
      )
      if (identical(method_name, "CellChat")) {
        srt@tools[[method_name]] <- list(
          method = method_name,
          results = list(
            ALL = list(
              cellchat_object = structure(
                list(score = score, method_name = method_name),
                class = "mock_cellchat"
              )
            )
          ),
          parameters = list(group.by = group.by, backend = backend)
        )
        return(srt)
      }
      srt@tools[[method_name]] <- list(
        method = method_name,
        results = list(),
        long_table = long_table,
        pair_table = getFromNamespace("aggregate_ccc_long", "scop")(
          long_table,
          backend = if (backend == "python") "cpp" else backend
        ),
        parameters = list(group.by = group.by, backend = backend)
      )
      srt
    }
  }

  testthat::local_mocked_bindings(
    RunCellChat = mock_method("CellChat", 1),
    RunCellphoneDB = mock_method("CellphoneDB", 2),
    RunLIANA = mock_method("LIANA", 3),
    subset_cc_table = function(object, dataset = NULL, ...) {
      data.frame(
        source = "Sender",
        target = "Receiver",
        ligand = "L_CellChat",
        receptor = "R_CellChat",
        interaction_name = paste0("L_CellChat_R_CellChat"),
        prob = object$score,
        pval = 0.01,
        dataset = dataset,
        stringsAsFactors = FALSE
      )
    },
    .package = "scop"
  )

  out <- scop::RunCCC(
    object = srt,
    group.by = "celltype",
    methods = c("CellChat", "CellphoneDB", "LIANA"),
    method_params = list(CellChat = list(thresh = 0.2)),
    backend = "auto",
    verbose = FALSE
  )

  expect_s4_class(out, "Seurat")
  expect_equal(names(seen), c("CellChat", "CellphoneDB", "LIANA"))
  expect_equal(
    unname(vapply(seen, `[[`, character(1), "backend")),
    c("cpp", "python", "cpp")
  )
  expect_equal(seen$CellChat$args$thresh, 0.2)
  expect_equal(
    out@tools$RunCCC$completed_methods,
    c("CellChat", "CellphoneDB", "LIANA")
  )
  expect_equal(out@tools$CCC$metadata$backend, "cpp")
  expect_identical(
    out@tools$CCC$metadata$backend_scope,
    "result aggregation and unified-table construction"
  )
  expect_equal(
    sort(unique(out@tools$CCC$long_table$method)),
    c("CellChat", "CellphoneDB", "LIANA")
  )
  expect_equal(out@tools$CCC$pair_table$sum, 6)
  expect_equal(out@tools$CCC$pair_table$count, 3)
})

test_that("RunCCC with r backend dispatches correctly", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 2, 1),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("TypeA", "TypeA")

  seen_backend <- character(0)
  mock_simple <- function(
    object,
    group.by,
    backend = c("cpp", "r"),
    verbose = TRUE,
    ...
  ) {
    srt <- object
    backend <- match.arg(backend)
    seen_backend <<- c(seen_backend, backend)
    long_table <- data.frame(
      sender = "TypeA",
      receiver = "TypeA",
      ligand = "L",
      receptor = "R",
      interaction_name = "L_R",
      score = 0.5,
      pvalue = 0.1,
      method = "CellphoneDB",
      stringsAsFactors = FALSE
    )
    srt@tools[["CellphoneDB"]] <- list(
      method = "CellphoneDB",
      results = list(),
      long_table = long_table,
      pair_table = getFromNamespace("aggregate_ccc_long", "scop")(
        long_table,
        backend = backend
      ),
      parameters = list(group.by = group.by, backend = backend)
    )
    srt
  }

  testthat::local_mocked_bindings(
    RunCellphoneDB = mock_simple,
    .package = "scop"
  )

  out <- scop::RunCCC(
    object = srt,
    group.by = "celltype",
    methods = "CellphoneDB",
    backend = "r",
    verbose = FALSE
  )

  expect_equal(seen_backend, "r")
  expect_equal(out@tools$CCC$metadata$backend, "r")
})

test_that("RunNichenetr aggregate_cluster_de maps receivers to upstream arguments", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 1, 2, 3, 1, 2),
    j = c(1, 1, 2, 3, 3, 4, 5, 6),
    x = c(5, 2, 4, 3, 6, 2, 1, 4),
    dims = c(3, 6)
  )
  rownames(counts) <- c("L1", "R1", "G1")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("Sender", "Receiver"), each = 3)
  srt$condition <- rep(c("case", "control"), times = 3)

  captured <- list()
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      if (
        identical(package, "nichenetr") &&
          identical(name, "nichenet_seuratobj_aggregate_cluster_de")
      ) {
        return(function(...) {
          captured$args <<- list(...)
          list(
            ligand_activities = data.frame(test_ligand = "L1", pearson = 0.8),
            ligand_receptor_df = data.frame(from = "L1", to = "R1"),
            ligand_target_df = data.frame(
              ligand = "L1",
              target = "G1",
              weight = 0.4
            ),
            geneset_oi = "G1"
          )
        })
      }
      stop("Unexpected mocked namespace lookup: ", package, "::", name)
    },
    load_nichenetr_models = function(...) {
      list(
        lr_network = data.frame(from = "L1", to = "R1"),
        ligand_target_matrix = matrix(
          1,
          nrow = 1,
          ncol = 1,
          dimnames = list("G1", "L1")
        ),
        weighted_networks = list()
      )
    },
    .package = "scop"
  )

  out <- scop::RunNichenetr(
    object = srt,
    group.by = "celltype",
    receiver = "Receiver",
    sender = "Sender",
    condition.by = "condition",
    condition_oi = "case",
    condition_reference = "control",
    mode = "aggregate_cluster_de",
    backend = "cpp",
    verbose = FALSE
  )

  expect_s4_class(out, "Seurat")
  expect_equal(captured$args$receiver_affected, "Receiver")
  expect_equal(captured$args$receiver_reference, "Receiver")
  expect_false("receiver" %in% names(captured$args))
  expect_equal(captured$args$top_n_ligands, 30)
  expect_equal(captured$args$top_n_targets, 200)
  expect_equal(captured$args$cutoff_visualization, 0.33)
  expect_false(captured$args$verbose)
  expect_equal(out@tools$Nichenetr$parameters$backend, "cpp")
})

test_that("RunNichenetr aggregate_cluster_de keeps distinct receiver fields", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 1, 2, 3, 1, 2),
    j = c(1, 1, 2, 3, 3, 4, 5, 6),
    x = c(5, 2, 4, 3, 6, 2, 1, 4),
    dims = c(3, 6)
  )
  rownames(counts) <- c("L1", "R1", "G1")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("Sender", "ReceiverA", "ReceiverB"), times = 2)
  srt$condition <- rep(c("case", "control"), times = 3)

  captured <- list()
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      if (
        identical(package, "nichenetr") &&
          identical(name, "nichenet_seuratobj_aggregate_cluster_de")
      ) {
        return(function(...) {
          captured$args <<- list(...)
          list(
            ligand_activities = data.frame(test_ligand = "L1", pearson = 0.8),
            ligand_receptor_df = data.frame(from = "L1", to = "R1"),
            ligand_target_df = data.frame(
              ligand = "L1",
              target = "G1",
              weight = 0.4
            ),
            geneset_oi = "G1"
          )
        })
      }
      stop("Unexpected mocked namespace lookup: ", package, "::", name)
    },
    load_nichenetr_models = function(...) {
      list(
        lr_network = data.frame(from = "L1", to = "R1"),
        ligand_target_matrix = matrix(
          1,
          nrow = 1,
          ncol = 1,
          dimnames = list("G1", "L1")
        ),
        weighted_networks = list()
      )
    },
    .package = "scop"
  )

  out <- scop::RunNichenetr(
    object = srt,
    group.by = "celltype",
    receiver = "ReceiverA",
    receiver_affected = "ReceiverA",
    receiver_reference = "ReceiverB",
    sender = "Sender",
    condition.by = "condition",
    condition_oi = "case",
    condition_reference = "control",
    mode = "aggregate_cluster_de",
    backend = "cpp",
    verbose = FALSE
  )

  expect_s4_class(out, "Seurat")
  expect_equal(captured$args$receiver_affected, "ReceiverA")
  expect_equal(captured$args$receiver_reference, "ReceiverB")
  expect_false("receiver" %in% names(captured$args))
  expect_equal(out@tools$Nichenetr$parameters$receiver_affected, "ReceiverA")
  expect_equal(out@tools$Nichenetr$parameters$receiver_reference, "ReceiverB")
})

test_that("RunNichenetr exports an LR activity target table without changing old tables", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = rep(1:5, 6),
    j = rep(seq_len(6), each = 5),
    x = seq_len(30),
    dims = c(5, 6)
  )
  rownames(counts) <- c("L1", "R1", "R2", "G1", "G2")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("Sender", "Receiver"), each = 3)
  srt$condition <- rep(c("case", "control"), times = 3)
  output_file <- tempfile(fileext = ".csv")
  unlink(output_file)

  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      if (
        identical(package, "nichenetr") &&
          identical(name, "nichenet_seuratobj_aggregate_cluster_de")
      ) {
        return(function(...) {
          list(
            ligand_activities = data.frame(
              test_ligand = "L1",
              aupr_corrected = 0.9,
              pearson = 0.8,
              rank = 1
            ),
            ligand_receptor_df = data.frame(
              from = c("L1", "L1"),
              to = c("R1", "R2"),
              weight = c(0.4, 0.6)
            ),
            ligand_target_df = data.frame(
              ligand = rep("L1", 3),
              target = c("G1", "G2", "G3"),
              weight = c(0.3, 0.2, 0.1)
            ),
            geneset_oi = "G1"
          )
        })
      }
      stop("Unexpected mocked namespace lookup: ", package, "::", name)
    },
    load_nichenetr_models = function(...) {
      list(
        lr_network = data.frame(from = "L1", to = c("R1", "R2")),
        ligand_target_matrix = matrix(
          1,
          nrow = 1,
          ncol = 1,
          dimnames = list("G1", "L1")
        ),
        weighted_networks = list()
      )
    },
    .package = "scop"
  )

  out <- scop::RunNichenetr(
    object = srt,
    group.by = "celltype",
    receiver = "Receiver",
    sender = "Sender",
    condition.by = "condition",
    condition_oi = "case",
    condition_reference = "control",
    receiver_affected = "Receiver",
    receiver_reference = "Receiver",
    mode = "aggregate_cluster_de",
    merged_table_file = output_file,
    backend = "r",
    verbose = FALSE
  )

  expect_true(file.exists(output_file))
  exported <- utils::read.csv(output_file, check.names = FALSE, na.strings = "")
  expect_equal(nrow(exported), 6L)
  expect_true(all(
    c(
      "ligand",
      "receptor",
      "target",
      "lr_weight",
      "lt_weight",
      "aupr_corrected",
      "rank",
      "condition",
      "reference",
      "contrast",
      "receiver_affected",
      "receiver_reference"
    ) %in%
      colnames(exported)
  ))
  expect_equal(unique(exported$aupr_corrected), 0.9)
  expect_equal(unique(exported$rank), 1)
  expect_equal(sort(unique(exported$lr_weight)), c(0.4, 0.6))
  expect_equal(sort(exported$lt_weight), c(0.1, 0.1, 0.2, 0.2, 0.3, 0.3))
  expect_equal(unique(exported$condition), "case")
  expect_equal(unique(exported$reference), "control")
  expect_equal(unique(exported$contrast), "case_vs_control")
  expect_equal(unique(exported$receiver_affected), "Receiver")
  expect_equal(unique(exported$receiver_reference), "Receiver")
  expect_equal(nrow(out@tools$Nichenetr$long_table), 2L)
  expect_equal(nrow(out@tools$Nichenetr$ligand_target_df), 3L)
  expect_equal(nrow(out@tools$Nichenetr$pair_table), 1L)
})

test_that("RunNichenetr validates merged table paths before backend execution", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2),
    j = c(1, 2),
    x = c(1, 1),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("Sender", "Receiver")
  srt$condition <- c("case", "control")
  backend_called <- FALSE
  existing_file <- tempfile(fileext = ".csv")
  writeLines("sentinel", existing_file)

  testthat::local_mocked_bindings(
    check_r = function(...) {
      backend_called <<- TRUE
      TRUE
    },
    .package = "scop"
  )

  expect_error(
    scop::RunNichenetr(
      object = srt,
      group.by = "celltype",
      receiver = "Receiver",
      sender = "Sender",
      condition.by = "condition",
      condition_oi = "case",
      condition_reference = "control",
      mode = "aggregate_cluster_de",
      merged_table_file = existing_file,
      verbose = FALSE
    ),
    "already exists"
  )
  expect_false(backend_called)
  expect_equal(readLines(existing_file), "sentinel")

  missing_parent <- file.path(
    tempfile("nichenet_missing_parent_"),
    "merged.csv"
  )
  expect_error(
    scop::RunNichenetr(
      object = srt,
      group.by = "celltype",
      receiver = "Receiver",
      sender = "Sender",
      condition.by = "condition",
      condition_oi = "case",
      condition_reference = "control",
      mode = "aggregate_cluster_de",
      merged_table_file = missing_parent,
      verbose = FALSE
    ),
    "parent directory.*does not exist"
  )
  expect_false(backend_called)
})

test_that("NicheNet standardization preserves official ranks and sender support", {
  standardize <- getFromNamespace("standardize_nichenetr_result", "scop")
  out <- standardize(
    raw_result = list(),
    ligand_activities = data.frame(
      test_ligand = c("L1", "L2"),
      aupr_corrected = c(0.9, 0.6),
      pearson = c(0.5, 0.8),
      rank = c(1, 2)
    ),
    ligand_target_df = data.frame(
      ligand = c("L1", "L2"),
      target = c("G1", "G2"),
      weight = c(1, 0.5)
    ),
    ligand_receptor_df = data.frame(
      from = c("L1", "L2"),
      to = c("R1", "R2")
    ),
    sender_use = c("SenderA", "SenderB"),
    sender_ligand_support = list(SenderA = "L1", SenderB = "L2"),
    receiver = "Receiver",
    mode = "aggregate",
    group.by = "celltype",
    condition.by = "condition",
    condition_oi = "case",
    condition_reference = "control",
    assay = "RNA",
    species = "Mus_musculus",
    backend = "r"
  )

  expect_equal(out$long_table$sender, c("SenderA", "SenderB"))
  expect_equal(out$long_table$score, c(0.9, 0.6))
  expect_equal(out$long_table$priority_rank, c(1, 2))
  expect_equal(out$long_table$pearson, c(0.5, 0.8))
  expect_equal(out$long_table$support_type, rep("sender_expressed_ligand", 2))
})

test_that("resolve_nichenetr_object downloads fallback RDS before reading", {
  skip_if_not_installed("R.cache")

  prior <- data.frame(from = "L1", to = "R1", stringsAsFactors = FALSE)
  source <- tempfile(fileext = ".rds")
  saveRDS(prior, source)

  candidate <- basename(tempfile("test_nichenetr_fallback_"))
  out <- getFromNamespace("resolve_nichenetr_object", "scop")(
    x = NULL,
    package = "scop",
    object_candidates = candidate,
    fallback_url = paste0("file://", normalizePath(source)),
    verbose = FALSE
  )

  expect_equal(out, prior)
})

test_that("RunMultiNichenetr preserves user contrast table semantics", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("SingleCellExperiment")

  counts <- Matrix::sparseMatrix(
    i = rep(1:3, 8),
    j = rep(1:8, each = 3),
    x = seq_len(24),
    dims = c(3, 8)
  )
  rownames(counts) <- c("L1", "R1", "G1")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("sender cell", "receiver cell"), 4)
  srt$sample <- rep(paste("sample", 1:4), each = 2)
  srt$condition <- rep(c("condition A", "condition B"), each = 4)

  user_contrast <- data.frame(
    contrast = "condition A-condition B",
    group = "condition A",
    stringsAsFactors = FALSE
  )
  captured <- list()
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      if (
        identical(package, "multinichenetr") &&
          identical(name, "multi_nichenet_analysis")
      ) {
        return(function(...) {
          captured$args <<- list(...)
          list(
            prioritization_tables = data.frame(
              sender = "sender.cell",
              receiver = "receiver.cell",
              ligand = "L1",
              receptor = "R1",
              prioritization_score = 0.9,
              p_val = 0.01
            )
          )
        })
      }
      stop("Unexpected mocked namespace lookup: ", package, "::", name)
    },
    load_nichenetr_models = function(...) {
      captured$model_args <<- list(...)
      list(
        lr_network = data.frame(from = "L1", to = "R1"),
        ligand_target_matrix = matrix(
          1,
          nrow = 1,
          ncol = 1,
          dimnames = list("G1", "L1")
        ),
        weighted_networks = NULL
      )
    },
    .package = "scop"
  )

  out <- suppressWarnings(
    scop::RunMultiNichenetr(
      object = srt,
      group.by = "celltype",
      sample.by = "sample",
      condition.by = "condition",
      condition_oi = "condition A",
      condition_reference = "condition B",
      receiver_celltypes = "receiver cell",
      sender_celltypes = "sender cell",
      contrast_tbl = user_contrast,
      min_cells = 10L,
      backend = "cpp",
      verbose = FALSE
    )
  )

  expect_s4_class(out, "Seurat")
  expect_equal(captured$args$contrast_tbl$contrast, "condition.A-condition.B")
  expect_equal(captured$args$contrast_tbl$group, "condition.A")
  expect_equal(captured$args$contrasts_oi, "'condition.A-condition.B'")
  expect_type(captured$args$min_cells, "double")
  expect_type(captured$args$fraction_cutoff, "double")
  expect_false(captured$model_args$include_weighted)
  expect_equal(
    out@tools$MultiNichenetr$parameters$receiver_celltypes,
    "receiver cell"
  )
  expect_equal(
    out@tools$MultiNichenetr$parameters$sender_celltypes,
    "sender cell"
  )
  expect_equal(
    out@tools$MultiNichenetr$parameters$receiver_celltypes_safe,
    "receiver.cell"
  )
  expect_equal(
    out@tools$MultiNichenetr$parameters$sender_celltypes_safe,
    "sender.cell"
  )
  expect_equal(out@tools$MultiNichenetr$parameters$backend, "cpp")
})

test_that("RunMultiNichenetr rejects unreplicated contrasts before inference", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = rep(1:2, 4),
    j = rep(1:4, each = 2),
    x = 1,
    dims = c(2, 4)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("sender", "receiver"), 2)
  srt$sample <- rep(c("sample A", "sample B"), each = 2)
  srt$condition <- rep(c("condition A", "condition B"), each = 2)
  before <- srt@tools

  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    .package = "scop"
  )

  expect_error(
    scop::RunMultiNichenetr(
      object = srt,
      group.by = "celltype",
      sample.by = "sample",
      condition.by = "condition",
      condition_oi = "condition A",
      condition_reference = "condition B",
      receiver_celltypes = "receiver",
      sample_agnostic = TRUE,
      verbose = FALSE
    ),
    "at least two\\s+independent samples.*condition A=1, condition\\s+B=1"
  )
  expect_identical(srt@tools, before)
})

test_that("RunMultiNichenetr rejects missing sample identifiers", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = rep(1:2, 8),
    j = rep(1:8, each = 2),
    x = 1,
    dims = c(2, 8)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("sender", "receiver"), 4)
  srt$sample <- c(NA, "A2", "B1", "B2", NA, "A2", "B1", "B2")
  srt$condition <- rep(c("A", "A", "B", "B"), 2)

  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    .package = "scop"
  )
  expect_error(
    scop::RunMultiNichenetr(
      object = srt,
      group.by = "celltype",
      sample.by = "sample",
      condition.by = "condition",
      condition_oi = "A",
      condition_reference = "B",
      receiver_celltypes = "receiver",
      verbose = FALSE
    ),
    "must not contain missing or empty values"
  )
})

test_that("CellChat CCC data honors condition over cached unified table", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools[["CellChat"]] <- list(
    results = list(
      A = list(
        cellchat_object = structure(list(label = "A"), class = "mock_cellchat")
      ),
      B = list(
        cellchat_object = structure(list(label = "B"), class = "mock_cellchat")
      )
    ),
    parameters = list(group.by = "celltype")
  )
  srt@tools[["CCC"]] <- list(
    method = "CCC",
    methods = "CellChat",
    long_table = data.frame(
      sender = "Cached",
      receiver = "Cached",
      ligand = "L0",
      receptor = "R0",
      interaction_name = "L0_R0",
      score = 100,
      pvalue = 0.001,
      dataset = "cached",
      method = "CellChat",
      stringsAsFactors = FALSE
    )
  )

  testthat::local_mocked_bindings(
    subset_cc_table = function(object, dataset = NULL, ...) {
      data.frame(
        source = object$label,
        target = paste0(object$label, "_target"),
        ligand = "L1",
        receptor = "R1",
        interaction_name = paste0("L1_R1_", object$label),
        prob = if (identical(object$label, "A")) 1 else 2,
        pval = 0.01,
        dataset = dataset,
        stringsAsFactors = FALSE
      )
    },
    .package = "scop"
  )

  plot_data <- getFromNamespace("ccc_plot_data", "scop")(
    srt = srt,
    method = "CellChat",
    condition = "B",
    value = "score"
  )

  expect_equal(unique(plot_data$long_df$sender), "B")
  expect_equal(unique(plot_data$long_df$receiver), "B_target")
  expect_equal(unique(plot_data$long_df$dataset), "B")
  expect_equal(plot_data$pair_df$sum, 2)
  expect_false("Cached" %in% plot_data$long_df$sender)
})

test_that("CellChat uses unified table when no special parameters are given", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools[["CellChat"]] <- list(
    method = "CellChat",
    results = list(
      ALL = list(
        cellchat_object = structure(
          list(label = "ALL"),
          class = "mock_cellchat"
        )
      )
    ),
    parameters = list(group.by = "celltype")
  )
  srt@tools[["CCC"]] <- list(
    method = "CCC",
    methods = "CellChat",
    long_table = data.frame(
      sender = "Unified",
      receiver = "Unified",
      ligand = "L1",
      receptor = "R1",
      interaction_name = "L1_R1",
      score = 50,
      pvalue = 0.01,
      dataset = "ALL",
      method = "CellChat",
      stringsAsFactors = FALSE
    )
  )

  long_df <- getFromNamespace("ccc_long_table_for_method", "scop")(
    srt = srt,
    method = "CellChat",
    dataset = 1,
    slot.name = "net",
    thresh = 0.05
  )

  expect_true("Unified" %in% long_df$sender)
})

test_that("ccc_result_long_table is the internal standardized CCC result contract", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools[["CCC"]] <- list(
    method = "CCC",
    methods = "CellChat",
    long_table = data.frame(
      source = c("A", "A", "B"),
      target = c("B", "B", "A"),
      ligand_complex = c("L1", "L2", "L3"),
      receptor_complex = c("R1", "R2", "R3"),
      interacting_pair = c("L1_R1", "L2_R2", "L3_R3"),
      score = c(0.8, 0.4, 0.2),
      pvalue = c(0.01, 0.02, 0.2),
      method = "CellChat",
      stringsAsFactors = FALSE
    )
  )

  long <- getFromNamespace("ccc_result_long_table", "scop")(
    srt = srt,
    method = "CCC",
    sender.use = "A"
  )
  expect_true(all(
    c("sender", "receiver", "ligand", "receptor", "score", "pvalue") %in%
      colnames(long)
  ))
  expect_equal(unique(long$sender), "A")

  pair <- getFromNamespace("aggregate_ccc_long", "scop")(long, backend = "r")
  expect_equal(pair[pair$sender == "A" & pair$receiver == "B", "count"], 2)

  liana <- getFromNamespace("ccc_long_to_liana", "scop")(long)
  expect_true(all(
    c("source", "target", "ligand_complex", "receptor_complex") %in%
      colnames(liana)
  ))
})

test_that("ccc_pair_table accepts backend parameter", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(1, 2, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("A", "B")
  srt@tools[["CellChat"]] <- list(
    method = "CellChat",
    results = list(),
    long_table = data.frame(
      sender = c("A", "B"),
      receiver = c("B", "A"),
      ligand = c("L1", "L2"),
      receptor = c("R1", "R2"),
      interaction_name = c("L1_R1", "L2_R2"),
      score = c(0.8, 0.6),
      pvalue = c(0.01, 0.05),
      significant = c(1, 0),
      method = c("CellChat", "CellChat"),
      stringsAsFactors = FALSE
    ),
    pair_table = data.frame(
      sender = c("A", "B"),
      receiver = c("B", "A"),
      sum = c(0.8, 0.6),
      mean = c(0.8, 0.6),
      max = c(0.8, 0.6),
      count = c(1, 0),
      stringsAsFactors = FALSE
    ),
    parameters = list(group.by = "celltype", backend = "r")
  )
  srt@tools[["CCC"]] <- list(
    method = "CCC",
    methods = "CellChat",
    long_table = srt@tools[["CellChat"]]$long_table,
    pair_table = srt@tools[["CellChat"]]$pair_table,
    metadata = list(methods = "CellChat", backend = "r")
  )

  result_r <- ccc_pair_table(
    srt = srt,
    method = "CellChat",
    backend = "r"
  )
  result_cpp <- ccc_pair_table(
    srt = srt,
    method = "CellChat",
    backend = "cpp"
  )

  expect_s3_class(result_r, "data.frame")
  expect_s3_class(result_cpp, "data.frame")
  expect_true(nrow(result_r) > 0)
  expect_true(nrow(result_cpp) > 0)
})

test_that("CellChat grouping preserves scalar summaries and group/feature identities", {
  x <- matrix(
    c(0, 1, 1, 4, 2, 0, 3, 8, 0, 0, 2, 6),
    nrow = 4,
    dimnames = list(NULL, c("a-b", "1x", "gene"))
  )
  groups <- list(
    factor(c("B", "A", "B", "A")),
    factor(c("B", "A", NA, "A"), levels = c("B", "unused", "A")),
    rep("A", 4)
  )
  summary <- function(x) mean(stats::quantile(x, c(0.25, 0.5, 0.5, 0.75)))
  for (group in groups) {
    for (data in list(x, x[, 1L, drop = FALSE])) {
      expect_identical(
        cellchat_group_aggregate(data, list(label = group), summary),
        stats::aggregate(data, list(label = group), summary)
      )
    }
  }
  expect_identical(
    cellchat_group_aggregate(as.data.frame(x), list(groups[[1L]]), mean),
    stats::aggregate(as.data.frame(x), list(groups[[1L]]), mean)
  )
})

test_that("LIANA resource aggregation retains typed first rows and stable evidence", {
  tab <- data.frame(
    source = "S",
    target = "T",
    ligand_complex = "L",
    receptor_complex = "R",
    score = c(2, NA, 9, 3, -2),
    pvalue = c(.3, Inf, NA, .1, .2),
    classification = c("", "chosen", "isolated", NA, "later"),
    method = factor(c("A", "B", "C", "A", "A"), levels = c("C", "B", "A")),
    liana_method = c(NA, "first", "alone", "first", "second"),
    resource = c("R1", "R1", "R2", "R1", "R1"),
    sample = "sample",
    extra = factor(letters[1:5])
  )
  old <- tab
  ans <- ccc_aggregate_liana_table(tab, sample_col = "sample", backend = "r")
  expect_identical(tab, old)
  expect_identical(ans$resource, c("R1", "R2"))
  expect_identical(ans$score, c(3, 9))
  expect_identical(ans$pvalue, c(0.1, 1))
  expect_identical(ans$classification, c("chosen", "isolated"))
  expect_identical(ans$method, c("A;B", "C"))
  expect_identical(ans$liana_method, c("first;second", "alone"))
  expect_identical(ans$extra, tab$extra[c(1L, 3L)])
})
