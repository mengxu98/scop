make_ccc_identity_counts <- function() {
  methods::as(Matrix::Diagonal(2), "generalMatrix")
}

test_that("CCC dispatch resolves integrated producers directly", {
  runner <- getFromNamespace("ccc_method_runner", "scop")
  methods <- c(
    "CellChat",
    "CellphoneDB",
    "LIANA",
    "Nichenetr",
    "MultiNichenetr",
    "SpatialCellChat",
    "SpatialDM",
    "MDIC3"
  )
  for (method in methods) {
    expect_identical(
      runner(method),
      getFromNamespace(paste0("Run", method), "scop")
    )
  }
  expect_identical(runner("CellPhoneDB"), scop::RunCellphoneDB)
  expect_identical(runner("NicheNet"), scop::RunNichenetr)
  expect_error(runner("UnknownCCC"), "Unsupported CCC method")
})

test_that("CCC dispatch handles aliases and native argument conventions", {
  methods <- c(
    "CellChat",
    "CellphoneDB",
    "LIANA",
    "Nichenetr",
    "MultiNichenetr",
    "SpatialCellChat",
    "SpaTalk",
    "COMMOT",
    "SpatialDM",
    "MDIC3"
  )
  expect_identical(ccc_supported_methods(), methods)
  for (method in methods) {
    expect_identical(
      ccc_method_runner(tolower(method)),
      getFromNamespace(paste0("Run", method), "scop")
    )
    args <- ccc_run_method_args(method, "input", "group", "auto", FALSE, 0.02)
    expect_identical(args$object, "input")
    expect_identical("group.by" %in% names(args), method != "SpatialDM")
    expect_identical("thresh" %in% names(args), method == "CellChat")
    expect_identical(
      "backend" %in% names(args),
      !method %in% c("MDIC3", "SpatialDM")
    )
    if (method %in% c("CellphoneDB", "COMMOT")) {
      expect_identical(args$backend, "python")
    }
    producer <- if (method == "MDIC3") {
      RunMDIC3.Seurat
    } else {
      ccc_method_runner(method)
    }
    expect_true(all(names(args) %in% names(formals(producer))), info = method)
  }
  expect_identical(normalize_ccc_method("spatial cellchat"), "SpatialCellChat")
  expect_identical(normalize_ccc_method("cellphone_db"), "CellphoneDB")
})

test_that("RunLIANA keeps legacy positional arguments and accepts custom resources", {
  expect_equal(
    names(formals(scop::RunLIANA))[1:9],
    c(
      "object",
      "group.by",
      "method",
      "resource",
      "assay",
      "min_cells",
      "return_all",
      "backend",
      "verbose"
    )
  )
  custom <- data.frame(ligand = "L1", receptor = "R1")
  expect_identical(
    getFromNamespace("liana_resolve_resources", "scop")(
      custom,
      species = "mouse"
    ),
    custom
  )
})

test_that("LIANA resources are discovered from the optional backend", {
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    get_namespace_fun = function(package, fun) {
      expect_equal(package, "liana")
      expect_equal(fun, "show_resources")
      function() c("Consensus", "CellChatDB", "MouseConsensus", "OmniPath")
    },
    .package = "scop"
  )

  resources <- scop::ListCCCDB(db = "LIANA")
  expect_equal(
    resources$Resource,
    c("Consensus", "CellChatDB", "MouseConsensus", "OmniPath")
  )
  expect_equal(resources$Species, c("human", "human", "mouse", "human"))
  expect_equal(resources$Status[resources$Resource == "OmniPath"], "available")
})

test_that("LIANA resource discovery follows the resolvable backend across libraries", {
  check_called <- FALSE
  testthat::local_mocked_bindings(
    check_r = function(...) {
      check_called <<- TRUE
      invisible(list(liana = FALSE, SingleCellExperiment = FALSE))
    },
    get_namespace_fun = function(package, fun) {
      expect_equal(package, "liana")
      expect_equal(fun, "show_resources")
      function() c("Consensus", "MouseConsensus")
    },
    .package = "scop"
  )

  resources <- scop::ListCCCDB(db = "LIANA")
  expect_true(check_called)
  expect_equal(resources$Resource, c("Consensus", "MouseConsensus"))
  expect_equal(resources$Species, c("human", "mouse"))
  expect_true(all(resources$Status == "available"))
})

test_that("RunLIANA stores official consensus and keeps legacy tables", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 1, 2, 2),
    x = c(2, 1, 3, 4),
    dims = c(2, 2)
  )
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$celltype <- c("A", "B")

  raw <- list(
    natmi = data.frame(
      source = "A",
      target = "B",
      ligand.complex = "L1",
      receptor.complex = "R1",
      score = 0.6,
      pvalue = 0.2
    ),
    sca = data.frame(
      source = "A",
      target = "B",
      ligand.complex = "L1",
      receptor.complex = "R1",
      score = 0.8,
      pvalue = 0.1
    )
  )
  consensus <- data.frame(
    source = "A",
    target = "B",
    ligand.complex = "L1",
    receptor.complex = "R1",
    magnitude_rank = 0.05,
    specificity_rank = 0.02
  )
  calls <- character(0)

  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    liana_resolve_resources = function(resource = NULL, species = "human") {
      if (is.null(resource)) {
        if (identical(species, "mouse")) "MouseConsensus" else "Consensus"
      } else {
        resource
      }
    },
    get_namespace_fun = function(package, fun) {
      if (identical(package, "SingleCellExperiment")) {
        return(function(...) list(...))
      }
      if (identical(package, "utils")) {
        return(function(...) numeric_version("0.1.14"))
      }
      switch(
        fun,
        show_resources = function() c("Consensus", "MouseConsensus"),
        liana_wrap = function(...) raw,
        rank_aggregate = function(liana_res, ...) {
          calls <<- c(calls, "rank_aggregate")
          consensus
        },
        stop("Unexpected LIANA function: ", fun)
      )
    },
    .package = "scop"
  )

  out <- scop::RunLIANA(
    srt,
    group.by = "celltype",
    method = c("natmi", "sca"),
    species = "human",
    backend = "r",
    verbose = FALSE
  )

  expect_equal(calls, "rank_aggregate")
  expect_true(all(
    c(
      "results",
      "long_table",
      "liana_table",
      "pair_table",
      "consensus_by_resource",
      "consensus_table",
      "primary_table",
      "primary_pair_table"
    ) %in%
      names(out@tools$LIANA)
  ))
  expect_equal(out@tools$LIANA$consensus_table$magnitude_rank, 0.05)
  expect_equal(out@tools$LIANA$consensus_table$specificity_rank, 0.02)
  expect_equal(
    out@tools$LIANA$primary_table$score_type,
    "liana_consensus_priority"
  )
  expect_equal(
    out@tools$LIANA$primary_table$pvalue_type,
    "specificity_rank_not_pvalue"
  )
  expect_false("significant" %in% colnames(out@tools$LIANA$primary_table))
  expect_false("aggregate_rank" %in% colnames(out@tools$LIANA$primary_table))
  expect_equal(out@tools$LIANA$primary_table$interaction_name, "L1_R1")
  expect_equal(out@tools$LIANA$primary_table$interaction_label, "L1 - R1")
  expect_equal(out@tools$LIANA$primary_table$pair_lr, "L1-R1")
  expect_equal(out@tools$LIANA$primary_table$interaction_display, "L1 - R1")
  expect_false(anyNA(out@tools$LIANA$primary_table))
  expect_equal(out@tools$LIANA$parameters$consensus, "rank")
  expect_equal(unique(out@tools$LIANA$long_table$resource), "Consensus")
  expect_equal(
    unique(out@tools$CCC$long_table$score_type),
    "liana_consensus_priority"
  )
})

test_that("LIANA consensus failure does not mutate the Seurat object", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$celltype <- c("A", "B")
  before <- names(srt@tools)

  raw <- list(
    natmi = data.frame(
      source = "A",
      target = "B",
      ligand.complex = "L1",
      receptor.complex = "R1",
      score = 1
    ),
    sca = data.frame(
      source = "A",
      target = "B",
      ligand.complex = "L1",
      receptor.complex = "R1",
      score = 1
    )
  )
  testthat::local_mocked_bindings(
    check_r = function(...) invisible(TRUE),
    liana_resolve_resources = function(resource = NULL, species = "human") {
      if (is.null(resource)) {
        if (identical(species, "mouse")) "MouseConsensus" else "Consensus"
      } else {
        resource
      }
    },
    get_namespace_fun = function(package, fun) {
      if (identical(package, "SingleCellExperiment")) {
        return(function(...) list(...))
      }
      switch(
        fun,
        show_resources = function() c("Consensus", "MouseConsensus"),
        liana_wrap = function(...) raw,
        rank_aggregate = function(...) stop("aggregate failed"),
        stop("Unexpected function")
      )
    },
    .package = "scop"
  )

  expect_error(
    scop::RunLIANA(
      srt,
      group.by = "celltype",
      method = c("natmi", "sca"),
      backend = "r",
      verbose = FALSE
    ),
    "aggregate failed"
  )
  expect_identical(names(srt@tools), before)
})

test_that("single-method LIANA auto mode does not invent consensus", {
  result <- getFromNamespace("liana_build_consensus", "scop")(
    res = list(natmi = data.frame(x = 1)),
    method = "natmi",
    resource = "Consensus",
    consensus = "auto",
    verbose = FALSE
  )
  expect_equal(result$mode, "none")
  expect_equal(result$status, "not_applicable_single_method")
  expect_equal(nrow(result$table), 0)

  expect_error(
    getFromNamespace("liana_build_consensus", "scop")(
      res = list(natmi = data.frame(x = 1)),
      method = "natmi",
      resource = "Consensus",
      consensus = "rank",
      verbose = FALSE
    ),
    "at least two"
  )
})

test_that("LIANA aggregates multiple resources independently", {
  raw <- list(
    natmi = list(
      Consensus = data.frame(x = 1),
      CellChatDB = data.frame(x = 2)
    ),
    sca = list(
      Consensus = data.frame(x = 3),
      CellChatDB = data.frame(x = 4)
    )
  )
  seen <- character(0)
  testthat::local_mocked_bindings(
    get_namespace_fun = function(package, fun) {
      expect_equal(package, "liana")
      expect_equal(fun, "rank_aggregate")
      function(liana_res, resource, ...) {
        seen <<- c(seen, resource)
        data.frame(
          source = "A",
          target = "B",
          ligand.complex = paste0("L_", resource),
          receptor.complex = "R",
          magnitude_rank = 0.1,
          specificity_rank = 0.2
        )
      }
    },
    .package = "scop"
  )
  out <- getFromNamespace("liana_build_consensus", "scop")(
    res = raw,
    method = c("natmi", "sca"),
    resource = c("Consensus", "CellChatDB"),
    consensus = "rank",
    verbose = FALSE
  )
  expect_equal(seen, c("Consensus", "CellChatDB"))
  expect_equal(names(out$by_resource), c("Consensus", "CellChatDB"))
  expect_equal(sort(unique(out$table$resource)), c("CellChatDB", "Consensus"))
})

test_that("LIANA aggregate consensus keeps official aggregate rank semantics", {
  consensus <- data.frame(
    source = "A",
    target = "B",
    ligand.complex = "L1",
    receptor.complex = "R1",
    aggregate_rank = 0.15
  )
  out <- getFromNamespace("liana_standardize_consensus", "scop")(
    consensus,
    resource = "Consensus",
    mode = "aggregate"
  )

  expect_equal(out$aggregate_rank, 0.15)
  expect_equal(out$priority_rank, 0.15)
  expect_equal(out$pvalue, 0.15)
  expect_equal(out$pvalue_type, "aggregate_rank_not_pvalue")
  expect_false("significant" %in% colnames(out))
  expect_false(anyNA(out))
})

test_that("cross-method combination separates support and visualization rank semantics", {
  df <- data.frame(
    sender = c("A", "A", "A", "A", "A"),
    receiver = c("B", "B", "B", "B", "B"),
    ligand = c("L1", "L1", "L1", "L2", ""),
    receptor = c("R1", "R1", "R1", "R2", ""),
    interaction_name = c("L1_R1", "L1_R1", "L1_R1", "L2_R2", "MDIC3"),
    score = c(10, 9, 0.2, 5, 4),
    pvalue = c(0.01, 0.02, 0.2, 0.03, 1),
    method = c("CellChat", "CellChat", "LIANA", "CellChat", "MDIC3"),
    stringsAsFactors = FALSE
  )

  support <- getFromNamespace("ccc_combine_methods", "scop")(df, "support")
  shared <- support[support$ligand == "L1", , drop = FALSE]
  expect_equal(shared$support_count, 2)
  expect_equal(shared$support_fraction, 1)
  expect_equal(shared$score_type, "method_support_count")
  expect_false(any(support$method == "MDIC3"))

  ranked <- getFromNamespace("ccc_combine_methods", "scop")(df, "rank")
  expect_true(all(ranked$priority_rank >= 0 & ranked$priority_rank <= 1))
  expect_true(all(ranked$support_type == "scop_visualization_consensus"))
  expect_true(all(is.na(ranked$pvalue)))
  expect_equal(ranked$priority_rank[ranked$ligand == "L1"], 0.125)
  expect_true(all(ranked$priority_score >= 0 & ranked$priority_score <= 1))
})

test_that("LIANA export aggregation keeps resources separate", {
  df <- data.frame(
    sender = c("A", "A"),
    receiver = c("B", "B"),
    ligand = c("L1", "L1"),
    receptor = c("R1", "R1"),
    score = c(0.7, 0.8),
    pvalue = c(0.1, 0.2),
    method = "LIANA",
    resource = c("Consensus", "CellChatDB")
  )
  out <- getFromNamespace("ccc_long_to_liana", "scop")(
    df,
    aggregate = TRUE
  )
  expect_equal(nrow(out), 2)
  expect_equal(sort(out$resource), c("CellChatDB", "Consensus"))
})

test_that("LIANA primary export fills interaction identifiers without fake rank", {
  df <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L1",
    receptor = "R1",
    interaction_name = NA_character_,
    score = 0.9,
    pvalue = 0.2,
    method = "LIANA",
    resource = "Consensus",
    magnitude_rank = 0.1,
    specificity_rank = 0.2,
    priority_rank = 0.1,
    priority_score = 0.9,
    pvalue_type = "specificity_rank_not_pvalue"
  )
  out <- getFromNamespace("ccc_long_to_liana", "scop")(
    df,
    aggregate = TRUE
  )

  expect_equal(out$interaction_name, "L1_R1")
  expect_equal(out$interaction_name_2, "L1 - R1")
  expect_equal(out$pair_lr, "L1-R1")
  expect_false("aggregate_rank" %in% colnames(out))
  expect_false(anyNA(out))
})

test_that("mixed CCC export ignores missing consensus semantic labels", {
  df <- data.frame(
    sender = c("A", "A"),
    receiver = c("B", "B"),
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    interaction_name = c("L1_R1", "L2_R2"),
    score = c(0.9, 0.8),
    pvalue = c(0.1, 0.2),
    method = c("LIANA", "SpatialCellChat"),
    pvalue_type = c("specificity_rank_not_pvalue", NA_character_)
  )

  expect_no_error(
    out <- getFromNamespace("ccc_long_to_liana", "scop")(
      df,
      aggregate = TRUE,
      sample_col = "method"
    )
  )
  expect_equal(nrow(out), 2)
  expect_false("aggregate_rank" %in% colnames(out))
})

test_that("unified retrieval preserves backend method labels", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  long <- data.frame(
    sender = c("A", "A"),
    receiver = c("B", "B"),
    ligand = c("L1", "L1"),
    receptor = c("R1", "R1"),
    score = c(1, 0.5),
    pvalue = c(0.01, 0.02),
    method = c("CellChat", "LIANA")
  )
  srt@tools$CCC <- list(long_table = long, primary_table = long)
  expect_equal(
    getFromNamespace("ccc_semantic_long_table", "scop")(
      srt@tools$CCC$long_table,
      method = NULL
    )$method,
    c("CellChat", "LIANA")
  )
})

test_that("CellChat cached rows honor the requested threshold", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools$CellChat <- list(
    primary_table = data.frame(
      sender = c("A", "A"),
      receiver = c("B", "B"),
      ligand = c("L1", "L2"),
      receptor = c("R1", "R2"),
      score = c(1, 1),
      pvalue = c(0.01, 0.08)
    )
  )
  out <- getFromNamespace("ccc_bundle_long_table", "scop")(
    srt,
    method = "CellChat",
    thresh = 0.05
  )
  expect_equal(out$ligand, "L1")
  expect_true(out$significant)
})

test_that("dependent CellphoneDB evidence is disclosed before combination", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  long <- data.frame(
    sender = c("A", "A"),
    receiver = c("B", "B"),
    ligand = c("L1", "L1"),
    receptor = c("R1", "R1"),
    interaction_name = c("L1_R1", "L1_R1"),
    score = c(1, 0.8),
    pvalue = c(0.01, 0.02),
    method = c("CellphoneDB", "LIANA")
  )
  srt@tools$LIANA <- list(parameters = list(method = c("natmi", "cellphonedb")))
  srt@tools$CCC <- list(
    methods = c("CellphoneDB", "LIANA"),
    long_table = long,
    metadata = list()
  )

  expect_warning(
    getFromNamespace("ccc_prepare_combined_object", "scop")(
      srt,
      method = "CCC",
      combine_methods = "support"
    ),
    "not independent"
  )
})

test_that("CCC context filters are applied before cross-method combination", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools$CCC <- list(
    methods = c("CellChat", "LIANA"),
    long_table = data.frame(
      sender = "A",
      receiver = "B",
      ligand = "L1",
      receptor = "R1",
      score = c(1, 0.5),
      pvalue = c(0.01, 0.02),
      method = c("CellChat", "LIANA"),
      resource = c("Consensus", "Other")
    ),
    metadata = list()
  )
  filtered <- getFromNamespace("ccc_prepare_filtered_object", "scop")(
    srt,
    method = "CCC",
    resource = "Consensus"
  )
  combined <- getFromNamespace("ccc_prepare_combined_object", "scop")(
    filtered,
    method = "CCC",
    combine_methods = "support"
  )
  expect_equal(combined@tools$CCC$long_table$support_count, 1)
  expect_equal(combined@tools$CCC$long_table$resource, "Consensus")
})

test_that("MultiNicheNet model loading does not build unused weighted networks", {
  testthat::local_mocked_bindings(
    resolve_nichenetr_object = function(x, object_candidates, ...) {
      if (grepl("ligand_target", object_candidates[[1]])) {
        return(matrix(1, nrow = 1, ncol = 1))
      }
      data.frame(from = "L1", to = "R1")
    },
    get_namespace_fun = function(...) {
      stop("construct_weighted_networks must not be resolved")
    },
    .package = "scop"
  )
  out <- getFromNamespace("load_nichenetr_models", "scop")(
    species = "Mus_musculus",
    include_weighted = FALSE,
    verbose = FALSE
  )
  expect_null(out$weighted_networks)
})

test_that("RunCCC preflights extended method requirements", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("A", "B")

  expect_error(
    scop::RunCCC(
      srt,
      group.by = "celltype",
      methods = "Nichenetr",
      method_params = list(),
      verbose = FALSE
    ),
    "receiver"
  )
  expect_error(
    scop::RunCCC(
      srt,
      group.by = "celltype",
      methods = "Nichenetr",
      method_params = list(Nichenetr = list(receiver = "B")),
      verbose = FALSE
    ),
    "condition.by.*condition_oi.*condition_reference"
  )
  expect_error(
    scop::RunCCC(
      srt,
      group.by = "celltype",
      methods = "MultiNichenetr",
      method_params = list(MultiNichenetr = list(sample.by = "sample")),
      verbose = FALSE
    ),
    "condition.by"
  )
  expect_error(
    scop::RunCCC(
      srt,
      group.by = "celltype",
      methods = "SpatialCellChat",
      method_params = list(),
      verbose = FALSE
    ),
    "spatial image"
  )
  expect_error(
    scop::RunCCC(
      srt,
      group.by = "celltype",
      methods = "MDIC3",
      method_params = list(),
      verbose = FALSE
    ),
    "grn.*grn_method"
  )
})

test_that("RunCCC skip_failed records preflight failures and continues", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  counts <- make_ccc_identity_counts()
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- c("A", "B")

  testthat::local_mocked_bindings(
    RunCellChat = function(object, ...) {
      srt <- object
      srt@tools$CellChat <- list(
        primary_table = data.frame(
          sender = "A",
          receiver = "B",
          ligand = "L1",
          receptor = "R1",
          score = 1,
          pvalue = 0.01,
          method = "CellChat"
        )
      )
      srt
    },
    .package = "scop"
  )
  out <- suppressWarnings(scop::RunCCC(
    srt,
    group.by = "celltype",
    methods = c("CellChat", "Nichenetr"),
    skip_failed = TRUE,
    backend = "r",
    verbose = FALSE
  ))
  expect_equal(out@tools$RunCCC$status$status, c("completed", "failed"))
  expect_match(out@tools$RunCCC$status$message[2], "receiver")
})

test_that("RunCCC dispatches all four design-specific supported methods", {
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
  srt$celltype <- c("A", "B")
  srt$sample <- c("S1", "S2")
  srt$condition <- c("case", "control")
  srt$col <- c(1, 2)
  srt$row <- c(1, 2)

  seen <- list()
  mock_srt_method <- function(method) {
    function(object, group.by, backend = "r", verbose = TRUE, ...) {
      srt <- object
      seen[[method]] <<- list(
        group.by = group.by,
        backend = backend,
        args = list(...)
      )
      long <- data.frame(
        sender = "A",
        receiver = "B",
        ligand = paste0("L_", method),
        receptor = paste0("R_", method),
        interaction_name = paste0("L_R_", method),
        score = 1,
        pvalue = 0.01,
        method = method,
        stringsAsFactors = FALSE
      )
      bundle <- list(
        method = method,
        long_table = long,
        primary_table = long,
        pair_table = getFromNamespace("aggregate_ccc_long", "scop")(
          long,
          backend = "r"
        ),
        parameters = list(group.by = group.by)
      )
      if (identical(method, "SpatialCellChat")) {
        bundle <- getFromNamespace(
          "spatial_tag_coordinate_contract",
          "scop"
        )(bundle)
      }
      srt@tools[[method]] <- bundle
      srt
    }
  }
  mock_mdic3 <- function(object, group.by, verbose = TRUE, ...) {
    seen$MDIC3 <<- list(group.by = group.by, args = list(...))
    long <- data.frame(
      sender = "A",
      receiver = "B",
      ligand = "L_MDIC3",
      receptor = "R_MDIC3",
      interaction_name = "L_R_MDIC3",
      score = 1,
      pvalue = NA_real_,
      method = "MDIC3",
      stringsAsFactors = FALSE
    )
    object@tools$MDIC3 <- list(
      method = "MDIC3",
      long_table = long,
      primary_table = long,
      pair_table = getFromNamespace("aggregate_ccc_long", "scop")(
        long,
        backend = "r"
      ),
      parameters = list(group.by = group.by)
    )
    object
  }

  testthat::local_mocked_bindings(
    RunNichenetr = mock_srt_method("Nichenetr"),
    RunMultiNichenetr = mock_srt_method("MultiNichenetr"),
    RunSpatialCellChat = mock_srt_method("SpatialCellChat"),
    RunMDIC3 = mock_mdic3,
    .package = "scop"
  )

  out <- scop::RunCCC(
    srt,
    group.by = "celltype",
    methods = c("Nichenetr", "MultiNichenetr", "SpatialCellChat", "MDIC3"),
    method_params = list(
      Nichenetr = list(
        receiver = "B",
        condition.by = "condition",
        condition_oi = "case",
        condition_reference = "control"
      ),
      MultiNichenetr = list(
        sample.by = "sample",
        condition.by = "condition",
        condition_oi = "case",
        condition_reference = "control",
        receiver_celltypes = "B"
      ),
      SpatialCellChat = list(coord.cols = c("col", "row")),
      MDIC3 = list(grn_method = "correlation")
    ),
    backend = "r",
    verbose = FALSE
  )

  expect_equal(
    names(seen),
    c("Nichenetr", "MultiNichenetr", "SpatialCellChat", "MDIC3")
  )
  expect_false("backend" %in% names(seen$MDIC3$args))
  expect_equal(
    sort(unique(out@tools$CCC$long_table$method)),
    sort(c("Nichenetr", "MultiNichenetr", "SpatialCellChat", "MDIC3"))
  )
})

test_that("unified CCC support aggregation combines stored methods", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  long <- data.frame(
    sender = c("A", "A"),
    receiver = c("B", "B"),
    ligand = c("L1", "L1"),
    receptor = c("R1", "R1"),
    interaction_name = c("L1_R1", "L1_R1"),
    score = c(2, 0.8),
    pvalue = c(0.01, 0.02),
    method = c("CellphoneDB", "LIANA"),
    stringsAsFactors = FALSE
  )
  for (method in c("CellphoneDB", "LIANA")) {
    method_long <- long[long$method == method, , drop = FALSE]
    srt@tools[[method]] <- list(
      method = method,
      long_table = method_long,
      primary_table = method_long,
      parameters = list(group.by = "celltype")
    )
  }
  srt@tools$CCC <- list(
    method = "CCC",
    methods = c("CellphoneDB", "LIANA"),
    long_table = long,
    metadata = list()
  )

  support <- getFromNamespace("ccc_prepare_combined_object", "scop")(
    srt,
    method = "CCC",
    combine_methods = "support"
  )
  expect_equal(
    unique(support@tools$CCC$long_table$score_type),
    "method_support_count"
  )
})

test_that("CCC discovery and access adapt v1 long tables without rewriting objects", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  legacy <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L1",
    receptor = "R1",
    interaction_name = "L1_R1",
    score = 0.7,
    pvalue = 0.02,
    stringsAsFactors = FALSE
  )
  srt@tools$CellphoneDB <- list(
    method = "CellphoneDB",
    long_table = legacy,
    metadata = list()
  )

  before <- srt@tools$CellphoneDB$long_table
  adapted <- getFromNamespace("ccc_semantic_long_table", "scop")(
    srt@tools$CellphoneDB$long_table,
    method = "CellphoneDB"
  )
  expect_true(all(
    c(
      "method",
      "resource",
      "score_type",
      "score_direction",
      "priority_rank",
      "priority_score",
      "pvalue_type",
      "support_type",
      "producer",
      "backend_version"
    ) %in%
      colnames(adapted)
  ))
  expect_equal(adapted$method, "CellphoneDB")
  expect_identical(srt@tools$CellphoneDB$long_table, before)
})

test_that("stored CellChat primary tables enter unified results without re-extraction", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  primary <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L1",
    receptor = "R1",
    interaction_name = "L1_R1",
    score = 0.8,
    pvalue = 0.01,
    stringsAsFactors = FALSE
  )
  srt@tools$CellChat <- list(
    results = list(),
    primary_table = primary,
    long_table = primary,
    metadata = list()
  )

  unified <- getFromNamespace("ccc_build_unified_bundle", "scop")(
    srt,
    methods = "CellChat"
  )
  expect_equal(nrow(unified$long_table), 1L)
  expect_equal(unified$long_table$method, "CellChat")
  expect_equal(
    srt@tools$CellChat$primary_table$score,
    0.8
  )
})

test_that("LIANA result accessor preserves official consensus ranks", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  consensus <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L1",
    receptor = "R1",
    interaction_name = "L1_R1",
    magnitude_rank = 0.05,
    specificity_rank = 0.02,
    resource = "Consensus"
  )
  srt@tools$LIANA <- list(
    method = "LIANA",
    consensus_table = consensus,
    consensus_by_resource = list(Consensus = consensus),
    primary_table = consensus,
    long_table = consensus
  )

  expect_equal(
    srt@tools$LIANA$consensus_by_resource$Consensus$magnitude_rank,
    0.05
  )
})

test_that("native access never substitutes a raw result", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt@tools$CellphoneDB <- list(
    long_table = data.frame(
      sender = "A",
      receiver = "B",
      ligand = "L1",
      receptor = "R1",
      score = 1,
      pvalue = 0.01
    ),
    raw_result = list(not_native = TRUE)
  )

  expect_null(
    srt@tools$CellphoneDB$native_object %||%
      srt@tools$CellphoneDB$cellchat_object
  )
  expect_true(srt@tools$CellphoneDB$raw_result$not_native)

  srt@tools$MDIC3 <- list(
    mdic3_matrix = matrix(1, 1, 1),
    cellular_communication = matrix(2, 1, 1),
    cellular_communication_log = matrix(3, 1, 1),
    celltype_communication_raw = matrix(4, 1, 1),
    celltype_communication = matrix(5, 1, 1),
    long_table = data.frame(
      sender = "A",
      receiver = "B",
      ligand = "",
      receptor = "",
      score = 5,
      pvalue = 1
    )
  )
  expect_named(
    srt@tools$MDIC3[intersect(
      c(
        "mdic3_matrix",
        "cellular_communication",
        "cellular_communication_log",
        "celltype_communication_raw",
        "celltype_communication"
      ),
      names(srt@tools$MDIC3)
    )],
    c(
      "mdic3_matrix",
      "cellular_communication",
      "cellular_communication_log",
      "celltype_communication_raw",
      "celltype_communication"
    )
  )

  srt@tools$SpatialCellChat <- list(
    long_table = data.frame(
      sender = "A",
      receiver = "B",
      ligand = "L1",
      receptor = "R1",
      score = 0.5,
      pvalue = 0.01
    )
  )
  expect_equal(
    nrow(getFromNamespace("aggregate_ccc_long", "scop")(
      srt@tools$SpatialCellChat$long_table,
      backend = "r"
    )),
    1L
  )
})

test_that("unified resource and sample filters are exact and explicit", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  counts <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  rownames(counts) <- c("L1", "R1")
  colnames(counts) <- c("Cell1", "Cell2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  long <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = c("L1", "L2"),
    receptor = c("R1", "R2"),
    interaction_name = c("L1_R1", "L2_R2"),
    score = c(0.8, 0.6),
    pvalue = c(0.01, 0.02),
    method = "LIANA",
    resource = c("Consensus", "CellChatDB"),
    sample = c("S1", "S2")
  )
  srt@tools$LIANA <- list(long_table = long, primary_table = long)
  srt@tools$CCC <- list(
    methods = "LIANA",
    long_table = long,
    metadata = list()
  )

  filtered <- getFromNamespace("ccc_prepare_filtered_object", "scop")(
    srt,
    method = "LIANA",
    resource = "Consensus",
    sample = "S1"
  )
  expect_equal(nrow(filtered@tools$CCC$long_table), 1)
  expect_equal(filtered@tools$CCC$long_table$ligand, "L1")

  no_provenance <- srt
  no_provenance@tools$CCC$long_table$resource <- NA_character_
  expect_error(
    getFromNamespace("ccc_prepare_filtered_object", "scop")(
      no_provenance,
      method = "CCC",
      resource = "Consensus"
    ),
    "does not provide.*resource"
  )
})

test_that("CCC gene views retrieve stored targets and accept unified-only edges", {
  counts <- Matrix::sparseMatrix(
    i = rep(seq_len(4), 4),
    j = rep(seq_len(4), each = 4),
    x = 1,
    dimnames = list(c("L1", "R1", "G1", "G2"), paste0("Cell", seq_len(4)))
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  object$celltype <- c("Sender", "Sender", "Receiver", "Receiver")
  long <- data.frame(
    sender = "Sender",
    receiver = "Receiver",
    ligand = "L1",
    receptor = "R1",
    interaction_name = "L1_R1",
    score = 0.5,
    pvalue = 0.01,
    method = "Nichenetr"
  )
  object@tools$Nichenetr <- list(
    long_table = long,
    ligand_target_df = data.frame(
      ligand = c("L1", "L1"),
      target = c("G1", "G2"),
      weight = c(0.3, 0.8)
    ),
    parameters = list(group.by = "celltype")
  )
  original <- serialize(object, NULL)
  expected <- data.frame(
    panel = c("Ligand", "Receptor", "Target", "Target"),
    gene = c("L1", "R1", "G2", "G1")
  )
  expect_equal(
    CCCStatPlot(
      object,
      method = "Nichenetr",
      plot_type = "gene",
      return.data = TRUE
    ),
    expected
  )
  expect_identical(serialize(object, NULL), original)
  object@tools$Nichenetr <- NULL
  object@tools$CCC <- list(
    methods = "Nichenetr",
    long_table = long,
    metadata = list()
  )
  for (method in c("Nichenetr", "CCC")) {
    expect_equal(
      CCCStatPlot(
        object,
        method = method,
        plot_type = "gene",
        combine_methods = "support",
        return.data = TRUE
      ),
      expected[seq_len(2), , drop = FALSE]
    )
  }
})

test_that("CellphoneDB preserves keyed native selection and partner identities", {
  means <- data.frame(
    id_cp_interaction = c("I1", "I2", "I3"),
    interacting_pair = c("Cholesterol_byCEL_RORA", "L2_R2", "L3_R3"),
    gene_a = c("", "L2", "L3"),
    gene_b = c("RORA", "R2", "R3"),
    partner_a = c("complex:Cholesterol_byCEL", "simple:L2", "simple:L3"),
    check.names = FALSE
  )
  means[["A|B"]] <- c(.7, .4, 0)
  means[["B|A"]] <- c(.1, .2, .3)
  p <- means[c(2, 1, 3), c("id_cp_interaction", "B|A", "A|B")]
  p[["A|B"]] <- c(.02, .01, 1)
  retained <- p[c(2, 3, 1), ]
  retained[["A|B"]] <- c(.7, NA, NA)
  retained[["B|A"]] <- NA_real_
  tables <- list(means = means, pvalues = p, significant_means = retained)

  out <- cpdb_tables_to_long(tables)
  expect_equal(out$pvalue[1:3], c(.01, .02, 1))
  expect_equal(out$native_retained, c(TRUE, rep(FALSE, 5L)))
  expect_identical(out$ligand[1], "Cholesterol_byCEL")
  expect_identical(out$receptor[1], "RORA")
  expect_equal(
    ccc_mark_significance(out, .05)$significant,
    out$native_retained
  )
  expect_equal(sum(aggregate_ccc_long(out, backend = "r")$count), 1)
  exported <- ccc_long_to_liana(out, aggregate = FALSE)
  expect_true("Cholesterol_byCEL" %in% exported$ligand_complex)

  degs <- cpdb_tables_to_long(
    list(
      means = means,
      relevant_interactions = retained[1, c("id_cp_interaction", "A|B")]
    ),
    method = "degs_analysis"
  )
  expect_equal(degs$native_retained, c(TRUE, rep(FALSE, 5L)))
  expect_true(all(is.na(degs$pvalue)))
  detection <- cpdb_tables_to_long(
    list(means = means),
    method = "analysis"
  )
  expect_equal(sum(detection$native_retained), 5)
  expect_true(all(is.na(
    cpdb_tables_to_long(
      list(means = means, pvalues = p),
      method = "statistical_analysis"
    )$native_retained
  )))
})

test_that("cross-method support excludes native non-retained rows", {
  df <- data.frame(
    sender = "A",
    receiver = "B",
    ligand = "L",
    receptor = "R",
    method = c("CellChat", "CellphoneDB"),
    score = c(.5, 0),
    pvalue = c(.02, 1),
    native_retained = c(NA, FALSE)
  )
  out <- ccc_combine_methods(
    df,
    "support",
    methods = c("CellChat", "CellphoneDB", "LIANA")
  )
  expect_identical(out$support_methods, "CellChat")
  expect_equal(out$support_count, 1)
  expect_equal(out$support_fraction, 1 / 3)
})

test_that("MultiNicheNet links retain native target weights separately from activity", {
  native <- data.frame(
    ligand = "A2M",
    target = c("ACOT7", "FOS"),
    activity = .0282,
    ligand_target_weight = c(.00632, .0146),
    contrast = "A-B"
  )
  out <- extract_ligand_target_from_multinichenetr(
    list(ligand_activities_targets_DEgenes = list(ligand_activities = native))
  )
  expect_equal(out$weight, native$ligand_target_weight)
  expect_equal(out$activity, native$activity)
  out$weight <- out$activity
  plotted <- ccc_standardize_ligand_target_df(rbind(out, out))
  mat <- ccc_ligand_target_matrix(plotted, "A2M", native$target)
  expect_equal(as.numeric(mat), native$ligand_target_weight)

  context <- data.frame(
    method = "MultiNichenetr",
    group = c("Condition.A", "Condition.B"),
    contrast = c("Condition.A-Condition.B", "Condition.B-Condition.A")
  )
  expect_equal(
    ccc_filter_table_context(
      context,
      condition = "Condition A"
    )$contrast,
    "Condition.A-Condition.B"
  )
})

test_that("custom NicheNet uses corrected activity for selecting downstream links", {
  activity <- data.frame(
    test_ligand = c("INHBA", "LTBP1"),
    aupr_corrected = c(.0685, .0609),
    pearson = c(.122, .160)
  )
  prior <- data.frame(from = activity$test_ligand, to = c("R1", "R2"))
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    load_nichenetr_models = function(...) {
      list(lr_network = prior, ligand_target_matrix = matrix(1))
    },
    get_namespace_fun = function(pkg, nm) {
      switch(
        nm,
        get_expressed_genes = function(...) activity$test_ligand,
        predict_ligand_activities = function(...) activity,
        get_weighted_ligand_target_links = function(ligand, ...) {
          data.frame(ligand = ligand, target = "G1", weight = .5)
        }
      )
    },
    .package = "scop"
  )
  mat <- matrix(
    1L,
    5,
    4,
    dimnames = list(
      c("INHBA", "LTBP1", "R1", "R2", "G1"),
      paste0("cell", 1:4)
    )
  )
  obj <- Seurat::CreateSeuratObject(Matrix::Matrix(mat, sparse = TRUE))
  obj$group <- rep(c("A", "B"), each = 2)
  out <- RunNichenetr(
    obj,
    group.by = "group",
    receiver = "B",
    sender = "A",
    mode = "custom",
    geneset = "G1",
    background_expressed_genes = c("R1", "R2", "G1"),
    top_n_ligands = 1,
    backend = "r",
    verbose = FALSE
  )@tools$Nichenetr
  expect_identical(out$long_table$ligand, "INHBA")
  expect_equal(out$long_table$score, .0685)
  expect_identical(out$ligand_target_df$ligand, "INHBA")
})

test_that("explicit C++ CCC dispatch cannot start Python-only inference", {
  for (method in c("CellphoneDB", "COMMOT", "SpatialDM")) {
    expect_error(
      ccc_preflight_method(method, srt = NULL, backend = "cpp"),
      "requires Python.*cpp"
    )
  }
  expect_error(
    ccc_preflight_method(
      "MDIC3",
      srt = NULL,
      params = list(backend = "p"),
      backend = "cpp"
    ),
    "requires Python.*cpp"
  )
  expect_identical(
    ccc_run_method_args(
      "CellphoneDB",
      NULL,
      "group",
      "auto",
      FALSE,
      .05
    )$backend,
    "python"
  )
  expect_identical(
    ccc_run_method_args(
      "CellChat",
      NULL,
      "group",
      "auto",
      FALSE,
      .05
    )$backend,
    "cpp"
  )
  expect_error(
    RunCellphoneDB(object = NULL, backend = "cpp"),
    "no C\\+\\+ inference"
  )
  expect_error(
    RunCOMMOT(object = NULL, backend = "cpp"),
    "no C\\+\\+ inference"
  )
  expect_error(
    RunMDIC3.default(
      matrix(0, 1, 1),
      "a",
      backend = "cpp",
      grn_backend = "python"
    ),
    "cannot infer a GRN.*python"
  )
})

test_that("NicheNet sender expansion preserves ordered interactions and empty support", {
  prior <- data.frame(
    from = c("L2", "L1", "absent", "L2", "L1"),
    to = c("R1", "R2", "R3", "R4", "R2")
  )
  args <- list(
    raw_result = list(),
    ligand_activities = data.frame(
      test_ligand = c("L1", "L2"),
      aupr_corrected = c(0.5, 0.25)
    ),
    ligand_target_df = NULL,
    ligand_receptor_df = prior,
    sender_use = c("B", "A"),
    receiver = "C",
    mode = "custom",
    group.by = "group",
    condition.by = NULL,
    condition_oi = NULL,
    condition_reference = NULL,
    assay = "RNA",
    species = "Homo_sapiens"
  )
  support <- list(B = "L1", A = c("L2", "L1"))
  for (backend in c("r", "cpp")) {
    for (rows in list(seq_len(nrow(prior)), rev(seq_len(nrow(prior))))) {
      args$ligand_receptor_df <- prior[rows, , drop = FALSE]
      by_row <- lapply(prior$from[rows], function(ligand) {
        names(support)[vapply(support, function(x) ligand %in% x, logical(1))]
      })
      expanded <- rep.int(rows, lengths(by_row))
      out <- do.call(
        standardize_nichenetr_result,
        c(
          args,
          list(
            sender_ligand_support = support,
            backend = backend
          )
        )
      )
      expect_identical(out$long_table$sender, unlist(by_row, use.names = FALSE))
      expect_identical(out$long_table$ligand, prior$from[expanded])
      expect_identical(out$long_table$receptor, prior$to[expanded])
      expect_identical(
        rownames(out$long_table),
        as.character(seq_along(expanded))
      )
    }
    empty <- do.call(
      standardize_nichenetr_result,
      c(
        args,
        list(
          sender_ligand_support = list(B = character(), A = character()),
          backend = backend
        )
      )
    )
    expect_s3_class(empty$long_table, "data.frame")
    expect_identical(empty$long_table$sender, character())
    expect_identical(nrow(empty$pair_table), 0L)
  }
})

test_that("MultiNicheNet keeps native ranks and labels when selecting top rows", {
  prior <- data.frame(
    sender = "S",
    receiver = "R",
    ligand = c("L1", "L2", "L3", "L4"),
    receptor = "R1",
    score = c(1, NA_real_, 1, 0),
    prioritization_score = c(0.3, 0.9, 0.2, 1),
    group = factor(c("A", "B", "A", "B")),
    row.names = c("second", "unused", "first", "last")
  )
  for (dat in list(prior, tibble::as_tibble(prior))) {
    all <- standardize_multinichenetr_lr_table(dat)
    for (n in c(1L, 3L, 5L)) {
      index <- utils::head(order(all$score, decreasing = TRUE), n)
      expect_identical(
        standardize_multinichenetr_lr_table(dat, n),
        all[index, , drop = FALSE]
      )
    }
    expect_identical(standardize_multinichenetr_lr_table(dat, 0L), all)
  }
})

test_that("MultiNicheNet uses target-linked ligands only as a fallback", {
  counts <- Matrix::Matrix(
    matrix(
      1L,
      nrow = 5L,
      ncol = 4L,
      dimnames = list(c("L1", "L2", "R1", "G1", "G2"), paste0("Cell", 1:4))
    ),
    sparse = TRUE
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  object$celltype <- rep(c("Sender", "Receiver"), each = 2L)
  long <- data.frame(
    sender = "Sender",
    receiver = "Receiver",
    ligand = "L1",
    receptor = "R1",
    score = 0.8,
    interaction_name = "L1 - R1",
    method = "MultiNichenetr"
  )
  targets <- data.frame(
    ligand = c("L2", "L2"),
    target = c("G2", "G1"),
    weight = c(0.4, 0.7)
  )
  object@tools$MultiNichenetr <- list(
    long_table = long,
    ligand_target_df = targets,
    parameters = list(group.by = "celltype")
  )
  get_one <- function(object) {
    ccc_generic_feature_genes(object, method = "MultiNichenetr", top_n = 1L)
  }
  expect_equal(
    get_one(object),
    data.frame(
      panel = c("Ligand", "Receptor", "Target"),
      gene = c("L1", "R1", "G1")
    )
  )
  object@tools$MultiNichenetr$long_table <- long[0, , drop = FALSE]
  expect_equal(
    get_one(object),
    data.frame(panel = c("Target", "Ligand"), gene = c("G1", "L2"))
  )
})

test_that("CCC gene ranks preserve scalar and complex tokens with their weights", {
  for (genes in list(
    c("L2", "L1", "L2", NA_character_, "", "L1"),
    c("L2_L2", "L1", "L2_L3", NA_character_, "", "L1_")
  )) {
    weights <- c(0.2, 0.8, 0.9, 10, NA_real_, 0.1)
    tokens <- lapply(genes, ccc_split_gene_tokens)
    want <- stats::aggregate(
      weight ~ gene,
      data = data.frame(
        gene = unlist(tokens),
        weight = rep(weights, lengths(tokens))
      ),
      FUN = sum,
      na.rm = TRUE
    )
    expect_identical(
      ccc_rank_token_table(genes, weights),
      want[order(want$weight, decreasing = TRUE), , drop = FALSE]
    )
  }
})
test_that("priorities reuse complete columns and fill partial ranks against all finite scores", {
  rank_edges <- getFromNamespace("ccc_semantic_long_table", "scop")
  edges <- data.frame(
    method = c("A", "B", "A", "B", "A", "B", "A"),
    score = c(9, 2, 9, 4, 1, 2, Inf),
    score_direction = c(
      "higher_better",
      "lower_better",
      rep("higher_better", 5L)
    ),
    priority_rank = c(0.7, NA, NA, 0.8, NA, NA, Inf),
    priority_score = c(NA, 0.4, 0.2, NA, NA, NA, NA)
  )
  actual <- rank_edges(edges)
  expect_identical(
    actual$priority_rank,
    c(0.7, 0.5, 0.5, 0.8, 1, 0.5, NA_real_)
  )
  expect_identical(actual$priority_score, c(0.5, 0.4, 0.2, 0, 0, 0.5, NA_real_))
  expect_identical(rank_edges(actual), actual)

  complete <- transform(edges, priority_rank = 1L, priority_score = 0L)
  expect_identical(rank_edges(complete)$priority_rank, rep(1, nrow(edges)))
  expect_identical(rank_edges(complete)$priority_score, rep(0, nrow(edges)))
})
test_that("NicheNet sparse detection preserves expression, group order and random state", {
  withr::local_preserve_seed()
  for (assay_version in c("v3", "v5")) {
    withr::local_options(Seurat.object.assay.version = assay_version)
    set.seed(31L)
    features <- paste0("gene", c(6, 2, 4, 1, 5, 3))
    cells <- paste0("cell", seq_len(15L))
    x <- matrix(
      sample(0:3, 6L * length(cells), replace = TRUE),
      6L,
      dimnames = list(features, cells)
    )
    expr <- methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
    obj <- SeuratObject::CreateSeuratObject(expr)
    obj <- SeuratObject::SetAssayData(
      obj,
      assay = "RNA",
      layer = "data",
      new.data = expr
    )
    SeuratObject::Idents(obj) <- rep(c("B", "A", "C"), each = 5L)
    for (groups in list(
      list(C = "C", A = "A", B = "B"),
      list(pool = c("C", "A"))
    )) {
      for (pct in c(0, .2, .4, 1, 1.1)) {
        set.seed(72L)
        want <- lapply(groups, function(group) {
          keep <- SeuratObject::WhichCells(obj, idents = group)
          features[rowSums(x[, keep, drop = FALSE] > 0) / length(keep) >= pct]
        })
        seed <- .Random.seed
        set.seed(72L)
        expect_identical(
          nichenetr_expressed_genes(obj, groups, "RNA", pct),
          want
        )
        expect_identical(.Random.seed, seed)
      }
    }
  }
})

test_that("CellphoneDB checks the single-core progress interval before setup", {
  run <- function(...) RunCellphoneDB(NULL, "group", ...)
  expect_error(run(iterations = 50), "51 iterations")
  expect_error(run(iterations = 51), "Seurat")
  expect_error(run(iterations = 20, cores = 2), "Seurat")
  expect_error(run(iterations = 10, method = "analysis"), "Seurat")
  expect_error(run(iterations = 10.5), "positive integer")
  expect_error(run(cores = 0), "positive integer")
  expect_error(run(iterations = 2^32), "positive integer")
})
