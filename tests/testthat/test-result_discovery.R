result_discovery_object <- function() {
  withr::local_seed(7)
  counts <- matrix(
    rpois(1200, 8),
    40,
    dimnames = list(paste0("G", 1:40), paste0("C", 1:30))
  )
  counts[1:15, 1:15] <- counts[1:15, 1:15] + 10L
  counts[16:30, 16:30] <- counts[16:30, 16:30] + 10L
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt$celltype <- rep(c("T1", "T2"), each = 15)
  Seurat::NormalizeData(srt, verbose = FALSE)
}

test_that("an annotation result has one identity across task, method, key and round trips", {
  x <- result_discovery_object()
  y <- suppressMessages(RunCellAnnotation(
    x,
    "knn",
    x,
    "celltype",
    features = rownames(x),
    tool_name = "my_labels",
    verbose = FALSE
  ))
  header <- ListResults(y, "cell_annotation")
  expect_identical(header$key, "my_labels")
  expect_true(header$valid)
  for (tk in c("grn", "ccc", "deconvolution", "spatial_domain", "benchmark")) {
    expect_error(GetResult(y, task = tk, tool_name = "my_labels"), "conflicts")
  }
  expect_error(
    GetResult(y, method = "SingleR", tool_name = "my_labels"),
    "conflicts"
  )
  expect_error(
    GetResult(y, task = "annotation", method = "knn", tool_name = "MY_LABELS"),
    "conflicts"
  )
  original <- GetResult(y, "annotation", "knn", "my_labels")
  expect_identical(original, y@tools$my_labels)
  expect_identical(original$score_type, "similarity")
  expect_identical(names(original$assigned), colnames(y))
  expect_identical(original$outputs$label, "annotation_label")
  expect_false(any(c("srt_query", "srt_ref") %in% names(original$parameters)))
  restored <- unserialize(serialize(y, NULL))
  expect_identical(GetResult(restored, tool_name = "my_labels"), original)
  reordered <- y[, rev(colnames(y))]
  expect_identical(GetResult(reordered, tool_name = "my_labels"), original)
  modified <- y
  modified$annotation_score <- -1
  expect_false(ListResults(modified, "annotation")$valid)
  expect_error(
    GetResult(modified, tool_name = "my_labels"),
    "Incomplete result"
  )
  y$annotation_label <- NULL
  expect_error(GetResult(y, tool_name = "my_labels"), "Missing annotation")
})

test_that("KNN chooses only its current score and leaves unrelated old output intact", {
  x <- result_discovery_object()
  run <- function(q, collapse, metric = "cosine") {
    suppressMessages(RunCellAnnotation(
      q,
      "KNNPredict",
      x,
      "celltype",
      features = rownames(q),
      ref_collapsing = collapse,
      k = 25L,
      distance_metric = metric,
      verbose = FALSE
    ))
  }
  first <- run(x, FALSE)
  again <- run(first, TRUE)
  clean <- run(x, TRUE)
  expect_identical(GetResult(first, "annotation")$score_type, "probability")
  expect_identical(
    GetResult(again, "annotation")$native_score_col,
    "KNNPredict_simil"
  )
  expect_identical(GetResult(again, "annotation")$score_type, "similarity")
  expect_identical(again$KNNPredict_prob, first$KNNPredict_prob)
  expect_identical(again$annotation_score, clean$annotation_score)
  expect_identical(again$annotation_label, clean$annotation_label)
  expect_false(isTRUE(all.equal(
    again$annotation_score,
    first$annotation_score
  )))
  distance <- run(again, TRUE, "euclidean")
  expect_identical(GetResult(distance, "annotation")$score_type, "distance")
  expect_identical(distance$annotation_score, distance$KNNPredict_dist)
  expect_error(
    RunCellAnnotation(
      x,
      "knn",
      x,
      "celltype",
      label_col = "x",
      score_col = "x"
    ),
    "distinct"
  )
})

test_that("methods with a common label remain ambiguous until the exact key is given", {
  q <- result_discovery_object()
  network <- structure(
    list(schema_version = "1.0", method = "scenic", groups = list()),
    class = "GRNResult"
  )
  q@tools$regulons <- network
  q@tools$SCENIC <- list(source = "specialized")
  q@tools$SCENICPlus <- list(source = "multiome")
  expect_error(GetResult(q, "grn", "scenic"), "regulons.*SCENIC")
  expect_identical(GetResult(q, "grn", "SCENIC", "regulons"), network)
  expect_identical(
    grn_plot_resolve_method(q, "SCENIC", "regulons")$method,
    "GRN"
  )
  expect_identical(
    grn_plot_resolve_method(q, "SCENIC", "SCENIC")$method,
    "SCENIC"
  )
  expect_identical(GetResult(q, "grn", "SCENIC+"), q@tools$SCENICPlus)
  expect_error(GetResult(q, "grn", "SCENIC+", "SCENIC"), "conflicts")
  expect_identical(GetResult(network, "grn", "SCENIC"), network)
  expect_error(GetResult(network, "grn", "SCENIC+"), "No stored GRN")
  se <- SummarizedExperiment::SummarizedExperiment()
  S4Vectors::metadata(se)$net <- network
  expect_identical(GetResult(se, "grn", "scenic", "net"), network)
  ccc <- list(
    method = "CellChat",
    long_table = data.frame(sender = "A", receiver = "B")
  )
  expect_identical(GetResult(ccc, "ccc", "cellchat"), ccc)
  q@tools$CellChat <- ccc
  q@tools$RunCCC <- list(
    failed_methods = "CellChat",
    completed_methods = character()
  )
  expect_error(GetResult(q, "ccc", "cellchat"), "latest RunCCC attempt failed")
})

test_that("assay, graph, reduction and paired data locations survive only while valid", {
  x <- result_discovery_object()
  x[["act"]] <- SeuratObject::CreateAssayObject(
    counts = SeuratObject::LayerData(x, layer = "counts")
  )
  SeuratObject::Misc(x[["act"]], "scop_gene_activity") <- list(
    source_assay = "RNA",
    genes = rownames(x),
    cells = colnames(x)
  )
  expect_identical(GetResult(x, "assay", "RNA"), x[["RNA"]])
  expect_identical(
    GetResult(x, "atac", "GeneActivity", assay = "act"),
    x[["act"]]
  )
  expect_identical(
    GetResult(
      x,
      "atac",
      "GeneActivity",
      assay = "act",
      what = "provenance"
    )$source_assay,
    "RNA"
  )
  expect_error(
    GetResult(x, "atac", "GeneActivity", assay = "RNA"),
    "No matching"
  )
  emb <- matrix(seq_len(60), 30, dimnames = list(colnames(x), c("T_1", "T_2")))
  x[["proj"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    assay = "RNA",
    key = "T_"
  )
  expect_identical(GetResult(x, "reduction", "proj"), x[["proj"]])
  graph <- Matrix::sparseMatrix(
    i = 1:30,
    j = 1:30,
    x = 1,
    dimnames = list(colnames(x), colnames(x))
  )
  x[["net"]] <- SeuratObject::as.Graph(graph)
  expect_identical(GetResult(x, "graph", "net"), x[["net"]])
  x@tools$fit <- list(
    task = "integration",
    method = "Uncorrected",
    outputs = list(reductions = "proj", graphs = "net")
  )
  expect_identical(GetResult(x, "integration", "Uncorrected"), x@tools$fit)
  x[["proj"]] <- NULL
  expect_error(GetResult(x, "integration", "Uncorrected"), "Missing reductions")
  expect_warning(
    SeuratObject::Misc(x[["act"]], "scop_gene_activity") <- list(
      source_assay = "missing"
    ),
    "Overwriting"
  )
  expect_error(GetResult(x, "atac", "GeneActivity"), "Missing source")
  SeuratObject::Misc(x, "scop_multiome_input") <- list(
    peak_assay = "act",
    expression_assay = "RNA",
    cells = c(colnames(x), "absent")
  )
  expect_error(GetResult(x, "multiome", "PairedInput"), "cell identities")
})

test_that("custom keys preserve a native CNV method and spatial labels", {
  q <- result_discovery_object()
  q@tools$myCNV <- list(
    task = "cnv",
    active_method = "copykat",
    methods = list(copykat = list(type = "A"), infercnv = list(type = "B"))
  )
  expect_identical(GetResult(q, "cnv", "copykat", "myCNV")$type, "A")
  expect_identical(GetResult(q, "cnv", "infercnv", "myCNV")$type, "B")
  expect_error(GetResult(q, "cnv", tool_name = "myCNV"), "Multiple")
  q@tools$my_domain <- list(
    result_index = list(method = "SmoothClust", cluster_colname = "domain")
  )
  expect_error(GetResult(q, "spatial_domain", "smoothclust"), "Missing spatial")
  q$domain <- q$celltype
  expect_identical(GetResult(q, "spatial", "smoothclust"), q@tools$my_domain)
})

test_that("native annotation keys, score semantics and input columns survive repeat fits", {
  skip_if_not_installed("RANN")
  x <- result_discovery_object()
  q <- x[, seq_len(8)]
  q$query_group <- "preserved"
  ref <- x[, 9:30]
  run <- function(object, key, engine, k = 1L, ...) {
    suppressMessages(RunCellAnnotation(
      object,
      "knn",
      ref,
      "celltype",
      features = rownames(object),
      nn_method = engine,
      ref_collapsing = FALSE,
      k = k,
      score_col = paste0(key, "_score"),
      label_col = paste0(key, "_label"),
      tool_name = key,
      verbose = FALSE,
      ...
    ))
  }
  first <- run(q, "first", "raw", k = 3L)
  second <- run(first, "second", "rann")
  expected <- run(q, "second", "raw")
  expect_equal(second$second_score, expected$second_score, tolerance = 1e-6)
  expect_equal(second$second_label, expected$second_label)
  expect_identical(second$first_score, first$first_score)
  expect_null(
    GetResult(second, "annotation", tool_name = "first")$outputs$native_tool
  )
  expect_identical(
    GetResult(
      second,
      "annotation",
      tool_name = "KNNPredict_classification"
    )$outputs$score_type,
    "similarity"
  )
  expect_identical(
    run(second, "again", "raw", k = 3L)$again_score,
    first$first_score
  )
  expect_identical(
    run(q, "grouped", "raw", query_group = "celltype")$query_group,
    q$query_group
  )
  bad <- second
  bad@tools$KNNPredict_classification <- list(task = "ccc")
  expect_error(
    GetResult(bad, "annotation", tool_name = "second"),
    "Native annotation result has changed"
  )
  expect_error(run(bad, "other", "raw"), "already occupied")
  q$my_score <- 42
  expect_error(run(q, "my", "raw"), "unrelated")
  q$KNNPredict_simil <- 12
  expect_error(run(q, "other", "raw"), "unrelated")
  expect_identical(
    result_parameters(list(auth = list(api_key = "hidden")))$auth$api_key,
    "<redacted>"
  )
})

test_that("declared tasks, fitted samples and computed layers take priority over key names", {
  x <- result_discovery_object()
  x@tools$BayesSpace <- list(
    task = "ccc",
    method = "LIANA",
    long_table = data.frame(sender = "A", receiver = "B")
  )
  x@tools$CellChat <- list(
    task = "deconvolution",
    method = "CARD",
    proportions = matrix(1, 30, 1, dimnames = list(colnames(x), "T")),
    parameters = list()
  )
  x@tools$unrelated <- list(weights = 1:3, parameters = list())
  expect_identical(ListResults(x, "deconvolution")$key, "CellChat")
  expect_identical(ListResults(x, "ccc")$key, "BayesSpace")
  expect_error(GetResult(x, "ccc", tool_name = "CellChat"), "conflicts")
  expect_error(
    GetResult(x, "spatial_domain", tool_name = "BayesSpace"),
    "conflicts"
  )
  expect_identical(GetResult(x, "assay", "RNA", assay = "RNA"), x[["RNA"]])
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      counts = matrix(1, 2, 2, dimnames = list(c("G1", "G2"), c("s1", "s2")))
    )
  )
  S4Vectors::metadata(se)$fit <- list(
    task = "deconvolution",
    active_method = "CIBERSORT",
    results = data.frame(sample = colnames(se))
  )
  expect_true(ListResults(se)$valid)
  expect_error(GetResult(se[, 1], "deconvolution"), "sample identities")
  S4Vectors::metadata(se)$fit$status <- "failed"
  expect_error(GetResult(se, "deconvolution"), "fit failed")
  net <- RunGRN(
    x[1:8, ],
    methods = "PPCOR",
    tool_name = "mine",
    verbose = FALSE
  )
  expect_true(ListResults(net, "grn")$valid)
  net@tools$mine$groups[[1]]$native <- NULL
  expect_error(GetResult(net, "grn", "PPCOR", "mine"), "Incomplete result")
})

test_that("native components are checked before returning an analysis description", {
  x <- result_discovery_object()
  emb <- matrix(seq_len(60), 30, dimnames = list(colnames(x), c("T_1", "T_2")))
  x[["proj"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    assay = "RNA",
    key = "T_"
  )
  out <- list(reductions = "proj")
  x@tools$fit <- list(
    task = "integration",
    method = "Uncorrected",
    outputs = out,
    provenance = list(output_hash = integration_output_hash(x, out))
  )
  x@reductions$proj@cell.embeddings[1, 1] <- -1
  expect_error(GetResult(x, "integration"), "values have changed")
  x@tools$fit$outputs$neighbors <- "WNN"
  expect_error(GetResult(x, "integration"), "Missing neighbors")
  SeuratObject::Misc(x[["RNA"]], "scop_atac_motifs") <- list(
    peaks = rownames(x),
    motifs = "m"
  )
  SeuratObject::Misc(x[["RNA"]], "scop_footprints") <- list(m = list())
  expect_error(GetResult(x, "atac", "Motifs"), "native motif")
  expect_error(GetResult(x, "atac", "Footprint"), "native footprint")
  SeuratObject::Misc(x, "scop_multiome_input") <- list(
    peak_assay = "RNA",
    expression_assay = "RNA",
    cells = colnames(x)
  )
  expect_error(GetResult(x, "multiome", assay = "RNA"), "distinct paired")
})

test_that("a failed CCC fit stays invalid until its own successful replacement", {
  x <- result_discovery_object()[1:8, ]
  y <- RunCCC(
    x,
    group.by = "celltype",
    methods = "MDIC3",
    method_params = list(MDIC3 = list(grn_method = "correlation")),
    backend = "cpp",
    verbose = FALSE
  )
  expect_identical(GetResult(y, "ccc", "MDIC3"), y@tools$MDIC3)
  fail <- function(x, method) {
    suppressWarnings(RunCCC(
      x,
      group.by = "celltype",
      methods = method,
      method_params = stats::setNames(
        list(list(invalid_parameter = 1)),
        method
      ),
      skip_failed = TRUE,
      verbose = FALSE
    ))
  }
  bad <- fail(y, "MDIC3")
  expect_error(GetResult(bad, "ccc", "MDIC3"), "latest RunCCC")
  other <- fail(bad, "Nichenetr")
  expect_error(GetResult(other, "ccc", "MDIC3"), "latest RunCCC")
  ok <- RunMDIC3(
    other,
    group.by = "celltype",
    grn_method = "correlation",
    verbose = FALSE
  )
  expect_identical(GetResult(ok, "ccc", "MDIC3"), ok@tools$MDIC3)
})

test_that("SciBet references and KNN probability declarations require their own payloads", {
  x <- result_discovery_object()
  q <- x[, 1:5]
  ref <- x[, 6:30]
  run <- function(q, key) {
    RunCellAnnotation(
      q,
      "SciBet",
      ref,
      "celltype",
      prefix = key,
      tool_name = key,
      label_col = paste0(key, "_std_label"),
      score_col = paste0(key, "_std_score"),
      nfeatures = 15,
      store_probabilities = TRUE,
      verbose = FALSE
    )
  }
  one <- run(q, "one")
  expect_true(ListResults(one, "annotation")$valid)
  expect_identical(
    GetResult(one, "annotation", "SciBet", "SciBet")$classes,
    one@tools$SciBet$classes
  )
  ref$celltype <- ifelse(ref$celltype == "T1", "X", "Y")
  two <- run(one, "two")
  expect_null(
    GetResult(two, "annotation", tool_name = "one")$outputs$native_tool
  )
  expect_identical(two$one_std_label, one$one_std_label)
  expect_setequal(
    GetResult(two, "annotation", tool_name = "SciBet")$classes,
    c("X", "Y")
  )
  two@tools$SciBet$model <- NULL
  expect_error(
    GetResult(two, "annotation", tool_name = "two"),
    "Native annotation"
  )
  q$one_score <- 999
  expect_error(run(q, "one"), "unrelated")
  q@tools$SciBet <- list(task = "grn")
  expect_error(run(q, "one"), "occupied")
  z <- suppressMessages(RunCellAnnotation(
    q,
    "knn",
    ref,
    "celltype",
    ref_collapsing = FALSE,
    k = 3L,
    features = rownames(q),
    verbose = FALSE
  ))
  z@tools$KNNPredict_classification$match_prob <- NULL
  expect_error(
    GetResult(z, "annotation", tool_name = "KNNPredict_classification"),
    "probabilities"
  )
  expect_error(GetResult(z, "annotation"), "Native annotation")
})

test_that("standalone communication and incomplete native tables follow the domain accessor", {
  x <- result_discovery_object()
  bundle <- spatialdm_bundle(
    list(
      cells = colnames(x),
      expression = SeuratObject::LayerData(x, layer = "counts")
    ),
    list(
      global = data.frame(selected = TRUE),
      local = list(selected_spots = FALSE),
      weights = list(),
      manifest = list()
    ),
    list(species = "human"),
    "example"
  )
  expect_identical(GetResult(bundle, "ccc", "SpatialDM"), bundle$global)
  expect_identical(
    GetResult(bundle, "ccc", "SpatialDM", type = "local"),
    bundle$local
  )
  x@tools$CellChat <- x@tools$BayesSpace <- x@tools$CARD <- list(other = 999)
  expect_false(any(ListResults(x)$valid))
  x@tools$CARD <- list(
    task = "deconvolution",
    method = "CARD",
    parameters = list()
  )
  expect_error(GetResult(x, "deconvolution"), "composition matrix")
  x <- RunGRN(x[1:8, ], methods = "PPCOR", tool_name = "mine", verbose = FALSE)
  x@tools$mine$groups[[1]]$native$edges$weight <- NULL
  expect_error(GetResult(x, "grn"), "mapped GRN columns")
})

test_that("appending a successful SpatialDM result clears a failed attempt", {
  x <- result_discovery_object()
  x$col <- seq_len(ncol(x))
  x$row <- rev(x$col)
  input <- list(
    cells = colnames(x),
    expression = SeuratObject::LayerData(x, layer = "counts")
  )
  backend <- list(
    global = data.frame(selected = TRUE, id = "old"),
    local = list(selected_spots = FALSE),
    weights = list(),
    manifest = list()
  )
  x@tools$SpatialDM <- spatialdm_bundle(
    input,
    backend,
    list(species = "human"),
    "old"
  )
  failed <- suppressWarnings(RunCCC(
    x,
    methods = "SpatialDM",
    backend = "cpp",
    skip_failed = TRUE,
    verbose = FALSE
  ))
  expect_error(GetResult(failed, "ccc", "SpatialDM"), "latest RunCCC")
  backend$global$id <- "new"
  testthat::local_mocked_bindings(
    spatialdm_input = function(...) input,
    spatialdm_execute = function(...) backend,
    .package = "scop"
  )
  direct <- RunSpatialDM(failed, l = 1, result.name = "new", verbose = FALSE)
  unified <- RunCCC(
    failed,
    methods = "SpatialDM",
    method_params = list(
      SpatialDM = list(l = 1, coord.cols = c("col", "row"), result.name = "new")
    ),
    verbose = FALSE
  )
  for (fit in list(direct, unified)) {
    expect_true(ListResults(fit, tool_name = "SpatialDM")$valid)
    expect_identical(
      GetResult(fit, "ccc", "SpatialDM", result.name = "new")$id,
      "new"
    )
    expect_identical(
      GetResult(fit, "ccc", "SpatialDM", result.name = "old")$id,
      "old"
    )
  }
})
