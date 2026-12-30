test_that("LISI scaling matches scIB-style 0-1 bounds", {
  expect_equal(scale_ilisi(1, 4), 0)
  expect_equal(scale_ilisi(4, 4), 1)
  expect_equal(scale_ilisi(2.5, 4), 0.5)
  expect_equal(scale_clisi(1, 5), 1)
  expect_equal(scale_clisi(5, 5), 0)
  expect_equal(scale_asw_bio(1), 1)
  expect_equal(scale_asw_bio(-1), 0)
  expect_true(is.na(scale_ilisi(2, 1)))
})

test_that("format_integration_metrics adds iLISI and cLISI", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(
        1:12,
        nrow = 3,
        dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
      ),
      sparse = TRUE
    )
  )
  srt$tech <- c("A", "A", "B", "B")
  srt$celltype <- c("alpha", "beta", "alpha", "beta")
  raw <- data.frame(
    metric = c(
      "tech_LISI_mean",
      "celltype_LISI_mean",
      "batch_ASW_mixing",
      "celltype_ASW"
    ),
    value = c(1.8, 1.1, 0.4, 0.5),
    stringsAsFactors = FALSE
  )
  out <- format_integration_metrics(
    raw,
    srt,
    batch_col = "tech",
    celltype_col = "celltype",
    method = "Harmony"
  )
  expect_true(all(c("iLISI", "cLISI") %in% out$metric))
  expect_identical(unique(out$method), "Harmony")
  expect_equal(out$category[out$metric == "iLISI"], "batch")
  expect_equal(out$category[out$metric == "cLISI"], "bio")
  expect_equal(out$scaled[out$metric == "iLISI"], scale_ilisi(1.8, 2))
  expect_equal(out$scaled[out$metric == "cLISI"], scale_clisi(1.1, 2))
})

fake_integration_benchmark_srt <- function() {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(1:20, nrow = 2, dimnames = list(c("g1", "g2"), paste0("c", 1:10))),
      sparse = TRUE
    )
  )
  set.seed(1)
  srt$Uncorrected_tech_LISI <- stats::runif(10, 1.0, 1.4)
  srt$Harmony_tech_LISI <- stats::runif(10, 2.0, 2.8)
  srt$Uncorrected_celltype_LISI <- stats::runif(10, 1.0, 1.2)
  srt$Harmony_celltype_LISI <- stats::runif(10, 1.0, 1.3)
  srt@tools$IntegrationBenchmark <- list(
    summary = data.frame(
      method = c("Uncorrected", "Harmony"),
      bio = c(0.80, 0.82),
      batch = c(0.20, 0.70),
      overall = c(0.56, 0.77),
      status = "success",
      stringsAsFactors = FALSE
    ),
    metrics = data.frame(
      method = rep(c("Uncorrected", "Harmony"), each = 2),
      metric = rep(c("iLISI", "cLISI"), 2),
      category = rep(c("batch", "bio"), 2),
      value = c(1.2, 1.1, 2.4, 1.2),
      scaled = c(0.1, 0.9, 0.7, 0.85),
      direction = "higher",
      stringsAsFactors = FALSE
    ),
    runs = data.frame(
      method = c("Uncorrected", "Harmony"),
      status = "success",
      umap = NA_character_,
      stringsAsFactors = FALSE
    ),
    batch = "tech",
    celltype = "celltype"
  )
  srt
}

test_that("parse_lisi_feature splits method and label", {
  expect_equal(parse_lisi_feature("Harmony_tech_LISI")$method, "Harmony")
  expect_equal(parse_lisi_feature("Harmony_tech_LISI")$label, "tech")
  expect_equal(
    parse_lisi_feature("Uncorrected_celltype_LISI")$method,
    "Uncorrected"
  )
  expect_equal(
    parse_lisi_feature("Uncorrected_celltype_LISI")$label,
    "celltype"
  )
  expect_null(parse_lisi_feature("not_lisi"))
})

test_that("silhouette estimates preserve singleton labels and return measured support", {
  labels <- factor(c(rep("a", 588), "singleton", rep("b", 511), rep("c", 12)))
  set.seed(729)
  previous <- .Random.seed
  ids <- silhouette_sample(labels, 800L, 11L)
  expect_identical(.Random.seed, previous)
  expect_length(unique(ids), 800L)
  expect_true(589L %in% ids)
  expect_setequal(as.character(labels[ids]), levels(labels))
  expect_identical(ids, silhouette_sample(labels, 800L, 11L))
  for (counts in list(
    c(13, 15, 16, 200),
    rep(2, 8),
    rep(1, 50),
    c(1, 1, 1, 10)
  )) {
    groups <- factor(rep(seq_along(counts), counts))
    chosen <- silhouette_sample(groups, 10L, 3L)
    expect_length(unique(chosen), 10L)
    expect_true(all(chosen %in% seq_along(groups)))
    if (length(counts) < 10L) {
      expect_setequal(as.character(groups[chosen]), levels(groups))
    }
  }
  points <- matrix(rnorm(length(labels) * 3L), ncol = 3L)
  selected <- cluster::silhouette(
    as.integer(labels[ids]),
    stats::dist(points[ids, ])
  )
  estimate <- metric_silhouette(points, labels)
  expect_equal(estimate$value, mean(selected[, "sil_width"]), tolerance = 1e-14)
  expect_equal(estimate$n_evaluated, 800L)
  other <- factor(c("x", "x", NA, "y", "y"))
  expect_equal(metric_silhouette(points[1:5, ], other)$n_evaluated, 4L)
  expect_identical(
    metric_silhouette(points[1:5, ], letters[1:5])$n_evaluated,
    0L
  )
})

test_that("integration reports distinguish full inputs from sampled components", {
  set.seed(13)
  n <- 841L
  meta <- data.frame(
    batch = rep_len(c("one", "two", "three"), n),
    label = c(rep_len(c("A", "B"), n - 1L), "C"),
    row.names = paste0("id", seq_len(n))
  )
  x <- matrix(
    rnorm(n * 4L),
    nrow = n,
    dimnames = list(rownames(meta), paste0("X_", 1:4))
  )
  fit <- EvaluateBenchmark(
    list(test = x),
    "integration",
    metadata = meta,
    batch = "batch",
    celltype = "label",
    k_graph = 5L,
    perplexity = 5
  )
  mt <- as.data.frame(fit, what = "metrics")
  counts <- stats::setNames(mt$n_evaluated, mt$metric)
  expect_equal(
    unname(counts[c("batch_ASW_mixing", "celltype_ASW")]),
    c(800, 800)
  )
  expect_equal(unname(counts[c("iLISI", "cLISI")]), c(n, n))
  expect_true(all(is.na(counts[c("overall", "batch", "bio")])))
  asw <- mt[mt$metric == "celltype_ASW", ]
  expect_equal(asw$value, (1 + asw$raw_value) / 2)
  expect_equal(fit$provenance$evaluation_policy$silhouette$max_cells, 800L)
  expect_equal(
    EvaluateBenchmark(fit)$metrics$n_evaluated,
    fit$metrics$n_evaluated
  )
})

test_that("retaining integration output carries linked assays without unrelated inputs", {
  original <- fake_integration_benchmark_srt()
  obj <- original
  cells <- colnames(obj)
  mat <- matrix(seq_len(20), nrow = 2, dimnames = list(c("g1", "g2"), cells))
  obj[["corrected"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(mat, sparse = TRUE)
  )
  obj[["unrelated"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(mat, sparse = TRUE)
  )
  emb <- t(mat)
  colnames(emb) <- c("adj_1", "adj_2")
  obj[["Harmony"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    assay = "corrected",
    key = "adj_"
  )
  obj@tools$Integration_Harmony <- list(
    outputs = list(reductions = "Harmony", assays = "corrected")
  )
  opts <- list(method = "Harmony", base_assays = "RNA", keep_object = TRUE)
  extracted <- benchmark_extract_task_output(obj, "integration", opts)
  expect_identical(names(extracted$assays), "corrected")
  expect_silent(
    merged <- benchmark_merge_integration_outputs(original, extracted)
  )
  expect_identical(SeuratObject::DefaultAssay(merged[["Harmony"]]), "corrected")
  expect_identical(merged[["corrected"]], obj[["corrected"]])
  expect_true(methods::validObject(merged))
  opts$keep_object <- FALSE
  expect_null(benchmark_extract_task_output(obj, "integration", opts)$assays)
  opts$keep_object <- TRUE
  obj@tools$Integration_Harmony <- NULL
  expect_identical(
    names(benchmark_extract_task_output(obj, "integration", opts)$assays),
    "corrected"
  )
})

test_that("repeat integration replaces derived assays and detects changed values", {
  original <- fake_integration_benchmark_srt()
  cells <- colnames(original)
  matrix <- matrix(seq_len(30) / 5, 3, dimnames = list(c("a", "b", "c"), cells))
  target <- original
  target[["corrected"]] <- SeuratObject::CreateAssayObject(data = matrix)
  target[["unrelated"]] <- SeuratObject::CreateAssayObject(counts = matrix)
  incoming <- original
  incoming[["corrected"]] <- SeuratObject::CreateAssayObject(
    data = matrix[1:2, ]
  )
  x <- srt_append_slots(
    target,
    incoming,
    "assays",
    "corrected",
    TRUE,
    FALSE,
    replace_assays = "corrected"
  )
  expect_identical(x[["corrected"]], incoming[["corrected"]])
  expect_identical(x[["unrelated"]], target[["unrelated"]])
  expect_identical(x[["RNA"]], original[["RNA"]])
  expect_identical(colnames(x), cells)
  expect_true(methods::validObject(x))
  outputs <- list(assays = "corrected")
  receipt <- list(
    outputs = outputs,
    provenance = list(assay_hash = integration_assay_hash(x, "corrected"))
  )
  expect_identical(result_reference_problem(x, receipt, "integration"), "")
  SeuratObject::LayerData(x[["corrected"]], layer = "data") <- matrix[1:2, ] + 2
  expect_match(
    result_reference_problem(x, receipt, "integration"),
    "assay values"
  )
  receipt$provenance$assay_hash <- NULL
  expect_identical(result_reference_problem(x, receipt, "integration"), "")
})
