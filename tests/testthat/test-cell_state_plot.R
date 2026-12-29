local_edition(3)
skip_if_not_installed("patchwork")

cellstate_test_state <- function(plot) attr(plot, "grobs")$full$list$state

cellstate_fixture <- function() {
  counts <- matrix(
    c(
      2,
      0,
      0,
      0,
      4,
      0,
      0,
      0,
      2,
      2,
      0,
      0,
      0,
      1,
      0,
      2,
      1,
      3,
      1,
      1,
      1,
      1,
      1,
      1
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("M", 1:4), paste0("c", 1:6))
  )
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object <- SeuratObject::SetAssayData(
    object,
    layer = "data",
    new.data = Matrix::Matrix(counts, sparse = TRUE)
  )
  object$cluster <- rep(c("A", "B", "C"), each = 2)
  object$donor <- c("d1", "d2", "d1", "d2", "d1", "d1")
  object$score1 <- c(3, 1, NA, 0, 2, NA)
  object$score2 <- c(0, 1, NA, 2, 0, NA)
  gsea <- expand.grid(Groups = c("A", "B", "C"), ID = c("H_ONE", "H_TWO"))
  gsea$Database <- "H"
  gsea$NES <- c(1, -1, NA, 2, 0, -2)
  gsea$pvalue <- c(1, .05, NA, .01, 0, .5)
  gsea$p.adjust <- c(1, .1, NA, .02, 0, .8)
  list(object = object, counts = counts, gsea = gsea)
}

cellstate_fixture_plot <- function(fixture, ...) {
  CellStatePlot(
    fixture$object,
    group.by = "cluster",
    sample.by = "donor",
    features = c("M1", "M2", "M4"),
    program.scores = c(High = "score1", Low = "score2"),
    gsea = fixture$gsea,
    return_data = TRUE,
    ...
  )
}

test_that("CellStatePlot summaries agree with independent expectations", {
  f <- cellstate_fixture()
  f$object$score2 <- c(Inf, 1 + 5e-13, NA, 2, 0, NA)
  original <- f$object
  p <- cellstate_fixture_plot(f, class.by = "cluster")
  ordered <- match(c("A", "B", "C"), p$data$clusters$cluster)
  expect_identical(p$data$clusters$n_samples[ordered], c(2L, 2L, 1L))
  expect_identical(p$data$clusters$class[ordered], c("A", "B", "C"))
  m <- p$data$markers
  expect_equal(m$mean[m$feature == "M1"], c(1, 0, 2))
  expect_equal(m$mean_z[m$feature == "M1"], c(0, -1, 1) / sqrt(2 / 3))
  expect_equal(m$proportion[m$feature == "M1"], c(.5, 0, .5))
  expect_equal(m$mean_z[m$feature == "M4"], rep(0, 3))
  expect_equal(
    unname(p$data$program.assignment),
    c("High", "Ambiguous", "Unassigned", "Low", "High", "Unassigned")
  )
  expect_equal(
    as.numeric(tapply(p$data$programs$fraction, p$data$programs$cluster, sum)),
    rep(1, 3)
  )
  expect_equal(
    as.numeric(tapply(p$data$samples$fraction, p$data$samples$cluster, sum)),
    rep(1, 3)
  )
  c.samples <- subset(p$data$samples, cluster == "C")
  expect_equal(c.samples$fraction[as.character(c.samples$category) == "d1"], 1)
  expect_identical(f$object, original)
  expect_s3_class(p$plot, "ggplot")
  expect_gt(p$width_mm, 0)
  expect_gt(p$height_mm, 0)
})

test_that("stored RunGSEA, missing results and raw P values retain their meaning", {
  f <- cellstate_fixture()
  f$object@tools$GSEA_cluster_wilcox <- list(enrichment = f$gsea)
  p <- CellStatePlot(
    f$object,
    "cluster",
    "donor",
    "M1",
    program.by = "donor",
    return_data = TRUE
  )
  g <- p$data$pathways
  expect_equal(g$radius[g$p_value == 1 & !is.na(g$p_value)], 0)
  expect_equal(g$p_value[g$cluster == "B" & g$feature == "H_TWO"], 0)
  expect_equal(
    g$neg_log_p[g$cluster == "B" & g$feature == "H_TWO"],
    -log(1e-10)
  )
  expect_equal(
    g$status[g$cluster == "C" & g$feature == "H_ONE"],
    "NOT_EVALUABLE"
  )
  expect_equal(sum(is.na(g$neg_log_p)), 1)
})

test_that("cell-ID alignment and counts normalization are preserved", {
  f <- cellstate_fixture()
  a <- cellstate_fixture_plot(f)
  f$object <- f$object[, c(6, 2, 4, 1, 5, 3)]
  b <- cellstate_fixture_plot(f, tree = a$tree)
  expect_equal(a$data$markers, b$data$markers)
  expect_equal(a$data$samples, b$data$samples)
  expect_equal(a$data$programs, b$data$programs)
  expect_equal(
    a$data$program.assignment[sort(names(a$data$program.assignment))],
    b$data$program.assignment[sort(names(b$data$program.assignment))]
  )
  p <- CellStatePlot(
    f$object,
    "cluster",
    "donor",
    "M1",
    layer = "counts",
    input.scale = "counts",
    programs = list(One = "M1", Two = "M2"),
    min.program.genes = 1,
    gsea = f$gsea,
    tree = a$tree,
    return_data = TRUE
  )
  normalized <- log1p(sweep(f$counts, 2, colSums(f$counts) / 1e4, "/"))
  expected <- rowMeans(normalized["M1", c("c1", "c2"), drop = FALSE])
  expect_equal(
    p$data$markers$mean[p$data$markers$cluster == "A"],
    unname(expected)
  )
  expect_equal(sort(names(p$data$program.assignment)), colnames(f$counts))
  expect_equal(p$data$program.coverage$status, rep("EVALUABLE", 2))
  standardized <- normalized[c("M1", "M2"), ] -
    rowMeans(normalized[c("M1", "M2"), ])
  standardized <- standardized / sqrt(rowMeans(standardized^2))
  expected.assignment <- ifelse(
    standardized[1, ] > standardized[2, ],
    "One",
    "Two"
  )
  expect_equal(
    unname(p$data$program.assignment[colnames(f$counts)]),
    unname(expected.assignment)
  )
})

test_that("constant domains and zero-height trees preserve data setup without side effects", {
  f <- cellstate_fixture()
  tree <- stats::hclust(stats::dist(diag(3)))
  tree$labels <- c("A", "B", "C")
  tree$height[] <- 0
  directory <- withr::local_tempdir(pattern = "cell-state-construction-")
  withr::local_dir(directory)
  devices <- grDevices::dev.list()
  withr::local_seed(1)
  seed <- .Random.seed
  p <- CellStatePlot(
    f$object,
    "cluster",
    "donor",
    "M4",
    program.by = "donor",
    gsea = f$gsea,
    tree = tree,
    return_data = TRUE
  )
  expect_identical(grDevices::dev.list(), devices)
  expect_identical(.Random.seed, seed)
  expect_length(list.files(directory, all.files = TRUE, no.. = TRUE), 0)
  expect_gt(
    diff(cellstate_test_state(p$plot)$encoded$marker.radius(c(.4, .8))),
    0
  )
})

test_that("ambiguous annotation and duplicate enrichment fail clearly", {
  f <- cellstate_fixture()
  f$object$annotation <- c("One", "Two", "One", "One", "One", "One")
  expect_error(
    cellstate_fixture_plot(f, class.by = "annotation"),
    "Mixed annotations in cluster A; supply an explicit map.",
    fixed = TRUE
  )
  f$gsea <- rbind(f$gsea, f$gsea[1, ])
  expect_error(
    cellstate_fixture_plot(f),
    "Duplicate GSEA cluster/pathway rows; select one result per combination.",
    fixed = TRUE
  )
})

test_that("annotation maps take precedence over unused metadata columns", {
  f <- cellstate_fixture()
  map <- c(A = "One", B = "Two", C = "Three")
  p <- cellstate_fixture_plot(
    f,
    class.by = "old_class",
    subclass.by = "old_subclass",
    class.map = map,
    subclass.map = map
  )
  expect_equal(p$data$clusters$class, unname(map[p$data$clusters$cluster]))
  expect_equal(p$data$clusters$subclass, unname(map[p$data$clusters$cluster]))
  expect_error(
    cellstate_fixture_plot(f, class.by = "old_class"),
    "Missing metadata"
  )
  expect_error(
    cellstate_fixture_plot(f, class.map = map[-1]),
    "cover every cluster"
  )
})

test_that("markers preserve the computed high fractions", {
  f <- cellstate_fixture()
  counts <- rbind(
    M1 = c(rep(1, 18), 0, 0, rep(1, 19), 0, rep(1, 20)),
    M2 = rep(1, 60)
  )
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object <- SeuratObject::SetAssayData(
    object,
    layer = "data",
    new.data = Matrix::Matrix(counts, sparse = TRUE)
  )
  object$cluster <- rep(c("A", "B", "C"), each = 20)
  object$donor <- rep(c("d1", "d2"), 30)
  tree <- stats::hclust(stats::dist(diag(3)))
  tree$labels <- c("A", "B", "C")
  p <- CellStatePlot(
    object,
    "cluster",
    "donor",
    "M1",
    program.by = "donor",
    gsea = f$gsea,
    tree = tree,
    return_data = TRUE
  )
  expect_equal(p$data$markers$proportion, c(.9, .95, 1))
})

test_that("AnnData objects work with either reticulate conversion mode", {
  skip_if_not_installed("reticulate")
  if (!reticulate::py_available(initialize = FALSE)) {
    skip("Requires an existing initialized Python environment")
  }
  if (
    !reticulate::py_module_available("anndata") ||
      !reticulate::py_module_available("scipy.sparse")
  ) {
    skip("Existing Python environment needs anndata and scipy")
  }
  f <- cellstate_fixture()
  expected <- cellstate_fixture_plot(f)
  scipy <- reticulate::import("scipy.sparse", convert = FALSE)
  for (convert in c(TRUE, FALSE)) {
    ad <- reticulate::import("anndata", convert = convert)
    for (sparse in c(FALSE, TRUE)) {
      x <- t(f$counts)
      if (sparse) {
        x <- scipy$csr_matrix(x)
      }
      object <- ad$AnnData(
        X = x,
        obs = f$object[[]],
        var = data.frame(row.names = rownames(f$counts))
      )
      p <- CellStatePlot(
        object,
        "cluster",
        "donor",
        c("M1", "M2", "M4"),
        program.scores = c(High = "score1", Low = "score2"),
        gsea = f$gsea,
        return_data = TRUE
      )
      expect_equal(p$data, expected$data)
      expect_equal(p$tree, expected$tree)
    }
  }
})

test_that("palette changes preserve summaries and respect named overrides", {
  f <- cellstate_fixture()
  p <- cellstate_fixture_plot(f)
  q <- cellstate_fixture_plot(
    f,
    palette = "Set2",
    expression_palette = "Blues",
    enrichment_palette = "Spectral",
    palcolor = list(
      program = c(High = "black"),
      expression = c("white", "blue")
    )
  )
  expect_identical(p$data, q$data)
  expect_identical(p$tree, q$tree)
  expected <- thisplot::palette_colors(
    unique(as.character(p$data$programs$category)),
    palette = "Chinese",
    type = "discrete"
  )
  expect_identical(cellstate_test_state(p$plot)$palette$program, expected)
  expect_identical(
    unname(cellstate_test_state(q$plot)$palette$program["High"]),
    "black"
  )
  expect_false(identical(
    cellstate_test_state(p$plot)$palette$expression,
    cellstate_test_state(q$plot)$palette$expression
  ))
  expect_false(identical(
    cellstate_test_state(p$plot)$palette$enrichment,
    cellstate_test_state(q$plot)$palette$enrichment
  ))
  expect_error(
    cellstate_fixture_plot(f, palcolor = list(c("red", "blue"))),
    "named list"
  )
  expect_error(
    cellstate_fixture_plot(f, palcolor = list(program = c(High = NA))),
    "color"
  )
})

test_that("file loading stays outside plotting and leaves the session untouched", {
  f <- cellstate_fixture()
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(f$object, file)
  before <- Sys.getenv("RETICULATE_USE_MANAGED_VENV", unset = NA_character_)
  expect_error(
    CellStatePlot(file, "cluster", "donor", "M1", program.by = "donor"),
    "readRDS"
  )
  expect_error(
    CellStatePlot(
      "object.h5ad",
      "cluster",
      "donor",
      "M1",
      program.by = "donor"
    ),
    "h5ad_to_srt"
  )
  loaded <- CellStatePlot(
    readRDS(file),
    "cluster",
    "donor",
    c("M1", "M2", "M4"),
    program.scores = c(High = "score1", Low = "score2"),
    gsea = f$gsea,
    return_data = TRUE
  )
  expect_equal(loaded$data, cellstate_fixture_plot(f)$data)
  expect_identical(
    Sys.getenv("RETICULATE_USE_MANAGED_VENV", unset = NA_character_),
    before
  )
})

test_that("GSEA rows are matched by both cluster and pathway IDs", {
  f <- cellstate_fixture()
  groups <- c("A\rB", "A", "C")
  f$object$cluster <- rep(groups, each = 2)
  f$gsea <- data.frame(
    cluster = c("A\rB", "A", "C", "A\rB"),
    feature = c("C", "B\rC", "C", "B\rC"),
    nes = c(1, -2, 3, 4),
    p_value = c(.1, .2, NA, .4),
    status = c("EVALUABLE", "EVALUABLE", "NOT_EVALUABLE", "NOT_EVALUABLE")
  )
  original <- f$gsea
  p <- cellstate_fixture_plot(f)
  g <- p$data$pathways
  expect_identical(f$gsea, original)
  expect_equal(
    g[c("cluster", "feature")],
    expand.grid(
      cluster = sort(groups),
      feature = c("C", "B\rC"),
      stringsAsFactors = FALSE,
      KEEP.OUT.ATTRS = FALSE
    )
  )
  first <- g$cluster == "A\rB" & g$feature == "C"
  second <- g$cluster == "A" & g$feature == "B\rC"
  missing <- g$cluster == "A" & g$feature == "C"
  excluded <- g$cluster == "A\rB" & g$feature == "B\rC"
  expect_equal(g$nes[first], 1)
  expect_equal(g$nes[second], -2)
  expect_equal(g$p_value[first], .1)
  expect_equal(g$p_value[second], .2)
  expect_true(is.na(g$nes[missing]))
  expect_equal(g$status[missing], "NOT_EVALUABLE")
  expect_equal(g$p_value[excluded], .4)
  expect_true(is.na(g$neg_log_p[excluded]))
})

test_that("unmatched marker warnings retain the gene IDs", {
  f <- cellstate_fixture()
  expect_warning(
    CellStatePlot(
      f$object,
      "cluster",
      "donor",
      c("M1", "absent{marker}"),
      program.by = "donor",
      gsea = f$gsea
    ),
    "Unmatched markers retained as missing: absent{marker}",
    fixed = TRUE
  )
})

test_that("marker aggregation preserves all tree modes and out-of-marker programs", {
  f <- cellstate_fixture()
  a <- f$object
  xy <- diag(3L)[match(a$cluster, c("A", "B", "C")), , drop = FALSE]
  dimnames(xy) <- list(colnames(a), paste0("GEO_", 1:3))
  a[["geo"]] <- SeuratObject::CreateDimReducObject(
    xy,
    key = "GEO_",
    assay = "RNA"
  )
  run <- function(...) {
    CellStatePlot(
      a,
      "cluster",
      "donor",
      c("M2", "M1"),
      programs = list(One = "M3", Two = c("M1", "M3")),
      min.program.genes = 1,
      expression.cutoff = 1,
      gsea = f$gsea,
      return_data = TRUE,
      ...
    )
  }
  baseline <- run()
  external <- run(tree = baseline$tree)
  embedded <- run(reduction = "geo")
  for (p in list(external, embedded)) {
    expect_identical(p$data$markers, baseline$data$markers)
    expect_identical(
      p$data$program.assignment,
      baseline$data$program.assignment
    )
    expect_identical(p$data$program.coverage, baseline$data$program.coverage)
  }
  expect_identical(external$tree, baseline$tree)
})

test_that("cell-state program sums preserve requested gene order and sparse zeros", {
  x <- Matrix::Matrix(matrix(c(1e16, 1, 1, 0, 2, 3), 3L), sparse = TRUE)
  programs <- list(1:3, 3:1, c(2L, 3L))
  weights <- c(1, 1, 1)
  expected <- vapply(
    programs,
    function(j) {
      as.numeric(Matrix::crossprod(x[j, , drop = FALSE], weights[j]))
    },
    numeric(ncol(x))
  )
  expect_false(identical(expected[1L, 1L], expected[1L, 2L]))
  expect_identical(
    scop:::cellstate_program_sums_cpp(Matrix::t(x), programs, weights),
    expected
  )
})

test_that("supplied trees retain whole-library scaling and class shades", {
  f <- cellstate_fixture()
  args <- list(
    object = f$object,
    group.by = "cluster",
    sample.by = "donor",
    features = c("M1", "M2"),
    programs = list(A = c("M2", "M3"), B = c("M1", "M2")),
    min.program.genes = 1,
    layer = "counts",
    input.scale = "counts",
    gsea = f$gsea,
    palcolor = list(class = c(Cells = "#123456")),
    return_data = TRUE
  )
  full <- do.call(CellStatePlot, args)
  fixed <- do.call(CellStatePlot, c(args, list(tree = full$tree)))
  expect_identical(fixed$data, full$data)
  expect_identical(fixed$width_mm, full$width_mm)
  expect_identical(fixed$height_mm, full$height_mm)
  colors <- cellstate_test_state(fixed$plot)$palette
  ramp <- thisplot::palette_colors(
    n = 101, palcolor = c("#123456", "white"), type = "continuous"
  )
  expect_identical(unname(colors$header), unname(ramp[51]))
  expect_identical(unname(colors$body), unname(ramp[88]))
  expect_identical(unname(colors$subclass), unname(ramp[c(1, 10, 19)]))
})

test_that("literal NA class labels preserve the original shade lookup", {
  d <- list(
    clusters = data.frame(
      cluster = c("a", "b"),
      class = c("NA", "Other"),
      subclass = c("one", "two")
    ),
    programs = data.frame(category = "program"),
    samples = data.frame(category = "sample")
  )
  base <- thisplot::palette_colors(d$clusters$class, type = "discrete")
  expected <- thisplot::palette_colors(
    n = 101, palcolor = c(unname(base["NA"]), "white"), type = "continuous"
  )
  colors <- cellstate_palettes(d, "Chinese", "Reds", "RdBu", NULL)
  expect_identical(unname(colors$subclass["one"]), unname(expected[1]))
})
