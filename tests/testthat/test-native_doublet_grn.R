test_that("native RNA doublets preserve the reference draws and model", {
  skip_if_not_installed("scDblFinder")
  skip_if_not_installed("thismatrix")
  set.seed(917)
  counts <- Matrix::rsparsematrix(220, 160, 0.42, rand.x = function(n) {
    sample.int(10L, n, TRUE)
  })
  dimnames(counts) <- list(paste0("g", 1:220), paste0("c", 1:160))
  disk <- thismatrix::write_disk_matrix(counts, tempfile(), block_cols = 17L)
  names <- rownames(counts)[order(Matrix::rowMeans(counts), decreasing = TRUE)[
    1:100
  ]]
  selected <- doublet_features(disk, 100)
  expect_identical(selected, counts[names, ])
  expect_identical(doublet_features(disk, rev(names)), counts[rev(names), ])
  set.seed(17)
  expected <- scDblFinder::getArtificialDoublets(
    selected,
    n = 1200,
    propRandom = 0
  )$counts
  rng <- .Random.seed
  set.seed(17)
  generated <- doublet_simulate(selected, 1200, 0.25, 0.25, c(0.05, 0.95))
  expect_identical(.Random.seed, rng)
  expect_identical(generated, expected)
  combined <- cbind(selected, generated)
  expect_identical(
    doublet_cxds(combined, 160L),
    scDblFinder::cxds2(combined, whichDbls = seq.int(161L, ncol(combined)))
  )
  for (density in c(0.2, 0.8)) {
    m <- Matrix::rsparsematrix(520, 160, density, rand.x = function(n) {
      sample.int(5L, n, TRUE)
    })
    expect_identical(
      doublet_cxds(m, 100L),
      scDblFinder::cxds2(m, whichDbls = 101:160)
    )
  }
  run <- function(x, backend) {
    obj <- SeuratObject::CreateSeuratObject(x)
    set.seed(51)
    out <- RunscDblFinder(
      obj,
      backend = backend,
      db_rate = 0.05,
      nfeatures = 100,
      dims = 8,
      artificialDoublets = 180,
      nrounds = 8,
      verbose = FALSE,
      BPPARAM = BiocParallel::SerialParam(RNGseed = 51L)
    )
    out[[]][, c("db.scDblFinder_class", "db.scDblFinder_score")]
  }
  ref <- run(counts, "r")
  expect_identical(run(disk, "cpp"), ref)
  expect_identical(run(counts, "cpp"), ref)
  expect_error(doublet_native(disk, 0.05, samples = "batch"), "backend")
  expect_error(doublet_features(counts, c("g1", "unknown")), "feature")
  expect_error(doublet_native(disk, 0.05, iter = 0), "iter")
  expect_error(RunscDblFinder(NULL, backend = "auto"), "arg")
})

test_that("disk GRNBoost preserves target and regulator order across batches", {
  skip_if_not_installed("thismatrix")
  set.seed(112)
  x <- Matrix::rsparsematrix(37, 64, 0.6, rand.x = function(n) {
    sample.int(7L, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:37), paste0("c", 1:64))
  disk <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 13L)
  genes <- rownames(x)[c(12:1, 13:37)]
  regulators <- c(2L, 4L, 9L, 13L, 10L)
  targets <- c(12:5, 18:32)
  fit <- function(expr, reg, target) {
    grnboost_tree_sparse_parallel(expr, reg, target, n_rounds = 12L, cores = 2L)
  }
  expect_identical(
    grnboost_target_blocks(disk, genes, regulators, targets, fit, limit = 128),
    fit(Matrix::t(x[genes, ]), regulators, targets)
  )
  run <- function(matrix) {
    RunGRN(
      matrix,
      regulators = genes[regulators],
      targets = genes[targets],
      methods = "grnboost2",
      backend = "cpp",
      n_rounds = 12L,
      verbose = FALSE
    )
  }
  expect_identical(run(disk), run(x))
})

test_that("link cutoffs preserve quantile strictness and all top ties", {
  set.seed(124)
  group <- sample.int(40L, 300L, TRUE)
  scores <- sample(
    c(0, 1, 1 + .Machine$double.eps, 4, runif(20)),
    length(group),
    TRUE
  )
  probs <- c(0, 0.5, 0.85, 0.95, 1)
  n <- c(1L, 5L, 100L)
  out <- Rcpp::Module("scop_native", PACKAGE = "scop")$grouped_links(
    scores,
    group,
    probs,
    n
  )
  for (i in seq_along(probs)) {
    cuts <- stats::ave(scores, group, FUN = function(x) {
      stats::quantile(x, probs[i])
    })
    expect_identical(out[[i]], which(scores > cuts))
  }
  for (i in seq_along(n)) {
    cuts <- stats::ave(scores, group, FUN = function(x) {
      min(head(sort(x, decreasing = TRUE), n[i]))
    })
    expect_identical(out[[length(probs) + i]], which(scores >= cuts))
  }
})

test_that("GRN and SCENIC+ share network computation and retain the requested views", {
  skip_if_not_installed("thismatrix")
  cells <- paste0("c", 1:60)
  genes <- c("TF", paste0("g", 1:39))
  peaks <- paste0("chr2-", seq(100, 2000, 100), "-", seq(150, 2050, 100))
  make <- function(features, name) {
    m <- outer(seq_along(features), seq_along(cells), `+`)
    dimnames(m) <- list(features, cells)
    SeuratObject::CreateSeuratObject(
      thismatrix::write_disk_matrix(
        Matrix::Matrix(m, sparse = TRUE),
        tempfile(),
        block_cols = 13L
      ),
      assay = name
    )
  }
  s <- make(genes, "RNA")
  s[["peaks"]] <- make(peaks, "peaks")[["peaks"]]
  s$batch <- rep(c("a", "b"), each = 30)
  parameters <- list(
    tf_region_prior = data.frame(TF = "TF", region = peaks[1:2], score = 1),
    region_gene_search_space = expand.grid(
      region = peaks[1:2],
      gene = genes[2:5]
    ),
    eregulons_prior = data.frame(
      regulon = "TF_direct_+/+_(4g)",
      target = genes[2:5]
    ),
    grn_n_rounds = 10,
    region_gene_n_rounds = 10,
    min_eregulon_size = 2
  )
  result <- suppressWarnings(RunGRN(
    s,
    methods = "scenicplus",
    backend = "cpp",
    regulators = "TF",
    targets = genes[2:4],
    group.by = "batch",
    return_type = "result",
    method_args = parameters,
    seed = 666,
    cores = 1,
    verbose = FALSE
  ))
  for (batch in c("a", "b")) {
    expected <- suppressWarnings(do.call(
      RunSCENICPlus,
      c(
        list(
          object = s[, s$batch == batch],
          backend = "cpp",
          regulators = "TF",
          seed = 666,
          cores = 1,
          verbose = FALSE
        ),
        parameters
      )
    ))@tools$SCENICPlus
    native <- GetGRN(result, group = batch, what = "native")
    expect_identical(native$auc, expected$auc)
    expect_identical(native$region_auc, expected$region_auc)
    expect_identical(native$triplets, expected$triplets)
    expect_setequal(
      GetGRN(result, group = batch, what = "chains")$Gene,
      genes[2:4]
    )
    expect_setequal(
      names(GetGRN(result, group = batch, what = "layers")),
      c("tf_gene", "tf_region", "region_gene")
    )
    expect_setequal(
      GetGRN(result, group = batch, what = "gene_sets")[[1]],
      genes[2:4]
    )
  }
  expect_true(inherits(
    GetAssayData5(s, assay = "peaks", layer = "counts"),
    "DiskMatrix"
  ))
})

test_that("SCENIC+ uses NumPy reduction order for permutation weights", {
  weights <- c(
    0.8962930889334381,
    0.8929469543476547,
    0.7081478226181048,
    0.5507979025745755,
    0.510827605197663,
    0.4568332243947111,
    0.44080984365063647,
    0.2909047389129443,
    0.20724287813818676,
    0.12558531046383625,
    0.05146720330082988,
    0.029876210878566956
  )
  out <- scenicplus_gsea_cpp(
    list(weights),
    list(c(1L, 3L, 4L, 6L, 8L, 10L, 12L)),
    1000L,
    666L,
    1L
  )
  expect_equal(out$ES, 0.5046860533326859, tolerance = 1e-14)
  expect_equal(out$NES, 0.9018705253030145, tolerance = 1e-14)
  expect_identical(out$pval, 0.6208530805687204)
})

test_that("split captures preserve RNA and peak predictions in cell order", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("scDblFinder")
  set.seed(39)
  x <- Matrix::rsparsematrix(220, 204, 0.4, rand.x = function(n) {
    sample.int(8, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:220), paste0("c", 1:204))
  for (assay in c("RNA", "peaks")) {
    obj <- SeuratObject::CreateSeuratObject(
      thismatrix::write_disk_matrix(x, tempfile(), block_cols = 17L),
      assay = assay
    )
    obj$capture <- rep(c("B", "A"), 102)
    run <- function(engine) {
      set.seed(19)
      z <- RunscDblFinder(
        obj,
        assay = assay,
        sample.by = "capture",
        backend = engine,
        db_rate = 0.05,
        nfeatures = if (assay == "RNA") 100 else 20,
        artificialDoublets = 150,
        dims = 8,
        verbose = FALSE,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 19L)
      )
      z[[]][, c("db.scDblFinder_class", "db.scDblFinder_score")]
    }
    expect_identical(suppressWarnings(run("cpp")), suppressWarnings(run("r")))
    obj$capture[1] <- NA
    expect_error(
      RunscDblFinder(
        obj,
        assay = assay,
        sample.by = "capture",
        backend = "cpp",
        verbose = FALSE
      ),
      "capture"
    )
  }
})

test_that("gene-body search uses half-open intervals and official candidate order", {
  a <- data.frame(
    Chromosome = c("chr10", "chr2"),
    Start = 100,
    End = 200,
    Strand = c("-", "+"),
    Gene = c("A", "B")
  )
  peaks <- c(
    "chr10-201-205",
    "chr2-96-99",
    "chr2-80-90",
    "chr10-210-220",
    "chr2-150-160"
  )
  out <- scenicplus_gene_body_search(peaks, a, a$Gene, 10)
  expect_identical(out$region, peaks[c(5, 2, 1)])
  expect_identical(out$distance, c(0, 2, 3))
  m <- Matrix::sparseMatrix(
    i = 1:2,
    j = 2:1,
    x = c(1, 2),
    dims = c(5, 2),
    dimnames = list(peaks, c("TF1", "TF2"))
  )
  expect_identical(scenicplus_cistrome_links(m, peaks)$region, peaks[2:1])
})

test_that("scds disk scores preserve the reference feature order", {
  skip_if_not_installed("scds")
  skip_if_not_installed("thismatrix")
  set.seed(22)
  x <- Matrix::rsparsematrix(600, 120, 0.18, rand.x = function(n) {
    sample.int(10L, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:600), paste0("c", 1:120))
  s <- SeuratObject::CreateSeuratObject(thismatrix::write_disk_matrix(
    x,
    tempfile()
  ))
  y <- Runscds(s, method = "cxds", db_rate = 0, verbose = FALSE)
  ref <- scds::cxds(SingleCellExperiment::SingleCellExperiment(list(
    counts = x
  )))
  expect_identical(unname(y$db.scds_cxds_score), unname(ref$cxds_score))
  expect_true(all(y$db.scds_cxds_class == "singlet"))
})
