test_that("C++ AUCell AUC matches official random and blocked rankings", {
  skip_if_not_installed("AUCell")

  set.seed(142)
  expr <- Matrix::rsparsematrix(80, 14, density = 0.15)
  expr@x <- abs(round(expr@x * 4))
  rownames(expr) <- paste0("gene", seq_len(nrow(expr)))
  colnames(expr) <- paste0("cell", seq_len(ncol(expr)))
  gene_sets <- list(
    set_a = paste0("gene", 1:20),
    set_b = paste0("gene", 15:50),
    set_c = c(paste0("gene", 50:70), "not_present")
  )

  for (split_by_blocks in c(FALSE, TRUE)) {
    set.seed(91)
    rankings <- AUCell::AUCell_buildRankings(
      expr,
      plotStats = FALSE,
      splitByBlocks = split_by_blocks,
      verbose = FALSE
    )
    expected <- suppressWarnings(AUCell::getAUC(AUCell::AUCell_calcAUC(
      geneSets = gene_sets,
      rankings = rankings,
      aucMaxRank = 12L,
      verbose = FALSE
    )))
    observed <- run_aucell_scores_from_official_rankings(
      rankings,
      gene_sets,
      auc_max_rank = 12L,
      norm_auc = TRUE
    )

    expect_equal(unname(observed), unname(t(expected)), tolerance = 1e-12)
  }
})

test_that("unnormalized AUCell scores agree across backends", {
  skip_if_not_installed("AUCell")

  counts <- matrix(
    c(8:1, 1:8, c(8, 6, 3, 1, 2, 4, 5, 7)),
    nrow = 8L,
    dimnames = list(paste0("g", 1:8), paste0("c", 1:3))
  )
  object <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  signatures <- list(top = c("g1", "g2", "missing"), broad = paste0("g", 1:6))
  score <- function(backend, cutoff, normalize) {
    out <- suppressWarnings(CellScoring(
      object,
      features = signatures,
      method = "AUCell",
      backend = backend,
      layer = "counts",
      minGSSize = 2L,
      classification = FALSE,
      store_metadata = TRUE,
      aucMaxRank = cutoff,
      normAUC = normalize,
      splitByBlocks = FALSE,
      seed = 91,
      verbose = FALSE
    ))
    out[[]][, c("top", "broad"), drop = FALSE]
  }

  expected <- score("cpp", 5L, FALSE)
  expect_identical(expected["c1", "top"], 0.7)
  expect_identical(expected["c2", "top"], 0)
  expect_identical(score("r", 5L, FALSE), expected)
  expect_identical(score("r", 1L, FALSE), score("cpp", 1L, FALSE))
  expect_equal(score("r", 5L, TRUE), score("cpp", 5L, TRUE), tolerance = 1e-12)
})

test_that("AUCell top-k ranks preserve the full native AUC", {
  set.seed(20260714)
  expr <- Matrix::rsparsematrix(300, 40, density = 0.12)
  expr@x <- abs(round(expr@x * 5))
  rownames(expr) <- paste0("gene", seq_len(nrow(expr)))
  colnames(expr) <- paste0("cell", seq_len(ncol(expr)))
  gene_sets <- list(
    set_a = rownames(expr)[1:70],
    set_b = rownames(expr)[55:160],
    set_c = rownames(expr)[180:280]
  )

  full <- run_aucell_scores(
    expr,
    gene_sets,
    strategy = "full",
    tie_method = "first"
  )
  topk <- run_aucell_scores(
    expr,
    gene_sets,
    strategy = "topk",
    tie_method = "first"
  )

  expect_equal(topk, full, tolerance = 1e-12)
})

test_that("AUCell numpy ties reproduce pySCENIC RandomState column order", {
  expr <- methods::as(
    Matrix::Matrix(matrix(0, nrow = 10L, ncol = 1L), sparse = TRUE),
    "dgCMatrix"
  )
  rownames(expr) <- paste0("gene", seq_len(nrow(expr)))
  colnames(expr) <- "cell1"
  gene_sets <- stats::setNames(
    lapply(rownames(expr), function(gene) gene),
    rownames(expr)
  )

  observed <- run_aucell_scores(
    expr,
    gene_sets,
    strategy = "topk",
    algorithm = "ctxcore",
    seed = 2L,
    tie_method = "numpy",
    auc_threshold = 1
  )
  sparse_observed <- run_aucell_scores(
    expr,
    gene_sets,
    strategy = "sparse",
    algorithm = "ctxcore",
    seed = 2L,
    tie_method = "numpy",
    auc_threshold = 1
  )

  expect_equal(
    unname(observed[1L, ]),
    c(0.6, 0.8, 0.4, 0.3, 0.9, 0.7, 0.2, 0.5, 0, 0.1),
    tolerance = 1e-12
  )
  expect_equal(sparse_observed, observed, tolerance = 1e-12)
})

test_that("CellScoring default AUCell backends use the same deterministic tie rule", {
  skip_if_not_installed("Seurat")

  counts <- Matrix::Matrix(
    c(
      0,
      0,
      2,
      2,
      0,
      0,
      0,
      0,
      2,
      2,
      0,
      0,
      1,
      1,
      0,
      0,
      1,
      1,
      1,
      1,
      0,
      0,
      1,
      1,
      0,
      0,
      0,
      0,
      3,
      3,
      0,
      0,
      0,
      0,
      3,
      3
    ),
    nrow = 6,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  features <- list(set_a = rownames(counts)[1:4], set_b = rownames(counts)[3:6])

  for (backend in c("r", "cpp")) {
    expect_error(
      suppressWarnings(CellScoring(
        srt,
        features = features,
        method = "AUCell",
        backend = backend,
        classification = FALSE,
        verbose = FALSE
      )),
      "21 measured genes"
    )
  }
  more <- Matrix::Matrix(
    matrix(
      rep(c(1, 0, 3), length.out = 35 * ncol(counts)),
      35L,
      dimnames = list(paste0("extra", 1:35), colnames(counts))
    ),
    sparse = TRUE
  )
  srt <- Seurat::NormalizeData(
    Seurat::CreateSeuratObject(counts = rbind(counts, more)),
    verbose = FALSE
  )
  r_out <- suppressWarnings(CellScoring(
    srt,
    features = features,
    method = "AUCell",
    backend = "r",
    classification = FALSE,
    name = "auc_r_first",
    verbose = FALSE
  ))
  cpp_out <- suppressWarnings(CellScoring(
    srt,
    features = features,
    method = "AUCell",
    backend = "cpp",
    classification = FALSE,
    name = "auc_cpp_first",
    verbose = FALSE
  ))
  r_scores <- as.matrix(r_out@meta.data[, c(
    "auc_r_first_set_a",
    "auc_r_first_set_b"
  )])
  cpp_scores <- as.matrix(cpp_out@meta.data[, c(
    "auc_cpp_first_set_a",
    "auc_cpp_first_set_b"
  )])

  expect_true(all(is.finite(cpp_scores)) && all(is.finite(r_scores)))
  expect_equal(
    unname(cpp_scores),
    cbind(rep(0, 6), c(0, 0, 0, 0, 1, 1)),
    tolerance = 1e-12
  )
  ranked <- Matrix::Matrix(
    cbind(first = 41:1, second = 1:41),
    sparse = TRUE,
    dimnames = list(paste0("g", 1:41), c("first", "second"))
  )
  fractional <- run_aucell_scores(
    ranked,
    list(set = c("g1", "g3")),
    strategy = "topk"
  )
  expect_equal(as.numeric(fractional), c(2 / 3, 0), tolerance = 1e-12)
  expect_equal(unname(cpp_scores), unname(r_scores), tolerance = 1e-12)
})

test_that("CellScoring routes AUCell native ranking options through both backends", {
  skip_if_not_installed("AUCell")
  skip_if_not_installed("Seurat")

  set.seed(144)
  counts <- Matrix::Matrix(
    matrix(stats::rpois(50L * 10L, 1), nrow = 50L),
    sparse = TRUE
  )
  rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  features <- list(
    set_a = rownames(counts)[1:15],
    set_b = rownames(counts)[20:40]
  )
  set.seed(17)
  r_out <- suppressWarnings(CellScoring(
    srt,
    features = features,
    method = "AUCell",
    backend = "r",
    splitByBlocks = TRUE,
    aucMaxRank = 10L,
    classification = FALSE,
    name = "auc_r_native",
    verbose = FALSE
  ))
  set.seed(17)
  cpp_out <- suppressWarnings(CellScoring(
    srt,
    features = features,
    method = "AUCell",
    backend = "cpp",
    splitByBlocks = TRUE,
    aucMaxRank = 10L,
    classification = FALSE,
    name = "auc_cpp_native",
    verbose = FALSE
  ))
  r_scores <- as.matrix(r_out@meta.data[, c(
    "auc_r_native_set_a",
    "auc_r_native_set_b"
  )])
  cpp_scores <- as.matrix(cpp_out@meta.data[, c(
    "auc_cpp_native_set_a",
    "auc_cpp_native_set_b"
  )])
  expect_equal(unname(cpp_scores), unname(r_scores), tolerance = 1e-12)
})

test_that("RunMetabolism exposes backend without AUCell strategy parameter", {
  expect_false("aucell_ties" %in% names(formals(CellScoring)))
  expect_true("backend" %in% names(formals(RunMetabolism)))
  expect_false("aucell_ties" %in% names(formals(RunMetabolism)))
  expect_false(any(grepl(
    "strategy",
    names(formals(RunMetabolism)),
    fixed = TRUE
  )))
})

test_that("RunMetabolism AUCell R and C++ backends agree end to end", {
  skip_if_not_installed("Seurat")

  set.seed(143)
  counts <- Matrix::Matrix(
    matrix(stats::rpois(80L * 12L, lambda = 1.2), nrow = 80L),
    sparse = TRUE
  )
  rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  gene_sets <- list(
    Pathway_A = rownames(counts)[1:20],
    Pathway_B = rownames(counts)[31:55]
  )
  local_mocked_bindings(
    scmetabolism_pathway_refs = function(...) {
      list(kegg_refs = character(), reactome_names = character())
    },
    build_metabolism_gene_sets_from_preparedb = function(...) {
      list(
        gene_sets = gene_sets,
        term_names = stats::setNames(names(gene_sets), names(gene_sets))
      )
    },
    .package = "scop"
  )

  r_out <- suppressWarnings(RunMetabolism(
    srt,
    db = "KEGG",
    method = "AUCell",
    backend = "r",
    minGSSize = 10L,
    use_preparedb = TRUE,
    new_assay = FALSE,
    verbose = FALSE
  ))
  cpp_out <- suppressWarnings(RunMetabolism(
    srt,
    db = "KEGG",
    method = "AUCell",
    backend = "cpp",
    minGSSize = 10L,
    use_preparedb = TRUE,
    new_assay = FALSE,
    verbose = FALSE
  ))
  r_scores <- r_out@tools$Metabolism_AUCell$scores
  cpp_scores <- cpp_out@tools$Metabolism_AUCell$scores

  expect_equal(cpp_scores, r_scores, tolerance = 1e-12)
})

test_that("prepared metabolism gene sets retain Term alignment after missing genes", {
  local_mocked_bindings(
    PrepareDB = function(...) {
      list(
        Homo_sapiens = list(
          KEGG = list(
            TERM2GENE = data.frame(
              Term = c("hsa00010", "hsa00020", "hsa00020"),
              symbol = c("G1", NA_character_, "G2"),
              stringsAsFactors = FALSE
            ),
            TERM2NAME = data.frame(
              Term = c("hsa00010", "hsa00020"),
              Name = c("Pathway one", "Pathway two"),
              stringsAsFactors = FALSE
            )
          )
        )
      )
    },
    .package = "scop"
  )

  out <- build_metabolism_gene_sets_from_preparedb(
    species = "Homo_sapiens",
    db_prepare = "KEGG",
    IDtype = "symbol",
    curated = list(
      kegg_refs = c("00010", "00020"),
      reactome_names = character()
    ),
    expr_gene_names = c("G1", "G2"),
    db_update = FALSE,
    db_version = NULL,
    convert_species = FALSE,
    Ensembl_version = NULL,
    mirror = NULL,
    minGSSize = 1L,
    maxGSSize = 10L,
    verbose = FALSE
  )

  expect_equal(out$gene_sets, list(hsa00010 = "G1", hsa00020 = "G2"))
})

test_that("integer AUCell rankings preserve scores for double ranks and missing values", {
  ranks <- matrix(
    c(1L, 3L, 2L, NA_integer_, NA_integer_, 2L, 3L, 1L),
    nrow = 4L
  )
  doubles <- ranks
  storage.mode(doubles) <- "double"
  groups <- list(c(1L, 2L), c(3L, 4L), c(1L, 1L))
  for (normalize in c(FALSE, TRUE)) {
    expect_identical(
      aucell_auc_ranked_full(ranks, groups, 3L, normalize),
      aucell_auc_ranked_full(doubles, groups, 3L, normalize)
    )
  }
})

test_that("sparse AUCell strategies rank zeros between positive and negative values", {
  x <- Matrix::Matrix(
    rbind(
      A = c(4, 0, 0),
      B = c(0, 4, -1),
      C = c(0, 0, -3),
      D = c(0, 0, 0),
      E = c(-1, 3, 0),
      F = c(-2, -2, -2),
      G = c(-3, 0, 0),
      H = c(-4, -1, 0)
    ),
    sparse = TRUE
  )
  colnames(x) <- c("b", "a", "c")
  sets <- setNames(as.list(rownames(x)), rownames(x))
  for (algorithm in c("aucell", "ctxcore")) {
    for (tie in c("first", "hash")) {
      for (cutoff in c(.125, .625, 1)) {
        score <- function(strategy, normalized = TRUE) {
          run_aucell_scores(
            x,
            sets,
            strategy,
            algorithm = algorithm,
            seed = 17L,
            tie_method = tie,
            auc_threshold = cutoff,
            norm_auc = normalized
          )
        }
        if (algorithm == "aucell" && cutoff == .125) {
          for (strategy in c("topk", "sparse", "full")) {
            expect_error(score(strategy), "rank cutoff")
          }
          expect_identical(score("topk", FALSE), score("full", FALSE))
          expect_identical(score("sparse", FALSE), score("full", FALSE))
          next
        }
        expect_identical(score("topk"), score("full"))
        expect_identical(score("sparse"), score("full"))
      }
    }
  }
})

test_that("AUCell top ranks agree with full ranks across overlapping signatures", {
  n <- 160L
  cases <- cbind(
    integer(n),
    rep(c(-2, 0, 0, 1, 0), length.out = n),
    rep(c(-3, -1, 0, 1, 2), length.out = n),
    rep(c(-3, -1, 1, 2), length.out = n),
    seq_len(n)
  )
  cases[8:11, 2] <- c(NA_real_, NaN, Inf, -Inf)
  expr <- methods::as(Matrix::Matrix(cases, sparse = TRUE), "dgCMatrix")
  signatures <- lapply(seq_len(72L), function(i) {
    as.integer(c(i:(i + 62L), i, n))
  })
  for (cutoff in c(7L, 41L, n, n + 5L)) {
    for (seed in c(-1L, -4L, 7L)) {
      for (norm in c(FALSE, TRUE)) {
        top <- aucell_auc_sparse(
          expr,
          signatures,
          cutoff,
          norm_auc = norm,
          seed = seed,
          strategy = 1L,
          n_threads = 1L
        )
        full <- aucell_auc_sparse(
          expr,
          signatures,
          cutoff,
          norm_auc = norm,
          seed = seed,
          strategy = 3L,
          n_threads = 1L
        )
        expect_identical(top, full)
      }
    }
  }
})

test_that("matching a batch of signatures preserves input order and first duplicate", {
  genes <- c("g3", "g1", "g1", NA_character_, "", "g2")
  sets <- list(
    first = c("g2", "g1", "g2", NA_character_, "", "unknown"),
    empty = character(),
    last = c("g1", "g3")
  )
  expect_identical(
    gene_set_scoring_indices(sets, genes),
    list(first = c(6L, 2L), empty = integer(), last = c(2L, 1L))
  )
})

test_that("AUCell fast count-bucket kernel matches sparse reference bit-for-bit", {
  set.seed(123L)
  ng <- 600L
  nc <- 80L
  nnz <- nc * 60L
  counts <- Matrix::sparseMatrix(
    i = sample.int(ng, nnz, replace = TRUE),
    j = rep(seq_len(nc), each = 60L),
    x = as.double(stats::rpois(nnz, 3) + 1L),
    dims = c(ng, nc),
    dimnames = list(paste0("G", seq_len(ng)), paste0("C", seq_len(nc)))
  )
  # Add values > 63 to exercise high-value + bucket boundary together
  counts[1:5, 1:5] <- 100
  sets <- list(
    S1 = paste0("G", 1:25),
    S2 = paste0("G", seq(2, 200, by = 4)),
    S3 = paste0("G", 500:540)
  )
  obs_counts <- run_aucell_scores(
    counts,
    sets,
    strategy = "topk",
    tie_method = "first",
    cores = 1L
  )
  ref_counts <- run_aucell_scores(
    counts,
    sets,
    strategy = "sparse",
    tie_method = "first",
    cores = 1L
  )
  expect_identical(obs_counts, ref_counts, num.eq = FALSE)

  # Also test fractional log-normalized & signed values
  frac <- counts
  frac@x <- log1p(frac@x)
  frac[10, 1] <- -2.5
  obs_frac <- run_aucell_scores(
    frac,
    sets,
    strategy = "topk",
    tie_method = "first",
    cores = 1L
  )
  ref_frac <- run_aucell_scores(
    frac,
    sets,
    strategy = "sparse",
    tie_method = "first",
    cores = 1L
  )
  expect_identical(obs_frac, ref_frac, num.eq = FALSE)
})

test_that("AUCell blockwise scores match whole-object scores with a shared feature universe", {
  set.seed(7L)
  ng <- 300L
  nc <- 45L
  x <- Matrix::sparseMatrix(
    i = c(sample.int(120L, 450L, replace = TRUE), rep(250L, 4L)),
    j = c(sample.int(nc, 450L, replace = TRUE), 42:45),
    x = as.double(stats::rpois(454L, 2) + 1L),
    dims = c(ng, nc),
    dimnames = list(paste0("G", seq_len(ng)), paste0("C", seq_len(nc)))
  )
  # G250 is only expressed in block 3; G299 is never expressed anywhere
  sets <- list(
    PathA = c("G1", "G2", "G5", "G250", "G299"),
    PathB = c("G3", "G8", "G250"),
    PathEmpty = c("G298", "G299")
  )
  srt_all <- SeuratObject::CreateSeuratObject(
    x,
    min.cells = 0,
    min.features = 0
  )
  res_whole <- suppressWarnings(CellScoring(
    srt_all,
    features = sets,
    method = "AUCell",
    layer = "counts",
    name = "BlockScore",
    classification = FALSE,
    cores = 1L,
    verbose = FALSE
  ))
  whole_mat <- as.matrix(res_whole[[]][, c(
    "BlockScore_PathA",
    "BlockScore_PathB"
  )])
  colnames(whole_mat) <- c("PathA", "PathB")

  # 1) Single-pass streaming generator without prior expressed_features
  gen <- function(k) {
    if (k == 1L) {
      x[, 1:15, drop = FALSE]
    } else if (k == 2L) {
      x[, 16:30, drop = FALSE]
    } else if (k == 3L) {
      x[, 31:45, drop = FALSE]
    } else {
      NULL
    }
  }
  streamed <- CellScoring(gen, sets, method = "AUCell", cores = 1L)
  expect_identical(unname(streamed$scores), unname(whole_mat), num.eq = FALSE)
  expect_identical(colnames(streamed$scores), c("PathA", "PathB"))
  expect_identical(streamed$n_universe, ng)
  expect_identical(streamed$n_cells, nc)
  expect_identical(streamed$n_blocks, 3L)
  direct <- CellScoring(x, sets, method = "AUCell")
  dense <- CellScoring(as.matrix(x), sets, method = "AUCell")
  expect_identical(direct$scores, streamed$scores, num.eq = FALSE)
  expect_identical(dense, direct, num.eq = FALSE)
  expect_identical(direct$n_blocks, 1L)
  expect_identical(CellScoring(list(srt_all), sets, method = "AUCell"), direct)
  expect_error(CellScoring(x, sets, method = "GSVA"), "AUCell")
  expect_error(CellScoring(x, sets, method = "AUCell", backend = "r"), "cpp")
  expect_error(
    CellScoring(x, sets, method = "AUCell", aucMaxRank = 5),
    "auc_threshold"
  )
  expect_error(
    CellScoring(list(x, x[ng:1, ]), sets, method = "AUCell"),
    "rownames"
  )

  # 2) Public CellScoring with explicit global expressed_features across blocks
  global_expr <- rownames(x)[Matrix::rowSums(x > 0) > 0]
  block_list <- list(
    x[, 1:15, drop = FALSE],
    x[, 16:30, drop = FALSE],
    x[, 31:45, drop = FALSE]
  )
  known <- CellScoring(
    block_list,
    sets,
    method = "AUCell",
    expressed_features = global_expr,
    cores = 1L
  )
  expect_identical(unname(known$scores), unname(whole_mat), num.eq = FALSE)

  cs_blocks <- do.call(
    rbind,
    lapply(block_list, function(mat_b) {
      srt_b <- SeuratObject::CreateSeuratObject(
        mat_b,
        min.cells = 0,
        min.features = 0
      )
      out <- suppressWarnings(CellScoring(
        srt_b,
        features = sets,
        method = "AUCell",
        layer = "counts",
        name = "BlockScore",
        expressed_features = global_expr,
        classification = FALSE,
        cores = 1L,
        verbose = FALSE
      ))
      as.matrix(out[[]][, c("BlockScore_PathA", "BlockScore_PathB")])
    })
  )
  expect_identical(unname(cs_blocks), unname(whole_mat), num.eq = FALSE)
})

test_that("AUCell ranking options and block processing validate the same cutoff", {
  skip_if_not_installed("AUCell")
  x <- cbind(c1 = 8:1, c2 = 1:8, c3 = c(7, 8, 6:1))
  rownames(x) <- paste0("g", 1:8)
  x <- Matrix::Matrix(x, sparse = TRUE)
  s <- SeuratObject::CreateSeuratObject(x)
  sets <- list(top = c("g1", "g2"), bottom = c("g7", "g8"))
  expect_error(aucell_score_blocks(list(x), sets), "21 measured")
  for (backend in c("cpp", "r")) {
    score <- function(...) {
      CellScoring(
        s,
        features = sets,
        method = "AUCell",
        backend = backend,
        layer = "counts",
        minGSSize = 2L,
        classification = FALSE,
        verbose = FALSE,
        ...
      )[[]][, names(sets)]
    }
    expect_error(score(aucMaxRank = 1), "rank cutoff")
    expect_error(score(splitByBlocks = FALSE), "21 measured")
    expect_true(all(
      as.matrix(suppressWarnings(score(aucMaxRank = 1, normAUC = FALSE))) == 0
    ))
    expect_true(all(is.finite(as.matrix(suppressWarnings(score(
      aucMaxRank = 3
    ))))))
  }
})
