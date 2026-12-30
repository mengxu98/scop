test_that("module score control bins preserve draw order, repeats and RNG", {
  expr <- matrix(
    c(
      1,
      2,
      3,
      4,
      5,
      6,
      1.1,
      2.2,
      3.3,
      4.4,
      5.5,
      6.6,
      1.5,
      2.5,
      3.5,
      4.5,
      5.5,
      6.5
    ),
    nrow = 6L,
    dimnames = list(paste0("g", 1:6), paste0("s", 1:3))
  )
  expr <- Matrix::Matrix(expr, sparse = TRUE)
  features <- list(
    first = c("g5", "g2", "g3", "g6", "g5"),
    second = c("g3", "g2"),
    missing_pool = "g6"
  )
  pool <- c("g5", "g4", "g2", "g3", "g1")
  seed <- 37L
  ctrl <- 1L
  set.seed(seed)
  avg <- Matrix::rowMeans(expr[pool, , drop = FALSE])
  avg <- avg[order(avg)]
  bins <- ggplot2::cut_number(
    avg + stats::rnorm(length(avg)) / 1e+30,
    n = 2L,
    labels = FALSE,
    right = FALSE
  )
  names(bins) <- names(avg)
  features_unique <- lapply(features, unique)
  ref_controls <- lapply(features_unique, function(gs) {
    blocks <- lapply(gs, function(g) bins[which(bins == bins[g])])
    vector <- unlist(unname(blocks))
    match(
      names(sample(vector, size = min(ctrl * length(gs), length(vector)))),
      rownames(expr)
    )
  })
  reference_seed <- .Random.seed
  result <- module_score_sparse(
    expr,
    lapply(features_unique, match, table = rownames(expr)),
    ref_controls,
    n_threads = 1L
  )
  dimnames(result) <- list(colnames(expr), names(features))
  observed <- run_seurat_module_scores(
    expr,
    features,
    pool = pool,
    nbin = 2L,
    ctrl = ctrl,
    seed = seed,
    cores = 1L
  )
  expect_identical(observed, result, num.eq = FALSE)
  expect_identical(.Random.seed, reference_seed)
})

test_that("indexed controls retain sampling for missing and singleton bins", {
  bins <- stats::setNames(c(2L, 2L, 1L, NA_integer_, 1L, 3L), letters[1:6])
  signatures <- list(
    c("a", "d", "c", "a", "absent"),
    "f",
    "absent",
    character()
  )
  sample_controls <- module_score_control_sampler(bins)
  set.seed(581L)
  expected <- lapply(signatures, function(signature) {
    pool <- unlist(
      lapply(signature, function(gene) bins[which(bins == bins[gene])]),
      use.names = TRUE
    )
    names(sample(pool, min(2L * length(signature), length(pool))))
  })
  rng <- .Random.seed
  set.seed(581L)
  expect_identical(lapply(signatures, sample_controls, ctrl = 2L), expected)
  expect_identical(.Random.seed, rng)
})

test_that("CellScoring Seurat sampling='seurat' matches Seurat::AddModuleScore and RNG", {
  skip_if_not_installed("Seurat")
  set.seed(42L)
  ng <- 240L
  nc <- 60L
  i <- sample.int(ng, nc * 40L, replace = TRUE)
  j <- rep(seq_len(nc), each = 40L)
  counts <- Matrix::sparseMatrix(
    i = i,
    j = j,
    x = as.double(stats::rpois(length(i), 2) + 1L),
    dims = c(ng, nc),
    dimnames = list(paste0("G", seq_len(ng)), paste0("C", seq_len(nc)))
  )
  # Ensure all features in signatures are expressed
  counts[1:40, 1L] <- 3
  srt <- SeuratObject::CreateSeuratObject(
    counts,
    min.cells = 0,
    min.features = 0
  )
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  feats <- list(SigA = paste0("G", 1:15), SigB = paste0("G", 16:35))

  ref <- Seurat::AddModuleScore(
    srt,
    features = feats,
    nbin = 6,
    ctrl = 10,
    seed = 17,
    name = "M"
  )
  rng_ref <- .Random.seed

  am <- scop::AddModuleScore(
    srt,
    features = feats,
    nbin = 6,
    ctrl = 10,
    seed = 17,
    name = "M",
    cores = 1L
  )
  rng_am <- .Random.seed
  expect_identical(rng_am, rng_ref)
  expect_lt(
    max(abs(
      as.matrix(am[[]][, c("M1", "M2")]) - as.matrix(ref[[]][, c("M1", "M2")])
    )),
    1e-12
  )

  cs <- scop::CellScoring(
    srt,
    features = feats,
    method = "Seurat",
    sampling = "seurat",
    nbin = 6,
    ctrl = 10,
    seed = 17,
    name = "M",
    classification = FALSE,
    cores = 1L,
    verbose = FALSE
  )
  rng_cs <- .Random.seed
  expect_identical(rng_cs, rng_ref)
  expect_lt(
    max(abs(
      as.matrix(cs[[]][, c("M_SigA", "M_SigB")]) -
        as.matrix(ref[[]][, c("M1", "M2")])
    )),
    1e-12
  )

  # Regression guard: zero-expressed signature genes must still match Seurat::AddModuleScore
  counts_zero <- counts
  counts_zero[1L, ] <- 0
  srt_z <- SeuratObject::CreateSeuratObject(
    counts_zero,
    min.cells = 0,
    min.features = 0
  )
  srt_z <- Seurat::NormalizeData(srt_z, verbose = FALSE)
  ref_z <- Seurat::AddModuleScore(
    srt_z,
    features = feats,
    nbin = 6,
    ctrl = 10,
    seed = 17,
    name = "MZ"
  )
  rng_ref_z <- .Random.seed
  cs_z <- scop::CellScoring(
    srt_z,
    features = feats,
    method = "Seurat",
    sampling = "seurat",
    nbin = 6,
    ctrl = 10,
    seed = 17,
    name = "MZ",
    classification = FALSE,
    cores = 1L,
    verbose = FALSE
  )
  rng_cs_z <- .Random.seed
  expect_identical(rng_cs_z, rng_ref_z)
  expect_lt(
    max(abs(
      as.matrix(cs_z[[]][, c("MZ_SigA", "MZ_SigB")]) -
        as.matrix(ref_z[[]][, c("MZ1", "MZ2")])
    )),
    1e-12
  )
})

test_that("disk scores retain repeated control genes and summation order", {
  withr::local_seed(224L)
  x <- matrix(
    sample(0:20, 1024L * 41L, replace = TRUE),
    1024L,
    dimnames = list(paste0("g", 1:1024), paste0("c", 1:41))
  )
  x[, 1L] <- 0L
  d <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    withr::local_tempfile()
  )
  d <- thismatrix::normalize_disk_matrix(d)
  features <- list(1:150, 100:300)
  controls <- list(c(rep(7L, 101L), 1:250), c(100:400, rep(301L, 21L)))
  for (view in list(d, d[1024:1, ], d[c(1:500, 1:500), ])) {
    ref <- module_score_sparse(
      methods::as(view, "dgCMatrix"),
      features,
      controls,
      1L
    )
    expect_identical(disk_module_scores(view, features, controls, NULL), ref)
    expect_identical(disk_module_scores(view, features, controls, 1L), ref)
  }
  for (sampling in c("legacy", "seurat")) {
    score <- function(cores) {
      run_seurat_module_scores(
        d,
        list(set1 = rownames(d)[1:30], set2 = rownames(d)[31:60]),
        nbin = 4L,
        ctrl = 50L,
        seed = 31L,
        cores = cores,
        sampling = sampling
      )
    }
    observed <- score(8L)
    state <- .Random.seed
    expect_identical(observed, score(1L))
    expect_identical(state, .Random.seed)
  }
})
