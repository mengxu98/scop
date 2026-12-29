test_that("WOT retains pair-specific costs with irregular time intervals", {
  counts <- outer(1:40, 1:13, function(i, j) (i * j + j) %% 13L)
  dimnames(counts) <- list(paste0("g", 1:40), paste0("c", 1:13))
  sparse <- counts
  sparse[sparse < 10] <- 0
  for (input in list(counts, sparse)) {
    srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(input, sparse = TRUE))
    srt$Time <- rep(c(8, 1, 4, 8, 11, 1), length.out = ncol(counts))
    srt$cell_growth_rate <- seq(.92, 1.05, length.out = ncol(counts))
    time <- srt@meta.data$Time
    days <- sort(unique(time))
    group <- lapply(days, function(d) which(time == d))
    expected <- lapply(seq_len(length(days) - 1L), function(i) {
      a <- group[[i]]
      b <- group[[i + 1L]]
      cost <- cellrank_wot_cost_cpp(t(input[, a]), t(input[, b]))
      rates <- as.numeric(srt$cell_growth_rate[a])
      cellrank_wot_transport_cpp(cost, rates^diff(days)[i], 2L)$plan
    })
    run <- function(...) {
      cellrank_wot_maps(srt, "RNA", "counts", "Time", 2L, NULL, FALSE, FALSE, ...)
    }
    set.seed(71L)
    rng <- .Random.seed
    raw <- run(raw = TRUE)
    expect_identical(raw$group, group)
    expect_identical(raw$maps, expected)
    expect_identical(run(), cellrank_wot_transition_cpp(expected, group, ncol(srt)))
    expect_identical(run(sparse_output = TRUE), cellrank_wot_transition_cpp(expected, group, ncol(srt), TRUE))
    expect_identical(.Random.seed, rng)
  }
})

test_that("Waddington-OT preserves map axes and the last time is absorbing", {
  first <- matrix(c(0.2, 0.8, 0.3, 0.1), nrow = 2, byrow = TRUE)
  second <- matrix(c(0.5, 0.5), ncol = 1)
  groups <- list(c(2L, 5L), c(1L, 4L), 3L)
  t <- cellrank_wot_transition_cpp(list(first, second), groups, 5L)
  expect_equal(rowSums(t), rep(1, 5L))
  expect_equal(t[2L, ], c(0, 0, 0, 1, 0))
  expect_equal(t[5L, ], c(1, 0, 0, 0, 0))
  expect_equal(t[3L, ], c(0, 0, 1, 0, 0))
  expect_equal(t[c(1L, 4L), 3L], c(1, 1))
  expect_error(
    cellrank_wot_transition_cpp(
      list(first, second),
      list(c(2L, 4L), c(1L, 4L), 3L),
      5L
    ),
    "indices"
  )
  expect_error(
    cellrank_wot_transition_cpp(
      list(first, matrix(c(0, .5), ncol = 1)),
      groups,
      5L
    ),
    "empty first source row"
  )
})

test_that("Temporal transport repairs empty rows after determining the raw cutoff", {
  plan <- rbind(c(.2, .8), c(0, 0))
  groups <- list(c(2L, 4L), c(1L, 3L))
  expect_warning(
    out <- cellrank_wot_transition_cpp(list(plan), groups, 4L),
    "uniform"
  )
  expect_equal(out[2L, c(1L, 3L)], c(.2, .8))
  expect_equal(out[4L, c(1L, 3L)], c(.5, .5))
  expect_error(
    cellrank_wot_transition_cpp(list(plan[2:1, ]), groups, 4L),
    "empty first"
  )

  plan <- rbind(c(5, 6), c(1, 2), c(7, 8))
  expect_warning(
    out <- cellrank_temporal_transition_cpp(
      list(plan),
      list(1:3, 4:5),
      5L,
      list(),
      numeric(),
      FALSE,
      "percentile",
      40
    ),
    "uniform"
  )
  expect_equal(out[1:3, 4:5], rbind(c(5, 6) / 11, c(.5, .5), c(7, 8) / 15))

  plan <- rbind(c(0, 0), c(.6, .4), c(.9, .1))
  within <- Matrix::sparseMatrix(
    i = c(1L, 2L, 2L, 3L),
    j = c(2L, 1L, 3L, 2L),
    x = c(1, .5, .5, 1),
    dims = c(3L, 3L)
  )
  out <- cellrank_temporal_transition_cpp(
    list(plan),
    list(1:3, 4:5),
    5L,
    list(within, NULL),
    c(.2, 0),
    FALSE,
    "auto"
  )
  expect_equal(out[1L, ], c(0, 1, 0, 0, 0))
  expect_equal(out[2L, ], c(.1, 0, .1, .48, .32))
})

test_that("Waddington-OT updates growth and is equivariant to cell reordering", {
  cost <- matrix(c(.4, .2, .9, .5, 2, .8), nrow = 2)
  g <- c(1.2, .8)
  baseline <- cellrank_wot_transport_cpp(cost, g)
  rev <- cellrank_wot_transport_cpp(cost[2:1, 3:1], g[2:1])
  expect_equal(rev$plan, baseline$plan[2:1, 3:1], tolerance = 1e-9)
  expect_equal(rev$growth, baseline$growth[2:1, ], tolerance = 1e-9)
  expect_equal(baseline$growth[, 1L], g)
  expect_equal(baseline$growth[, 4L], rowSums(baseline$plan))
  expect_true(all(baseline$plan >= 0))
})

test_that("Waddington-OT H5AD paths preserve cell axes when maps are reused", {
  skip_if_not_installed("rhdf5")
  x <- matrix(
    c(1, 2, 3, 4, 9, 3, 0, 6, 4, 3, 7, 2, 11, 4, 3, 6, 2, 5, 9, 4),
    nrow = 4,
    dimnames = list(paste0("g", 1:4), paste0("c", 1:5))
  )
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  srt$Time <- factor(c(9, 1, 9, 1, 1), levels = c(9, 1))
  path <- withr::local_tempdir()
  expected <- cellrank_wot_maps(
    srt,
    "RNA",
    "counts",
    "Time",
    1L,
    NULL,
    FALSE,
    FALSE
  )
  written <- cellrank_wot_maps(
    srt,
    "RNA",
    "counts",
    "Time",
    1L,
    path,
    TRUE,
    FALSE
  )
  cached <- cellrank_wot_maps(
    srt,
    "RNA",
    "counts",
    "Time",
    1L,
    path,
    FALSE,
    FALSE
  )
  expect_identical(written, expected)
  expect_identical(cached, expected)
  expect_identical(list.files(path), "tmaps_1.0_9.0.h5ad")

  srt$Time <- c(2e-5, 1e-5, 2e-5, 1e-5, 1e-5)
  scientific <- file.path(path, "tmaps_1e-05_2e-05.h5ad")
  fixed <- file.path(path, "tmaps_0.00001_0.00002.h5ad")
  expect_true(file.rename(file.path(path, "tmaps_1.0_9.0.h5ad"), scientific))
  frozen <- rbind(c(.9, .1), c(.1, .9), c(.7, .6))
  rhdf5::h5write(frozen, scientific, "X", native = TRUE)
  checksum <- tools::md5sum(scientific)
  expected <- cellrank_wot_transition_cpp(
    list(frozen),
    list(c(2L, 4L, 5L), c(1L, 3L)),
    5L
  )
  expect_identical(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, path, FALSE, FALSE),
    expected
  )
  expect_identical(tools::md5sum(scientific), checksum)
  expect_identical(list.files(path), basename(scientific))

  h5 <- rhdf5::H5Fopen(scientific, flags = "H5F_ACC_RDWR", native = TRUE)
  tryCatch(
    {
      indexes <- c(obs = "barcode", var = "cell_id")
      for (name in names(indexes)) {
        axis <- indexes[[name]]
        rhdf5::H5Lmove(h5, paste0(name, "/_index"), h5, paste0(name, "/", axis))
        g <- rhdf5::H5Gopen(h5, name)
        tryCatch(
          {
            rhdf5::H5Adelete(g, "_index")
            rhdf5::h5writeAttribute(axis, g, "_index", asScalar = TRUE)
          },
          finally = rhdf5::H5Gclose(g)
        )
      }
    },
    finally = rhdf5::H5Fclose(h5)
  )
  expect_identical(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, path, FALSE, FALSE),
    expected
  )

  expect_true(file.copy(scientific, fixed))
  expect_error(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, path, FALSE, FALSE),
    "Multiple Waddington-OT cache files"
  )
  expect_error(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, path, TRUE, FALSE),
    "Multiple Waddington-OT cache files"
  )
  unlink(scientific)
  invisible(cellrank_wot_maps(
    srt,
    "RNA",
    "counts",
    "Time",
    1L,
    path,
    TRUE,
    FALSE
  ))
  expect_identical(list.files(path), basename(fixed))

  srt$Time <- 1 + c(2, 1, 2, 1, 1) * .Machine$double.eps
  precise <- withr::local_tempdir()
  expect_identical(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, precise, TRUE, FALSE),
    written
  )
  expect_identical(
    list.files(precise),
    "tmaps_1.0000000000000002_1.0000000000000004.h5ad"
  )
  expect_identical(
    cellrank_wot_maps(srt, "RNA", "counts", "Time", 1L, precise, FALSE, FALSE),
    written
  )
})

test_that("Waddington-OT keeps the plan scaling on an early exit", {
  cost <- matrix(c(.09, 1.2, .43, .67, .51, .25), nrow = 2L)
  growth <- c(.9, 1.3)
  kernel <- exp(-cost)
  u <- (growth / as.vector(kernel %*% rep(1 / ncol(cost), ncol(cost))))^(1 / 2)
  v <- (mean(growth) / as.vector(crossprod(kernel, u / nrow(cost))))^(50 / 51)
  expect_warning(
    fit <- cellrank_wot_transport_cpp(
      cost,
      growth,
      growth_iters = 1L,
      max_iter = 1L
    ),
    "Reached maximum iterations"
  )
  expect_equal(fit$plan, kernel * tcrossprod(u, v), tolerance = 1e-14)
  expect_equal(fit$growth[, 2L], rowSums(fit$plan), tolerance = 1e-14)
})

test_that("Waddington-OT preserves the reference overflow recovery", {
  cost <- outer(1:4, 1:5, function(i, j) ((i - j) / .8)^2)
  cost[1L, ] <- cost[1L, ] + 52
  cost[2L, ] <- cost[2L, ] + 2
  expect_warning(
    fit <- cellrank_wot_transport_cpp(cost, rep(1, 4L)),
    "recovered from numerical overflow"
  )
  expect_true(all(is.finite(fit$plan) & fit$plan >= 0))
  expect_equal(
    fit$plan[cbind(c(2L, 3L, 3L, 4L, 4L), c(1L, 2L, 3L, 4L, 5L))],
    c(
      .70114298899447,
      .728102095802469,
      .751731199781097,
      .752108489556237,
      .728991301874446
    ),
    tolerance = 1e-10
  )
  cost[1L, ] <- cost[1L, ] + 2000
  expect_error(
    cellrank_wot_transport_cpp(cost, rep(1, 4L)),
    "Overflow in Waddington-OT"
  )
})

test_that("Waddington-OT connectivity mixing preserves the sparse Krylov kernel", {
  data("pancreas_sub", package = "scop", envir = environment())
  srt <- pancreas_sub[, seq_len(180L)]
  counts <- GetAssayData5(srt, assay = "RNA", layer = "counts")
  keep <- names(sort(Matrix::rowSums(counts > 0), decreasing = TRUE))[seq_len(
    160L
  )]
  srt <- srt[keep, ]
  cells <- colnames(srt)
  n <- length(cells)
  srt$time <- rep(c(2, 5, 11), length.out = n)
  pcs <- stats::prcomp(t(as.matrix(counts[keep, ])), rank. = 10L)$x
  colnames(pcs) <- paste0("PC_", seq_len(ncol(pcs)))
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    pcs,
    key = "PC_",
    assay = "RNA"
  )
  graph <- Matrix::sparseMatrix(
    i = c(rep(1L, n - 1L), 2:n, seq_len(n)),
    j = c(2:n, rep(1L, n - 1L), seq_len(n)),
    x = c(rep(1, 2L * (n - 1L)), rep(.05, n)),
    dims = c(n, n),
    dimnames = list(cells, cells)
  )
  srt[["connectivities"]] <- SeuratObject::as.Graph(graph)
  transport <- cellrank_wot_maps(
    srt,
    "RNA",
    "counts",
    "time",
    1L,
    NULL,
    FALSE,
    FALSE
  )
  expected <- .5 *
    transport +
    .5 * as.matrix(cellrank_density_normalize_connectivities(graph))
  used_sparse <- FALSE
  gpcca <- cellrank_gpcca_cpp
  testthat::local_mocked_bindings(
    .package = "scop",
    cellrank_gpcca_cpp = function(T_, ...) {
      used_sparse <<- inherits(T_, "dgCMatrix")
      gpcca(T_, ...)
    }
  )
  fit <- suppressWarnings(RunCellRank(
    srt,
    kernel_type = "wot",
    backend = "cpp",
    time_field = "time",
    tmap_out = NULL,
    growth_iters = 1L,
    use_connectivity_kernel = TRUE,
    connectivity_weight = .5,
    velocity_weight = .5,
    schur_method = "krylov",
    recompute_neighbors = FALSE,
    n_macrostates = 3L,
    n_cells_terminal = 2L,
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    compute_lineage_drivers = FALSE,
    layer_x = "counts",
    show_plot = FALSE,
    verbose = FALSE
  ))
  observed <- fit@tools$CellRank$transition_matrix
  expect_true(used_sparse)
  expect_identical(dimnames(observed), list(cells, cells))
  expect_identical(unname(as.matrix(observed)), unname(expected))
})

test_that("Python CellRank rejects ambiguous Waddington-OT cache pairs", {
  skip_if_not(reticulate::py_available(initialize = FALSE))
  skip_if_not(reticulate::py_module_available("wot"))
  skip_if_not(reticulate::py_module_available("cellrank"))
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) invisible(NULL),
    .package = "scop"
  )
  withr::local_options(scop_skip_python_prepare = TRUE)
  data(pancreas_sub, package = "scop", envir = environment())
  object <- pancreas_sub[, seq_len(12L)]
  object$Time <- rep(c(2, 5), each = 6L)
  object$Group <- rep(c("A", "B"), 6L)
  for (type in c("pca", "umap")) {
    key <- paste0(toupper(type), "_")
    xy <- cbind(seq_len(ncol(object)), sqrt(seq_len(ncol(object))))
    dimnames(xy) <- list(colnames(object), paste0(key, 1:2))
    object[[type]] <- SeuratObject::CreateDimReducObject(
      xy,
      key = key,
      assay = "RNA"
    )
  }
  path <- withr::local_tempdir()
  files <- file.path(path, c("tmaps_2.0_5.0.h5ad", "other_2_5.h5ad"))
  expect_true(all(file.create(files)))
  expect_error(
    suppressWarnings(RunCellRank(
      object,
      group.by = "Group",
      kernel_type = "wot",
      time_field = "Time",
      linear_reduction = "pca",
      nonlinear_reduction = "umap",
      n_pcs = 2L,
      n_neighbors = 4L,
      assay_y = character(),
      tmap_out = path,
      dirpath = withr::local_tempdir(),
      backend = "python",
      compute_lineage_drivers = FALSE,
      show_plot = FALSE,
      verbose = FALSE
    )),
    "Multiple WOT transport maps match"
  )
})
