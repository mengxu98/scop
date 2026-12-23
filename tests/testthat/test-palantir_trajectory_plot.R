test_that("Palantir branch selection preserves finite-probability handling", {
  dat <- data.frame(
    BranchA = c(0.4, NA_real_, Inf, -Inf, 0.5),
    BranchB = c(0.4, 0.9, -Inf, NA_real_, 0.5),
    BranchC = c(0.1, 0.2, NA_real_, NA_real_, 0.4),
    row.names = paste0("Cell", seq_len(5))
  )
  branches <- colnames(dat)
  legacy <- function(x) {
    probs <- as.matrix(x[, branches, drop = FALSE])
    probs[is.na(probs)] <- -Inf
    selected <- branches[max.col(probs, ties.method = "first")]
    has_prob <- apply(probs, 1L, function(values) any(is.finite(values)))
    selected[!has_prob] <- NA_character_
    factor(selected, levels = branches)
  }

  expect_identical(
    palantir_branch_selection(dat, branches),
    legacy(dat)
  )
})

test_that("Palantir cell colours preserve data and composable layers", {
  skip_if_not_installed("ggnewscale")
  n <- 24L
  counts <- matrix(
    1L,
    nrow = 2L,
    ncol = n,
    dimnames = list(c("gene1", "gene2"), paste0("cell", seq_len(n)))
  )
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  time <- seq(0, 1, length.out = n)
  embedding <- cbind(UMAP_1 = time, UMAP_2 = sin(time * pi))
  rownames(embedding) <- colnames(object)
  object[["umap"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  object$palantir_pseudotime <- time
  object$A_diff_potential <- 1 - time
  object$B_diff_potential <- time
  object$score <- time^2
  object$category <- factor(rep(c("A", "B"), length.out = n))
  object$category[[2L]] <- NA
  original <- object
  expected <- list(
    pseudotime = time,
    branch_selection = factor(
      rep(c("A_diff_potential", "B_diff_potential"), each = n / 2),
      levels = c("A_diff_potential", "B_diff_potential")
    ),
    score = time^2,
    category = object$category,
    none = NULL
  )
  args <- list(
    object = object,
    reduction = "umap",
    trajectory_method = "bin",
    smooth = FALSE,
    n_bins = 4,
    min_cells_per_bin = 1,
    return_layer = TRUE,
    verbose = FALSE
  )
  for (mode in names(expected)) {
    layers <- do.call(PalantirTrajectoryPlot, c(args, list(cell_color = mode)))
    built <- ggplot2::ggplot_build(ggplot2::ggplot() + layers)
    expect_s3_class(ggplot2::ggplot_gtable(built), "gtable")
    if (mode == "none") {
      expect_length(layers$cell_layer, 0L)
    } else {
      expect_equal(
        unname(layers$cell_layer[[1L]]$data$.cell_color),
        unname(expected[[mode]])
      )
      expect_identical(rownames(layers$cell_layer[[1L]]$data), colnames(object))
      points <- built$data[[1L]]
      expect_equal(unname(points$x), unname(embedding[, 1L]))
      expect_equal(unname(points$y), unname(embedding[, 2L]))
    }
  }
  branch_args <- c(args, list(cell_color = "branch_selection"))
  shared <- do.call(PalantirTrajectoryPlot, branch_args)
  separate <- do.call(
    PalantirTrajectoryPlot,
    c(branch_args, list(trajectory_palette = "Set2"))
  )
  count_color_scales <- function(layers) {
    plot <- ggplot2::ggplot() + layers
    sum(vapply(
      plot$scales$scales,
      function(scale) {
        any(startsWith(scale$aesthetics, "colour"))
      },
      logical(1)
    ))
  }
  expect_equal(count_color_scales(shared), 1L)
  expect_equal(count_color_scales(separate), 2L)
  expect_error(
    do.call(PalantirTrajectoryPlot, c(args, list(cell_color = "absent"))),
    "cell_color"
  )
  expect_identical(object, original)
  for (value in c(-Inf, Inf, NA_real_)) {
    filtered <- object
    filtered$palantir_pseudotime[[1L]] <- value
    layers <- do.call(
      PalantirTrajectoryPlot,
      utils::modifyList(
        args,
        list(
          object = filtered,
          pseudotime_interval = c(-Inf, Inf)
        )
      )
    )
    expect_identical(
      rownames(layers$cell_layer[[1L]]$data),
      colnames(object)[-1L]
    )
  }
  for (has_seed in c(TRUE, FALSE)) {
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
      for (return_layer in c(FALSE, TRUE)) {
        expect_rng_restored(
          do.call(
            PalantirTrajectoryPlot,
            utils::modifyList(
              args,
              list(seed = 37, return_layer = return_layer)
            )
          ),
          has_seed,
          kind
        )
      }
      expect_rng_restored(
        expect_error(
          do.call(
            PalantirTrajectoryPlot,
            utils::modifyList(
              args,
              list(seed = 37, trajectory_method = "invalid")
            )
          ),
          "arg"
        ),
        has_seed,
        kind
      )
      expect_rng_restored(
        expect_error(
          do.call(
            PalantirTrajectoryPlot,
            utils::modifyList(
              args,
              list(seed = 37, theme_use = function() stop("theme failure"))
            )
          ),
          "theme failure"
        ),
        has_seed,
        kind
      )
    }
  }
})

test_that("flat Palantir branches do not interrupt fitted branches", {
  dat <- data.frame(
    x = seq_len(24),
    y = seq_len(24)^2,
    time = c(rep(0.25, 12), seq(0, 1, length.out = 12)),
    flat = rep(c(1, 0), each = 12),
    moving = rep(c(0, 1), each = 12),
    cell = paste0("cell", seq_len(24))
  )
  paths <- function(dat, branches, method, smooth) {
    dat$branch_selection <- palantir_branch_selection(dat, branches)
    palantir_trajectory_paths(
      dat,
      c("x", "y"),
      "time",
      c(0, 1),
      branches,
      0.8,
      6L,
      2L,
      smooth,
      1,
      method,
      0.75,
      20L,
      verbose = FALSE
    )
  }
  for (method in c("bin", "loess")) {
    expected <- paths(
      dat[dat$moving == 1, ],
      "moving",
      method,
      method == "loess"
    )
    for (i in list(seq_len(nrow(dat)), rev(seq_len(nrow(dat))))) {
      expect_identical(
        paths(dat[i, ], c("flat", "moving"), method, method == "loess"),
        expected
      )
    }
    expect_error(
      paths(dat[dat$flat == 1, ], "flat", method, method == "loess"),
      "No Palantir trajectories could be fitted"
    )
  }
})

test_that("PalantirTrajectoryPlot applies theme_blank and accelerates large-N loess", {
  skip_if_not_installed("ggnewscale")
  n <- 4000L
  time <- seq(0, 1, length.out = n)
  counts <- Matrix::Matrix(
    1L,
    nrow = 2L,
    ncol = n,
    sparse = TRUE,
    dimnames = list(c("g1", "g2"), paste0("c", seq_len(n)))
  )
  obj <- SeuratObject::CreateSeuratObject(counts)
  emb <- cbind(UMAP_1 = time * 10, UMAP_2 = sin(time * pi) * 5)
  rownames(emb) <- colnames(obj)
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    emb,
    key = "UMAP_",
    assay = "RNA"
  )
  obj$palantir_pseudotime <- time
  obj$BranchA_diff_potential <- 1 - time
  obj$BranchB_diff_potential <- time

  t0 <- proc.time()[["elapsed"]]
  p <- PalantirTrajectoryPlot(
    obj,
    reduction = "umap",
    trajectory_method = "loess",
    theme_use = "theme_blank",
    verbose = FALSE
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_lt(elapsed, 5)
  # theme_blank must inject its annotation_custom coordinate axes layer & blank panel background
  has_custom_annot <- any(vapply(
    p$layers,
    function(l) inherits(l$geom, "GeomCustomAnn"),
    logical(1)
  ))
  expect_true(has_custom_annot)
  built <- ggplot2::ggplot_build(p)
  expect_s3_class(ggplot2::ggplot_gtable(built), "gtable")
})
