make_velocity_plot_object <- function(n_cells = 6L) {
  counts <- matrix(
    1,
    nrow = 2,
    ncol = n_cells,
    dimnames = list(paste0("gene", 1:2), paste0("cell", seq_len(n_cells)))
  )
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  embedding <- cbind(
    UMAP_1 = seq(-1, 1, length.out = n_cells),
    UMAP_2 = stats::approx(
      seq_len(6),
      c(-1, -0.4, 0, 0.3, 0.7, 1),
      xout = seq(1, 6, length.out = n_cells)
    )$y
  )
  rownames(embedding) <- colnames(srt)
  velocity <- cbind(
    velocity_1 = rep(0.25, n_cells),
    velocity_2 = rep(0.1, n_cells)
  )
  rownames(velocity) <- colnames(srt)
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  srt[["stochastic_umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = velocity,
    key = "velocity_",
    assay = "RNA"
  )
  srt
}

test_that("vector projections preserve raw and grid arrow styles", {
  object <- make_velocity_plot_object(n_cells = 12L)
  object$time <- seq(0, 1, length.out = ncol(object))
  object$group <- factor(rep(c("A", "B"), each = 6L))
  original <- object
  embedding <- SeuratObject::Embeddings(object[["umap"]])
  default_segment <- ggplot2::ggplot_build(
    ggplot2::ggplot(data.frame(x = 0, y = 0)) +
      ggplot2::geom_segment(ggplot2::aes(x, y, xend = x + 1, yend = y + 1))
  )$data[[1L]]
  for (plotter in list(VelocityPlot, PseudotimeProjectionPlot)) {
    for (type in c("raw", "grid")) {
      for (group in list(NULL, "group")) {
        args <- list(
          object = object,
          reduction = "umap",
          plot_type = type,
          group.by = group,
          density = if (type == "raw") 1 else 0.15,
          n_neighbors = 3,
          min_mass = 0,
          return_layer = TRUE,
          verbose = FALSE
        )
        if (identical(plotter, PseudotimeProjectionPlot)) {
          args$time_key <- "time"
          args$method <- "gradient"
          args$label <- FALSE
        }
        layers <- do.call(plotter, args)
        expect_length(
          layers$velocity_layer,
          if (type == "raw" && !is.null(group)) 2L else 1L
        )
        arrow <- layers$velocity_layer[[1L]]$geom_params$arrow
        expect_identical(grid::unitType(arrow$length), "mm")
        expect_equal(as.numeric(arrow$length), 1.5)
        built <- ggplot2::ggplot_build(
          ggplot2::ggplot() + layers$velocity_layer
        )$data[[1L]]
        if (identical(plotter, VelocityPlot)) {
          expect_true(all(built$linewidth == if (type == "raw") 0.25 else 0.3))
          expect_true(all(built$alpha == if (type == "raw") 0.75 else 0.8))
          if (type == "raw") {
            expect_equal(built$xend, unname(embedding[, 1L]) + 0.25)
            expect_equal(built$yend, unname(embedding[, 2L]) + 0.1)
          }
        } else {
          expect_true(all(built$linewidth == default_segment$linewidth))
          expect_true(all(is.na(built$alpha)))
          if (type == "grid") {
            expect_identical(
              rownames(layers$cell_layer[[1L]]$data),
              colnames(object)
            )
          }
        }
        if (type == "grid" || is.null(group)) {
          expect_true(all(built$colour == "black"))
        } else {
          colors <- thisplot::palette_colors(object$group, palette = "Chinese")
          expect_equal(built$colour, unname(colors[as.character(object$group)]))
        }
      }
    }
  }
  expect_identical(object, original)
})

test_that("pseudotime projections align selected cells with the named neighbor graph", {
  object <- make_velocity_plot_object(n_cells = 8L)
  ids <- colnames(object)
  object$time <- seq_along(ids)
  object@meta.data[ids[5L], "time"] <- NA_real_
  chosen <- c(1L, 3L, 7L)
  target <- c(3L, 7L, 1L)
  graph <- Matrix::sparseMatrix(
    i = c(target, 2L, 5L, 5L),
    j = rep(chosen, 2L),
    x = c(rep(1, 3L), rep(.1, 3L)),
    dims = rep(length(ids), 2L),
    dimnames = list(ids, ids)
  )
  object@graphs$trajectory_nn <- SeuratObject::as.Graph(graph[
    rev(ids),
    rev(ids)
  ])
  p <- suppressWarnings(PseudotimeProjectionPlot(
    object,
    reduction = "umap",
    time_key = "time",
    method = "knn",
    graph_name = "trajectory_nn",
    k = 1L,
    density = 1,
    cells = ids[c(7L, 5L, 3L, 1L)],
    return_layer = TRUE,
    verbose = FALSE
  ))
  field <- p$velocity_layer[[1L]]$data
  embedding <- SeuratObject::Embeddings(object[["umap"]])
  direction <- embedding[target, , drop = FALSE] -
    embedding[chosen, , drop = FALSE]
  step <- sign(target - chosen) * mean(abs(target - chosen))
  expected <- direction * step / sqrt(rowSums(direction^2))
  expect_identical(rownames(field), ids[chosen])
  expect_equal(
    unname(as.matrix(field[, c("x", "y")])),
    unname(embedding[chosen, , drop = FALSE])
  )
  expect_equal(unname(as.matrix(field[, c("u", "v")])), unname(expected))
})

test_that("vector projection calls restore caller RNG", {
  skip_if_not_installed("withr")
  object <- make_velocity_plot_object(n_cells = 12L)
  object$time <- seq(0, 1, length.out = ncol(object))
  original <- object
  for (plotter in list(VelocityPlot, PseudotimeProjectionPlot)) {
    args <- list(
      object = object,
      reduction = "umap",
      plot_type = "raw",
      density = 0.5,
      n_neighbors = 3,
      seed = 37,
      verbose = FALSE
    )
    if (identical(plotter, PseudotimeProjectionPlot)) {
      args$time_key <- "time"
      args$method <- "gradient"
      args$label <- FALSE
    }
    for (has_seed in c(TRUE, FALSE)) {
      for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
        for (return_layer in c(FALSE, TRUE)) {
          expect_rng_restored(
            do.call(plotter, c(args, list(return_layer = return_layer))),
            has_seed,
            kind
          )
        }
        expect_rng_restored(
          expect_error(
            do.call(
              plotter,
              utils::modifyList(
                args,
                list(plot_type = "invalid")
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
              plotter,
              c(
                args,
                list(theme_use = function() stop("theme failure"))
              )
            ),
            "theme failure"
          ),
          has_seed,
          kind
        )
      }
    }
  }
  expect_identical(object, original)
})

test_that("pseudotime velocity uses only each valid prefix in a mixed neighborhood matrix", {
  x <- rbind(A = c(0, 0), B = c(1, 0), C = c(0, 1), D = c(2, 0))
  time <- c(0, 2, 3, 1)
  neighbors <- rbind(
    c(2L, 3L, NA, 4L),
    c(3L, -1L, 1L, 4L),
    c(NA, 2L, 3L, 4L),
    c(4L, 1L, NA, 3L)
  )
  prefix <- rbind(c(2L, 3L), c(3L, NA), c(NA_integer_, NA_integer_), c(4L, 1L))
  expected <- rbind(
    A = c(1, 1.5),
    B = c(-1, 1) / sqrt(2),
    C = c(0, 0),
    D = c(0.5, 0)
  )
  expect_identical(
    pseudotime_velocity_knn(x, time, neighbors, normalize = FALSE),
    expected
  )
  for (method in list(pseudotime_velocity_knn, pseudotime_velocity_gradient)) {
    expect_identical(method(x, time, neighbors), method(x, time, prefix))
  }
})

test_that("velocity filtering counts only cells with both RNA layers detected", {
  cells <- paste0("cell", seq_len(12))
  spliced <- rbind(
    disjoint = c(20, rep(0, 11)),
    overlap = c(12, 6, rep(0, 10)),
    atCutoff = c(10, 4, 0, 9, rep(0, 8)),
    broad = 2 + seq_len(12)
  )
  unspliced <- rbind(
    disjoint = c(0, 20, rep(0, 10)),
    overlap = c(9, 6, rep(0, 10)),
    atCutoff = c(10, 6, rep(0, 10)),
    broad = 14 - seq_len(12)
  )
  colnames(spliced) <- colnames(unspliced) <- cells
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(
    spliced + unspliced
  ))
  object[["spliced"]] <- SeuratObject::CreateAssayObject(counts = spliced)
  object[["unspliced"]] <- SeuratObject::CreateAssayObject(counts = unspliced)
  embedding <- cbind(UMAP_1 = seq_along(cells), UMAP_2 = sin(seq_along(cells)))
  rownames(embedding) <- cells
  object[["umap"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  selected <- function(filter, minimum) {
    res <- suppressWarnings(RunSCVELO(
      object,
      backend = "cpp",
      mode = "deterministic",
      linear_reduction = "umap",
      nonlinear_reduction = "umap",
      n_neighbors = 4L,
      filter_genes = filter,
      min_shared_counts = minimum,
      cores = 1L,
      show_plot = FALSE,
      compute_terminal_states = FALSE,
      compute_pseudotime = FALSE,
      verbose = FALSE
    ))
    res@tools$SCVELO$features
  }
  expect_identical(selected(TRUE, 30L), rownames(spliced)[-1L])
  expect_identical(selected(TRUE, 31L), rownames(spliced)[c(2L, 4L)])
  expect_identical(selected(TRUE, 0L), rownames(spliced))
  expect_identical(selected(FALSE, 30L), rownames(spliced))
})

test_that("scVelo stochastic gamma honours the reference percentile mask", {
  set.seed(12)
  n_cells <- 150L
  n_genes <- 6L

  reference_gamma <- function(expr_s, expr_u, expr_ss, expr_us, masked = TRUE) {
    vapply(
      seq_len(n_genes),
      function(g) {
        s <- expr_s[g, ]
        u <- expr_u[g, ]
        var_ss <- 2 * expr_ss[g, ] - s
        cov_us <- 2 * expr_us[g, ] + u
        std0 <- function(x) sqrt(mean((x - mean(x))^2))

        s_norm <- s / max(s, 1e-3)
        u_norm <- u / max(u, 1e-3)
        normalized <- s_norm + u_norm
        det_keep <- if (masked) {
          normalized >= stats::quantile(normalized, 0.95)
        } else {
          rep(TRUE, length(normalized))
        }
        gamma_det <- sum(s[det_keep] * u[det_keep]) / sum(s[det_keep]^2)
        if (!is.finite(gamma_det) || gamma_det < 0) {
          gamma_det <- 0
        }

        res_std <- std0(u - gamma_det * s)
        if (!is.finite(res_std) || res_std < 1e-8) {
          return(gamma_det)
        }

        gamma2 <- sum(var_ss * cov_us) / max(sum(var_ss^2), 1e-12)
        res2_std <- std0(cov_us - gamma2 * var_ss)
        if (!is.finite(res2_std) || res2_std < 1e-8) {
          res2_std <- 1
        }
        keep <- if (masked) {
          normalized >= stats::quantile(normalized, 0.95) |
            s >= stats::quantile(s, 0.95)
        } else {
          rep(TRUE, length(s))
        }
        x1 <- ifelse(keep, s / res_std, 0)
        y1 <- ifelse(keep, u / res_std, 0)
        x2 <- var_ss / res2_std
        y2 <- cov_us / res2_std
        den <- sum(x1^2) + sum(x2^2)
        if (den <= 1e-12) 0 else (sum(x1 * y1) + sum(x2 * y2)) / den
      },
      numeric(1)
    )
  }

  Ms <- matrix(0, n_genes, n_cells)
  Mu <- matrix(0, n_genes, n_cells)
  Mss <- matrix(0, n_genes, n_cells)
  Mus <- matrix(0, n_genes, n_cells)
  for (g in seq_len(n_genes)) {
    s <- stats::rgamma(n_cells, shape = 2, rate = 1)
    u <- 0.7 * s + stats::rnorm(n_cells, 0, 0.4)
    Ms[g, ] <- s
    Mu[g, ] <- u
    Mss[g, ] <- s^2 * 1.1
    Mus[g, ] <- s * u * 0.9
  }

  actual <- scanpy_stochastic_cpp(
    Ms = Ms,
    Mu = Mu,
    Mss = Mss,
    Mus = Mus
  )

  reference <- reference_gamma(Ms, Mu, Mss, Mus, masked = TRUE)
  unmasked <- reference_gamma(Ms, Mu, Mss, Mus, masked = FALSE)
  expect_gt(max(abs(reference - unmasked)), 1e-6)
  expect_close_to_reference(actual$gamma, reference, atol = 1e-10, rtol = 1e-8)
})

test_that("RunSCVELO rejects transition matrices beyond max_dense_gib", {
  expect_error(
    assert_cpp_dense_budget(
      n_rows = 50000L,
      n_cols = 50000L,
      copies = 2,
      max_dense_gib = 8,
      context = "RunSCVELO(backend = \"cpp\")"
    ),
    "dense"
  )
  expect_silent(
    assert_cpp_dense_budget(
      n_rows = 2000L,
      n_cols = 2000L,
      copies = 2,
      max_dense_gib = 8,
      context = "RunSCVELO(backend = \"cpp\")"
    )
  )
})

test_that("scVelo terminal states and pseudotime match an independent dense solve", {
  set.seed(23)
  n_cells <- 70L
  n_dims <- 4L
  knn_k <- 8L
  embedding <- matrix(stats::rnorm(n_cells * n_dims), n_cells, n_dims)
  velocity_embedding <- matrix(stats::rnorm(n_cells * n_dims), n_cells, n_dims)
  knn_idx <- t(vapply(
    seq_len(n_cells),
    function(i) {
      d <- sqrt(rowSums(
        (embedding - matrix(embedding[i, ], n_cells, n_dims, byrow = TRUE))^2
      ))
      order(d)[seq_len(knn_k)]
    },
    integer(knn_k)
  ))

  graph <- scanpy_velocity_graph_cpp(
    Ms = matrix(stats::rnorm(2L * n_cells), nrow = 2L),
    Mu = matrix(stats::rnorm(2L * n_cells), nrow = 2L),
    residual = matrix(stats::rnorm(2L * n_cells), nrow = 2L),
    knn_idx = knn_idx,
    n_neighbors_velo = knn_k,
    sqrt_transform = FALSE,
    n_recurse_neighbors = 1L,
    n_threads = 1L
  )
  args <- list(
    graph_rows = graph$velocity_graph_rows,
    graph_cols = graph$velocity_graph_cols,
    graph_vals = graph$velocity_graph_vals,
    graph_neg_rows = graph$velocity_graph_neg_rows,
    graph_neg_cols = graph$velocity_graph_neg_cols,
    graph_neg_vals = graph$velocity_graph_neg_vals,
    knn_idx = knn_idx
  )

  eigen_oriented <- function(backward, scale = 10) {
    A <- matrix(0, n_cells, n_cells)
    for (k in seq_along(args$graph_rows)) {
      i <- args$graph_rows[k] + 1L
      j <- args$graph_cols[k] + 1L
      A[i, j] <- A[i, j] + expm1(args$graph_vals[k] * scale)
    }
    for (k in seq_along(args$graph_neg_rows)) {
      i <- args$graph_neg_rows[k] + 1L
      j <- args$graph_neg_cols[k] + 1L
      A[i, j] <- A[i, j] + exp(args$graph_neg_vals[k] * scale)
    }
    oriented <- if (backward) t(A) else A
    rs <- rowSums(oriented)
    for (i in seq_len(n_cells)) {
      if (rs[i] > 1e-12 && is.finite(rs[i])) {
        oriented[i, ] <- oriented[i, ] / rs[i]
      }
    }
    t(oriented)
  }

  leading_components <- function(E, eps = 1e-3, k = 10L) {
    eig <- eigen(E, symmetric = FALSE)
    values <- Re(eig$values)
    keep <- which(is.finite(values))
    keep <- keep[order(values[keep], decreasing = TRUE)][seq_len(min(
      k,
      length(keep)
    ))]
    keep <- keep[values[keep] >= 1 - eps]
    if (length(keep) == 0L) {
      return(matrix(0, nrow(E), 0L))
    }
    out <- matrix(0, nrow(E), length(keep))
    for (c in seq_along(keep)) {
      values_abs <- abs(eig$vectors[, keep[c]])
      lower <- stats::quantile(values_abs, 0.02, names = FALSE)
      upper <- stats::quantile(values_abs, 0.98, names = FALSE)
      v <- ifelse(values_abs < lower, 0, pmin(values_abs, upper))
      if (max(v) > 0) {
        v <- v / max(v)
      }
      out[, c] <- v
    }
    out
  }

  smooth <- function(score) {
    vapply(
      seq_len(n_cells),
      function(i) {
        nb <- sort(unique(c(i, knn_idx[i, ])))
        mean(score[nb])
      },
      numeric(1)
    )
  }
  clip_scale <- function(x) {
    sorted <- sort(x[is.finite(x)])
    upper <- sorted[min(
      length(sorted),
      floor(0.98 * (length(sorted) - 1L)) + 1L
    )]
    out <- pmax(0, pmin(x, upper))
    rng <- max(out) - min(out)
    if (rng > 1e-12) {
      out <- (out - min(out)) / rng
    }
    out
  }

  ts <- do.call(scanpy_terminal_states_graph_cpp, args)
  expect_length(ts$root_cells, n_cells)
  expect_true(all(is.finite(ts$root_cells)))
  expect_true(all(ts$root_cells >= 0 & ts$root_cells <= 1))
  expect_lte(ts$n_root_regions, 10L)
  expect_lte(ts$n_end_regions, 10L)

  ref_roots <- clip_scale(smooth(rowSums(leading_components(eigen_oriented(
    TRUE
  )))))
  ref_ends <- clip_scale(smooth(rowSums(leading_components(eigen_oriented(
    FALSE
  )))))
  expect_close_to_reference(ts$root_cells, ref_roots, atol = 1e-6, rtol = 1e-6)
  expect_close_to_reference(ts$end_points, ref_ends, atol = 1e-6, rtol = 1e-6)

  pt <- do.call(
    scanpy_pseudotime_graph_cpp,
    c(
      args,
      list(root_cells = ts$root_cells, end_points = ts$end_points, n_dcs = 10L)
    )
  )
  expect_length(pt$pseudotime, n_cells)
  expect_true(all(is.finite(pt$pseudotime)))
  expect_true(all(pt$pseudotime >= 0 & pt$pseudotime <= 1))
  expect_true(pt$root_cell >= 1L && pt$root_cell <= n_cells)
  expect_true(pt$end_cell >= 1L && pt$end_cell <= n_cells)
  expect_identical(dim(pt$diffusion_components), c(n_cells, 10L))

  direct <- scanpy_pseudotime_cpp(
    velocity_embedding = velocity_embedding,
    embedding = embedding,
    knn_idx = knn_idx,
    root_cells = ts$root_cells,
    end_points = ts$end_points,
    n_neighbors_velo = knn_k
  )
  expect_length(direct$pseudotime, n_cells)
  expect_true(all(is.finite(direct$pseudotime)))
  expect_true(all(direct$pseudotime >= 0 & direct$pseudotime <= 1))
})
