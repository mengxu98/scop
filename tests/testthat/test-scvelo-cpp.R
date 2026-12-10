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
      seq_len(6), c(-1, -0.4, 0, 0.3, 0.7, 1),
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
          object = object, reduction = "umap", plot_type = type,
          group.by = group, density = if (type == "raw") 1 else 0.15,
          n_neighbors = 3, min_mass = 0, return_layer = TRUE, verbose = FALSE
        )
        if (identical(plotter, PseudotimeProjectionPlot)) {
          args$time_key <- "time"
          args$method <- "gradient"
          args$label <- FALSE
        }
        layers <- do.call(plotter, args)
        expect_length(layers$velocity_layer, if (type == "raw" && !is.null(group)) 2L else 1L)
        arrow <- layers$velocity_layer[[1L]]$geom_params$arrow
        expect_identical(grid::unitType(arrow$length), "mm")
        expect_equal(as.numeric(arrow$length), 1.5)
        built <- ggplot2::ggplot_build(ggplot2::ggplot() + layers$velocity_layer)$data[[1L]]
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
            expect_identical(rownames(layers$cell_layer[[1L]]$data), colnames(object))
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
  object@graphs$trajectory_nn <- SeuratObject::as.Graph(graph[rev(ids), rev(ids)])
  p <- suppressWarnings(PseudotimeProjectionPlot(
    object, reduction = "umap", time_key = "time", method = "knn",
    graph_name = "trajectory_nn", k = 1L, density = 1,
    cells = ids[c(7L, 5L, 3L, 1L)], return_layer = TRUE, verbose = FALSE
  ))
  field <- p$velocity_layer[[1L]]$data
  embedding <- SeuratObject::Embeddings(object[["umap"]])
  direction <- embedding[target, , drop = FALSE] - embedding[chosen, , drop = FALSE]
  step <- sign(target - chosen) * mean(abs(target - chosen))
  expected <- direction * step / sqrt(rowSums(direction^2))
  expect_identical(rownames(field), ids[chosen])
  expect_equal(unname(as.matrix(field[, c("x", "y")])), unname(embedding[chosen, , drop = FALSE]))
  expect_equal(unname(as.matrix(field[, c("u", "v")])), unname(expected))
})

test_that("vector projection calls restore caller RNG", {
  skip_if_not_installed("withr")
  object <- make_velocity_plot_object(n_cells = 12L)
  object$time <- seq(0, 1, length.out = ncol(object))
  original <- object
  for (plotter in list(VelocityPlot, PseudotimeProjectionPlot)) {
    args <- list(
      object = object, reduction = "umap", plot_type = "raw", density = 0.5,
      n_neighbors = 3, seed = 37, verbose = FALSE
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
            has_seed, kind
          )
        }
        expect_rng_restored(
          expect_error(do.call(plotter, utils::modifyList(args,
            list(plot_type = "invalid")
          )), "arg"),
          has_seed, kind
        )
        expect_rng_restored(
          expect_error(do.call(plotter, c(args,
            list(theme_use = function() stop("theme failure"))
          )), "theme failure"),
          has_seed, kind
        )
      }
    }
  }
  expect_identical(object, original)
})

test_that("pseudotime velocity uses only each valid prefix in a mixed neighborhood matrix", {
  x <- rbind(A = c(0, 0), B = c(1, 0), C = c(0, 1), D = c(2, 0))
  time <- c(0, 2, 3, 1)
  neighbors <- rbind(c(2L, 3L, NA, 4L), c(3L, -1L, 1L, 4L),
                     c(NA, 2L, 3L, 4L), c(4L, 1L, NA, 3L))
  prefix <- rbind(c(2L, 3L), c(3L, NA), c(NA_integer_, NA_integer_), c(4L, 1L))
  expected <- rbind(A = c(1, 1.5), B = c(-1, 1) / sqrt(2),
                   C = c(0, 0), D = c(0.5, 0))
  expect_identical(pseudotime_velocity_knn(x, time, neighbors, normalize = FALSE), expected)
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
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(spliced + unspliced))
  object[["spliced"]] <- SeuratObject::CreateAssayObject(counts = spliced)
  object[["unspliced"]] <- SeuratObject::CreateAssayObject(counts = unspliced)
  embedding <- cbind(UMAP_1 = seq_along(cells), UMAP_2 = sin(seq_along(cells)))
  rownames(embedding) <- cells
  object[["umap"]] <- SeuratObject::CreateDimReducObject(embedding, key = "UMAP_", assay = "RNA")
  selected <- function(filter, minimum) {
    res <- suppressWarnings(RunSCVELO(object, backend = "cpp", mode = "deterministic",
      linear_reduction = "umap", nonlinear_reduction = "umap", n_neighbors = 4L,
      filter_genes = filter, min_shared_counts = minimum, cores = 1L, show_plot = FALSE,
      compute_terminal_states = FALSE, compute_pseudotime = FALSE, verbose = FALSE))
    res@tools$SCVELO$features
  }
  expect_identical(selected(TRUE, 30L), rownames(spliced)[-1L])
  expect_identical(selected(TRUE, 31L), rownames(spliced)[c(2L, 4L)])
  expect_identical(selected(TRUE, 0L), rownames(spliced))
  expect_identical(selected(FALSE, 30L), rownames(spliced))
})
