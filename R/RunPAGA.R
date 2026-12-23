#' @title Run PAGA analysis
#'
#' @description
#' Graph-based inference of cellular trajectories.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunCellRank
#' @inheritParams scop-params
#' @param backend Backend used to compute PAGA. `"python"` keeps the original
#' scanpy workflow and remains the default. `"cpp"` uses the package C++
#' implementation for the standard connectivity graph and tree, plus an
#' approximate R igraph layout stored in `paga$pos`.
#' All arguments stay on the selected backend; the C++ backend never switches
#' the C++ implementation never switches to Python implicitly.
#' @param use_rna_velocity Whether to use RNA velocity for PAGA analysis.
#' @param vkey RNA velocity data to use if `use_rna_velocity` is `TRUE`.
#' Default is `"stochastic"`. If the corresponding velocity embedding is not
#' found, falls back to the scVelo convention (e.g. `velocity_umap`), which is
#' what an object converted from an AnnData (via [adata_to_srt]) contains.
#' @param embedded_with_PAGA Whether to embed data using PAGA layout.
#' @param paga_layout The layout for plotting PAGA graph.
#' See \href{https://scanpy.readthedocs.io/en/stable/tutorials/plotting/advanced.html#paga}{layout} param in `scanpy.pl.paga` function.
#' @param threshold The threshold for plotting PAGA graph.
#' Edges for weights below this threshold will not be drawn.
#' @param point_size The point size for plotting.
#' @param infer_pseudotime Whether to infer pseudotime.
#' When `backend = "python"`, scanpy DPT stores per-cell values in
#' `meta.data$dpt_pseudotime`. When `backend = "cpp"`, group-level pseudotime
#' is stored in `srt@tools[["PAGA"]]$pseudotime` and per-cell values are also
#' written to `meta.data$dpt_pseudotime`.
#' @param root_group The group to use as the root for pseudotime inference.
#' @param root_cell The cell to use as the root for pseudotime inference.
#' @param n_dcs The number of diffusion components to use for pseudotime inference.
#' @param n_branchings Number of branchings to detect.
#' @param min_group_size The minimum size of a group (as a fraction of the total number of cells) to consider it as a potential branching point.
#'
#' @seealso
#' [PAGAPlot], [CellDimPlot], [RunSCVELO]
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunPAGA(
#'   pancreas_sub,
#'   assay_x = "RNA",
#'   group.by = "SubCellType",
#'   linear_reduction = "PCA",
#'   nonlinear_reduction = "UMAP",
#'   backend = "cpp"
#' )
#' PAGAPlot(pancreas_sub, reduction = "UMAP")
#'
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "UMAP",
#'   paga = pancreas_sub@tools[["PAGA"]]
#' )
RunPAGA <- function(
  object = NULL,
  adata = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  group.by = NULL,
  linear_reduction = NULL,
  nonlinear_reduction = NULL,
  basis = NULL,
  n_pcs = 30,
  n_neighbors = 30,
  use_rna_velocity = FALSE,
  vkey = "stochastic",
  embedded_with_PAGA = FALSE,
  paga_layout = "fr",
  threshold = 0.1,
  point_size = 20,
  infer_pseudotime = FALSE,
  root_group = NULL,
  root_cell = NULL,
  n_dcs = 10,
  n_branchings = 0,
  min_group_size = 0.01,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "on data",
  cores = 1,
  show_plot = FALSE,
  save_plot = FALSE,
  plot_format = c("pdf", "png", "svg"),
  plot_dpi = 300,
  plot_prefix = "paga",
  dirpath = "./paga",
  backend = c("python", "cpp"),
  return_seurat = !is.null(srt),
  verbose = TRUE,
  srt = NULL
) {
  n_neighbors_missing <- missing(n_neighbors)
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  backend <- match.arg(backend)
  plot_format <- match.arg(plot_format)

  if (all(is.null(srt), is.null(adata))) {
    log_message(
      "One of {.arg srt} or {.arg adata} must be provided",
      message_type = "error"
    )
  }
  if (is.null(group.by)) {
    log_message(
      "{.arg group.by} must be provided",
      message_type = "error"
    )
  }
  if (!is.null(srt)) {
    if (is.null(linear_reduction)) {
      linear_reduction <- DefaultReduction(srt)
    } else {
      linear_reduction <- DefaultReduction(srt, pattern = linear_reduction)
    }

    if (is.null(nonlinear_reduction)) {
      nonlinear_reduction <- DefaultReduction(srt)
    } else {
      nonlinear_reduction <- DefaultReduction(
        srt,
        pattern = nonlinear_reduction
      )
    }
  }

  if (identical(backend, "cpp")) {
    if (is.null(srt)) {
      log_message(
        "{.arg backend = 'cpp'} requires {.arg srt}; use {.arg backend = 'python'} for AnnData input",
        message_type = "error"
      )
    }
    if (!isTRUE(return_seurat)) {
      log_message(
        "{.arg backend = 'cpp'} returns a {.cls Seurat} object only",
        message_type = "error"
      )
    }
    srt <- run_paga_cpp(
      srt = srt,
      group.by = group.by,
      linear_reduction = linear_reduction,
      nonlinear_reduction = nonlinear_reduction,
      n_pcs = n_pcs,
      n_neighbors = n_neighbors,
      paga_layout = paga_layout,
      threshold = threshold,
      cores = cores,
      infer_pseudotime = infer_pseudotime,
      root_group = root_group,
      root_cell = root_cell,
      n_dcs = n_dcs,
      n_branchings = n_branchings,
      min_group_size = min_group_size,
      use_rna_velocity = use_rna_velocity,
      vkey = vkey,
      embedded_with_PAGA = embedded_with_PAGA,
      assay_x = assay_x,
      n_neighbors_missing = n_neighbors_missing,
      verbose = verbose
    )
    if (isTRUE(show_plot) || isTRUE(save_plot)) {
      plot <- PAGAPlot(srt, reduction = nonlinear_reduction)
      if (isTRUE(show_plot)) {
        print(plot)
      }
      if (isTRUE(save_plot)) {
        dir.create(dirpath, recursive = TRUE, showWarnings = FALSE)
        ggplot2::ggsave(
          filename = file.path(dirpath, paste0(plot_prefix, ".", plot_format)),
          plot = plot,
          dpi = plot_dpi
        )
      }
    }
    return(srt)
  }

  PrepareEnv(modules = "scanpy", verbose = verbose)

  args <- mget(names(formals()))
  args <- runner_python_arguments(args, parent.frame())

  args[["legend_loc"]] <- legend.position
  args[["n_jobs"]] <- cores
  args[["save"]] <- save_plot
  args[["dpi"]] <- plot_dpi
  args[["fileprefix"]] <- plot_prefix

  params <- c(
    "srt",
    "object",
    "assay_x",
    "layer_x",
    "assay_y",
    "layer_y",
    "return_seurat",
    "palette",
    "palcolor",
    "save_plot",
    "plot_dpi",
    "plot_prefix",
    "legend.position",
    "cores",
    "backend"
  )
  args <- args[!names(args) %in% params]

  if (!is.null(srt)) {
    args[["adata"]] <- srt_to_adata(
      object = srt,
      assay_x = assay_x,
      layer_x = layer_x,
      assay_y = assay_y,
      layer_y = layer_y,
      prepare_env = FALSE
    )
  }
  if ("group.by" %in% names(args)) {
    args[["group_by"]] <- args[["group.by"]]
    args[["group.by"]] <- NULL
  }
  groups <- py_to_r2(args[["adata"]]$obs)[[group.by]]
  args[["palette"]] <- palette_colors(
    levels(groups) %||% unique(groups),
    palette = palette,
    palcolor = palcolor
  )

  functions <- import_bundled_python("functions", convert = TRUE)
  log_message("Running {.pkg PAGA} analysis...", verbose = verbose)
  adata <- do.call(functions$PAGA, args)
  log_message(
    "{.pkg PAGA} analysis completed",
    message_type = "success",
    verbose = verbose
  )

  if (isTRUE(return_seurat)) {
    srt_out <- adata_to_srt(adata)
    if (is.null(srt)) {
      srt_final <- srt_out
    } else {
      srt_out1 <- srt_append(
        srt_raw = srt,
        srt_append = srt_out
      )
      srt_final <- srt_append(
        srt_raw = srt_out1,
        srt_append = srt_out,
        pattern = "(paga)|(distances)|(connectivities)|(draw_graph)",
        overwrite = TRUE,
        verbose = FALSE
      )
    }
    paga_res <- srt_final@misc[["paga"]]
    if (!is.null(paga_res)) {
      if (is.null(paga_res[["groups"]])) {
        paga_res[["groups"]] <- group.by
      }
      paga_res[["backend"]] <- "python"
      srt_final@tools[["PAGA"]] <- paga_res
      srt_final@misc[["paga"]] <- NULL
    }
    return(srt_final)
  } else {
    return(adata)
  }
}

run_paga_cpp <- function(
  srt,
  group.by,
  linear_reduction,
  nonlinear_reduction = NULL,
  n_pcs,
  n_neighbors,
  paga_layout,
  threshold,
  cores,
  infer_pseudotime = FALSE,
  root_group = NULL,
  root_cell = NULL,
  n_dcs = 10,
  n_branchings = 0,
  min_group_size = 0.01,
  use_rna_velocity = FALSE,
  vkey = "stochastic",
  embedded_with_PAGA = FALSE,
  knn_override = NULL,
  assay_x = NULL,
  n_neighbors_missing = FALSE,
  verbose = TRUE
) {
  if (
    is.null(linear_reduction) || !linear_reduction %in% names(srt@reductions)
  ) {
    log_message(
      "{.arg linear_reduction} must identify an existing reduction for {.arg backend = 'cpp'}",
      message_type = "error"
    )
  }
  if (!group.by %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg group.by} {.val {group.by}} is not present in {.arg srt}",
      message_type = "error"
    )
  }

  groups <- srt@meta.data[[group.by]]
  if (!is.factor(groups)) {
    groups <- factor(groups)
    srt@meta.data[[group.by]] <- groups
  }
  if (nlevels(groups) < 2L) {
    log_message(
      "{.arg group.by} must contain at least two groups for {.fn RunPAGA}",
      message_type = "error"
    )
  }

  reused_graph <- NULL
  reused_graph_name <- NULL
  if (
    is.null(knn_override) &&
      !isTRUE(infer_pseudotime) &&
      !isTRUE(use_rna_velocity) &&
      !isTRUE(embedded_with_PAGA) &&
      length(srt@graphs) > 0L
  ) {
    cand_graphs <- unique(c(
      if (!is.null(assay_x) && nzchar(assay_x)) {
        paste0(assay_x, "_nn")
      } else {
        NULL
      },
      paste0(SeuratObject::DefaultAssay(srt), "_nn")
    ))
    cand_graphs <- cand_graphs[cand_graphs %in% names(srt@graphs)]
    for (g_nm in cand_graphs) {
      g_obj <- srt@graphs[[g_nm]]
      if (
        inherits(g_obj, "dgCMatrix") &&
          nrow(g_obj) == ncol(srt) &&
          ncol(g_obj) == ncol(srt) &&
          (is.null(rownames(g_obj)) ||
            identical(rownames(g_obj), colnames(srt))) &&
          (is.null(colnames(g_obj)) ||
            identical(colnames(g_obj), colnames(srt)))
      ) {
        avg_deg <- length(g_obj@x) / max(1, ncol(g_obj))
        if (
          isTRUE(n_neighbors_missing) ||
            abs(avg_deg - as.numeric(n_neighbors)) <= 1.0
        ) {
          reused_graph <- g_obj
          reused_graph_name <- g_nm
          break
        }
      }
    }
  }

  if (!is.null(reused_graph)) {
    knn_k <- max(
      1L,
      as.integer(round(length(reused_graph@x) / max(1, ncol(reused_graph)))) -
        1L
    )
    dims_use <- seq_len(min(
      as.integer(n_pcs),
      ncol(srt@reductions[[linear_reduction]]@cell.embeddings)
    ))
    log_message(
      "Running {.pkg PAGA} reusing precomputed neighbor graph {.val {reused_graph_name}}",
      verbose = verbose
    )
    paga <- paga_connectivities_sparse_cpp(
      graph = reused_graph,
      groups = as.integer(groups),
      n_groups = nlevels(groups)
    )
  } else {
    if (!is.null(knn_override)) {
      log_message(
        "Using externally-provided KNN graph for parity comparison",
        verbose = verbose
      )
      knn <- knn_override
      knn_k <- ncol(knn[["idx"]])
      dims_use <- NULL
    } else {
      embedding <- srt@reductions[[linear_reduction]]@cell.embeddings
      if (nrow(embedding) != ncol(srt)) {
        log_message(
          "{.arg linear_reduction} embeddings must contain one row per cell",
          message_type = "error"
        )
      }
      dims_use <- seq_len(min(as.integer(n_pcs), ncol(embedding)))
      embedding <- as.matrix(embedding[, dims_use, drop = FALSE])
      storage.mode(embedding) <- "double"

      knn_k <- max(1L, min(as.integer(n_neighbors) - 1L, nrow(embedding) - 1L))
      n_thr <- normalize_thread_count(cores)
      log_message(
        "Running {.pkg PAGA} using {.val {knn_k}} exact Euclidean neighbors",
        verbose = verbose
      )
      knn <- exact_knn_d64_cpp(
        data = embedding,
        k = knn_k,
        exclude_self = TRUE,
        cores = n_thr
      )
      if (is.null(knn)) {
        knn <- find_knn(
          reference = embedding,
          k = knn_k,
          metric = "euclidean",
          exclude_self = TRUE,
          cores = n_thr
        )
      }
    }
    paga <- paga_connectivities_cpp(
      knn_idx = knn[["idx"]],
      groups = as.integer(groups),
      n_groups = nlevels(groups)
    )
  }
  group_levels <- levels(groups)
  for (nm in c("connectivities", "connectivities_tree")) {
    dimnames(paga[[nm]]) <- list(NULL, NULL)
  }
  names(paga[["group_sizes"]]) <- group_levels
  pos <- paga_layout_igraph(
    connectivities = paga[["connectivities"]],
    connectivities_tree = paga[["connectivities_tree"]],
    layout = paga_layout,
    threshold = threshold
  )

  previous_cell_dpt <- srt@tools[["PAGA"]]$dpt_pseudotime
  srt@tools[["PAGA"]] <- list(
    connectivities = paga[["connectivities"]],
    connectivities_tree = paga[["connectivities_tree"]],
    groups = group.by,
    pos = pos,
    backend = "cpp",
    implementation = list(
      exact_reference = FALSE,
      scope = "connectivity graph and tree with an approximate R layout"
    ),
    parameters = list(
      linear_reduction = linear_reduction,
      n_pcs = length(dims_use),
      n_neighbors = as.integer(n_neighbors),
      knn_k = knn_k,
      paga_layout = paga_layout,
      threshold = threshold,
      layout_engine = "igraph_r_approximate",
      connectivity_engine = "cpp_exact",
      tree_engine = "cpp_exact",
      layout_seed = 0L
    )
  )
  srt@misc[[paste0(group.by, "_sizes")]] <- as.numeric(paga[["group_sizes"]])
  names(srt@misc[[paste0(group.by, "_sizes")]]) <- group_levels

  if (isTRUE(infer_pseudotime)) {
    root_grp <- if (!is.null(root_group)) {
      match(root_group, group_levels)
    } else if (!is.null(root_cell)) {
      match(as.character(srt@meta.data[[root_cell, group.by]]), group_levels)
    } else {
      1L
    }
    if (anyNA(root_grp) || length(root_grp) == 0L) {
      root_grp <- 1L
    }

    dpt <- paga_diffusion_pseudotime_cpp(
      connectivities = paga[["connectivities"]],
      root_group = as.integer(root_grp),
      n_dcs = as.integer(n_dcs),
      n_branchings = as.integer(n_branchings),
      group_sizes = as.numeric(paga[["group_sizes"]]),
      min_group_size = min_group_size
    )
    names(dpt$pseudotime) <- group_levels
    srt@tools[["PAGA"]]$pseudotime <- dpt$pseudotime
    srt@tools[["PAGA"]]$diffusion_components <- dpt$diffusion_components
    srt@tools[["PAGA"]]$diffusion_eigenvalues <- dpt$diffusion_eigenvalues
    srt@tools[["PAGA"]]$root_group <- dpt$root_group
    srt@tools[["PAGA"]]$parameters$n_dcs <- n_dcs
    srt@tools[["PAGA"]]$parameters$infer_pseudotime <- TRUE
    srt@tools[["PAGA"]]$parameters$n_branchings <- n_branchings
    log_message(
      "{.pkg PAGA} diffusion pseudotime computed (root: {.val {group_levels[root_grp]}})",
      message_type = "success",
      verbose = verbose
    )

    root_grp_idx <- as.integer(root_grp[[1L]])
    if (anyNA(root_grp_idx) || root_grp_idx < 1L) {
      root_grp_idx <- 1L
    }
    dpt_embedding <- if (
      !is.null(nonlinear_reduction) &&
        nonlinear_reduction %in% names(srt@reductions)
    ) {
      as.matrix(srt@reductions[[nonlinear_reduction]]@cell.embeddings)
    } else if (exists("embedding", inherits = FALSE)) {
      embedding
    } else {
      emb <- as.matrix(srt@reductions[[linear_reduction]]@cell.embeddings)
      if (!is.null(dims_use)) {
        emb <- emb[, dims_use, drop = FALSE]
      }
      emb
    }
    storage.mode(dpt_embedding) <- "double"
    dpt_embedding_2d <- dpt_embedding[,
      seq_len(min(2L, ncol(dpt_embedding))),
      drop = FALSE
    ]

    root_cell_idx <- if (!is.null(root_cell) && root_cell %in% colnames(srt)) {
      match(root_cell, colnames(srt))
    } else {
      if (!is.null(root_cell)) {
        log_message(
          "{.arg root_cell} {.val {root_cell}} not found; selecting root from {.arg root_group}",
          message_type = "warning",
          verbose = verbose
        )
      }
      as.integer(
        paga_root_cell_cpp(
          embedding = dpt_embedding_2d,
          groups = as.integer(groups),
          root_group = root_grp_idx
        )[[1L]]
      )
    }

    n_cells <- ncol(srt)
    dpt_count <- as.integer(n_dcs)
    allow_dense <- paga_allow_cell_dpt(n_cells)
    allow_sparse <- isTRUE(
      length(dpt_count) == 1L &&
        dpt_count > 0L &&
        dpt_count < n_cells - 1L &&
        n_cells * max(2 * dpt_count + 1, 20) <= 4e7 &&
        length(knn[["idx"]]) <= 1e7
    )
    dpt_cell <- NULL
    if (allow_dense || allow_sparse) {
      check_r("RSpectra", verbose = FALSE)
      if (allow_sparse) {
        dpt_cell <- tryCatch(
          paga_sparse_cell_dpt_cpp(
            knn[["idx"]],
            knn[["dist"]],
            root_cell_idx,
            dpt_count
          ),
          error = function(e) NULL
        )
      }
      if (is.null(dpt_cell) && allow_dense) {
        connectivities <- gauss_connectivities_cpp(knn[["idx"]], knn[["dist"]])
        dpt_cell <- dpt_from_connectivities_cpp(
          connectivities,
          root_cell_idx,
          dpt_count
        )
      }
    }
    if (length(dpt_cell)) {
      dpt_cell_pt <- as.numeric(dpt_cell[["pseudotime"]])
      names(dpt_cell_pt) <- colnames(srt)
      srt[["dpt_pseudotime"]] <- dpt_cell_pt
      srt@tools[["PAGA"]]$dpt_pseudotime <- dpt_cell_pt
      srt@tools[["PAGA"]]$cell_diffusion_components <- dpt_cell[[
        "diffusion_components"
      ]]
      srt@tools[["PAGA"]]$cell_diffusion_eigenvalues <- dpt_cell[[
        "diffusion_eigenvalues"
      ]]
      srt@tools[["PAGA"]]$dpt_root_cell <- colnames(srt)[root_cell_idx]
      log_message(
        "{.pkg PAGA} cell-level {.val dpt_pseudotime} written to {.field meta.data} (root cell: {.val {colnames(srt)[root_cell_idx]}})",
        message_type = "success",
        verbose = verbose
      )
    } else {
      if (
        !is.null(previous_cell_dpt) &&
          identical(names(previous_cell_dpt), colnames(srt)) &&
          identical(
            unname(previous_cell_dpt),
            srt@meta.data[["dpt_pseudotime"]]
          )
      ) {
        srt[["dpt_pseudotime"]] <- NULL
      }
      log_message(
        paste0(
          "{.pkg PAGA} skipped cell-level {.val dpt_pseudotime} because the ",
          "diffusion calculation did not fit the supported size or solver limits; ",
          "group-level pseudotime remains available."
        ),
        message_type = "warning",
        verbose = verbose
      )
    }
    root_cells <- paga_root_cell_cpp(
      embedding = dpt_embedding_2d,
      groups = as.integer(groups),
      root_group = root_grp_idx
    )
    srt@tools[["PAGA"]]$root_cells <- root_cells
  }

  if (
    isTRUE(embedded_with_PAGA) &&
      !is.null(nonlinear_reduction) &&
      nonlinear_reduction %in% names(srt@reductions)
  ) {
    current <- as.matrix(srt@reductions[[nonlinear_reduction]]@cell.embeddings)
    cells <- colnames(srt)
    if (!identical(rownames(current), cells)) {
      current <- current[cells, , drop = FALSE]
    }
    centers <- rowsum(current, groups)
    center_groups <- match(rownames(centers), group_levels)
    centers <- sweep(centers, 1L, paga[["group_sizes"]][center_groups], "/")
    offsets <- current -
      centers[match(as.character(groups), rownames(centers)), , drop = FALSE]
    scale <- fast_col_sds(offsets)
    scale[!is.finite(scale) | scale == 0] <- 1
    embedded <- pos[as.integer(groups), , drop = FALSE] +
      sweep(
        offsets[, seq_len(min(2L, ncol(offsets))), drop = FALSE],
        2L,
        scale,
        "/"
      ) *
        0.1
    colnames(embedded) <- paste0("PAGA_", seq_len(ncol(embedded)))
    rownames(embedded) <- colnames(srt)
    srt[["paga"]] <- SeuratObject::CreateDimReducObject(
      embeddings = embedded,
      assay = SeuratObject::DefaultAssay(srt),
      key = "PAGA_"
    )
    srt@tools[["PAGA"]]$parameters$embedded_with_PAGA <- TRUE
  }

  if (isTRUE(use_rna_velocity)) {
    vel_candidates <- unique(c(
      if (!is.null(nonlinear_reduction)) paste0(vkey, "_", nonlinear_reduction),
      paste0(vkey, "_velocity_embedding"),
      vkey,
      if (!is.null(nonlinear_reduction) && !identical(vkey, "velocity")) {
        paste0("velocity", "_", nonlinear_reduction)
      },
      if (!identical(vkey, "velocity")) "velocity_velocity_embedding"
    ))
    vel_key <- vel_candidates[vel_candidates %in% names(srt@reductions)][1]
    if (!vel_key %in% names(srt@reductions)) {
      log_message(
        "Velocity embedding for {.val {vkey}} not found; run {.fn RunSCVELO} first",
        message_type = "warning",
        verbose = verbose
      )
    } else {
      vel_emb <- srt@reductions[[vel_key]]@cell.embeddings
      storage.mode(vel_emb) <- "double"
      vel_trans <- paga_velocity_transitions_cpp(
        velocity_embedding = vel_emb,
        knn_idx = knn[["idx"]],
        groups = as.integer(groups),
        n_groups = nlevels(groups)
      )
      srt@tools[["PAGA"]]$velocity_transitions <- vel_trans[[
        "transitions_confidence"
      ]]
      srt@tools[["PAGA"]]$velocity_transitions_tree <- vel_trans[[
        "transitions_confidence_tree"
      ]]
      srt@tools[["PAGA"]]$velocity_group_sizes <- vel_trans[["group_sizes"]]
      names(vel_trans[["group_sizes"]]) <- group_levels
      log_message(
        "{.pkg PAGA} velocity transitions computed",
        message_type = "success",
        verbose = verbose
      )
    }
  }

  log_message(
    "{.pkg PAGA} cpp backend completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

paga_allow_cell_dpt <- function(n_cells, max_dense_cells = 4000L) {
  n_cells <- as.integer(n_cells[[1L]])
  max_dense_cells <- as.integer(max_dense_cells[[1L]])
  !is.na(n_cells) &&
    !is.na(max_dense_cells) &&
    max_dense_cells >= 2L &&
    n_cells >= 2L &&
    n_cells <= max_dense_cells
}

paga_layout_igraph <- function(
  connectivities,
  connectivities_tree = NULL,
  layout = "fr",
  threshold = 0.1
) {
  adj <- as.matrix(connectivities)
  if (!is.null(threshold) && is.finite(threshold) && threshold > 0) {
    adj[adj < threshold] <- 0
  }
  diag(adj) <- 0
  n_groups <- nrow(adj)
  if (n_groups == 1L) {
    pos <- matrix(c(0.5, 0.5), ncol = 2)
    dimnames(pos) <- NULL
    return(pos)
  }

  layout <- layout %||% "fr"
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  set.seed(0)

  graph <- igraph::graph_from_adjacency_matrix(
    adj,
    mode = "max",
    weighted = TRUE,
    diag = FALSE
  )
  weights <- igraph::E(graph)$weight
  pos <- switch(
    layout,
    fr = {
      init <- matrix(stats::runif(n_groups * 2L), ncol = 2L)
      igraph::layout_with_fr(
        graph = graph,
        coords = init,
        weights = weights,
        niter = 500
      )
    },
    circle = igraph::layout_in_circle(graph),
    kk = igraph::layout_with_kk(graph, weights = weights),
    rt = paga_layout_tree(connectivities_tree, circular = FALSE),
    rt_circular = paga_layout_tree(connectivities_tree, circular = TRUE),
    igraph::layout_with_fr(
      graph = graph,
      coords = matrix(stats::runif(n_groups * 2L), ncol = 2L),
      weights = weights,
      niter = 500
    )
  )
  pos <- as.matrix(pos)
  pos[, 2] <- -pos[, 2]
  dimnames(pos) <- NULL
  pos
}

paga_layout_tree <- function(connectivities_tree, circular = FALSE) {
  if (is.null(connectivities_tree)) {
    log_message(
      "{.arg connectivities_tree} is required for tree PAGA layouts",
      message_type = "error"
    )
  }
  tree <- as.matrix(connectivities_tree)
  tree <- pmax(tree, t(tree))
  graph <- igraph::graph_from_adjacency_matrix(
    tree,
    mode = "max",
    weighted = TRUE,
    diag = FALSE
  )
  igraph::layout_as_tree(
    graph = graph,
    root = 1L,
    circular = circular
  )
}
