#' @title Run Palantir analysis
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunCellRank
#' @inheritParams scop-params
#' @param backend Backend used to compute Palantir. `"python"` keeps the
#' reference Palantir workflow and remains the default. `"cpp"` uses an
#' approximate C++ workflow, stores results in `srt@tools[["Palantir"]]`, and
#' issues a warning that results may not be completely identical to the reference workflow.
#' The C++ implementation never switches to Python implicitly.
#' Automatic C++ terminal selection uses the Palantir 1.4.4 normal quantile
#' at 0.9999 and keeps the highest-pseudotime waypoint in each connected
#' component. If no terminals are found, the result retains pseudotime
#' and contains no fate-probability columns.
#' @param dm_n_components The number of diffusion components to calculate.
#' @param dm_alpha Normalization parameter for the diffusion operator.
#' @param dm_n_eigs Number of eigen vectors to use.
#' @param early_group Name of the group to start Palantir analysis from.
#' @param early_cell Name of the cell to start Palantir analysis from.
#' @param terminal_groups Character vector specifying terminal groups for Palantir analysis.
#' @param terminal_cells Character vector specifying terminal cells for Palantir
#' analysis. A cell can be both the starting cell and a terminal cell.
#' @param num_waypoints Number of waypoints to be included.
#' @param scale_components Whether to min-max scale each multiscale diffusion
#' component before estimating pseudotime.
#' @param use_early_cell_as_start Use the supplied early cell directly. Otherwise,
#' snap to the nearest diffusion boundary in the selected coordinate scale.
#' @param adjust_early_cell Whether to adjust the early cell to the cell with the minimum pseudotime value.
#' @param adjust_terminal_cells Whether to adjust the terminal cells to the cells with the maximum pseudotime value for each terminal group.
#' @param max_iterations Maximum number of iterations for pseudotime convergence.
#' @param magic_impute Whether to calculate a Palantir MAGIC expression layer.
#' This layer is for visualization and trend fitting, not count-based testing.
#' @param magic_layer Name of the MAGIC layer to store.
#' @param point_size The point size for plotting.
#' @param plot_format Format for saved plots: `"pdf"`, `"png"`, or `"svg"`.
#' @param plot_prefix Prefix for saved plot filenames.
#' @param dirpath The directory to save the plots.
#' @param envname Optional Python environment name. `NULL` uses the current
#' SCOP environment selection.
#' @param conda Conda-compatible executable used by [PrepareEnv].
#'
#' @export
#'
#' @seealso [PalantirTrajectoryPlot]
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunPalantir(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   linear_reduction = "PCA",
#'   nonlinear_reduction = "UMAP",
#'   early_group = "Ductal",
#'   terminal_groups = c("Alpha", "Beta", "Delta", "Epsilon"),
#'   backend = "cpp"
#' )
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   c("palantir_pseudotime", "palantir_diff_potential")
#' )
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   grep(
#'     "TerminalState_.*_diff_potential$",
#'     colnames(pancreas_sub@meta.data),
#'     value = TRUE
#'   )
#' )
#'
#' PalantirTrajectoryPlot(
#'   pancreas_sub,
#'   reduction = "UMAP",
#'   pseudotime_interval = c(0, 0.9)
#' )
#'
#' PalantirTrajectoryPlot(
#'   pancreas_sub,
#'   reduction = "UMAP",
#'   cell_color = "branch_selection",
#'   pseudotime_interval = c(0, 0.9)
#' )
RunPalantir <- function(
  object = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  adata = NULL,
  group.by = NULL,
  linear_reduction = NULL,
  nonlinear_reduction = NULL,
  basis = NULL,
  n_pcs = 30,
  n_neighbors = 30,
  dm_n_components = 10,
  dm_alpha = 0,
  dm_n_eigs = NULL,
  early_group = NULL,
  early_cell = NULL,
  terminal_cells = NULL,
  terminal_groups = NULL,
  num_waypoints = 1200,
  scale_components = TRUE,
  use_early_cell_as_start = TRUE,
  adjust_early_cell = FALSE,
  adjust_terminal_cells = FALSE,
  max_iterations = 25,
  magic_impute = FALSE,
  magic_layer = "MAGIC_imputed_data",
  cores = 1,
  point_size = 20,
  palette = "Chinese",
  palcolor = NULL,
  legend.position = "on data",
  show_plot = FALSE,
  save_plot = FALSE,
  plot_format = c("pdf", "png", "svg"),
  plot_dpi = 300,
  plot_prefix = "palantir",
  dirpath = "./",
  envname = NULL,
  conda = "auto",
  backend = c("python", "cpp"),
  return_seurat = !is.null(srt),
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  backend <- match.arg(backend)
  plot_format <- match.arg(plot_format)

  if (identical(backend, "cpp")) {
    warn_cpp_approximation(
      "RunPalantir(backend = \"cpp\")",
      reference_backend = "python"
    )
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
    if (is.null(linear_reduction) && is.null(nonlinear_reduction)) {
      log_message(
        "{.arg linear_reduction} or {.arg nonlinear_reduction} must be provided at least one.",
        message_type = "error"
      )
    }
    if (is.null(early_cell) && is.null(early_group)) {
      log_message(
        "{.arg early_cell} or {.arg early_group} must be provided.",
        message_type = "error"
      )
    }
    srt <- run_palantir_cpp(
      srt = srt,
      assay_x = assay_x,
      layer_x = layer_x,
      group.by = group.by,
      linear_reduction = linear_reduction,
      nonlinear_reduction = nonlinear_reduction,
      n_pcs = n_pcs,
      n_neighbors = n_neighbors,
      dm_n_components = dm_n_components,
      dm_alpha = dm_alpha,
      dm_n_eigs = dm_n_eigs,
      early_group = early_group,
      early_cell = early_cell,
      terminal_cells = terminal_cells,
      terminal_groups = terminal_groups,
      num_waypoints = num_waypoints,
      scale_components = scale_components,
      use_early_cell_as_start = use_early_cell_as_start,
      adjust_early_cell = adjust_early_cell,
      adjust_terminal_cells = adjust_terminal_cells,
      max_iterations = max_iterations,
      magic_impute = magic_impute,
      magic_layer = magic_layer,
      cores = cores,
      verbose = verbose
    )
    if (isTRUE(show_plot) || isTRUE(save_plot)) {
      plot <- PalantirTrajectoryPlot(srt, reduction = nonlinear_reduction)
      if (isTRUE(show_plot)) {
        print(plot)
      }
      if (isTRUE(save_plot)) {
        dir.create(dirpath, recursive = TRUE, showWarnings = FALSE)
        ggplot2::ggsave(
          file.path(dirpath, paste0(plot_prefix, ".", plot_format)),
          plot,
          dpi = plot_dpi
        )
      }
    }
    return(srt)
  }

  old_env <- Sys.getenv(
    c(
      "OMP_NUM_THREADS",
      "OPENBLAS_NUM_THREADS",
      "MKL_NUM_THREADS",
      "VECLIB_MAXIMUM_THREADS",
      "NUMEXPR_NUM_THREADS",
      "KMP_WARNINGS",
      "KMP_DUPLICATE_LIB_OK"
    ),
    unset = NA_character_,
    names = TRUE
  )
  on.exit(
    {
      restore <- !is.na(old_env)
      if (any(restore)) {
        do.call(Sys.setenv, as.list(old_env[restore]))
      }
      if (any(!restore)) {
        Sys.unsetenv(names(old_env)[!restore])
      }
    },
    add = TRUE,
    after = FALSE
  )
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    KMP_WARNINGS = "0",
    KMP_DUPLICATE_LIB_OK = "TRUE"
  )
  PrepareEnv(
    envname = envname,
    conda = conda,
    modules = c("scanpy", "palantir"),
    verbose = verbose
  )
  check_python("palantir", envname = envname, conda = conda, verbose = verbose)
  if (all(is.null(srt), is.null(adata))) {
    log_message(
      "{.arg srt} or {.arg adata} must be provided.",
      message_type = "error"
    )
  }
  if (
    is.null(group.by) && any(!is.null(early_group), !is.null(terminal_groups))
  ) {
    log_message(
      "{.arg group.by} must be provided when {.arg early_group} or {.arg terminal_groups} provided.",
      message_type = "error"
    )
  }
  if (is.null(linear_reduction) && is.null(nonlinear_reduction)) {
    log_message(
      "{.arg linear_reduction} or {.arg nonlinear_reduction} must be provided at least one.",
      message_type = "error"
    )
  }
  if (is.null(early_cell) && is.null(early_group)) {
    log_message(
      "{.arg early_cell} or {.arg early_group} must be provided.",
      message_type = "error"
    )
  }
  args <- mget(names(formals()))
  args <- runner_python_arguments(args, parent.frame())

  args[["legend_loc"]] <- legend.position
  args[["n_jobs"]] <- as.integer(cores)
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
    "backend",
    "envname",
    "conda"
  )
  args <- args[!names(args) %in% params]

  if (!is.null(srt)) {
    linear_reduction <- resolve_trajectory_reduction(srt, linear_reduction)

    nonlinear_reduction <- resolve_trajectory_reduction(
      srt,
      nonlinear_reduction
    )

    args[["adata"]] <- srt_to_adata(
      object = srt,
      assay_x = assay_x,
      layer_x = layer_x,
      assay_y = assay_y,
      layer_y = layer_y,
      prepare_env = FALSE
    )

    if (!is.null(linear_reduction)) {
      args[["linear_reduction"]] <- linear_reduction
    }
    if (!is.null(nonlinear_reduction)) {
      args[["nonlinear_reduction"]] <- nonlinear_reduction
    }
    if (is.null(basis)) {
      if (!is.null(nonlinear_reduction)) {
        args[["basis"]] <- nonlinear_reduction
      } else if (!is.null(linear_reduction)) {
        args[["basis"]] <- linear_reduction
      }
    } else {
      args[["basis"]] <- basis
    }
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
  adata <- do.call(functions$Palantir, args)

  if (isTRUE(return_seurat)) {
    srt_out <- adata_to_srt(adata, prepare_env = FALSE)
    if (is.null(srt)) {
      srt_final <- srt_out
    } else {
      srt_out1 <- srt_append(srt_raw = srt, srt_append = srt_out)
      srt_final <- srt_append(
        srt_raw = srt_out1,
        srt_append = srt_out,
        pattern = "(palantir)|(dm_kernel)|(_diff_potential)",
        overwrite = TRUE,
        verbose = FALSE
      )
    }
    meta_names <- colnames(srt_final@meta.data)
    reduction_names <- names(srt_final@reductions)
    branch_cols <- setdiff(
      grep("_diff_potential$", meta_names, value = TRUE),
      "palantir_diff_potential"
    )
    dm_reduction <- reduction_names[
      grepl("palantir.*dm", reduction_names, ignore.case = TRUE)
    ]
    actual_parameters <- srt_final@misc[["scop_palantir_parameters"]]
    if (!is.list(actual_parameters)) {
      actual_parameters <- list()
    }
    actual_start_cell <- actual_parameters$actual_start_cell
    actual_parameters$actual_start_cell <- NULL
    actual_parameters$requested <- list(
      early_group = early_group,
      early_cell = early_cell,
      terminal_groups = terminal_groups,
      terminal_cells = terminal_cells
    )
    srt_final@tools[["Palantir"]] <- list(
      backend = "python",
      group.by = group.by,
      pseudotime = if ("palantir_pseudotime" %in% meta_names) {
        srt_final@meta.data[["palantir_pseudotime"]]
      } else {
        NULL
      },
      diff_potential = if ("palantir_diff_potential" %in% meta_names) {
        srt_final@meta.data[["palantir_diff_potential"]]
      } else {
        NULL
      },
      branch_probs = if (length(branch_cols) > 0L) {
        as.matrix(srt_final@meta.data[, branch_cols, drop = FALSE])
      } else {
        NULL
      },
      diffusion_map_reduction = if (length(dm_reduction) > 0L) {
        dm_reduction[[1L]]
      } else {
        NULL
      },
      dm_kernel = srt_final@misc[["dm_kernel"]],
      actual_start_cell = actual_start_cell,
      actual_terminal_cells = actual_parameters$terminal_cells %||%
        terminal_cells,
      versions = actual_parameters$versions %||% list(),
      magic_layer = if (
        isTRUE(magic_impute) && magic_layer %in% names(srt_final)
      ) {
        magic_layer
      } else {
        NULL
      },
      actual_parameters = actual_parameters,
      parameters = list(
        linear_reduction = linear_reduction,
        nonlinear_reduction = nonlinear_reduction,
        n_pcs = n_pcs,
        n_neighbors = n_neighbors,
        dm_n_components = dm_n_components,
        dm_alpha = dm_alpha,
        dm_n_eigs = dm_n_eigs,
        early_group = early_group,
        early_cell = early_cell,
        terminal_groups = terminal_groups,
        terminal_cells = terminal_cells,
        magic_impute = magic_impute,
        magic_layer = magic_layer
      )
    )
    return(srt_final)
  } else {
    return(adata)
  }
}

run_palantir_cpp <- function(
  srt,
  assay_x = "RNA",
  layer_x = "counts",
  group.by = NULL,
  linear_reduction = NULL,
  nonlinear_reduction = NULL,
  n_pcs = 30,
  n_neighbors = 30,
  dm_n_components = 10,
  dm_alpha = 0,
  dm_n_eigs = NULL,
  early_group = NULL,
  early_cell = NULL,
  terminal_cells = NULL,
  terminal_groups = NULL,
  num_waypoints = 1200,
  scale_components = TRUE,
  use_early_cell_as_start = TRUE,
  adjust_early_cell = FALSE,
  adjust_terminal_cells = FALSE,
  max_iterations = 25,
  magic_impute = FALSE,
  magic_layer = "MAGIC_imputed_data",
  cores = 1,
  verbose = TRUE
) {
  if (!inherits(srt, "Seurat")) {
    log_message("{.arg srt} must be a Seurat object", message_type = "error")
  }
  if (!is.null(linear_reduction)) {
    linear_reduction <- DefaultReduction(srt, pattern = linear_reduction)
  }
  if (!is.null(nonlinear_reduction)) {
    nonlinear_reduction <- DefaultReduction(srt, pattern = nonlinear_reduction)
  }
  if (
    !is.null(linear_reduction) && linear_reduction %in% names(srt@reductions)
  ) {
    analysis_reduction <- linear_reduction
  } else if (
    !is.null(nonlinear_reduction) &&
      nonlinear_reduction %in% names(srt@reductions)
  ) {
    analysis_reduction <- nonlinear_reduction
  } else {
    log_message("No valid reduction found", message_type = "error")
  }
  basis_reduction <- if (
    !is.null(nonlinear_reduction) &&
      nonlinear_reduction %in% names(srt@reductions)
  ) {
    nonlinear_reduction
  } else {
    analysis_reduction
  }

  embedding_all <- as.matrix(
    srt@reductions[[analysis_reduction]]@cell.embeddings
  )
  dims_use <- seq_len(min(as.integer(n_pcs), ncol(embedding_all)))
  embedding <- embedding_all[, dims_use, drop = FALSE]
  storage.mode(embedding) <- "double"
  n_cells <- nrow(embedding)
  cell_names <- rownames(embedding)

  basis_embedding <- as.matrix(
    srt@reductions[[basis_reduction]]@cell.embeddings
  )
  basis_dims <- seq_len(min(2L, ncol(basis_embedding)))
  basis_embedding <- basis_embedding[, basis_dims, drop = FALSE]
  storage.mode(basis_embedding) <- "double"

  group_medoid_cell <- function(group_value) {
    if (is.null(group.by) || !group.by %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg group.by} must be provided when group labels are used.",
        message_type = "error"
      )
    }
    idx <- which(srt@meta.data[[group.by]] == group_value)
    if (length(idx) == 0L) {
      log_message(
        "Group {.val {group_value}} is not present in {.arg group.by}",
        message_type = "error"
      )
    }
    coords <- basis_embedding[idx, , drop = FALSE]
    center <- fast_col_medians(coords)
    idx[which.min(rowSums((sweep(coords, 2, center, "-"))^2))]
  }

  if (is.null(early_cell)) {
    if (!is.null(early_group)) {
      early_cell <- group_medoid_cell(early_group)
    } else {
      early_cell <- 1L
    }
  }
  if (is.character(early_cell)) {
    early_cell <- match(early_cell, cell_names)
  }
  early_cell <- as.integer(early_cell)
  if (is.na(early_cell) || early_cell < 1L || early_cell > n_cells) {
    log_message("Invalid {.arg early_cell}", message_type = "error")
  }

  terminal_state_cells <- integer(0)
  if (!is.null(terminal_groups)) {
    terminal_state_cells <- c(
      terminal_state_cells,
      vapply(terminal_groups, group_medoid_cell, integer(1))
    )
  }
  if (!is.null(terminal_cells)) {
    terminal_from_cells <- if (is.character(terminal_cells)) {
      match(terminal_cells, cell_names)
    } else {
      as.integer(terminal_cells)
    }
    if (
      any(
        is.na(terminal_from_cells) |
          terminal_from_cells < 1L |
          terminal_from_cells > n_cells
      )
    ) {
      log_message("Invalid {.arg terminal_cells}", message_type = "error")
    }
    terminal_state_cells <- c(terminal_state_cells, terminal_from_cells)
  }
  terminal_state_cells <- unique(as.integer(terminal_state_cells))

  knn_k <- max(1L, min(as.integer(n_neighbors), n_cells - 1L))
  kernel_knn_k <- max(1L, min(as.integer(n_neighbors) - 1L, n_cells - 1L))
  log_message("Computing {.pkg Palantir} KNN graph...", verbose = verbose)
  knn_res <- exact_knn_d64_cpp(
    data = embedding,
    k = kernel_knn_k,
    exclude_self = TRUE,
    cores = as.integer(cores)
  )
  if (is.null(knn_res)) {
    knn_res <- find_knn(
      reference = embedding,
      k = kernel_knn_k,
      metric = "euclidean",
      exclude_self = TRUE,
      cores = as.integer(cores)
    )
  }

  kernel <- palantir_compute_kernel_cpp(
    data = embedding,
    knn_idx = knn_res[["idx"]],
    knn_dist = knn_res[["dist"]],
    knn = knn_k,
    alpha = dm_alpha
  )
  norm <- palantir_normalize_kernel_cpp(
    kernel_i = as.integer(kernel[["i"]]),
    kernel_j = as.integer(kernel[["j"]]),
    kernel_x = as.numeric(kernel[["x"]]),
    n = as.integer(kernel[["n"]]),
    compute_laplacian = TRUE
  )

  n_eigs <- min(as.integer(dm_n_eigs %||% dm_n_components), n_cells - 2L)
  init_raw <- palantir_numpy_random_sample_cpp(
    as.integer(kernel[["n"]]),
    seed = 0L
  )
  row_sum <- as.numeric(norm[["row_sum"]])
  sqrt_row_sum <- sqrt(row_sum)
  if (
    length(norm[["L_i"]]) > 0L && length(norm[["L_i"]]) == length(norm[["T_i"]])
  ) {
    L_dm <- Matrix::sparseMatrix(
      i = as.integer(norm[["L_i"]]),
      j = as.integer(norm[["L_j"]]),
      x = as.numeric(norm[["L_x"]]),
      dims = c(kernel[["n"]], kernel[["n"]])
    )
    rm(kernel, norm)
    eig <- RSpectra::eigs_sym(
      L_dm,
      k = n_eigs,
      which = "LM",
      opts = list(
        tol = 1e-4,
        maxitr = 1000,
        initvec = sqrt_row_sum * init_raw
      )
    )
    rm(L_dm)
    eig_order <- order(Re(eig$values), decreasing = TRUE)
    eigenvalues <- Re(eig$values)[eig_order]
    eigenvectors <- Re(eig$vectors)[, eig_order, drop = FALSE] / sqrt_row_sum
  } else {
    T_dm <- Matrix::sparseMatrix(
      i = as.integer(norm[["T_i"]]),
      j = as.integer(norm[["T_j"]]),
      x = as.numeric(norm[["T_x"]]),
      dims = c(kernel[["n"]], kernel[["n"]])
    )
    rm(kernel, norm)
    eig <- RSpectra::eigs(
      T_dm,
      k = n_eigs,
      which = "LM",
      opts = list(
        tol = 1e-4,
        maxitr = 1000,
        initvec = init_raw
      )
    )
    rm(T_dm)
    eig_order <- order(Re(eig$values), decreasing = TRUE)
    eigenvalues <- Re(eig$values)[eig_order]
    eigenvectors <- Re(eig$vectors)[, eig_order, drop = FALSE]
  }
  if (!isTRUE(magic_impute)) {
    rm(knn_res)
  }
  eig_norms <- sqrt(colSums(eigenvectors^2))
  eig_nonzero <- eig_norms > 0
  if (any(eig_nonzero)) {
    eigenvectors[, eig_nonzero] <- sweep(
      eigenvectors[, eig_nonzero, drop = FALSE],
      2L,
      eig_norms[eig_nonzero],
      "/"
    )
  }
  ms_data <- palantir_multiscale_space_cpp(eigenvectors, eigenvalues)
  rm(eig, eigenvectors, eigenvalues)

  if (isTRUE(scale_components)) {
    ms_min <- fast_col_mins(ms_data)
    ms_max <- fast_col_maxs(ms_data)
    ms_range <- ms_max - ms_min
    ms_range[ms_range < 1e-10] <- 1
    ms_data_scaled <- sweep(sweep(ms_data, 2, ms_min, "-"), 2, ms_range, "/")
  } else {
    ms_data_scaled <- ms_data
  }

  snap_space <- if (isTRUE(use_early_cell_as_start)) ms_data else ms_data_scaled
  dm_boundaries <- unique(c(
    apply(snap_space, 2, which.max),
    apply(snap_space, 2, which.min)
  ))
  wp_pool <- c(
    palantir_maxmin_waypoints_cpp(
      ms_data = ms_data_scaled,
      num_waypoints = as.integer(num_waypoints),
      seed = 20L
    ),
    dm_boundaries
  )
  knn_ms <- exact_knn_d64_cpp(
    data = ms_data_scaled,
    k = as.integer(knn_k),
    exclude_self = TRUE,
    cores = as.integer(cores)
  )
  if (is.null(knn_ms)) {
    knn_ms <- thisutils::find_knn(
      reference = ms_data_scaled,
      k = as.integer(knn_k),
      metric = "euclidean",
      exclude_self = FALSE,
      cores = as.integer(cores)
    )
  }

  adjust <- isTRUE(adjust_early_cell) || isTRUE(adjust_terminal_cells)
  previous_wp <- NULL
  repeat {
    start_cell <- if (isTRUE(use_early_cell_as_start)) {
      early_cell
    } else {
      dists_to_ec <- rowSums(
        sweep(
          snap_space[dm_boundaries, , drop = FALSE],
          2,
          snap_space[early_cell, ],
          "-"
        )^2
      )
      dm_boundaries[which.min(dists_to_ec)]
    }
    wp <- unique(as.integer(c(start_cell, terminal_state_cells, wp_pool)))
    if (!identical(wp, previous_wp)) {
      pt_res <- palantir_pseudotime_cpp(
        ms_data = ms_data_scaled,
        start_cell = as.integer(start_cell - 1L),
        waypoints = wp,
        knn = as.integer(knn_k),
        max_iterations = as.integer(max_iterations),
        n_jobs = as.integer(cores),
        knn_idx = knn_ms[["idx"]],
        knn_dist = knn_ms[["dist"]]
      )
      pseudotime <- stats::setNames(
        as.numeric(pt_res[["pseudotime"]]),
        cell_names
      )
    }
    if (!adjust) {
      break
    }

    if (isTRUE(adjust_early_cell)) {
      candidates <- if (!is.null(early_group)) {
        which(srt@meta.data[[group.by]] == early_group)
      } else {
        seq_len(n_cells)
      }
      early_cell <- candidates[which.min(pseudotime[candidates])]
      if (!length(early_cell)) {
        log_message("Invalid {.arg early_cell}", message_type = "error")
      }
    }
    if (isTRUE(adjust_terminal_cells) && length(terminal_groups)) {
      terminal_state_cells <- vapply(
        terminal_groups,
        function(group) {
          candidates <- which(srt@meta.data[[group.by]] == group)
          candidates[which.max(pseudotime[candidates])]
        },
        integer(1L)
      )
    }
    terminal_cells <- cell_names[terminal_state_cells]
    terminal_state_cells <- unique(as.integer(terminal_state_cells))
    terminal_groups <- NULL
    previous_wp <- wp
    adjust <- FALSE
  }
  pseudotime_raw <- pseudotime
  n_wp <- length(wp)

  wp_ms <- ms_data_scaled[wp, , drop = FALSE]
  wp_pseudotime <- pseudotime[wp]
  mc <- palantir_markov_chain_cpp(
    wp_data = wp_ms,
    knn = as.integer(min(knn_k, n_wp - 1L)),
    pseudotime = wp_pseudotime
  )

  T_mat <- Matrix::sparseMatrix(
    i = as.integer(mc[["T_i"]]),
    j = as.integer(mc[["T_j"]]),
    x = as.numeric(mc[["T_x"]]),
    dims = c(mc[["n"]], mc[["n"]])
  )
  T_t <- Matrix::t(T_mat)
  n_T <- nrow(T_t)
  if (n_T <= 2L) {
    eig_T <- eigen(as.matrix(T_t))
    lead_idx <- which.max(Re(eig_T$values))
    ranks <- abs(Re(eig_T$vectors[, lead_idx]))
  } else {
    eig_T <- RSpectra::eigs(T_t, k = 1, which = "LM")
    ranks <- abs(Re(eig_T$vectors[, 1]))
  }
  names(ranks) <- wp

  if (length(terminal_state_cells) > 0L) {
    terminal_states <- intersect(terminal_state_cells, wp)
  } else {
    med_r <- stats::median(ranks)
    mad_r <- stats::median(abs(ranks - med_r))
    cutoff <- med_r + 3.719016485455709 * mad_r
    high_rank <- if (mad_r > 0) {
      which(ranks > cutoff)
    } else {
      integer()
    }
    terminal_states <- integer()
    if (length(high_rank)) {
      induced <- T_mat[high_rank, high_rank, drop = FALSE]
      components <- igraph::components(igraph::graph_from_adjacency_matrix(
        induced,
        mode = "max",
        weighted = TRUE,
        diag = FALSE
      ))$membership
      candidates <- vapply(
        split(high_rank, components),
        function(i) i[which.max(wp_pseudotime[i])],
        integer(1),
        USE.NAMES = FALSE
      )
      boundaries <- unique(c(
        apply(wp_ms, 2, which.max),
        apply(wp_ms, 2, which.min)
      ))
      nearest <- vapply(
        candidates,
        function(i) {
          boundaries[which.min(rowSums(
            sweep(wp_ms[boundaries, , drop = FALSE], 2, wp_ms[i, ], "-")^2
          ))]
        },
        integer(1),
        USE.NAMES = FALSE
      )
      terminal_states <- wp[sort(unique(nearest))]
    }
    terminal_states <- setdiff(terminal_states, start_cell)
  }
  n_terminal <- length(terminal_states)

  ts_indices <- match(terminal_states, wp)
  if (n_terminal > 0L && n_terminal < n_wp) {
    trans_set <- setdiff(seq_len(n_wp), ts_indices)
    n_trans <- length(trans_set)
    T_mat <- Matrix::drop0(T_mat)
    Q <- T_mat[trans_set, trans_set, drop = FALSE]
    R <- T_mat[trans_set, ts_indices, drop = FALSE]
    I_Q <- Matrix::Diagonal(n_trans) - Q
    B <- tryCatch(
      as.matrix(Matrix::solve(I_Q, R)),
      error = function(e) {
        I_dense <- as.matrix(I_Q)
        R_dense <- as.matrix(R)
        tryCatch(
          qr.solve(I_dense, R_dense),
          error = function(e2) {
            sv <- svd(I_dense)
            keep <- sv$d > max(dim(I_dense)) * max(sv$d) * .Machine$double.eps
            if (!any(keep)) {
              matrix(0, nrow(I_dense), ncol(R_dense))
            } else {
              sv$v[, keep, drop = FALSE] %*%
                (diag(1 / sv$d[keep], nrow = sum(keep)) %*%
                  (t(sv$u[, keep, drop = FALSE]) %*% R_dense))
            }
          }
        )
      }
    )
    B[B < 0] <- 0
  }

  branch_probs <- matrix(0, n_wp, n_terminal)
  if (n_terminal > 0L) {
    branch_probs[cbind(ts_indices, seq_len(n_terminal))] <- 1
    if (n_terminal < n_wp) branch_probs[trans_set, ] <- B
  }

  rs <- rowSums(branch_probs)
  zero_branch_rows <- which(rs < 1e-10)
  if (length(zero_branch_rows) > 0L && ncol(branch_probs) > 0L) {
    branch_probs[zero_branch_rows, ] <- 1 / ncol(branch_probs)
    rs <- rowSums(branch_probs)
  }
  rs[rs < 1e-10] <- 1
  branch_probs <- branch_probs / rs
  rownames(branch_probs) <- cell_names[wp]
  colnames(branch_probs) <- if (!n_terminal) {
    character()
  } else if (length(terminal_groups) == ncol(branch_probs)) {
    paste0("TerminalState_", terminal_groups)
  } else if (length(terminal_cells) == ncol(branch_probs)) {
    paste0("TerminalState_", terminal_cells)
  } else {
    paste0("TerminalState_", seq_len(ncol(branch_probs)))
  }

  if (!n_terminal) {
    branch_probs_all <- matrix(0, n_cells, 0L)
  } else {
    W_mat <- pt_res[["W"]]
    if (nrow(W_mat) == nrow(branch_probs)) {
      branch_probs_all <- as.matrix(Matrix::crossprod(W_mat, branch_probs))
    } else {
      log_message(
        "Skipping {.pkg Palantir} branch probability projection because waypoint dimensions do not match",
        message_type = "warning",
        verbose = verbose
      )
      branch_probs_all <- matrix(0, n_cells, ncol(branch_probs))
    }
  }
  branch_probs_all_rs <- rowSums(branch_probs_all)
  zero_projected_rows <- which(branch_probs_all_rs < 1e-10)
  if (length(zero_projected_rows) > 0L && ncol(branch_probs_all) > 0L) {
    branch_probs_all[zero_projected_rows, ] <- 1 / ncol(branch_probs_all)
    branch_probs_all_rs <- rowSums(branch_probs_all)
  }
  branch_probs_all_rs[branch_probs_all_rs < 1e-10] <- 1
  branch_probs_all <- branch_probs_all / branch_probs_all_rs
  rownames(branch_probs_all) <- cell_names
  colnames(branch_probs_all) <- colnames(branch_probs)

  ent <- palantir_row_entropy_cpp(branch_probs_all)
  names(ent) <- cell_names
  srt[["palantir_pseudotime"]] <- pseudotime[colnames(srt)]
  srt[["palantir_diff_potential"]] <- ent[colnames(srt)]
  branch_meta_names <- if (n_terminal) {
    make.unique(paste0(colnames(branch_probs_all), "_diff_potential"))
  } else {
    character()
  }
  previous <- srt@tools[["Palantir"]]
  old_probs <- previous$branch_probs
  if (
    identical(previous$backend, "cpp") &&
      is.matrix(old_probs) &&
      ncol(old_probs)
  ) {
    old_names <- make.unique(paste0(colnames(old_probs), "_diff_potential"))
    old_cells <- match(colnames(srt), rownames(old_probs))
    if (!anyNA(old_cells)) {
      for (i in which(
        old_names %in% setdiff(colnames(srt@meta.data), branch_meta_names)
      )) {
        if (
          identical(
            unname(srt@meta.data[[old_names[i]]]),
            unname(old_probs[old_cells, i])
          )
        ) {
          srt[[old_names[i]]] <- NULL
        }
      }
    }
  }
  if (n_terminal) {
    branch_meta <- as.data.frame(branch_probs_all[
      colnames(srt),
      ,
      drop = FALSE
    ])
    colnames(branch_meta) <- branch_meta_names
    srt <- Seurat::AddMetaData(srt, metadata = branch_meta)
  }

  srt@tools[["Palantir"]] <- list(
    pseudotime = pseudotime,
    pseudotime_raw = pseudotime_raw,
    entropy = ent,
    branch_probs = branch_probs_all,
    waypoints = wp,
    terminal_states = terminal_states,
    start_cell = start_cell,
    diffusion_components = ms_data_scaled,
    backend = "cpp",
    implementation = list(
      exact_reference = FALSE,
      scope = "diffusion map, waypoint pseudotime, and branch probabilities"
    ),
    parameters = list(
      reduction = analysis_reduction,
      basis_reduction = basis_reduction,
      n_pcs = length(dims_use),
      n_neighbors = as.integer(n_neighbors),
      knn_k = knn_k,
      kernel_knn_k = kernel_knn_k,
      dm_n_components = as.integer(dm_n_components),
      dm_alpha = dm_alpha,
      dm_n_eigs = n_eigs,
      num_waypoints = n_wp,
      scale_components = scale_components,
      use_early_cell_as_start = use_early_cell_as_start,
      max_iterations = max_iterations,
      adjust_early_cell = isTRUE(adjust_early_cell),
      adjust_terminal_cells = isTRUE(adjust_terminal_cells),
      magic_impute = isTRUE(magic_impute)
    )
  )

  if (isTRUE(magic_impute)) {
    expression <- disk_ensure_dgc(
      GetAssayData5(srt, assay = assay_x, layer = layer_x),
      cells = cell_names
    )
    rows <- rep(seq_len(n_cells), each = ncol(knn_res[["idx"]]))
    cols <- as.vector(t(knn_res[["idx"]]))
    transition <- Matrix::sparseMatrix(
      i = rows,
      j = cols,
      x = 1 / ncol(knn_res[["idx"]]),
      dims = c(n_cells, n_cells)
    ) +
      Matrix::Diagonal(n_cells)
    transition <- Matrix::Diagonal(x = 1 / Matrix::rowSums(transition)) %*%
      transition
    imputed <- expression %*% Matrix::t(transition %*% transition)
    rownames(imputed) <- rownames(expression)
    colnames(imputed) <- cell_names
    srt[[magic_layer]] <- SeuratObject::CreateAssay5Object(data = imputed)
  }

  log_message(
    "{.pkg Palantir} cpp backend completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}
