#' @title Run CellRank analysis
#'
#' @description
#' CellRank is a toolkit for studying cellular dynamics using Markov state modeling.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams CellDimPlot
#' @inheritParams srt_to_adata
#' @inheritParams RunStandardWorkflow
#' @inheritParams scop-params
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A Seurat object.
#' If provided, `adata` will be ignored.
#' @param adata An anndata object.
#' @param basis The basis to use for reduction, e.g., `"UMAP"`.
#' @param n_pcs Number of principal components to use for linear reduction.
#' @param n_neighbors Number of neighbors to use for constructing the KNN graph.
#' @param cores The number of cores to use for `cellrank`.
#' @param legend.position Position of legend in plots.
#' Can be `"on data"`, `"right margin"`, `"bottom right"`, etc.
#' @param show_plot Whether to show the plot.
#' @param save_plot Whether to save plots to files.
#' @param plot_format Format for saved plots: `"png"` (default), `"pdf"`, or `"svg"`.
#' @param plot_dpi Resolution (DPI) for saved plots.
#' @param plot_prefix Prefix for saved plot filenames.
#' @param dirpath The directory to save the plots.
#' @param return_seurat Whether to return a Seurat object instead of an anndata object.
#' @param mode Velocity estimation models to use.
#' With the Python velocity kernel, use the last listed model unless dynamical
#' velocity is requested. Each velocity model uses CellRank's default
#' deterministic transition model.
#' Can be `"deterministic"`, `"stochastic"`, or `"dynamical"`.
#' If the corresponding velocity reduction (e.g. `stochastic_umap`) is not
#' found, falls back to the scVelo convention (e.g. `velocity_umap`), which is
#' what an object converted from an AnnData (via [adata_to_srt]) contains.
#' C++ CellRank accepts one velocity estimation mode. It uses gene-space
#' correlation when it fits velocities or can reuse matching moments and
#' gene velocities. Objects with only projected velocities use the projected
#' cosine kernel.
#' @param fitting_by Method used to fit gene velocities for dynamical modeling.
#' @param magic_impute Flag indicating whether to perform magic imputation.
#' @param knn The number of nearest neighbors for `magic.MAGIC`.
#' @param t Power to which the diffusion operator is powered for `magic.MAGIC`.
#' @param min_shared_counts Minimum number of counts (both unspliced and spliced) required for a gene.
#' @param stream_smooth Multiplication factor for scale in Gaussian kernel around grid point.
#' @param stream_density Controls the closeness of streamlines.
#' When density = 2 (default), the domain is divided into a 60x60 grid,
#' whereas density linearly scales this grid.
#' Each cell in the grid can have, at most, one traversing streamline.
#' @param arrow_size Size of arrows.
#' @param arrow_length Length of arrows.
#' @param arrow_density Amount of velocities to show.
#' @param calculate_velocity_genes Boolean flag indicating whether to calculate velocity genes.
#' @param denoise Boolean flag indicating whether to denoise.
#' @param kinetics Boolean flag indicating whether to estimate RNA kinetics.
#' @param kernel_type Type of kernel to use: `"velocity"` (default; needs spliced/unspliced
#' or the matching precomputed velocity layer, moments and Scanpy neighbors in Python),
#' `"pseudotime"` (requires pre-computed pseudotime or auto-computes DPT),
#' `"cytotrace"` (auto-computes CytoTRACE score, suitable for RNA-only data),
#' or `"wot"` (uses Waddington-OT transport maps through CellRank's RealTimeKernel),
#' or `"moscot"` (uses moscot's TemporalProblem through RealTimeKernel).
#' For C++ CytoTRACE and WOT, supply
#' RNA expression in `assay_x` and `layer_x`. A stored connectivity graph is
#' reused when `recompute_neighbors = FALSE`. Distinct CytoTRACE genes tied at the
#' selection cutoff return an error instead of using a different ranking.
#' CytoTRACE reuses aligned moments in the `Ms` assay when available.
#' C++ WOT computes adjacent-time maps in process. With `tmap_out = NULL` maps
#' are not persisted; for H5AD caching it uses the optional `rhdf5` package.
#' Cached maps are matched by numeric endpoints; duplicate maps are rejected.
#' C++ moscot supports sequential, full-rank squared-Euclidean transport,
#' local PCA or an existing embedding, and uniform or metadata marginals.
#' To use precomputed proliferation or apoptosis scores, set `a = TRUE` or
#' `b = TRUE` in `moscot_args$prepare` and provide the score column names in
#' `marginal_kwargs`. With explicit proliferation or apoptosis gene sets in
#' `moscot_args$growth`, C++ also computes Scanpy-style scores from the main assay
#' and uses them for unspecified source and target marginals. The `"human"` and
#' `"mouse"` shortcuts use the marker lists distributed with moscot 0.5.2.
#' Select a score layer with `growth$layer`, using the existing `assay_y` and
#' `layer_y` arguments. Unsupported solvers
#' or graph options and within-time KNN cutoff ties return an error.
#' Empty source rows are repaired uniformly after thresholding, except when
#' only the first source row is empty: it then needs within-time neighbors. C++ does not invoke Python.
#' The solver follows [moscot](https://moscot.readthedocs.io/) and
#' [OTT-JAX](https://ott-jax.readthedocs.io/). To plot from C++, provide a Seurat
#' reduction or set `show_plot = FALSE` and `save_plot = FALSE`.
#' @param time_key Key in metadata for pseudotime. Used when `kernel_type = "pseudotime"`.
#' If the key doesn't exist, DPT pseudotime will be computed automatically.
#' @param time_field Key in metadata for experimental time. Used when `kernel_type %in% c("wot", "moscot")`.
#' Waddington-OT uses the numeric time values, including those stored as factor labels.
#' @param time_values Optional named mapping from non-numeric experimental-time
#' labels to numeric values used to order moscot time points. Numeric columns do
#' not need a mapping.
#' @param moscot_args Named lists for moscot's `growth`, `prepare`, and `solve`
#' stages. Only used when `kernel_type = "moscot"`.
#' @param realtime_args Named lists for `RealTimeKernel`'s `from_moscot` and
#' `transition` stages. Only used when `kernel_type = "moscot"`.
#' @param growth_iters Number of growth iterations passed to `wot.ot.OTModel`.
#' @param tmap_out Directory used to store or read Waddington-OT transport maps.
#' @param recalculate Whether to recompute Waddington-OT transport maps even when
#' `tmap_out` already exists.
#' @param estimator_type Type of estimator to use: `"GPCCA"` (default) or `"CFLARE"`.
#' GPCCA provides coarse-grained analysis and Schur decomposition.
#' @param use_connectivity_kernel Whether to combine the main kernel with ConnectivityKernel.
#' @param velocity_weight Weight for the VelocityKernel when combining with ConnectivityKernel.
#' @param connectivity_weight Weight for the ConnectivityKernel when combining with VelocityKernel.
#' Weights are automatically normalized to sum to `1.0`.
#' @param softmax_scale Scaling parameter for softmax transformation of velocity kernel.
#' @param n_macrostates Number of macrostates to compute.
#' If `NULL` (default), automatically determined based on eigenvalue spectrum.
#' @param schur_method Method for Schur decomposition: `"auto"` (default), `"brandts"`, or
#' `"krylov"`. Only used for the GPCCA estimator. With `"auto"`, the Python backend uses
#' `"brandts"`, while the C++ backend uses `"brandts"` for small datasets (`<= 2,000` cells)
#' and automatically switches to sparse `"krylov"` for larger datasets when supported by the
#' kernel. The C++ backend implements sparse Krylov–Schur directly; graph-based pseudotime,
#' CytoTRACE, RNA velocity, and sparse temporal kernels retain sparse transitions throughout
#' GPCCA. The Python backend requires `petsc4py` and `slepc4py` for `"krylov"`.
#' @param n_cells_terminal Minimum number of cells required for a state to be considered terminal.
#' @param schur_n_components Number of Schur components. If `NULL`, retain the
#' existing size heuristic.
#' @param terminal_states Optional macrostate names to set as terminal states.
#' Names are validated against the computed macrostates before fate estimation.
#' @param terminal_state_agg Aggregation policy for combined terminal states.
#' @param driver_lineages Optional lineage names for driver-gene computation.
#' @param compute_lineage_drivers Whether to compute and store lineage drivers.
#'   The C++ backend scans disk expression and CytoTRACE moments in sparse
#'   cell blocks and reuses small sparse inputs in memory. Fate probabilities
#'   and driver statistics remain in memory.
#' @param backward Whether to compute backward transitions.
#' @param backend Backend for computation: `"python"` (default) or `"cpp"`.
#' The C++ path is an approximate implementation and issues a warning that results
#' may not be completely identical to the reference workflow.
#' The selected computation path is stable: the C++ path never switches to Python
#' because of an argument value.
#' @param max_dense_gib Maximum estimated GiB allowed for the dense
#' cell-by-cell working matrices used by the C++ path.
#' @param envname Optional Python environment name. `NULL` uses the current
#' SCOP environment selection.
#' @param conda Conda-compatible executable used by [PrepareEnv].
#' @param recompute_neighbors Whether to rebuild the neighbors used by the
#' velocity or pseudotime kernel. If `FALSE`, the existing graph must cover
#' the current cells in the same order.
#'
#' @return
#' Returns a Seurat object if `return_seurat = TRUE` or an anndata object with CellRank results stored in `obsm`, `obs`, and `varm` slots.
#' The estimator and kernel objects are stored in `srt@misc$cellrank`.
#'
#' @details
#' Use [FeatureDimPlot] for stored fate probabilities and [CellDimPlot] for
#' terminal states. [CellRankPlot] adds circular fate coordinates, projected
#' transition vectors, random walks, and experimental-time probability flow.
#' A flow plot requires an experimental-time result from the moscot workflow.
#'
#' A stored pseudotime column can also be used with [RunDynamicFeatures],
#' [DynamicHeatmap], and [DynamicPlot], as for other trajectory methods.
#' These functions fit expression along pseudotime using the common dynamic
#' analysis workflow. [RunCellRankTrends] instead fits CellRank's GAM with
#' lineage-probability weights; its stored curves are a separate analysis.
#' [RunCellRankEnrichment] tests over-representation in those gene modules,
#' whereas [RunDynamicEnrichment] fits changing gene-set scores along pseudotime.
#'
#' @seealso
#' [RunSCVELO], [RunPAGA], [VelocityPlot], [CellDimPlot], [DynamicPlot],
#' [RunDynamicFeatures], [DynamicHeatmap], [RunDynamicEnrichment],
#' [EnrichmentPlot], [RunCellRankTrends], [RunCellRankEnrichment], [CellRankPlot]
#'
#' @export
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' reduction <- DefaultReduction(pancreas_sub, pattern = "UMAP")
#' pancreas_sub <- RunSCVELO(
#'   object = pancreas_sub,
#'   group.by = "SubCellType",
#'   linear_reduction = "PCA",
#'   nonlinear_reduction = reduction,
#'   compute_terminal_states = TRUE,
#'   compute_pseudotime = TRUE,
#'   backend = "cpp",
#'   show_plot = FALSE
#' )
#' pancreas_sub <- RunCellRank(
#'   object = pancreas_sub,
#'   group.by = "SubCellType",
#'   linear_reduction = "PCA",
#'   nonlinear_reduction = reduction,
#'   kernel_type = "pseudotime",
#'   time_key = "stochastic_pseudotime",
#'   backend = "cpp",
#'   show_plot = FALSE
#' )
#'
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "cellrank_terminal_states",
#'   reduction = reduction
#' )
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   features = "cellrank_fate_Lineage1",
#'   reduction = reduction
#' )
#'
#' CellRankPlot(
#'   pancreas_sub,
#'   plot_type = "circular"
#' )
#'
#' CellRankPlot(
#'   pancreas_sub,
#'   plot_type = "projection",
#'   reduction = reduction,
#'   group.by = "SubCellType"
#' )
#'
#' pancreas_sub <- RunDynamicFeatures(
#'   pancreas_sub,
#'   lineages = "stochastic_pseudotime",
#'   features = c("Rbp4", "Sst", "Pyy"),
#'   assay = "RNA"
#' )
#'
#' DynamicHeatmap(
#'   pancreas_sub,
#'   lineages = "stochastic_pseudotime",
#'   features = c("Rbp4", "Sst", "Pyy"),
#'   use_fitted = TRUE,
#'   assay = "RNA",
#'   cell_annotation = "SubCellType"
#' )
#'
#' DynamicPlot(
#'   pancreas_sub,
#'   lineages = "stochastic_pseudotime",
#'   features = c("Rbp4", "Sst", "Pyy"),
#'   assay = "RNA",
#'   group.by = "SubCellType"
#' )
RunCellRank <- function(
  object = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  adata = NULL,
  group.by = NULL,
  cores = 1,
  linear_reduction = NULL,
  nonlinear_reduction = NULL,
  basis = NULL,
  mode = "stochastic",
  fitting_by = "stochastic",
  magic_impute = FALSE,
  knn = 5,
  t = 2,
  min_shared_counts = 30,
  n_pcs = 30,
  n_neighbors = 30,
  stream_smooth = NULL,
  stream_density = 2,
  arrow_size = 5,
  arrow_length = 5,
  arrow_density = 0.5,
  calculate_velocity_genes = FALSE,
  denoise = FALSE,
  kinetics = FALSE,
  kernel_type = c("velocity", "pseudotime", "cytotrace", "wot", "moscot"),
  time_key = "dpt_pseudotime",
  time_field = "Time",
  time_values = NULL,
  moscot_args = list(),
  realtime_args = list(),
  growth_iters = 3L,
  tmap_out = "tmaps/tmap_out",
  recalculate = FALSE,
  estimator_type = c("GPCCA", "CFLARE"),
  use_connectivity_kernel = TRUE,
  velocity_weight = 0.8,
  connectivity_weight = 0.2,
  softmax_scale = 4,
  n_macrostates = NULL,
  schur_method = c("auto", "brandts", "krylov"),
  schur_n_components = NULL,
  n_cells_terminal = 10,
  terminal_states = NULL,
  terminal_state_agg = c("top_n", "union"),
  driver_lineages = NULL,
  compute_lineage_drivers = TRUE,
  backward = FALSE,
  backend = c("python", "cpp"),
  max_dense_gib = 8,
  show_plot = TRUE,
  save_plot = FALSE,
  plot_format = c("pdf", "png", "svg"),
  plot_dpi = 300,
  plot_prefix = "cellrank",
  legend.position = "on data",
  palette = "Chinese",
  palcolor = NULL,
  dirpath = "./cellrank",
  envname = NULL,
  conda = "auto",
  recompute_neighbors = TRUE,
  return_seurat = !is.null(srt),
  verbose = TRUE,
  srt = NULL
) {
  layer_x_missing <- missing(layer_x)
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  kernel_type <- match.arg(kernel_type)
  backend <- match.arg(backend)
  estimator_type_upper <- toupper(match.arg(estimator_type))
  terminal_state_agg <- match.arg(terminal_state_agg)
  schur_method <- match.arg(schur_method)
  if (identical(backend, "python") && identical(schur_method, "auto")) {
    schur_method <- "brandts"
  }

  if (identical(kernel_type, "moscot")) {
    if (isTRUE(backward)) {
      log_message(
        "{.arg backward = TRUE} is not supported for the forward-only moscot TemporalProblem path",
        message_type = "error"
      )
    }
    if (
      !is.list(moscot_args) ||
        is.null(names(moscot_args)) && length(moscot_args)
    ) {
      log_message(
        "{.arg moscot_args} must be a named list",
        message_type = "error"
      )
    }
    if (
      !is.list(realtime_args) ||
        is.null(names(realtime_args)) && length(realtime_args)
    ) {
      log_message(
        "{.arg realtime_args} must be a named list",
        message_type = "error"
      )
    }
    allowed_moscot <- c("growth", "prepare", "solve")
    allowed_realtime <- c("from_moscot", "transition")
    unknown_moscot <- setdiff(
      names(moscot_args) %||% character(),
      allowed_moscot
    )
    unknown_realtime <- setdiff(
      names(realtime_args) %||% character(),
      allowed_realtime
    )
    if (length(unknown_moscot)) {
      log_message(
        "Unknown {.arg moscot_args} section{?s}: {.val {paste(unknown_moscot, collapse = ', ')}}",
        message_type = "error"
      )
    }
    if (length(unknown_realtime)) {
      log_message(
        "Unknown {.arg realtime_args} section{?s}: {.val {paste(unknown_realtime, collapse = ', ')}}",
        message_type = "error"
      )
    }
    if (
      is.null(layer_x) ||
        (isTRUE(layer_x_missing) && identical(layer_x, "counts"))
    ) {
      layer_x <- "data"
    }
    if (!is.null(time_values) && !is.null(names(time_values))) {
      # Reticulate converts named R lists to Python mappings more reliably
      # than named atomic vectors on Windows.
      time_values <- as.list(time_values)
    }
    if (
      !isTRUE(use_connectivity_kernel) ||
        !isTRUE(all.equal(as.numeric(velocity_weight), 0.8)) ||
        !isTRUE(all.equal(as.numeric(connectivity_weight), 0.2))
    ) {
      log_message(
        "{.arg velocity_weight}, {.arg connectivity_weight}, and {.arg use_connectivity_kernel} do not control moscot; use {.arg realtime_args$transition}",
        message_type = "warning",
        verbose = verbose
      )
    }
  }

  if (identical(backend, "cpp")) {
    if (
      kernel_type == "moscot" &&
        !is.null(srt) &&
        (isTRUE(show_plot) || isTRUE(save_plot)) &&
        !length(srt@reductions)
    ) {
      log_message(
        "Plotting C++ moscot requires a Seurat reduction",
        message_type = "error"
      )
    }
    if (kernel_type == "wot" && isTRUE(backward)) {
      log_message(
        "{.arg backward = TRUE} is not supported by the forward Waddington-OT kernel",
        message_type = "error"
      )
    }
    warn_cpp_approximation(
      "RunCellRank(backend = \"cpp\")",
      reference_backend = "python"
    )
    srt <- run_cellrank_cpp(
      srt = srt,
      assay_y = assay_y,
      layer_y = layer_y,
      assay_x = assay_x,
      layer_x = layer_x,
      group.by = group.by,
      linear_reduction = linear_reduction,
      nonlinear_reduction = nonlinear_reduction,
      n_pcs = n_pcs,
      n_neighbors = n_neighbors,
      mode = mode,
      kernel_type = kernel_type,
      time_key = time_key,
      velocity_weight = velocity_weight,
      connectivity_weight = connectivity_weight,
      use_connectivity_kernel = use_connectivity_kernel,
      softmax_scale = softmax_scale,
      n_macrostates = n_macrostates,
      schur_n_components = schur_n_components,
      n_cells_terminal = n_cells_terminal,
      terminal_states = terminal_states,
      terminal_state_agg = terminal_state_agg,
      driver_lineages = driver_lineages,
      estimator_type = tolower(estimator_type_upper),
      backward = backward,
      schur_method = schur_method,
      recompute_neighbors = recompute_neighbors,
      time_field = time_field,
      growth_iters = growth_iters,
      tmap_out = tmap_out,
      recalculate = recalculate,
      time_values = time_values,
      moscot_args = moscot_args,
      realtime_args = realtime_args,
      fitting_by = fitting_by,
      magic_impute = magic_impute,
      magic_knn = knn,
      magic_t = t,
      min_shared_counts = min_shared_counts,
      denoise = denoise,
      kinetics = kinetics,
      calculate_velocity_genes = calculate_velocity_genes,
      compute_lineage_drivers = compute_lineage_drivers,
      max_dense_gib = max_dense_gib,
      cores = cores,
      return_seurat = return_seurat,
      verbose = verbose
    )
    if (isTRUE(show_plot) || isTRUE(save_plot)) {
      plot <- CellRankPlot(
        srt,
        plot_type = "fate",
        reduction = nonlinear_reduction
      )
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

  PrepareEnv(
    envname = envname,
    conda = conda,
    modules = c(
      "cellrank",
      if (kernel_type == "wot") "wot",
      if (kernel_type == "moscot") "moscot",
      if (isTRUE(magic_impute)) "magic"
    ),
    verbose = verbose
  )
  check_python("cellrank", envname = envname, conda = conda, verbose = verbose)
  if (kernel_type == "wot") {
    check_python("wot", envname = envname, conda = conda, verbose = verbose)
  }
  if (kernel_type == "moscot") {
    check_python("moscot", envname = envname, conda = conda, verbose = verbose)
  }
  if (isTRUE(magic_impute)) {
    check_python(
      "magic-impute",
      envname = envname,
      conda = conda,
      verbose = verbose
    )
  }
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

  estimator_type <- match.arg(estimator_type)
  plot_format <- match.arg(plot_format)

  if (use_connectivity_kernel) {
    if (velocity_weight <= 0 && connectivity_weight <= 0) {
      velocity_weight <- 0.5
      connectivity_weight <- 0.5
      log_message(
        "Both kernel weights are non-positive; using equal weights",
        message_type = "warning",
        verbose = verbose
      )
    } else if (velocity_weight <= 0) {
      velocity_weight <- 0
      connectivity_weight <- 1
    } else if (connectivity_weight <= 0) {
      velocity_weight <- 1
      connectivity_weight <- 0
    }
    weight_sum <- velocity_weight + connectivity_weight
    if (abs(weight_sum - 1.0) > 0.01) {
      log_message(
        "Kernel weights ({velocity_weight} + {connectivity_weight} = {weight_sum}) do not sum to 1.0. Normalizing...",
        message_type = "warning",
        verbose = verbose
      )
      velocity_weight <- velocity_weight / weight_sum
      connectivity_weight <- connectivity_weight / weight_sum
    }
  }

  if (!identical(kernel_type, "moscot") || !is.null(linear_reduction)) {
    linear_reduction <- resolve_trajectory_reduction(srt, linear_reduction)
  }

  if (!identical(kernel_type, "moscot") || !is.null(nonlinear_reduction)) {
    nonlinear_reduction <- resolve_trajectory_reduction(
      srt,
      nonlinear_reduction
    )
  }

  if (is.character(mode) && length(mode) == 1) {
    mode <- list(mode)
  }

  args <- mget(names(formals()))
  args <- runner_python_arguments(args, parent.frame())

  if (!is.null(srt)) {
    convert <- if (identical(kernel_type, "wot")) {
      wot_srt_to_adata
    } else {
      srt_to_adata
    }
    args[["adata"]] <- convert(
      object = srt,
      assay_x = assay_x,
      layer_x = layer_x,
      assay_y = assay_y,
      layer_y = layer_y,
      prepare_env = FALSE
    )
  }
  group_by_py <- group.by
  if ("group.by" %in% names(args)) {
    args[["group_by"]] <- args[["group.by"]]
    args[["group.by"]] <- NULL
  }
  groups <- py_to_r2(args[["adata"]]$obs)[[group_by_py]]
  args[["legend_loc"]] <- legend.position
  args[["n_jobs"]] <- cores
  args[["dpi"]] <- plot_dpi
  args[["fileprefix"]] <- plot_prefix
  args[["palette"]] <- palette_colors(
    levels(groups) %||% unique(groups),
    palette = palette,
    palcolor = palcolor
  )
  args <- args[
    !names(args) %in%
      c(
        "srt",
        "object",
        "assay_x",
        "layer_x",
        "assay_y",
        "layer_y",
        "return_seurat",
        "palette",
        "palcolor",
        "legend.position",
        "cores",
        "plot_dpi",
        "plot_prefix",
        "backend",
        "max_dense_gib",
        "envname",
        "conda"
      )
  ]
  if (identical(kernel_type, "moscot")) {
    args[["max_dense_gib"]] <- max_dense_gib
  }

  log_message("Running {.pkg CellRank} analysis...", verbose = verbose)
  functions <- import_bundled_python("functions", convert = TRUE)
  result <- do.call(functions$CellRank, args)
  log_message(
    "{.pkg CellRank} analysis completed",
    message_type = "success",
    verbose = verbose
  )

  adata <- result[[1]]
  estimator <- result[[2]]
  kernel <- result[[3]]
  payload <- if (length(result) >= 4L) result[[4]] else list()

  payload_frame <- function(x) {
    if (is.null(x) || is.null(x$values)) {
      return(NULL)
    }
    values <- as.matrix(x$values)
    if (!is.null(x$index) && length(x$index) == nrow(values)) {
      rownames(values) <- as.character(x$index)
    }
    if (!is.null(x$columns) && length(x$columns) == ncol(values)) {
      colnames(values) <- as.character(x$columns)
    }
    values
  }
  payload_fate <- payload_frame(payload$fate_probabilities)
  payload_drivers <- payload_frame(payload$lineage_drivers)

  if (isTRUE(return_seurat)) {
    srt_out <- adata_to_srt(adata, prepare_env = FALSE)

    py_to_cpp_cols <- c(
      macrostates_fwd = "cellrank_macrostate",
      term_states_fwd = "cellrank_terminal_states"
    )
    missing_py_cols <- character(0)
    for (py_col in names(py_to_cpp_cols)) {
      cpp_col <- py_to_cpp_cols[[py_col]]
      if (py_col %in% colnames(srt_out@meta.data)) {
        vals <- srt_out@meta.data[[py_col]]
        vals_chr <- as.character(vals)
        empty_state <- vals_chr %in%
          c("transient", "unassigned", "NA", "nan", "")
        if (any(empty_state, na.rm = TRUE)) {
          non_empty <- vals_chr[!empty_state & !is.na(vals_chr)]
          if (length(non_empty) > 0) {
            state_ids <- as.integer(factor(non_empty))
            out_vals <- integer(length(vals_chr))
            out_vals[!empty_state & !is.na(vals_chr)] <- state_ids
            srt_out@meta.data[[cpp_col]] <- out_vals
          } else {
            srt_out@meta.data[[cpp_col]] <- integer(length(vals_chr))
          }
        } else if (is.factor(vals)) {
          srt_out@meta.data[[cpp_col]] <- as.integer(vals)
        } else if (is.numeric(vals) || is.integer(vals)) {
          srt_out@meta.data[[cpp_col]] <- as.integer(vals)
        } else {
          srt_out@meta.data[[cpp_col]] <- as.integer(factor(vals))
        }
      } else {
        missing_py_cols <- c(missing_py_cols, py_col)
      }
    }
    if (length(missing_py_cols) > 0) {
      log_message(
        "{.pkg CellRank} Python output did not include expected obs column{?s}: {.val {paste(missing_py_cols, collapse = ', ')}}",
        message_type = "warning",
        verbose = verbose
      )
    }

    ap <- NULL
    obsm_keys <- tryCatch(
      if (inherits(adata$obsm, "python.builtin.object")) {
        as.character(reticulate::iterate(adata$obsm$keys()))
      } else {
        names(adata$obsm)
      },
      error = function(e) character(0)
    )
    ap_key <- if ("to_terminal_states" %in% obsm_keys) {
      "to_terminal_states"
    } else if ("lineages_fwd" %in% obsm_keys) {
      "lineages_fwd"
    }
    if (is.null(payload_fate) && !is.null(ap_key)) {
      ap_raw <- py_to_r2(adata$obsm[[ap_key]])
      if (inherits(ap_raw, c("matrix", "Matrix", "dgCMatrix", "data.frame"))) {
        ap <- as.matrix(ap_raw)
        rownames(ap) <- colnames(srt_out)
      }
    }
    if (!is.null(payload_fate)) {
      ap <- as.matrix(payload_fate)
      if (is.null(rownames(ap)) && nrow(ap) == ncol(srt_out)) {
        rownames(ap) <- colnames(srt_out)
      }
    }
    if (!is.null(ap) && nrow(ap) == ncol(srt_out)) {
      ap <- ap[colnames(srt_out), , drop = FALSE]
      fate_names <- colnames(ap) %||% paste0("lineage_", seq_len(ncol(ap)))
      fate_meta_names <- paste0(
        "cellrank_fate_",
        make.names(fate_names, unique = TRUE)
      )
      for (i in seq_along(fate_meta_names)) {
        srt_out@meta.data[[fate_meta_names[[i]]]] <- as.numeric(ap[, i])
      }
      colnames(ap) <- fate_names
      if (
        ncol(ap) >= 2L && !"cellrank_circular" %in% names(srt_out@reductions)
      ) {
        angles <- seq(0, 2 * pi, length.out = ncol(ap) + 1L)[-(ncol(ap) + 1L)]
        ap_norm <- ap / pmax(rowSums(ap), .Machine$double.eps)
        circular_embedding <- cbind(
          x = as.numeric(ap_norm %*% cos(angles)),
          y = as.numeric(ap_norm %*% sin(angles))
        )
        rownames(circular_embedding) <- rownames(ap_norm)
        colnames(circular_embedding) <- c("CRFATE_1", "CRFATE_2")
        srt_out[["cellrank_circular"]] <- SeuratObject::CreateDimReducObject(
          embeddings = circular_embedding,
          assay = SeuratObject::DefaultAssay(srt_out),
          key = "CRFATE_"
        )
      }
    }
    if ("term_states_fwd_probs" %in% colnames(srt_out@meta.data)) {
      srt_out@meta.data[["cellrank_terminal_membership_confidence"]] <-
        as.numeric(srt_out@meta.data[["term_states_fwd_probs"]])
    }
    fate_confidence_source <- "unavailable"
    if (!is.null(ap)) {
      srt_out@meta.data[["cellrank_fate_confidence"]] <-
        cellrank_fate_confidence_from_absorption(ap)
      fate_confidence_source <- if (!is.null(payload_fate)) {
        "normalized payload row maximum"
      } else {
        paste0(ap_key, " row maximum")
      }
    } else if ("term_states_fwd_probs" %in% colnames(srt_out@meta.data)) {
      srt_out@meta.data[["cellrank_fate_confidence"]] <-
        as.numeric(srt_out@meta.data[["term_states_fwd_probs"]])
      fate_confidence_source <- "term_states_fwd_probs fallback"
      log_message(
        "CellRank fate probabilities were unavailable; using terminal-state membership confidence as a fallback",
        message_type = "warning",
        verbose = verbose
      )
    }

    transition <- if ("cellrank_transition" %in% names(srt_out@graphs)) {
      srt_out@graphs[["cellrank_transition"]]
    } else {
      NULL
    }
    srt_out@tools[["CellRank"]] <- list(
      backend = "python",
      estimator = estimator_type,
      kernel = kernel_type,
      n_macrostates = if (
        !is.null(srt_out@meta.data[["cellrank_macrostate"]])
      ) {
        length(unique(srt_out@meta.data[["cellrank_macrostate"]]))
      } else {
        0L
      },
      absorption_probabilities = ap,
      fate_probabilities = ap,
      lineage_drivers = payload_drivers,
      transition_matrix = transition,
      transition_key = payload$transition_key %||% "cellrank_transition",
      temporal = payload$temporal %||% NULL,
      versions = payload$versions %||% list(),
      states = list(
        macrostates = payload$macrostates %||% character(),
        terminal_states = payload$terminal_states %||% character(),
        initial_states = payload$initial_states %||% character(),
        macrostate_names = payload$macrostate_names %||% character(),
        terminal_state_names = payload$terminal_state_names %||% character(),
        initial_state_names = payload$initial_state_names %||% character()
      ),
      parameters = list(
        kernel_type = kernel_type,
        estimator_type = estimator_type,
        n_macrostates = n_macrostates,
        n_cells_terminal = n_cells_terminal,
        backward = backward,
        fate_confidence_source = fate_confidence_source,
        schur_method = schur_method,
        schur_n_components = schur_n_components,
        terminal_states = terminal_states,
        terminal_state_agg = terminal_state_agg,
        driver_lineages = driver_lineages,
        compute_lineage_drivers = compute_lineage_drivers,
        actual = payload$parameters %||% list()
      )
    )

    srt_out@misc$cellrank <- list(
      estimator = estimator,
      kernel = kernel
    )

    if (is.null(srt)) {
      return(srt_out)
    } else {
      merged <- srt_append(srt_raw = srt, srt_append = srt_out)

      if (is.null(merged@misc$cellrank)) {
        merged@misc$cellrank <- srt_out@misc$cellrank
      }
      if (!is.null(srt_out@tools[["CellRank"]])) {
        merged@tools[["CellRank"]] <- srt_out@tools[["CellRank"]]
      }

      return(merged)
    }
  } else {
    adata$uns["cellrank_estimator_type"] <- estimator_type
    adata$uns["cellrank_kernel_type"] <- kernel_type
    return(adata)
  }
}

cellrank_fate_confidence_from_absorption <- function(absorption) {
  absorption <- as.matrix(absorption)
  if (
    !is.numeric(absorption) ||
      length(dim(absorption)) != 2L ||
      !ncol(absorption)
  ) {
    log_message(
      "CellRank absorption probabilities must be a numeric matrix with at least one lineage",
      message_type = "error"
    )
  }
  if (any(!is.finite(absorption))) {
    log_message(
      "CellRank absorption probabilities contain non-finite values",
      message_type = "error"
    )
  }
  fast_row_maxs(absorption)
}

cellrank_normalize_sparse_transition <- function(
  transition,
  min_self_loop = 0.01
) {
  transition <- Matrix::drop0(Matrix::Matrix(transition, sparse = TRUE))
  if (nrow(transition) != ncol(transition)) {
    log_message(
      "CellRank transition matrix must be square",
      message_type = "error"
    )
  }
  if (length(transition@x)) {
    transition@x[!is.finite(transition@x) | transition@x < 0] <- 0
    transition <- Matrix::drop0(transition)
  }
  row_sums <- Matrix::rowSums(transition)
  zero_rows <- which(!is.finite(row_sums) | row_sums <= 1e-12)
  if (length(zero_rows)) {
    transition <- transition +
      Matrix::sparseMatrix(
        i = zero_rows,
        j = zero_rows,
        x = 1,
        dims = dim(transition)
      )
    row_sums <- Matrix::rowSums(transition)
  }
  transition <- Matrix::Diagonal(x = 1 / pmax(row_sums, 1e-12)) %*% transition

  diagonal <- Matrix::diag(transition)
  needs_loop <- which(!is.finite(diagonal) | diagonal < min_self_loop)
  if (length(needs_loop)) {
    transition <- transition +
      Matrix::sparseMatrix(
        i = needs_loop,
        j = needs_loop,
        x = min_self_loop - pmax(diagonal[needs_loop], 0),
        dims = dim(transition)
      )
  }
  row_sums <- Matrix::rowSums(transition)
  Matrix::drop0(Matrix::Diagonal(x = 1 / pmax(row_sums, 1e-12)) %*% transition)
}

cellrank_density_normalize_connectivities <- function(connectivities) {
  connectivities <- Matrix::drop0(Matrix::Matrix(connectivities, sparse = TRUE))
  if (nrow(connectivities) != ncol(connectivities)) {
    log_message(
      "CellRank connectivity matrix must be square",
      message_type = "error"
    )
  }
  density <- Matrix::colSums(connectivities)
  density[!is.finite(density) | density <= 1e-15] <- 1
  density_inverse <- Matrix::Diagonal(x = 1 / density)
  cellrank_normalize_sparse_transition(
    density_inverse %*% connectivities %*% density_inverse,
    min_self_loop = 0
  )
}

cellrank_umap_connectivities <- function(knn_idx, knn_dist) {
  if (!identical(dim(knn_idx), dim(knn_dist))) {
    log_message(
      "CellRank KNN indices and distances must have the same dimensions",
      message_type = "error"
    )
  }
  idx_mat <- as.matrix(knn_idx)
  storage.mode(idx_mat) <- "integer"
  dist_mat <- as.matrix(knn_dist)
  storage.mode(dist_mat) <- "double"
  cellrank_umap_connectivities_cpp(idx_mat, dist_mat)
}

cellrank_hard_threshold_kernel <- function(
  connectivities,
  pseudotime,
  frac_to_keep = 0.3,
  backward = FALSE
) {
  connectivities <- Matrix::drop0(Matrix::Matrix(connectivities, sparse = TRUE))
  if (
    nrow(connectivities) != ncol(connectivities) ||
      length(pseudotime) != nrow(connectivities)
  ) {
    log_message(
      "CellRank connectivities and pseudotime dimensions do not agree",
      message_type = "error"
    )
  }
  if (
    !is.numeric(frac_to_keep) ||
      length(frac_to_keep) != 1L ||
      !is.finite(frac_to_keep) ||
      frac_to_keep < 0 ||
      frac_to_keep > 1
  ) {
    log_message(
      "{.arg frac_to_keep} must be between 0 and 1",
      message_type = "error"
    )
  }
  pseudotime <- as.numeric(pseudotime)
  if (any(!is.finite(pseudotime))) {
    log_message(
      "CellRank pseudotime contains non-finite values",
      message_type = "error"
    )
  }
  connectivities <- methods::as(
    methods::as(connectivities, "generalMatrix"),
    "CsparseMatrix"
  )
  cellrank_hard_threshold_kernel_cpp(
    connectivities = connectivities,
    pseudotime = pseudotime,
    frac_to_keep = frac_to_keep,
    backward = isTRUE(backward)
  )
}

cellrank_knn_from_connectivities <- function(connectivities, k) {
  graph <- if (inherits(connectivities, "sparseMatrix")) {
    connectivities
  } else {
    as.matrix(connectivities)
  }
  diag(graph) <- -Inf
  k <- min(as.integer(k), nrow(graph) - 1L)
  top <- if (inherits(graph, "sparseMatrix")) {
    thisutils::sparse_topk(graph, k, by = "row")
  } else {
    thisutils::dense_topk(graph, k, by = "row", decreasing = TRUE)
  }
  rownames(top$idx) <- rownames(graph)
  list(idx = top$idx, dist = 1 - pmax(top$value, 0))
}

run_cellrank_cpp <- function(
  srt,
  assay_y,
  layer_y,
  group.by,
  linear_reduction,
  nonlinear_reduction,
  n_pcs,
  n_neighbors,
  mode,
  kernel_type,
  time_key,
  velocity_weight,
  connectivity_weight,
  use_connectivity_kernel,
  softmax_scale,
  n_macrostates,
  n_cells_terminal,
  schur_n_components = NULL,
  terminal_states = NULL,
  terminal_state_agg = "top_n",
  driver_lineages = NULL,
  estimator_type = c("gpcca", "cflare"),
  backward = FALSE,
  schur_method = "auto",
  recompute_neighbors = TRUE,
  time_field = "Time",
  growth_iters = 3L,
  tmap_out = NULL,
  recalculate = FALSE,
  fitting_by = "stochastic",
  magic_impute = FALSE,
  magic_knn = 5,
  magic_t = 2,
  min_shared_counts = 30,
  denoise = FALSE,
  kinetics = FALSE,
  calculate_velocity_genes = FALSE,
  compute_lineage_drivers = TRUE,
  max_dense_gib = 8,
  cores,
  return_seurat,
  verbose,
  assay_x = "RNA",
  layer_x = "counts",
  time_values = NULL,
  moscot_args = list(),
  realtime_args = list()
) {
  estimator_type <- match.arg(estimator_type)
  if (kernel_type == "velocity") {
    mode <- as.character(mode)
    if (length(mode) != 1L || is.na(mode)) {
      log_message(
        "C++ CellRank velocity requires one {.arg mode}",
        message_type = "error"
      )
    }
  }
  if (isTRUE(use_connectivity_kernel)) {
    if (velocity_weight <= 0 && connectivity_weight <= 0) {
      velocity_weight <- 0.5
      connectivity_weight <- 0.5
    } else if (velocity_weight <= 0) {
      velocity_weight <- 0
      connectivity_weight <- 1
    } else if (connectivity_weight <= 0) {
      velocity_weight <- 1
      connectivity_weight <- 0
    } else {
      weight_sum <- velocity_weight + connectivity_weight
      velocity_weight <- velocity_weight / weight_sum
      connectivity_weight <- connectivity_weight / weight_sum
    }
  }
  if (is.null(srt)) {
    log_message(
      "{.arg backend = 'cpp'} requires {.arg srt}",
      message_type = "error"
    )
  }
  if (!isTRUE(return_seurat)) {
    log_message(
      "{.arg backend = 'cpp'} returns a {.cls Seurat} object only",
      message_type = "error"
    )
  }
  cells <- colnames(srt)
  n_cells <- length(cells)
  nonlinear_embedding <- NULL
  if (kernel_type != "moscot") {
    linear_reduction <- DefaultReduction(srt, pattern = linear_reduction)
    nonlinear_reduction <- DefaultReduction(srt, pattern = nonlinear_reduction)
    nonlinear_embedding <- as.matrix(srt@reductions[[
      nonlinear_reduction
    ]]@cell.embeddings[cells, , drop = FALSE])
    storage.mode(nonlinear_embedding) <- "double"
  }
  velocity_reduction <- paste0(mode, "_", nonlinear_reduction)
  velocity_reduction_fallback <- if (!identical(mode, "velocity")) {
    paste0("velocity", "_", nonlinear_reduction)
  } else {
    NULL
  }
  velocity_assay <- if (
    kernel_type == "velocity" && "Ms" %in% names(srt@assays)
  ) {
    key <- if (mode %in% names(srt@assays)) mode else "velocity"
    parameters <- srt@misc[[paste0(key, "_params")]]
    fitted_mode <- if (is.list(parameters)) parameters[["mode"]]
    if (
      key %in%
        names(srt@assays) &&
        (isTRUE(as.character(fitted_mode) == mode) ||
          (identical(key, mode) && is.null(fitted_mode)))
    ) {
      key
    }
  }
  existing_graph <- srt@graphs[["connectivities"]]
  graph_available <- isTRUE(recompute_neighbors) || !is.null(existing_graph)
  fitted_velocity <- kernel_type == "velocity" &&
    length(velocity_reduction) == 1L &&
    (velocity_reduction %in%
      names(srt@reductions) ||
      (!is.null(velocity_reduction_fallback) &&
        velocity_reduction_fallback %in% names(srt@reductions)))
  sparse_temporal_eligible <- estimator_type == "gpcca" &&
    kernel_type %in% c("moscot", "wot")
  sparse_graph_eligible <- estimator_type == "gpcca" &&
    (kernel_type == "cytotrace" ||
      (graph_available &&
        (kernel_type == "pseudotime" ||
          (kernel_type == "velocity" &&
            (fitted_velocity || !is.null(velocity_assay))))))
  if (sparse_graph_eligible && n_cells > 512L) {
    sparse_graph_eligible <- if (
      is.null(existing_graph) || isTRUE(recompute_neighbors)
    ) {
      isTRUE(min(as.double(n_neighbors), n_cells) <= n_cells / 16)
    } else {
      length(existing_graph@x) <= as.double(n_cells)^2 / 8
    }
  }
  if (identical(schur_method, "auto")) {
    dense_gib_est <- (as.double(n_cells) * as.double(n_cells) * 8 * 8) /
      (1024^3)
    if (
      (sparse_temporal_eligible || sparse_graph_eligible) &&
        (n_cells > 2000L || dense_gib_est > max_dense_gib)
    ) {
      schur_method <- "krylov"
    } else {
      schur_method <- "brandts"
    }
  }
  krylov_gpcca <- estimator_type == "gpcca" && schur_method == "krylov"
  sparse_temporal <- krylov_gpcca && sparse_temporal_eligible
  sparse_krylov <- krylov_gpcca && sparse_graph_eligible

  n_mac <- if (is.null(n_macrostates)) {
    n_schur <- if (n_cells < 100L) {
      5L
    } else if (n_cells < 500L) {
      8L
    } else if (n_cells < 2000L) {
      10L
    } else {
      15L
    }
    max(2L, n_schur - 2L)
  } else {
    as.integer(n_macrostates)
  }
  n_mac <- min(n_mac, n_cells)

  dense_columns <- if (sparse_krylov || sparse_temporal) {
    k <- min(n_cells, max(n_mac, schur_n_components %||% max(n_mac, 10L)))
    min(n_cells, max(2 * k + 8, 24)) + 1
  } else {
    n_cells
  }
  dense_estimate_gib <- assert_cpp_dense_budget(
    n_rows = n_cells,
    n_cols = dense_columns,
    copies = 8,
    max_dense_gib = max_dense_gib,
    context = "RunCellRank(backend = \"cpp\")"
  )

  if (
    identical(kernel_type, "velocity") &&
      !velocity_reduction %in% names(srt@reductions) &&
      !is.null(velocity_reduction_fallback) &&
      velocity_reduction_fallback %in% names(srt@reductions)
  ) {
    log_message(
      "Using {.val {velocity_reduction_fallback}} as the velocity reduction (e.g. an object converted from scVelo)",
      message_type = "warning",
      verbose = verbose
    )
    velocity_reduction <- velocity_reduction_fallback
  }
  pt_key <- time_key
  graph_connectivities <- if (!is.null(existing_graph)) {
    existing_graph[cells, cells, drop = FALSE]
  } else {
    NULL
  }
  has_pseudotime <- pt_key %in%
    colnames(srt@meta.data) ||
    "dpt_pseudotime" %in% colnames(srt@meta.data)
  needs_velocity <- identical(kernel_type, "velocity") ||
    (identical(kernel_type, "pseudotime") && !has_pseudotime)
  cellrank_input <- if (
    kernel_type == "velocity" && (!fitted_velocity || !is.null(velocity_assay))
  ) {
    new.env(parent = emptyenv())
  }
  if (!is.null(velocity_assay)) {
    moments <- GetAssayData5(srt, assay = "Ms", layer = "counts")
    velocity <- GetAssayData5(srt, assay = velocity_assay, layer = "counts")
    genes <- rownames(moments)
    if (
      !setequal(genes, rownames(velocity)) ||
        !all(cells %in% colnames(moments)) ||
        !all(cells %in% colnames(velocity))
    ) {
      log_message(
        "Stored CellRank moments and velocities must have aligned genes and cells",
        message_type = "error"
      )
    }
    metadata <- if ("RNA" %in% names(srt@assays)) {
      GetFeaturesData(srt, assay = "RNA")
    }
    mask <- paste0(velocity_assay, "_genes")
    if (mask %in% colnames(metadata)) {
      selected <- metadata[match(genes, rownames(metadata)), mask]
      if (!is.logical(selected) || anyNA(selected)) {
        log_message(
          "Stored CellRank velocity gene selection must be a complete logical mask",
          message_type = "error"
        )
      }
      genes <- genes[selected]
    }
    assert_cpp_dense_budget(
      length(cells),
      length(genes),
      copies = 4,
      max_dense_gib = max_dense_gib,
      context = "C++ CellRank gene-space velocity"
    )
    cellrank_input$moments <- disk_gene_matrix(
      moments[genes, cells, drop = FALSE],
      "CellRank velocity moments",
      "rows"
    )
    cellrank_input$velocity <- disk_gene_matrix(
      velocity[genes, cells, drop = FALSE],
      "CellRank gene velocities",
      "rows"
    )
  } else if (
    isTRUE(needs_velocity) && !velocity_reduction %in% names(srt@reductions)
  ) {
    log_message(
      "Running {.fn RunSCVELO} cpp backend before {.fn RunCellRank}",
      verbose = verbose
    )
    srt <- run_scanpy_cpp(
      srt = srt,
      assay_x = assay_x,
      assay_y = assay_y,
      layer_y = layer_y,
      group.by = group.by,
      linear_reduction = linear_reduction,
      nonlinear_reduction = nonlinear_reduction,
      n_pcs = n_pcs,
      n_neighbors = n_neighbors,
      mode = mode,
      filter_genes = TRUE,
      normalize_per_cell = TRUE,
      log_transform = TRUE,
      min_shared_counts = min_shared_counts,
      compute_terminal_states = FALSE,
      compute_pseudotime = FALSE,
      compute_velocity_confidence = FALSE,
      fitting_by = fitting_by,
      magic_impute = magic_impute,
      magic_knn = magic_knn,
      magic_t = magic_t,
      denoise = denoise,
      kinetics = kinetics,
      calculate_velocity_genes = calculate_velocity_genes,
      cores = cores,
      return_seurat = TRUE,
      verbose = verbose,
      max_dense_gib = max_dense_gib,
      cellrank_input = cellrank_input
    )
  } else if (isTRUE(needs_velocity)) {
    log_message(
      "Reusing existing {.field {velocity_reduction}} reduction for {.fn RunCellRank}",
      verbose = verbose
    )
  }
  ve <- NULL
  if (isTRUE(needs_velocity) || identical(kernel_type, "velocity")) {
    if (velocity_reduction %in% names(srt@reductions)) {
      ve <- as.matrix(srt@reductions[[velocity_reduction]]@cell.embeddings)
      storage.mode(ve) <- "double"
    } else if (is.null(velocity_assay)) {
      log_message(
        "Velocity reduction {.val {velocity_reduction}} is not available",
        message_type = "error"
      )
    }
  }
  gene_velocity <- !is.null(cellrank_input$moments)
  graph_transition <- NULL
  if (kernel_type != "moscot") {
    le <- as.matrix(srt@reductions[[linear_reduction]]@cell.embeddings[
      cells,
      seq_len(min(
        n_pcs,
        ncol(srt@reductions[[linear_reduction]]@cell.embeddings)
      )),
      drop = FALSE
    ])
    storage.mode(le) <- "double"
    knn_k <- max(1L, min(as.integer(n_neighbors) - 1L, n_cells - 1L))
    knn <- if (kernel_type == "wot" && !isTRUE(use_connectivity_kernel)) {
      NULL
    } else if (!isTRUE(recompute_neighbors) && !is.null(graph_connectivities)) {
      if (needs_velocity && !gene_velocity) {
        cellrank_knn_from_connectivities(graph_connectivities, knn_k)
      }
    } else {
      find_knn(
        reference = le,
        k = knn_k,
        metric = "euclidean",
        exclude_self = TRUE,
        cores = as.integer(cores)
      )
    }
    if (
      !is.null(knn) &&
        (isTRUE(recompute_neighbors) ||
          ((gene_velocity ||
            kernel_type %in% c("cytotrace", "wot", "moscot")) &&
            is.null(graph_connectivities)))
    ) {
      graph_connectivities <- cellrank_umap_connectivities(
        knn_idx = knn[["idx"]],
        knn_dist = knn[["dist"]]
      )
    }
    if (gene_velocity && krylov_gpcca) {
      sparse_krylov <- length(graph_connectivities@x) <=
        as.double(n_cells)^2 / 8
    }
    if (
      isTRUE(use_connectivity_kernel) &&
        connectivity_weight > 0 &&
        !is.null(graph_connectivities)
    ) {
      graph_transition <- cellrank_density_normalize_connectivities(
        graph_connectivities
      )
      if (kernel_type == "wot" && sparse_temporal) {
        sparse_temporal <- inherits(graph_transition, "CsparseMatrix") &&
          length(graph_transition@x) <= as.double(n_cells)^2 / 16
      }
      if (!sparse_krylov && !sparse_temporal) {
        graph_transition <- as.matrix(graph_transition)
      }
    }
  }

  combine_with_connectivity <- function(main_transition) {
    if (!isTRUE(use_connectivity_kernel) || connectivity_weight <= 0) {
      return(list(transition = main_transition, combined = FALSE))
    }
    connectivity_transition <- graph_transition
    if (is.null(connectivity_transition)) {
      connectivity_transition <- cellrank_connectivity_kernel_cpp(
        knn_idx = knn[["idx"]],
        knn_dist = knn[["dist"]]
      )
    }
    if (velocity_weight <= 0) {
      return(list(transition = connectivity_transition, combined = TRUE))
    }
    if (
      kernel_type == "wot" &&
        sparse_temporal &&
        !inherits(main_transition, "sparseMatrix")
    ) {
      connectivity_transition <- as.matrix(connectivity_transition)
    }
    weight_sum <- velocity_weight + connectivity_weight
    list(
      transition = (velocity_weight / weight_sum) *
        main_transition +
        (connectivity_weight / weight_sum) * connectivity_transition,
      combined = TRUE
    )
  }

  T_mat <- NULL
  kernel_used <- kernel_type
  pseudotime_source <- NULL

  if (kernel_type == "velocity") {
    main_transition <- if (gene_velocity) {
      graph <- methods::as(
        methods::as(
          methods::as(graph_connectivities, "dMatrix"),
          "generalMatrix"
        ),
        "CsparseMatrix"
      )
      transition <- cellrank_gene_velocity_cpp(
        cellrank_input$moments,
        cellrank_input$velocity,
        graph,
        softmax_scale,
        backward = isTRUE(backward)
      )
      rm(cellrank_input)
      if (sparse_krylov) transition else as.matrix(transition)
    } else {
      cellrank_velocity_kernel_cpp(
        velocity_embedding = ve,
        embedding = nonlinear_embedding,
        knn_idx = knn[["idx"]],
        backward = isTRUE(backward),
        softmax_scale = softmax_scale,
        sparse_output = sparse_krylov
      )
    }
    combined <- combine_with_connectivity(main_transition)
    T_mat <- combined$transition
    if (isTRUE(combined$combined)) {
      kernel_used <- "velocity_connectivity_combined"
    }
  } else if (kernel_type == "pseudotime") {
    pt_use <- pt_key
    if (
      !pt_use %in% colnames(srt@meta.data) &&
        "dpt_pseudotime" %in% colnames(srt@meta.data)
    ) {
      pt_use <- "dpt_pseudotime"
      log_message(
        "Using {.val {pt_use}} as the pseudotime (e.g. an object converted from scanpy)",
        message_type = "warning",
        verbose = verbose
      )
    }
    if (pt_use %in% colnames(srt@meta.data)) {
      pseudotime <- as.numeric(srt@meta.data[[pt_use]])
    } else {
      log_message(
        "Pseudotime not found; computing velocity pseudotime",
        message_type = "warning",
        verbose = verbose
      )
      ts_result <- scanpy_terminal_states_cpp(
        velocity_embedding = ve,
        embedding = nonlinear_embedding,
        knn_idx = knn[["idx"]],
        n_neighbors_velo = knn_k,
        seed = 0L
      )
      vpt_result <- scanpy_pseudotime_cpp(
        velocity_embedding = ve,
        embedding = nonlinear_embedding,
        knn_idx = knn[["idx"]],
        root_cells = ts_result[["root_cells"]],
        end_points = ts_result[["end_points"]],
        n_neighbors_velo = knn_k
      )
      pseudotime <- as.numeric(vpt_result[["pseudotime"]])
      pt_use <- "velocity_pseudotime_fallback"
    }
    pseudotime_source <- pt_use
    main_transition <- if (!is.null(graph_connectivities)) {
      transition <- cellrank_hard_threshold_kernel(
        connectivities = graph_connectivities,
        pseudotime = pseudotime,
        frac_to_keep = 0.3,
        backward = isTRUE(backward)
      )
      if (sparse_krylov) transition else as.matrix(transition)
    } else {
      cellrank_pseudotime_kernel_cpp(
        pseudotime = pseudotime,
        knn_idx = knn[["idx"]],
        cell_weights = rep(1, length(pseudotime)),
        backward = isTRUE(backward)
      )
    }
    combined <- combine_with_connectivity(main_transition)
    T_mat <- combined$transition
    if (isTRUE(combined$combined)) {
      kernel_used <- "pseudotime_connectivity_combined"
    }
  } else if (kernel_type == "wot") {
    sparse_temporal <- sparse_temporal &&
      (!isTRUE(use_connectivity_kernel) ||
        connectivity_weight <= 0 ||
        !is.null(graph_transition))
    main_transition <- cellrank_wot_maps(
      srt,
      assay_x,
      layer_x,
      time_field,
      growth_iters,
      tmap_out,
      recalculate,
      verbose,
      sparse_output = sparse_temporal
    )
    combined <- combine_with_connectivity(main_transition)
    T_mat <- combined$transition
    if (isTRUE(combined$combined)) kernel_used <- "wot_connectivity_combined"
  } else if (kernel_type == "moscot") {
    temporal <- cellrank_moscot_transition(
      srt,
      assay_x,
      layer_x,
      time_field,
      time_values,
      moscot_args,
      realtime_args,
      linear_reduction,
      n_pcs,
      max_dense_gib,
      verbose,
      assay_y = assay_y,
      layer_y = layer_y,
      sparse_output = sparse_temporal
    )
    T_mat <- temporal$transition
    srt[["cellrank_moscot_time"]] <- temporal$time
    for (key in setdiff(names(temporal$scores), names(srt@meta.data))) {
      srt[[key]] <- temporal$scores[[key]]
    }
    srt@tools[["CellRank"]]$temporal <- temporal$temporal
  } else if (kernel_type == "cytotrace") {
    expr <- GetAssayData5(srt, assay = assay_x, layer = layer_x)[,
      cells,
      drop = FALSE
    ]
    graph <- methods::as(
      methods::as(graph_connectivities, "generalMatrix"),
      "CsparseMatrix"
    )
    moments <- if ("Ms" %in% names(srt@assays)) {
      x <- GetAssayData5(srt, assay = "Ms", layer = "counts")
      if (
        !all(rownames(expr) %in% rownames(x)) || !all(cells %in% colnames(x))
      ) {
        log_message(
          "Stored CytoTRACE moments must match the expression genes and cells",
          message_type = "error"
        )
      }
      cellrank_expression_input(x[rownames(expr), cells, drop = FALSE])
    }
    score <- cellrank_cytotrace_score_cpp(
      cellrank_expression_input(expr),
      graph,
      moments = moments
    )
    srt[["cytotrace_score"]] <- score$score
    srt[["cytotrace_pseudotime"]] <- score$pseudotime
    srt[["cytotrace_num_exp_genes"]] <- score$detected
    srt[["cellrank_pseudotime"]] <- score$pseudotime
    pseudotime_source <- "cytotrace_pseudotime"
    main_transition <- cellrank_hard_threshold_kernel(
      connectivities = graph,
      pseudotime = score$pseudotime,
      frac_to_keep = .3,
      backward = isTRUE(backward)
    )
    if (!sparse_krylov) {
      main_transition <- as.matrix(main_transition)
    }
    combined <- combine_with_connectivity(main_transition)
    T_mat <- combined$transition
    if (isTRUE(combined$combined)) {
      kernel_used <- "cytotrace_connectivity_combined"
    }
    srt@tools[["CellRank"]]$cytotrace <- list(
      selected_genes = rownames(expr)[score$selected],
      gene_correlation = stats::setNames(score$correlation, rownames(expr))
    )
  }

  if (sparse_krylov || (sparse_temporal && inherits(T_mat, "sparseMatrix"))) {
    T_mat <- methods::as(methods::as(T_mat, "generalMatrix"), "CsparseMatrix")
  } else {
    storage.mode(T_mat) <- "double"
  }
  original_moscot_transition <- if (kernel_type == "moscot") T_mat else NULL
  driver_terminal_rows <- NULL
  if (!is.null(terminal_states)) {
    terminal_cells <- intersect(as.character(terminal_states), cells)
    if (!is.null(group.by) && group.by %in% colnames(srt@meta.data)) {
      group_cells <- cells[
        as.character(srt@meta.data[[group.by]]) %in%
          as.character(terminal_states)
      ]
      terminal_cells <- union(terminal_cells, group_cells)
    }
    if (
      identical(terminal_state_agg, "top_n") &&
        length(terminal_cells) > n_cells_terminal
    ) {
      terminal_cells <- terminal_cells[seq_len(n_cells_terminal)]
    }
    terminal_idx <- match(terminal_cells, cells)
    terminal_idx <- terminal_idx[!is.na(terminal_idx)]
    if (isTRUE(compute_lineage_drivers) && length(terminal_idx)) {
      driver_terminal_rows <- T_mat[terminal_idx, , drop = FALSE]
    }
    if (length(terminal_idx)) {
      T_mat[terminal_idx, ] <- 0
      T_mat[cbind(terminal_idx, terminal_idx)] <- 1
    }
  }

  if (identical(estimator_type, "cflare")) {
    result <- cellrank_cflare_cpp(
      T_ = T_mat,
      n_states = n_mac,
      preserve_kernel = gene_velocity ||
        kernel_type %in% c("cytotrace", "wot", "moscot")
    )
  } else {
    result <- cellrank_gpcca_cpp(
      T_ = T_mat,
      n_states = n_mac,
      n_cells_terminal = as.integer(n_cells_terminal),
      schur_n_components = as.integer(schur_n_components %||% max(n_mac, 10L)),
      preserve_kernel = gene_velocity ||
        kernel_type %in% c("cytotrace", "wot", "moscot"),
      krylov = identical(schur_method, "krylov"),
      check_terminal_reachability = kernel_type %in% c("wot", "moscot")
    )
    reachability <- result[["terminal_reachability"]]
    if (!is.null(reachability) && any(reachability > 0L)) {
      log_message(
        "{reachability[['unreachable']]} cells cannot reach the selected terminal states; {reachability[['partial']]} can also enter an unselected closed class. Returned values for these cells are not unconditional fate probabilities.",
        message_type = "warning",
        verbose = TRUE
      )
    }
  }
  srt[["cellrank_terminal_states"]] <- as.integer(result[["terminal_states"]])
  srt[["cellrank_fate_confidence"]] <- as.numeric(result[["fate_confidence"]])
  srt[["cellrank_macrostate"]] <- as.integer(result[["macrostate_assignment"]])
  if (!is.null(ve)) {
    colnames(ve) <- colnames(nonlinear_embedding)
    rownames(ve) <- cells
    srt[["cellrank_velocity"]] <- SeuratObject::CreateDimReducObject(
      embeddings = ve,
      assay = SeuratObject::DefaultAssay(srt),
      key = "CRVELO_"
    )
  }

  if ("absorption_probabilities" %in% names(result)) {
    ap <- result[["absorption_probabilities"]]
    rownames(ap) <- cells
    lineage_names <- paste0("Lineage", seq_len(ncol(ap)))
    colnames(ap) <- lineage_names
    srt@tools[["CellRank"]]$absorption_probabilities <- ap
    srt@tools[["CellRank"]]$fate_probabilities <- ap
    for (lineage in lineage_names) {
      srt[[paste0("cellrank_fate_", lineage)]] <- as.numeric(ap[, lineage])
    }
    if (isTRUE(compute_lineage_drivers)) {
      expression <- GetAssayData5(srt, assay = assay_x, layer = layer_x)[,
        cells,
        drop = FALSE
      ]
      lineage_idx <- integer()
      if (!is.null(driver_lineages)) {
        requested <- as.character(driver_lineages)
        lineage_idx <- match(requested, lineage_names)
        use_index <- is.na(lineage_idx) &
          !is.na(requested) &
          grepl("^[0-9]+$", requested)
        lineage_idx[use_index] <- suppressWarnings(as.integer(requested[
          use_index
        ]))
        if (
          !length(lineage_idx) ||
            anyNA(lineage_idx) ||
            any(lineage_idx < 1L | lineage_idx > length(lineage_names))
        ) {
          log_message(
            "{.arg driver_lineages} must select existing lineages: {.val {lineage_names}}",
            message_type = "error"
          )
        }
      }
      driver_fates <- ap
      if (ncol(ap) == 1L) {
        if (!is.null(driver_terminal_rows)) {
          T_mat[terminal_idx, ] <- driver_terminal_rows
        }
        driver_fates[, 1L] <- cellrank_stationary_distribution_cpp(T_mat)
      }
      drivers <- cellrank_lineage_drivers_cpp(
        cellrank_expression_input(expression, dense = TRUE),
        driver_fates,
        lineage_idx
      )
      lineage_names <- paste0("Lineage", drivers[["lineage_idx"]])
      driver_table <- as.data.frame(cbind(
        drivers[["correlation"]],
        drivers[["pval"]]
      ))
      colnames(driver_table) <- c(
        paste0(lineage_names, "_corr"),
        paste0(lineage_names, "_pval")
      )
      rownames(driver_table) <- rownames(expression)
      srt@tools[["CellRank"]]$lineage_drivers <- driver_table
    }
  }
  if ("lineage_assignment" %in% names(result)) {
    srt@tools[["CellRank"]]$lineage_assignment <- as.integer(result[[
      "lineage_assignment"
    ]])
  }
  if ("chi" %in% names(result)) {
    srt@tools[["CellRank"]]$chi <- result[["chi"]]
  }
  if ("coarse_transition" %in% names(result)) {
    srt@tools[["CellRank"]]$coarse_transition <- result[["coarse_transition"]]
  }
  if ("absorption_method" %in% names(result)) {
    srt@tools[["CellRank"]]$absorption_diagnostics <- list(
      method = result[["absorption_method"]],
      iterations = result[["absorption_iterations"]],
      residual = result[["absorption_residual"]],
      converged = result[["absorption_converged"]],
      n_terminal_states = result[["n_terminal_states"]],
      n_terminal_cells = result[["n_terminal_cells"]]
    )
  }

  transition <- Matrix::Matrix(
    original_moscot_transition %||% result[["transition_matrix"]],
    sparse = TRUE
  )
  dimnames(transition) <- list(cells, cells)
  srt@tools[["CellRank"]] <- c(
    srt@tools[["CellRank"]],
    list(
      backend = "cpp",
      implementation = list(
        exact_reference = FALSE,
        scope = if (kernel_type == "velocity") {
          paste0(
            if (gene_velocity) "gene-space correlation" else "projected cosine",
            " velocity kernel, approximate macrostates, and cell-level absorption"
          )
        } else {
          "shared-graph transition kernel, approximate macrostates, and cell-level absorption"
        },
        dense_working_set_gib_lower_bound = dense_estimate_gib
      ),
      estimator = paste0(estimator_type, "_approximation"),
      kernel = kernel_used,
      transition_matrix = transition,
      transition_cells = cells,
      n_macrostates = result[["n_macrostates"]],
      eigenvalues = result[["eigenvalues"]],
      schur_vectors = result[["schur_vectors"]],
      stationary_distribution = result[["stationary_distribution"]],
      parameters = list(
        mode = mode,
        kernel_type = kernel_type,
        estimator_type = estimator_type,
        softmax_scale = softmax_scale,
        n_macrostates = n_mac,
        n_cells_terminal = as.integer(n_cells_terminal),
        schur_n_components = as.integer(
          schur_n_components %||% max(n_mac, 10L)
        ),
        schur_method = schur_method,
        terminal_states = terminal_states,
        terminal_state_agg = terminal_state_agg,
        driver_lineages = driver_lineages,
        recompute_neighbors = isTRUE(recompute_neighbors),
        fitting_by = fitting_by,
        magic_impute = isTRUE(magic_impute),
        magic_knn = as.integer(magic_knn),
        magic_t = as.integer(magic_t),
        min_shared_counts = as.integer(min_shared_counts),
        denoise = isTRUE(denoise),
        kinetics = isTRUE(kinetics),
        calculate_velocity_genes = isTRUE(calculate_velocity_genes),
        backward = backward,
        pseudotime_source = pseudotime_source,
        time_key = time_key,
        compute_lineage_drivers = isTRUE(compute_lineage_drivers),
        max_dense_gib = max_dense_gib
      )
    )
  )
  log_message(
    "{.pkg CellRank} cpp backend ({.val {estimator_type}} + {.val {kernel_used}} kernel) completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

cellrank_expression_input <- function(x, dense = FALSE) {
  if (is_disk_matrix(x)) {
    if (
      !length(x@col_idx) &&
        !length(x@row_idx) &&
        disk_sparse_bytes(x) <= 32 * 1024^2
    ) {
      return(disk_ensure_dgc(x))
    }
    depth <- disk_entry_bounds(x)
    if (
      !is.null(depth) &&
        disk_sparse_bytes(x, sum(as.double(depth))) <= 128 * 1024^2
    ) {
      return(disk_ensure_dgc(x))
    }
    blocks <- disk_column_chunks(x, depth)
    if (length(blocks) == 1L) {
      return(disk_ensure_dgc(x))
    }
    budget <- 48 * 1024^2
    cache <- new.env(parent = emptyenv())
    read <- function(i) {
      key <- as.character(i)
      if (!is.null(cache[[key]])) {
        return(cache[[key]])
      }
      block <- disk_ensure_dgc(x, cells = blocks[[i]])
      size <- disk_sparse_bytes(block, length(block@x))
      if (size <= budget) {
        cache[[key]] <- block
        budget <<- budget - size
      }
      block
    }
    input <- list(shape = dim(x), count = length(blocks), read = read)
    if (x@dtype == "uint32" && x@transform == "none") {
      input$stream <- function(i) disk_ensure_dgc(x, cells = blocks[[i]])
      if (
        !length(x@row_idx) &&
          !is.null(depth) &&
          sum(as.double(depth)) > 2^24 &&
          file.exists(file.path(x@path, "stats.bin"))
      ) {
        input$detected <- function() as.integer(disk_col_sums(x > 0))
      }
    }
    return(input)
  }
  if (dense && !inherits(x, "sparseMatrix")) {
    return(as.matrix(x))
  }
  disk_ensure_dgc(x)
}
