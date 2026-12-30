commot_validate_param_list <- function(x, name) {
  if (
    !is.list(x) ||
      (length(x) > 0L && (is.null(names(x)) || any(!nzchar(names(x)))))
  ) {
    log_message("{.arg {name}} must be a named list", message_type = "error")
  }
  invisible(TRUE)
}


commot_validate_matrix <- function(x) {
  if (
    (!is.matrix(x) && !methods::is(x, "Matrix") && !is_disk_matrix(x)) ||
      is.null(rownames(x)) ||
      is.null(colnames(x)) ||
      anyNA(rownames(x)) ||
      anyNA(colnames(x)) ||
      any(!nzchar(rownames(x))) ||
      any(!nzchar(colnames(x))) ||
      anyDuplicated(rownames(x)) ||
      anyDuplicated(colnames(x))
  ) {
    log_message(
      "COMMOT expression must be a named matrix with unique feature and cell IDs",
      message_type = "error"
    )
  }
  if (matrix_value_issue(x) != 0L) {
    log_message(
      "COMMOT expression must contain finite non-negative values",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

commot_input <- function(srt, group.by, assay, layer, image, coord.cols) {
  input <- spatial_communication_input(
    srt,
    group.by,
    assay,
    layer,
    image,
    coord.cols,
    "COMMOT",
    commot_validate_matrix
  )
  list(
    expression = input$expression,
    coordinates = input$coords$data,
    cells = input$cells,
    groups = input$groups,
    source = input$plot_coordinates$source,
    assay = input$assay,
    plot_coordinates = input$plot_coordinates$coordinates
  )
}

commot_runtime <- function(envname, verbose) {
  PrepareEnv(
    envname = envname,
    modules = "commot",
    configure_runtime = FALSE,
    verbose = verbose
  )
  requirements <- env_requirements(modules = "commot", verbose = FALSE)$packages
  available <- check_python(
    requirements,
    envname = envname,
    verbose = FALSE
  )
  if (!isTRUE(available)) {
    log_message(
      "The isolated {.file {envname}} environment is missing official COMMOT dependencies",
      message_type = "error"
    )
  }
  conda <- resolve_conda("auto")
  python <- resolve_python_executable(envname = envname, conda = conda)
  normalizePath(python, winslash = "/", mustWork = TRUE)
}


commot_write_inputs <- function(input, workdir) {
  matrix_path <- file.path(workdir, "expression.mtx")
  features_path <- file.path(workdir, "features.tsv")
  metadata_path <- file.path(workdir, "metadata.tsv")
  coordinates_path <- file.path(workdir, "coordinates.tsv")
  disk_write_mtx(input$expression, matrix_path)
  write_tsv(data.frame(feature_id = rownames(input$expression)), features_path)
  write_tsv(
    data.frame(cell_id = input$cells, group = input$groups),
    metadata_path
  )
  write_tsv(
    data.frame(
      cell_id = input$cells,
      x = as.numeric(input$coordinates$x),
      y = as.numeric(input$coordinates$y)
    ),
    coordinates_path
  )
  list(
    matrix_path = normalizePath(matrix_path, winslash = "/", mustWork = TRUE),
    features_path = normalizePath(
      features_path,
      winslash = "/",
      mustWork = TRUE
    ),
    metadata_path = normalizePath(
      metadata_path,
      winslash = "/",
      mustWork = TRUE
    ),
    coordinates_path = normalizePath(
      coordinates_path,
      winslash = "/",
      mustWork = TRUE
    )
  )
}

commot_read_table <- function(
  path,
  required,
  numeric,
  label,
  allow_empty = FALSE
) {
  if (!file.exists(path)) {
    log_message(
      "COMMOT did not produce {.val {label}} output",
      message_type = "error"
    )
  }
  value <- tryCatch(
    read_runner_output_table(
      path,
      sep = ",",
      id.cols = c(
        "cell_id",
        "group",
        "sender",
        "receiver",
        "ligand",
        "receptor",
        "interaction_name",
        "pathway_name",
        "key"
      )
    ),
    error = function(e) {
      log_message(
        "Unable to read COMMOT {.val {label}} output: {conditionMessage(e)}",
        message_type = "error"
      )
    }
  )
  if (
    !all(required %in% colnames(value)) ||
      (!isTRUE(allow_empty) && nrow(value) == 0L)
  ) {
    log_message(
      "COMMOT returned invalid {.val {label}} columns or no rows",
      message_type = "error"
    )
  }
  for (column in intersect(numeric, colnames(value))) {
    value[[column]] <- suppressWarnings(as.numeric(value[[column]]))
    finite_or_missing <- is.finite(value[[column]]) | is.na(value[[column]])
    if (!all(finite_or_missing)) {
      log_message(
        "COMMOT {.val {label}} has invalid numeric values in {.field {column}}",
        message_type = "error"
      )
    }
  }
  value
}

commot_validate_manifest <- function(
  manifest,
  input,
  communication,
  cluster_table,
  direction_table
) {
  cell_ids <- as.character(unlist(
    manifest$cell_ids %||% character(),
    use.names = FALSE
  ))
  feature_ids <- as.character(unlist(
    manifest$feature_ids %||% character(),
    use.names = FALSE
  ))
  valid <- identical(as.integer(manifest$n_obs), ncol(input$expression)) &&
    identical(as.integer(manifest$n_vars), nrow(input$expression)) &&
    identical(cell_ids, input$cells) &&
    identical(feature_ids, rownames(input$expression)) &&
    identical(as.integer(manifest$n_communication_rows), nrow(communication)) &&
    identical(as.integer(manifest$n_cluster_rows), nrow(cluster_table)) &&
    identical(as.integer(manifest$n_direction_rows), nrow(direction_table)) &&
    identical(as.character(manifest$coordinate_space), "raw")
  if (!isTRUE(valid)) {
    log_message(
      "COMMOT manifest does not match the submitted matrix, IDs, coordinates, or outputs",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

commot_artifact_path <- function(output.dir, result.name) {
  output.dir <- output.dir %||% file.path(getwd(), "commot_results")
  output.dir <- normalizePath(
    path.expand(output.dir),
    winslash = "/",
    mustWork = FALSE
  )
  filename <- paste0(
    "commot_",
    gsub("[^A-Za-z0-9_.-]", "_", result.name),
    ".h5ad"
  )
  file.path(output.dir, filename)
}

commot_copy_h5ad <- function(source, destination, overwrite) {
  if (!file.exists(source)) {
    log_message(
      "COMMOT requested H5AD output is absent",
      message_type = "error"
    )
  }
  if (file.exists(destination) && !isTRUE(overwrite)) {
    log_message(
      "COMMOT H5AD already exists at {.file {destination}}; set {.arg overwrite = TRUE}",
      message_type = "error"
    )
  }
  directory <- dirname(destination)
  if (!dir.exists(directory) && !dir.create(directory, recursive = TRUE)) {
    log_message(
      "Unable to create COMMOT artifact directory {.file {directory}}",
      message_type = "error"
    )
  }
  temporary <- tempfile(
    pattern = paste0(".", basename(destination), "."),
    tmpdir = directory
  )
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  if (
    !file.copy(
      source,
      temporary,
      overwrite = TRUE,
      copy.mode = TRUE,
      copy.date = TRUE
    )
  ) {
    log_message("Unable to stage COMMOT H5AD artifact", message_type = "error")
  }
  backup <- NULL
  published <- FALSE
  if (file.exists(destination) && isTRUE(overwrite)) {
    backup <- tempfile(
      pattern = paste0(".", basename(destination), ".backup."),
      tmpdir = directory
    )
    if (!file.rename(destination, backup)) {
      log_message(
        "Unable to stage the existing COMMOT H5AD for replacement",
        message_type = "error"
      )
    }
  }
  on.exit(
    {
      if (
        !published &&
          !is.null(backup) &&
          file.exists(backup) &&
          !file.exists(destination)
      ) {
        file.rename(backup, destination)
      }
    },
    add = TRUE
  )
  if (!file.rename(temporary, destination)) {
    log_message(
      "Unable to atomically publish COMMOT H5AD artifact",
      message_type = "error"
    )
  }
  published <- TRUE
  if (!is.null(backup) && file.exists(backup)) {
    unlink(backup, force = TRUE)
  }
  normalizePath(destination, winslash = "/", mustWork = TRUE)
}

commot_execute <- function(
  input,
  species,
  database,
  distance.threshold,
  cluster,
  direction,
  communication.args,
  cluster.args,
  direction.args,
  result.name,
  envname,
  output.dir,
  store.h5ad,
  overwrite,
  verbose
) {
  python <- commot_runtime(envname, verbose)
  workdir <- tempfile("commot_run_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE, force = TRUE), add = TRUE)
  output <- file.path(workdir, "output")
  dir.create(output)
  paths <- commot_write_inputs(input, workdir)
  config <- c(
    paths,
    list(
      output_dir = normalizePath(output, winslash = "/", mustWork = TRUE),
      species = species,
      database = database,
      distance_threshold = distance.threshold,
      cluster = cluster,
      direction = direction,
      communication_args = if (length(communication.args)) communication.args,
      cluster_args = if (length(cluster.args)) cluster.args,
      direction_args = if (length(direction.args)) direction.args,
      store_h5ad = store.h5ad
    )
  )
  config_path <- file.path(workdir, "config.json")
  runner_write_json(config, config_path)
  stdout_path <- file.path(workdir, "stdout.log")
  stderr_path <- file.path(workdir, "stderr.log")
  runner <- runner_script_path("commot_runner.py", "COMMOT")
  status <- runner_system2(
    command = python,
    args = c(shQuote(runner), "--config", shQuote(config_path)),
    env = c(PYTHONNOUSERSITE = "1"),
    stdout = stdout_path,
    stderr = stderr_path
  )
  if (!identical(status, 0L)) {
    runner_error(status, stdout_path, stderr_path, backend = "COMMOT")
  }
  communication <- commot_read_table(
    file.path(output, "communication.csv"),
    required = c(
      "sender",
      "receiver",
      "ligand",
      "receptor",
      "interaction_name",
      "pathway_name",
      "score",
      "pvalue",
      "method",
      "score_type"
    ),
    numeric = c("score", "pvalue"),
    label = "communication"
  )
  cluster_table <- commot_read_table(
    file.path(output, "cluster.csv"),
    required = c("sender", "receiver", "score", "pvalue", "key"),
    numeric = c("score", "pvalue"),
    label = "cluster",
    allow_empty = !cluster
  )
  direction_table <- commot_read_table(
    file.path(output, "direction.csv"),
    required = c(
      "cell_id",
      "group",
      "key",
      "perspective",
      "x",
      "y",
      "dx",
      "dy",
      "magnitude"
    ),
    numeric = c("x", "y", "dx", "dy", "magnitude"),
    label = "direction",
    allow_empty = !direction
  )
  manifest <- runner_read_json(file.path(output, "manifest.json"))
  commot_validate_manifest(
    manifest,
    input,
    communication,
    cluster_table,
    direction_table
  )
  if (
    !all(communication$method == "COMMOT") ||
      !all(communication$score_type == "transport_mass") ||
      any(!is.na(communication$pvalue))
  ) {
    log_message(
      "COMMOT transport output has invalid method, score type, or p-value semantics",
      message_type = "error"
    )
  }
  artifact <- NULL
  if (isTRUE(store.h5ad)) {
    destination <- commot_artifact_path(output.dir, result.name)
    destination <- commot_copy_h5ad(
      file.path(output, "commot_result.h5ad"),
      destination,
      overwrite
    )
    artifact <- list(
      path = destination,
      exists = file.exists(destination),
      size = unname(file.info(destination)$size),
      manifest = manifest
    )
  }
  list(
    communication = communication,
    cluster_table = cluster_table,
    direction_table = direction_table,
    manifest = manifest,
    h5ad = artifact
  )
}


#' @title Run official COMMOT spatial communication analysis
#'
#' @description
#' Run official Python COMMOT in an isolated subprocess. Raw expression,
#' metadata, and raw coordinates are exchanged through files; AnnData is not
#' placed inside the Seurat object.
#'
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` spatial object.
#' @param group.by Metadata column used to aggregate communication by group.
#' @param species COMMOT ligand-receptor database species.
#' @param database Official COMMOT ligand-receptor database name.
#' @param assay,layer Assay and raw-count layer.
#' @param image Explicit spatial image. Required for multi-image objects.
#' @param coord.cols Metadata coordinate columns used when no image is present.
#' @param distance.threshold Maximum signaling distance in raw-coordinate units.
#' @param cluster Whether to run official cluster communication permutations.
#' @param direction Whether to run official communication direction analysis.
#' @param communication.args Named arguments for official spatial communication.
#'   Runner-only fields are `normalize`, `target_sum`, `signaling_type`, and
#'   nested `filter_args`.
#' @param cluster.args Named arguments for official cluster communication.
#' @param direction.args Named arguments for official communication direction.
#' @param result.name Stored result name.
#' @param envname Isolated Python environment name.
#' @param output.dir External directory for a requested H5AD artifact.
#' @param store.h5ad Whether to retain the complete AnnData as an external H5AD.
#' @param overwrite Whether to replace an existing named result or H5AD artifact.
#' @param backend `"python"` runs original Python inference and C++
#' aggregation. `"r"` uses Python inference with R aggregation.
#' `"cpp"` is not available for inference and fails before starting Python.
#' @param verbose Whether to print progress messages.
#'
#' @return The input `Seurat` object with `srt@tools$COMMOT` and unified CCC
#'   results updated.
#' @references <https://github.com/zcang/COMMOT>
#' @export
RunCOMMOT <- function(
  object,
  group.by,
  species = c("human", "mouse"),
  database = "CellChat",
  assay = NULL,
  layer = "counts",
  image = NULL,
  coord.cols = c("col", "row"),
  distance.threshold = NULL,
  cluster = FALSE,
  direction = FALSE,
  communication.args = list(),
  cluster.args = list(),
  direction.args = list(),
  result.name = "default",
  envname = "commot_env",
  output.dir = NULL,
  store.h5ad = FALSE,
  overwrite = FALSE,
  backend = c("python", "cpp", "r"),
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  species <- match.arg(species)
  backend <- match.arg(backend)
  if (backend == "cpp") {
    log_message(
      "{.pkg COMMOT} has no C++ inference; use {.arg backend = 'python'} to run the original method.",
      message_type = "error"
    )
  }
  aggregation_backend <- if (backend == "r") "r" else "cpp"
  validate_scalar_flag(cluster, "cluster")
  validate_scalar_flag(direction, "direction")
  validate_scalar_flag(store.h5ad, "store.h5ad")
  validate_scalar_flag(overwrite, "overwrite")
  commot_validate_param_list(communication.args, "communication.args")
  commot_validate_param_list(cluster.args, "cluster.args")
  commot_validate_param_list(direction.args, "direction.args")
  if (
    !is.character(database) ||
      length(database) != 1L ||
      is.na(database) ||
      !nzchar(database)
  ) {
    log_message(
      "{.arg database} must be one non-empty string",
      message_type = "error"
    )
  }
  if (
    !is.character(result.name) ||
      length(result.name) != 1L ||
      is.na(result.name) ||
      !nzchar(result.name)
  ) {
    log_message(
      "{.arg result.name} must be one non-empty string",
      message_type = "error"
    )
  }
  if (
    !is.null(distance.threshold) &&
      (!is.numeric(distance.threshold) ||
        length(distance.threshold) != 1L ||
        is.na(distance.threshold) ||
        !is.finite(distance.threshold) ||
        distance.threshold <= 0)
  ) {
    log_message(
      "{.arg distance.threshold} must be NULL or one positive finite raw-coordinate distance",
      message_type = "error"
    )
  }
  input <- commot_input(srt, group.by, assay, layer, image, coord.cols)
  existing <- srt@tools[["COMMOT"]]
  if (!is.null(existing$results[[result.name]]) && !isTRUE(overwrite)) {
    log_message(
      "COMMOT result {.val {result.name}} already exists; set {.arg overwrite = TRUE}",
      message_type = "error"
    )
  }
  executed <- commot_execute(
    input = input,
    species = species,
    database = database,
    distance.threshold = distance.threshold,
    cluster = cluster,
    direction = direction,
    communication.args = communication.args,
    cluster.args = cluster.args,
    direction.args = direction.args,
    result.name = result.name,
    envname = envname,
    output.dir = output.dir,
    store.h5ad = store.h5ad,
    overwrite = overwrite,
    verbose = verbose
  )
  long_table <- standardize_long_df(executed$communication)
  result <- list(
    lr_table = executed$communication,
    pathway_table = data.frame(),
    tf_table = data.frame(),
    deconvolution = NULL,
    cluster_table = executed$cluster_table,
    direction_table = executed$direction_table,
    long_table = long_table,
    h5ad = executed$h5ad,
    native_object = NULL,
    manifest = executed$manifest,
    spatial_plot = ccc_spatial_plot_payload_from_labels(
      coordinates = input$plot_coordinates,
      labels = stats::setNames(input$groups, input$cells),
      source = input$source,
      analysis_level = "spot"
    )
  )
  result <- spatial_tag_coordinate_contract(result)
  results <- existing$results %||% list()
  results[[result.name]] <- result
  parameters <- list(
    group.by = group.by,
    species = species,
    database = database,
    assay = input$assay,
    layer = layer,
    image = input$source$image %||% image,
    coord.cols = coord.cols,
    coordinate_space = "raw",
    distance.threshold = distance.threshold,
    distance_units = "raw coordinate units",
    cluster = cluster,
    direction = direction,
    communication.args = communication.args,
    cluster.args = cluster.args,
    direction.args = direction.args,
    result.name = result.name,
    envname = envname,
    output.dir = output.dir,
    store.h5ad = store.h5ad,
    backend = aggregation_backend,
    inference_backend = "python",
    backend_scope = "unified CCC result aggregation"
  )
  versions <- unlist(
    executed$manifest$versions %||% character(),
    use.names = TRUE
  )
  bundle <- list(
    method = "COMMOT",
    results = results,
    active_result = result.name,
    long_table = long_table,
    primary_table = long_table,
    cells = input$cells,
    coordinates = input$coordinates,
    parameters = parameters,
    summary = list(
      result_name = result.name,
      n_interactions = nrow(long_table),
      n_cluster_rows = nrow(executed$cluster_table),
      n_direction_rows = nrow(executed$direction_table),
      h5ad_stored = isTRUE(store.h5ad)
    ),
    provenance = list(
      producer = "RunCOMMOT",
      backend_id = "commot",
      backend_version = as.character(versions[["commot"]] %||% NA_character_),
      repository = "zcang/COMMOT",
      commit = executed$manifest$backend_commit %||% NA_character_,
      manifest = executed$manifest
    )
  )
  bundle <- spatial_tag_coordinate_contract(bundle)
  validate_result_bundle(bundle, label = "COMMOT")
  srt@tools[["COMMOT"]] <- bundle
  srt <- ccc_update_unified_bundle(
    srt,
    method = "COMMOT",
    bundle = bundle,
    backend = aggregation_backend
  )
  log_message(
    "COMMOT analysis completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}


commot_select_key <- function(table, key, label) {
  keys <- unique(as.character(table$key))
  keys <- keys[!is.na(keys) & nzchar(keys)]
  if (length(keys) == 0L) {
    log_message(
      "Stored COMMOT {.val {label}} has no selectable keys",
      message_type = "error"
    )
  }
  if (is.null(key) && length(keys) > 1L) {
    log_message(
      "Stored COMMOT {.val {label}} has multiple keys; select {.arg key}",
      message_type = "error"
    )
  }
  key <- key %||% keys[[1L]]
  if (!key %in% keys) {
    log_message(
      "Unknown COMMOT {.arg key}: {.val {key}}",
      message_type = "error"
    )
  }
  table[as.character(table$key) == key, , drop = FALSE]
}

#' @title Plot stored COMMOT results
#'
#' @description Plot stored COMMOT group communication, cluster matrices, or
#' raw-coordinate direction vectors without rerunning Python.
#'
#' @param object A `Seurat` object with COMMOT results.
#' @param result.name Stored COMMOT result name.
#' @param plot_type Network, cluster matrix, or direction-vector view.
#' @param theme_use,theme_args Theme name or function, plus extra theme arguments.
#' Applied to every plot type, including the network view.
#' @param key Stored cluster or direction selection key.
#' @param ... Arguments passed to other functions.
#' @return A `ggplot` or compatible plot object.
#'
#' @export
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' spatial <- RunCOMMOT(
#'   visium_human_pancreas_sub,
#'   group.by = "coda_label", assay = "Spatial", image = "slice1",
#'   coord.cols = c("x", "y"), distance.threshold = 136.7708,
#'   cluster = TRUE,
#'   direction = TRUE,
#'   backend = "r"
#' )
#' COMMOTPlot(spatial, plot_type = "matrix")
#' COMMOTPlot(spatial, plot_type = "direction")
#' COMMOTPlot(spatial, plot_type = "network")
#' }
COMMOTPlot <- function(
  object,
  result.name = NULL,
  plot_type = c("network", "matrix", "direction"),
  key = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  plot_type <- match.arg(plot_type)
  stored <- tool_bundle_get_result(object, "COMMOT", result.name)
  spatial_require_coordinate_contract(stored$result, "RunCOMMOT()")
  if (identical(plot_type, "network")) {
    plot_bundle <- stored$bundle
    plot_bundle$active_result <- stored$result.name
    plot_bundle$long_table <- stored$result$long_table
    plot_bundle$primary_table <- stored$result$long_table
    object@tools[["COMMOT"]] <- spatial_tag_coordinate_contract(plot_bundle)
    plot_object <- ccc_update_unified_bundle(
      object,
      method = "COMMOT",
      bundle = plot_bundle,
      backend = "r"
    )
    return(CCCNetworkPlot(
      object = plot_object,
      method = "COMMOT",
      plot_type = "circle",
      theme_use = theme_use,
      theme_args = theme_args,
      ...
    ))
  }
  if (identical(plot_type, "matrix")) {
    table <- stored$result$cluster_table
    if (!is.data.frame(table) || nrow(table) == 0L) {
      log_message(
        "The stored COMMOT result has no cluster communication",
        message_type = "error"
      )
    }
    table <- commot_select_key(table, key, "cluster output")
    finite <- table$score[is.finite(table$score)]
    nonnegative <- length(finite) > 0L && all(finite >= 0)
    bar_anno <- if (any(finite != 0)) "bar" else NULL
    table$sender <- factor(
      table$sender,
      levels = rev(sort(unique(table$sender)))
    )
    table$receiver <- factor(
      table$receiver,
      levels = sort(unique(table$receiver))
    )
    if (anyDuplicated(table[c("sender", "receiver")])) {
      log_message(
        "The stored COMMOT matrix has duplicate sender-receiver records",
        message_type = "error"
      )
    }
    mat <- ccc_pivot_matrix(table, "sender", "receiver", "score")
    dots <- list(...)
    groups <- union(rownames(mat), colnames(mat))
    palette <- dots$cell_palette %||% dots$palette %||% "Chinese"
    palcolor <- ccc_cell_palcolor(
      object,
      "COMMOT",
      palette,
      dots$cell_palcolor %||% dots$palcolor,
      groups
    )
    position <- if (length(finite)) {
      dots$legend.position %||% theme_args$legend.position %||% "right"
    } else {
      "none"
    }
    font.size <- dots$font.size %||% 10
    return(ccc_matrix_heatmap_plot(
      mat,
      value_label = "Score",
      row_title = "Sender",
      column_title = "Receiver",
      top_anno = bar_anno,
      left_anno = bar_anno,
      add_text = FALSE,
      compact = TRUE,
      width = ncol(mat) * 5.6 * font.size / 10,
      units = "mm",
      value_palette = if (nonnegative) "Reds" else "viridis",
      value_limits = if (nonnegative) {
        c(0, if (max(finite) > 0) max(finite) else 1)
      },
      cell_palette = palette,
      cell_palcolor = palcolor,
      font.size = font.size,
      legend.position = position,
      legend.direction = dots$legend.direction %||%
        if (position %in% c("top", "bottom")) "horizontal" else "vertical",
      theme_use = theme_use,
      theme_args = theme_args
    ))
  }
  if (
    identical(theme_use, "theme_scop") && !"panel.border" %in% names(theme_args)
  ) {
    theme_args$panel.border <- ggplot2::element_blank()
  }
  table <- stored$result$direction_table
  if (!is.data.frame(table) || nrow(table) == 0L) {
    log_message(
      "The stored COMMOT result has no communication directions",
      message_type = "error"
    )
  }
  groups <- ccc_group_levels(table$group)
  dots <- list(...)
  palette <- dots$cell_palette %||% dots$palette %||% "Chinese"
  colors <- ccc_cell_palcolor(
    object,
    "COMMOT",
    palette,
    dots$cell_palcolor %||% dots$palcolor,
    groups
  )
  colors <- spatial_palette_colors(groups, palette = palette, palcolor = colors)
  table <- commot_select_key(table, key, "direction output")
  arrows <- table
  if (
    nrow(table) > 1000L && all(is.finite(table$x)) && all(is.finite(table$y))
  ) {
    ordered <- order(table$dx^2 + table$dy^2, decreasing = TRUE)
    x_bin <- findInterval(
      table$x,
      seq(min(table$x), max(table$x), length.out = 17L),
      all.inside = TRUE
    )
    y_bin <- findInterval(
      table$y,
      seq(min(table$y), max(table$y), length.out = 17L),
      all.inside = TRUE
    )
    tiles <- data.frame(perspective = table$perspective, x = x_bin, y = y_bin)
    arrows <- table[
      ordered[!duplicated(tiles[ordered, , drop = FALSE])],
      ,
      drop = FALSE
    ]
  }
  p <- ggplot2::ggplot(
    table,
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]])
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data[["group"]]),
      size = 1.15,
      alpha = 0.38
    ) +
    ggplot2::geom_segment(
      data = arrows,
      ggplot2::aes(
        xend = .data[["x"]] + .data[["dx"]],
        yend = .data[["y"]] + .data[["dy"]]
      ),
      arrow = grid::arrow(length = grid::unit(1.1, "mm"), angle = 22),
      colour = "#263342",
      linewidth = 0.35,
      alpha = 0.75
    ) +
    ggplot2::scale_colour_manual(values = colors) +
    ggplot2::facet_wrap(~perspective) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "Raw x", y = "Raw y", color = "Group") +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::guides(
      color = ggplot2::guide_legend(override.aes = list(size = 3.4, alpha = 1))
    ) +
    ggplot2::theme(
      legend.location = "panel",
      legend.justification.right = c(0, 0.5),
      legend.key.size = grid::unit(4.5, "mm"),
      legend.text = ggplot2::element_text(size = 11),
      legend.title = ggplot2::element_text(size = 11, face = "bold"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = "black"),
      panel.grid = ggplot2::element_blank()
    )
  thisplot::plot_autosize(
    p,
    panel_width = 40,
    base_size = NULL,
    label_autosize = FALSE
  )
}
