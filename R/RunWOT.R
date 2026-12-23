#' @title Run WOT analysis
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunCellRank
#' @param time_field Column name in `adata.obs` or `srt@meta.data` that contains the time information.
#' @param growth_iters A number of growth iterations to perform during the OT Model computation.
#' @param tmap_out Path to store the computed transport maps.
#' @param time_from The starting time point for trajectory and fate analysis.
#' @param time_to The ending time point for trajectory and fate analysis.
#' If not provided, only trajectory and fate analysis for the specified `time_from` will be performed.
#' @param get_coupling Whether to compute and store the coupling matrix between the specified `time_from` and `time_to`.
#' @param recalculate Whether to recalculate the transport maps even if they already exist at the specified `tmap_out` location.
#'
#' @param backend Use the original WOT Python package or run the transport and
#' population calculations in C++ with Seurat input and output. C++ requires
#' one assay layer containing all cells and non-missing group and time labels;
#' use `tmap_out = NULL` to keep the maps in memory. Numeric time labels keep
#' their spacing, including when stored as a factor. Use a new cache prefix
#' for numeric factors if the old cache was produced with factor codes.
#'
#' @export
#'
#' @references
#' Schiebinger G, Shu J, Tabaka M, et al. (2019). Optimal-Transport Analysis of
#' Single-Cell Gene Expression Identifies Developmental Trajectories in
#' Reprogramming. Cell, 176(4), 928-943. doi:10.1016/j.cell.2019.01.006
#'
#' [GitHub](https://github.com/broadinstitute/wot)
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunSlingshot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "UMAP"
#' )
#'
#' range(pancreas_sub$Lineage1, na.rm = TRUE)
#'
#' pancreas_sub <- RunWOT(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   time_field = "Lineage1",
#'   time_from = min(pancreas_sub$Lineage1, na.rm = TRUE),
#'   time_to = max(pancreas_sub$Lineage1, na.rm = TRUE),
#'   get_coupling = TRUE,
#'   tmap_out = "tmaps/lineage_tmap"
#' )
#'
#' pancreas_sub$Custom_Time <- sample(
#'   1:10,
#'   ncol(pancreas_sub),
#'   replace = TRUE
#' )
#' pancreas_sub <- RunWOT(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   time_field = "Custom_Time",
#'   time_from = 1,
#'   time_to = 10,
#'   tmap_out = "tmaps/custom_tmap"
#' )
#' }
RunWOT <- function(
  object = NULL,
  assay_x = "RNA",
  layer_x = "counts",
  assay_y = c("spliced", "unspliced"),
  layer_y = "counts",
  adata = NULL,
  group.by = NULL,
  time_field = "Time",
  growth_iters = 3L,
  tmap_out = "tmaps/tmap_out",
  time_from = NULL,
  time_to = NULL,
  get_coupling = FALSE,
  recalculate = FALSE,
  palette = "Chinese",
  palcolor = NULL,
  show_plot = FALSE,
  save_plot = FALSE,
  plot_format = c("pdf", "png", "svg"),
  plot_dpi = 300,
  plot_prefix = "wot",
  dirpath = "./",
  return_seurat = !is.null(srt),
  verbose = TRUE,
  srt = NULL,
  backend = c("python", "cpp")
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  backend <- match.arg(backend)
  if (backend == "python") {
    PrepareEnv(modules = "wot")
    check_python("wot")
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
  if (is.null(time_field)) {
    log_message(
      "{.arg time_field} must be provided",
      message_type = "error"
    )
  }
  if (is.null(time_from)) {
    log_message(
      "{.arg time_from} must be provided",
      message_type = "error"
    )
  }
  if (isTRUE(get_coupling) && is.null(time_to)) {
    log_message(
      "The {.arg get_coupling} parameter is only valid when {.arg time_to} is specified",
      message_type = "warning"
    )
  }

  if (backend == "cpp") {
    if (!inherits(srt, "Seurat") || !is.null(adata) || !isTRUE(return_seurat)) {
      log_message(
        "The C++ backend requires Seurat input and output",
        message_type = "error"
      )
    }
    return(wot_seurat(
      srt,
      assay_x,
      layer_x,
      group.by,
      time_field,
      growth_iters,
      tmap_out,
      time_from,
      time_to,
      get_coupling,
      recalculate,
      dirpath,
      verbose
    ))
  }

  args <- mget(names(formals()))
  args <- runner_python_arguments(args, parent.frame())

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
    "plot_format",
    "backend"
  )
  args <- args[!names(args) %in% params]

  if (!is.null(srt)) {
    args[["adata"]] <- wot_srt_to_adata(
      object = srt,
      assay_x = assay_x,
      layer_x = layer_x,
      assay_y = assay_y,
      layer_y = layer_y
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
  adata <- do.call(functions$WOT, args)

  if (isTRUE(return_seurat)) {
    srt_out <- adata_to_srt(adata)
    if (is.null(srt)) {
      return(srt_out)
    } else {
      srt_out1 <- srt_append(srt_raw = srt, srt_append = srt_out)
      srt_out2 <- srt_append(
        srt_raw = srt_out1,
        srt_append = srt_out,
        pattern = "(trajectory_)|(fates_)|(transition_)|(coupling_)",
        overwrite = TRUE,
        verbose = FALSE
      )
      return(srt_out2)
    }
  } else {
    return(adata)
  }
}


wot_srt_to_adata <- function(object, ...) {
  previous <- options(scop_adata_float64 = TRUE)
  on.exit(options(previous), add = TRUE)
  srt_to_adata(object, ...)
}

wot_seurat <- function(
  srt,
  assay,
  layer,
  group.by,
  time_field,
  growth_iters,
  tmap_out,
  time_from,
  time_to,
  get_coupling,
  recalculate,
  dirpath,
  verbose
) {
  meta <- srt@meta.data
  labels <- meta[[time_field]]
  groups <- as.character(meta[[group.by]])
  if (
    length(labels) != ncol(srt) || length(groups) != ncol(srt) || anyNA(groups)
  ) {
    log_message(
      "Provide a time column and a non-missing group label for each cell",
      message_type = "error"
    )
  }
  time <- if (is.numeric(labels)) {
    labels
  } else {
    suppressWarnings(as.numeric(as.character(labels)))
  }
  if (is.factor(labels) && !anyNA(labels)) {
    if (anyNA(time)) {
      time <- as.integer(labels) - 1L
    } else if (all(time == trunc(time) & abs(time) <= .Machine$integer.max)) {
      time <- as.integer(time)
    }
  }
  if (any(!is.finite(time))) {
    log_message(
      "Time labels must be finite numbers or non-missing factor levels",
      message_type = "error"
    )
  }
  days <- sort(unique(time))
  endpoint <- function(label) {
    i <- if (is.numeric(labels)) {
      if (is.numeric(label)) match(label, labels) else NA_integer_
    } else {
      match(as.character(label), as.character(labels))
    }
    if (length(i) != 1L || is.na(i)) {
      log_message(
        "Time endpoint {.val {label}} is not present in {.field {time_field}}",
        message_type = "error"
      )
    }
    match(time[i], days)
  }
  from <- endpoint(time_from)
  to <- if (is.null(time_to)) 0L else endpoint(time_to)
  coupling <- to > 0L && isTRUE(get_coupling)
  if (to > 0L && (to < from || (coupling && to == from))) {
    log_message(
      "The ending time cannot precede the starting time and must follow it for a coupling",
      message_type = "error"
    )
  }

  prefix <- "tmaps"
  cache <- NULL
  if (!is.null(tmap_out)) {
    if (
      !is.character(tmap_out) ||
        length(tmap_out) != 1L ||
        is.na(tmap_out) ||
        !nzchar(tmap_out)
    ) {
      log_message(
        "Provide a valid transport map prefix in {.arg tmap_out}",
        message_type = "error"
      )
    }
    path <- path.expand(tmap_out)
    if (.Platform$OS.type == "windows") {
      path <- chartr("\\", "/", path)
    }
    if (!grepl("^(/|[A-Za-z]:/)", path)) {
      path <- file.path(dirpath, path)
    }
    if (endsWith(path, "/")) {
      cache <- path
    } else {
      cache <- dirname(path)
      prefix <- basename(path)
    }
  }
  assay_layers <- SeuratObject::Layers(srt[[assay]], search = layer)
  if (
    length(assay_layers) != 1L ||
      !setequal(
        SeuratObject::Cells(srt[[assay]], layer = assay_layers),
        colnames(srt)
      )
  ) {
    log_message(
      "The C++ backend requires one assay layer containing all cells",
      message_type = "error"
    )
  }
  fit <- cellrank_wot_maps(
    srt,
    assay,
    layer,
    time_field,
    growth_iters,
    cache,
    recalculate,
    verbose,
    time = time,
    raw = TRUE,
    prefix = prefix
  )
  membership <- function(day) {
    label <- groups[fit$group[[day]]]
    names <- unique(groups)
    names <- names[names %in% label]
    x <- outer(label, names, "==") * 1
    colnames(x) <- names
    x
  }
  source <- membership(from)
  target <- if (to > 0L) membership(to) else matrix(numeric(), 0, 0)
  result <- wot_populations_cpp(
    fit$maps,
    fit$group,
    ncol(srt),
    from - 1L,
    to - 1L,
    source,
    target,
    coupling
  )
  table <- function(x, rows, cols) {
    dimnames(x) <- list(rows, cols)
    as.data.frame(x, optional = TRUE)
  }
  endpoint_key <- function(label) {
    key <- as.character(label)
    if (is.numeric(label)) {
      if (label == trunc(label) && abs(label) <= .Machine$integer.max) {
        key <- as.character(as.integer(label))
      } else if (as.numeric(key) != label) {
        key <- sprintf("%.17g", label)
      }
    }
    key
  }
  cells <- colnames(srt)
  from_key <- endpoint_key(time_from)
  srt@misc[[paste0("trajectory_", from_key)]] <- table(
    result$trajectory,
    cells,
    colnames(source)
  )
  srt@misc[[paste0("fates_", from_key)]] <- table(
    result$fates,
    cells,
    colnames(source)
  )
  if (to > 0L) {
    key <- paste0(from_key, "_to_", endpoint_key(time_to))
    srt@misc[[paste0("transition_", key)]] <- table(
      result$transition,
      colnames(source),
      colnames(target)
    )
    if (coupling) {
      rows <- fit$source_axes[[from]]
      cols <- fit$target_axes[[to]]
      srt@misc[[paste0("coupling_", key)]] <- table(
        result$coupling[
          match(rows, cells[fit$group[[from]]]),
          match(cols, cells[fit$group[[to]]]),
          drop = FALSE
        ],
        rows,
        cols
      )
    }
  }
  if (!"time_field" %in% names(meta)) {
    srt[["time_field"]] <- time
  }
  srt
}
