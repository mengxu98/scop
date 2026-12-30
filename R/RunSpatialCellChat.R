spatialcellchat_required_symbols <- function(
  analysis.level = c("cell", "spot", "composition")
) {
  analysis.level <- match.arg(analysis.level)
  common <- c(
    "createSpatialCellChat",
    "subsetDB",
    "subsetData",
    "preProcessing",
    "identifyOverExpressedGenes",
    "identifyOverExpressedInteractions",
    "computeCommunProb",
    "filterProbability",
    "filterCommunication",
    "computeCommunProbPathway",
    "aggregateNet",
    "subsetCommunication"
  )
  aggregate_symbol <- if (identical(analysis.level, "composition")) {
    "computeAvgCommunProb_Visium"
  } else {
    "computeAvgCommunProb"
  }
  c(common, aggregate_symbol)
}

spatialcellchat_validate_scalar <- function(
  x,
  name,
  positive = FALSE,
  allow_null = FALSE
) {
  if (is.null(x) && isTRUE(allow_null)) {
    return(invisible(TRUE))
  }
  value <- suppressWarnings(as.numeric(x))
  ok <- length(value) == 1L && is.finite(value)
  if (isTRUE(positive)) {
    ok <- ok && value > 0
  }
  if (!ok) {
    qualifier <- if (isTRUE(positive)) "positive finite" else "finite"
    log_message(
      "{.arg {name}} must be one {qualifier} number",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

spatialcellchat_validate_input <- function(
  srt,
  group.by,
  sample.by,
  assay,
  layer,
  result.name,
  composition,
  cells = colnames(srt)
) {
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    !is.character(group.by) ||
      length(group.by) != 1L ||
      !group.by %in% colnames(srt@meta.data)
  ) {
    log_message(
      "{.arg group.by} must be one metadata column",
      message_type = "error"
    )
  }
  if (
    !is.null(sample.by) &&
      (!is.character(sample.by) ||
        length(sample.by) != 1L ||
        !sample.by %in% colnames(srt@meta.data))
  ) {
    log_message(
      "{.arg sample.by} must be one metadata column or NULL",
      message_type = "error"
    )
  }
  if (!assay %in% names(srt@assays)) {
    log_message(
      "Assay {.val {assay}} is absent from {.arg srt}",
      message_type = "error"
    )
  }
  if (
    !is.character(layer) ||
      length(layer) != 1L ||
      is.na(layer) ||
      !nzchar(layer)
  ) {
    log_message(
      "{.arg layer} must be one non-empty string",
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
  labels <- as.character(srt@meta.data[cells, group.by])
  if (anyNA(labels) || any(!nzchar(labels))) {
    log_message(
      "{.arg group.by} contains missing or empty labels",
      message_type = "error"
    )
  }
  if (!is.null(sample.by)) {
    samples <- as.character(srt@meta.data[cells, sample.by])
    if (anyNA(samples) || any(!nzchar(samples))) {
      log_message(
        "{.arg sample.by} contains missing or empty labels",
        message_type = "error"
      )
    }
  }
  if (
    !is.null(composition) &&
      !is.matrix(composition) &&
      !is.data.frame(composition)
  ) {
    log_message(
      "{.arg composition} must be a matrix or data frame",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

spatialcellchat_validate_expression <- function(expression, expected_cells) {
  if (
    length(dim(expression)) != 2L ||
      nrow(expression) == 0L ||
      ncol(expression) == 0L
  ) {
    log_message(
      "SpatialCellChat expression input must be a non-empty feature-by-observation matrix",
      message_type = "error"
    )
  }
  if (
    is.null(rownames(expression)) ||
      anyNA(rownames(expression)) ||
      anyDuplicated(rownames(expression))
  ) {
    log_message(
      "SpatialCellChat expression features must have unique non-missing names",
      message_type = "error"
    )
  }
  if (
    is.null(colnames(expression)) ||
      anyNA(colnames(expression)) ||
      anyDuplicated(colnames(expression))
  ) {
    log_message(
      "SpatialCellChat expression observations must have unique non-missing names",
      message_type = "error"
    )
  }
  if (
    !identical(as.character(colnames(expression)), as.character(expected_cells))
  ) {
    log_message(
      "SpatialCellChat expression columns do not align with the Seurat observations",
      message_type = "error"
    )
  }
  if (inherits(expression, "DiskMatrix")) {
    if (
      !identical(expression@dtype, "uint32") ||
        !identical(expression@transform, "none")
    ) {
      positive <- FALSE
      for (cells in disk_column_chunks(expression)) {
        values <- disk_ensure_dgc(expression, cells = cells)@x
        if (any(!is.finite(values))) {
          log_message(
            "SpatialCellChat expression input contains non-finite values",
            message_type = "error"
          )
        }
        if (any(values < 0)) {
          log_message(
            "SpatialCellChat requires non-negative normalized expression",
            message_type = "error"
          )
        }
        positive <- positive || any(values > 0)
      }
    } else {
      positive <- any(disk_col_nnz(expression) > 0)
    }
    if (!positive) {
      log_message(
        "SpatialCellChat expression input must contain at least one positive value",
        message_type = "error"
      )
    }
    return(invisible(TRUE))
  }
  values <- if (inherits(expression, "sparseMatrix")) {
    expression@x
  } else {
    as.numeric(expression)
  }
  if (any(!is.finite(values))) {
    log_message(
      "SpatialCellChat expression input contains non-finite values",
      message_type = "error"
    )
  }
  if (any(values < 0)) {
    log_message(
      "SpatialCellChat requires non-negative normalized expression",
      message_type = "error"
    )
  }
  if (length(values) == 0L || all(values == 0)) {
    log_message(
      "SpatialCellChat expression input must contain at least one positive value",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

spatialcellchat_detect_technology <- function(srt, technology, image = NULL) {
  technology <- match.arg(
    technology,
    c(
      "auto",
      "visium",
      "visium_hd",
      "xenium",
      "atera",
      "cosmx",
      "merfish",
      "generic"
    )
  )
  if (!identical(technology, "auto")) {
    return(technology)
  }

  evidence <- character()
  if (
    !is.null(image) &&
      image %in%
        tryCatch(SeuratObject::Images(srt), error = function(e) character())
  ) {
    image_object <- srt[[image]]
    image_assay <- SeuratObject::DefaultAssay(image_object)
    input_record <- srt@misc$scop_spatial_input[[image]]
    is_hd <- identical(input_record$technology, "visium_hd") ||
      grepl("[.]\\d+um$", image_assay) ||
      (inherits(image_object, "VisiumV2") &&
        length(spatial_segmentation_names(image_object)) > 0L)
    if (inherits(image_object, c("VisiumV1", "VisiumV2"))) {
      evidence <- c(evidence, if (is_hd) "visium_hd" else "visium")
    }
    if (
      identical(input_record$technology, "atera") ||
        identical(srt@misc$atera.molecules$fov, image) ||
        (length(SeuratObject::Images(srt)) == 1L &&
          isTRUE(grepl("^Atera ", srt@misc$run_metadata$chemistry_version)))
    ) {
      evidence <- c(evidence, "atera")
    }
    if (identical(input_record$technology, "xenium")) {
      evidence <- c(evidence, "xenium")
    }
  }
  values <- c(
    srt@misc$technology %||% character(),
    srt@misc$platform %||% character(),
    if ("technology" %in% colnames(srt@meta.data)) {
      unique(srt@meta.data$technology)
    } else {
      character()
    },
    if ("platform" %in% colnames(srt@meta.data)) {
      unique(srt@meta.data$platform)
    } else {
      character()
    }
  )
  values <- tolower(as.character(values))
  mapping <- list(
    visium_hd = "visium[_ -]?hd",
    visium = "visium",
    xenium = "xenium",
    atera = "atera",
    cosmx = "cosmx|cos mx",
    merfish = "merfish"
  )
  for (name in names(mapping)) {
    if (any(grepl(mapping[[name]], values))) evidence <- c(evidence, name)
  }
  evidence <- unique(evidence)
  if ("visium_hd" %in% evidence) {
    evidence <- setdiff(evidence, "visium")
  }
  if (length(evidence) != 1L) {
    log_message(
      "Cannot determine one spatial technology from the object. Supply {.arg technology} explicitly",
      message_type = "error"
    )
  }
  evidence[[1L]]
}

spatialcellchat_detect_level <- function(
  srt,
  analysis.level,
  technology,
  composition,
  image = NULL
) {
  analysis.level <- match.arg(
    analysis.level,
    c("auto", "cell", "spot", "composition")
  )
  if (!identical(analysis.level, "auto")) {
    return(analysis.level)
  }
  if (!is.null(composition)) {
    return("composition")
  }
  has_segmentation <- !is.null(image) &&
    image %in%
      tryCatch(SeuratObject::Images(srt), error = function(e) character()) &&
    (length(spatial_segmentation_names(srt[[image]])) > 0L)
  if (
    has_segmentation || technology %in% c("xenium", "atera", "cosmx", "merfish")
  ) {
    return("cell")
  }
  if (technology %in% c("visium", "visium_hd")) {
    return("spot")
  }
  log_message(
    "Cannot determine {.arg analysis.level}; choose {.val cell}, {.val spot}, or {.val composition}",
    message_type = "error"
  )
}

spatialcellchat_image_map <- function(srt, sample_names, image = NULL) {
  images <- tryCatch(SeuratObject::Images(srt), error = function(e) character())
  if (length(images) == 0L) {
    return(stats::setNames(rep(list(NULL), length(sample_names)), sample_names))
  }
  if (is.null(image)) {
    if (length(images) > 1L) {
      log_message(
        "Multiple spatial images are available; provide a named {.arg image} vector mapping samples to images",
        message_type = "error"
      )
    }
    if (length(sample_names) > 1L) {
      log_message(
        "Multiple samples require an explicit named {.arg image} mapping",
        message_type = "error"
      )
    }
    selected_image <- spatial_image_resolve(
      srt = srt,
      image = NULL,
      image_policy = "strict"
    )$image
    return(stats::setNames(list(selected_image), sample_names))
  }
  image <- as.character(image)
  if (length(sample_names) == 1L && length(image) == 1L) {
    if (!image %in% images) {
      log_message(
        "Unknown spatial image {.val {image}}",
        message_type = "error"
      )
    }
    return(stats::setNames(list(image), sample_names))
  }
  if (is.null(names(image)) || !all(sample_names %in% names(image))) {
    log_message(
      "Multi-sample {.arg image} must be named for every sample",
      message_type = "error"
    )
  }
  image <- image[sample_names]
  missing <- setdiff(unname(image), images)
  if (length(missing) > 0L) {
    log_message(
      "Unknown spatial images: {.val {missing}}",
      message_type = "error"
    )
  }
  stats::setNames(as.list(unname(image)), sample_names)
}

spatialcellchat_visium_spot_diameter <- function(srt, image) {
  candidates <- list(
    srt@misc$scalefactors_json[[image]]$spot_diameter_fullres,
    srt@misc[["spatial"]][[image]]$scalefactors$spot_diameter_fullres,
    srt@misc[["spatial"]][[image]]$spot_diameter_fullres
  )
  image_misc <- if (
    !is.null(image) &&
      image %in%
        tryCatch(SeuratObject::Images(srt), error = function(e) character())
  ) {
    tryCatch(srt[[image]]@misc, error = function(e) list())
  } else {
    list()
  }
  image_scale_factors <- if (
    !is.null(image) &&
      image %in%
        tryCatch(SeuratObject::Images(srt), error = function(e) character())
  ) {
    tryCatch(methods::slot(srt[[image]], "scale.factors"), error = function(e) {
      list()
    })
  } else {
    list()
  }
  candidates <- c(
    candidates,
    list(
      image_misc$spot_diameter_fullres,
      image_misc$scalefactors$spot_diameter_fullres,
      image_scale_factors$spot_diameter_fullres,
      image_scale_factors$spot
    )
  )
  values <- suppressWarnings(as.numeric(unlist(candidates, use.names = FALSE)))
  values <- unique(values[is.finite(values) & values > 0])
  if (length(values) != 1L) {
    return(NULL)
  }
  values[[1L]]
}

spatialcellchat_metric_coordinates <- function(
  srt,
  cells,
  image,
  coord.cols,
  technology,
  coordinate.unit,
  ratio,
  tol
) {
  raw <- SpatialCoordinates(
    object = srt,
    image = image,
    coord.cols = coord.cols,
    space = "raw",
    image_policy = "strict"
  )
  coords <- raw$data[raw$data$cell_id %in% cells, , drop = FALSE]
  coords <- coords[match(cells, coords$cell_id), , drop = FALSE]
  if (
    nrow(coords) != length(cells) ||
      anyNA(coords$cell_id) ||
      !identical(as.character(coords$cell_id), cells)
  ) {
    log_message(
      "Spatial coordinates do not align one-to-one with selected cells or spots",
      message_type = "error"
    )
  }
  display_coords <- coords
  plot_coordinate_space <- "raw"
  stored_scale <- raw$transform$scale %||% NA_real_
  if (
    length(stored_scale) == 1L && is.finite(stored_scale) && stored_scale > 0
  ) {
    display_coords <- spatial_coords_to_display(coords, raw$transform)
    plot_coordinate_space <- "display"
  }
  coordinate.unit <- match.arg(coordinate.unit, c("auto", "pixel", "micron"))
  if (identical(coordinate.unit, "auto")) {
    coordinate.unit <- if (technology %in% c("visium", "visium_hd")) {
      "pixel"
    } else if (technology %in% c("xenium", "atera", "cosmx", "merfish")) {
      "micron"
    } else {
      log_message(
        "Generic spatial data require explicit {.arg coordinate.unit}",
        message_type = "error"
      )
    }
  }
  unit_source <- "user"
  if (identical(coordinate.unit, "micron")) {
    if (!is.null(ratio) && !isTRUE(all.equal(as.numeric(ratio), 1))) {
      log_message(
        "Micron coordinates require {.arg ratio = 1}",
        message_type = "error"
      )
    }
    ratio <- 1
    unit_source <- if (
      technology %in% c("xenium", "atera", "cosmx", "merfish")
    ) {
      "technology"
    } else {
      "user"
    }
  } else if (is.null(ratio)) {
    if (identical(technology, "visium_hd")) {
      log_message(
        "Visium HD pixel coordinates require an explicit calibrated {.arg ratio}; the 65-micron Visium diameter does not apply",
        message_type = "error"
      )
    }
    if (!identical(technology, "visium")) {
      log_message(
        "Pixel coordinates require an explicit positive {.arg ratio}",
        message_type = "error"
      )
    }
    diameter <- spatialcellchat_visium_spot_diameter(srt, image)
    if (is.null(diameter)) {
      log_message(
        "Visium pixel coordinates require {.arg ratio} or one trusted {.val spot_diameter_fullres} value",
        message_type = "error"
      )
    }
    ratio <- 65 / diameter
    unit_source <- "visium_scalefactors"
  }
  spatialcellchat_validate_scalar(ratio, "ratio", positive = TRUE)
  if (is.null(tol)) {
    if (identical(technology, "visium")) {
      tol <- 32.5
    } else {
      log_message(
        "Visium HD, cell-resolved or generic data require an explicit {.arg tol} in microns for the selected observation size",
        message_type = "error"
      )
    }
  }
  spatialcellchat_validate_scalar(tol, "tol", positive = TRUE)
  coords$x_raw <- coords$x
  coords$y_raw <- coords$y
  coords$x_display <- display_coords$x
  coords$y_display <- display_coords$y
  coords$x <- coords$x * as.numeric(ratio)
  coords$y <- coords$y * as.numeric(ratio)
  if (any(!is.finite(coords$x)) || any(!is.finite(coords$y))) {
    log_message(
      "Coordinate conversion produced non-finite micron coordinates",
      message_type = "error"
    )
  }
  source <- utils::modifyList(
    raw$source,
    list(
      coordinate_unit = coordinate.unit,
      unit_source = unit_source,
      scale_to_micron = as.numeric(ratio),
      analysis_unit = "micron",
      plot_coordinate_space = plot_coordinate_space,
      tol_um = as.numeric(tol)
    )
  )
  list(
    data = coords,
    source = source,
    spatial.factors = list(ratio = 1, tol = as.numeric(tol))
  )
}

spatialcellchat_validate_composition <- function(
  composition,
  cells,
  groups = NULL,
  normalize = TRUE
) {
  if (is.null(composition)) {
    log_message(
      "{.arg composition} is required for composition-level analysis",
      message_type = "error"
    )
  }
  composition <- as.matrix(composition)
  storage.mode(composition) <- "double"
  if (
    is.null(rownames(composition)) ||
      anyNA(rownames(composition)) ||
      anyDuplicated(rownames(composition))
  ) {
    log_message(
      "{.arg composition} must have unique spot identifiers as row names",
      message_type = "error"
    )
  }
  if (
    is.null(colnames(composition)) ||
      anyNA(colnames(composition)) ||
      anyDuplicated(colnames(composition))
  ) {
    log_message(
      "{.arg composition} must have unique cell types as column names",
      message_type = "error"
    )
  }
  missing <- setdiff(cells, rownames(composition))
  if (length(missing) > 0L) {
    log_message(
      "Composition is missing selected spots: {.val {missing}}",
      message_type = "error"
    )
  }
  composition <- composition[cells, , drop = FALSE]
  if (!is.null(groups)) {
    groups <- as.character(groups)
    missing_groups <- setdiff(groups, colnames(composition))
    extra_groups <- setdiff(colnames(composition), groups)
    if (length(missing_groups) > 0L || length(extra_groups) > 0L) {
      log_message(
        "Composition cell types must exactly match {.arg group.by}; missing: {.val {missing_groups}}, extra: {.val {extra_groups}}",
        message_type = "error"
      )
    }
    composition <- composition[, groups, drop = FALSE]
  }
  if (any(!is.finite(composition)) || any(composition < 0)) {
    log_message(
      "{.arg composition} must contain finite non-negative values",
      message_type = "error"
    )
  }
  totals <- rowSums(composition)
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    log_message(
      "Every composition row must have a positive finite sum",
      message_type = "error"
    )
  }
  normalized <- FALSE
  if (!isTRUE(all.equal(totals, rep(1, length(totals)), tolerance = 1e-6))) {
    if (!isTRUE(normalize)) {
      log_message(
        "Composition rows must sum to one when {.arg composition.normalize = FALSE}",
        message_type = "error"
      )
    }
    composition <- composition / totals
    normalized <- TRUE
  }
  list(data = composition, normalized = normalized)
}

spatialcellchat_database <- function(species, database, custom.db = NULL) {
  if (identical(database, "custom")) {
    if (is.null(custom.db)) {
      log_message(
        "{.arg custom.db} is required for a custom database",
        message_type = "error"
      )
    }
    return(custom.db)
  }
  data_name <- switch(
    species,
    Homo_sapiens = "CellChatDB.human",
    Mus_musculus = "CellChatDB.mouse"
  )
  data_env <- new.env(parent = emptyenv())
  utils::data(list = data_name, package = "SpatialCellChat", envir = data_env)
  db <- get0(data_name, envir = data_env, inherits = FALSE)
  if (is.null(db)) {
    log_message(
      "Cannot load SpatialCellChat database {.val {data_name}}",
      message_type = "error"
    )
  }
  if (identical(database, "protein")) {
    db <- get_namespace_fun("SpatialCellChat", "subsetDB")(
      db,
      search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"),
      non_protein = FALSE
    )
  }
  db
}

spatialcellchat_call <- function(symbol, args, analysis.level) {
  if (!symbol %in% spatialcellchat_required_symbols(analysis.level)) {
    log_message(
      "Function {.fn {symbol}} is not supported for SpatialCellChat analysis level {.val {analysis.level}}",
      message_type = "error"
    )
  }
  fun <- get_namespace_fun("SpatialCellChat", symbol)
  optional_fun <- function(package, name) {
    suppressWarnings(tryCatch(
      get_namespace_fun(package, name),
      error = function(e) NULL
    ))
  }
  original_sparse_fun <- optional_fun("SpatialCellChat", "my_as_sparse3Darray")
  sparse3d_fun <- optional_fun("spatstat.sparse", "sparse3Darray")
  compatibility_env <- new.env(parent = environment(fun))
  compatibility_env[["my_future_lapply"]] <- function(
    X,
    FUN,
    ...,
    future.seed = TRUE,
    simplify = FALSE,
    hint.message = "Computing...",
    strategy.message = TRUE,
    future.label = "future_lapply-%d"
  ) {
    result <- lapply(X = X, FUN = FUN, ...)
    if (isTRUE(simplify)) unlist(result) else result
  }
  compatibility_env[["my_future_sapply"]] <- function(
    X,
    FUN,
    ...,
    simplify = TRUE,
    USE.NAMES = TRUE,
    future.envir = parent.frame(),
    future.seed = TRUE,
    future.label = "future_sapply-%d",
    hint.message = "Computing...",
    strategy.message = TRUE
  ) {
    answer <- lapply(X = X, FUN = match.fun(FUN), ...)
    if (isTRUE(USE.NAMES) && is.character(X) && is.null(names(answer))) {
      names(answer) <- X
    }
    if (!isFALSE(simplify) && length(answer)) {
      simplify2array(answer, higher = identical(simplify, "array"))
    } else {
      answer
    }
  }
  if (is.function(original_sparse_fun) && is.function(sparse3d_fun)) {
    compatibility_env[["my_as_sparse3Darray"]] <- function(
      x,
      ...,
      strict = FALSE,
      nonzero = FALSE
    ) {
      is_sparse_list <- is.list(x) &&
        length(x) > 0L &&
        all(vapply(x, inherits, logical(1), what = "sparseMatrix"))
      if (!is_sparse_list) {
        return(original_sparse_fun(x, ..., strict = strict, nonzero = nonzero))
      }
      dims <- lapply(x, dim)
      if (!all(vapply(dims, identical, logical(1), dims[[1L]]))) {
        log_message(
          "SpatialCellChat sparse matrices have inconsistent dimensions",
          message_type = "error"
        )
      }
      dim_names <- lapply(x, dimnames)
      non_null_names <- Filter(Negate(is.null), dim_names)
      if (
        length(non_null_names) > 1L &&
          !all(vapply(
            non_null_names,
            identical,
            logical(1),
            non_null_names[[1L]]
          ))
      ) {
        log_message(
          "SpatialCellChat sparse matrices have inconsistent dimnames",
          message_type = "error"
        )
      }
      pieces <- lapply(seq_along(x), function(k) {
        matrix_k <- methods::as(x[[k]], "TsparseMatrix")
        data.frame(
          i = matrix_k@i + 1L,
          j = matrix_k@j + 1L,
          k = rep.int(k, length(matrix_k@x)),
          x = matrix_k@x
        )
      })
      indices <- do.call(rbind, pieces)
      sparse3d_fun(
        i = indices$i,
        j = indices$j,
        k = indices$k,
        x = indices$x,
        dims = c(dims[[1L]], length(x)),
        dimnames = if (length(non_null_names) == 0L) {
          NULL
        } else {
          c(non_null_names[[1L]], list(NULL))
        },
        strict = strict,
        nonzero = nonzero
      )
    }
  }
  compatibility_symbols <- c(
    "computeAvgCommunProb",
    "computeAvgCommunProb_Visium",
    "computeCommunField",
    "computeCommunProb",
    "computeCommunProbPathway",
    "computeExpr_LR",
    "computeExpr_complex",
    "computeExpr_coreceptor",
    "filterCommunication",
    "filterProbability",
    "identifyOverExpressedGenes",
    "identifyOverExpressedInteractions",
    "identifyOverExpressedLigandReceptor"
  )
  for (backend_symbol in compatibility_symbols) {
    backend_fun <- optional_fun("SpatialCellChat", backend_symbol)
    if (is.function(backend_fun)) {
      backend_fun <- eval(
        call("function", formals(backend_fun), body(backend_fun)),
        envir = compatibility_env
      )
      compatibility_env[[backend_symbol]] <- backend_fun
    }
  }
  fun <- eval(
    call("function", formals(fun), body(fun)),
    envir = compatibility_env
  )
  formals_names <- names(formals(fun))
  unsupported <- setdiff(
    names(args),
    c(formals_names, if ("..." %in% formals_names) names(args) else character())
  )
  if (length(unsupported) > 0L && !"..." %in% formals_names) {
    log_message(
      "Installed SpatialCellChat function {.fn {symbol}} does not support required arguments: {.val {unsupported}}",
      message_type = "error"
    )
  }
  do.call(fun, args)
}

spatialcellchat_extract_table <- function(
  chat,
  sample,
  analysis.level,
  do.permutation
) {
  net <- tryCatch(
    methods::slot(chat, "net"),
    error = function(e) if (is.list(chat)) chat[["net"]] else NULL
  )
  lr_prob <- if (is.list(net)) net[["prob"]] else NULL
  lr_available <- if (is.data.frame(net)) {
    nrow(net) > 0L
  } else {
    length(lr_prob) > 0L && (is.null(dim(lr_prob)) || all(dim(lr_prob) > 0L))
  }
  table_level <- "ligand_receptor"
  table <- NULL
  lr_error <- NULL
  if (isTRUE(lr_available)) {
    subset_fun <- get_namespace_fun("SpatialCellChat", "subsetCommunication")
    table <- tryCatch(subset_fun(chat), error = identity)
    if (inherits(table, "error")) {
      lr_error <- conditionMessage(table)
      table <- NULL
    } else {
      table <- as.data.frame(table, stringsAsFactors = FALSE)
      if (nrow(table) == 0L) table <- NULL
    }
  }
  if (is.null(table)) {
    net_pathway <- tryCatch(
      methods::slot(chat, "netP"),
      error = function(e) if (is.list(chat)) chat[["netP"]] else NULL
    )
    pathway_prob <- if (is.list(net_pathway)) net_pathway[["prob"]] else NULL
    pathway_available <- if (is.data.frame(net_pathway)) {
      nrow(net_pathway) > 0L
    } else {
      length(pathway_prob) > 0L &&
        (is.null(dim(pathway_prob)) || all(dim(pathway_prob) > 0L))
    }
    if (!isTRUE(pathway_available)) {
      detail <- if (is.null(lr_error)) {
        ""
      } else {
        paste0("; ligand-receptor extraction failed: ", lr_error)
      }
      log_message(
        "SpatialCellChat returned neither ligand-receptor nor pathway-level communication records{detail}",
        message_type = "error"
      )
    }
    pathway_array <- tryCatch(as.array(pathway_prob), error = identity)
    if (inherits(pathway_array, "error") || length(dim(pathway_array)) != 3L) {
      log_message(
        "SpatialCellChat pathway probabilities cannot be converted to a three-dimensional array",
        message_type = "error"
      )
    }
    pathway_dimnames <- dimnames(pathway_array)
    pathway_names <- pathway_dimnames[[3L]] %||% net_pathway[["pathways"]]
    if (
      is.null(pathway_dimnames[[1L]]) ||
        is.null(pathway_dimnames[[2L]]) ||
        is.null(pathway_names) ||
        length(pathway_names) != dim(pathway_array)[[3L]]
    ) {
      log_message(
        "SpatialCellChat pathway probabilities are missing sender, receiver, or pathway identities",
        message_type = "error"
      )
    }
    positive <- is.finite(pathway_array) & pathway_array > 0
    index <- which(positive, arr.ind = TRUE)
    if (nrow(index) == 0L) {
      log_message(
        "SpatialCellChat returned no positive pathway-level communication records",
        message_type = "error"
      )
    }
    table <- data.frame(
      source = pathway_dimnames[[1L]][index[, 1L]],
      target = pathway_dimnames[[2L]][index[, 2L]],
      pathway_name = pathway_names[index[, 3L]],
      prob = as.numeric(pathway_array[index]),
      pval = NA_real_,
      stringsAsFactors = FALSE
    )
    table_level <- "pathway"
  }
  table <- as.data.frame(table, stringsAsFactors = FALSE)
  if (nrow(table) == 0L) {
    log_message(
      "SpatialCellChat returned no {.val {table_level}} communication records",
      message_type = "error"
    )
  }
  table <- standardize_long_df(table)
  table$result_level <- table_level
  table$method <- "SpatialCellChat"
  table$sample <- sample
  table$modality <- "spatial"
  table$analysis_level <- analysis.level
  table$spatially_constrained <- TRUE
  table$significance_basis <- if (identical(table_level, "pathway")) {
    "aggregated_ligand_receptor_probability"
  } else if (isTRUE(do.permutation)) {
    "spatial_permutation"
  } else {
    "not_tested"
  }
  table$passes_filter <- TRUE
  if (!isTRUE(do.permutation)) {
    table$pvalue <- NA_real_
    table$significant <- NA
    table$neglog10_pvalue <- NA_real_
  }
  table
}

spatialcellchat_extract_pathways <- function(table) {
  valid <- !is.na(table$pathway_name) & nzchar(as.character(table$pathway_name))
  table <- table[valid, , drop = FALSE]
  if (nrow(table) == 0L) {
    return(data.frame())
  }
  stats::aggregate(
    table$score,
    by = list(
      sender = table$sender,
      receiver = table$receiver,
      pathway_name = table$pathway_name,
      sample = table$sample
    ),
    FUN = sum,
    na.rm = TRUE
  ) |>
    stats::setNames(c("sender", "receiver", "pathway_name", "sample", "score"))
}

spatialcellchat_extract_network <- function(table) {
  if (nrow(table) == 0L) {
    return(data.frame())
  }
  stats::aggregate(
    list(weight = table$score, count = rep(1, nrow(table))),
    by = list(
      sender = table$sender,
      receiver = table$receiver,
      sample = table$sample
    ),
    FUN = sum,
    na.rm = TRUE
  )
}

spatialcellchat_run_one <- function(
  expression,
  metadata,
  coordinates,
  spatial.factors,
  database.use,
  analysis.level,
  composition,
  interaction.range,
  contact.dependent,
  contact.range,
  scale.distance,
  min.cells,
  min.links,
  avg.type,
  do.permutation,
  nboot,
  seed.use
) {
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  set.seed(as.integer(seed.use))
  chat <- spatialcellchat_call(
    "createSpatialCellChat",
    list(
      object = expression,
      meta = metadata,
      group.by = "labels",
      datatype = "spatial",
      coordinates = coordinates,
      spatial.factors = spatial.factors
    ),
    analysis.level
  )
  chat@DB <- database.use
  chat <- spatialcellchat_call(
    "subsetData",
    list(object = chat),
    analysis.level
  )
  chat <- spatialcellchat_call(
    "preProcessing",
    list(object = chat),
    analysis.level
  )
  chat <- spatialcellchat_call(
    "identifyOverExpressedGenes",
    list(
      object = chat,
      selection.method = "meringue",
      do.grid = FALSE
    ),
    analysis.level
  )
  chat <- spatialcellchat_call(
    "identifyOverExpressedInteractions",
    list(
      object = chat,
      variable.both = FALSE
    ),
    analysis.level
  )
  probability_args <- list(
    object = chat,
    raw.use = TRUE,
    distance.use = TRUE,
    scale.distance = scale.distance,
    interaction.range = interaction.range,
    contact.dependent = contact.dependent
  )
  if (isTRUE(contact.dependent)) {
    probability_args$contact.range <- contact.range
  }
  chat <- spatialcellchat_call(
    "computeCommunProb",
    probability_args,
    analysis.level
  )
  chat <- spatialcellchat_call(
    "filterProbability",
    list(
      object = chat,
      nboot = nboot,
      seed.use = seed.use,
      thresh = 0.05
    ),
    analysis.level
  )
  chat <- spatialcellchat_call(
    "filterCommunication",
    list(
      object = chat,
      min.cells = NULL,
      min.links = min.links,
      min.cells.sr = min.cells
    ),
    analysis.level
  )
  if (identical(analysis.level, "composition")) {
    chat <- spatialcellchat_call(
      "computeAvgCommunProb_Visium",
      list(
        object = chat,
        cell.type.decomposition = composition,
        avg.type = avg.type,
        do.permutation = do.permutation,
        nboot = nboot,
        seed.use = seed.use
      ),
      analysis.level
    )
  } else {
    chat <- spatialcellchat_call(
      "computeAvgCommunProb",
      list(
        object = chat,
        group.by = "labels",
        avg.type = avg.type,
        min.cells.sr = min.cells,
        do.permutation = do.permutation,
        nboot = nboot,
        seed.use = seed.use
      ),
      analysis.level
    )
  }
  chat <- spatialcellchat_call(
    "filterCommunication",
    list(
      object = chat,
      min.cells = min.cells,
      min.links = NULL,
      min.cells.sr = NULL
    ),
    analysis.level
  )
  chat <- spatialcellchat_call(
    "computeCommunProbPathway",
    list(object = chat),
    analysis.level
  )
  spatialcellchat_call("aggregateNet", list(object = chat), analysis.level)
}

#' @title Run Spatial CellChat analysis
#'
#' @description
#' Run SpatialCellChat v3 with explicit micron-scale coordinates
#' and sample isolation. Cell-, spot-, and composition-level results retain
#' distinct interpretations.
#'
#' @details
#' `RunSpatialCellChat()` keeps spatial and non-spatial communication results
#' separate. The normalized SpatialCellChat interaction table is stored under
#' the CCC method name `"SpatialCellChat"`; it does not replace a result from
#' [RunCellChat()]. Each spatial sample is analyzed independently so that
#' distances are never calculated across tissue sections.
#'
#' The analysis level describes what one expression column represents:
#'
#' - `"cell"` is for segmented cells, including Xenium, CosMx, and MERFISH;
#' - `"spot"` is for capture spots or spatial domains and must not be
#'   interpreted as direct cell-to-cell communication;
#' - `"composition"` combines spot expression with a spot-by-cell-type
#'   composition matrix.
#'
#' Distance-sensitive calculations use raw coordinates converted to microns.
#' Micron coordinates use `ratio = 1`. Pixel coordinates require a positive
#' raw-unit-to-micron `ratio`; for Visium data, the function can derive this as
#' `65 / spot_diameter_fullres` when exactly one trusted full-resolution spot
#' diameter is available for ordinary Visium. Visium HD pixels require an
#' explicit calibrated `ratio` and `tol` for the selected bin/cell resolution;
#' the ordinary Visium 65-micron diameter is never applied to HD. `tol`,
#' `interaction.range`, and `contact.range` are
#' always expressed in microns. Display coordinates are retained only for
#' plotting stored results.
#'
#' Objects with multiple images require an explicit `image` selection. When
#' `sample.by` contains multiple samples, supply a named character vector that
#' maps every sample to one image. Upstream objects are omitted by default
#' because they can be large; use `store.object = "full"` only if subsequent
#' additional analysis with the upstream SpatialCellChat object is needed.
#'
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` object with normalized, non-negative expression and
#'   spatial coordinates.
#' @param group.by One metadata column defining cell types for cell-level runs,
#'   or spot/domain labels for spot- and composition-level runs. Values must be
#'   complete and non-empty for the selected assay/image observations.
#' @param sample.by Optional metadata column defining independent spatial
#'   samples. Samples are processed separately. When omitted, all observations
#'   are treated as one sample.
#' @param assay,layer Assay and normalized expression layer. `assay = NULL`
#'   uses the selected image's assay when one image is selected, otherwise the
#'   object's default assay. Only selected assay/image observations are analyzed.
#' @param image Spatial image name, or a named character vector mapping samples
#'   to images, for example `c(section1 = "slice1", section2 = "slice2")`.
#'   Multi-image objects never silently select the first image.
#' @param coord.cols Two metadata coordinate columns used when image coordinates
#'   are unavailable.
#' @param species Species used to select the human or mouse signaling database.
#' @param database Signaling database scope: protein interactions, the complete
#'   database, or a user-supplied custom database.
#' @param custom.db Custom SpatialCellChat database used only with
#'   `database = "custom"`.
#' @param technology Spatial technology. `"auto"` requires exactly one
#'   unambiguous technology inferred from the selected image or metadata.
#' @param analysis.level Scientific interpretation of each observation.
#'   `"auto"` uses segmentation, technology, and `composition` evidence and
#'   errors when the result is ambiguous.
#' @param composition Numeric spot-by-cell-type matrix for composition mode.
#'   Row names must match selected spots and columns must match `group.by`
#'   labels.
#' @param composition.normalize Whether to normalize positive composition rows
#'   to sum to one. When `FALSE`, rows must already sum to one.
#' @param coordinate.unit Unit of the raw input coordinates. Automatic unit
#'   selection uses technology-specific rules.
#' @param ratio Positive raw-coordinate-to-micron multiplier. It must be `1`
#'   for micron coordinates. For ordinary Visium pixels, it may be omitted when
#'   one trusted `spot_diameter_fullres` value is available. Visium HD pixels
#'   always require an explicit calibrated value.
#' @param tol Positive spatial tolerance in microns. Ordinary Visium defaults to
#'   `32.5`; Visium HD, cell-resolved and generic technologies require an
#'   explicit value appropriate for the selected observation size.
#' @param interaction.range Maximum signaling range in microns.
#' @param contact.dependent Whether to infer contact-dependent signaling. This
#'   is rejected for spot-level analysis.
#' @param contact.range Contact range in microns. Required when contact signaling
#'   is enabled for cell-level data.
#' @param scale.distance Positive SpatialCellChat distance scaling parameter.
#' @param min.cells,min.links Positive minimum group size and individual-link
#'   count used by filtering.
#' @param avg.type Group-level probability aggregation method.
#' @param do.permutation Whether to run the spatial permutation procedure.
#' @param nboot Number of permutation replicates.
#' @param seed.use Random seed passed to the method.
#' @param result.name Name used within the stored SpatialCellChat result bundle.
#' @param store.object `"minimal"` stores normalized tables, coordinates, and
#'   diagnostics. `"full"` additionally stores each upstream object.
#' @param overwrite Whether an existing result with the same `result.name` may
#'   be replaced.
#' @param backend Backend for unified CCC post-processing only; it does
#'   not change the SpatialCellChat inference engine.
#' @param verbose Whether to print progress messages.
#'
#' @return The input `Seurat` object with a plain SpatialCellChat result bundle
#'   in `srt@tools$SpatialCellChat` and standardized CCC results under the
#'   distinct method name `"SpatialCellChat"`.
#'
#' @references
#' [SpatialCellChat](https://github.com/jinworks/SpatialCellChat)
#'
#' @seealso [GetCCCObject], [SpatialCellChatPlot],
#' [CCCNetworkPlot], [CCCHeatmap], [CCCStatPlot]
#'
#' @export
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' visium_human_pancreas_sub <- Seurat::NormalizeData(
#'   visium_human_pancreas_sub,
#'   assay = "Spatial", verbose = FALSE
#' )
#' # Group Visium spots by their CODA tissue labels.
#' spatial <- RunSpatialCellChat(
#'   visium_human_pancreas_sub,
#'   group.by = "coda_label", assay = "Spatial", image = "slice1",
#'   coord.cols = c("x", "y"),
#'   technology = "visium", analysis.level = "spot",
#'   coordinate.unit = "pixel", species = "Homo_sapiens",
#'   store.object = "minimal", verbose = FALSE
#' )
#' SpatialCellChatPlot(spatial, plot_type = "incoming")
#' }
RunSpatialCellChat <- function(
  object,
  group.by,
  sample.by = NULL,
  assay = NULL,
  layer = "data",
  image = NULL,
  coord.cols = c("col", "row"),
  species = c("Homo_sapiens", "Mus_musculus"),
  database = c("protein", "all", "custom"),
  custom.db = NULL,
  technology = c(
    "auto",
    "visium",
    "visium_hd",
    "xenium",
    "atera",
    "cosmx",
    "merfish",
    "generic"
  ),
  analysis.level = c("auto", "cell", "spot", "composition"),
  composition = NULL,
  composition.normalize = TRUE,
  coordinate.unit = c("auto", "pixel", "micron"),
  ratio = NULL,
  tol = NULL,
  interaction.range = 250,
  contact.dependent = FALSE,
  contact.range = NULL,
  scale.distance = 0.2,
  min.cells = 10,
  min.links = 10,
  avg.type = c("avg", "sum"),
  do.permutation = TRUE,
  nboot = 100,
  seed.use = 1L,
  result.name = "default",
  store.object = c("minimal", "full"),
  overwrite = FALSE,
  backend = c("cpp", "r"),
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  images <- SeuratObject::Images(srt)
  selected_images <- image %||% if (length(images) == 1L) images else NULL
  if (length(selected_images) && any(!selected_images %in% images)) {
    log_message(
      "Unknown spatial image in image selection",
      message_type = "error"
    )
  }
  assay <- assay %||%
    if (length(selected_images) == 1L) {
      SeuratObject::DefaultAssay(srt[[selected_images[[1L]]]])
    } else {
      DefaultAssay(srt)
    }
  cells_use <- colnames(srt[[assay]])
  if (length(selected_images)) {
    image_cells <- unique(unlist(lapply(selected_images, function(n) {
      SeuratObject::Cells(srt[[n]])
    })))
    if (!all(image_cells %in% cells_use)) {
      log_message(
        "Selected image cells are absent from assay; choose the matching assay",
        message_type = "error"
      )
    }
    cells_use <- cells_use[cells_use %in% image_cells]
  }
  species <- match.arg(species)
  database <- match.arg(database)
  technology <- match.arg(technology)
  analysis.level <- match.arg(analysis.level)
  coordinate.unit <- match.arg(coordinate.unit)
  avg.type <- match.arg(avg.type)
  store.object <- match.arg(store.object)
  backend <- match.arg(backend)
  spatialcellchat_validate_input(
    srt,
    group.by,
    sample.by,
    assay,
    layer,
    result.name,
    composition,
    cells = cells_use
  )
  spatialcellchat_validate_scalar(
    interaction.range,
    "interaction.range",
    positive = TRUE
  )
  spatialcellchat_validate_scalar(
    scale.distance,
    "scale.distance",
    positive = TRUE
  )
  spatialcellchat_validate_scalar(min.cells, "min.cells", positive = TRUE)
  spatialcellchat_validate_scalar(min.links, "min.links", positive = TRUE)
  spatialcellchat_validate_scalar(nboot, "nboot", positive = TRUE)
  validate_scalar_flag(contact.dependent, "contact.dependent")
  validate_scalar_flag(do.permutation, "do.permutation")
  validate_scalar_flag(overwrite, "overwrite")
  existing <- srt@tools[["SpatialCellChat"]]
  if (!is.null(existing$results[[result.name]]) && !isTRUE(overwrite)) {
    log_message(
      "SpatialCellChat result {.val {result.name}} already exists; set {.arg overwrite = TRUE} to replace it",
      message_type = "error"
    )
  }

  sample_values <- if (is.null(sample.by)) {
    rep("ALL", length(cells_use))
  } else {
    as.character(srt@meta.data[cells_use, sample.by])
  }
  names(sample_values) <- cells_use
  sample_names <- unique(sample_values)
  image_map <- spatialcellchat_image_map(srt, sample_names, image = image)
  technology_requested <- technology
  if (identical(technology_requested, "auto")) {
    detected_technology <- unique(vapply(
      sample_names,
      function(sample_name) {
        spatialcellchat_detect_technology(
          srt,
          "auto",
          image = image_map[[sample_name]]
        )
      },
      character(1)
    ))
    if (length(detected_technology) != 1L) {
      log_message(
        "Samples resolve to different spatial technologies; split the run or specify a consistent {.arg technology}",
        message_type = "error"
      )
    }
    technology <- detected_technology[[1L]]
  }
  analysis_level_requested <- analysis.level
  if (identical(analysis_level_requested, "auto")) {
    detected_level <- unique(vapply(
      sample_names,
      function(sample_name) {
        spatialcellchat_detect_level(
          srt,
          "auto",
          technology,
          composition,
          image = image_map[[sample_name]]
        )
      },
      character(1)
    ))
    if (length(detected_level) != 1L) {
      log_message(
        "Samples resolve to different analysis levels; split the run or specify {.arg analysis.level}",
        message_type = "error"
      )
    }
    analysis.level <- detected_level[[1L]]
  }
  if (identical(analysis.level, "composition") && is.null(composition)) {
    log_message(
      "Composition-level analysis requires {.arg composition}",
      message_type = "error"
    )
  }
  if (!identical(analysis.level, "composition") && !is.null(composition)) {
    log_message(
      "{.arg composition} is only valid with composition-level analysis",
      message_type = "error"
    )
  }
  if (identical(analysis.level, "spot") && isTRUE(contact.dependent)) {
    log_message(
      "Spot-level observations are not cells; contact-dependent signaling is disabled. Use cell-level segmentation for contact signaling",
      message_type = "error"
    )
  }
  if (isTRUE(contact.dependent)) {
    spatialcellchat_validate_scalar(
      contact.range,
      "contact.range",
      positive = TRUE
    )
  }
  check_r(
    c("KlugerLab/ALRA", "JEFworks-Lab/MERINGUE", "jinworks/SpatialCellChat"),
    verbose = FALSE
  )
  missing <- vapply(
    spatialcellchat_required_symbols(analysis.level),
    function(symbol) {
      tryCatch(
        {
          get_namespace_fun("SpatialCellChat", symbol)
          FALSE
        },
        error = function(e) TRUE
      )
    },
    logical(1)
  )
  if (any(missing)) {
    log_message(
      "The installed {.pkg SpatialCellChat} API is incompatible. Missing functions: {.val {names(missing)[missing]}}",
      message_type = "error"
    )
  }
  database.use <- spatialcellchat_database(
    species,
    database,
    custom.db = custom.db
  )
  expression_all <- tryCatch(
    GetAssayData5(srt, assay = assay, layer = layer, cells = cells_use),
    error = function(e) NULL
  )
  if (is.null(expression_all)) {
    log_message(
      "Cannot read normalized expression from assay {.val {assay}} layer {.val {layer}}",
      message_type = "error"
    )
  }
  spatialcellchat_validate_expression(expression_all, cells_use)

  log_message(
    "Start SpatialCellChat {.val {analysis.level}} analysis using {.val {technology}} coordinates",
    verbose = verbose
  )
  sample_results <- list()
  long_tables <- list()
  source_by_sample <- list()
  for (sample_name in sample_names) {
    cells <- names(sample_values)[sample_values == sample_name]
    metric <- spatialcellchat_metric_coordinates(
      srt = srt,
      cells = cells,
      image = image_map[[sample_name]],
      coord.cols = coord.cols,
      technology = technology,
      coordinate.unit = coordinate.unit,
      ratio = ratio,
      tol = tol
    )
    metric$source <- utils::modifyList(
      metric$source,
      list(
        image = image_map[[sample_name]],
        image_policy = "strict",
        technology = technology,
        analysis_level = analysis.level,
        interaction_range_um = as.numeric(interaction.range),
        contact_range_um = if (isTRUE(contact.dependent)) {
          as.numeric(contact.range)
        } else {
          NA_real_
        },
        scale_distance = as.numeric(scale.distance)
      )
    )
    metadata <- data.frame(
      labels = as.character(srt@meta.data[cells, group.by]),
      samples = sample_name,
      row.names = cells,
      stringsAsFactors = FALSE
    )
    expression <- expression_all[, cells, drop = FALSE]
    if (inherits(expression, "DiskMatrix")) {
      expression <- disk_backend_matrix(expression, "SpatialCellChat")
    }
    if (!identical(colnames(expression), cells)) {
      log_message(
        "Expression columns do not align with selected cells or spots",
        message_type = "error"
      )
    }
    composition_i <- NULL
    composition_normalized <- FALSE
    if (identical(analysis.level, "composition")) {
      comp <- spatialcellchat_validate_composition(
        composition,
        cells = cells,
        groups = sort(unique(metadata$labels)),
        normalize = composition.normalize
      )
      composition_i <- comp$data
      composition_normalized <- comp$normalized
    }
    log_message(
      "Sample {.val {sample_name}}: coordinates converted from {.val {metric$source$coordinate_unit}} with {.val {metric$source$scale_to_micron}} micron per unit; interaction range {.val {interaction.range}} micron",
      verbose = verbose
    )
    chat <- spatialcellchat_run_one(
      expression = expression,
      metadata = metadata,
      coordinates = as.matrix(metric$data[, c("x", "y"), drop = FALSE]),
      spatial.factors = metric$spatial.factors,
      database.use = database.use,
      analysis.level = analysis.level,
      composition = composition_i,
      interaction.range = interaction.range,
      contact.dependent = contact.dependent,
      contact.range = contact.range,
      scale.distance = scale.distance,
      min.cells = as.integer(min.cells),
      min.links = as.integer(min.links),
      avg.type = avg.type,
      do.permutation = do.permutation,
      nboot = as.integer(nboot),
      seed.use = as.integer(seed.use)
    )
    table <- spatialcellchat_extract_table(
      chat,
      sample_name,
      analysis.level,
      do.permutation
    )
    coords_store <- metric$data[,
      c(
        "cell_id",
        "x",
        "y",
        "x_raw",
        "y_raw",
        "x_display",
        "y_display",
        "image"
      ),
      drop = FALSE
    ]
    coords_store$label <- metadata[coords_store$cell_id, "labels"]
    spatial_plot <- if (identical(analysis.level, "composition")) {
      ccc_spatial_plot_payload_from_composition(
        coordinates = coords_store,
        composition = composition_i,
        source = metric$source,
        analysis_level = analysis.level,
        group_levels = colnames(composition_i)
      )
    } else {
      ccc_spatial_plot_payload_from_labels(
        coordinates = coords_store,
        labels = metadata$labels,
        source = metric$source,
        analysis_level = analysis.level,
        group_levels = sort(unique(metadata$labels))
      )
    }
    native_object <- if (identical(store.object, "full")) chat else NULL
    if (!is.null(native_object)) {
      size <- as.numeric(utils::object.size(native_object))
      if (is.finite(size) && size > 500 * 1024^2) {
        log_message(
          "Upstream SpatialCellChat object for sample {.val {sample_name}} is {.val {round(size / 1024^2, 1)}} MiB and will enlarge serialized Seurat objects",
          message_type = "warning",
          verbose = verbose
        )
      }
    }
    sample_results[[sample_name]] <- spatial_tag_coordinate_contract(list(
      interactions = table,
      pathways = spatialcellchat_extract_pathways(table),
      network = spatialcellchat_extract_network(table),
      coordinates = coords_store,
      native_object = native_object,
      diagnostics = list(
        interpretation = switch(
          analysis.level,
          cell = "cell-level communication",
          spot = "spot/domain-level communication",
          composition = "composition-aware spot communication"
        ),
        composition_normalized = composition_normalized,
        n_observations = length(cells),
        n_interactions = nrow(table),
        result_level = unique(as.character(table$result_level))
      ),
      spatial_plot = spatial_plot,
      source = metric$source
    ))
    long_tables[[sample_name]] <- table
    source_by_sample[[sample_name]] <- metric$source
  }
  long_table <- do.call(rbind, long_tables)
  rownames(long_table) <- NULL
  results <- existing$results %||% list()
  results[[result.name]] <- sample_results
  parameters <- list(
    group.by = group.by,
    sample.by = sample.by,
    assay = assay,
    layer = layer,
    image = image,
    coord.cols = coord.cols,
    species = species,
    database = database,
    technology = technology,
    analysis.level = analysis.level,
    coordinate.unit = coordinate.unit,
    ratio = ratio,
    tol = tol,
    interaction.range = interaction.range,
    contact.dependent = contact.dependent,
    contact.range = contact.range,
    scale.distance = scale.distance,
    min.cells = min.cells,
    min.links = min.links,
    avg.type = avg.type,
    do.permutation = do.permutation,
    nboot = nboot,
    seed.use = seed.use,
    result.name = result.name,
    store.object = store.object,
    backend = backend,
    backend_scope = "unified CCC result aggregation"
  )
  bundle <- list(
    results = results,
    active_result = result.name,
    long_table = long_table,
    cells = unique(unlist(
      lapply(sample_results, function(x) x$coordinates$cell_id),
      use.names = FALSE
    )),
    parameters = parameters,
    summary = list(
      result_name = result.name,
      samples = sample_names,
      analysis_level = analysis.level,
      n_interactions = nrow(long_table),
      store_object = store.object
    )
  )
  bundle <- spatial_tag_coordinate_contract(bundle)
  srt@tools[["SpatialCellChat"]] <- bundle
  srt <- ccc_update_unified_bundle(
    srt = srt,
    method = "SpatialCellChat",
    bundle = bundle,
    thresh = 0.05,
    backend = backend
  )
  log_message(
    "SpatialCellChat analysis completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

#' @title Get an upstream CellChat-family object
#'
#' @param object A `Seurat` object.
#' @param method Either `"CellChat"` or `"SpatialCellChat"`.
#' @param result.name A CellChat condition or SpatialCellChat named result.
#' @param sample Spatial sample for SpatialCellChat results.
#'
#' @return An upstream CellChat or SpatialCellChat object.
#' @export
GetCCCObject <- function(
  object,
  method = c("CellChat", "SpatialCellChat"),
  result.name = NULL,
  sample = NULL
) {
  if (!inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  method <- match.arg(method)
  if (identical(method, "CellChat")) {
    if (!is.null(sample)) {
      log_message(
        "{.arg sample} is only used for SpatialCellChat",
        message_type = "error"
      )
    }
    return(get_single_cc_obj(object, condition = result.name))
  }
  bundle <- object@tools[["SpatialCellChat"]]
  if (is.null(bundle)) {
    log_message("SpatialCellChat results are absent", message_type = "error")
  }
  result.name <- result.name %||% bundle$active_result
  result <- bundle$results[[result.name]]
  if (is.null(result)) {
    log_message(
      "Unknown SpatialCellChat result {.val {result.name}}",
      message_type = "error"
    )
  }
  samples <- names(result)
  if (is.null(sample)) {
    if (length(samples) != 1L) {
      log_message(
        "Multiple spatial samples are stored; select {.arg sample}: {.val {samples}}",
        message_type = "error"
      )
    }
    sample <- samples[[1L]]
  }
  if (!sample %in% samples) {
    log_message(
      "Unknown SpatialCellChat sample {.val {sample}}",
      message_type = "error"
    )
  }
  spatial_require_coordinate_contract(result[[sample]], "RunSpatialCellChat()")
  native <- result[[sample]]$native_object
  if (is.null(native)) {
    log_message(
      "Upstream SpatialCellChat object was not stored. Rerun with {.arg store.object = 'full'}",
      message_type = "error"
    )
  }
  native
}

spatialcellchat_get_stored_sample <- function(
  object,
  result.name = NULL,
  sample = NULL
) {
  bundle <- object@tools[["SpatialCellChat"]]
  if (is.null(bundle)) {
    log_message("SpatialCellChat results are absent", message_type = "error")
  }
  result.name <- result.name %||% bundle$active_result
  result <- bundle$results[[result.name]]
  if (is.null(result)) {
    log_message(
      "Unknown SpatialCellChat result {.val {result.name}}",
      message_type = "error"
    )
  }
  samples <- names(result)
  if (is.null(sample)) {
    if (length(samples) != 1L) {
      log_message(
        "Multiple samples are stored; select {.arg sample}: {.val {samples}}",
        message_type = "error"
      )
    }
    sample <- samples[[1L]]
  }
  if (!sample %in% samples) {
    log_message("Unknown sample {.val {sample}}", message_type = "error")
  }
  spatial_require_coordinate_contract(result[[sample]], "RunSpatialCellChat()")
  list(result = result[[sample]], sample = sample, result.name = result.name)
}

#' @title Plot stored SpatialCellChat results
#'
#' @description
#' Plot normalized SpatialCellChat results without rerunning the model. The
#' network view is a group-aggregated network over group centroids, not a
#' materialized individual cell-by-cell edge table.
#'
#' @param object A `Seurat` object with SpatialCellChat results.
#' @param result.name Stored result name.
#' @param sample Spatial sample. Required when multiple samples are stored.
#' @param plot_type Spatial result view.
#' @param signaling Optional pathway name.
#' @param pairLR.use Optional interaction name.
#' @param direction Group interactions by sender (`outgoing`, the default) or
#' receiver (`incoming`) for pathway and ligand-receptor maps. With the same
#' filters, an outgoing pathway map equals the `outgoing` plot. Spots sharing
#' a group receive the same summed score.
#' @param top_n Maximum network edges.
#' @param pt.size Coordinate point size.
#' @param point.size Deprecated alias(es) for `pt.size`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param palette,palcolor Color palette.
#' @param title Optional title.
#'
#' @return A `ggplot` object.
#' @seealso [RunSpatialCellChat()]
#' @export
SpatialCellChatPlot <- function(
  object,
  result.name = NULL,
  sample = NULL,
  plot_type = c(
    "spatial_network",
    "lr_spatial",
    "pathway",
    "incoming",
    "outgoing"
  ),
  signaling = NULL,
  pairLR.use = NULL,
  direction = c("outgoing", "incoming"),
  top_n = 30,
  pt.size = 1.5,
  point.size = NULL,
  palette = "RdBu",
  palcolor = NULL,
  title = NULL
) {
  plot_type <- match.arg(plot_type)
  if (!is.null(point.size)) {
    .Deprecated(
      msg = paste0(
        "`point.size` is deprecated; use `pt.size` instead. ",
        "It will be removed in scop 1.0.0."
      )
    )
    pt.size <- point.size
  }
  point.size <- pt.size
  direction <- match.arg(direction)
  stored <- spatialcellchat_get_stored_sample(object, result.name, sample)
  result <- stored$result
  table <- result$interactions
  coords <- result$coordinates
  if (identical(plot_type, "pathway") && is.null(signaling)) {
    log_message(
      "{.arg signaling} is required for a pathway spatial plot",
      message_type = "error"
    )
  }
  if (identical(plot_type, "lr_spatial") && is.null(pairLR.use)) {
    log_message(
      "{.arg pairLR.use} is required for an LR spatial plot",
      message_type = "error"
    )
  }
  if (!is.null(signaling)) {
    table <- table[table$pathway_name %in% signaling, , drop = FALSE]
  }
  if (!is.null(pairLR.use)) {
    table <- table[table$interaction_name %in% pairLR.use, , drop = FALSE]
  }
  if (nrow(table) == 0L) {
    log_message(
      "No stored SpatialCellChat records match the requested filters",
      message_type = "error"
    )
  }
  spatial_theme <- theme_spatial() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.location = "panel",
      legend.justification.right = c(0, 0.5),
      legend.key.size = grid::unit(4.5, "mm"),
      legend.text = ggplot2::element_text(size = 11),
      legend.title = ggplot2::element_text(size = 11, face = "bold")
    )

  if (identical(plot_type, "spatial_network")) {
    network <- spatialcellchat_extract_network(table)
    network <- network[order(network$weight, decreasing = TRUE), , drop = FALSE]
    network <- utils::head(network, top_n)
    centers <- stats::aggregate(
      data.frame(x = coords$x_display, y = coords$y_display),
      by = list(label = coords$label),
      FUN = mean
    )
    from <- centers[match(network$sender, centers$label), , drop = FALSE]
    to <- centers[match(network$receiver, centers$label), , drop = FALSE]
    edges <- cbind(network, x = from$x, y = from$y, xend = to$x, yend = to$y)
    colors <- ccc_cell_palcolor(
      object,
      "SpatialCellChat",
      if (missing(palette)) "Chinese" else palette,
      palcolor,
      coords$label
    )
    colors <- spatial_palette_colors(
      ccc_group_levels(coords$label),
      palette = if (missing(palette)) "Chinese" else palette,
      palcolor = colors
    )
    self <- edges$sender == edges$receiver
    arcs <- edges[!self, , drop = FALSE]
    loops <- edges[self, , drop = FALSE]
    span <- max(vapply(
      coords[c("x_display", "y_display")],
      function(x) diff(range(x, finite = TRUE)),
      numeric(1)
    ))
    offset <- max(0.05, if (is.finite(span)) span * 0.04 else 0.1)
    coincident <- which(arcs$x == arcs$xend & arcs$y == arcs$yend)
    arcs$x_draw <- arcs$x
    arcs$xend_draw <- arcs$xend
    if (length(coincident)) {
      groups <- match(arcs$sender[coincident], centers$label) <
        match(arcs$receiver[coincident], centers$label)
      gap <- ifelse(groups, offset, -offset)
      arcs$x_draw[coincident] <- arcs$x[coincident] - gap
      arcs$xend_draw[coincident] <- arcs$xend[coincident] + gap
    }
    weight_key <- function(data, params, size) {
      color <- scales::alpha(data$colour %||% "black", data$alpha %||% 1)
      grid::grobTree(
        grid::segmentsGrob(
          x0 = 0.12,
          x1 = 0.88,
          y0 = 0.5,
          y1 = 0.5,
          gp = grid::gpar(
            col = color,
            lwd = data$linewidth * ggplot2::.pt * 0.25,
            lineend = "round"
          )
        ),
        grid::polylineGrob(
          x = c(0.67, 0.88, 0.67),
          y = c(0.25, 0.5, 0.75),
          gp = grid::gpar(
            col = color,
            lwd = 0.8,
            lineend = "round",
            linejoin = "round"
          )
        )
      )
    }
    p <- ggplot2::ggplot() +
      ggplot2::geom_point(
        data = coords,
        ggplot2::aes(x = .data$x_display, y = .data$y_display),
        color = "grey80",
        size = point.size * 0.7,
        alpha = 0.5
      ) +
      ggplot2::geom_curve(
        data = arcs,
        ggplot2::aes(
          x = .data$x_draw,
          y = y,
          xend = .data$xend_draw,
          yend = yend,
          linewidth = weight
        ),
        curvature = 0.18,
        alpha = 0.55,
        arrow = grid::arrow(length = grid::unit(0.08, "inches")),
        key_glyph = weight_key
      )
    if (nrow(loops)) {
      p <- p +
        ggplot2::geom_curve(
          data = loops,
          ggplot2::aes(
            x = x - offset * 0.65,
            y = y + offset * 0.30,
            xend = xend + offset * 0.65,
            yend = yend + offset * 0.30,
            linewidth = weight
          ),
          curvature = 1.3,
          alpha = 0.55,
          show.legend = !nrow(arcs),
          arrow = grid::arrow(length = grid::unit(0.08, "inches")),
          key_glyph = weight_key
        )
    }
    p <- p +
      ggplot2::geom_point(
        data = centers,
        ggplot2::aes(x = x, y = y, color = label),
        size = point.size * 2
      ) +
      ggplot2::scale_colour_manual(values = colors) +
      ggplot2::scale_linewidth_continuous(range = c(0.45, 2.2)) +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = title %||% "Aggregated spatial communication network",
        color = "Group",
        linewidth = "Weight",
        x = NULL,
        y = NULL
      ) +
      ggplot2::guides(
        color = ggplot2::guide_legend(
          override.aes = list(size = 3.4, alpha = 1)
        ),
        linewidth = ggplot2::guide_legend(
          theme = ggplot2::theme(legend.key.width = grid::unit(8, "mm"))
        )
      ) +
      spatial_theme
    return(thisplot::plot_autosize(
      p,
      panel_width = 66,
      base_size = NULL,
      label_autosize = FALSE
    ))
  }

  if (plot_type %in% c("incoming", "outgoing")) {
    direction <- plot_type
  }
  groups <- if (identical(direction, "outgoing")) {
    table$sender
  } else {
    table$receiver
  }
  values <- tapply(table$score, groups, sum, na.rm = TRUE)
  coords$communication_score <- as.numeric(values[as.character(coords$label)])
  if (all(!is.finite(coords$communication_score))) {
    log_message(
      "No finite communication scores are available for plotting",
      message_type = "error"
    )
  }
  finite <- coords$communication_score[is.finite(coords$communication_score)]
  sequential <- missing(palette) && is.null(palcolor) && all(finite >= 0)
  colors <- thisplot::palette_colors(
    x = seq_len(100),
    n = 100,
    palette = if (sequential) "Reds" else palette,
    palcolor = palcolor,
    type = "continuous"
  )
  focus <- pairLR.use %||% signaling
  heading <- if (length(focus) == 1L) {
    paste(gsub("_", " - ", focus, fixed = TRUE), direction, "score", sep = " ")
  } else {
    paste("SpatialCellChat", direction, "score")
  }
  p <- ggplot2::ggplot(
    coords,
    ggplot2::aes(
      x = .data$x_display,
      y = .data$y_display,
      color = .data$communication_score
    )
  ) +
    ggplot2::geom_point(size = point.size) +
    ggplot2::scale_color_gradientn(
      colours = colors,
      na.value = "grey85",
      limits = if (sequential) c(0, if (max(finite) > 0) max(finite) else 1),
      guide = ggplot2::guide_colourbar(frame.colour = "black")
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title %||% heading,
      color = "Score",
      x = NULL,
      y = NULL
    ) +
    spatial_theme
  thisplot::plot_autosize(
    p,
    panel_width = 66,
    base_size = NULL,
    label_autosize = FALSE
  )
}
