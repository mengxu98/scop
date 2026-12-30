#' @title Run CARD spatial deconvolution
#'
#' @description
#' Estimate spot-level cell-type proportions from spatial expression and
#' an annotated single-cell reference using CARD or CARDspa.
#'
#' @md
#' @inheritParams RunRCTD
#' @param features Features used for CARD. If `NULL`, shared features are used.
#' @param sample_varname Optional metadata column in `reference` containing
#' sample labels. When `NULL`, all reference cells are assigned to one sample.
#' @param minCountGene,minCountSpot Filtering parameters passed to
#' `CARD::createCARDObject()` or `CARDspa::createCARDObject()` when supported.
#' @param ct_select Optional cell types to keep in CARD.
#' @param tool_name Name used to store detailed results in `srt@tools`.
#' @param create_card_params Additional parameters passed to
#' `createCARDObject()`.
#' @param card_deconvolution_params Additional parameters passed to
#' `CARD_deconvolution()`.
#'
#' @return A `Seurat` object with CARD proportion columns in metadata and
#' dominant cell type summaries. When `store_results = TRUE`, detailed results
#' are stored in `srt@tools[[tool_name]]`.
#' @export
#'
#' @examples
#' \dontrun{
#' data(visium_human_pancreas_sub)
#' data(panc8_sub)
#' keep_spots <- unique(round(seq(
#'   1,
#'   ncol(visium_human_pancreas_sub),
#'   length.out = 120
#' )))
#' spatial <- visium_human_pancreas_sub[, keep_spots]
#' # Results are conditional on the three reference cell types used here.
#' reference <- panc8_sub[, panc8_sub@meta.data[["celltype"]] %in%
#'   c("ductal", "alpha", "beta")]
#' features_use <- head(intersect(rownames(spatial), rownames(reference)), 300)
#' spatial <- RunCARD(
#'   object = spatial,
#'   reference = reference,
#'   reference_label = "celltype",
#'   assay = "Spatial",
#'   reference_assay = "RNA",
#'   layer = "counts",
#'   reference_layer = "counts",
#'   features = features_use,
#'   coord.cols = c("x", "y"),
#'   verbose = FALSE
#' )
#' SpatialDeconvolutionPlot(
#'   spatial,
#'   tool_name = "CARD",
#'   plot_type = "dominant",
#'   overlay_image = FALSE,
#'   coord.cols = c("x", "y")
#' )
#' }
RunCARD <- function(
  object,
  reference,
  reference_label,
  assay = NULL,
  reference_assay = NULL,
  layer = "counts",
  reference_layer = "counts",
  features = NULL,
  image = NULL,
  coord.cols = c("col", "row"),
  sample_varname = NULL,
  minCountGene = 100,
  minCountSpot = 5,
  ct_select = NULL,
  prefix = "CARD",
  tool_name = "CARD",
  store_results = TRUE,
  round_counts = TRUE,
  create_card_params = list(),
  card_deconvolution_params = list(),
  verbose = TRUE,
  coordinate_space = c("raw", "legacy_display"),
  ...
) {
  check_removed_arguments(...names())
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (!inherits(reference, "Seurat")) {
    log_message(
      "{.arg reference} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  validate_scalar_string(prefix, "prefix", require_character = FALSE)
  validate_scalar_string(tool_name, "tool_name", require_character = FALSE)
  validate_named_param_list(
    create_card_params,
    "create_card_params",
    require_list = TRUE
  )
  validate_named_param_list(
    card_deconvolution_params,
    "card_deconvolution_params",
    require_list = TRUE
  )
  coordinate_space <- match.arg(coordinate_space)

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  reference_assay <- reference_assay %||% SeuratObject::DefaultAssay(reference)

  features_use <- resolve_common_features(
    srt = srt,
    reference = reference,
    assay = assay,
    reference_assay = reference_assay,
    features = features
  )
  if (length(features_use) == 0L) {
    log_message(
      "No shared features are available for {.fn RunCARD}",
      message_type = "error"
    )
  }
  st_counts <- rctd_get_count_matrix(
    srt,
    assay = assay,
    layer = layer,
    features = features_use,
    data_label = "Spatial",
    round_counts = round_counts,
    verbose = verbose
  )
  ref_counts <- rctd_get_count_matrix(
    reference,
    assay = reference_assay,
    layer = reference_layer,
    features = features_use,
    data_label = "Reference",
    round_counts = round_counts,
    verbose = verbose
  )
  if (
    isTRUE(store_results) && is_disk_matrix(ref_counts) && isTRUE(round_counts)
  ) {
    original <- GetAssayData5(
      reference,
      assay = reference_assay,
      layer = reference_layer
    )
    if (!identical(ref_counts@path, original@path)) {
      ref_counts <- disk_backend_matrix(
        ref_counts,
        "CARD stored rounded reference"
      )
    }
  }
  reference_input <- deconv_align_reference(
    ref_counts,
    reference,
    reference_label,
    verbose = verbose
  )
  ref_counts <- reference_input$counts
  labels <- reference_input$labels
  keep_features <- deconv_shared_features(st_counts, ref_counts)
  if (!any(keep_features)) {
    log_message(
      "No shared features have non-zero counts in both spatial and reference data",
      message_type = "error"
    )
  }
  if (sum(keep_features) < length(features_use)) {
    log_message(
      "Use {.val {sum(keep_features)}} shared non-zero features for CARD",
      verbose = verbose
    )
  }
  st_counts <- st_counts[keep_features, , drop = FALSE]
  ref_counts <- ref_counts[keep_features, , drop = FALSE]

  keep_spots <- disk_col_sums(st_counts) > 0
  keep_ref_cells <- disk_col_sums(ref_counts) > 0
  st_counts <- st_counts[, keep_spots, drop = FALSE]
  ref_counts <- ref_counts[, keep_ref_cells, drop = FALSE]
  labels <- droplevels(labels[colnames(ref_counts)])
  if (ncol(st_counts) == 0L || ncol(ref_counts) == 0L) {
    log_message(
      "No spatial spots or reference cells remain after zero-count filtering",
      message_type = "error"
    )
  }

  coords <- resolve_spatial_spot_coords(
    srt = srt,
    spot_ids = colnames(st_counts),
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space
  )
  ref_meta <- card_reference_metadata(
    reference = reference,
    labels = labels,
    sample_varname = sample_varname
  )
  ct_select <- ct_select %||% levels(labels)

  extra_params <- list(...)
  if (length(extra_params) > 0L) {
    validate_named_param_list(extra_params, "...", require_list = TRUE)
    card_deconvolution_params <- c(card_deconvolution_params, extra_params)
  }

  log_message(
    "Run {.pkg CARD} with {.val {nrow(st_counts)}} features, {.val {ncol(st_counts)}} spatial spots, and {.val {ncol(ref_counts)}} reference cells",
    verbose = verbose
  )
  deconv_check_cell_order(st_counts, rownames(coords), "Spatial coordinates")
  deconv_check_cell_order(ref_counts, rownames(ref_meta), "Reference metadata")
  backend <- card_run_model(
    st_counts = st_counts,
    ref_counts = ref_counts,
    ref_meta = ref_meta,
    coords = coords,
    ct_select = ct_select,
    minCountGene = minCountGene,
    minCountSpot = minCountSpot,
    create_card_params = create_card_params,
    card_deconvolution_params = card_deconvolution_params
  )

  weights <- spatial_orient_spot_matrix(
    mat = backend$weights,
    spot_ids = colnames(st_counts),
    pkg = "CARD",
    matrix_label = "proportion matrix",
    default_prefix = "CellType"
  )
  weight_summary <- spatial_finalize_weights(
    weights = weights,
    all_spots = colnames(srt)
  )
  weights <- weight_summary$weights
  srt <- spatial_add_deconv_metadata(
    srt,
    weights = weights,
    prefix = prefix,
    metadata = weight_summary
  )

  if (isTRUE(store_results)) {
    srt@tools[[tool_name]] <- list(
      task = "deconvolution",
      method = "CARD",
      tool_name = tool_name,
      provenance = list(producer = "RunCARD"),
      weights = weights,
      proportions = weight_summary$full_weights,
      cells = colnames(srt),
      coords = coords,
      features = rownames(st_counts),
      reference_metadata = ref_meta,
      backend_package = backend$package,
      dropped_spots = backend$dropped_spots,
      object = backend$object,
      summary = spatial_weight_summary(weights, finalized = weight_summary),
      parameters = list(
        assay = assay,
        reference_assay = reference_assay,
        layer = layer,
        reference_layer = reference_layer,
        reference_label = reference_label,
        image = image,
        coord.cols = coord.cols,
        coordinate_space = coordinate_space,
        coordinate_dependent = TRUE,
        sample_varname = sample_varname,
        minCountGene = minCountGene,
        minCountSpot = minCountSpot,
        ct_select = ct_select,
        prefix = prefix,
        tool_name = tool_name,
        round_counts = round_counts,
        create_card_params = create_card_params,
        card_deconvolution_params = card_deconvolution_params
      )
    )
    srt@tools[[tool_name]] <- spatial_tag_coordinate_contract(srt@tools[[
      tool_name
    ]])
  }

  log_message(
    "{.pkg CARD} proportions stored in metadata columns with prefix {.val {prefix}_prop_}",
    verbose = verbose
  )
  srt
}

card_run_model <- function(
  st_counts,
  ref_counts,
  ref_meta,
  coords,
  ct_select,
  minCountGene,
  minCountSpot,
  create_card_params,
  card_deconvolution_params
) {
  package <- card_resolve_package()
  create_fun <- get_namespace_fun(package, "createCARDObject")
  deconv_fun <- get_namespace_fun(package, "CARD_deconvolution")
  reusable <- identical(package, "CARDspa") &&
    !length(create_card_params) &&
    !length(card_deconvolution_params) &&
    all(c("sce", "spe", "mincountspot") %in% names(formals(deconv_fun))) &&
    as.character(utils::packageVersion(package)) %in% c("1.4.0", "1.7.0")
  disk_ref <- reusable && is_disk_matrix(ref_counts)
  if (reusable && is_disk_matrix(st_counts)) {
    keep <- disk_row_nnz(st_counts) > minCountSpot
    st_counts <- st_counts[keep, , drop = FALSE]
  }
  st_counts <- disk_backend_matrix(st_counts, "CARD spatial")
  if (!disk_ref) {
    ref_counts <- disk_backend_matrix(ref_counts, "CARD reference")
  }
  create_args <- c(
    list(
      sc_count = ref_counts,
      sc_meta = ref_meta,
      spatial_count = st_counts,
      spatial_location = coords,
      ct.varname = ".scop_cell_type",
      ct_varname = ".scop_cell_type",
      sample.varname = ".scop_sample",
      sample_varname = ".scop_sample",
      ct.select = ct_select,
      ct_select = ct_select,
      minCountGene = minCountGene,
      minCountSpot = minCountSpot,
      mincountgene = minCountGene,
      mincountspot = minCountSpot
    ),
    create_card_params
  )
  deconv_formals <- names(formals(deconv_fun))
  dropped_spots <- character()
  if ("CARD_object" %in% deconv_formals) {
    card_obj <- do.call(create_fun, card_match_formals(create_fun, create_args))
    deconv_args <- c(
      list(CARD_object = card_obj),
      card_deconvolution_params
    )
  } else {
    if (identical(package, "CARDspa")) {
      create_ref_fun <- get_namespace_fun(package, "create_ref")
      select_info_fun <- get_namespace_fun(package, "select_info")
      if (!is.function(create_ref_fun) || !is.function(select_info_fun)) {
        log_message(
          "The installed {.pkg CARDspa} one-step API is incompatible; required preprocessing functions are unavailable",
          message_type = "error"
        )
      }
      if (disk_ref) {
        create_fun <- card_disk_object
        create_ref_fun <- card_disk_basis
        select_info_fun <- card_disk_genes
      }
      preflight <- do.call(
        create_fun,
        card_match_formals(create_fun, create_args)
      )
      info <- tryCatch(
        methods::slot(preflight, "info_parameters"),
        error = function(e) preflight[["info_parameters"]]
      )
      sc_eset <- tryCatch(
        methods::slot(preflight, "sc_eset"),
        error = function(e) preflight[["sc_eset"]]
      )
      spatial_count_mat <- tryCatch(
        methods::slot(preflight, "spatial_countMat"),
        error = function(e) preflight[["spatial_countMat"]]
      )
      ct_use <- info[["ct.select"]] %||% ct_select
      ct_varname <- info[["ct.varname"]] %||% ".scop_cell_type"
      sample_varname <- info[["sample.varname"]] %||% ".scop_sample"
      basis <- create_ref_fun(
        sc_eset,
        ct_use,
        ct_varname,
        sample_varname
      )[["basis"]]
      basis <- basis[, match(ct_use, colnames(basis)), drop = FALSE]
      common_genes <- intersect(rownames(spatial_count_mat), rownames(basis))
      common_genes <- common_genes[!grepl("mt-", common_genes, fixed = TRUE)]
      informative_genes <- tryCatch(
        select_info_fun(
          basis,
          sc_eset,
          common_genes,
          ct_use,
          ct_varname
        ),
        error = function(e) {
          log_message(
            paste0(
              "{.pkg CARDspa} could not select informative genes from the supplied feature set. ",
              "Try a broader {.arg features} set or less restrictive filtering. ",
              "Backend error: {conditionMessage(e)}"
            ),
            message_type = "error"
          )
        }
      )
      informative_counts <- spatial_count_mat[
        rownames(spatial_count_mat) %in% informative_genes,
        ,
        drop = FALSE
      ]
      informative_counts <- informative_counts[
        Matrix::rowSums(informative_counts) > 0,
        ,
        drop = FALSE
      ]
      supported_spots <- if (nrow(informative_counts) == 0L) {
        character()
      } else {
        colnames(informative_counts)[Matrix::colSums(informative_counts) > 0]
      }
      supported_spots <- intersect(colnames(st_counts), supported_spots)
      dropped_spots <- setdiff(colnames(st_counts), supported_spots)
      if (length(supported_spots) == 0L) {
        log_message(
          "{.pkg CARDspa} found no spatial spots with counts in its informative genes",
          message_type = "error"
        )
      }
      if (reusable) {
        scope <- new.env(parent = environment(deconv_fun))
        scope$createCARDObject <- function(...) {
          if (length(dropped_spots)) {
            return(create_fun(...))
          }
          preflight
        }
        scope$create_ref <- function(...) list(basis = basis)
        scope$select_info <- function(...) {
          if (length(dropped_spots)) {
            return(select_info_fun(...))
          }
          informative_genes
        }
        environment(deconv_fun) <- scope
      }
      if (length(dropped_spots) > 0L) {
        log_message(
          "{.pkg CARDspa} excludes {.val {length(dropped_spots)}} spot{?s} with zero counts across backend-selected informative genes",
          message_type = "warning"
        )
        st_counts <- st_counts[, supported_spots, drop = FALSE]
        coords <- coords[supported_spots, , drop = FALSE]
        create_args[["spatial_count"]] <- st_counts
        create_args[["spatial_location"]] <- coords
      }
    }
    deconv_args <- c(create_args, card_deconvolution_params)
    if (disk_ref) {
      deconv_args["sc_count"] <- list(NULL)
      deconv_args$sce <- sc_eset
      deconv_args$spe <- get_namespace_fun(
        "SpatialExperiment",
        "SpatialExperiment"
      )(
        assays = list(counts = st_counts),
        spatialCoords = as.matrix(coords)
      )
    }
  }
  card_obj <- do.call(deconv_fun, card_match_formals(deconv_fun, deconv_args))
  weights <- card_extract_weights(card_obj)
  list(
    package = package,
    object = card_obj,
    weights = weights,
    dropped_spots = dropped_spots
  )
}

card_resolve_package <- function() {
  packages <- c("CARD", "CARDspa")
  probe_backends <- function() {
    vapply(
      packages,
      function(pkg) {
        create_fun <- suppressWarnings(tryCatch(
          get_namespace_fun(pkg, "createCARDObject"),
          error = function(e) NULL
        ))
        deconv_fun <- suppressWarnings(tryCatch(
          get_namespace_fun(pkg, "CARD_deconvolution"),
          error = function(e) NULL
        ))
        is.function(create_fun) && is.function(deconv_fun)
      },
      logical(1)
    )
  }
  available <- probe_backends()
  if (!any(available)) {
    check_r("YingMa0107/CARD", verbose = FALSE)
    available <- probe_backends()
  }
  if (!any(available)) {
    log_message(
      "Please install {.pkg CARD} or {.pkg CARDspa} before running {.fn RunCARD}",
      message_type = "error"
    )
  }
  packages[which(available)[1L]]
}

card_reference_metadata <- function(reference, labels, sample_varname = NULL) {
  meta <- reference[[]][names(labels), , drop = FALSE]
  meta[[".scop_cell_type"]] <- as.character(labels)
  if (is.null(sample_varname)) {
    meta[[".scop_sample"]] <- "sample1"
  } else {
    if (length(sample_varname) != 1L || !sample_varname %in% colnames(meta)) {
      log_message(
        "{.arg sample_varname} must be a single reference metadata column",
        message_type = "error"
      )
    }
    meta[[".scop_sample"]] <- as.character(meta[[sample_varname]])
  }
  keep <- !is.na(meta[[".scop_sample"]]) & nzchar(meta[[".scop_sample"]])
  if (!all(keep)) {
    log_message(
      "{.arg sample_varname} contains missing values for CARD reference cells",
      message_type = "error"
    )
  }
  meta
}

card_extract_weights <- function(card_obj) {
  weights <- if (
    isS4(card_obj) && "Proportion_CARD" %in% methods::slotNames(card_obj)
  ) {
    methods::slot(card_obj, "Proportion_CARD")
  } else {
    tryCatch(card_obj$Proportion_CARD, error = function(e) NULL)
  }
  if (is.null(weights)) {
    log_message(
      "{.pkg CARD} did not return {.val Proportion_CARD}",
      message_type = "error"
    )
  }
  weights
}

card_match_formals <- function(fun, args) {
  fmls <- names(formals(fun))
  if ("..." %in% fmls) {
    return(args)
  }
  args[names(args) %in% fmls]
}

card_disk_object <- function(
  sc_count,
  sc_meta,
  spatial_count,
  spatial_location,
  ct_varname,
  ct_select,
  sample_varname,
  mincountgene,
  mincountspot,
  sce = NULL,
  spe = NULL
) {
  if (is.null(sce)) {
    cells <- disk_col_sums(sc_count) > 0 & sc_meta[[ct_varname]] %in% ct_select
    ref <- sc_count[, cells, drop = FALSE]
    ref <- ref[disk_row_sums(ref) > 0, , drop = FALSE]
    sce <- get_namespace_fun("SingleCellExperiment", "SingleCellExperiment")(
      list(counts = ref),
      colData = sc_meta[cells, , drop = FALSE]
    )
  }
  keep <- Matrix::rowSums(spatial_count > 0) > mincountspot
  counts <- spatial_count[keep, , drop = FALSE]
  depth <- Matrix::colSums(counts)
  counts <- counts[, depth >= mincountgene & depth <= 1e6, drop = FALSE]
  methods::new(
    methods::getClass("CARD", where = asNamespace("CARDspa")),
    sc_eset = sce,
    spatial_countMat = counts,
    spatial_location = spatial_location[colnames(counts), , drop = FALSE],
    project = "Deconvolution",
    info_parameters = list(
      ct.varname = ct_varname,
      ct.select = ct_select,
      sample.varname = sample_varname
    )
  )
}

card_disk_basis <- function(sc_eset, ct_select, ct_varname, sample_varname) {
  ref <- SummarizedExperiment::assay(sc_eset, "counts")
  meta <- SummarizedExperiment::colData(sc_eset)
  types <- droplevels(factor(meta[[ct_varname]]))
  samples <- as.character(meta[[sample_varname]])
  ids <- paste(types, samples, sep = "$*$")
  totals <- tapply(disk_col_sums(ref), list(samples, types), sum)
  scale <- colMeans(totals / table(samples, types), na.rm = TRUE)
  means <- get_namespace_fun("wrMisc", "rowGrpMeans")
  theta <- deconv_apply(ref, 1L, function(block) {
    if (nrow(block) == 1L) {
      return(means(
        rbind(as.matrix(block), as.matrix(block)),
        grp = ids,
        na.rm = TRUE
      )[1L, , drop = FALSE])
    }
    means(as.matrix(block), grp = ids, na.rm = TRUE)
  })
  sums <- sweep(theta, 2L, table(ids)[colnames(theta)], "*")
  theta <- sweep(sums, 2L, colSums(sums), "/")
  groups <- as.character(types[match(colnames(theta), ids)])
  basis <- means(theta, grp = groups, na.rm = TRUE)
  list(basis = sweep(basis, 2L, scale[colnames(basis)], "*"))
}

card_disk_genes <- function(basis, sc_eset, commongene, ct_select, ct_varname) {
  markers <- unique(unlist(lapply(ct_select, function(g) {
    rest <- rowMeans(basis[, colnames(basis) != g, drop = FALSE])
    fc <- log(basis[, g] + 1e-6) - log(rest + 1e-6)
    rownames(basis)[fc > 1.25 & basis[, g] > 0]
  })))
  ref <- SummarizedExperiment::assay(sc_eset, "counts")
  ref <- ref[rownames(ref) %in% intersect(markers, commongene), , drop = FALSE]
  if (!nrow(ref)) {
    return(character())
  }
  types <- SummarizedExperiment::colData(sc_eset)[[ct_varname]]
  groups <- Filter(function(i) length(i) > 1L, split(seq_along(types), types))
  dispersion <- deconv_apply(ref, 1L, function(block) {
    do.call(
      cbind,
      lapply(groups, function(i) {
        x <- as.matrix(block[, i, drop = FALSE])
        apply(x, 1L, stats::var) / apply(x, 1L, mean)
      })
    )
  })
  score <- apply(dispersion, 1L, mean, na.rm = TRUE)
  rownames(ref)[score < stats::quantile(score, 0.99, na.rm = TRUE)]
}
