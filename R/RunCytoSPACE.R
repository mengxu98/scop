#' @title Run CytoSPACE spatial assignment
#'
#' @md
#' @inheritParams RunStandardWorkflow
#' @inheritParams thisutils::log_message
#' @param reference Reference `Seurat` object containing annotated single cells.
#' @param reference_label Metadata column in `reference` with cell type labels.
#' @param reference_assay Assay used in `reference`.
#' @param layer,reference_layer Assay layers used for spatial and reference
#' expression.
#' @param features Features used for assignment. If `NULL`, shared features are
#' used.
#' @param cell_fractions Optional cell-type fractions. Provide a named numeric
#' vector, one-row matrix/data.frame, or a spot-by-cell-type matrix/data.frame.
#' Spot-level rows are aggregated to the global composition used by the default
#' CytoSPACE assignment workflow.
#' @param n_cells_per_spot Optional number of cells assigned to each spatial
#' spot. If `NULL`, counts are estimated from spatial RNA reads with
#' `mean_cell_numbers`.
#' @param mean_cell_numbers Mean number of cells per spot. Default `5`, matching
#' the CytoSPACE Visium default.
#' @param scRNA_max_transcripts_per_cell Maximum reference transcripts per cell
#' before assignment. Default `1500`, matching CytoSPACE.
#' @param sampling_method Sampling method. Only `"duplicates"` is supported in
#' the package runtime.
#' @param seed Random seed used for deterministic reference downsampling and
#' duplicate sampling.
#' @param prefix Prefix for metadata columns.
#' @param store_results Whether to store detailed assignment results in
#' `object@tools`.
#' @param image Optional Seurat image used for spatial coordinates.
#' @param coord.cols Metadata coordinate columns used when no image is selected.
#' @param coordinate_space Coordinate space used for assignment locations. The
#' default is raw acquisition coordinates. Use `"legacy_display"` explicitly
#' to reproduce the display-scaled locations used before scop 0.9.0.
#' @param backend Numerical backend used to estimate cell-type fractions when
#' `cell_fractions` is not supplied. `"cpp"` fuses normalization, reference
#' centroid construction, correlation, and weighted aggregation; `"r"` keeps
#' the reference implementation. Spot assignment uses C++ in both cases.
#' @param max_dense_gib Maximum estimated GiB allowed for dense expression
#' working matrices.
#'
#' @return A `Seurat` object with CytoSPACE metadata columns and detailed
#' results stored in `srt@tools[["CytoSPACE"]]`. Cell-type count and fraction
#' columns in the stored tables retain the original reference labels. Metadata
#' uses unique syntactic suffixes, recorded in `metadata_cell_type_suffixes`.
#' The total-count column is recorded in `total_cells_column`; its name is
#' `"Total cells"` unless that conflicts with a reference label. Spots with no
#' assigned cells have zero fractions and an `NA` dominant type.
#' @export
#'
#' @examples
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
#' reference <- Seurat::FindVariableFeatures(reference, nfeatures = 300, verbose = FALSE)
#' features_use <- head(intersect(
#'   SeuratObject::VariableFeatures(reference),
#'   rownames(spatial)
#' ), 300)
#' spatial <- RunCytoSPACE(
#'   object = spatial,
#'   reference = reference,
#'   reference_label = "celltype",
#'   assay = "Spatial",
#'   reference_assay = "RNA",
#'   layer = "counts",
#'   reference_layer = "counts",
#'   features = features_use,
#'   mean_cell_numbers = 1,
#'   coord.cols = c("x", "y"),
#'   verbose = FALSE
#' )
#'
#' SpatialDeconvolutionPlot(
#'   spatial,
#'   tool_name = "CytoSPACE",
#'   plot_type = "dominant",
#'   overlay_image = FALSE,
#'   coord.cols = c("x", "y")
#' )
RunCytoSPACE <- function(
  object,
  reference,
  reference_label,
  assay = NULL,
  reference_assay = NULL,
  layer = "counts",
  reference_layer = "counts",
  features = NULL,
  cell_fractions = NULL,
  n_cells_per_spot = NULL,
  mean_cell_numbers = 5,
  scRNA_max_transcripts_per_cell = 1500,
  sampling_method = "duplicates",
  seed = 1,
  prefix = "CytoSPACE",
  store_results = TRUE,
  verbose = TRUE,
  image = NULL,
  coord.cols = c("col", "row"),
  coordinate_space = c("raw", "legacy_display"),
  backend = c("cpp", "r"),
  max_dense_gib = 8,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  backend <- match.arg(backend)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (!inherits(reference, "Seurat")) {
    log_message(
      "{.arg reference} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }

  if (!identical(sampling_method, "duplicates")) {
    log_message(
      "{.arg sampling_method} only supports {.val duplicates} in the native package runtime",
      message_type = "error"
    )
  }
  coordinate_space <- match.arg(coordinate_space)

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  reference_assay <- reference_assay %||% SeuratObject::DefaultAssay(reference)

  labels <- resolve_reference_labels(reference, reference_label)
  keep_ref <- !is.na(labels)
  if (!all(keep_ref)) {
    log_message(
      "Drop {.val {sum(!keep_ref)}} reference cells with missing {.arg reference_label}",
      verbose = verbose
    )
    reference <- reference[, keep_ref]
    labels <- labels[keep_ref]
  }
  cell_types <- unique(as.character(labels))
  labels <- factor(labels, levels = cell_types)
  if (nlevels(labels) < 1L) {
    log_message(
      "{.arg reference_label} must contain at least one non-missing class",
      message_type = "error"
    )
  }

  features_use <- resolve_common_features(
    srt,
    reference,
    assay,
    reference_assay,
    features
  )
  if (length(features_use) == 0L) {
    log_message(
      "No shared features are available for {.fn RunCytoSPACE}",
      message_type = "error"
    )
  }
  st_expr <- cytospace_get_expr_matrix(srt, assay, layer, features_use)
  ref_expr <- cytospace_get_expr_matrix(
    reference,
    reference_assay,
    reference_layer,
    features_use
  )
  spot_ids <- colnames(st_expr)
  n_cells <- cytospace_resolve_n_cells_per_spot(
    n_cells_per_spot = n_cells_per_spot,
    spot_ids = spot_ids,
    st_expr = if (is.null(n_cells_per_spot)) {
      GetAssayData5(srt, assay = assay, layer = layer)
    },
    mean_cell_numbers = mean_cell_numbers
  )
  deferred <- !is.null(cell_fractions) && is_disk_matrix(ref_expr)
  reference_width <- if (deferred) {
    sum(n_cells)
  } else {
    max(ncol(ref_expr), sum(n_cells))
  }
  dense_estimate_gib <- assert_cpp_dense_budget(
    n_rows = length(features_use),
    n_cols = as.double(ncol(st_expr)) + reference_width,
    copies = 3,
    max_dense_gib = max_dense_gib,
    context = "RunCytoSPACE"
  )

  st_expr <- cytospace_dense_expression(st_expr)
  if (!deferred) {
    ref_expr <- cytospace_dense_expression(ref_expr)
  }
  fractions <- cytospace_resolve_cell_fractions(
    cell_fractions = cell_fractions,
    st_expr = st_expr,
    ref_expr = ref_expr,
    labels = labels,
    cell_types = cell_types,
    n_cells_per_spot = n_cells,
    backend = backend
  )
  target_cell_type_counts <- cytospace_fraction_to_cell_type_counts(
    fractions,
    sum(n_cells)
  )
  log_message(
    "Estimated CytoSPACE cell type fractions for {.val {length(cell_types)}} reference labels",
    verbose = verbose
  )
  ref_sample <- cytospace_sample_reference_cells(
    ref_expr = ref_expr,
    labels = labels,
    cell_types = cell_types,
    target_cell_type_counts = target_cell_type_counts,
    scRNA_max_transcripts_per_cell = scRNA_max_transcripts_per_cell,
    seed = seed
  )

  ref_expr <- NULL
  coords <- resolve_spatial_spot_coords(
    srt,
    spot_ids,
    image = image,
    coord.cols = coord.cols,
    coordinate_space = coordinate_space
  )

  log_message(
    "Run CytoSPACE with {.val {length(features_use)}} features, {.val {ncol(ref_sample$expr)}} sampled reference cells, and {.val {ncol(st_expr)}} spatial spots",
    verbose = verbose
  )

  result <- cytospace_assign(
    sc_expr = ref_sample$expr,
    st_expr = st_expr,
    spot_capacities = as.integer(n_cells),
    seed = seed,
    verbose = verbose
  )
  log_message(
    "Build CytoSPACE assignment summaries",
    verbose = verbose
  )

  assignments <- cytospace_build_assignment_table(
    result = result,
    sampled_cells = ref_sample$cell_ids,
    sampled_labels = ref_sample$labels,
    spot_ids = spot_ids,
    coords = coords
  )
  spot_summary <- cytospace_build_spot_summary(
    assignments,
    spot_ids,
    cell_types
  )
  assigned_expression <- cytospace_build_assigned_expression(
    sampled_expr = ref_sample$expr,
    assignments = assignments
  )
  srt <- cytospace_add_metadata(srt, spot_summary, prefix)

  if (isTRUE(store_results)) {
    srt@tools[["CytoSPACE"]] <- list(
      assigned_locations = assignments,
      cell_type_assignments_by_spot = spot_summary$counts,
      fractional_abundances_by_spot = spot_summary$fractions,
      total_cells_column = spot_summary$total_cells_column,
      metadata_cell_type_suffixes = spot_summary$metadata_cell_type_suffixes,
      assigned_expression = assigned_expression,
      spatial_coords = coords,
      n_cells_per_spot = n_cells,
      cell_fractions = fractions,
      target_cell_type_counts = target_cell_type_counts,
      features = features_use,
      cell_types = cell_types,
      parameters = list(
        assay = assay,
        reference_assay = reference_assay,
        layer = layer,
        reference_layer = reference_layer,
        reference_label = reference_label,
        image = image,
        coord.cols = coord.cols,
        coordinate_space = coordinate_space,
        mean_cell_numbers = mean_cell_numbers,
        scRNA_max_transcripts_per_cell = scRNA_max_transcripts_per_cell,
        sampling_method = sampling_method,
        distance_metric = "Pearson_correlation",
        backend = backend,
        fraction_backend = backend,
        assignment_backend = "cpp",
        dense_working_set_gib_lower_bound = dense_estimate_gib,
        max_dense_gib = max_dense_gib,
        seed = seed,
        prefix = prefix
      )
    )
    srt@tools[["CytoSPACE"]] <- spatial_tag_coordinate_contract(
      srt@tools[["CytoSPACE"]]
    )
  }

  log_message(
    "{.pkg CytoSPACE} assignments stored in {.code srt@tools[['CytoSPACE']]} and metadata prefix {.val {prefix}}",
    verbose = verbose
  )
  srt
}

cytospace_get_expr_matrix <- function(srt, assay, layer, features) {
  mat <- GetAssayData5(srt, assay = assay, layer = layer, features = features)
  if (!identical(rownames(mat), features)) {
    mat <- mat[features, , drop = FALSE]
  }
  mat
}

cytospace_dense_expression <- function(mat) {
  disk_backend_notice(mat, "CytoSPACE", dense = TRUE)
  mat <- disk_ensure_dense(mat)
  storage.mode(mat) <- "double"
  mat
}

cytospace_resolve_n_cells_per_spot <- function(
  n_cells_per_spot,
  spot_ids,
  st_expr,
  mean_cell_numbers = 5
) {
  if (!is.null(n_cells_per_spot)) {
    if (!is.numeric(n_cells_per_spot)) {
      log_message(
        "{.arg n_cells_per_spot} must be numeric",
        message_type = "error"
      )
    }
    if (!is.null(names(n_cells_per_spot))) {
      missing_spots <- setdiff(spot_ids, names(n_cells_per_spot))
      if (length(missing_spots) > 0L) {
        log_message(
          "{.arg n_cells_per_spot} is missing {.val {length(missing_spots)}} spatial spots",
          message_type = "error"
        )
      }
      n_cells_per_spot <- n_cells_per_spot[spot_ids]
    }
    if (length(n_cells_per_spot) != length(spot_ids)) {
      log_message(
        "{.arg n_cells_per_spot} must have one value per spatial spot",
        message_type = "error"
      )
    }
    n_cells <- as.integer(n_cells_per_spot)
    if (any(is.na(n_cells) | n_cells < 0L)) {
      log_message(
        "{.arg n_cells_per_spot} cannot contain missing or negative values",
        message_type = "error"
      )
    }
    names(n_cells) <- spot_ids
    return(n_cells)
  }

  if (
    !is.numeric(mean_cell_numbers) ||
      length(mean_cell_numbers) != 1L ||
      is.na(mean_cell_numbers) ||
      mean_cell_numbers < 1
  ) {
    log_message(
      "{.arg mean_cell_numbers} must be a single number >= 1",
      message_type = "error"
    )
  }
  reads <- function(x) {
    total <- sum(x)
    if (!is.finite(total) || total <= 0) {
      return(0)
    }
    values <- log2(x / total * 1e6 + 1)
    sum(values[is.finite(values)])
  }
  rna_reads <- if (is_disk_matrix(st_expr) || inherits(st_expr, "dgCMatrix")) {
    chunks <- if (is_disk_matrix(st_expr)) {
      disk_column_chunks(st_expr)
    } else {
      list(seq_along(spot_ids))
    }
    unlist(
      lapply(chunks, function(cells) {
        m <- disk_ensure_dgc(st_expr, cells = cells)
        vapply(
          seq_len(ncol(m)),
          function(i) {
            first <- m@p[i]
            reads(m@x[first + seq_len(m@p[i + 1L] - first)])
          },
          numeric(1)
        )
      }),
      use.names = FALSE
    )
  } else {
    vapply(
      seq_along(spot_ids),
      function(i) reads(as.numeric(st_expr[, i])),
      numeric(1)
    )
  }
  mean_reads <- mean(rna_reads)
  min_reads <- min(rna_reads)
  min_cells <- if (min_reads > 0) 1 else 0
  if (
    !is.finite(mean_reads) || abs(mean_reads - min_reads) < .Machine$double.eps
  ) {
    n_cells <- rep(as.integer(mean_cell_numbers), length(spot_ids))
  } else {
    slope <- (mean_cell_numbers - min_cells) / (mean_reads - min_reads)
    intercept <- min_cells - slope * min_reads
    n_cells <- as.integer(slope * rna_reads + intercept)
  }
  n_cells[is.na(n_cells) | n_cells < 0L] <- 0L
  names(n_cells) <- spot_ids
  n_cells
}

cytospace_resolve_cell_fractions <- function(
  cell_fractions,
  st_expr,
  ref_expr,
  labels,
  cell_types,
  n_cells_per_spot,
  backend = c("cpp", "r")
) {
  backend <- match.arg(backend)
  if (!is.null(cell_fractions)) {
    fractions <- cytospace_parse_cell_fractions(
      cell_fractions,
      cell_types,
      colnames(st_expr),
      n_cells_per_spot
    )
  } else {
    fractions <- cytospace_estimate_fractions(
      st_expr,
      ref_expr,
      labels,
      cell_types,
      n_cells_per_spot,
      backend = backend
    )
  }
  fractions[!is.finite(fractions) | fractions < 0] <- 0
  if (sum(fractions) <= 0) {
    fractions[] <- 1 / length(fractions)
  }
  fractions <- fractions / sum(fractions)
  names(fractions) <- cell_types
  fractions
}

cytospace_parse_cell_fractions <- function(
  cell_fractions,
  cell_types,
  spot_ids,
  n_cells_per_spot
) {
  if (is.numeric(cell_fractions) && is.null(dim(cell_fractions))) {
    fractions <- cell_fractions
    if (is.null(names(fractions))) {
      if (length(fractions) != length(cell_types)) {
        log_message(
          "{.arg cell_fractions} must be named or have one value per reference label",
          message_type = "error"
        )
      }
      names(fractions) <- cell_types
    }
    missing_types <- setdiff(cell_types, names(fractions))
    if (length(missing_types) > 0L) {
      log_message(
        "{.arg cell_fractions} must contain all reference labels",
        message_type = "error"
      )
    }
    return(as.numeric(fractions[cell_types]))
  }

  mat <- as.matrix(cell_fractions)
  storage.mode(mat) <- "double"
  if (is.null(colnames(mat))) {
    if (ncol(mat) != length(cell_types)) {
      log_message(
        "{.arg cell_fractions} must have one column per reference label",
        message_type = "error"
      )
    }
    colnames(mat) <- cell_types
  }
  missing_types <- setdiff(cell_types, colnames(mat))
  if (length(missing_types) > 0L) {
    log_message(
      "{.arg cell_fractions} must contain all reference labels",
      message_type = "error"
    )
  }
  mat <- mat[, cell_types, drop = FALSE]
  if (nrow(mat) == 1L) {
    return(as.numeric(mat[1, ]))
  }
  if (is.null(rownames(mat))) {
    if (nrow(mat) != length(spot_ids)) {
      log_message(
        "{.arg cell_fractions} must have one row or one row per spatial spot",
        message_type = "error"
      )
    }
    rownames(mat) <- spot_ids
  }
  missing_spots <- setdiff(spot_ids, rownames(mat))
  if (length(missing_spots) > 0L) {
    log_message(
      "{.arg cell_fractions} must contain all spatial spots",
      message_type = "error"
    )
  }
  active <- n_cells_per_spot > 0L
  if (!any(active)) {
    return(numeric(length(cell_types)))
  }
  weights <- n_cells_per_spot[active]
  mat <- mat[spot_ids[active], , drop = FALSE]
  colSums(mat * weights) / sum(weights)
}

cytospace_estimate_fractions <- function(
  st_expr,
  ref_expr,
  labels,
  cell_types,
  n_cells_per_spot,
  backend = c("cpp", "r")
) {
  backend <- match.arg(backend)
  if (identical(backend, "cpp")) {
    label_factor <- factor(labels, levels = cell_types)
    fractions <- cytospace_estimate_fractions_cpp(
      st_expr = as.matrix(st_expr),
      ref_expr = as.matrix(ref_expr),
      labels = as.integer(label_factor),
      n_types = length(cell_types),
      spot_weights = as.numeric(n_cells_per_spot)
    )
    names(fractions) <- cell_types
    return(fractions)
  }
  norm_st <- cytospace_log_cpm_r(st_expr)
  norm_ref <- cytospace_log_cpm_r(ref_expr)
  profiles <- vapply(
    cell_types,
    function(ct) {
      idx <- which(labels == ct)
      if (length(idx) == 1L) {
        norm_ref[, idx]
      } else {
        rowMeans(norm_ref[, idx, drop = FALSE])
      }
    },
    numeric(nrow(norm_ref))
  )
  rownames(profiles) <- rownames(norm_ref)
  scores <- matrix(
    0,
    nrow = ncol(norm_st),
    ncol = length(cell_types),
    dimnames = list(colnames(norm_st), cell_types)
  )
  for (spot in seq_len(ncol(norm_st))) {
    for (ct in seq_along(cell_types)) {
      score <- suppressWarnings(stats::cor(
        norm_st[, spot],
        profiles[, ct],
        method = "pearson"
      ))
      scores[spot, ct] <- ifelse(is.finite(score), max(score, 0), 0)
    }
  }
  row_sums <- rowSums(scores)
  scores[row_sums <= 0, ] <- 1 / ncol(scores)
  row_sums <- rowSums(scores)
  scores <- sweep(scores, 1, row_sums, "/")
  colSums(scores * n_cells_per_spot) / sum(n_cells_per_spot)
}

cytospace_log_cpm_r <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  totals <- colSums(x)
  out <- x
  keep <- is.finite(totals) & totals > 0
  out[, keep] <- log2(
    sweep(out[, keep, drop = FALSE], 2, totals[keep], "/") * 1e6 + 1
  )
  out[, !keep] <- 0
  out[!is.finite(out)] <- 0
  out
}

cytospace_fraction_to_cell_type_counts <- function(fractions, total_cells) {
  raw <- fractions * total_cells
  counts <- as.integer(raw)
  remain <- total_cells - sum(counts)
  if (remain > 0L) {
    counts[1L] <- counts[1L] + remain
  }
  names(counts) <- names(fractions)
  counts
}

cytospace_downsample_counts <- function(x, target_count, seed = 1) {
  if (is.null(target_count) || is.na(target_count) || target_count <= 0) {
    return(x)
  }
  set.seed(seed)
  out <- x
  totals <- colSums(x)
  for (j in which(totals == .Machine$double.xmax)) {
    totals[[j]] <- sum(x[, j])
  }
  for (j in which(is.finite(totals) & totals > target_count)) {
    out[, j] <- as.numeric(stats::rmultinom(
      1L,
      size = target_count,
      prob = x[, j] / totals[[j]]
    ))
  }
  out
}

cytospace_sample_reference_cells <- function(
  ref_expr,
  labels,
  cell_types,
  target_cell_type_counts,
  scRNA_max_transcripts_per_cell = 1500,
  seed = 1
) {
  deferred <- is_disk_matrix(ref_expr)
  if (!deferred) {
    ref_use <- cytospace_downsample_counts(
      ref_expr,
      scRNA_max_transcripts_per_cell,
      seed
    )
  }
  set.seed(seed)
  by_type <- split(seq_along(labels), factor(labels, levels = cell_types))
  target <- target_cell_type_counts[cell_types]
  sampled_index <- integer(sum(pmax(target, 0L)))
  used <- 0L
  for (i in seq_along(cell_types)) {
    ct <- cell_types[[i]]
    idx <- by_type[[i]]
    desired <- target[[i]]
    if (length(idx) == 0L && desired > 0L) {
      log_message(
        "Cell type {.val {ct}} is absent from the reference object",
        message_type = "error"
      )
    }
    if (desired <= 0L) {
      next
    }
    if (desired > length(idx)) {
      chosen <- c(
        idx,
        idx[sample.int(length(idx), desired - length(idx), replace = TRUE)]
      )
    } else {
      chosen <- idx[sample.int(length(idx), desired, replace = FALSE)]
    }
    sampled_index[used + seq_along(chosen)] <- chosen
    used <- used + length(chosen)
  }
  if (!is.null(names(labels)) && length(sampled_index)) {
    names(sampled_index) <- names(labels)[sampled_index]
  }
  limit <- scRNA_max_transcripts_per_cell
  if (!deferred) {
    expr <- ref_use[, sampled_index, drop = FALSE]
  } else if (is.null(limit) || is.na(limit) || limit <= 0) {
    expr <- disk_ensure_dense(ref_expr, cells = unname(sampled_index))
  } else {
    expr <- matrix(
      0,
      nrow(ref_expr),
      length(sampled_index),
      dimnames = list(rownames(ref_expr), NULL)
    )
    selected <- unique(sampled_index)
    index <- integer(ncol(ref_expr))
    index[selected] <- seq_along(selected)
    destinations <- split(seq_along(sampled_index), index[sampled_index])
    withr::with_seed(seed, {
      for (cells in disk_column_chunks(ref_expr, disk_entry_bounds(ref_expr))) {
        block <- disk_ensure_dgc(ref_expr, cells = cells)
        offsets <- block@p
        for (j in which(diff(offsets) > 0L)) {
          at <- seq.int(offsets[j] + 1L, offsets[j + 1L])
          rows <- block@i[at] + 1L
          values <- block@x[at]
          total <- sum(values)
          if (is.finite(total) && total > limit) {
            if (rows[length(rows)] != nrow(block)) {
              rows <- c(rows, nrow(block))
              values <- c(values, 0)
            }
            values <- as.numeric(stats::rmultinom(
              1L,
              size = limit,
              prob = values / total
            ))
          }
          dest <- index[cells[j]]
          if (dest > 0L) expr[rows, destinations[[dest]]] <- values
        }
        block <- NULL
      }
    })
  }
  colnames(expr) <- make.unique(colnames(ref_expr)[sampled_index], sep = "_dup")
  list(
    expr = expr,
    source_index = sampled_index,
    cell_ids = colnames(ref_expr)[sampled_index],
    labels = as.character(labels[sampled_index])
  )
}


cytospace_build_assignment_table <- function(
  result,
  sampled_cells,
  sampled_labels,
  spot_ids,
  coords
) {
  cell_index <- result[["cell_index"]]
  spot_index <- result[["spot_index"]]
  assigned <- data.frame(
    UniqueCID = if (length(cell_index) > 0L) {
      paste0(
        "UCID",
        formatC(
          seq_along(cell_index) - 1L,
          width = nchar(length(cell_index)),
          flag = "0"
        )
      )
    } else {
      character()
    },
    OriginalCID = sampled_cells[cell_index],
    CellType = sampled_labels[cell_index],
    SpotID = spot_ids[spot_index],
    score = result[["score"]],
    stringsAsFactors = FALSE
  )
  coords_use <- coords[assigned$SpotID, , drop = FALSE]
  rownames(coords_use) <- NULL
  cbind(assigned, coords_use)
}

cytospace_build_spot_summary <- function(assignments, spot_ids, cell_types) {
  counts <- table(
    factor(assignments$SpotID, levels = spot_ids),
    factor(assignments$CellType, levels = cell_types)
  )
  totals <- rowSums(counts)
  fractions <- as.data.frame.matrix(counts / pmax(totals, 1))
  counts <- as.data.frame.matrix(counts)
  total_cells_column <- make.unique(c(cell_types, "Total cells"))[
    length(cell_types) + 1L
  ]
  counts[[total_cells_column]] <- totals
  list(
    counts = counts,
    fractions = fractions,
    total_cells_column = total_cells_column,
    metadata_cell_type_suffixes = stats::setNames(
      make.names(cell_types, unique = TRUE),
      cell_types
    )
  )
}

cytospace_build_assigned_expression <- function(sampled_expr, assignments) {
  expr <- sampled_expr[, seq_len(nrow(assignments)), drop = FALSE]
  colnames(expr) <- assignments$UniqueCID
  expr
}

cytospace_add_metadata <- function(srt, spot_summary, prefix = "CytoSPACE") {
  counts <- spot_summary$counts
  fractions <- spot_summary$fractions
  totals <- counts[[spot_summary$total_cells_column]]
  meta <- data.frame(
    total_cells = totals,
    row.names = rownames(counts),
    check.names = FALSE
  )
  colnames(meta) <- paste0(prefix, "_total_cells")
  for (ct in colnames(fractions)) {
    suffix <- spot_summary$metadata_cell_type_suffixes[[ct]]
    meta[[paste0(prefix, "_count_", suffix)]] <- counts[[ct]]
    meta[[paste0(prefix, "_frac_", suffix)]] <- fractions[[ct]]
  }
  if (ncol(fractions) > 0L) {
    dominant_type <- colnames(fractions)[
      max.col(as.matrix(fractions), ties.method = "first")
    ]
    dominant_type[totals == 0] <- NA_character_
    meta[[paste0(prefix, "_dominant_type")]] <- dominant_type
  }
  Seurat::AddMetaData(srt, metadata = meta)
}
