#' Profile cell neighborhoods at several distances
#'
#' Count labelled neighbors of selected cells without removing the surrounding
#' tissue. A spatial index directly accumulates counts at all distances;
#' no cell-cell edge table is stored. This is an observed composition summary,
#' not a colocalization test, an optimal-radius selector, or a communication model.
#'
#' @param object A Seurat object. The object is not modified.
#' @param group.by Metadata column containing nonmissing cell or spot labels.
#' @param radii Positive, strictly increasing distances in raw coordinate units.
#'   These are not necessarily micrometers. For spot-based assays, counts refer
#'   to labelled spots, not inferred numbers of cells.
#' @param cells Unique target cell IDs, in the desired output order. NULL uses
#'   all cells in the resolved image/context. Neighbors always come from the
#'   complete resolved context, not just these targets.
#' @param sample.by Metadata column identifying independent samples. NULL treats
#'   the resolved context as one sample; supply this for pooled metadata-only
#'   coordinates to prevent cross-sample neighbors.
#' @param image Spatial image name. Required when multiple images are present.
#' @param coord.cols Metadata coordinate columns when no image is available.
#' @param cumulative FALSE returns shells [0, r1], (r1, r2], ...; TRUE returns
#'   cumulative neighborhoods [0, r] at each radius.
#' @inheritParams thisutils::log_message
#'
#' @return A data.frame with cell_id, sample, group, lower, radius, count, total
#'   and fraction columns. The denominator includes all labelled neighbors in
#'   that shell/radius. No neighbors gives count = 0 and fraction = NA. Self is
#'   excluded by cell ID, but distinct cells at identical coordinates are kept.
#'   Unselected cells have no output rows. The source and parameters attributes
#'   describe coordinates and the calculation. There is no tissue-edge correction
#'   or dedicated plot; the table can be used with ordinary R plotting functions.
#' @export
#' @examples
#' # Constructed coordinates and labels, not a biological example.
#' counts <- matrix(1L, 2, 4, dimnames = list(c("g1", "g2"), letters[1:4]))
#' object <- SeuratObject::CreateSeuratObject(counts)
#' object$col <- c(0, 1, 3, 5)
#' object$row <- c(0, 0, 0, 0)
#' object$celltype <- c("T", "M", "M", "T")
#' profile <- SpatialNeighborhoodProfile(
#'   object, "celltype",
#'   radii = c(1, 3), cells = "a", verbose = FALSE
#' )
#' profile
SpatialNeighborhoodProfile <- function(
  object,
  group.by,
  radii,
  cells = NULL,
  sample.by = NULL,
  image = NULL,
  coord.cols = c("col", "row"),
  cumulative = FALSE,
  verbose = TRUE
) {
  if (!inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  validate_scalar_string(group.by, "group.by")
  if (!is.null(sample.by)) {
    validate_scalar_string(sample.by, "sample.by")
  }
  if (
    !is.numeric(radii) ||
      !length(radii) ||
      any(!is.finite(radii)) ||
      any(radii <= 0) ||
      any(diff(radii) <= 0)
  ) {
    log_message(
      "{.arg radii} must be positive, finite and strictly increasing",
      message_type = "error"
    )
  }
  if (
    !is.logical(cumulative) || length(cumulative) != 1L || is.na(cumulative)
  ) {
    log_message(
      "{.arg cumulative} must be one nonmissing logical value",
      message_type = "error"
    )
  }
  verbose <- thisutils::get_verbose(verbose)
  meta <- object[[]]
  if (!all(c(group.by, sample.by) %in% names(meta))) {
    log_message(
      "{.arg group.by} and {.arg sample.by} must identify metadata columns",
      message_type = "error"
    )
  }
  resolved <- SpatialCoordinates(
    object,
    image = image,
    coord.cols = coord.cols,
    space = "raw"
  )
  co <- resolved$data
  idx <- match(co$cell_id, rownames(meta))
  if (
    !nrow(co) ||
      anyNA(idx) ||
      anyNA(co$cell_id) ||
      any(!nzchar(co$cell_id)) ||
      anyDuplicated(co$cell_id)
  ) {
    log_message("invalid context cell IDs", message_type = "error")
  }
  labels <- as.character(meta[[group.by]][idx])
  samples <- if (is.null(sample.by)) {
    rep("all", nrow(co))
  } else {
    as.character(meta[[sample.by]][idx])
  }
  if (
    anyNA(labels) ||
      anyNA(samples) ||
      any(!nzchar(labels)) ||
      any(!nzchar(samples))
  ) {
    log_message(
      "context labels and sample IDs must be nonmissing and nonempty",
      message_type = "error"
    )
  }
  if (is.null(cells)) {
    cells <- co$cell_id
    target <- seq_along(cells)
  } else {
    target <- if (is.character(cells)) match(cells, co$cell_id)
    if (is.null(target) || anyNA(target) || anyDuplicated(target)) {
      log_message(
        "{.arg cells} must be unique IDs in the resolved context",
        message_type = "error"
      )
    }
  }
  xy <- as.matrix(co[, c("x", "y")])
  magnitude <- max(abs(xy))
  if (
    !is.finite(magnitude) ||
      min(radii) < sqrt(.Machine$double.xmin) ||
      max(radii) > sqrt(.Machine$double.xmax) / 4 ||
      magnitude > sqrt(.Machine$double.xmax) / 4 ||
      magnitude / max(radii) > 1e12
  ) {
    log_message(
      "unsupported coordinate/radius magnitude; recenter or rescale",
      message_type = "error"
    )
  }
  groups <- sort(unique(labels))
  nq <- length(cells)
  ng <- length(groups)
  nr <- length(radii)
  if (as.double(nq) * ng * nr > .Machine$integer.max) {
    log_message(
      "output too large; select fewer cells, groups or radii",
      message_type = "error"
    )
  }
  sample_ids <- unique(samples)
  group_index <- match(labels, groups)
  if (!nq) {
    counts <- integer()
  } else if (length(sample_ids) == 1L) {
    counts <- spatial_neighborhood_profile_cpp(xy, group_index, target, radii, ng)
  } else {
    counts <- array(0L, c(nq, ng, nr))
    # Keep the complete context for each queried sample, including non-targets.
    by_sample <- factor(samples, levels = sample_ids)
    contexts <- split(seq_along(samples), by_sample)
    queries <- split(seq_along(target), by_sample[target])
    for (i in which(lengths(queries) > 0L)) {
      context <- contexts[[i]]
      rows <- queries[[i]]
      counts[rows, , ] <- spatial_neighborhood_profile_cpp(
        xy[context, , drop = FALSE],
        group_index[context],
        match(target[rows], context),
        radii,
        ng
      )
    }
  }
  # Each distance occupies one contiguous target-by-group block. Recycle
  # denominators over groups without building a full-size index or NA mask.
  dim(counts) <- NULL
  total <- numeric(length(counts))
  fraction <- numeric(length(counts))
  block <- nq * ng
  if (nq) {
    for (b in seq_len(nr)) {
      rows <- seq.int((b - 1L) * block + 1L, b * block)
      current <- counts[rows]
      if (cumulative && b > 1L) {
        current <- current + previous
        counts[rows] <- current
      }
      if (cumulative) {
        previous <- current
      }
      denom <- .rowSums(current, nq, ng)
      total[rows] <- denom
      denom[denom == 0] <- NA_real_
      fraction[rows] <- current / denom
    }
  }
  out <- structure(
    list(
      cell_id = rep(cells, ng * nr),
      sample = rep(samples[target], ng * nr),
      group = rep(groups, each = nq, times = nr),
      lower = if (cumulative) {
        numeric(length(counts))
      } else {
        rep(c(0, head(unname(radii), -1L)), each = block)
      },
      radius = rep(radii, each = block),
      count = counts,
      total = total,
      fraction = fraction
    ),
    class = "data.frame",
    row.names = .set_row_names(length(counts))
  )
  attr(out, "source") <- resolved$source
  attr(out, "parameters") <- list(
    group.by = group.by,
    sample.by = sample.by,
    radii = radii,
    cumulative = cumulative,
    context_n = nrow(co)
  )
  spatial_run_receipt(
    done = "Spatial neighborhood profile completed",
    scope = sprintf(
      "%s target cells; %s context cells; %s samples; %s distances (raw coordinate units).",
      nq,
      nrow(co),
      length(sample_ids),
      nr
    ),
    inspect = "Returned data.frame: count, total and fraction; input object unchanged.",
    verbose = verbose
  )
  out
}
