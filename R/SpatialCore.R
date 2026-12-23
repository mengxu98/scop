spatial_coordinate_contract_version <- function(result) {
  candidates <- list(
    attr(result, "coordinate_contract_version", exact = TRUE),
    result$coordinate_contract_version,
    result$source$coordinate_contract_version,
    result$parameters$coordinate_contract_version,
    result$parameters$source$coordinate_contract_version
  )
  candidates <- candidates[!vapply(candidates, is.null, logical(1))]
  if (length(candidates) == 0L) {
    return(NA_integer_)
  }
  suppressWarnings(as.integer(candidates[[1L]][[1L]]))
}

spatial_require_coordinate_contract <- function(result, producer) {
  version <- spatial_coordinate_contract_version(result)
  if (length(version) != 1L || is.na(version) || version < 3L) {
    log_message(
      paste0(
        "Stored spatial result uses an old or unknown coordinate contract; rerun ",
        producer,
        " with the current SCOP version"
      ),
      message_type = "error"
    )
  }
  invisible(version)
}

spatial_tag_coordinate_contract <- function(result) {
  if (!is.list(result)) {
    log_message(
      "A coordinate-dependent stored result must be a list",
      message_type = "error"
    )
  }
  tagged <- FALSE
  if (is.list(result$parameters)) {
    result$parameters$coordinate_contract_version <- 3L
    tagged <- TRUE
  }
  if (is.list(result$source)) {
    result$source$coordinate_contract_version <- 3L
    tagged <- TRUE
  }
  if (!isTRUE(tagged)) {
    result$coordinate_contract_version <- 3L
  }
  result
}

spatial_image_scale_info <- function(
  image,
  image.scale = c("lowres", "hires"),
  required = TRUE
) {
  image.scale <- match.arg(image.scale)
  if (!"scale.factors" %in% methods::slotNames(image)) {
    return(list(
      scale = 1,
      scale_name = "identity",
      has_scale_factors = FALSE
    ))
  }
  scale_factors <- methods::slot(image, "scale.factors")
  scale <- tryCatch(scale_factors[[image.scale]], error = function(e) NULL)
  if (
    is.null(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0
  ) {
    if (!isTRUE(required)) {
      return(list(
        scale = NA_real_,
        scale_name = image.scale,
        has_scale_factors = TRUE
      ))
    }
    log_message(
      "Spatial image scale factor {.val {image.scale}} is missing or invalid",
      message_type = "error"
    )
  }
  list(
    scale = as.numeric(scale),
    scale_name = image.scale,
    has_scale_factors = TRUE
  )
}

spatial_image_resolve <- function(
  srt,
  image = NULL,
  image_policy = "strict"
) {
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  image_policy <- match.arg(image_policy, "strict")
  if (
    !is.null(image) &&
      (!is.character(image) ||
        length(image) != 1L ||
        is.na(image) ||
        !nzchar(image))
  ) {
    log_message(
      "{.arg image} must be one non-empty image name",
      message_type = "error"
    )
  }
  images <- tryCatch(SeuratObject::Images(srt), error = function(e) character())
  if (length(images) == 0L) {
    if (!is.null(image)) {
      log_message(
        "{.arg image} was supplied but {.arg srt} has no spatial images",
        message_type = "error"
      )
    }
    return(list(image = NULL, images = images, image_policy = image_policy))
  }
  if (is.null(image)) {
    if (length(images) > 1L) {
      log_message(
        "Multiple spatial images are available; select one with {.arg image}: {.val {images}}",
        message_type = "error"
      )
    }
    image <- images[[1L]]
  }
  if (!image %in% images) {
    log_message(
      "{.arg image} {.val {image}} is not present in {.cls Seurat}; available images: {.val {images}}",
      message_type = "error"
    )
  }
  list(image = image, images = images, image_policy = image_policy)
}

spatial_coords_raw <- function(
  srt,
  image = NULL,
  coord.cols = c("col", "row"),
  image.scale = c("lowres", "hires"),
  require_scale = FALSE,
  image_policy = "strict"
) {
  image.scale <- match.arg(image.scale)
  resolved_image <- spatial_image_resolve(
    srt = srt,
    image = image,
    image_policy = image_policy
  )
  image_policy <- resolved_image$image_policy
  selected_image <- resolved_image$image
  if (is.null(selected_image)) {
    coord.cols <- spatial_resolve_coord_cols(srt, coord.cols = coord.cols)
    coords <- spatial_metadata_coords(srt, coord.cols = coord.cols)
    cells <- rownames(coords)
    source_coord_cols <- coord.cols[1:2]
    transform <- list(
      scale = 1,
      scale_name = "identity",
      y_flip = FALSE,
      image_width = NA_real_,
      image_height = NA_real_,
      raw_x_col = coord.cols[[1L]],
      raw_y_col = coord.cols[[2L]],
      image_class = NULL,
      coordinate_contract_version = 3L
    )
  } else {
    spatial_image <- srt[[selected_image]]
    raw <- tryCatch(
      as.data.frame(SeuratObject::GetTissueCoordinates(
        spatial_image,
        scale = NULL,
        full = FALSE
      )),
      error = function(e) {
        log_message(
          paste0(
            "Unable to recover full-resolution raw coordinates from spatial image ",
            selected_image,
            ": ",
            conditionMessage(e)
          ),
          message_type = "error"
        )
      }
    )
    cell_col <- if ("cell" %in% colnames(raw)) "cell" else NULL
    cells <- if (is.null(cell_col)) {
      rownames(raw)
    } else {
      as.character(raw[[cell_col]])
    }
    if (
      is.null(cells) ||
        anyNA(cells) ||
        any(!nzchar(cells)) ||
        anyDuplicated(cells)
    ) {
      log_message(
        "Spatial image coordinates must have unique, non-missing cell or spot identifiers",
        message_type = "error"
      )
    }
    raw_names <- tolower(colnames(raw))
    has_explicit_pixels <- any(
      c("pxl_col_in_fullres", "imagecol") %in% raw_names
    ) &&
      any(c("pxl_row_in_fullres", "imagerow") %in% raw_names)
    if (isTRUE(has_explicit_pixels)) {
      x_col <- spatial_dim_pick_col(raw, c("pxl_col_in_fullres", "imagecol"))
      y_col <- spatial_dim_pick_col(raw, c("pxl_row_in_fullres", "imagerow"))
    } else if (
      inherits(spatial_image, "VisiumV2") &&
        all(c("x", "y") %in% raw_names)
    ) {
      orientation <- spatial_image_x_orientation(srt, selected_image)
      x_col <- spatial_dim_pick_col(
        raw,
        if (orientation == "horizontal") "x" else "y"
      )
      y_col <- spatial_dim_pick_col(
        raw,
        if (orientation == "horizontal") "y" else "x"
      )
    } else {
      x_col <- spatial_dim_pick_col(
        raw,
        c("x", "pxl_col_in_fullres", "imagecol")
      )
      y_col <- spatial_dim_pick_col(
        raw,
        c("y", "pxl_row_in_fullres", "imagerow")
      )
    }
    source_coord_cols <- c(x_col, y_col)
    coords <- data.frame(
      x = spatial_coordinate_numeric(raw[[x_col]]),
      y = spatial_coordinate_numeric(raw[[y_col]]),
      row.names = cells,
      stringsAsFactors = FALSE
    )
    scale_info <- spatial_image_scale_info(
      spatial_image,
      image.scale = image.scale,
      required = require_scale
    )
    image_array <- tryCatch(
      methods::slot(spatial_image, "image"),
      error = function(e) NULL
    )
    image_dims <- if (is.null(image_array)) NULL else dim(image_array)
    transform <- list(
      scale = scale_info$scale,
      scale_name = scale_info$scale_name,
      y_flip = !is.null(image_dims) && length(image_dims) >= 2L,
      image_width = if (!is.null(image_dims)) image_dims[[2L]] else NA_real_,
      image_height = if (!is.null(image_dims)) image_dims[[1L]] else NA_real_,
      raw_x_col = x_col,
      raw_y_col = y_col,
      image_class = class(spatial_image),
      coordinate_contract_version = 3L
    )
  }
  if (anyDuplicated(cells)) {
    log_message(
      "Spatial coordinates contain duplicated cell or spot identifiers",
      message_type = "error"
    )
  }
  finite <- is.finite(coords$x) & is.finite(coords$y)
  if (any(!finite)) {
    log_message(
      "Spatial coordinates contain {.val {sum(!finite)}} cell or spot coordinate{?s} with non-finite x or y values",
      message_type = "error"
    )
  }
  coords$cell_id <- rownames(coords)
  coords <- coords[, c("cell_id", "x", "y"), drop = FALSE]
  object_cells <- colnames(srt)
  unknown <- setdiff(coords$cell_id, object_cells)
  if (length(unknown) > 0L) {
    log_message(
      "Spatial image coordinates contain cell or spot identifiers absent from {.arg srt}",
      message_type = "error"
    )
  }
  keep <- object_cells[object_cells %in% coords$cell_id]
  if (length(keep) == 0L) {
    log_message(
      "Spatial coordinates do not match any cell or spot in {.arg srt}",
      message_type = "error"
    )
  }
  coords <- coords[match(keep, coords$cell_id), , drop = FALSE]
  rownames(coords) <- coords$cell_id
  coords$image <- if (is.null(selected_image)) NA_character_ else selected_image
  coords <- coords[, c("cell_id", "x", "y", "image"), drop = FALSE]
  result <- list(
    data = coords,
    transform = transform,
    source = list(
      image = selected_image,
      coord.cols = source_coord_cols,
      image_policy = image_policy,
      coordinate_space = "raw",
      image_class = transform$image_class,
      image_width = transform$image_width,
      image_height = transform$image_height,
      scale_name = transform$scale_name,
      scale_factor = transform$scale,
      coordinate_contract_version = 3L
    )
  )
  attr(result$data, "spatial_source") <- result$source
  attr(result$data, "spatial_transform") <- result$transform
  result
}

spatial_image_x_orientation <- function(object, image) {
  orientation <- object@misc$spatial_image_axes[[image]]
  if (is.null(orientation)) {
    # S4 slots are attributes; old serialized images may lack a newly defined slot.
    orientation <- attr(object[[image]], "coords_x_orientation", exact = TRUE)
    if (length(orientation) == 0L) {
      orientation <- if (length(spatial_segmentation_names(object[[image]]))) {
        "horizontal"
      } else {
        "vertical"
      }
    }
  }
  if (
    length(orientation) != 1L ||
      is.na(orientation) ||
      !orientation %in% c("horizontal", "vertical")
  ) {
    log_message(
      "Image coords_x_orientation must be horizontal or vertical",
      message_type = "error"
    )
  }
  orientation
}

spatial_coords_to_display <- function(raw, transform) {
  out <- as.data.frame(raw, stringsAsFactors = FALSE)
  if (!all(c("x", "y") %in% colnames(out))) {
    log_message(
      "{.arg raw} must contain x and y columns",
      message_type = "error"
    )
  }
  scale <- transform$scale %||% 1
  if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    log_message(
      "Display conversion requires a positive finite image scale factor",
      message_type = "error"
    )
  }
  out$x <- as.numeric(out$x) * scale
  out$y <- as.numeric(out$y) * scale
  if (isTRUE(transform$y_flip)) {
    height <- transform$image_height
    if (length(height) != 1L || !is.finite(height)) {
      log_message(
        "Display conversion requires a finite image height",
        message_type = "error"
      )
    }
    out$y <- height - out$y
  }
  out
}

spatial_analysis_coords <- function(
  srt,
  image = NULL,
  coord.cols = c("col", "row"),
  coordinate_space = c("legacy_display", "raw"),
  image.scale = c("lowres", "hires"),
  image_policy = "strict"
) {
  coordinate_space <- match.arg(coordinate_space)
  image.scale <- match.arg(image.scale)
  if (identical(coordinate_space, "legacy_display")) {
    if (identical(image.scale, "lowres")) {
      resolved_image <- spatial_image_resolve(
        srt = srt,
        image = image,
        image_policy = image_policy
      )$image
      if (!is.null(resolved_image)) {
        spatial_image <- srt[[resolved_image]]
        lowres <- spatial_image_scale_info(
          spatial_image,
          image.scale = "lowres",
          required = FALSE
        )$scale
        if (length(lowres) != 1L || !is.finite(lowres) || lowres <= 0) {
          hires <- spatial_image_scale_info(
            spatial_image,
            image.scale = "hires",
            required = FALSE
          )$scale
          if (length(hires) == 1L && is.finite(hires) && hires > 0) {
            image.scale <- "hires"
          }
        }
      }
    }
    display <- spatial_dim_coords(
      srt = srt,
      image = image,
      coord.cols = coord.cols,
      overlay_image = FALSE,
      image.scale = image.scale,
      image_policy = image_policy
    )
    coords <- as.data.frame(display$data, stringsAsFactors = FALSE)
    cells <- rownames(coords)
    if (
      is.null(cells) ||
        anyNA(cells) ||
        any(!nzchar(cells)) ||
        anyDuplicated(cells)
    ) {
      log_message(
        "Spatial display coordinates must have unique, non-missing cell or spot identifiers",
        message_type = "error"
      )
    }
    if (!all(c("x", "y") %in% colnames(coords))) {
      log_message(
        "Spatial display coordinates must contain x and y columns",
        message_type = "error"
      )
    }
    coords$x <- suppressWarnings(as.numeric(coords$x))
    coords$y <- suppressWarnings(as.numeric(coords$y))
    finite <- is.finite(coords$x) & is.finite(coords$y)
    if (any(!finite)) {
      log_message(
        "Spatial display coordinates contain {.val {sum(!finite)}} cell or spot coordinate{?s} with non-finite x or y values",
        message_type = "error"
      )
    }
    coords$cell_id <- cells
    object_cells <- colnames(srt)
    keep <- object_cells[object_cells %in% coords$cell_id]
    coords <- coords[match(keep, coords$cell_id), , drop = FALSE]
    rownames(coords) <- coords$cell_id
    coords$image <- display$source$image %||% NA_character_
    coords <- coords[, c("cell_id", "x", "y", "image"), drop = FALSE]
    result <- list(
      data = coords,
      transform = display$transform,
      source = utils::modifyList(
        display$source,
        list(coordinate_space = coordinate_space)
      )
    )
    attr(result$data, "spatial_source") <- result$source
    attr(result$data, "spatial_transform") <- result$transform
    return(result)
  }
  spatial_coords_raw(
    srt = srt,
    image = image,
    coord.cols = coord.cols,
    image.scale = image.scale,
    image_policy = image_policy
  )
}

#' @title Read spatial coordinates with an explicit coordinate contract
#' @md
#'
#' @description
#' Return raw analysis coordinates or display coordinates together with their
#' source and reversible transform. Image-backed coordinates are normalized to
#' horizontal `x` and vertical `y`. Legacy binned `VisiumV2` loaders store
#' source `imagerow`/`imagecol` values positionally as centroid `x`/`y`; SCOP
#' restores horizontal image-column and vertical image-row order. Generic FOV
#' centroid tables with explicit `x`/`y` retain their order. SCOP then applies
#' only the selected scale and display-axis flip.
#' Official VisiumV2 orientation slots are respected. Unmarked legacy segmented
#' images use horizontal x, while unmarked binned images use vertical x.
#' Custom loaders with a different convention must call
#' [SetSpatialImageAxes()] with `x_orientation = "horizontal"` once. This
#' persists the convention in the Seurat misc slot through subsetting
#' and renaming; `"vertical"` explicitly selects the historical binned
#' convention. Legacy `coords_x_orientation` image attributes are readable but
#' should be migrated with [SetSpatialImageAxes()] before subsetting.
#' Cell metadata never determines image axis order. Metadata-only coordinates
#' retain their numerical orientation in both raw and display space.
#' This function does not modify the object.
#'
#' @param object A `Seurat` object.
#' @param image Optional Seurat image name.
#' @param coord.cols Metadata columns used when no image is available.
#' @param space Coordinate space to return.
#' @param image.scale Image scale factor used only when `space = "display"`.
#'   Choose `"hires"` when the image slot contains a hires raster. Raw
#'   coordinates are always returned in full-resolution units.
#' @param image_policy Multi-image selection policy. The default requires an
#'   explicit image when more than one image is available.
#'
#' @return A plain list with `data`, `source`, and `transform` entries.
#'
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' coords_raw <- SpatialCoordinates(
#'   visium_human_pancreas_sub,
#'   image = "slice1",
#'   coord.cols = c("x", "y"),
#'   space = "raw"
#' )
#' coords_display <- SpatialCoordinates(
#'   visium_human_pancreas_sub,
#'   image = "slice1",
#'   coord.cols = c("x", "y"),
#'   space = "display",
#'   image.scale = "lowres"
#' )
#' head(coords_raw$data[, c("cell_id", "x", "y")])
#' head(coords_display$data[, c("cell_id", "x", "y")])
SpatialCoordinates <- function(
  object,
  image = NULL,
  coord.cols = c("col", "row"),
  space = c("raw", "display"),
  image_policy = "strict",
  image.scale = c("lowres", "hires")
) {
  space <- match.arg(space)
  image.scale <- match.arg(image.scale)
  image_policy <- match.arg(image_policy, "strict")
  result <- spatial_coords_raw(
    srt = object,
    image = image,
    coord.cols = coord.cols,
    image.scale = image.scale,
    require_scale = identical(space, "display"),
    image_policy = image_policy
  )
  if (identical(space, "display")) {
    result$data <- spatial_coords_to_display(result$data, result$transform)
    result$source$coordinate_space <- "display"
  }
  result
}

#' @title Persist the coordinate axis convention of a VisiumV2 image
#' @md
#' @description Record whether the centroid column named `x` represents the
#' horizontal image-column axis or the vertical image-row axis. This does not
#' move coordinates or change the raster. It replaces metadata-based guessing
#' and survives Seurat subsetting and cell renaming. Stored spatial
#' analyses must be rerun after changing the convention.
#' @param object A Seurat object.
#' @param image Image name. Required when several images are present.
#' @param x_orientation `"horizontal"` for custom images whose centroid x is
#' image-column, or `"vertical"` for Seurat Read10X_Image's positional
#' imagerow/imagecol convention.
#' @return A Seurat object with an explicit image coordinate convention.
#' @export
#' @examples
#' data(visium_human_pancreas_sub)
#' spatial <- SetSpatialImageAxes(
#'   visium_human_pancreas_sub,
#'   image = "slice1", x_orientation = "horizontal"
#' )
#' SpatialCoordinates(spatial, image = "slice1")$source$coord.cols
SetSpatialImageAxes <- function(
  object,
  image = NULL,
  x_orientation = c("horizontal", "vertical")
) {
  image <- spatial_image_resolve(object, image = image)$image
  x_orientation <- match.arg(x_orientation)
  if (is.null(image) || !inherits(object[[image]], "VisiumV2")) {
    log_message(
      "{.fn SetSpatialImageAxes} requires a VisiumV2 image",
      message_type = "error"
    )
  }
  object@misc$spatial_image_axes[[image]] <- x_orientation
  object
}

spatial_graph_weights <- function(distance, method, sigma = NULL) {
  switch(
    method,
    binary = rep(1, length(distance)),
    inverse_distance = 1 / (1 + distance),
    gaussian = {
      if (
        is.null(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0
      ) {
        log_message(
          "{.arg sigma} must be positive and finite for Gaussian weights",
          message_type = "error"
        )
      }
      exp(-(distance^2) / (2 * sigma^2))
    }
  )
}

spatial_graph_radius_top <- function(xy, radius, k, margin, kmknn_param) {
  n <- nrow(xy)
  spans <- vapply(
    seq_len(ncol(xy)),
    function(i) diff(range(xy[, i])),
    numeric(1)
  )
  expected <- n * prod(pmin(1, 2 * radius / pmax(spans, .Machine$double.xmin)))
  if (k >= n - 1L || expected < max(16L, 2L * k)) {
    return(NULL)
  }

  find_knn <- get_namespace_fun("BiocNeighbors", "findKNN")
  vptree_param <- get_namespace_fun("BiocNeighbors", "VptreeParam")
  nearest <- find_knn(xy, k = k + 1L, BNPARAM = vptree_param())
  inner <- nearest$distance[, k]
  outer <- nearest$distance[, k + 1L]
  borderline <- !is.finite(inner) |
    !is.finite(outer) |
    rowSums(abs(nearest$distance - radius) <= margin, na.rm = TRUE) > 0L |
    (inner <= radius + margin & outer - inner <= margin)
  if (sum(borderline) > n / 8) {
    return(NULL)
  }

  from <- rep(seq_len(n), each = k)
  to <- as.vector(t(nearest$index[, seq_len(k), drop = FALSE]))
  distance <- as.vector(t(nearest$distance[, seq_len(k), drop = FALSE]))
  keep <- !borderline[from] &
    is.finite(distance) &
    distance <= radius &
    from != to
  from <- from[keep]
  to <- to[keep]
  distance <- distance[keep]

  if (any(borderline)) {
    query <- which(borderline)
    find_neighbors <- get_namespace_fun("BiocNeighbors", "findNeighbors")
    exact <- find_neighbors(
      xy,
      threshold = radius,
      subset = query,
      BNPARAM = kmknn_param
    )
    from <- c(from, rep(query, lengths(exact$index)))
    to <- c(to, unlist(exact$index, use.names = FALSE))
    distance <- c(distance, unlist(exact$distance, use.names = FALSE))
  }
  list(from = from, to = to, distance = distance)
}

spatial_graph_compute <- function(
  coords,
  method = c("knn", "radius"),
  k = 6,
  radius = NULL,
  directed = FALSE,
  weight = c("binary", "inverse_distance", "gaussian"),
  sigma = NULL,
  radius_max_neighbors = NULL
) {
  method <- match.arg(method)
  weight <- match.arg(weight)
  coords <- as.data.frame(coords, stringsAsFactors = FALSE)
  if (!all(c("x", "y") %in% colnames(coords))) {
    log_message(
      "{.arg coords} must contain x and y columns",
      message_type = "error"
    )
  }
  xy <- as.matrix(coords[, c("x", "y"), drop = FALSE])
  if (nrow(xy) < 2L || any(!is.finite(xy))) {
    log_message(
      "At least two rows with finite spatial coordinates are required",
      message_type = "error"
    )
  }
  ids <- if ("cell_id" %in% colnames(coords)) {
    as.character(coords$cell_id)
  } else {
    rownames(coords)
  }
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    ids <- as.character(seq_len(nrow(coords)))
  }
  n <- nrow(xy)
  already_sorted <- FALSE
  use_cpp_knn <- identical(method, "knn") &&
    !isTRUE(getOption("scop.spatial_knn_bioc", FALSE))
  if (use_cpp_knn) {
    if (is.null(k) || length(k) != 1L) {
      log_message(
        "{.arg k} must be one positive integer",
        message_type = "error"
      )
    }
    k <- suppressWarnings(as.integer(k[[1L]]))
    if (is.na(k) || k < 1L || k >= nrow(xy)) {
      log_message(
        "{.arg k} must be between 1 and the number of nodes minus one",
        message_type = "error"
      )
    }
    id_rank <- integer(n)
    id_rank[order(ids)] <- seq_len(n)
    res_knn <- spatial_knn_2d_cpp(
      x = as.numeric(xy[, 1L]),
      y = as.numeric(xy[, 2L]),
      id_rank = id_rank,
      k = k
    )
    from <- res_knn$from
    to <- res_knn$to
    distance <- res_knn$distance
    already_sorted <- TRUE
  } else {
    check_r("BiocNeighbors", verbose = FALSE)
    kmknn_param <- get_namespace_fun("BiocNeighbors", "KmknnParam")
    scale <- if (n >= 50000L) max(abs(xy)) else Inf
    large_vptree <- scale <= 1e150 &&
      (length(unique(xy[, 1L])) > n / 8 || length(unique(xy[, 2L])) > n / 8)
    if (identical(method, "knn")) {
      if (is.null(k) || length(k) != 1L) {
        log_message(
          "{.arg k} must be one positive integer",
          message_type = "error"
        )
      }
      k <- suppressWarnings(as.integer(k[[1L]]))
      if (is.na(k) || k < 1L || k >= nrow(xy)) {
        log_message(
          "{.arg k} must be between 1 and the number of nodes minus one",
          message_type = "error"
        )
      }
      find_knn <- get_namespace_fun("BiocNeighbors", "findKNN")
      nearest <- NULL
      if (large_vptree && k <= 32L) {
        vptree_param <- get_namespace_fun("BiocNeighbors", "VptreeParam")
        nearest <- find_knn(
          xy,
          k = k + 1L,
          get.index = TRUE,
          get.distance = TRUE,
          BNPARAM = vptree_param()
        )
        outer <- nearest$distance[, k + 1L]
        inner <- nearest$distance[, k]
        safe <- is.finite(outer) &
          is.finite(inner) &
          outer - inner > 8 * .Machine$double.eps * pmax(1, outer)
        if (any(safe)) {
          nearest <- lapply(nearest, function(x) x[, seq_len(k), drop = FALSE])
          if (!all(safe)) {
            tied <- which(!safe)
            exact <- find_knn(
              xy,
              k = k,
              get.index = TRUE,
              get.distance = TRUE,
              subset = tied,
              BNPARAM = kmknn_param()
            )
            nearest$index[tied, ] <- exact$index
            nearest$distance[tied, ] <- exact$distance
          }
        } else {
          nearest <- NULL
        }
      }
      if (is.null(nearest)) {
        nearest <- find_knn(
          xy,
          k = k,
          get.index = TRUE,
          get.distance = TRUE,
          BNPARAM = kmknn_param()
        )
      }
      from <- rep(seq_len(nrow(xy)), each = k)
      to <- as.vector(t(nearest$index))
      distance <- as.vector(t(nearest$distance))
    } else {
      if (is.null(radius) || length(radius) != 1L) {
        log_message(
          "{.arg radius} must be one positive finite number",
          message_type = "error"
        )
      }
      radius <- suppressWarnings(as.numeric(radius[[1L]]))
      if (is.na(radius) || !is.finite(radius) || radius <= 0) {
        log_message(
          "{.arg radius} must be one positive finite number",
          message_type = "error"
        )
      }
      margin <- 8 * .Machine$double.eps * max(radius, scale)
      limited <- if (
        isTRUE(directed) &&
          weight == "binary" &&
          !is.null(radius_max_neighbors) &&
          radius_max_neighbors <= 32L &&
          large_vptree &&
          radius <= 1e150 &&
          margin < radius * 1e-6
      ) {
        spatial_graph_radius_top(
          xy,
          radius,
          radius_max_neighbors,
          margin,
          kmknn_param()
        )
      }
      if (!is.null(limited)) {
        from <- limited$from
        to <- limited$to
        distance <- limited$distance
      } else {
        find_neighbors <- get_namespace_fun("BiocNeighbors", "findNeighbors")
        nearest <- NULL
        if (large_vptree && radius <= 1e150 && margin < radius * 1e-6) {
          vptree_param <- get_namespace_fun("BiocNeighbors", "VptreeParam")
          nearest <- find_neighbors(
            xy,
            threshold = radius + margin,
            get.index = TRUE,
            get.distance = TRUE,
            BNPARAM = vptree_param()
          )
          distance <- unlist(nearest$distance, use.names = FALSE)
          boundary <- which(is.na(distance) | distance >= radius - margin)
          if (length(boundary)) {
            tied <- unique(
              findInterval(
                boundary - 1L,
                cumsum(lengths(nearest$index))
              ) +
                1L
            )
            if (length(tied) == n) {
              nearest <- NULL
            } else {
              exact <- find_neighbors(
                xy,
                threshold = radius,
                get.index = TRUE,
                get.distance = TRUE,
                subset = tied,
                BNPARAM = kmknn_param()
              )
              nearest$index[tied] <- exact$index
              nearest$distance[tied] <- exact$distance
              distance <- unlist(nearest$distance, use.names = FALSE)
            }
          }
        }
        if (is.null(nearest)) {
          nearest <- find_neighbors(
            xy,
            threshold = radius,
            get.index = TRUE,
            get.distance = TRUE,
            BNPARAM = kmknn_param()
          )
          distance <- unlist(nearest$distance, use.names = FALSE)
        }
        from <- rep(seq_len(nrow(xy)), lengths(nearest$index))
        to <- unlist(nearest$index, use.names = FALSE)
      }
    }
  }
  from <- as.integer(from)
  to <- as.integer(to)
  distance <- as.numeric(distance)
  valid <- from != to & is.finite(distance)
  if (!isTRUE(all(valid))) {
    from <- from[valid]
    to <- to[valid]
    distance <- distance[valid]
  }
  if (length(from) && !isTRUE(directed)) {
    collapsed <- spatial_undirected_edges_cpp(from, to, distance, n)
    if (is.null(collapsed)) {
      left <- pmin(from, to)
      right <- pmax(from, to)
      ord <- order(left, right, distance)
      keep <- ord[c(TRUE, diff(left[ord]) != 0L | diff(right[ord]) != 0L)]
      from <- left[keep]
      to <- right[keep]
      distance <- distance[keep]
    } else {
      from <- collapsed$from
      to <- collapsed$to
      distance <- collapsed$distance
    }
  } else if (length(from) && !isTRUE(already_sorted)) {
    id_rank <- integer(n)
    id_rank[order(ids)] <- seq_len(n)
    ord <- order(from, distance, id_rank[to], method = "radix")
    from <- from[ord]
    to <- to[ord]
    distance <- distance[ord]
  }
  if (
    identical(method, "radius") &&
      !is.null(radius_max_neighbors) &&
      length(from)
  ) {
    keep <- sequence(tabulate(from, nbins = n)) <= radius_max_neighbors
    from <- from[keep]
    to <- to[keep]
    distance <- distance[keep]
  }
  edges <- data.frame(
    from = from,
    to = to,
    distance = distance,
    weight = spatial_graph_weights(distance, weight, sigma = sigma),
    stringsAsFactors = FALSE
  )
  list(
    nodes = data.frame(
      node_id = seq_len(nrow(coords)),
      cell_id = ids,
      x = as.numeric(coords$x),
      y = as.numeric(coords$y),
      stringsAsFactors = FALSE
    ),
    edges = edges,
    parameters = list(
      method = method,
      k = if (identical(method, "knn")) k else NULL,
      radius = if (identical(method, "radius")) radius else NULL,
      directed = isTRUE(directed),
      weight = weight,
      sigma = sigma
    )
  )
}

spatial_segmentation_names <- function(image) {
  available <- tryCatch(SeuratObject::Boundaries(image), error = function(e) {
    character()
  })
  available[vapply(
    available,
    function(name) inherits(image[[name]], "Segmentation"),
    logical(1)
  )]
}

spatial_segmentation_name <- function(image, required = FALSE) {
  candidates <- spatial_segmentation_names(image)
  conventional <- intersect(c("segmentation", "segmentations"), candidates)
  if (length(conventional) == 1L) {
    return(conventional)
  }
  if (length(candidates) == 1L) {
    return(candidates)
  }
  if (length(candidates) > 1L) {
    log_message(
      "Multiple segmentation boundaries; select boundary explicitly",
      message_type = "error"
    )
  }
  if (isTRUE(required)) {
    log_message(
      "The selected image does not contain segmentation boundaries",
      message_type = "error"
    )
  }
  NULL
}

spatial_boundary_validate <- function(boundaries, image = NULL) {
  if (!is.data.frame(boundaries) || nrow(boundaries) == 0L) {
    log_message(
      "{.arg boundaries} must be a non-empty data frame",
      message_type = "error"
    )
  }
  pick_col <- function(candidates, required = FALSE) {
    index <- match(tolower(candidates), tolower(colnames(boundaries)))
    index <- index[!is.na(index)]
    if (length(index) == 0L) {
      if (isTRUE(required)) {
        log_message(
          "Boundary data do not contain a required column among {.val {candidates}}",
          message_type = "error"
        )
      }
      return(NULL)
    }
    colnames(boundaries)[index[[1L]]]
  }
  cell_col <- pick_col(c("cell_id", "cell", "barcode", "id"), required = TRUE)
  x_col <- pick_col(c("x", "imagecol", "pxl_col_in_fullres"), required = TRUE)
  y_col <- pick_col(c("y", "imagerow", "pxl_row_in_fullres"), required = TRUE)
  polygon_col <- pick_col(c("polygon_id", "polygon", "poly_id"))
  ring_col <- pick_col(c("ring_id", "ring", "subgroup"))
  order_col <- pick_col(c("vertex_order", "order", "index", "vertex"))
  image_col <- pick_col(c("image", "image_id", "slice"))
  out <- boundaries
  out$cell_id <- as.character(boundaries[[cell_col]])
  out$x <- spatial_coordinate_numeric(boundaries[[x_col]])
  out$y <- spatial_coordinate_numeric(boundaries[[y_col]])
  out$polygon_id <- if (is.null(polygon_col)) {
    out$cell_id
  } else {
    as.character(boundaries[[polygon_col]])
  }
  out$ring_id <- if (is.null(ring_col)) {
    "1"
  } else {
    as.character(boundaries[[ring_col]])
  }
  out$vertex_order <- if (is.null(order_col)) {
    seq_len(nrow(out))
  } else {
    suppressWarnings(as.numeric(boundaries[[order_col]]))
  }
  out$image <- if (!is.null(image_col)) {
    as.character(boundaries[[image_col]])
  } else if (is.null(image)) {
    NA_character_
  } else {
    image
  }
  valid <- !is.na(out$cell_id) &
    nzchar(out$cell_id) &
    !is.na(out$polygon_id) &
    nzchar(out$polygon_id) &
    !is.na(out$ring_id) &
    nzchar(out$ring_id) &
    is.finite(out$x) &
    is.finite(out$y) &
    is.finite(out$vertex_order)
  if (any(!valid)) {
    log_message(
      "Drop {.val {sum(!valid)}} invalid boundary vertices",
      message_type = "warning"
    )
  }
  out <- out[valid, , drop = FALSE]
  if (nrow(out) == 0L) {
    log_message(
      "No valid segmentation boundaries remain",
      message_type = "error"
    )
  }
  cell_index <- match(out$cell_id, unique(out$cell_id))
  polygon_index <- match(out$polygon_id, unique(out$polygon_id))
  ring_index <- match(out$ring_id, unique(out$ring_id))
  ring_key <- interaction(
    cell_index,
    polygon_index,
    ring_index,
    drop = TRUE,
    lex.order = TRUE
  )
  ring_index <- as.integer(ring_key)
  sorted <- order(ring_index, out$x, out$y, method = "radix")
  prev <- sorted[-length(sorted)]
  next_vertex <- sorted[-1L]
  distinct <- c(
    TRUE,
    ring_index[prev] != ring_index[next_vertex] |
      out$x[prev] != out$x[next_vertex] |
      out$y[prev] != out$y[next_vertex]
  )
  if (any(tabulate(ring_index[sorted[distinct]], nlevels(ring_key)) < 3L)) {
    log_message(
      "Each segmentation ring must contain at least three distinct vertices; cell or spot centers are not polygons",
      message_type = "error"
    )
  }
  out$.polygon_group <- interaction(
    cell_index,
    polygon_index,
    drop = TRUE,
    lex.order = TRUE
  )
  out <- out[
    order(out$.polygon_group, out$ring_id, out$vertex_order),
    ,
    drop = FALSE
  ]
  rownames(out) <- NULL
  out
}

spatial_roi_cells <- function(coords, cells = NULL, xlim = NULL, ylim = NULL) {
  keep <- if (is.null(cells)) {
    rep(TRUE, nrow(coords))
  } else {
    coords$cell_id %in% cells
  }
  for (axis in c("x", "y")) {
    limits <- if (axis == "x") xlim else ylim
    if (is.null(limits)) {
      next
    }
    if (
      !is.numeric(limits) ||
        length(limits) != 2L ||
        any(!is.finite(limits)) ||
        limits[1L] >= limits[2L]
    ) {
      log_message(
        "ROI limits must contain two finite increasing coordinates",
        message_type = "error"
      )
    }
    keep <- keep & coords[[axis]] >= limits[1L] & coords[[axis]] <= limits[2L]
  }
  if (!any(keep)) {
    log_message("No cells remain in the selected ROI", message_type = "error")
  }
  coords$cell_id[keep]
}

spatial_segmentation_table <- function(segmentation, cells) {
  segmentation <- subset(segmentation, cells = cells)
  sf_data <- if ("sf.data" %in% methods::slotNames(segmentation)) {
    methods::slot(segmentation, "sf.data")
  } else {
    NULL
  }
  if (!is.null(sf_data)) {
    pieces <- lapply(
      split(sf_data, factor(sf_data$cell, levels = unique(sf_data$cell))),
      function(dat) {
        # Seurat stores sf-derived vertices as x/y/cell, including closing points.
        # Recover closed rings before polygon rendering rather than joining them.
        ring <- integer(nrow(dat))
        start <- 1L
        current <- 1L
        for (i in seq_len(nrow(dat))) {
          ring[i] <- current
          if (
            i >= start + 3L &&
              dat$x[i] == dat$x[start] &&
              dat$y[i] == dat$y[start]
          ) {
            start <- i + 1L
            current <- current + 1L
          }
        }
        data.frame(
          cell_id = dat$cell,
          x = dat$x,
          y = dat$y,
          polygon_id = 1L,
          ring_id = ring,
          vertex_order = seq_len(nrow(dat))
        )
      }
    )
  } else {
    pieces <- lapply(methods::slot(segmentation, "polygons"), function(cell) {
      rings <- methods::slot(cell, "Polygons")
      do.call(
        rbind,
        lapply(seq_along(rings), function(k) {
          xy <- methods::slot(rings[[k]], "coords")
          data.frame(
            cell_id = methods::slot(cell, "ID"),
            x = xy[, 1L],
            y = xy[, 2L],
            polygon_id = 1L,
            ring_id = k,
            vertex_order = seq_len(nrow(xy))
          )
        })
      )
    })
  }
  do.call(rbind, unname(pieces))
}
