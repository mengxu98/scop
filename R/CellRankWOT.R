cellrank_wot_maps <- function(
  srt,
  assay,
  layer,
  time_field,
  growth_iters,
  tmap_out,
  recalculate,
  verbose,
  time = srt@meta.data[[time_field]],
  raw = FALSE,
  prefix = "tmaps",
  sparse_output = FALSE
) {
  meta <- srt@meta.data
  cells <- colnames(srt)
  if (!is.numeric(time)) {
    time <- suppressWarnings(as.numeric(as.character(time)))
  }
  days <- sort(unique(time))
  if (
    length(time) != length(cells) || any(!is.finite(time)) || length(days) < 2L
  ) {
    log_message(
      "{.arg time_field} must give at least two finite numeric time points",
      message_type = "error"
    )
  }
  if (
    length(growth_iters) != 1L ||
      !is.finite(growth_iters) ||
      growth_iters < 1L ||
      growth_iters != trunc(growth_iters)
  ) {
    log_message(
      "{.arg growth_iters} must be a positive integer",
      message_type = "error"
    )
  }
  group <- lapply(days, function(day) which(time == day))
  id <- function(day) {
    text <- as.character(day)
    if (as.numeric(text) != day) {
      text <- sprintf("%.17g", day)
    }
    if (grepl("[.eE]", text)) text else paste0(text, ".0")
  }
  paths <- NULL
  axes <- lapply(group, function(i) cells[i])
  source_axes <- target_axes <- axes
  if (!is.null(tmap_out)) {
    check_r("rhdf5", verbose = verbose)
    h5 <- function(fun) get_namespace_fun("rhdf5", fun)
    dir.create(tmap_out, showWarnings = FALSE, recursive = TRUE)
    paths <- file.path(
      tmap_out,
      paste0(
        paste0(prefix, "_"),
        vapply(head(days, -1L), id, ""),
        "_",
        vapply(utils::tail(days, -1L), id, ""),
        ".h5ad"
      )
    )
    files <- list.files(tmap_out, "[.]h5ad$", full.names = TRUE)
    files <- files[
      !dir.exists(files) & startsWith(basename(files), paste0(prefix, "_"))
    ]
    if (length(files)) {
      number <- "([+-]?(?:[0-9]+[.]?[0-9]*|[.][0-9]+)(?:[eE][+-]?[0-9]+)?)"
      endpoints <- utils::strcapture(
        paste0("^_", number, "_", number, "[.]h5ad$"),
        substring(basename(files), nchar(prefix) + 1L),
        list(from = double(), to = double()),
        perl = TRUE
      )
      for (i in seq_along(paths)) {
        hits <- which(endpoints$from == days[i] & endpoints$to == days[i + 1L])
        if (length(hits) > 1L) {
          log_message(
            "Multiple Waddington-OT cache files match {.val {days[i]}} to {.val {days[i + 1L]}}",
            message_type = "error"
          )
        }
        if (length(hits)) paths[i] <- files[hits]
      }
      if (raw && any(!is.na(endpoints$from) & !files %in% paths)) {
        log_message(
          "Waddington-OT cache contains other time pairs; use a new {.arg tmap_out} prefix",
          message_type = "error"
        )
      }
    }
  }
  if (
    !isTRUE(recalculate) &&
      length(paths) &&
      any(file.exists(paths)) &&
      !all(file.exists(paths))
  ) {
    log_message(
      "Waddington-OT cache is incomplete; use {.arg recalculate = TRUE}",
      message_type = "error"
    )
  }
  reuse <- !isTRUE(recalculate) && length(paths) && all(file.exists(paths))
  if (reuse) {
    maps <- lapply(seq_along(paths), function(i) {
      path <- paths[[i]]
      read <- h5("h5read")
      index <- function(axis) {
        key <- h5("h5readAttributes")(path, axis, native = TRUE)[[
          "_index"
        ]] %||%
          "_index"
        if (
          !is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key)
        ) {
          log_message(
            "Invalid H5AD cell index on {.val {axis}}: {.file {path}}",
            message_type = "error"
          )
        }
        as.character(read(path, paste0(axis, "/", key), native = TRUE))
      }
      x <- read(path, "X", native = TRUE)
      obs <- index("obs")
      var <- index("var")
      source <- match(axes[[i]], obs)
      target <- match(axes[[i + 1L]], var)
      if (
        !is.matrix(x) ||
          nrow(x) != length(obs) ||
          ncol(x) != length(var) ||
          length(obs) != length(source) ||
          length(var) != length(target) ||
          anyNA(source) ||
          anyNA(target)
      ) {
        log_message(
          "Waddington-OT cache does not match the current cells: {.file {path}}",
          message_type = "error"
        )
      }
      if (raw) {
        source_axes[[i]] <<- obs
        target_axes[[i + 1L]] <<- var
      }
      x[source, target, drop = FALSE]
    })
    if (raw) {
      return(list(
        maps = maps,
        group = group,
        source_axes = source_axes,
        target_axes = target_axes
      ))
    }
    return(cellrank_wot_transition_cpp(
      maps,
      group,
      length(cells),
      sparse_output
    ))
  }
  expression <- GetAssayData5(srt, assay = assay, layer = layer)
  if (!identical(colnames(expression), cells)) {
    expression <- expression[, cells, drop = FALSE]
  }
  rates <- if ("cell_growth_rate" %in% names(meta)) {
    meta[["cell_growth_rate"]]
  } else {
    rep(1, length(cells))
  }
  if (!is.numeric(rates) || any(!is.finite(rates) | rates <= 0)) {
    log_message(
      "{.field cell_growth_rate} must contain finite positive numbers",
      message_type = "error"
    )
  }
  # Only the expression block is reusable. PCA is fitted jointly for each pair.
  block <- function(ids) {
    x <- expression[, ids, drop = FALSE]
    # Transpose before expanding sparse blocks, unless most entries are stored.
    if (inherits(x, "dgCMatrix") && length(x@x) <= length(x) / 2) {
      as.matrix(Matrix::t(x))
    } else {
      t(as.matrix(x))
    }
  }
  maps <- vector("list", length(days) - 1L)
  growths <- vector("list", length(paths))
  source <- block(group[[1L]])
  for (i in seq_along(maps)) {
    a <- group[[i]]
    target <- block(group[[i + 1L]])
    dt <- days[i + 1L] - days[i]
    fit <- cellrank_wot_transport_cpp(
      cellrank_wot_cost_cpp(source, target),
      as.numeric(rates[a])^dt,
      as.integer(growth_iters)
    )
    source <- target
    maps[[i]] <- fit$plan
    if (length(paths)) {
      growths[[i]] <- fit$growth^(1 / dt)
    }
  }
  source <- target <- NULL
  transition <- if (!raw) {
    cellrank_wot_transition_cpp(maps, group, length(cells), sparse_output)
  }
  if (length(paths)) {
    for (i in seq_along(paths)) {
      tmp <- tempfile(tmpdir = tmap_out, fileext = ".h5ad")
      on.exit(unlink(tmp), add = TRUE)
      h5("h5createFile")(tmp)
      attributes <- function() {
        file <- h5("H5Fopen")(tmp, flags = "H5F_ACC_RDWR")
        on.exit(h5("H5Fclose")(file))
        add <- function(obj, type, version, extra = list()) {
          values <- c(
            list("encoding-type" = type, "encoding-version" = version),
            extra
          )
          for (nm in names(values)) {
            if (!length(values[[nm]])) {
              h5("h5createAttribute")(
                obj,
                nm,
                dims = 0L,
                storage.mode = "double"
              )
            } else {
              h5("h5writeAttribute")(
                values[[nm]],
                obj,
                nm,
                asScalar = nm != "column-order"
              )
            }
          }
        }
        add(file, "anndata", "0.1.0")
        for (gr in c("obs", "var")) {
          g <- h5("H5Gopen")(file, gr)
          tryCatch(
            add(
              g,
              "dataframe",
              "0.2.0",
              list(
                "_index" = "_index",
                "column-order" = if (gr == "obs") growth_names else character()
              )
            ),
            finally = h5("H5Gclose")(g)
          )
        }
        for (key in c(
          "X",
          "obs/_index",
          "var/_index",
          paste0("obs/", growth_names)
        )) {
          d <- h5("H5Dopen")(file, key)
          tryCatch(
            add(
              d,
              if (endsWith(key, "_index")) "string-array" else "array",
              "0.2.0"
            ),
            finally = h5("H5Dclose")(d)
          )
        }
      }
      write <- h5("h5write")
      for (gr in c("obs", "var")) {
        h5("h5createGroup")(tmp, gr)
      }
      write(maps[[i]], tmp, "X", native = TRUE)
      write(cells[group[[i]]], tmp, "obs/_index", native = TRUE)
      write(cells[group[[i + 1L]]], tmp, "var/_index", native = TRUE)
      growth <- growths[[i]]
      growth_names <- paste0("g", seq_len(ncol(growth)) - 1L)
      for (j in seq_along(growth_names)) {
        write(growth[, j], tmp, paste0("obs/", growth_names[j]), native = TRUE)
      }
      attributes()
      if (!file.rename(tmp, paths[i])) {
        log_message(
          "Could not write Waddington-OT map {.file {paths[i]}}",
          message_type = "error"
        )
      }
    }
  }
  if (raw) {
    list(
      maps = maps,
      group = group,
      source_axes = source_axes,
      target_axes = target_axes
    )
  } else {
    transition
  }
}
