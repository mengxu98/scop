#' @title RunSlingshot
#'
#' @md
#' @inheritParams CellDimPlot
#' @param dims The dimensions to use for the Slingshot algorithm.
#' Default is `NULL`, which uses first two dimensions.
#' @param start The starting group for the Slingshot algorithm.
#' @param end The ending group for the Slingshot algorithm.
#' @param prefix The prefix to add to the column names of the resulting pseudotime variable.
#' @param reverse Whether to reverse the pseudotime variable.
#' @param align_start Whether to align the starting pseudotime values at the maximum pseudotime.
#' @param show_plot Whether to show the dimensionality plot.
#' @param lineage_palette The color palette to use for the lineages in the plot.
#' @param ... Arguments passed to other functions.
#' @seealso [CellDimPlot], [RunDynamicFeatures], [RunDynamicEnrichment]
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub, nonlinear_reduction_dims = c(2, 3))
#' pancreas_sub <- RunSlingshot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "UMAP"
#' )
#' pancreas_sub <- RunSlingshot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "PCA"
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "UMAP",
#'   lineages = paste0("Lineage", 1:2),
#'   lineages_span = 0.1
#' )
#'
#' # 3D lineage
#' pancreas_sub <- RunSlingshot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "StandardpcaUMAP3D"
#' )
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "SubCellType",
#'   reduction = "UMAP",
#'   lineages = paste0("Lineage", 1:2),
#'   lineages_span = 0.1,
#'   lineages_trim = c(0.05, 0.95)
#' )
RunSlingshot <- function(
  object,
  group.by,
  reduction = NULL,
  dims = NULL,
  start = NULL,
  end = NULL,
  prefix = NULL,
  reverse = FALSE,
  align_start = FALSE,
  show_plot = TRUE,
  lineage_palette = "Chinese",
  seed = 11,
  verbose = TRUE,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  check_r("slingshot", verbose = FALSE)
  if (missing(group.by)) {
    log_message(
      "{.arg group.by} must be provided",
      message_type = "error"
    )
  }
  if (is.null(reduction)) {
    reduction <- DefaultReduction(srt)
  } else {
    reduction <- DefaultReduction(srt, pattern = reduction)
  }
  if (is.null(prefix)) {
    prefix <- ""
  } else {
    prefix <- paste0(prefix, "_")
  }

  group_vals <- srt[[group.by, drop = TRUE]]
  group_tab <- table(group_vals)
  if (length(group_tab) > 0L && min(group_tab) < 2L) {
    celltypes <- names(which(group_tab < 2L))
    log_message(
      "{.val {celltypes}} have less than 2 cells. Removed them",
      message_type = "warning",
      verbose = verbose
    )
    keep_types <- setdiff(names(group_tab), celltypes)
    srt <- srt[, which(as.character(group_vals) %in% keep_types)]
    group_vals <- srt[[group.by, drop = TRUE]]
  }

  keep_cells <- !is.na(group_vals)
  if (is.null(dims)) {
    dims <- 1:2
  }

  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  set.seed(seed)
  emb_raw <- srt[[reduction]]@cell.embeddings
  embedding <- if (all(keep_cells)) {
    emb_raw[, dims, drop = FALSE]
  } else {
    emb_raw[keep_cells, dims, drop = FALSE]
  }
  if (!is.double(embedding)) {
    storage.mode(embedding) <- "double"
  }
  cluster_labels <- as.character(group_vals[keep_cells])
  run <- get_namespace_fun("slingshot", "slingshot")
  can_accelerate <- ncol(embedding) >= 2L &&
    ncol(embedding) <= 32L &&
    (nrow(embedding) >= 3000L ||
      (ncol(embedding) >= 3L && nrow(embedding) >= 1000L)) &&
    identical(as.character(utils::packageVersion("princurve")), "2.1.6")
  if (can_accelerate) {
    run <- slingshot_build_accelerated_runner(run)
  }
  sl <- run(
    data = embedding,
    clusterLabels = cluster_labels,
    start.clus = start,
    end.clus = end,
    ...
  )
  rm(run, emb_raw, embedding, cluster_labels)

  srt@tools[[paste("Slingshot", group.by, reduction, sep = "_")]] <- sl
  df <- as.data.frame(slingshot::slingPseudotime(sl))
  colnames(df) <- paste0(prefix, colnames(df))
  lineages <- colnames(df)
  if (isTRUE(reverse)) {
    if (isTRUE(align_start)) {
      df[] <- lapply(df, function(x) {
        if (all(is.na(x))) x else max(x, na.rm = TRUE) - x
      })
    } else {
      df <- max(df, na.rm = TRUE) - df
    }
  }
  df[[paste0(prefix, "BranchID")]] <- slingshot::slingBranchID(sl)
  srt <- Seurat::AddMetaData(srt, metadata = df)

  if (isTRUE(show_plot)) {
    tryCatch(
      {
        if (
          ncol(srt[[reduction]]@cell.embeddings) == 2 ||
            ncol(srt[[reduction]]@cell.embeddings) > 3
        ) {
          p <- CellDimPlot(
            srt,
            group.by = group.by,
            reduction = reduction,
            dims = c(1, 2),
            lineages = lineages,
            lineages_palette = lineage_palette
          )
          print(p)
        } else if (ncol(srt[[reduction]]@cell.embeddings) == 3) {
          p <- CellDimPlot3D(
            srt,
            group.by = group.by,
            reduction = reduction,
            lineages = lineages,
            lineages_palette = lineage_palette
          )
          print(p)
        }
      },
      error = function(e) {
        log_message(
          paste0(
            "Slingshot results were saved, but the lineage plot failed: ",
            conditionMessage(e),
            ". Use show_plot = FALSE and CellDimPlot() to plot later."
          ),
          message_type = "warning",
          verbose = verbose
        )
      }
    )
  }
  return(srt)
}

select_cells <- function(obj, celltypes, group.by) {
  metadata <- obj@meta.data
  rownames(metadata)[metadata[[group.by]] %in% celltypes]
}

slingshot_make_projector <- function(project) {
  function(x, s, stretch = 2) {
    if (is.matrix(x) && is.double(x) && is.matrix(s) && is.double(s)) {
      result <- slingshot_project_cpp(x, s, stretch)
      if (!is.null(result)) return(result)
    }
    project(x, s, stretch)
  }
}

slingshot_build_accelerated_runner <- function(run) {
  fast <- methods::slot(
    methods::selectMethod(run, c("matrix", "character")),
    ".Data"
  )
  curves <- methods::slot(
    methods::selectMethod(
      get_namespace_fun("slingshot", "getCurves"),
      "PseudotimeOrdering"
    ),
    ".Data"
  )
  original <- environment(fast)
  if (
    !identical(original, getNamespace("slingshot")) ||
      !identical(environment(curves), original)
  ) {
    return(run)
  }
  scoped <- new.env(parent = original)
  bind_method <- function(method) {
    method_body <- body(method)
    if (!is.call(method_body) || length(method_body) < 2L) {
      return(NULL)
    }
    local <- method_body[[2L]]
    if (
      !is.call(local) ||
        length(local) != 3L ||
        !identical(local[[1L]], quote(`<-`)) ||
        !identical(local[[2L]], quote(.local))
    ) {
      return(NULL)
    }
    fn <- local[[3L]]
    if (
      !is.function(fn) &&
        !(is.call(fn) && identical(fn[[1L]], quote(`function`)))
    ) {
      return(NULL)
    }
    eval(parse(text = deparse(fn, width.cutoff = 300L)), envir = scoped)
  }
  curver <- bind_method(curves)
  fitted <- bind_method(fast)
  scoped$project_to_curve <- slingshot_make_projector(
    get_namespace_fun("princurve", "project_to_curve")
  )
  for (name in c(".avg_curves", ".shrink_to_avg")) {
    if (!exists(name, envir = original, inherits = FALSE)) {
      return(run)
    }
    helper <- get_namespace_fun("slingshot", name)
    scoped[[name]] <- eval(
      call("function", formals(helper), body(helper)),
      envir = scoped
    )
  }
  if (is.function(fitted) && is.function(curver)) {
    scoped$getCurves <- curver
    scoped$smooth.spline <- slingshot_fast_spline()
    return(fitted)
  }
  run
}

slingshot_fast_spline <- function() {
  f <- stats::smooth.spline
  b <- body(f)
  old <- quote({
    ox <- match(xx, xxs[nd])
    tapply1 <- function(X, INDEX, FUN = NULL, ..., simplify = TRUE) {
      sapply(
        X = unname(split(X, INDEX)),
        FUN = FUN,
        ...,
        simplify = simplify,
        USE.NAMES = FALSE
      )
    }
    tmp <- matrix(
      unlist(
        tapply1(
          seq_len(n),
          ox,
          if (length(w) == 1L) {
            function(i) c(length(i), sum(y[i]), sum(y[i]^2))
          } else {
            function(i) c(sum(w[i]), sum(w[i] * y[i]), sum(w[i] * y[i]^2))
          }
        ),
        use.names = FALSE
      ),
      ncol = 3,
      byrow = TRUE
    )
  })
  stmts <- as.list(b)[-1L]
  i <- which(vapply(
    stmts,
    function(expr) {
      is.call(expr) &&
        length(expr) == 4L &&
        identical(expr[[1L]], quote(`if`)) &&
        identical(expr[[2L]], quote(nx == n)) &&
        identical(expr[[4L]], old, ignore.srcref = TRUE)
    },
    logical(1)
  ))
  if (length(i) != 1L) {
    return(f)
  }
  idx <- i + 1L

  # Cache (x, tol) sorting/binning metadata across repeated PCs sharing identical pseudotime.
  i_xx <- which(vapply(
    stmts,
    function(expr) {
      identical(
        expr,
        quote(xx <- round((x - mean(x)) / tol)),
        ignore.srcref = TRUE
      )
    },
    logical(1)
  ))
  can_cache <- length(i_xx) == 1L &&
    (i_xx + 7L == i) &&
    identical(
      stmts[[i_xx + 1L]],
      quote(uns.x <- is.unsorted(x)),
      ignore.srcref = TRUE
    ) &&
    identical(
      stmts[[i_xx + 2L]],
      quote(iOx <- if (uns.x) sort.list(x) else TRUE),
      ignore.srcref = TRUE
    ) &&
    identical(
      stmts[[i_xx + 3L]],
      quote(xxs <- xx[iOx]),
      ignore.srcref = TRUE
    ) &&
    identical(
      stmts[[i_xx + 4L]],
      quote(nd <- c(TRUE, xxs[-n] < xxs[-1L])),
      ignore.srcref = TRUE
    ) &&
    identical(
      stmts[[i_xx + 5L]],
      quote(nx <- length(ux <- x[iOx][nd])),
      ignore.srcref = TRUE
    )

  if (can_cache) {
    x_cache <- new.env(parent = emptyenv())
    x_cache$x <- NULL
    x_cache$tol <- NULL
    b[[i_xx + 1L]] <- quote({
      .cache_hit <- !is.null(.x_cache$x) &&
        identical(tol, .x_cache$tol) &&
        identical(x, .x_cache$x)
      if (.cache_hit) {
        uns.x <- .x_cache$uns.x
        iOx <- .x_cache$iOx
        ux <- .x_cache$ux
        nx <- .x_cache$nx
        xx <- NULL
        xxs <- NULL
        nd <- NULL
      } else {
        xx <- round((x - mean(x)) / tol)
        uns.x <- is.unsorted(x)
        iOx <- if (uns.x) sort.list(x) else TRUE
        xxs <- xx[iOx]
        nd <- c(TRUE, xxs[-n] < xxs[-1L])
        nx <- length(ux <- x[iOx][nd])
        if (nx > 3L) {
          .x_cache$x <- x
          .x_cache$tol <- tol
          .x_cache$uns.x <- uns.x
          .x_cache$iOx <- iOx
          .x_cache$ux <- ux
          .x_cache$nx <- nx
          .x_cache$ox <- if (nx == n) NULL else match(xx, xxs[nd])
        }
      }
    })
    for (k in seq.int(i_xx + 2L, i_xx + 6L)) {
      b[[k]] <- quote(invisible(NULL))
    }
    b[[idx]][[4L]] <- quote({
      ox <- .x_cache$ox
      tmp <- slingshot_spline_bins_cpp(y, w, ox, nx)
      if (is.null(tmp)) {
        tapply1 <- function(X, INDEX, FUN = NULL, ..., simplify = TRUE) {
          sapply(
            X = unname(split(X, INDEX)),
            FUN = FUN,
            ...,
            simplify = simplify,
            USE.NAMES = FALSE
          )
        }
        tmp <- matrix(
          unlist(
            tapply1(
              seq_len(n),
              ox,
              if (length(w) == 1L) {
                function(i) c(length(i), sum(y[i]), sum(y[i]^2))
              } else {
                function(i) c(sum(w[i]), sum(w[i] * y[i]), sum(w[i] * y[i]^2))
              }
            ),
            use.names = FALSE
          ),
          ncol = 3,
          byrow = TRUE
        )
      }
    })
    env <- new.env(parent = environment(f))
    env$slingshot_spline_bins_cpp <- slingshot_spline_bins_cpp
    env$.x_cache <- x_cache
    environment(f) <- env
    body(f) <- b
    return(f)
  }

  old[[4L]] <- substitute(
    {
      tmp <- slingshot_spline_bins_cpp(y, w, ox, nx)
      if (is.null(tmp)) FALLBACK
    },
    list(FALLBACK = old[[4L]])
  )
  b[[idx]][[4L]] <- old
  env <- new.env(parent = environment(f))
  env$slingshot_spline_bins_cpp <- slingshot_spline_bins_cpp
  environment(f) <- env
  body(f) <- b
  f
}
