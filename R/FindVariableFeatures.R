variable_feature_columns <- function(feature_metadata) {
  unique(c(
    intersect(
      c("var.features", "var.features.rank"),
      colnames(feature_metadata)
    ),
    grep("^vf_", colnames(feature_metadata), value = TRUE)
  ))
}

vst_feature_order <- function(scores) {
  idx <- order(scores, decreasing = TRUE)
  if (length(idx) < 2L) {
    return(idx)
  }
  sorted <- scores[idx]
  previous <- sorted[-length(sorted)]
  delta <- -diff(sorted)
  tied <- is.finite(delta) & delta <= 8 * .Machine$double.eps * abs(previous)
  if (!any(tied)) {
    return(idx)
  }
  group <- cumsum(c(TRUE, !tied))
  idx[order(group, idx, method = "radix")]
}

variable_features_vst_sparse <- function(
  data,
  nselect = 2000L,
  span = 0.3,
  clip = NULL,
  verbose = TRUE,
  ...
) {
  nfeatures <- nrow(data)
  n_cells <- ncol(data)
  mv <- sparse_row_mean_var(
    p = data@p,
    i = data@i,
    x = data@x,
    nrow = nfeatures,
    ncol = n_cells
  )
  mu <- mv$mean
  variance <- mv$variance
  nnz_per_row <- mv$nnz

  var_expected <- numeric(nfeatures)
  not.const <- variance > 0
  log_mean_nc <- log10(mu[not.const])
  log_var_nc <- log10(variance[not.const])
  if (length(log_mean_nc) > 0L) {
    simple_loess <- utils::getFromNamespace("simpleLoess", "stats")
    fit_result <- simple_loess(
      y = log_var_nc,
      x = matrix(log_mean_nc, ncol = 1),
      weights = rep.int(1, length(log_mean_nc)),
      span = span,
      degree = 2L,
      parametric = FALSE,
      drop.square = FALSE,
      normalize = FALSE,
      statistics = "approximate",
      surface = "interpolate",
      cell = 0.2,
      iterations = 1L,
      iterTrace = FALSE,
      trace.hat = "approximate"
    )
    var_expected[not.const] <- 10^fit_result$fitted
  }
  sd_vec <- sqrt(var_expected)
  vmax <- if (is.null(clip)) sqrt(n_cells) else clip
  var_std <- sparse_row_var_std(
    p = data@p,
    i = data@i,
    x = data@x,
    nrow = nfeatures,
    ncol = n_cells,
    mu = mu,
    sd = sd_vec,
    vmax = vmax,
    nnzPerRow = nnz_per_row
  )

  hvf.info <- SeuratObject::EmptyDF(n = nfeatures)
  hvf.info$mean <- mu
  hvf.info$variance <- variance
  hvf.info$variance.expected <- var_expected
  hvf.info$variance.standardized <- var_std
  hvf.info$variable <- FALSE
  hvf.info$rank <- NA
  vf <- head(vst_feature_order(var_std), n = nselect)
  hvf.info$variable[vf] <- TRUE
  hvf.info$rank[vf] <- seq_along(vf)
  hvf.info
}

variable_features_vst_streaming <- function(
  data,
  nselect = 2000L,
  span = 0.3,
  clip = NULL,
  chunk_size = 20000L,
  cores = NULL,
  use_cached_stats = TRUE,
  verbose = TRUE
) {
  nfeatures <- nrow(data)
  n_cells <- ncol(data)
  if (nfeatures < 1L || n_cells < 2L) {
    log_message(
      "variable_features_vst_streaming requires at least 1 feature and 2 cells.",
      message_type = "error"
    )
  }
  n_threads <- normalize_thread_count(cores)

  if (inherits(data, "DiskMatrix")) {
    p1 <- thismatrix::disk_vst_pass1(
      data,
      use_cached_stats = isTRUE(use_cached_stats),
      cores = n_threads
    )
    mu <- as.numeric(p1$mean)
    m2 <- as.numeric(p1$m2)
    nnz_tot <- as.numeric(p1$nnz)
    variance <- if (n_cells > 1L) {
      pmax(m2 / (as.double(n_cells) - 1.0), 0.0)
    } else {
      rep(NaN, nfeatures)
    }

    var_expected <- numeric(nfeatures)
    not.const <- variance > 0 & is.finite(variance) & mu > 0
    log_mean_nc <- log10(mu[not.const])
    log_var_nc <- log10(variance[not.const])
    if (length(log_mean_nc) > 0L) {
      simple_loess <- utils::getFromNamespace("simpleLoess", "stats")
      fit_result <- simple_loess(
        y = log_var_nc,
        x = matrix(log_mean_nc, ncol = 1),
        weights = rep.int(1, length(log_mean_nc)),
        span = span,
        degree = 2L,
        parametric = FALSE,
        drop.square = FALSE,
        normalize = FALSE,
        statistics = "approximate",
        surface = "interpolate",
        cell = 0.2,
        iterations = 1L,
        iterTrace = FALSE,
        trace.hat = "approximate"
      )
      var_expected[not.const] <- 10^fit_result$fitted
    }
    sd_vec <- sqrt(var_expected)
    vmax <- if (is.null(clip)) sqrt(as.double(n_cells)) else as.double(clip)

    sumsq_tot <- thismatrix::disk_vst_pass2(
      data,
      mu = mu,
      sd = sd_vec,
      vmax = vmax,
      cores = n_threads
    )
    var_std <- numeric(nfeatures)
    pos_sd <- sd_vec > 0 & is.finite(sd_vec)
    if (any(pos_sd)) {
      n_zero <- as.double(n_cells) - as.double(nnz_tot[pos_sd])
      zero_val <- -mu[pos_sd] / sd_vec[pos_sd]
      var_std[pos_sd] <- (sumsq_tot[pos_sd] + zero_val * zero_val * n_zero) /
        (as.double(n_cells) - 1.0)
    }

    hvf.info <- SeuratObject::EmptyDF(n = nfeatures)
    hvf.info$mean <- mu
    hvf.info$variance <- variance
    hvf.info$variance.expected <- var_expected
    hvf.info$variance.standardized <- var_std
    hvf.info$variable <- FALSE
    hvf.info$rank <- NA
    vf <- head(vst_feature_order(var_std), n = nselect)
    hvf.info$variable[vf] <- TRUE
    hvf.info$rank[vf] <- seq_along(vf)
    return(hvf.info)
  }

  if (
    !is.numeric(chunk_size) ||
      length(chunk_size) != 1L ||
      !is.finite(chunk_size) ||
      chunk_size < 1
  ) {
    log_message(
      "chunk_size must be a positive integer.",
      message_type = "error"
    )
  }
  max_chunk <- max(1, floor(.Machine$integer.max / as.double(nfeatures)))
  chunk_size <- as.integer(max(1L, min(floor(chunk_size), n_cells, max_chunk)))

  # Pass 1: exact cancellation-free Chan parallel variance merge over column chunks
  mu <- numeric(nfeatures)
  m2 <- numeric(nfeatures)
  nnz_tot <- integer(nfeatures)
  n_tot <- 0
  starts <- seq.int(1L, n_cells, by = chunk_size)
  for (s in starts) {
    e <- min(n_cells, s + chunk_size - 1L)
    sub <- iterable_chunk_to_csc(data, s, e)
    n_b <- as.double(sub$ncol)
    mom <- sparse_chunk_moments_cpp(sub$i, sub$x, nfeatures, sub$ncol)
    if (n_tot == 0) {
      mu <- mom$mean
      m2 <- mom$m2
      nnz_tot <- mom$nnz
      n_tot <- n_b
    } else {
      delta <- mom$mean - mu
      n_new <- n_tot + n_b
      scale_b <- n_b / n_new
      mu <- mu + delta * scale_b
      m2 <- m2 + mom$m2 + delta * delta * (n_tot * scale_b)
      nnz_tot <- nnz_tot + mom$nnz
      n_tot <- n_new
    }
  }
  variance <- if (n_cells > 1L) {
    pmax(m2 / (as.double(n_cells) - 1.0), 0.0)
  } else {
    rep(NaN, nfeatures)
  }

  var_expected <- numeric(nfeatures)
  not.const <- variance > 0 & is.finite(variance) & mu > 0
  log_mean_nc <- log10(mu[not.const])
  log_var_nc <- log10(variance[not.const])
  if (length(log_mean_nc) > 0L) {
    simple_loess <- utils::getFromNamespace("simpleLoess", "stats")
    fit_result <- simple_loess(
      y = log_var_nc,
      x = matrix(log_mean_nc, ncol = 1),
      weights = rep.int(1, length(log_mean_nc)),
      span = span,
      degree = 2L,
      parametric = FALSE,
      drop.square = FALSE,
      normalize = FALSE,
      statistics = "approximate",
      surface = "interpolate",
      cell = 0.2,
      iterations = 1L,
      iterTrace = FALSE,
      trace.hat = "approximate"
    )
    var_expected[not.const] <- 10^fit_result$fitted
  }
  sd_vec <- sqrt(var_expected)
  vmax <- if (is.null(clip)) sqrt(as.double(n_cells)) else as.double(clip)

  # Pass 2: exact clipped standardized variance accumulation across chunks
  sumsq_tot <- numeric(nfeatures)
  for (s in starts) {
    e <- min(n_cells, s + chunk_size - 1L)
    sub <- iterable_chunk_to_csc(data, s, e)
    sumsq_tot <- sumsq_tot +
      sparse_chunk_var_std_sumsq_cpp(
        sub$i,
        sub$x,
        nfeatures,
        mu,
        sd_vec,
        vmax
      )
  }
  var_std <- numeric(nfeatures)
  pos_sd <- sd_vec > 0 & is.finite(sd_vec)
  if (any(pos_sd)) {
    n_zero <- as.double(n_cells) - as.double(nnz_tot[pos_sd])
    zero_val <- -mu[pos_sd] / sd_vec[pos_sd]
    var_std[pos_sd] <- (sumsq_tot[pos_sd] + zero_val * zero_val * n_zero) /
      (as.double(n_cells) - 1.0)
  }

  hvf.info <- SeuratObject::EmptyDF(n = nfeatures)
  hvf.info$mean <- mu
  hvf.info$variance <- variance
  hvf.info$variance.expected <- var_expected
  hvf.info$variance.standardized <- var_std
  hvf.info$variable <- FALSE
  hvf.info$rank <- NA
  vf <- head(vst_feature_order(var_std), n = nselect)
  hvf.info$variable[vf] <- TRUE
  hvf.info$rank[vf] <- seq_along(vf)
  hvf.info
}

#' @export
FindVariableFeatures.StdAssay <- function(
  object,
  method = NULL,
  nfeatures = 2000L,
  layer = NULL,
  span = 0.3,
  clip = NULL,
  key = NULL,
  verbose = TRUE,
  selection.method = "vst",
  ...
) {
  if (identical(selection.method, "peaks")) {
    if (missing(nfeatures)) {
      nfeatures <- 20000L
    }
    SeuratObject::VariableFeatures(object) <- peak_features(
      GetAssayData5(object, layer = "counts"),
      nfeatures
    )
    return(object)
  }
  if (inherits(object, "StdAssay")) {
    selected_layers <- SeuratObject::Layers(
      object,
      search = layer %||% "counts"
    )
    layer_objs <- methods::slot(object, "layers")[selected_layers]
    native <- vapply(
      layer_objs,
      inherits,
      logical(1),
      what = c("matrix", "sparseMatrix", "DiskMatrix")
    )
    if (any(!native) || !is.null(method)) {
      return(invoke_fun(
        "FindVariableFeatures.StdAssay",
        c(
          list(
            object = object,
            method = method,
            nfeatures = nfeatures,
            layer = layer,
            span = span,
            clip = clip,
            key = key,
            verbose = verbose,
            selection.method = selection.method
          ),
          list(...)
        ),
        .env = asNamespace("Seurat")
      ))
    }
  }
  if (!identical(selection.method, "vst")) {
    log_message(
      "FindVariableFeatures.StdAssay supports selection.method = 'vst'.",
      message_type = "error"
    )
  }
  if (inherits(object, "Assay") && !inherits(object, "StdAssay")) {
    data <- methods::slot(object, "counts")
    if (!inherits(data, "dgCMatrix")) {
      data <- tryCatch(
        methods::as(data, "dgCMatrix"),
        error = function(e) NULL
      )
      if (is.null(data)) {
        log_message(
          "FindVariableFeatures.StdAssay requires counts convertible to dgCMatrix.",
          message_type = "error"
        )
      }
    }
    hvf.info <- variable_features_vst_sparse(
      data,
      nselect = nfeatures,
      span = span,
      clip = clip,
      verbose = verbose
    )
    colnames(hvf.info) <- paste("vf_vst_counts", colnames(hvf.info), sep = "_")
    rownames(hvf.info) <- rownames(object)
    meta_features <- methods::slot(object, "meta.features")
    meta_features <- meta_features[,
      setdiff(
        colnames(meta_features),
        c("var.features", "var.features.rank", names(hvf.info))
      ),
      drop = FALSE
    ]
    methods::slot(object, "meta.features") <- cbind(meta_features, hvf.info)
    SeuratObject::VariableFeatures(object) <- rownames(hvf.info)[
      order(hvf.info$vf_vst_counts_rank, na.last = NA)
    ]
    return(object)
  }
  layer_query <- layer %||% "counts"
  if (
    !inherits(object, "Assay5") ||
      length(SeuratObject::Layers(object, search = layer_query)) == 0L
  ) {
    log_message(
      "FindVariableFeatures.StdAssay requires an Assay5 object with a counts layer.",
      message_type = "error"
    )
  }
  counts_layers <- SeuratObject::Layers(object, search = layer_query)
  if (length(counts_layers) == 0L) {
    log_message(
      "FindVariableFeatures.StdAssay requires an Assay5 object with a counts layer.",
      message_type = "error"
    )
  }
  layers <- methods::slot(object, "layers")
  if (length(counts_layers) == 1L) {
    data <- layers[[counts_layers]]
    if (inherits(data, "DiskMatrix")) {
      dots_l <- list(...)
      vst_chunk <- dots_l[["chunk_size"]] %||% 20000L
      hvf.info <- variable_features_vst_streaming(
        data,
        nselect = nfeatures,
        span = span,
        clip = clip,
        chunk_size = vst_chunk,
        cores = dots_l[["cores"]],
        use_cached_stats = dots_l[["use_cached_stats"]] %||% TRUE,
        verbose = verbose
      )
    } else {
      if (!inherits(data, "dgCMatrix")) {
        data <- tryCatch(
          methods::as(data, "dgCMatrix"),
          error = function(e) NULL
        )
        if (is.null(data)) {
          log_message(
            "FindVariableFeatures.StdAssay requires counts convertible to dgCMatrix.",
            message_type = "error"
          )
        }
      }
      hvf.info <- variable_features_vst_sparse(
        data,
        nselect = nfeatures,
        span = span,
        clip = clip,
        verbose = verbose
      )
    }
  } else {
    data_layers <- lapply(layers[counts_layers], function(data) {
      if (inherits(data, c("dgCMatrix", "DiskMatrix"))) {
        return(data)
      }
      out <- tryCatch(
        methods::as(data, "dgCMatrix"),
        error = function(e) NULL
      )
      if (is.null(out)) {
        log_message(
          "FindVariableFeatures.StdAssay requires counts convertible to dgCMatrix.",
          message_type = "error"
        )
      }
      out
    })
    feature_table <- methods::slot(object, "features")
    gene_names <- rownames(feature_table)
    layer_hvf <- vector("list", length(counts_layers))
    for (li in seq_along(counts_layers)) {
      lname <- counts_layers[[li]]
      ldata <- data_layers[[li]]
      hvf_layer <- if (inherits(ldata, "DiskMatrix")) {
        dots_l <- list(...)
        vst_chunk <- dots_l[["chunk_size"]] %||% 20000L
        variable_features_vst_streaming(
          ldata,
          nselect = nfeatures,
          span = span,
          clip = clip,
          chunk_size = vst_chunk,
          cores = dots_l[["cores"]],
          use_cached_stats = dots_l[["use_cached_stats"]] %||% TRUE,
          verbose = verbose
        )
      } else {
        variable_features_vst_sparse(
          ldata,
          nselect = nfeatures,
          span = span,
          clip = clip,
          verbose = verbose
        )
      }
      layer_features <- feature_table[, lname]
      if (is.null(layer_features)) {
        layer_features <- gene_names
      } else if (is.logical(layer_features)) {
        layer_features <- gene_names[layer_features]
      }
      rownames(hvf_layer) <- layer_features
      hvf_layer <- hvf_layer[match(gene_names, layer_features), , drop = FALSE]
      rownames(hvf_layer) <- gene_names
      colnames(hvf_layer) <- paste(
        "vf_vst",
        lname,
        colnames(hvf_layer),
        sep = "_"
      )
      layer_hvf[[li]] <- hvf_layer
    }
    object[["var.features"]] <- NULL
    object[["var.features.rank"]] <- NULL
    meta_data <- methods::slot(object, "meta.data")
    new_cols <- unlist(lapply(layer_hvf, colnames), use.names = FALSE)
    hvf_columns <- do.call(c, lapply(layer_hvf, as.list))
    names(hvf_columns) <- new_cols
    meta_data <- meta_data[,
      setdiff(colnames(meta_data), new_cols),
      drop = FALSE
    ]
    meta_data[new_cols] <- hvf_columns
    methods::slot(object, "meta.data") <- meta_data
    consensus_features <- SeuratObject::VariableFeatures(
      object,
      nfeatures = nfeatures,
      method = "vst"
    )
    SeuratObject::VariableFeatures(object) <- consensus_features
    return(object)
  }
  colnames(hvf.info) <- paste(
    "vf_vst",
    counts_layers[[1L]],
    colnames(hvf.info),
    sep = "_"
  )
  rownames(hvf.info) <- SeuratObject::Features(
    object,
    layer = counts_layers[[1L]]
  )
  object[["var.features"]] <- NULL
  object[["var.features.rank"]] <- NULL
  object[[names(hvf.info)]] <- NULL
  object[[names(hvf.info)]] <- hvf.info
  SeuratObject::VariableFeatures(object) <- rownames(hvf.info)[
    order(
      hvf.info[[paste0("vf_vst_", counts_layers[[1L]], "_rank")]],
      na.last = NA
    )
  ]
  object
}

sct_mvp_info <- function(
  data_mat,
  selection.method,
  mean.function,
  dispersion.function,
  num.bin,
  binning.method,
  nfeatures,
  mean.cutoff,
  dispersion.cutoff,
  verbose
) {
  if (
    inherits(data_mat, "DiskMatrix") &&
      is.null(mean.function) &&
      is.null(dispersion.function)
  ) {
    nc_dm <- ncol(data_mat)
    nr_dm <- nrow(data_mat)
    if (identical(data_mat@transform, "log1p_norm")) {
      dm_rc <- data_mat
      dm_rc@transform <- "rc_norm"
      p1 <- thismatrix::disk_vst_pass1(dm_rc, use_cached_stats = FALSE)
      exp_mean <- p1$mean
      exp_var <- if (nc_dm > 1L) p1$m2 / (nc_dm - 1) else rep(NA_real_, nr_dm)
    } else {
      sum_e <- numeric(nr_dm)
      sumsq_e <- numeric(nr_dm)
      step <- 4096L
      if (nc_dm > 0L) {
        for (s in seq.int(1L, nc_dm, by = step)) {
          e <- min(nc_dm, s + step - 1L)
          sub <- methods::as(data_mat[, s:e, drop = FALSE], "dgCMatrix")
          if (length(sub@x) > 0L) {
            sub@x <- expm1(sub@x)
            sum_e <- sum_e + Matrix::rowSums(sub)
            sub@x <- sub@x * sub@x
            sumsq_e <- sumsq_e + Matrix::rowSums(sub)
          }
        }
      }
      exp_mean <- if (nc_dm > 0L) sum_e / nc_dm else numeric(nr_dm)
      exp_var <- if (nc_dm > 1L) {
        pmax(0, (sumsq_e - nc_dm * exp_mean * exp_mean) / (nc_dm - 1))
      } else {
        rep(NA_real_, nr_dm)
      }
    }
    feature.mean <- log1p(exp_mean)
    feature.dispersion <- suppressWarnings(log(exp_var / exp_mean))
    feature.dispersion[!is.finite(feature.dispersion)] <- 0
  } else {
    mean_fun <- mean.function %||%
      utils::getFromNamespace("FastExpMean", "Seurat")
    disp_fun <- dispersion.function %||%
      utils::getFromNamespace("FastLogVMR", "Seurat")
    feature.mean <- mean_fun(data_mat, verbose)
    feature.dispersion <- disp_fun(data_mat, verbose)
  }
  names(feature.mean) <- names(feature.dispersion) <- rownames(data_mat)
  feature.dispersion[is.na(feature.dispersion)] <- 0
  feature.mean[is.na(feature.mean)] <- 0
  data.x.breaks <- switch(
    EXPR = binning.method,
    equal_width = num.bin,
    equal_frequency = c(
      -1,
      stats::quantile(
        x = feature.mean[feature.mean > 0],
        probs = seq.int(from = 0, to = 1, length.out = num.bin)
      )
    ),
    log_message(
      "Unknown binning method: ",
      binning.method,
      message_type = "error"
    )
  )
  data.x.bin <- cut(x = feature.mean, breaks = data.x.breaks)
  mean.y <- tapply(X = feature.dispersion, INDEX = data.x.bin, FUN = mean)
  sd.y <- tapply(X = feature.dispersion, INDEX = data.x.bin, FUN = stats::sd)
  dispersion.scaled <-
    (feature.dispersion - mean.y[as.numeric(x = data.x.bin)]) /
    sd.y[as.numeric(x = data.x.bin)]
  hvf.info <- data.frame(
    mvp.mean = feature.mean,
    mvp.dispersion = feature.dispersion,
    mvp.dispersion.scaled = dispersion.scaled,
    row.names = rownames(data_mat)
  )
  hvf.info$variable <- FALSE
  hvf.info$rank <- NA_integer_
  if (identical(selection.method, "dispersion")) {
    selected <- head(
      order(hvf.info$mvp.dispersion, decreasing = TRUE),
      nfeatures
    )
  } else {
    ordered <- order(hvf.info$mvp.dispersion, decreasing = TRUE)
    keep <- hvf.info$mvp.mean[ordered] > mean.cutoff[1] &
      hvf.info$mvp.mean[ordered] < mean.cutoff[2] &
      hvf.info$mvp.dispersion.scaled[ordered] > dispersion.cutoff[1] &
      hvf.info$mvp.dispersion.scaled[ordered] < dispersion.cutoff[2]
    selected <- ordered[which(keep)]
  }
  hvf.info$variable[selected] <- TRUE
  hvf.info$rank[selected] <- seq_along(selected)
  hvf.info
}

#' @export
FindVariableFeatures.Seurat <- function(
  object,
  assay = NULL,
  selection.method = "vst",
  loess.span = 0.3,
  clip.max = "auto",
  mean.function = NULL,
  dispersion.function = NULL,
  num.bin = 20,
  binning.method = "equal_width",
  nfeatures = 2000,
  mean.cutoff = c(0.1, 8),
  dispersion.cutoff = c(1, Inf),
  verbose = TRUE,
  ...
) {
  target <- assay %||% SeuratObject::DefaultAssay(object)
  if (
    identical(selection.method, "peaks") ||
      (missing(selection.method) && is_peak_assay(object, target))
  ) {
    if (missing(nfeatures)) {
      nfeatures <- 20000L
    }
    if (identical(object[[target]]@misc[["scop_modality"]], "RNA")) {
      stop(
        "Peak selection conflicts with the recorded RNA modality.",
        call. = FALSE
      )
    }
    if (inherits(object[[target]], "ChromatinAssay")) {
      object <- get_namespace_fun("Signac", "FindTopFeatures")(
        object,
        assay = target,
        min.cutoff = "q5",
        verbose = verbose
      )
      features <- SeuratObject::VariableFeatures(object[[target]])
      features <- peak_limit(features, nfeatures)
    } else {
      counts <- GetAssayData5(object, assay = target, layer = "counts")
      features <- peak_features(counts, nfeatures)
    }
    SeuratObject::VariableFeatures(object[[target]]) <- features
    return(object)
  }
  dots <- list(...)
  unnamed_dots <- length(dots) > 0L &&
    (is.null(names(dots)) || any(!nzchar(names(dots))))
  selection.method <- switch(
    EXPR = selection.method,
    mvp = "mean.var.plot",
    disp = "dispersion",
    selection.method
  )
  if (!selection.method %in% c("vst", "dispersion", "mean.var.plot")) {
    log_message(
      "{.fn FindVariableFeatures} supports {.val vst}, {.val disp}, and {.val mean.var.plot}.",
      message_type = "error"
    )
  }
  assay <- if (is.null(assay)) {
    SeuratObject::DefaultAssay(object)
  } else {
    assay[1L]
  }
  assay_obj <- object[[assay]]
  assay_layers <- if (inherits(assay_obj, "StdAssay")) {
    methods::slot(assay_obj, "layers")
  } else {
    list()
  }
  disk_layers <- any(
    !vapply(
      assay_layers,
      inherits,
      logical(1),
      what = c("matrix", "sparseMatrix")
    )
  )
  iterable_vst_ok <- identical(selection.method, "vst") &&
    inherits(assay_obj, "StdAssay") &&
    all(vapply(
      assay_layers[SeuratObject::Layers(
        assay_obj,
        search = dots[["layer"]] %||% "counts"
      )],
      inherits,
      logical(1),
      what = c("matrix", "sparseMatrix", "DiskMatrix")
    ))
  iterable_mvp_ok <- selection.method %in%
    c("dispersion", "mean.var.plot") &&
    is.null(mean.function) &&
    is.null(dispersion.function) &&
    inherits(assay_obj, "StdAssay") &&
    length(SeuratObject::Layers(assay_obj, search = "data")) > 0L &&
    all(vapply(
      assay_layers[SeuratObject::Layers(assay_obj, search = "data")],
      inherits,
      logical(1),
      what = c("matrix", "sparseMatrix", "DiskMatrix")
    ))
  native_layer <- dots[["layer"]]
  native_chunk_size <- dots[["chunk_size"]]
  native_cores <- dots[["cores"]]
  native_cached <- dots[["use_cached_stats"]]
  remaining_dots <- dots[setdiff(
    names(dots),
    c("layer", "chunk_size", "cores", "use_cached_stats")
  )]
  if (
    (disk_layers && !iterable_vst_ok && !iterable_mvp_ok) ||
      unnamed_dots ||
      length(remaining_dots) > 0L ||
      inherits(assay_obj, "SCTAssay") ||
      (!is.null(native_layer) && !identical(selection.method, "vst"))
  ) {
    fallback_args <- list(
      object = object,
      assay = assay,
      selection.method = selection.method,
      loess.span = loess.span,
      clip.max = clip.max,
      num.bin = num.bin,
      binning.method = binning.method,
      nfeatures = nfeatures,
      mean.cutoff = mean.cutoff,
      dispersion.cutoff = dispersion.cutoff,
      verbose = verbose
    )
    if (!is.null(mean.function)) {
      fallback_args$mean.function <- mean.function
    }
    if (!is.null(dispersion.function)) {
      fallback_args$dispersion.function <- dispersion.function
    }
    return(invoke_fun(
      "FindVariableFeatures.Seurat",
      c(fallback_args, dots),
      .env = asNamespace("Seurat")
    ))
  }
  if (identical(selection.method, "vst")) {
    layer_check <- native_layer %||% "counts"
    if (length(SeuratObject::Layers(assay_obj, search = layer_check)) == 0L) {
      log_message(
        "FindVariableFeatures.Seurat requires an assay with a {.val {layer_check}} layer.",
        message_type = "error"
      )
    }
    assay_obj <- FindVariableFeatures.StdAssay(
      object = assay_obj,
      nfeatures = nfeatures,
      layer = native_layer,
      span = loess.span,
      clip = if (identical(clip.max, "auto")) NULL else clip.max,
      chunk_size = native_chunk_size %||% 20000L,
      cores = native_cores,
      use_cached_stats = if (is.null(native_cached)) TRUE else native_cached,
      verbose = verbose
    )
    methods::slot(object, "assays")[[assay]] <- assay_obj
    return(SeuratObject::LogSeuratCommand(object))
  }
  data_layers <- SeuratObject::Layers(assay_obj, search = "data")
  data_layers <- data_layers[grepl("^data(\\.|$)", data_layers)]
  if (length(data_layers) == 0L) {
    log_message(
      "FindVariableFeatures.Seurat requires an assay with a data layer.",
      message_type = "error"
    )
  }

  if (inherits(assay_obj, "StdAssay") && length(data_layers) > 1L) {
    gene_names <- rownames(assay_obj)
    key <- if (identical(selection.method, "dispersion")) "disp" else "mvp"
    layer_hvf <- lapply(data_layers, function(data_layer) {
      data_mat <- assay5_layer_dgc_fast(assay_obj, data_layer)
      hvf.info <- sct_mvp_info(
        data_mat = data_mat,
        selection.method = selection.method,
        mean.function = mean.function,
        dispersion.function = dispersion.function,
        num.bin = num.bin,
        binning.method = binning.method,
        nfeatures = nfeatures,
        mean.cutoff = mean.cutoff,
        dispersion.cutoff = dispersion.cutoff,
        verbose = verbose
      )
      layer_features <- rownames(data_mat)
      rownames(hvf.info) <- layer_features
      hvf.info <- hvf.info[match(gene_names, layer_features), , drop = FALSE]
      rownames(hvf.info) <- gene_names
      colnames(hvf.info) <- paste(
        "vf",
        key,
        data_layer,
        colnames(hvf.info),
        sep = "_"
      )
      hvf.info
    })
    meta_data <- methods::slot(assay_obj, "meta.data")
    new_cols <- unlist(lapply(layer_hvf, colnames), use.names = FALSE)
    hvf_columns <- do.call(c, lapply(layer_hvf, as.list))
    names(hvf_columns) <- new_cols
    meta_data <- meta_data[,
      setdiff(colnames(meta_data), new_cols),
      drop = FALSE
    ]
    meta_data[new_cols] <- hvf_columns
    methods::slot(assay_obj, "meta.data") <- meta_data
    consensus_features <- SeuratObject::VariableFeatures(
      assay_obj,
      nfeatures = nfeatures,
      method = key
    )
    SeuratObject::VariableFeatures(assay_obj) <- consensus_features
    methods::slot(object, "assays")[[assay]] <- assay_obj
    return(SeuratObject::LogSeuratCommand(object))
  }

  data_mat <- tryCatch(
    GetAssayData5(assay_obj, layer = "data"),
    error = function(e) NULL
  )
  if (is.null(data_mat)) {
    log_message(
      "FindVariableFeatures.Seurat requires an assay with a data layer.",
      message_type = "error"
    )
  }
  hvf.info <- sct_mvp_info(
    data_mat = data_mat,
    selection.method = selection.method,
    mean.function = mean.function,
    dispersion.function = dispersion.function,
    num.bin = num.bin,
    binning.method = binning.method,
    nfeatures = nfeatures,
    mean.cutoff = mean.cutoff,
    dispersion.cutoff = dispersion.cutoff,
    verbose = verbose
  )
  top.features <- rownames(hvf.info)[order(hvf.info$rank, na.last = NA)]
  SeuratObject::VariableFeatures(assay_obj) <- top.features
  vf.name <- "mvp.variable"
  hvf.info <- hvf.info[, 1:3, drop = FALSE]
  hvf.info[[vf.name]] <- rownames(hvf.info) %in% top.features
  assay_obj[[colnames(hvf.info)]] <- hvf.info
  methods::slot(object, "assays")[[assay]] <- assay_obj
  SeuratObject::LogSeuratCommand(object)
}

#' Find variable features
#'
#' @param object Object containing expression data.
#' @param ... Use selection.method = "peaks" for peak counts. Recognized peak assays use this by default. Rank raw totals above the fifth percentile by decreasing count and keep up to nfeatures peaks (default 20000). Matrix input returns peak names. Other arguments are passed to the selected method.
#' @return The input object with variable features recorded.
#' @export
FindVariableFeatures <- function(object, ...) {
  UseMethod("FindVariableFeatures")
}

#' @export
FindVariableFeatures.default <- function(
  object,
  method = NULL,
  nfeatures = 2000L,
  verbose = TRUE,
  selection.method = NULL,
  ...
) {
  if (identical(selection.method, "peaks")) {
    if (missing(nfeatures)) {
      nfeatures <- 20000L
    }
    return(peak_features(object, nfeatures))
  }
  vst <- utils::getFromNamespace("VST", "Seurat")
  method_use <- method %||% vst
  get("FindVariableFeatures.default", asNamespace("Seurat"))(
    object = object,
    method = method_use,
    nfeatures = nfeatures,
    verbose = verbose,
    ...
  )
}

peak_limit <- function(features, n) {
  if (is.null(n)) {
    return(features)
  }
  if (
    !is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n)
  ) {
    stop("nfeatures must be a positive integer or NULL.", call. = FALSE)
  }
  utils::head(features, n)
}

peak_features <- function(counts, n) {
  types <- attr(counts, "feature_type", exact = TRUE)
  if (
    (length(types) && !all(types == "Peaks")) ||
      (is_disk_matrix(counts) && !identical(counts@transform, "none")) ||
      isTRUE(attr(counts, "scop_tfidf"))
  ) {
    stop("Peak selection requires raw peak counts.", call. = FALSE)
  }
  totals <- disk_row_sums(counts)
  if (!length(totals) || is.null(names(totals))) {
    stop("Supply named peaks.", call. = FALSE)
  }
  ranked <- sort(
    totals[totals > 0 & stats::ecdf(totals)(totals) > 0.05],
    decreasing = TRUE
  )
  peak_limit(names(ranked), n)
}
