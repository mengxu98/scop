cellrank_moscot_options <- function(
  options,
  label,
  defaults,
  supported = names(defaults)
) {
  if (is.null(options) || !length(options)) {
    return(defaults)
  }
  if (
    !is.list(options) ||
      is.null(names(options)) ||
      anyNA(names(options)) ||
      any(!nzchar(names(options))) ||
      anyDuplicated(names(options))
  ) {
    log_message("{.arg {label}} must be a named list", message_type = "error")
  }
  unsupported <- setdiff(names(options), supported)
  if (length(unsupported)) {
    log_message(
      "Unsupported C++ {.arg {label}} option: {.val {paste(unsupported, collapse = ', ')}}",
      message_type = "error"
    )
  }
  defaults[names(options)] <- options
  defaults
}

cellrank_moscot_transition <- function(
  srt,
  assay_x,
  layer_x,
  time_field,
  time_values,
  moscot_args,
  realtime_args,
  linear_reduction,
  n_pcs,
  max_dense_gib,
  verbose,
  assay_y = character(),
  layer_y = "counts",
  sparse_output = FALSE
) {
  prepare_defaults <- list(
    time_key = "cellrank_moscot_time",
    policy = "sequential",
    joint_attr = NULL,
    cost = "sq_euclidean",
    a = NULL,
    b = NULL,
    xy_callback = NULL,
    xy_callback_kwargs = list()
  )
  prepare <- cellrank_moscot_options(
    moscot_args$prepare,
    "moscot_args$prepare",
    prepare_defaults,
    c(names(prepare_defaults), "marginal_kwargs")
  )
  solve <- cellrank_moscot_options(
    moscot_args$solve,
    "moscot_args$solve",
    list(
      epsilon = .05,
      tau_a = .95,
      tau_b = 1,
      scale_cost = "mean",
      lse_mode = TRUE,
      threshold = .001,
      norm_error = 1,
      min_iterations = NULL,
      max_iterations = NULL,
      inner_iterations = 10L,
      parallel_dual_updates = FALSE,
      rank = -1L
    )
  )
  trans <- cellrank_moscot_options(
    realtime_args$transition,
    "realtime_args$transition",
    list(
      self_transitions = "all",
      conn_weight = .2,
      threshold = "auto",
      conn_kwargs = list()
    )
  )
  conn <- cellrank_moscot_options(
    trans$conn_kwargs,
    "realtime_args$transition$conn_kwargs",
    list(
      use_rep = NULL,
      n_pcs = NULL,
      n_neighbors = 15L,
      metric = "euclidean",
      transformer = NULL,
      density_normalize = TRUE
    )
  )
  pca_options <- cellrank_moscot_options(
    prepare$xy_callback_kwargs,
    "moscot_args$prepare$xy_callback_kwargs",
    list(
      n_comps = 30L,
      scale = FALSE
    )
  )
  if (
    length(realtime_args$from_moscot) ||
      !identical(prepare$time_key, "cellrank_moscot_time") ||
      !identical(prepare$policy, "sequential") ||
      !identical(prepare$cost, "sq_euclidean") ||
      !isTRUE(solve$rank == -1) ||
      !identical(conn$metric, "euclidean") ||
      (!is.null(conn$transformer) && !identical(conn$transformer, "sklearn")) ||
      (!is.null(prepare$xy_callback) &&
        !identical(prepare$xy_callback, "local-pca")) ||
      isTRUE(pca_options$scale)
  ) {
    log_message(
      "Unsupported C++ moscot option; no alternative engine is used",
      message_type = "error"
    )
  }
  mode <- trans$self_transitions
  within_keys <- if (is.list(mode)) unlist(mode, use.names = FALSE) else mode
  if (
    !length(within_keys) ||
      (!is.numeric(within_keys) &&
        !identical(within_keys, "all") &&
        !identical(within_keys, "diagonal") &&
        !identical(within_keys, "uniform") &&
        !identical(within_keys, "connectivities"))
  ) {
    log_message(
      "Unsupported C++ moscot self-transitions",
      message_type = "error"
    )
  }
  for (name in c("min_iterations", "max_iterations", "inner_iterations")) {
    value <- solve[[name]]
    if (
      !is.null(value) &&
        (!is.numeric(value) ||
          length(value) != 1L ||
          !is.finite(value) ||
          value %% 1 != 0)
    ) {
      log_message(
        "moscot {.arg {name}} must be an integer",
        message_type = "error"
      )
    }
  }
  for (name in c("n_neighbors", "n_pcs")) {
    value <- conn[[name]]
    if (
      !is.null(value) &&
        (!is.numeric(value) ||
          length(value) != 1L ||
          !is.finite(value) ||
          value %% 1 != 0 ||
          value < 0)
    ) {
      log_message(
        "moscot {.arg {name}} must be a nonnegative integer",
        message_type = "error"
      )
    }
  }
  weight <- trans$conn_weight
  if (
    (is.numeric(within_keys) || identical(mode, "all")) &&
      (!is.numeric(weight) ||
        length(weight) != 1L ||
        !is.finite(weight) ||
        weight <= 0 ||
        weight >= 1)
  ) {
    log_message(
      "moscot connectivity weight must be between 0 and 1",
      message_type = "error"
    )
  }
  cells <- colnames(srt)
  metadata <- srt@meta.data[cells, , drop = FALSE]
  if (!time_field %in% names(metadata)) {
    log_message(
      "moscot requires the {.arg {time_field}} metadata column",
      message_type = "error"
    )
  }
  time <- as.character(metadata[[time_field]])
  if (!is.null(time_values)) {
    time <- as.character(unlist(time_values)[time])
  }
  time <- suppressWarnings(as.numeric(time))
  if (any(!is.finite(time)) || length(unique(time)) < 2L) {
    log_message(
      "moscot time must contain at least two finite numeric values",
      message_type = "error"
    )
  }
  values <- sort(unique(time))
  groups <- lapply(values, function(t) which(time == t))
  names(groups) <- as.character(values)
  if (is.numeric(within_keys) && !all(within_keys %in% values)) {
    log_message(
      "moscot self-transition time points are absent from the data",
      message_type = "error"
    )
  }
  get_expr <- function(layer) {
    mat <- GetAssayData5(srt, assay = assay_x, layer = layer)
    if (!all(cells %in% colnames(mat))) {
      log_message(
        "moscot expression must contain all cells",
        message_type = "error"
      )
    }
    mat[, cells, drop = FALSE]
  }
  get_rep <- function(key) {
    if (
      !is.character(key) || length(key) != 1L || !key %in% names(srt@reductions)
    ) {
      log_message(
        "moscot does not recognize embedding {.val {key}}",
        message_type = "error"
      )
    }
    srt[[key]]@cell.embeddings[cells, , drop = FALSE]
  }
  expression <- get_expr(layer_x)
  score_keys <- list(proliferation_key = NULL, apoptosis_key = NULL)
  scored <- list()
  if (length(moscot_args$growth)) {
    score <- cellrank_moscot_options(
      moscot_args$growth,
      "moscot_args$growth",
      list(
        gene_set_proliferation = NULL,
        gene_set_apoptosis = NULL,
        proliferation_key = "proliferation",
        apoptosis_key = "apoptosis",
        ctrl_as_ref = TRUE,
        ctrl_size = 50L,
        gene_pool = NULL,
        n_bins = 25L,
        random_state = 0L,
        copy = FALSE,
        use_raw = NULL,
        layer = NULL
      )
    )
    if (
      !identical(score$copy, FALSE) ||
        (!is.null(score$use_raw) && !identical(score$use_raw, FALSE)) ||
        !is.logical(score$ctrl_as_ref) ||
        length(score$ctrl_as_ref) != 1L ||
        is.na(score$ctrl_as_ref)
    ) {
      log_message(
        "Unsupported C++ moscot growth score option",
        message_type = "error"
      )
    }
    for (key in c("ctrl_size", "n_bins", "random_state")) {
      value <- score[[key]]
      if (
        !is.numeric(value) ||
          length(value) != 1L ||
          !is.finite(value) ||
          value != trunc(value) ||
          (key != "random_state" &&
            (value < 1L || value > .Machine$integer.max))
      ) {
        log_message(
          "moscot growth {.arg {key}} must be an integer",
          message_type = "error"
        )
      }
    }
    all_genes <- rownames(expression)
    pool <- match(
      intersect(score$gene_pool %||% all_genes, all_genes),
      all_genes
    )
    indices <- list()
    for (kind in c("proliferation", "apoptosis")) {
      genes <- score[[paste0("gene_set_", kind)]]
      if (is.null(genes)) {
        next
      }
      key <- score[[paste0(kind, "_key")]]
      if (
        !is.character(key) ||
          length(key) != 1L ||
          is.na(key) ||
          !nzchar(key) ||
          identical(key, "cellrank_moscot_time")
      ) {
        log_message(
          "Invalid moscot growth score metadata name",
          message_type = "error"
        )
      }
      if (is.character(genes) && length(genes) == 1L) {
        if (!genes %in% c("human", "mouse")) {
          log_message(
            "Use {.val human}, {.val mouse}, or a list of marker genes",
            message_type = "error"
          )
        }
        file <- system.file(
          "extdata",
          "moscot-growth",
          paste0(genes, "_", kind, ".txt"),
          package = "scop",
          mustWork = TRUE
        )
        genes <- sort(trimws(readLines(file, warn = FALSE)), method = "radix")
      }
      genes <- unlist(genes, use.names = FALSE)
      if (!is.character(genes) || !length(genes)) {
        log_message(
          "moscot growth requires a list of marker genes",
          message_type = "error"
        )
      }
      idx <- match(intersect(genes, all_genes), all_genes)
      if (!length(idx)) {
        log_message(
          "No valid moscot growth genes were found",
          message_type = "error"
        )
      }
      score_keys[[paste0(kind, "_key")]] <- key
      indices[[kind]] <- idx
    }
    if (length(indices)) {
      score_input <- expression
      if (!is.null(score$layer)) {
        key <- score$layer
        if (
          !is.character(key) ||
            length(key) != 1L ||
            is.na(key) ||
            !key %in% assay_y ||
            key == assay_x
        ) {
          log_message(
            "moscot scoring layer must be included in {.arg assay_y}",
            message_type = "error"
          )
        }
        assay <- if (key %in% names(srt@assays)) key else assay_x
        layer <- key
        if (assay != assay_x) {
          if (length(layer_y) == 1L) {
            layer <- layer_y[[1L]]
          } else {
            if (length(layer_y) != length(assay_y)) {
              log_message(
                "{.arg layer_y} must match {.arg assay_y}",
                message_type = "error"
              )
            }
            layer <- layer_y[[
              if (is.null(names(layer_y))) match(key, assay_y) else key
            ]]
          }
        }
        if (
          !is.character(layer) ||
            length(layer) != 1L ||
            is.na(layer) ||
            !nzchar(layer)
        ) {
          log_message(
            "No expression layer was specified for moscot scoring",
            message_type = "error"
          )
        }
        score_input <- align_adata_layer(
          GetAssayData5(srt, assay = assay, layer = layer),
          all_genes,
          cells,
          assay_x,
          assay,
          layer
        )
      }
      expr <- methods::as(
        methods::as(
          methods::as(
            Matrix::Matrix(
              disk_backend_matrix(score_input, "moscot scoring"),
              sparse = TRUE
            ),
            "dMatrix"
          ),
          "generalMatrix"
        ),
        "CsparseMatrix"
      )
      score_values <- moscot_scanpy_scores_cpp(
        expr,
        indices,
        pool,
        as.integer(score$n_bins),
        as.integer(score$ctrl_size),
        score$ctrl_as_ref,
        as.numeric(score$random_state)
      )$scores
      for (i in seq_along(indices)) {
        key <- score_keys[[paste0(names(indices)[i], "_key")]]
        metadata[[key]] <- scored[[key]] <- score_values[, i]
      }
      if (is.null(prepare$a)) {
        prepare$a <- TRUE
      }
      if (is.null(prepare$b)) prepare$b <- TRUE
    }
  }
  temporal_pca <- NULL
  pca_names <- intersect(c("pca", "X_pca"), names(srt@reductions))
  if (
    is.null(conn$use_rep) &&
      nrow(expression) > 50L &&
      !length(pca_names) &&
      !isTRUE(conn$n_pcs == 0) &&
      (identical(mode, "all") || is.numeric(within_keys)) &&
      !all(c("connectivities", "distances") %in% names(srt@graphs)) &&
      !length(intersect(linear_reduction, names(srt@reductions)))
  ) {
    npc <- min(as.integer(n_pcs), length(cells) - 1L, nrow(expression))
    assert_cpp_dense_budget(
      length(cells),
      nrow(expression),
      copies = 4,
      max_dense_gib = max_dense_gib,
      context = "C++ moscot within-time PCA"
    )
    disk_backend_notice(expression, "moscot PCA", dense = TRUE)
    temporal_pca <- moscot_pca_cpp(disk_transpose(expression), npc)
  }
  is_obsm <- !is.null(prepare$joint_attr)
  if (is.list(prepare$joint_attr)) {
    joint <- prepare$joint_attr
    if (
      !identical(joint$attr, "obsm") ||
        (!is.null(joint$tag) && !identical(joint$tag, "point_cloud")) ||
        length(setdiff(names(joint), c("attr", "key", "tag")))
    ) {
      log_message(
        "Unsupported C++ moscot joint representation",
        message_type = "error"
      )
    }
    prepare$joint_attr <- joint$key
  }
  if (
    is_obsm &&
      (is.null(prepare$joint_attr) ||
        !is.null(prepare$xy_callback) ||
        length(moscot_args$prepare$xy_callback_kwargs))
  ) {
    log_message(
      "A moscot joint embedding cannot be combined with a C++ local PCA callback",
      message_type = "error"
    )
  }
  joint <- if (is_obsm) get_rep(prepare$joint_attr) else NULL
  joint_rows <- function(idx) {
    if (is_obsm) {
      as.matrix(joint[idx, , drop = FALSE])
    } else {
      disk_transpose(expression, cells = idx)
    }
  }
  if (isTRUE(prepare$a) || isTRUE(prepare$b)) {
    growth <- cellrank_moscot_options(
      prepare$marginal_kwargs,
      "moscot_args$prepare$marginal_kwargs",
      list(
        proliferation_key = NULL,
        apoptosis_key = NULL,
        scaling = 0,
        beta_max = 1.7,
        beta_min = .3,
        beta_center = .25,
        beta_width = .5,
        delta_max = 1.7,
        delta_min = .3,
        delta_center = .1,
        delta_width = .2
      )
    )
    for (key in names(score_keys)) {
      if (!is.null(score_keys[[key]])) growth[[key]] <- score_keys[[key]]
    }
    get_score <- function(key) {
      if (is.null(key)) {
        return(numeric())
      }
      if (
        !is.character(key) || length(key) != 1L || !key %in% names(metadata)
      ) {
        log_message(
          "moscot birth and death priors must name a metadata column",
          message_type = "error"
        )
      }
      x <- metadata[[key]]
      if (!is.numeric(x) || any(!is.finite(x))) {
        log_message(
          "moscot birth and death prior scores must be finite numbers",
          message_type = "error"
        )
      }
      x
    }
    birth <- get_score(growth$proliferation_key)
    death <- get_score(growth$apoptosis_key)
    if (!length(birth) && !length(death)) {
      log_message(
        "moscot growth marginals require a proliferation or apoptosis score",
        message_type = "error"
      )
    }
    scaling <- growth$scaling %||% 0
    beta <- unlist(
      growth[c("beta_max", "beta_min", "beta_center", "beta_width")],
      use.names = FALSE
    )
    delta <- unlist(
      growth[c("delta_max", "delta_min", "delta_center", "delta_width")],
      use.names = FALSE
    )
    invalid_shape <- function(x) {
      length(x) != 4L || !is.numeric(x) || any(!is.finite(x)) || x[4L] == 0
    }
    if (
      !is.numeric(scaling) ||
        length(scaling) != 1L ||
        !is.finite(scaling) ||
        (!scaling &&
          ((length(birth) && invalid_shape(beta)) ||
            (length(death) && invalid_shape(delta))))
    ) {
      log_message(
        "Invalid moscot birth and death parameters",
        message_type = "error"
      )
    }
    if (scaling || !length(birth)) {
      beta <- numeric()
    }
    if (scaling || !length(death)) delta <- numeric()
  }
  marginal <- function(key, idx, dt, source) {
    if (isTRUE(key)) {
      return(moscot_birth_death_cpp(
        if (length(birth)) birth[idx] else numeric(),
        if (length(death)) death[idx] else numeric(),
        dt,
        scaling,
        source,
        beta,
        delta
      ))
    }
    if (is.null(key) || identical(key, FALSE)) {
      return(rep(1 / length(idx), length(idx)))
    }
    if (!is.character(key) || length(key) != 1L || !key %in% names(metadata)) {
      log_message(
        "C++ moscot marginals must be uniform or supplied as a metadata column",
        message_type = "error"
      )
    }
    mass <- metadata[[key]][idx]
    if (
      !is.numeric(mass) || any(!is.finite(mass) | mass < 0) || !any(mass > 0)
    ) {
      log_message(
        "moscot marginals must be finite and nonnegative with positive total mass",
        message_type = "error"
      )
    }
    mass
  }
  parts <- vector("list", length(groups) - 1L)
  right <- NULL
  for (k in seq_along(parts)) {
    i <- groups[[k]]
    j <- groups[[k + 1L]]
    assert_cpp_dense_budget(
      length(i) + length(j),
      if (is_obsm) ncol(joint) else nrow(expression),
      copies = 4,
      max_dense_gib = max_dense_gib,
      context = "C++ moscot expression"
    )
    left <- if (is.null(right)) joint_rows(i) else right
    right <- joint_rows(j)
    cost <- moscot_sq_cost_cpp(
      left,
      right,
      local_pca = !is_obsm,
      n_pcs = pca_options$n_comps
    )
    left <- NULL
    if (k == length(parts)) {
      right <- NULL
    }
    scale_cost <- solve$scale_cost
    scale <- if (is.numeric(scale_cost)) {
      scale_cost
    } else {
      switch(
        scale_cost,
        mean = mean(cost),
        median = stats::median(cost),
        max_cost = max(cost),
        NA_real_
      )
    }
    if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
      log_message("Unsupported C++ moscot cost scale", message_type = "error")
    }
    dt <- values[k + 1L] - values[k]
    fit <- moscot_sinkhorn_cpp(
      cost,
      marginal(prepare$a, i, dt, TRUE),
      marginal(prepare$b, j, dt, FALSE),
      solve$epsilon,
      solve$tau_a,
      solve$tau_b,
      scale,
      solve$threshold,
      solve$max_iterations %||% 2000L,
      solve$min_iterations %||% 0L,
      solve$inner_iterations,
      solve$lse_mode,
      solve$parallel_dual_updates,
      solve$norm_error
    )
    if (!isTRUE(fit$converged)) {
      log_message(
        "moscot temporal pair {.val {values[k]}} to {.val {values[k+1L]}} did not converge",
        message_type = "warning",
        verbose = verbose
      )
    }
    parts[[k]] <- fit$plan
    cost <- fit <- NULL
  }
  threshold <- trans$threshold
  if (
    !is.null(threshold) &&
      !(identical(threshold, "auto") ||
        identical(threshold, "auto_local") ||
        (is.numeric(threshold) &&
          length(threshold) == 1L &&
          is.finite(threshold) &&
          threshold >= 0 &&
          threshold <= 100))
  ) {
    log_message(
      "Unsupported C++ moscot transition threshold",
      message_type = "error"
    )
  }
  within_blocks <- vector("list", length(groups))
  conn_weights <- numeric(length(groups))
  for (k in seq_along(groups)) {
    i <- groups[[k]]
    last <- k == length(groups)
    mix <- identical(mode, "all") ||
      (is.numeric(within_keys) && values[k] %in% within_keys)
    if (
      mix ||
        (last && (is.numeric(within_keys) || identical(mode, "connectivities")))
    ) {
      rep <- conn$use_rep
      use_pca <- is.null(rep) &&
        nrow(expression) > 50L &&
        !isTRUE(conn$n_pcs == 0)
      if (!is.null(rep) && !identical(rep, "X")) {
        z <- get_rep(rep)
        x <- if (is.null(conn$n_pcs)) {
          z[i, , drop = FALSE]
        } else {
          z[i, seq_len(conn$n_pcs), drop = FALSE]
        }
      } else if (use_pca && (length(pca_names) || !is.null(temporal_pca))) {
        z <- if (length(pca_names)) get_rep(pca_names[[1L]]) else temporal_pca
        x <- if (is.null(conn$n_pcs)) {
          z[i, , drop = FALSE]
        } else {
          z[i, seq_len(conn$n_pcs), drop = FALSE]
        }
      } else {
        x <- disk_transpose(expression, cells = i)
        if (use_pca) {
          x <- moscot_pca_cpp(x, conn$n_pcs %||% 50L)
        }
      }
      n <- nrow(x)
      if (n < 2L || (n >= 8192L && is.null(conn$transformer))) {
        log_message(
          "C++ moscot cannot reproduce the original within-time graph for this group size",
          message_type = "error"
        )
      }
      nk <- if (conn$n_neighbors > n) {
        n %/% 2L
      } else {
        as.integer(conn$n_neighbors) - 1L
      }
      if (nk < 1L || nk >= n) {
        log_message(
          "Invalid moscot within-time neighbor count",
          message_type = "error"
        )
      }
      query <- find_knn(
        x,
        k = min(nk + 1L, n - 1L),
        metric = "euclidean",
        exclude_self = FALSE,
        cores = 1L
      )
      if (
        ncol(query$dist) > nk &&
          any(
            abs(query$dist[, nk + 1L] - query$dist[, nk]) <=
              1e-12 * pmax(1, query$dist[, nk])
          )
      ) {
        log_message(
          "C++ moscot within-time KNN cutoff has tied distances",
          message_type = "error"
        )
      }
      graph <- cellrank_umap_connectivities(
        query$idx[, seq_len(nk), drop = FALSE],
        query$dist[, seq_len(nk), drop = FALSE]
      )
      within <- if (isTRUE(conn$density_normalize)) {
        cellrank_density_normalize_connectivities(graph)
      } else {
        cellrank_normalize_sparse_transition(graph, min_self_loop = 0)
      }
      within_blocks[[k]] <- methods::as(
        methods::as(within, "generalMatrix"),
        "CsparseMatrix"
      )
      if (!last) conn_weights[k] <- weight
    }
  }
  threshold_mode <- if (is.null(threshold)) {
    "none"
  } else if (is.numeric(threshold)) {
    "percentile"
  } else {
    threshold
  }
  transition <- cellrank_temporal_transition_cpp(
    parts,
    groups,
    length(cells),
    within_blocks,
    conn_weights,
    identical(mode, "uniform"),
    threshold_mode,
    if (is.numeric(threshold)) threshold else 0,
    sparse_output
  )
  dimnames(transition) <- list(cells, cells)
  pair_names <- vapply(
    values,
    format,
    character(1L),
    trim = TRUE,
    scientific = FALSE,
    digits = 15
  )
  is_integer <- values == trunc(values)
  pair_names[is_integer] <- paste0(pair_names[is_integer], ".0")
  list(
    transition = transition,
    time = factor(time, levels = values, ordered = TRUE),
    scores = scored,
    temporal = list(
      time_field = time_field,
      time_key = "cellrank_moscot_time",
      time_values = values,
      time_pairs = lapply(seq_along(parts), function(k) values[k + 0:1]),
      pair_shapes = lapply(seq_along(parts), function(k) {
        list(
          pair = sprintf("(%s, %s)", pair_names[k], pair_names[k + 1L]),
          source = nrow(parts[[k]]),
          target = ncol(parts[[k]])
        )
      }),
      growth = moscot_args$growth %||% list(),
      prepare = prepare,
      solve = solve,
      from_moscot = list(),
      transition = trans,
      n_cells = length(cells),
      max_dense_gib = max_dense_gib
    )
  )
}
