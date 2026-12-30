benchmark_parameter_space <- function(parameters) {
  if (!is.list(parameters) || !length(parameters)) {
    stop("Supply a non-empty parameter grid or combinations.", call. = FALSE)
  }
  choice <- function(x) {
    if (
      !is.null(x) &&
        (!is.atomic(x) ||
          !is.null(dim(x)) ||
          !is.null(names(x)) ||
          is.object(x) ||
          !length(x))
    ) {
      stop(
        "Search only atomic, unnamed method settings. Supply data, references and resources as fixed inputs.",
        call. = FALSE
      )
    }
  }
  grid <- !is.data.frame(parameters) && !is.null(names(parameters))
  explicit <- NULL
  if (grid || is.data.frame(parameters)) {
    validate_method_arguments(parameters)
    keys <- names(parameters)
    if (
      any(!lengths(parameters)) ||
        any(vapply(parameters, function(x) !is.null(dim(x)), logical(1)))
    ) {
      stop(
        "Each parameter needs at least one choice. Use list columns for vectors.",
        call. = FALSE
      )
    }
    parameters <- lapply(parameters, function(x) {
      if (is.factor(x)) as.character(x) else x
    })
    for (values in parameters) {
      if (is.list(values)) invisible(lapply(values, choice)) else choice(values)
    }
    if (grid) {
      if (any(vapply(parameters, anyDuplicated, integer(1)) > 0L)) {
        stop("Remove duplicated parameter values.", call. = FALSE)
      }
      widths <- lengths(parameters)
      size <- prod(as.double(widths))
      step <- cumprod(c(1, as.double(widths)))[seq_along(widths)]
      index <- function(i) 1L + floor((i - 1) / step) %% widths
      get <- function(i) {
        at <- index(i)
        stats::setNames(
          lapply(seq_along(keys), function(j) parameters[[j]][[at[j]]]),
          keys
        )
      }
      neighbors <- function(i) {
        at <- index(i)
        c(i - step[at > 1L], i + step[at < widths])
      }
    } else {
      explicit <- lapply(seq_along(parameters[[1L]]), function(i) {
        lapply(parameters, function(x) x[[i]])
      })
    }
  } else {
    explicit <- parameters
  }
  if (!grid) {
    size <- length(explicit)
    for (config in explicit) {
      if (!is.list(config) || !length(config) || is.data.frame(config)) {
        stop("Provide named parameter lists.", call. = FALSE)
      }
      validate_method_arguments(config)
      invisible(lapply(config, choice))
    }
    keys <- unique(unlist(lapply(explicit, names), use.names = FALSE))
    if (
      anyDuplicated(vapply(
        explicit,
        function(x) rlang::hash(x[sort(names(x))]),
        character(1)
      ))
    ) {
      stop("Remove duplicated combinations.", call. = FALSE)
    }
    get <- function(i) explicit[[i]]
    neighbors <- function(i) {
      base <- get(i)
      d <- vapply(
        explicit,
        function(p) {
          sum(vapply(
            keys,
            function(k) {
              !identical(p[[k]], base[[k]]) ||
                xor(k %in% names(p), k %in% names(base))
            },
            logical(1)
          ))
        },
        integer(1)
      )
      if (length(d) > 1L) which(d == min(d[-i])) else integer()
    }
  }
  forbidden <- c(
    "group.by",
    "sample_map",
    "split.by",
    "strata",
    "seed",
    "random_state",
    "random_seed",
    "seed.use",
    "gold_standard",
    "reference",
    "reference_label",
    "object",
    "srt",
    "srt_list",
    "srt_merge",
    "method_params",
    "methods",
    "split",
    "train_cells",
    "test_cells",
    "test_groups",
    "direction",
    "candidate_edges",
    "prior_edges",
    "negative_edges",
    "timeout",
    "execution",
    "memory_limit_mb",
    "install_missing",
    "retain_predictions",
    "skip_failed",
    "keep_object",
    ".method_defaults",
    "verbose"
  )
  forbidden <- c(
    forbidden,
    "sig_matrix",
    "signature",
    "signatures",
    "reference_matrix",
    "reference_data",
    "reference_object",
    "training",
    "response",
    "train",
    "query",
    "labels",
    "target",
    "targets",
    "gold",
    "evidence",
    "truth",
    "prior",
    "priors",
    "genesets",
    "gene_sets",
    "database",
    "db",
    "resources",
    "model",
    "model_path",
    "network",
    "regulons",
    "annotation",
    "weights_file",
    "sample.by",
    "batch",
    "trajectory",
    "celltype",
    "metadata",
    "feature_map",
    "celltype_map",
    "data",
    "assay_data",
    "ref_data",
    "ref_group",
    "query_group",
    "ref_label",
    "reference.by",
    "candidate_genes",
    "query_cells",
    "pairs",
    "validation"
  )
  key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
  if (
    any(key(keys) %in% key(forbidden)) ||
      any(grepl("(file|dir|path|seed|matrix|resource|reference)$", key(keys)))
  ) {
    stop(
      "Do not optimize training inputs, seeds, evaluation or execution settings.",
      call. = FALSE
    )
  }
  benchmark_assert_number(
    size,
    "number of combinations",
    lower = 1,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  list(size = as.integer(size), keys = keys, get = get, neighbors = neighbors)
}

benchmark_search_next <- function(space, search, seen, best) {
  if (search == "grid") {
    return(length(seen) + 1L)
  }
  if (search == "adaptive" && !is.null(best) && length(seen) %% 4L != 0L) {
    available <- setdiff(space$neighbors(best), seen)
    if (length(available)) {
      return(as.integer(available[sample.int(length(available), 1L)]))
    }
  }
  if (length(seen) > space$size / 2) {
    available <- setdiff(seq_len(space$size), seen)
    return(available[sample.int(length(available), 1L)])
  }
  repeat {
    i <- sample.int(space$size, 1L)
    if (!i %in% seen) return(i)
  }
}

benchmark_tuning_constraints <- function(x) {
  if (!is.list(x) && !is.numeric(x)) {
    stop("Use named metric constraints.", call. = FALSE)
  }
  validate_method_arguments(x)
  lapply(x, function(bounds) {
    if (
      !is.numeric(bounds) ||
        !length(bounds) %in% 1:2 ||
        !is.null(dim(bounds)) ||
        anyNA(bounds) ||
        !any(is.finite(bounds))
    ) {
      stop("Use a finite threshold or a numeric interval.", call. = FALSE)
    }
    if (is.null(names(bounds))) {
      if (length(bounds) == 1L) {
        return(bounds)
      }
      names(bounds) <- c("min", "max")
    }
    if (
      anyDuplicated(names(bounds)) || !all(names(bounds) %in% c("min", "max"))
    ) {
      stop("Name bounds min or max.", call. = FALSE)
    }
    out <- c(min = -Inf, max = Inf)
    out[names(bounds)] <- bounds
    if (out[1L] > out[2L]) {
      stop("Inverted metric interval.", call. = FALSE)
    }
    out
  })
}

benchmark_objective <- function(result, metric, constraints) {
  values <- result$metrics
  get <- function(name) {
    id <- which(values$metric == name)
    if (
      length(id) != 1L ||
        !is.finite(values$value[id]) ||
        !isTRUE(values$comparable[id]) ||
        !isTRUE(benchmark_metric_observed(values[id, , drop = FALSE]))
    ) {
      stop(
        "Missing or non-comparable validation metric: ",
        name,
        ".",
        call. = FALSE
      )
    }
    values[id, , drop = FALSE]
  }
  row <- get(metric)
  direction <- benchmark_normalize_direction(row$direction)
  if (
    !direction %in% c("higher", "lower", "target") ||
      (direction == "target" && !is.finite(row$target))
  ) {
    stop("Objective needs a direction and any required target.", call. = FALSE)
  }
  fails <- vapply(
    names(constraints),
    function(key) {
      value <- get(key)
      bounds <- constraints[[key]]
      if (length(bounds) == 2L) {
        return(value$value < bounds[1L] || value$value > bounds[2L])
      }
      switch(
        benchmark_normalize_direction(value$direction),
        higher = value$value < bounds,
        lower = value$value > bounds,
        target = !is.finite(value$target) ||
          abs(value$value - value$target) > bounds,
        stop("Specify a constraint interval for ", key, ".", call. = FALSE)
      )
    },
    logical(1)
  )
  list(
    value = row$value,
    utility = benchmark_metric_utility(row$value, direction, row$target),
    direction = direction,
    target = row$target,
    violations = paste(names(fails)[fails], collapse = ", ")
  )
}

benchmark_trial_record <- function(
  problem,
  part,
  controls,
  params,
  metric,
  constraints,
  validation,
  limit = Inf
) {
  start <- proc.time()[["elapsed"]]
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(part$fold_seed[1L])
  issue <- ""
  fit <- objective <- NULL
  deadline <- is.finite(limit) && limit <= controls$timeout
  if (limit <= 0) {
    status <- "budget_exhausted"
    issue <- "Search budget exhausted."
  } else {
    if (is.finite(limit)) {
      controls$timeout <- min(controls$timeout, limit)
    }
    fit <- tryCatch(
      benchmark_trial_fit(problem, part, controls, params, validation),
      error = identity
    )
    if (inherits(fit, "error")) {
      issue <- conditionMessage(fit)
      status <- "failed"
      fit <- NULL
    } else {
      if (nrow(fit$runs) != 1L) {
        stop("Each tuning run must use exactly one method.", call. = FALSE)
      }
      status <- as.character(fit$runs$status[1L])
      if (identical(status, "success")) {
        objective <- tryCatch(
          benchmark_objective(fit, metric, constraints),
          error = identity
        )
        if (inherits(objective, "error")) {
          status <- "unscorable"
          issue <- conditionMessage(objective)
          objective <- NULL
        } else if (nzchar(objective$violations)) {
          status <- "constrained"
          issue <- paste("Constraint failed for", objective$violations)
        }
      } else {
        issue <- as.character(
          fit$runs$error[1L] %||% fit$runs$reason[1L] %||% ""
        )
      }
    }
  }
  elapsed <- proc.time()[["elapsed"]] - start
  if (
    elapsed > limit &&
      deadline &&
      status %in% c("success", "timeout", "constrained", "unscorable")
  ) {
    status <- "budget_exhausted"
    issue <- "Search budget exhausted during this fit."
  }
  run <- fit$runs
  row <- data.frame(
    fold = part$fold[1L],
    replicate_id = part$replicate_id[1L],
    seed = part$fold_seed[1L],
    requested_seed = run$requested_seed %||% part$fold_seed[1L],
    effective_seed = run$effective_seed %||% NA_integer_,
    backend_seed = run$backend_seed %||% NA_integer_,
    status = status,
    error = issue,
    execution_status = run$execution_status %||% "not_run",
    evaluation_status = run$evaluation_status %||% "not_run",
    value = objective$value %||% NA_real_,
    utility = objective$utility %||% NA_real_,
    direction = objective$direction %||% NA_character_,
    target = objective$target %||% NA_real_,
    elapsed_s = elapsed,
    fit_time_s = run$fit_time_s %||% NA_real_,
    peak_memory_mb = run$peak_memory_mb %||% NA_real_,
    stringsAsFactors = FALSE
  )
  row$metrics <- I(list(fit$metrics))
  row$parameters <- I(list(run$parameters[[1L]]))
  list(record = row, fit = if (!validation) fit)
}

benchmark_search_fold <- function(
  problem,
  inner,
  controls,
  space,
  fixed,
  search,
  n_trials,
  metric,
  constraints,
  budget_s,
  seed
) {
  set.seed(seed)
  start <- proc.time()[["elapsed"]]
  parts <- benchmark_split_rows(inner)
  elapsed <- function() proc.time()[["elapsed"]] - start
  best <- NULL
  best_score <- -Inf
  seen <- integer()
  trials <- rows <- list()
  definition <- NULL
  exhausted <- FALSE
  for (i in seq_len(n_trials)) {
    if (i > 1L && elapsed() >= budget_s) {
      exhausted <- TRUE
      break
    }
    at <- benchmark_search_next(space, search, seen, best)
    candidate <- space$get(at)
    params <- c(fixed, candidate)
    if (
      problem$task == "annotation" &&
        result_method_key("annotation", problem$methods) == "knnpredict"
    ) {
      actual <- benchmark_analysis_params(problem, params, inner)
      reduced <- !is.null(actual$query_reduction) &&
        !is.null(actual$ref_reduction)
      if (
        "k" %in% names(candidate) && !reduced && !isFALSE(actual$ref_collapsing)
      ) {
        stop(
          "Tuning k requires per-cell voting. Set ref_collapsing = FALSE or use paired reductions.",
          call. = FALSE
        )
      }
      if (
        "nfeatures" %in%
          names(candidate) &&
          (length(actual[["features"]]) || reduced)
      ) {
        stop(
          "Tuning nfeatures requires feature selection without fixed features or reductions.",
          call. = FALSE
        )
      }
    }
    seen <- c(seen, at)
    attempt <- lapply(parts, function(idx) {
      part <- inner[idx, , drop = FALSE]
      benchmark_trial_record(
        problem,
        part,
        controls,
        params,
        metric,
        constraints,
        TRUE,
        budget_s - elapsed()
      )$record
    })
    detail <- do.call(rbind, unname(attempt))
    detail$trial <- i
    detail$candidate <- at
    status <- if (all(detail$status == "success")) {
      "success"
    } else {
      detail$status[which(detail$status != "success")[1L]]
    }
    if ("budget_exhausted" %in% detail$status) {
      exhausted <- TRUE
    }
    if (status == "success") {
      definitions <- unique(detail[c("direction", "target")])
      d <- as.list(definitions[1, , drop = FALSE])
      if (
        nrow(definitions) != 1L ||
          (!is.null(definition) && !identical(definition, d))
      ) {
        stop("Inconsistent validation metric definitions.", call. = FALSE)
      }
      definition <- d
    }
    score <- if (status == "success") mean(detail$utility) else NA_real_
    if (is.finite(score) && score > best_score) {
      best_score <- score
      best <- at
    }
    rows[[i]] <- detail
    record <- data.frame(
      trial = i,
      candidate = at,
      status = status,
      n_validation = nrow(detail),
      successful = sum(detail$status == "success"),
      validation_score = if (all(is.finite(detail$value))) {
        mean(detail$value)
      } else {
        NA_real_
      },
      utility = score,
      elapsed_s = sum(detail$elapsed_s),
      peak_memory_mb = if (any(is.finite(detail$peak_memory_mb))) {
        max(detail$peak_memory_mb, na.rm = TRUE)
      } else {
        NA_real_
      },
      error = paste(
        unique(detail$error[nzchar(detail$error)]),
        collapse = " | "
      ),
      stringsAsFactors = FALSE
    )
    record$params <- I(list(params))
    trials[[i]] <- record
    if (exhausted) break
  }
  summary <- do.call(rbind, trials)
  summary$selected <- !is.null(best) & summary$candidate %in% best
  list(
    history = summary,
    validation = do.call(rbind, rows),
    selected = best,
    elapsed = elapsed(),
    exhausted = exhausted || elapsed() >= budget_s
  )
}

benchmark_tuning_plots <- function(
  x,
  plot_type,
  palette,
  palcolor,
  theme_use,
  theme_args
) {
  benchmark_validate_tuning(x)
  if (identical(plot_type, "auto")) {
    plot_type <- "search"
  }
  if (
    !length(plot_type) || !all(plot_type %in% c("search", "stability", "test"))
  ) {
    stop("Use search, stability or test for tuning results.", call. = FALSE)
  }
  theme <- benchmark_prepare_stat_theme(theme_use %||% "theme_scop", theme_args)
  metric_label <- unname(benchmark_metric_labels(x$metric))
  plots <- lapply(plot_type, function(type) {
    if (type == "stability") {
      df <- x$stability
      df$candidate <- factor(df$candidate, levels = df$candidate)
      df$pct_label <- ifelse(
        is.finite(df$selection_rate) & df$selection_rate > 0,
        paste0(round(100 * df$selection_rate), "%"),
        ""
      )
      col <- benchmark_collection_palette(x$method, palette, palcolor)
      return(
        ggplot2::ggplot(
          df,
          ggplot2::aes(x = .data$candidate, y = .data$selection_rate)
        ) +
          ggplot2::geom_col(
            width = .62,
            fill = unname(col[1L]),
            colour = "#1F2937",
            linewidth = .35
          ) +
          ggplot2::geom_text(
            ggplot2::aes(label = .data$pct_label),
            vjust = -0.45,
            size = 2.9,
            colour = "#1F2937"
          ) +
          ggplot2::scale_y_continuous(
            limits = c(0, 1),
            breaks = seq(0, 1, by = 0.25),
            expand = ggplot2::expansion(mult = c(0, 0.14)),
            labels = function(v) paste0(round(100 * v), "%")
          ) +
          ggplot2::labs(
            title = "Selection across outer splits",
            x = "Candidate",
            y = "Share selected"
          ) +
          theme +
          ggplot2::theme(
            panel.grid.major.y = plot_grid_line()
          )
      )
    }
    search <- type == "search"
    df <- if (search) x$search_history else x$test_summary
    df$position <- if (search) {
      df$trial
    } else {
      factor(df$parameter_set, levels = c("default", "tuned"))
    }
    df$score <- if (search) df$validation_score else df$value
    df$state <- df$status
    if (search) {
      df$state[df$selected] <- "selected"
    }
    valid <- is.finite(df$score)
    axis <- if (search) "Validation trial" else "Parameter set"
    title <- paste(x$method, if (search) "validation" else "held-out test")
    states <- unique(df$state)
    colors <- benchmark_collection_palette(states, palette, palcolor)
    show_legend <- length(states) > 1L || !identical(states, "success")
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data$position, fill = .data$state, colour = .data$state)
    ) +
      ggplot2::scale_fill_manual(
        values = colors,
        guide = if (show_legend) "legend" else "none"
      ) +
      ggplot2::scale_color_manual(values = colors, guide = "none") +
      theme +
      ggplot2::theme(
        panel.grid.major = plot_grid_line()
      ) +
      ggplot2::labs(
        title = title,
        x = axis,
        y = if (any(valid)) metric_label else "Status",
        fill = NULL
      )
    if (any(valid)) {
      vdf <- df[valid, , drop = FALSE]
      if (search && length(unique(vdf$position)) > 1L) {
        p <- p +
          ggplot2::geom_line(
            data = vdf,
            ggplot2::aes(y = .data$score, group = .data$outer),
            colour = "#CBD5E1",
            linewidth = .45,
            inherit.aes = TRUE
          )
      } else if (!search && length(unique(vdf$position)) > 1L) {
        p <- p +
          ggplot2::geom_line(
            data = vdf,
            ggplot2::aes(y = .data$score, group = .data$outer),
            colour = "#94A3B8",
            linewidth = .5,
            inherit.aes = TRUE
          )
      }
      p <- p +
        ggplot2::geom_point(
          data = vdf,
          ggplot2::aes(y = .data$score),
          shape = 21,
          colour = "#1F2937",
          stroke = .45,
          size = 2.9
        )
      if (any(!valid)) {
        p <- p +
          ggplot2::geom_rug(
            data = df[!valid, , drop = FALSE],
            sides = "b",
            linewidth = 1.2
          )
      }
      if (search && any(df$selected)) {
        p <- p +
          ggplot2::geom_point(
            data = df[df$selected, , drop = FALSE],
            ggplot2::aes(y = .data$score, colour = .data$state),
            fill = NA,
            size = 5.0,
            shape = 21,
            stroke = 1.0,
            show.legend = FALSE
          )
      }
      if (search) {
        p <- p +
          ggplot2::scale_x_continuous(
            breaks = sort(unique(df$position)),
            expand = ggplot2::expansion(mult = 0.16)
          )
      }
    } else {
      p <- p +
        ggplot2::geom_point(
          ggplot2::aes(y = .data$state),
          shape = 21,
          colour = "#1F2937",
          size = 2.8
        )
    }
    if (length(unique(df$outer)) > 1L) {
      outers <- unique(as.character(df$outer))
      labels <- stats::setNames(paste("Fold", outers), outers)
      p <- p +
        ggplot2::facet_wrap(
          ~outer,
          labeller = ggplot2::as_labeller(labels)
        )
    }
    p
  })
  stats::setNames(plots, plot_type)
}
