#' Select method parameters on validation data
#'
#' @description
#' Search for one method's settings without scoring the outer test set during
#' selection. Compare the selected and default settings on identical outer
#' test units with matched seeds. The search uses the same evaluators as
#' [RunBenchmark()]. Unsupervised methods refit within each held-out block.
#'
#' @param object A benchmark input accepted by [RunBenchmark()]. A prepared
#'   annotation dataset uses its fixed reference, validation set and test set
#'   by default. An explicit outer split resamples the training reference only.
#' @param task Benchmark task. Inferred for a prepared dataset.
#' @param method A single benchmark method.
#' @param parameters A named list of choices for a Cartesian product, a data
#'   frame with one combination per row, or an unnamed list of named lists.
#'   Wrap vector-valued choices in a list. Do not optimize random seeds or
#'   evidence. Additional fixed settings can be supplied in `method_params`.
#'   For KNNPredict, tune `k` with `ref_collapsing = FALSE` or paired reductions.
#'   Class centroids use the closest class regardless of `k`.
#' @param metric A comparable metric to optimize. Direction and target come
#'   from its definition. For target metrics, selection minimizes the mean
#'   absolute deviation from the target across validation folds.
#' @param ... Named task arguments such as `gold_standard` and `batch`.
#' @param split Outer split supported by [RunBenchmark()]. Use a named list
#'   of `train`, `validation` and `test` identifiers for fixed sets. By default
#'   use a random holdout, or K-fold for nested selection, unless the task or
#'   prepared dataset defines a more specific design. Set `group.by` in the
#'   split to keep donors or samples together.
#' @param validation_split Optional inner split within outer training units.
#'   Its test units serve as validation units. A fixed validation set in
#'   `split` takes precedence and cannot be combined with this argument.
#' @param nested Use inner K-fold validation by default. Selection is repeated
#'   independently per outer fold even when inner holdouts are used.
#' @param search Exhaustive grid in specification order, random sampling
#'   without replacement, or adaptive search around the current best
#'   combination with periodic random restarts.
#' @param n_trials Maximum combinations per outer fold. Defaults to all for
#'   grid search and up to 20 for random and adaptive searches.
#' @param constraints Named validation thresholds or inclusive intervals.
#'   A scalar sets a minimum for higher-is-better metrics, a maximum for
#'   lower-is-better metrics or a maximum absolute deviation from a target.
#'   Use `list(coverage = c(min = 0.9))` for explicit bounds. Every validation
#'   fold must succeed and satisfy all constraints.
#' @param seed Reproducible split and search seed. Defaults to the prepared
#'   dataset seed or one.
#' @param budget_s Total validation search budget in elapsed seconds, divided
#'   equally among outer folds. No new fit starts after the budget expires.
#'   Process startup, cleanup and scoring can extend elapsed time. Final
#'   comparisons are timed separately.
#' @param timeout Per-fit timeout in seconds including final fits.
#' @param memory_limit_mb Per-fit process-tree memory limit in MiB.
#' @param execution Execution mode. Finite resource limits use isolated fits.
#' @param poll_interval Process monitoring interval in seconds.
#' @param verbose Show progress messages.
#' @return A `benchmark_tuning` list with `best_params` for analysis,
#'   `best_params_by_fold`, `best_validation_score`, `search_history`,
#'   `validation_results`, `test_results`, `test_summary`, `stability`,
#'   `runtime`, `memory`, `split` and `provenance`. With multiple outer folds,
#'   the most frequently selected configuration is the recommendation, with
#'   ties resolved in input order. Each outer comparison uses only its own
#'   validation winner. Missing winners remain explicit and are not tested.
#' @seealso [RunBenchmark()], [PrepareDB()], [BenchmarkPlot()]
#' @export
#' @examples
#' study <- PrepareDB(db = "Benchmark", dataset = "panc8_sub", task = "annotation", offline = TRUE)$Benchmark
#' search <- TuneBenchmark(
#'   study, method = "KNNPredict", parameters = list(k = c(3L, 5L)),
#'   metric = "macro_f1", method_params = list(KNNPredict = list(ref_collapsing = FALSE)),
#'   seed = 42L, verbose = FALSE
#' )
#' search$best_params
#' search$test_summary
TuneBenchmark <- function(
  object,
  task = NULL,
  method,
  parameters,
  metric,
  ...,
  split = NULL,
  validation_split = NULL,
  nested = FALSE,
  search = c("grid", "random", "adaptive"),
  n_trials = NULL,
  constraints = list(),
  seed = NULL,
  budget_s = Inf,
  timeout = Inf,
  memory_limit_mb = Inf,
  execution = c("auto", "in_process", "isolated"),
  poll_interval = .05,
  verbose = TRUE
) {
  start <- proc.time()[["elapsed"]]
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  validate_scalar_string(method, "method")
  validate_scalar_string(metric, "metric")
  validate_scalar_flag(nested, "nested")
  validate_scalar_flag(verbose, "verbose")
  search <- match.arg(search)
  execution <- match.arg(execution)
  benchmark_assert_number(
    budget_s,
    "budget_s",
    lower = 0,
    allow_infinite = TRUE
  )
  benchmark_assert_number(
    timeout,
    "timeout",
    lower = 0,
    strict = TRUE,
    allow_infinite = TRUE
  )
  benchmark_assert_number(
    memory_limit_mb,
    "memory_limit_mb",
    lower = 0,
    strict = TRUE,
    allow_infinite = TRUE
  )
  benchmark_assert_number(
    poll_interval,
    "poll_interval",
    lower = 0,
    strict = TRUE
  )
  if (is.finite(timeout) || is.finite(memory_limit_mb) || is.finite(budget_s)) {
    if (execution == "in_process") {
      stop("Choose isolated execution for finite limits.", call. = FALSE)
    }
    execution <- "isolated"
  }
  space <- benchmark_parameter_space(parameters)
  n_trials <- n_trials %||%
    if (search == "grid") space$size else min(space$size, 20L)
  benchmark_assert_number(
    n_trials,
    "n_trials",
    lower = 1,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  n_trials <- min(n_trials, space$size)
  constraints <- benchmark_tuning_constraints(constraints)
  args <- list(...)
  validate_method_arguments(args)
  if (
    length(intersect(
      names(args),
      c(
        "srt",
        "methods",
        "install_missing",
        "keep_object",
        "tool_name",
        "skip_failed",
        "retain_predictions"
      )
    ))
  ) {
    stop(
      "Tuning manages inputs, status and prediction retention.",
      call. = FALSE
    )
  }
  task <- task %||% if (inherits(object, "benchmark_data")) object$task
  if (is.null(task)) {
    stop("Choose a benchmark task.", call. = FALSE)
  }
  task <- benchmark_normalize_task(task)
  fixed <- list()
  if (length(args$method_params)) {
    if (
      !is.list(args$method_params) ||
        length(args$method_params) != 1L ||
        is.null(names(args$method_params)) ||
        !identical(
          result_method_key(task, names(args$method_params)),
          result_method_key(task, method)
        ) ||
        !is.list(args$method_params[[1L]]) ||
        is.data.frame(args$method_params[[1L]])
    ) {
      stop(
        "Supply one method_params entry named for the selected method.",
        call. = FALSE
      )
    }
    fixed <- args$method_params[[1L]]
    validate_method_arguments(fixed)
    if (any(grepl("seed|random_state", names(fixed), ignore.case = TRUE))) {
      stop("Set the tuning seed once outside method_params.", call. = FALSE)
    }
    if ("group.by" %in% names(fixed)) {
      stop(
        "Specify a shared grouping column outside method_params.",
        call. = FALSE
      )
    }
  }
  args$method_params <- NULL
  if (length(intersect(space$keys, union(names(fixed), names(args))))) {
    stop("A searched parameter cannot also be fixed.", call. = FALSE)
  }
  args$skip_failed <- TRUE
  controls <- list(
    keep_object = FALSE,
    execution = execution,
    timeout = timeout,
    memory_limit_mb = memory_limit_mb,
    poll_interval = poll_interval,
    verbose = verbose
  )
  plan <- benchmark_tuning_plan(
    object,
    task,
    method,
    args,
    split,
    validation_split,
    seed,
    nested
  )
  problem <- plan$problem
  n <- length(plan$outer)
  searches <- lapply(seq_len(n), function(i) {
    log_message(
      "Select {.val {method}} parameters for outer split {i} of {n}",
      verbose = verbose
    )
    benchmark_search_fold(
      problem,
      plan$inner[[i]],
      controls,
      space,
      fixed,
      search,
      n_trials,
      metric,
      constraints,
      budget_s / n,
      benchmark_seed_offset(plan$outer[[i]]$fold_seed[1L], 100000L)
    )
  })
  names(searches) <- names(plan$outer)
  benchmark_finish_tuning(
    plan,
    controls,
    space,
    fixed,
    searches,
    metric,
    constraints,
    start,
    list(
      search = search,
      n_trials = n_trials,
      nested = nested,
      budget_s = budget_s,
      timeout = timeout,
      memory_limit_mb = memory_limit_mb,
      execution = execution,
      validation_split = validation_split
    )
  )
}

benchmark_finish_tuning <- function(
  plan,
  controls,
  space,
  fixed,
  searches,
  metric,
  constraints,
  start,
  options
) {
  problem <- plan$problem
  indices <- seq_along(searches)
  keys <- names(searches)
  combine <- function(field) {
    rows <- lapply(indices, function(i) {
      x <- searches[[i]][[field]]
      x$outer <- keys[i]
      x
    })
    x <- do.call(rbind, rows)
    rownames(x) <- NULL
    x
  }
  history <- combine("history")
  validation <- combine("validation")
  selected <- history[history$selected, , drop = FALSE]
  winners <- lapply(searches, function(x) {
    if (!is.null(x$selected)) c(fixed, space$get(x$selected))
  })
  ids <- sort(unique(history$candidate))
  stability <- data.frame(
    candidate = ids,
    attempted = tabulate(match(history$candidate, ids), nbins = length(ids)),
    selected = tabulate(match(selected$candidate, ids), nbins = length(ids))
  )
  stability$selection_rate <- stability$selected / length(searches)
  stability$params <- history$params[match(ids, history$candidate)]
  best <- if (nrow(selected)) ids[which.max(stability$selected)]
  params <- if (!is.null(best)) c(fixed, space$get(best))
  best_score <- if (!is.null(best)) {
    mean(selected$validation_score[selected$candidate == best])
  } else {
    NA_real_
  }
  role <- lapply(plan$inner, function(x) {
    x$role[x$role == "test"] <- "validation"
    x
  })
  final <- lapply(indices, function(i) {
    part <- plan$outer[[i]]
    arms <- list(default = fixed, tuned = winners[[i]])
    fitted <- lapply(names(arms), function(arm) {
      p <- arms[[arm]]
      if (is.null(winners[[i]])) {
        return(list(
          record = data.frame(
            fold = part$fold[1L],
            replicate_id = part$replicate_id[1L],
            seed = part$fold_seed[1L],
            status = "not_run",
            error = "No eligible validation winner.",
            execution_status = "not_run",
            evaluation_status = "not_run",
            elapsed_s = 0,
            fit_time_s = NA_real_,
            peak_memory_mb = NA_real_,
            value = NA_real_,
            utility = NA_real_
          ),
          fit = NULL
        ))
      }
      attempt <- benchmark_trial_record(
        problem,
        part,
        controls,
        p,
        metric,
        list(),
        FALSE
      )
      if (!is.null(attempt$fit)) {
        attempt$fit$provenance$parameter_set <- arm
        attempt$fit$provenance$tuning <- list(
          search = options$search,
          metric = metric,
          validation_hash = rlang::hash(role[[i]]),
          selected = searches[[i]]$selected,
          search_time_s = searches[[i]]$elapsed
        )
        attempt$fit$runs$tuning_time_s <- if (arm == "tuned") {
          searches[[i]]$elapsed
        } else {
          0
        }
      }
      attempt
    })
    names(fitted) <- names(arms)
    rows <- dplyr::bind_rows(
      lapply(fitted, "[[", "record"),
      .id = "parameter_set"
    )
    rows$outer <- keys[i]
    list(results = lapply(fitted, "[[", "fit"), summary = rows)
  })
  names(final) <- keys
  test_summary <- dplyr::bind_rows(lapply(final, "[[", "summary"))
  tests <- lapply(final, "[[", "results")
  peak <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
  search_time <- sum(vapply(searches, "[[", numeric(1), "elapsed"))
  status <- if (!nrow(selected)) {
    "no_selection"
  } else if (all(test_summary$status == "success")) {
    "success"
  } else {
    "partial"
  }
  for (i in indices) {
    if (!is.null(winners[[i]])) {
      winners[[i]] <- benchmark_analysis_params(
        problem,
        winners[[i]],
        plan$outer[[i]]
      )
    }
  }
  if (!is.null(best)) {
    params <- winners[[match(
      selected$outer[match(best, selected$candidate)],
      keys
    )]]
  }
  result <- structure(
    list(
      status = status,
      task = problem$task,
      method = problem$methods,
      metric = metric,
      best_params = params,
      best_params_by_fold = winners,
      best_validation_score = best_score,
      search_history = history,
      validation_results = validation,
      test_results = if (length(tests) == 1L) tests[[1L]] else tests,
      test_summary = test_summary,
      stability = stability,
      split = plan$assignment,
      validation_split = role,
      runtime = list(
        search_time_s = search_time,
        comparison_time_s = sum(test_summary$elapsed_s),
        best_model_fit_time_s = test_summary$fit_time_s[
          test_summary$parameter_set == "tuned"
        ],
        total_time_s = proc.time()[["elapsed"]] - start
      ),
      memory = list(
        search_peak_mb = peak(history$peak_memory_mb),
        comparison_peak_mb = peak(test_summary$peak_memory_mb)
      ),
      provenance = c(
        options,
        list(
          seed = problem$seed,
          dataset = problem$dataset,
          source = problem$source,
          constraints = constraints,
          space_size = space$size,
          search_exhausted = vapply(searches, "[[", logical(1), "exhausted"),
          split_strategy = problem$spec$strategy,
          partition_hash = rlang::hash(plan$assignment),
          decision = "validation_only",
          tie_break = "first_attempt",
          selection_scope = "per_outer_fold",
          recommendation = "modal_validation_winner",
          validation_evidence = problem$args$celltype %||%
            if (
              is.character(problem$args$gold_standard) &&
                length(problem$args$gold_standard) == 1L
            ) {
              problem$args$gold_standard
            } else {
              "held-out evidence"
            },
          validation_hashes = vapply(role, rlang::hash, character(1))
        )
      ),
      schema_version = "1.0"
    ),
    class = c("benchmark_tuning", "list")
  )
  result$provenance$record_hash <- benchmark_tuning_hash(result)
  result
}

#' @rdname TuneBenchmark
#' @param x A tuning record.
#' @param row.names,optional Standard data frame conversion arguments.
#' @export
as.data.frame.benchmark_tuning <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  benchmark_validate_tuning(x)
  if (length(list(...))) {
    stop("Unused tuning export arguments.", call. = FALSE)
  }
  as.data.frame(
    x$search_history,
    row.names = row.names,
    optional = optional
  )
}

#' @rdname TuneBenchmark
#' @export
summary.benchmark_tuning <- function(object, ...) {
  if (length(list(...))) {
    stop("Unused tuning summary arguments.", call. = FALSE)
  }
  benchmark_validate_tuning(object)
  object$test_summary
}

#' @rdname TuneBenchmark
#' @export
print.benchmark_tuning <- function(x, ...) {
  tab <- summary(x)
  cat("<benchmark_tuning>", x$task, x$method, x$status, "\n")
  print(tab, ...)
  invisible(x)
}
