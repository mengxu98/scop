benchmark_validation_splits <- function(
  problem,
  outer,
  validation_split,
  nested
) {
  if (any(outer$role == "validation")) {
    if (!is.null(validation_split)) {
      stop("The outer split already supplies validation units.", call. = FALSE)
    }
    inner <- outer[outer$role %in% c("train", "validation"), , drop = FALSE]
    inner$role[inner$role == "validation"] <- "test"
    inner$fold <- inner$replicate_id <- 1L
    inner$fold_seed <- benchmark_seed_offset(outer$fold_seed[1L], 1L)
    rownames(inner) <- NULL
    return(inner)
  }
  refs <- problem$args$.fixed_reference
  if (length(refs)) {
    pool <- outer$unit_id[outer$development]
    problem$args$.fixed_reference <- outer$unit_id[outer$role == "train"]
  } else {
    pool <- outer$unit_id[outer$role == "train"]
  }
  groups <- stats::setNames(outer$group, outer$unit_id)
  n <- length(unique(groups[pool]))
  if (n < 2L) {
    stop(
      "Reserve at least two independent training units or supply validation data.",
      call. = FALSE
    )
  }
  if (is.null(validation_split)) {
    if (problem$task == "grn") {
      validation_split <- list(strategy = "held_out_tf", k = min(3L, n))
    } else if (problem$spec$strategy == "spatial_block") {
      validation_split <- list(
        strategy = "spatial_block",
        k = min(3L, n),
        group.by = groups,
        coordinates = problem$spec$coordinates,
        slice = problem$spec$slice,
        buffer = problem$spec$buffer
      )
    } else if (nested) {
      validation_split <- list(
        strategy = "kfold",
        k = min(3L, n),
        strata = problem$spec$strata
      )
    } else {
      validation_split <- list(
        strategy = "random",
        strata = problem$spec$strata
      )
    }
  }
  spec <- benchmark_split_options(validation_split)
  if (
    problem$spec$strategy == "spatial_block" && !is.null(problem$spec$buffer)
  ) {
    if (spec$strategy == "kfold") {
      spec$strategy <- "spatial_block"
    }
    if (
      spec$strategy != "spatial_block" ||
        (!is.null(spec$buffer) && spec$buffer < problem$spec$buffer)
    ) {
      stop("Keep the spatial buffer for inner validation.", call. = FALSE)
    }
    spec$buffer <- spec$buffer %||% problem$spec$buffer
    for (key in c("coordinates", "slice")) {
      if (
        !is.null(spec[[key]]) && !identical(spec[[key]], problem$spec[[key]])
      ) {
        stop("Use the original spatial coordinates and slice.", call. = FALSE)
      }
      spec[[key]] <- problem$spec[[key]]
    }
  }
  if (
    is.null(spec$group.by) &&
      !startsWith(spec$strategy, "leave_one_") &&
      is.null(spec$block_size)
  ) {
    spec$group.by <- groups
  }
  inner <- benchmark_make_splits(
    problem$object,
    problem$task,
    problem$args,
    spec,
    benchmark_seed_offset(outer$fold_seed[1L], 1L),
    pool
  )
  for (idx in benchmark_split_rows(inner)) {
    sub <- inner[idx, , drop = FALSE]
    if (any(sub$role == "validation")) {
      stop(
        "Use train and test roles for the inner validation split.",
        call. = FALSE
      )
    }
    benchmark_check_assignment(sub, unique(inner$unit_id), groups)
    if (!all(sub$unit_id %in% c(pool, outer$unit_id[outer$role == "train"]))) {
      stop("Outer test units cannot be used during selection.", call. = FALSE)
    }
  }
  inner
}

benchmark_tuning_plan <- function(
  object,
  task,
  method,
  args,
  split,
  validation_split,
  seed,
  nested
) {
  if (inherits(object, "benchmark_data")) {
    seed <- seed %||% object$metadata$seed
    task <- task %||% object$task
  }
  if (is.null(task)) {
    stop("Choose a benchmark task.", call. = FALSE)
  }
  task <- benchmark_normalize_task(task)
  fixed <- inherits(object, "benchmark_data") &&
    task == "annotation" &&
    is.null(split)
  if (is.null(split)) {
    split <- if (task == "grn") {
      "held_out_tf"
    } else if (nested && !fixed) {
      "kfold"
    } else {
      "random"
    }
  }
  problem <- benchmark_resampling_problem(
    object,
    task,
    method,
    args,
    split,
    seed
  )
  seed <- problem$seed
  benchmark_assert_number(
    seed,
    "seed",
    integer = TRUE,
    lower = 0,
    upper = .Machine$integer.max
  )
  if (fixed) {
    part <- object$split
    part$group <- part$unit_id
    if (!is.null(problem$spec$group.by)) {
      part$group <- as.character(benchmark_unit_vector(
        problem$spec$group.by,
        part$unit_id,
        "group.by",
        object$samples
      ))
      benchmark_check_assignment(
        part,
        part$unit_id,
        stats::setNames(part$group, part$unit_id)
      )
    }
    part$replicate_id <- part$fold <- 1L
    part$fold_seed <- as.integer(seed)
    args$group.by <- NULL
    if (
      any(part$role == "validation") && !nested && is.null(validation_split)
    ) {
      problem$validation <- object$validation
    } else {
      part$role[part$role == "validation"] <- "excluded"
    }
    problem$fixed <- object
    problem$fixed_args <- args
    problem$spec$strategy <- "prepared"
  } else {
    part <- benchmark_make_splits(
      problem$object,
      task,
      problem$args,
      problem$spec,
      seed
    )
  }
  keys <- benchmark_split_rows(part)
  outer <- lapply(keys, function(i) part[i, , drop = FALSE])
  inner <- lapply(outer, function(f) {
    benchmark_validation_splits(problem, f, validation_split, nested)
  })
  list(problem = problem, assignment = part, outer = outer, inner = inner)
}

benchmark_trial_fit <- function(
  problem,
  part,
  controls,
  parameters,
  validation
) {
  fixed <- !is.null(problem$fixed)
  method_params <- if (length(parameters)) {
    stats::setNames(list(parameters), problem$methods)
  }
  if (!fixed || (validation && is.null(problem$validation))) {
    return(benchmark_fit_fold(problem, part, controls, params = method_params))
  }
  input <- problem$fixed
  controls$seed <- part$fold_seed[1L]
  if (validation) {
    input$object <- problem$validation$object
    input$arguments$gold_standard <- problem$validation$gold_standard
    input$validation <- NULL
    input$samples <- input$samples[
      match(part$unit_id, input$samples$unit_id),
      ,
      drop = FALSE
    ]
    input$samples$role <- part$role
    input$split <- part[c("unit_id", "role")]
    input$metadata$public_comparison <- FALSE
    input$metadata$evidence <- "validation"
    input$metadata$split_checksum <- digest::digest(
      input$split,
      algo = "sha256",
      serializeVersion = 2L
    )
    input$metadata$checksum <- benchmark_data_checksum(input)
  }
  args <- problem$fixed_args
  args$method_params <- method_params
  do.call(
    RunBenchmark,
    c(list(object = input, methods = problem$methods), controls, args)
  )
}

benchmark_analysis_params <- function(problem, params, part) {
  method <- problem$methods
  key <- result_method_key(problem$task, method)
  candidates <- names(problem$defaults)
  for (name in candidates) {
    if (identical(key, result_method_key(problem$task, name))) {
      preset <- problem$defaults[[name]]
      params <- c(preset[setdiff(names(preset), names(params))], params)
    }
  }
  if (problem$task == "annotation" && key == "knnpredict") {
    shared <- intersect(names(problem$args), names(formals(RunKNNPredict)))
    params <- c(params, problem$args[setdiff(shared, names(params))])
    if (is.null(params$feature_source)) params$feature_source <- "ref"
  }
  if (problem$task == "spatial_domain") {
    canonical <- benchmark_spatial_method(method)
    if (
      canonical != "BANKSY" && !any(c("n_clusters", "q") %in% names(params))
    ) {
      k <- problem$args$n_clusters
      if (is.null(k)) {
        labels <- benchmark_split_labels(
          problem$object,
          problem$task,
          problem$args
        )
        k <- length(unique(stats::na.omit(labels[part$unit_id[
          part$role == "train"
        ]])))
      }
      params[[
        if (canonical == "BayesSpace") "q" else "n_clusters"
      ]] <- as.integer(k)
    }
  }
  params
}

benchmark_tuning_hash <- function(x) {
  x$provenance$record_hash <- NULL
  rlang::hash(x)
}

benchmark_validate_tuning <- function(x) {
  if (
    !inherits(x, "benchmark_tuning") ||
      !identical(x$provenance$record_hash, benchmark_tuning_hash(x)) ||
      !identical(rlang::hash(x$split), x$provenance$partition_hash) ||
      !identical(
        vapply(x$validation_split, rlang::hash, character(1)),
        x$provenance$validation_hashes
      )
  ) {
    stop(
      "The saved tuning record or assignment tables have changed.",
      call. = FALSE
    )
  }
  invisible(x)
}
