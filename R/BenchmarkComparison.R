benchmark_comparison_rules <- function(x) {
  p <- x$provenance$evaluation_policy %||% list()
  meta <- x$provenance$dataset
  part <- x$provenance$resampling
  fields <- function(keys) p[intersect(keys, names(p))]
  properties <- function(values) {
    sort(unique(unname(as.character(values))), method = "radix")
  }
  geometry <- function(z) {
    if (is.list(z)) {
      z[intersect(
        names(z),
        c("k", "radius", "unit", "resolution", "boundary_tolerance")
      )]
    }
  }
  evidence <- function(z) properties(names(Filter(Negate(is.null), z)))
  task <- x$task
  general <- list(
    contract = x$provenance$metric_contract %||% "historical",
    metric_version = p$metric_version %||% "unknown",
    parameter_set = x$provenance$parameter_set %||% "unspecified",
    resampling = part$strategy %||%
      if (!is.null(meta)) "prepared" else "single",
    split_scope = part$scope %||% "single",
    protocol = part$protocol,
    evidence = part$source_evidence %||% meta$evidence %||% "unspecified"
  )
  details <- switch(
    task,
    annotation = c(
      fields(c(
        "rare_threshold",
        "rare_rule",
        "unassigned_handling",
        "ari_nmi",
        "assignment_source",
        "novelty",
        "calibration_bins",
        "brier",
        "calibration"
      )),
      list(independent = x$provenance$reference$independent)
    ),
    integration = c(
      fields(c(
        "k_graph",
        "perplexity",
        "silhouette",
        "normalized_weights",
        "graph_lisi",
        "embedding_lisi",
        "root_source",
        "hvg_n",
        "trajectory_distance",
        "feature_rule",
        "isolated_label"
      )),
      list(
        representations = properties(p$representation_types),
        components = properties(p$comparison_groups),
        labels = !is.null(p$celltype),
        trajectory = !is.null(x$artifacts$trajectory),
        original = !is.null(x$artifacts$original)
      )
    ),
    spatial_domain = {
      modes <- properties(p$k_mode)
      values <- p$k_supplied[p$k_mode == "fixed_k"]
      list(
        k_mode = modes,
        fixed_k = if (identical(part$k_source, "training")) {
          "training"
        } else if (length(values)) {
          sort(unique(unname(values)))
        },
        metrics = properties(p$metrics),
        matching = p$matching,
        spatial = geometry(p$spatial),
        boundary_matching = p$boundary_matching
      )
    },
    deconvolution = c(
      fields(c(
        "mode",
        "truth_scale",
        "prediction_scale",
        "rare_threshold",
        "missing_celltype_fill",
        "missing_spot",
        "coverage",
        "JSD",
        "celltype_JS_distance",
        "zero_mass"
      )),
      list(celltype_map = x$parameters$celltype_map)
    ),
    grn = c(
      fields(c(
        "directed",
        "candidate_space_source",
        "k_rule",
        "k_requested",
        "denominator",
        "negative_policy",
        "self_loops",
        "duplicate_edges",
        "ap_definition",
        "tie_handling",
        "evidence_ties",
        "prior_handling",
        "response_rule",
        "holdout_source"
      )),
      list(evidence_types = evidence(p$evidence_hashes))
    ),
    ccc = c(
      fields(c(
        "thresh",
        "score_threshold",
        "granularity",
        "has_gold",
        "selection",
        "candidate_space_source",
        "signal_mode",
        "distance_breaks",
        "permutations",
        "null_model",
        "colocalization"
      )),
      list(
        spatial = geometry(p$spatial),
        evidence_types = evidence(p$evidence_hashes)
      )
    ),
    cnv = fields(c(
      "genome",
      "coordinate_system",
      "thresholds",
      "positive",
      "class_map",
      "breakpoint_tolerance",
      "reference_genome",
      "states",
      "universe",
      "breakpoints",
      "overlap",
      "rank_scores"
    )),
    metabolism = c(
      fields(c(
        "scenario",
        "top_k",
        "unit",
        "direction",
        "changed_source",
        "baseline",
        "aggregation",
        "tie_handling",
        "binary"
      )),
      list(
        pathways = properties(x$artifacts$per_feature$feature),
        feature_map = x$parameters$feature_map
      )
    ),
    atac = c(
      fields(c(
        "scenario",
        "genome",
        "coordinate_system",
        "top_k",
        "alpha",
        "min_overlap",
        "matching",
        "score_threshold",
        "k_graph",
        "rare_threshold",
        "dar_group",
        "candidate_space_source",
        "directed",
        "negative_policy",
        "tie_handling",
        "distance_breaks"
      )),
      list(evidence_types = evidence(p$evidence_hashes))
    ),
    multiome = c(
      fields(c(
        "scenario",
        "pairing",
        "top_k",
        "identity_masked",
        "identity_source",
        "tie_handling",
        "query",
        "target",
        "direction",
        "scale",
        "genome",
        "coordinate_system",
        "k_graph",
        "rare_threshold",
        "network_layer",
        "group",
        "directed",
        "distance_breaks",
        "negative_policy",
        "candidate_space_source",
        "layer"
      )),
      list(evidence_types = evidence(p$evidence_hashes))
    ),
    stop("Unknown benchmark task.", call. = FALSE)
  )
  local <- c(
    list(
      dataset_version = meta$dataset_version,
      solution = x$provenance$solution$fingerprint,
      source = meta$dataset_id,
      allocation_hash = part$allocation_hash,
      split = if (is.null(part)) meta$split_checksum,
      spatial_hash = if (is.list(p[["spatial"]])) p[["spatial"]]$hash
    ),
    fields(c(
      "profile_support",
      "candidate_hash",
      "original_candidate_hash",
      "comparison_hash",
      "reference_hash",
      "batch_fingerprint",
      "trajectory_hash",
      "trajectory_root",
      "mapping",
      "excluded_reference_hash",
      "label_hash",
      "feature_map_hash",
      "evidence_hashes"
    ))
  )
  if (task == "multiome" && !is.null(p[["split"]])) {
    local$holdout <- rlang::hash(p[["split"]])
  }
  if (task %in% c("atac", "multiome")) {
    local$profile_groups <- rlang::hash(x$parameters[intersect(
      c("strata", "sample_map", "sample.by"),
      names(x$parameters)
    )])
  }
  if (task == "ccc") {
    local$grouping <- p$group.by
  }
  if (task == "spatial_domain") {
    local$partitions <- p$partition_hash
  }
  if (task == "annotation") {
    local$training_labels <- x$provenance$reference$training_labels
    classes <- Filter(Negate(is.null), p$training_classes)
    if (length(classes)) {
      local$training_classes <- properties(vapply(
        classes,
        function(v) rlang::hash(properties(v)),
        character(1)
      ))
    }
  }
  list(
    shared = c(general, details),
    dataset = list(
      grouping_hash = part$grouping_hash,
      strata_hash = part$strata_hash
    ),
    local = local
  )
}

benchmark_split_method_groups <- function(inputs) {
  parts <- list()
  index <- integer()
  for (i in seq_along(inputs$results)) {
    x <- inputs$results[[i]]
    policy <- x$provenance$evaluation_policy
    groups <- policy$comparison_groups
    if (length(unique(groups)) < 2L || is.null(x$metrics$group_ranking)) {
      parts[[length(parts) + 1L]] <- x
      index <- c(index, i)
      next
    }
    membership <- groups[match(x$runs$method, names(groups))]
    if (
      any(is.na(membership) & x$runs$evaluation_status == "success") ||
        !identical(
          unname(x$metrics$comparison_group),
          unname(groups[x$metrics$method])
        )
    ) {
      stop("Invalid comparison group assignments.", call. = FALSE)
    }
    membership[is.na(membership)] <- "unavailable"
    for (group in unique(membership)) {
      methods <- x$runs$method[membership == group]
      y <- benchmark_filter_methods(x, methods)
      y$metrics$ranking <- y$metrics$group_ranking & group != "unavailable"
      y$metrics$comparable <- y$metrics$group_comparable
      select <- function(value) value[names(value) %in% methods]
      p <- policy
      for (key in intersect(
        names(p),
        c(
          "k_mode",
          "k_supplied",
          "components",
          "representation_types",
          "comparison_groups"
        )
      )) {
        p[[key]] <- select(p[[key]])
      }
      y$parameters$methods <- methods
      for (key in intersect(
        names(y$parameters),
        c("method_params", "k_mode")
      )) {
        y$parameters[[key]] <- select(y$parameters[[key]])
      }
      if (x$task == "spatial_domain") {
        k <- unique(p$k_supplied)
        y$parameters$n_clusters <- p$n_clusters <- if (length(k) == 1L) {
          k[[1L]]
        } else {
          NA_integer_
        }
        if (!is.null(y$artifacts$partitions)) {
          y$artifacts$partitions <- select(y$artifacts$partitions)
          p$partition_hash <- rlang::hash(y$artifacts$partitions)
        }
        y$artifacts$table_hash <- rlang::hash(y$predictions)
        if (length(y$objects)) y$objects <- select(y$objects)
      } else {
        for (key in c(
          "raw_predictions",
          "representation_types",
          "reductions",
          "umaps",
          "isolated_labels",
          "lisi_scores"
        )) {
          if (!is.null(y$artifacts[[key]])) {
            y$artifacts[[key]] <- select(y$artifacts[[key]])
          }
        }
        if (!is.null(y$artifacts$prediction_hash)) {
          y$artifacts$prediction_hash <- rlang::hash(
            y$artifacts$raw_predictions
          )
        }
      }
      y$provenance$metric_values_hash <- benchmark_metric_values_hash(y$metrics)
      y$provenance$evaluation_policy <- p
      y$provenance$diagnostic_hash <- benchmark_diagnostic_hash(y)
      parts[[length(parts) + 1L]] <- validate_benchmark_result(y)
      index <- c(index, i)
    }
  }
  inputs$results <- parts
  inputs$meta <- inputs$meta[index, , drop = FALSE]
  inputs$meta$result_hash <- vapply(parts, benchmark_result_hash, character(1))
  inputs
}

benchmark_comparison_groups <- function(results, meta, conflicts) {
  groups <- list()
  settings <- list()
  dataset_rules <- list()
  local <- list()
  signatures <- list()
  mismatches <- character()
  differ <- function(a, b) {
    if (is.null(a) || is.null(b)) {
      return(character())
    }
    keys <- union(names(a), names(b))
    keys[
      !vapply(
        keys,
        function(k) {
          identical(a[[k]], b[[k]]) ||
            (is.numeric(a[[k]]) &&
              is.numeric(b[[k]]) &&
              isTRUE(all.equal(a[[k]], b[[k]], tolerance = 1e-12)))
        },
        logical(1)
      )
    ]
  }
  for (i in seq_along(results)) {
    x <- results[[i]]
    benchmark_saved_dataset(x)
    benchmark_saved_resampling(x)
    rules <- benchmark_comparison_rules(x)
    mt <- x$metrics
    if (
      length(x$provenance$metric_contract) &&
        !identical(x$provenance$metric_contract, benchmark_schema_version())
    ) {
      stop(
        "Unknown metric contract. Re-evaluate this result with the current evaluator.",
        call. = FALSE
      )
    }
    labels <- unique(as.character(mt$metric))
    ids <- match(labels, mt$metric)
    keys <- c("direction", "target", "category", "comparable", "ranking")
    defs <- stats::setNames(
      lapply(ids, function(j) {
        lapply(mt[intersect(keys, names(mt))], function(z) z[[j]])
      }),
      labels
    )
    receipt <- x$provenance$resampling
    partition <- if (identical(receipt$strategy, "custom")) {
      meta$round_id[i]
    } else {
      receipt$allocation_hash %||% receipt$partition_hash
    }
    dataset <- meta$dataset[i]
    source <- rlang::hash(list(
      meta$dataset[i],
      meta$sample_id[i],
      partition,
      meta$fold[i]
    ))
    selected <- NULL
    for (j in seq_along(groups)) {
      mismatch <- union(
        differ(settings[[j]], rules$shared),
        differ(local[[j]][[source]], rules$local)
      )
      mismatch <- union(
        mismatch,
        differ(dataset_rules[[j]][[dataset]], rules$dataset)
      )
      common <- intersect(labels, names(signatures[[j]]))
      for (m in common) {
        fields <- differ(signatures[[j]][[m]], defs[[m]])
        if (length(fields)) mismatch <- union(mismatch, paste0(m, ".", fields))
      }
      if (!length(mismatch)) {
        selected <- j
        break
      }
      mismatches <- union(mismatches, mismatch)
    }
    if (is.null(selected)) {
      if (length(groups) && conflicts == "error") {
        stop(
          "Incompatible benchmark conditions in result ",
          i,
          ": ",
          paste(mismatches, collapse = ", "),
          ". Use conflicts = 'split' for separate summaries.",
          call. = FALSE
        )
      }
      selected <- length(groups) + 1L
      groups[[selected]] <- integer()
      settings[[selected]] <- rules$shared
      local[[selected]] <- list()
      dataset_rules[[selected]] <- list()
      signatures[[selected]] <- list()
    }
    groups[[selected]] <- c(groups[[selected]], i)
    dataset_rules[[selected]][[dataset]] <- rules$dataset
    local[[selected]][[source]] <- rules$local
    signatures[[selected]][labels] <- defs
  }
  list(groups = groups, rules = settings, conflicts = mismatches)
}

benchmark_group_rows <- function(df, fields) {
  parts <- lapply(df[fields], function(x) match(x, unique(x)))
  key <- do.call(paste, c(unname(parts), list(sep = "/")))
  unname(split(seq_len(nrow(df)), factor(key, levels = unique(key))))
}

benchmark_result_hash <- function(x) {
  rlang::hash(list(x$task, x$provenance, x$parameters, x$runs, x$metrics))
}

benchmark_metric_observed <- function(mt) {
  is.finite(mt$value) &
    (mt$status %||% "success") == "success" &
    (mt$execution_status %||% "success") == "success" &
    (mt$evaluation_status == "success" |
      ((mt$category %||% "") == "efficiency" &
        mt$evaluation_status == "not_run"))
}

benchmark_legacy_design <- function(x, results, saved) {
  runs <- x$runs
  mt <- x$metrics_long
  fail <- function() {
    stop(
      "Ambiguous historical collection. Combine the individual results with explicit assignments.",
      call. = FALSE
    )
  }
  if (
    !is.data.frame(runs) ||
      !all(c("method", "dataset", "seed", "status") %in% names(runs)) ||
      !is.data.frame(mt) ||
      !all(c("method", "dataset", "seed", "metric", "value") %in% names(mt))
  ) {
    fail()
  }
  groups <- benchmark_group_rows(runs, c("dataset", "seed"))
  if (length(groups) != length(results)) {
    fail()
  }
  index <- vapply(
    results,
    function(obj) {
      candidate <- vapply(
        groups,
        function(i) {
          r <- runs[i, , drop = FALSE]
          if (
            !setequal(r$method, obj$runs$method) || nrow(r) != nrow(obj$runs)
          ) {
            return(FALSE)
          }
          j <- match(r$method, obj$runs$method)
          for (key in intersect(
            c("runtime_s", "peak_memory_mb", "status"),
            intersect(names(r), names(obj$runs))
          )) {
            if (
              !isTRUE(all.equal(
                r[[key]],
                obj$runs[[key]][j],
                check.attributes = FALSE
              ))
            ) {
              return(FALSE)
            }
          }
          m <- mt[
            mt$dataset == r$dataset[1L] & mt$seed == r$seed[1L],
            ,
            drop = FALSE
          ]
          recorded <- obj$metrics
          lookup <- function(data) paste(data$method, data$metric, sep = "\r")
          k <- match(lookup(recorded), lookup(m))
          all(!is.na(k)) &&
            isTRUE(all.equal(
              m$value[k],
              recorded$value,
              check.attributes = FALSE
            ))
        },
        logical(1)
      )
      if (sum(candidate) != 1L) {
        fail()
      }
      groups[[which(candidate)]][1L]
    },
    integer(1)
  )
  if (anyDuplicated(index)) {
    fail()
  }
  saved$dataset_label <- as.character(runs$dataset[index])
  saved$dataset <- ifelse(
    is.na(saved$dataset),
    saved$dataset_label,
    saved$dataset
  )
  saved$seed <- as.character(runs$seed[index])
  saved$result_hash <- vapply(results, benchmark_result_hash, character(1))
  saved
}

benchmark_collection_inputs <- function(
  results,
  task,
  dataset,
  seed,
  sample_id,
  fold,
  replicate_id
) {
  if (
    benchmark_is_result(results) || inherits(results, "benchmark_collection")
  ) {
    results <- list(results)
  }
  n <- length(results)
  counts <- vapply(
    results,
    function(x) {
      if (!inherits(x, "benchmark_collection")) {
        return(1L)
      }
      if (!is.null(x$table_hash) || !is.null(x$design_hash)) {
        benchmark_checked_collection(x)
      }
      length(x$results)
    },
    integer(1)
  )
  if (any(counts < 1L)) {
    stop("Cannot combine empty collections.", call. = FALSE)
  }
  raw <- do.call(
    c,
    unname(lapply(results, function(x) {
      if (inherits(x, "benchmark_collection")) unname(x$results) else list(x)
    }))
  )
  normalized <- lapply(raw, function(x) {
    result <- benchmark_get_result(x, task = task)
    if (benchmark_is_result(x)) result else benchmark_strip_object(result)
  })
  tasks <- unique(vapply(normalized, "[[", character(1), "task"))
  if (length(tasks) != 1L) {
    stop("All combined benchmark results must share one task.", call. = FALSE)
  }
  id <- function(x, field, default) {
    if (is.null(x)) {
      return(default)
    }
    if (
      !is.atomic(x) ||
        !is.null(dim(x)) ||
        length(x) != n ||
        anyNA(x) ||
        any(!nzchar(trimws(as.character(x))))
    ) {
      stop(
        field,
        " must be a non-empty vector matching the length of results.",
        call. = FALSE
      )
    }
    rep(as.character(x), counts)
  }
  values <- function(f) {
    unname(vapply(
      normalized,
      function(x) as.character(f(x) %||% NA_character_),
      character(1)
    ))
  }
  labels <- names(results)
  if (!is.null(labels)) {
    empty <- is.na(labels) | !nzchar(trimws(labels))
    labels[empty] <- make.unique(c(
      labels[!empty],
      paste0("Dataset_", which(empty))
    ))[
      sum(!empty) + seq_len(sum(empty))
    ]
  }
  datasets <- values(function(x) {
    x$provenance$dataset$dataset_id %||%
      x$provenance$resampling$source %||%
      x$provenance$resampling$dataset
  })
  version <- values(function(x) {
    x$provenance$dataset$dataset_version %||%
      x$provenance$resampling$source_version
  })
  saved <- data.frame(
    dataset = datasets,
    dataset_version = version,
    fold = values(function(x) x$provenance$resampling$fold),
    replicate_id = values(function(x) x$provenance$resampling$replicate_id),
    partition_hash = values(function(x) x$provenance$resampling$partition_hash),
    sample_id = values(function(x) {
      p <- x$provenance$resampling
      if (
        isTRUE(p$strategy %in% c("leave_one_donor_out", "leave_one_sample_out"))
      ) {
        part <- x$artifacts$resampling
        group <- unique(as.character(part$group[part$role == "test"]))
        if (length(group) == 1L) return(group)
      }
      NULL
    }),
    stringsAsFactors = FALSE
  )
  ds <- paste0("Dataset_", rep(seq_len(n), counts))
  input <- values(function(x) x$provenance$input$identifiers)
  same <- !is.na(input) & is.na(datasets)
  ds[same] <- ds[match(input[same], input)]
  meta <- saved
  meta$dataset_label <- id(
    dataset %||% labels,
    "dataset",
    ifelse(is.na(datasets), ds, datasets)
  )
  meta$dataset <- ifelse(is.na(datasets), meta$dataset_label, datasets)
  meta$sample_id <- id(sample_id, "sample_id", saved$sample_id)
  meta$fold <- id(fold, "fold", saved$fold)
  meta$replicate_id <- id(replicate_id, "replicate_id", saved$replicate_id)
  meta$seed <- id(seed, "seed", values(function(x) x$parameters$seed))
  meta$parameter_set <- values(function(x) {
    x$provenance$parameter_set %||% "unspecified"
  })
  meta$round_id <- values(function(x) x$provenance$resampling$round_id)
  meta$allocation_hash <- values(function(x) {
    x$provenance$resampling$allocation_hash
  })
  for (i in which(vapply(
    results,
    inherits,
    logical(1),
    "benchmark_collection"
  ))) {
    source <- results[[i]]$design
    rows <- which(rep(seq_along(counts), counts) == i)
    if (is.null(source) && is.null(results[[i]]$design_hash)) {
      source <- benchmark_legacy_design(
        results[[i]],
        normalized[rows],
        saved[rows, , drop = FALSE]
      )
    } else if (!identical(rlang::hash(source), results[[i]]$design_hash)) {
      stop("The recorded collection design has changed.", call. = FALSE)
    }
    if (
      !is.data.frame(source) ||
        nrow(source) != length(rows) ||
        !all(c("partition_hash", "result_hash") %in% names(source)) ||
        !identical(
          as.character(source$partition_hash),
          saved$partition_hash[rows]
        ) ||
        !identical(
          as.character(source$result_hash),
          vapply(normalized[rows], benchmark_result_hash, character(1))
        )
    ) {
      stop(
        "Collection design does not match its results. Combine the individual results with their original assignments.",
        call. = FALSE
      )
    }
    for (field in c(
      "dataset",
      "dataset_label",
      "sample_id",
      "fold",
      "replicate_id",
      "seed"
    )) {
      given <- switch(
        field,
        dataset = dataset %||% labels,
        dataset_label = dataset %||% labels,
        sample_id = sample_id,
        fold = fold,
        replicate_id = replicate_id,
        seed = seed
      )
      if (is.null(given)) meta[[field]][rows] <- as.character(source[[field]])
    }
  }
  for (field in c("dataset", "sample_id", "fold", "replicate_id")) {
    locked <- !is.na(saved[[field]])
    if (
      any(!is.na(datasets) & !is.na(meta[[field]]) & !locked) ||
        any(locked & (is.na(meta[[field]]) | meta[[field]] != saved[[field]]))
    ) {
      stop(
        "Cannot override a recorded dataset, biological sample or fold with ",
        field,
        " labels.",
        call. = FALSE
      )
    }
  }
  meta$result_hash <- vapply(normalized, benchmark_result_hash, character(1))
  recorded <- vapply(
    normalized,
    function(x) !is.null(x$provenance$producer),
    logical(1)
  )
  units <- unique(meta[
    recorded,
    c("result_hash", "dataset", "sample_id"),
    drop = FALSE
  ])
  if (anyDuplicated(units$result_hash)) {
    stop(
      "The same saved result cannot identify different independent datasets or biological samples.",
      call. = FALSE
    )
  }
  meta$replicate_id[is.na(meta$replicate_id) & !is.na(meta$fold)] <- "1"
  meta$round_id[is.na(meta$round_id)] <- meta$replicate_id[is.na(meta$round_id)]
  for (idx in benchmark_group_rows(
    meta,
    c("dataset", "sample_id", "round_id", "fold")
  )) {
    none <- idx[is.na(meta$seed[idx])]
    if (length(none)) {
      free <- setdiff(as.character(seq_along(idx)), meta$seed[idx])
      meta$seed[none] <- free[seq_along(none)]
    }
  }
  meta$round_id[is.na(meta$round_id)] <- meta$replicate_id[is.na(meta$round_id)]
  list(task = tasks, results = normalized, meta = meta)
}

benchmark_collection_records <- function(results, meta) {
  records <- lapply(seq_along(results), function(i) {
    x <- results[[i]]
    runs <- x$runs
    mt <- x$metrics
    dims <- x$provenance$input_dimensions
    runs$input_size <- dims$n_cells %||%
      dims$n_spots %||%
      dims$n_truth_units %||%
      NA_integer_
    runs$n_features <- dims$n_features %||% NA_integer_
    runs$reason <- runs$reason %||% ""
    runs$reported_seed <- runs[["seed"]]
    runs$timing_scope <- x$provenance$timing_scope %||% "unknown"
    runs$execution <- x$provenance$original_execution %||%
      x$provenance$execution %||%
      "unknown"
    runs$requested_seed <- runs$requested_seed %||%
      x$parameters$seed %||%
      NA_integer_
    runs$effective_seed <- runs$effective_seed %||% NA_integer_
    runs$backend_seed <- runs$backend_seed %||% NA_integer_
    runs$seed_source <- runs$seed_source %||% "unknown"
    runs$execution_status <- runs$execution_status %||% runs$status
    runs$evaluation_status <- runs$evaluation_status %||%
      ifelse(runs$status == "success", "success", "not_run")
    extra <- list()
    for (field in c("runtime_s", "peak_memory_mb")) {
      if (!field %in% mt$metric && any(is.finite(runs[[field]]))) {
        extra[[field]] <- data.frame(
          method = runs$method,
          metric = field,
          value = runs[[field]],
          direction = "lower",
          target = NA_real_,
          category = "efficiency",
          comparable = TRUE,
          ranking = FALSE,
          status = runs$status,
          evaluation_status = ifelse(
            is.finite(runs[[field]]),
            "success",
            "unscorable"
          )
        )
      }
    }
    if (length(extra)) {
      mt <- dplyr::bind_rows(c(list(mt), extra))
    }
    if (nrow(mt)) {
      idx <- match(mt$method, runs$method)
      for (field in c(
        "requested_seed",
        "effective_seed",
        "backend_seed",
        "seed_source",
        "execution_status",
        "status",
        "timing_scope",
        "execution"
      )) {
        mt[[field]] <- runs[[field]][idx]
      }
      mt$evaluation_status <- mt$evaluation_status %||%
        ifelse(is.finite(mt$value), "success", "unscorable")
      mt$run_evaluation_status <- runs$evaluation_status[idx]
      mt$input_size <- runs$input_size[idx]
      mt$n_features <- runs$n_features[idx]
      mt$reason <- runs$reason[idx]
      mt$n_evaluated <- mt$n_evaluated %||% NA_integer_
      if (isTRUE(x$provenance[["legacy"]])) {
        mt$comparable <- mt$ranking <- FALSE
      }
      mt$utility <- NA_real_
      for (rows in benchmark_group_rows(mt, "metric")) {
        d <- mt$direction[rows[1L]]
        if (isTRUE(mt$comparable[rows[1L]]) && !is.na(d)) {
          mt$utility[rows] <- benchmark_metric_utility(
            mt$value[rows],
            d,
            mt$target[rows[1L]]
          )
        }
      }
      mt$usable <- benchmark_metric_observed(mt) &
        (mt$category == "efficiency" |
          !mt$ranking |
          runs$evaluation_status[idx] %in% c("success", "partial"))
    }
    for (nm in names(meta)) {
      runs[[nm]] <- rep(meta[[nm]][i], nrow(runs))
      mt[[nm]] <- rep(meta[[nm]][i], nrow(mt))
    }
    runs$task <- rep(x$task, nrow(runs))
    mt$task <- rep(x$task, nrow(mt))
    list(runs = runs, metrics = mt)
  })
  combine <- function(key) {
    out <- dplyr::bind_rows(lapply(records, "[[", key))
    rownames(out) <- NULL
    out
  }
  list(runs = combine("runs"), metrics = combine("metrics"))
}
