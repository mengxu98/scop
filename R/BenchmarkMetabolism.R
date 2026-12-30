benchmark_metabolism_output <- function(entry) {
  if (!is.list(entry)) {
    stop(
      "Provide the original metabolic result with named scores, flux or balance.",
      call. = FALSE
    )
  }
  scores <- entry[["scores"]]
  ids <- entry[["pathway_ids"]]
  if (!is.null(scores) && !is.null(ids)) {
    rownames(scores) <- ids
  }
  list(
    activity = scores %||% entry[["activity"]],
    flux = entry[["flux"]],
    balance = entry[["balance"]],
    input_sizes = entry[["input_sizes"]],
    matched_sizes = entry[["matched_sizes"]],
    gene_set_hash = entry[["parameters"]][["gene_set_hash"]],
    input_summary = entry[["input_summary"]],
    residual = entry[["residual"]],
    db = entry[["db"]],
    method = entry[["method"]],
    unit = entry[["unit"]]
  )
}

benchmark_metabolism_scenario <- function(scenario) {
  validate_scalar_string(scenario, "scenario")
  switch(
    tolower(scenario),
    pathway = ,
    pathway_activity = ,
    activity = "activity",
    flux = ,
    metabolic_flux = "flux",
    balance = ,
    metabolite_balance = "balance",
    stop("Choose activity, flux or balance for metabolism.", call. = FALSE)
  )
}

benchmark_metabolism_matrix <- function(x, scenario) {
  if (is.list(x) && !is.data.frame(x)) {
    if (
      !is.null(x[["scenario"]]) &&
        benchmark_metabolism_scenario(x[["scenario"]]) != scenario
    ) {
      stop("Metabolic scenarios differ.", call. = FALSE)
    }
    x <- x[[scenario]] %||% if (scenario == "activity") x[["scores"]]
  }
  if (is.null(x)) {
    stop(
      "Missing predictions or measurements for metabolic ",
      scenario,
      ".",
      call. = FALSE
    )
  }
  benchmark_numeric_matrix(x, paste("metabolic", scenario), TRUE)
}

benchmark_metabolism_changes <- function(
  aligned,
  contrasts,
  baseline,
  changed,
  top_k
) {
  x <- aligned$x
  y <- aligned$full_truth[, aligned$units, drop = FALSE]
  if (!is.null(contrasts) && !is.null(baseline)) {
    stop("Choose either contrasts or a baseline.", call. = FALSE)
  }
  if (!is.null(contrasts)) {
    pair <- benchmark_profile_pairs(
      contrasts,
      aligned$all_units,
      c("case", "control")
    )
    pair <- pair[
      pair$case %in% colnames(x) & pair$control %in% colnames(x),
      ,
      drop = FALSE
    ]
    if (!nrow(pair)) {
      stop("No complete contrasts in these predictions.", call. = FALSE)
    }
    delta <- function(z) {
      result <- z[, pair$case, drop = FALSE] - z[, pair$control, drop = FALSE]
      colnames(result) <- paste(pair$case, pair$control, sep = " vs ")
      if (anyDuplicated(colnames(result))) {
        stop("Ambiguous contrast names.", call. = FALSE)
      }
      result
    }
    x <- delta(x)
    y <- delta(y)
  } else if (!is.null(baseline)) {
    benchmark_assert_number(baseline, "baseline")
    x <- x - baseline
    y <- y - baseline
  }
  signed <- !is.null(contrasts) || !is.null(baseline)
  if (!is.null(changed)) {
    changed <- benchmark_numeric_matrix(changed, "known pathway changes", TRUE)
    if (
      !all(rownames(y) %in% rownames(changed)) ||
        !all(colnames(x) %in% colnames(changed)) ||
        any(!matrix_values(changed) %in% c(0, 1))
    ) {
      stop(
        "Supply known binary changes aligned to features and comparisons.",
        call. = FALSE
      )
    }
    changed <- changed[rownames(y), colnames(x), drop = FALSE]
  }
  observed <- match(rownames(x), rownames(y))
  details <- lapply(seq_len(ncol(x)), function(j) {
    p <- as.numeric(x[, j])
    full <- as.numeric(y[, j])
    ref <- full[observed]
    active <- ref != 0
    score <- if (signed) abs(p) else p
    target <- if (signed) abs(full) else full
    pos <- if (!is.null(changed)) as.logical(changed[, j])
    ranks <- if (!is.null(pos) && length(p) == length(full)) {
      benchmark_binary_ranking(score, pos[observed])
    }
    true_weights <- if (!is.null(pos)) {
      as.numeric(pos)
    } else {
      benchmark_top_weights(target, top_k)
    }
    k <- min(top_k, length(full))
    supported <- sum(true_weights)
    data.frame(
      comparison = colnames(x)[j],
      n = length(p),
      k = k,
      positives = supported,
      direction = if (signed && any(active)) {
        mean(sign(p[active]) == sign(ref[active]))
      } else {
        NA_real_
      },
      recovery = if (
        supported &&
          k < length(full) &&
          (is.null(pos) || supported < length(full))
      ) {
        sum(benchmark_top_weights(score, top_k) * true_weights[observed]) /
          supported
      } else {
        NA_real_
      },
      spearman = benchmark_pair_correlation(p, ref, "spearman"),
      AUROC = if (length(ranks)) ranks[1L] else NA_real_,
      AUPRC = if (length(ranks)) ranks[2L] else NA_real_,
      row.names = NULL
    )
  })
  details <- do.call(rbind, details)
  values <- c(top_k_recovery = benchmark_mean_defined(details$recovery))
  n <- sum(is.finite(details$recovery))
  if (signed) {
    values <- c(
      values,
      direction_agreement = benchmark_mean_defined(details$direction)
    )
    n <- c(n, sum(is.finite(details$direction)))
  }
  if (!is.null(contrasts)) {
    values <- c(
      values,
      change_spearman = benchmark_mean_defined(details$spearman)
    )
    n <- c(n, sum(is.finite(details$spearman)))
  }
  if (!is.null(changed)) {
    values <- c(
      values,
      AUROC = benchmark_mean_defined(details$AUROC),
      AUPRC = benchmark_mean_defined(details$AUPRC)
    )
    n <- c(n, sum(is.finite(details$AUROC)), sum(is.finite(details$AUPRC)))
  }
  total <- if (!is.null(contrasts)) {
    nrow(contrasts)
  } else {
    length(aligned$all_units)
  }
  list(
    observations = rbind(
      benchmark_observations(values, n, category = "recovery"),
      benchmark_observations(
        c(comparison_coverage = nrow(details) / total),
        total,
        category = "completeness",
        ranking = FALSE
      )
    ),
    comparisons = details
  )
}

benchmark_evaluate_metabolism <- function(
  fits,
  gold_standard,
  context,
  skip_failed = TRUE,
  scenario = "activity",
  top_k = 10L,
  sample_map = NULL,
  strata = NULL,
  replicate_pairs = NULL,
  contrasts = NULL,
  feature_map = NULL,
  changed = NULL,
  baseline = NULL
) {
  scenario <- benchmark_metabolism_scenario(scenario)
  benchmark_assert_number(top_k, "top_k", lower = 1, integer = TRUE)
  truth <- benchmark_metabolism_matrix(gold_standard, scenario)
  unit <- attr(truth, "unit", exact = TRUE)
  changed_source <- if (!is.null(changed)) "argument" else "reference"
  if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
    unit <- gold_standard[["unit"]] %||% unit
    if (is.null(changed)) changed <- gold_standard[["changed"]]
  }
  if (!is.null(unit)) {
    validate_scalar_string(unit, "unit")
  }
  if (!is.null(contrasts)) {
    benchmark_profile_pairs(contrasts, colnames(truth), c("case", "control"))
  }
  if (!is.null(replicate_pairs)) {
    benchmark_profile_pairs(replicate_pairs, colnames(truth))
  }
  if (!is.null(strata)) {
    strata <- benchmark_unit_vector(strata, colnames(truth), "strata")
  }
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      mat <- benchmark_metabolism_matrix(value, scenario)
      info <- if (is.list(value) && !is.data.frame(value)) value else list()
      predicted_unit <- info[["unit"]] %||% attr(mat, "unit", exact = TRUE)
      if (!is.null(predicted_unit)) {
        validate_scalar_string(predicted_unit, "unit")
      }
      if (scenario != "activity" && !identical(predicted_unit, unit)) {
        stop(
          "Measurement units must agree before evaluating metabolic flux or balance.",
          call. = FALSE
        )
      }
      a <- benchmark_profile_align(mat, truth, sample_map, feature_map)
      tab <- benchmark_profile_tables(a, strata = strata)
      change <- benchmark_metabolism_changes(
        a,
        contrasts,
        baseline,
        changed,
        top_k
      )
      out <- list(
        support_hash = a$support_hash,
        per_feature = tab$feature,
        per_sample = tab$unit,
        per_stratum = tab$by_group,
        comparisons = change$comparisons,
        n_expected = ncol(truth),
        n_evaluated = ncol(a$x)
      )
      rows <- list(
        a$coverage,
        change$observations,
        benchmark_observations(
          c(
            feature_spearman = benchmark_mean_defined(tab$feature$Spearman),
            sample_spearman = benchmark_mean_defined(tab$unit$Spearman)
          ),
          c(
            sum(is.finite(tab$feature$Spearman)),
            sum(is.finite(tab$unit$Spearman))
          ),
          category = scenario
        )
      )
      if (scenario != "activity") {
        rows$measurements <- benchmark_observations(
          c(
            feature_pearson = benchmark_mean_defined(tab$feature$Pearson),
            RMSE = sqrt(mean(tab$feature$RMSE^2)),
            MAE = mean(tab$feature$MAE)
          ),
          c(sum(is.finite(tab$feature$Pearson)), length(a$x), length(a$x)),
          c("higher", "lower", "lower"),
          scenario
        )
      }
      if (!is.null(replicate_pairs)) {
        out$replicates <- benchmark_profile_replicates(
          a$x,
          replicate_pairs,
          colnames(truth)
        )
        r <- out$replicates$correlation
        rows$replicates <- benchmark_observations(
          c(replicate_correlation = benchmark_mean_defined(r)),
          sum(is.finite(r)),
          category = "reproducibility",
          ranking = FALSE
        )
      }
      if (
        scenario == "activity" &&
          length(info$input_sizes) &&
          length(info$matched_sizes)
      ) {
        full <- info$input_sizes
        used <- info$matched_sizes
        if (
          is.null(names(full)) ||
            anyDuplicated(names(full)) ||
            !is.numeric(full) ||
            any(!is.finite(full) | full <= 0) ||
            is.null(names(used)) ||
            anyDuplicated(names(used)) ||
            !is.numeric(used) ||
            any(!is.finite(used) | used < 0)
        ) {
          stop("Invalid input and matched gene set sizes.", call. = FALSE)
        }
        n <- used[names(full)]
        n[is.na(n)] <- 0
        if (any(n > full) && is.null(info$db)) {
          stop("Matched genes exceed input gene set sizes.", call. = FALSE)
        }
        scored <- names(full) %in% rownames(mat)
        out$gene_sets <- data.frame(
          pathway = names(full),
          input = unname(full),
          matched = unname(n),
          scored = scored,
          coverage = unname(ifelse(n <= full, n / full, NA_real_)),
          row.names = NULL
        )
        rows$gene_sets <- benchmark_observations(
          c(
            gene_set_coverage = mean(scored),
            gene_coverage = if (all(n <= full)) {
              sum(n[scored]) / sum(full)
            } else {
              NA_real_
            }
          ),
          c(length(full), sum(full)),
          category = "completeness",
          ranking = FALSE
        )
      }
      if (scenario == "balance") {
        residual <- info[["residual"]] %||%
          if (identical(info[["method"]], "scFEA")) mat
        if (!is.null(residual)) {
          r <- matrix_values(benchmark_numeric_matrix(
            residual,
            "constraint residual",
            TRUE
          ))
          rows$residual <- benchmark_observations(
            c(constraint_residual = sum(abs(r)) / length(residual)),
            length(residual),
            "lower",
            "diagnostic",
            comparable = FALSE,
            ranking = FALSE
          )
        }
      }
      out$observations <- dplyr::bind_rows(rows)
      out
    },
    skip_failed
  )
  params <- list(
    scenario = scenario,
    top_k = top_k,
    sample_map = sample_map,
    strata = strata,
    replicate_pairs = replicate_pairs,
    contrasts = contrasts,
    feature_map = feature_map,
    changed = changed,
    baseline = baseline
  )
  policy <- list(
    scenario = scenario,
    top_k = top_k,
    unit = unit,
    changed_source = changed_source,
    direction = if (!is.null(contrasts)) {
      "case_minus_control"
    } else if (!is.null(baseline)) {
      "relative_to_baseline"
    } else {
      "not_applicable"
    },
    baseline = baseline,
    aggregation = "sample_mean",
    tie_handling = "fractional_topk_threshold_AP",
    comparison_hash = rlang::hash(params[setdiff(names(params), "changed")]),
    binary = !is.null(changed)
  )
  reference <- list(scenario = scenario, unit = unit)
  reference[[scenario]] <- truth
  if (changed_source == "reference") {
    reference$changed <- changed
  }
  context$evaluation_reference <- reference
  context$solution <- benchmark_solution(list(truth, changed))
  benchmark_collect_observations(
    "metabolism",
    fits,
    scores,
    context,
    policy,
    artifacts = list(
      scenario = scenario,
      per_feature = benchmark_bind_table(scores, "per_feature"),
      per_sample = benchmark_bind_table(scores, "per_sample"),
      per_stratum = benchmark_bind_table(scores, "per_stratum"),
      comparisons = benchmark_bind_table(scores, "comparisons"),
      replicates = benchmark_bind_table(scores, "replicates"),
      gene_sets = benchmark_bind_table(scores, "gene_sets")
    ),
    parameters = params
  )
}

benchmark_run_metabolism_core <- function(
  srt,
  ...,
  gold_standard,
  methods = NULL,
  method_params = list(),
  scenario = "activity",
  top_k = 10L,
  sample_map = NULL,
  strata = NULL,
  replicate_pairs = NULL,
  contrasts = NULL,
  feature_map = NULL,
  changed = NULL,
  baseline = NULL,
  retain_predictions = TRUE,
  skip_failed = TRUE,
  execution = "in_process",
  seed = NULL,
  timeout = 3600,
  poll_interval = .05,
  verbose = TRUE,
  .method_defaults = list()
) {
  if (!inherits(srt, "Seurat")) {
    stop("Metabolic analysis requires a Seurat object.", call. = FALSE)
  }
  scenario <- benchmark_metabolism_scenario(scenario)
  truth <- benchmark_metabolism_matrix(gold_standard, scenario)
  resolve <- function(method) {
    options <- if (scenario == "activity") {
      eval(formals(RunMetabolism)$method, baseenv())
    } else {
      "scFEA"
    }
    i <- match(tolower(method), tolower(options))
    if (is.na(i)) {
      stop(
        "Invalid method for metabolic ",
        scenario,
        ". Choose ",
        paste(options, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
    options[[i]]
  }
  methods <- methods %||% if (scenario == "activity") "AUCell" else "scFEA"
  methods <- unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
  if (!is.null(sample_map)) {
    sample_map <- benchmark_unit_vector(
      sample_map,
      colnames(srt),
      "sample_map",
      srt
    )
  }
  if (!is.null(strata)) {
    strata <- benchmark_unit_vector(strata, colnames(truth), "strata", srt)
  }
  binary <- changed %||% if (is.list(gold_standard)) gold_standard[["changed"]]
  conceal <- function(x) {
    ids <- if (is.null(sample_map)) {
      colnames(srt)
    } else {
      as.character(sample_map[colnames(srt)])
    }
    columns <- match(ids, colnames(x))
    if (all(is.na(columns))) {
      return(NULL)
    }
    z <- t(as.matrix(x)[, columns, drop = FALSE])
    rownames(z) <- colnames(srt)
    z
  }
  hidden <- conceal(truth)
  if (!is.null(binary)) {
    hidden <- cbind(hidden, conceal(binary))
  }
  input <- benchmark_model_input(srt, hidden, task = "metabolism")
  context <- benchmark_evaluation_context(
    srt,
    truth,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    withheld = input$removed
  )
  fits <- list()
  for (method in methods) {
    activity <- scenario == "activity"
    fun <- if (activity) "RunMetabolism" else "RunscFEA"
    required <- list(object = input$object, verbose = verbose)
    if (activity) {
      required$method <- method
    }
    args <- benchmark_method_args(required, params[[method]], list(...))
    if (!is.null(args$group.by) && !is.null(sample_map)) {
      stop(
        "Choose group.by before scoring or sample_map after scoring.",
        call. = FALSE
      )
    }
    if (method %in% c("VISION", "MeanExpression") && is.null(args$backend)) {
      args$backend <- "r"
    }
    if (activity && is.null(args$new_assay)) {
      args$new_assay <- FALSE
    }
    key <- if (!activity) {
      "scFEA"
    } else {
      paste(c("Metabolism", args$group.by, method), collapse = "_")
    }
    fits[[method]] <- benchmark_fit_method(
      fun,
      method,
      args,
      context,
      "metabolism",
      list(tool_name = key),
      if (activity) 11L else 16L,
      pass_seed = TRUE
    )
  }
  benchmark_evaluate_metabolism(
    fits,
    gold_standard,
    context,
    skip_failed,
    scenario,
    top_k,
    sample_map,
    strata,
    replicate_pairs,
    contrasts,
    feature_map,
    changed,
    baseline
  )
}
