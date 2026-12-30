benchmark_atac_rank_table <- function(
  x,
  scenario,
  genome,
  coordinate_system,
  reference = FALSE
) {
  genome <- benchmark_atac_build(x, genome)
  if (is.list(x) && !is.data.frame(x)) {
    if (scenario == "dar") {
      coordinate_system <- benchmark_coordinate_system(
        x,
        x[["results"]],
        x[["binding"]],
        fallback = coordinate_system
      )
    }
    x <- x[["results"]] %||% x[["binding"]]
  }
  if (scenario == "dar") {
    coordinate_system <- benchmark_coordinate_system(
      x,
      fallback = coordinate_system
    )
  }
  if (is.atomic(x) && is.null(dim(x)) && !is.null(names(x))) {
    x <- if (reference) {
      data.frame(feature = names(x), positive = unname(x))
    } else {
      data.frame(feature = names(x), score = unname(x))
    }
  }
  if (!is.data.frame(x)) {
    stop("Supply a full feature table for ", scenario, ".", call. = FALSE)
  }
  if (scenario == "dar" && all(c("start", "end") %in% names(x))) {
    x <- benchmark_interval_frame(x, genome, coordinate_system)
    id <- paste(x$chr, x$start, x$end, sep = "-")
    for (key in intersect(c("peak", "feature"), names(x))) {
      label <- as.character(x[[key]])
      if (key == "peak" || any(grepl("^.+[:-][0-9]+-[0-9]+$", label))) {
        if (
          !identical(id, benchmark_peak_ids(label, genome, coordinate_system))
        ) {
          stop(
            "DAR peak IDs contradict the genomic coordinates.",
            call. = FALSE
          )
        }
      }
    }
  } else {
    id <- if (scenario == "dar") {
      x[["peak"]] %||% x[["feature"]]
    } else {
      x[["motif"]] %||% x[["feature"]] %||% x[["tf"]]
    }
    if (is.null(id)) {
      stop("Missing feature identities.", call. = FALSE)
    }
    if (scenario == "dar") {
      id <- benchmark_peak_ids(id, genome, coordinate_system)
    }
  }
  if (anyNA(id) || any(!nzchar(trimws(id))) || anyDuplicated(id)) {
    stop("Features must have unique identifiers.", call. = FALSE)
  }
  effect <- x[["effect"]] %||%
    x[["avg_log2FC"]] %||%
    x[["logFC"]] %||%
    x[["direction"]] %||%
    x[["fold.enrichment"]]
  if (is.null(effect)) {
    effect <- rep(NA_real_, length(id))
  }
  if (!is.numeric(effect) || any(is.infinite(effect))) {
    stop("Use numeric effect sizes or directions.", call. = FALSE)
  }
  if (reference) {
    positive <- x[["positive"]] %||% x[["bound"]] %||% x[["significant"]]
    if (
      !length(positive) ||
        !(is.numeric(positive) || is.logical(positive)) ||
        anyNA(positive) ||
        any(!positive %in% c(0, 1))
    ) {
      stop(
        "Supply independent binary reference labels with explicit positives and negatives.",
        call. = FALSE
      )
    }
    return(data.frame(
      feature = as.character(id),
      positive = as.logical(positive),
      effect = effect
    ))
  }
  q <- x[["p_val_BH"]] %||%
    x[["p.adjust"]] %||%
    x[["padj"]] %||%
    x[["qvalue"]] %||%
    x[["FDR"]]
  p <- x[["p_val"]] %||% x[["pvalue"]] %||% x[["PValue"]]
  for (v in list(p, q)) {
    if (!is.null(v) && (!is.numeric(v) || any(!is.finite(v) | v < 0 | v > 1))) {
      stop("Invalid p-value or adjusted p-value.", call. = FALSE)
    }
  }
  score <- x[["score"]] %||%
    if (!is.null(p)) {
      -log10(pmax(p, .Machine$double.xmin))
    } else if (!is.null(q)) {
      -log10(pmax(q, .Machine$double.xmin))
    }
  if (is.null(score) || !is.numeric(score) || any(is.infinite(score))) {
    stop("Supply numeric ranking scores or probabilities.", call. = FALSE)
  }
  if (is.null(q) && !is.null(p)) {
    q <- stats::p.adjust(p, "BH")
  }
  called <- x[["called"]]
  if (!is.null(called) && (!is.logical(called) || anyNA(called))) {
    stop("Invalid feature calls.", call. = FALSE)
  }
  data.frame(
    feature = as.character(id),
    score = unname(score),
    effect = effect,
    adjusted = q %||% rep(NA_real_, length(id)),
    called = called %||% rep(NA, length(id))
  )
}

benchmark_atac_rank <- function(
  x,
  truth,
  scenario,
  genome,
  coordinate_system,
  alpha,
  top_k,
  replicates,
  score_threshold
) {
  predicted <- benchmark_atac_rank_table(x, scenario, genome, coordinate_system)
  ref <- truth
  ref$truth_effect <- ref$effect
  ref$effect <- NULL
  rows <- cbind(
    ref,
    predicted[match(ref$feature, predicted$feature), -1L, drop = FALSE]
  )
  rownames(rows) <- NULL
  valid <- is.finite(rows$score)
  n <- sum(valid)
  total <- nrow(ref)
  hit <- ref$positive
  if (!n && nrow(predicted)) {
    stop("No matching scored features.", call. = FALSE)
  }
  if (!is.null(score_threshold)) {
    rows$called <- valid & rows$score >= score_threshold
  }
  if (is.null(score_threshold) && any(!is.na(rows$adjusted))) {
    rows$called <- valid & !is.na(rows$adjusted) & rows$adjusted <= alpha
  }
  calls <- valid & rows$called %in% TRUE
  supported <- sum(hit)
  k <- min(top_k, total)
  top <- numeric(total)
  top[valid] <- benchmark_top_weights(rows$score[valid], k)
  rows$top_weight <- top
  ranked <- if (n == total) {
    benchmark_binary_ranking(rows$score, hit)
  } else {
    c(AUROC = NA_real_, AUPRC = NA_real_)
  }
  current <- list(
    benchmark_observations(
      c(
        ranked,
        precision_topK = sum(top[hit]) / k,
        recall_topK = if (supported) sum(top[hit]) / supported else NA_real_
      ),
      c(n, n, k, supported),
      category = "recovery",
      ranking = supported > 0 && supported < total
    ),
    benchmark_observations(
      c(feature_coverage = n / total),
      total,
      category = "completeness",
      ranking = FALSE
    )
  )
  if (any(!is.na(rows$called))) {
    rates <- benchmark_confusion_rates(sum(calls & hit), sum(calls), supported)
    fdr <- if (any(calls)) sum(calls & !hit) / sum(calls) else NA_real_
    current$calls <- benchmark_observations(
      c(rates, FDR = fdr),
      c(sum(calls), supported, sum(calls) + supported, sum(calls)),
      c("higher", "higher", "higher", "lower"),
      "recovery",
      ranking = supported > 0 && supported < total
    )
  }
  if (any(is.finite(rows$truth_effect))) {
    eligible <- valid & is.finite(rows$truth_effect) & is.finite(rows$effect)
    current$effect <- benchmark_observations(
      c(
        effect_spearman = benchmark_pair_correlation(
          rows$effect[eligible],
          rows$truth_effect[eligible],
          "spearman"
        )
      ),
      sum(eligible),
      category = "recovery"
    )
    if (scenario == "dar") {
      ok <- eligible & hit & rows$truth_effect != 0
      current$direction <- benchmark_observations(
        c(
          direction_agreement = if (any(ok)) {
            mean(sign(rows$effect[ok]) == sign(rows$truth_effect[ok]))
          } else {
            NA_real_
          }
        ),
        sum(ok),
        category = "recovery"
      )
    }
  }
  rep_table <- NULL
  if (length(replicates)) {
    rep_table <- do.call(
      rbind,
      lapply(seq_along(replicates), function(i) {
        p <- benchmark_atac_rank_table(
          replicates[[i]],
          scenario,
          genome,
          coordinate_system
        )
        score <- p$score[match(rows$feature, p$feature)]
        data.frame(
          replicate_id = i,
          n = sum(is.finite(score) & valid),
          spearman = benchmark_pair_correlation(rows$score, score, "spearman")
        )
      })
    )
    current$reproducibility <- benchmark_observations(
      c(replicate_spearman = benchmark_mean_defined(rep_table$spearman)),
      sum(is.finite(rep_table$spearman)),
      category = "reproducibility",
      ranking = FALSE
    )
  }
  list(
    observations = dplyr::bind_rows(current),
    per_feature = rows,
    replicates = rep_table,
    n_expected = total,
    n_evaluated = n,
    profiles = if (is.list(x)) x[["profiles"]],
    model = if (is.list(x)) x[["receipt"]]
  )
}

benchmark_atac_peaks <- function(
  x,
  truth,
  genome,
  coordinate_system,
  min_overlap,
  replicates
) {
  pred <- benchmark_atac_ranges(x, genome, coordinate_system)
  comparison <- benchmark_interval_matching(pred, truth, min_overlap)
  hits <- comparison$hits
  if (nrow(hits)) {
    hits$chr <- pred$chr[hits$predicted]
    hits$pred_start <- pred$start[hits$predicted]
    hits$pred_end <- pred$end[hits$predicted]
    hits$ref_start <- truth$start[hits$reference]
    hits$ref_end <- truth$end[hits$reference]
  }
  rows <- benchmark_observations(
    comparison$summary,
    c(nrow(pred), nrow(truth), nrow(pred) + nrow(truth), nrow(truth)),
    category = "peak_calling"
  )
  rep_table <- NULL
  if (length(replicates)) {
    rep_table <- do.call(
      rbind,
      lapply(seq_along(replicates), function(i) {
        ref <- benchmark_atac_ranges(replicates[[i]], genome, coordinate_system)
        m <- benchmark_interval_matching(pred, ref, min_overlap)
        data.frame(replicate_id = i, n = nrow(ref), F1 = m$summary[["F1"]])
      })
    )
    rows <- rbind(
      rows,
      benchmark_observations(
        c(replicate_F1 = benchmark_mean_defined(rep_table$F1)),
        sum(is.finite(rep_table$F1)),
        category = "reproducibility",
        ranking = FALSE
      )
    )
  }
  list(
    observations = rows,
    intervals = hits,
    n_expected = nrow(truth),
    n_evaluated = nrow(hits),
    replicates = rep_table,
    model = if (is.list(x)) x[["receipt"]]
  )
}

benchmark_regional_edges <- function(x, layer, genome, coordinate_system) {
  if (is.null(x)) {
    return(NULL)
  }
  genome <- benchmark_atac_build(x, genome)
  if (is.list(x) && !is.data.frame(x)) {
    coordinate_system <- benchmark_coordinate_system(
      x,
      x[["connections"]],
      x[["edges"]],
      x[["links"]],
      fallback = coordinate_system
    )
    x <- x[["connections"]] %||% x[["edges"]] %||% x[["links"]]
  }
  coordinate_system <- benchmark_coordinate_system(
    x,
    fallback = coordinate_system
  )
  if (inherits(x, "GRanges")) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x)) {
    stop("Use a table of regulatory associations.", call. = FALSE)
  }
  if (layer == "coaccessibility" && all(c("Peak1", "Peak2") %in% names(x))) {
    x$source <- x$Peak1
    x$target <- x$Peak2
    if ("coaccess" %in% names(x)) x$score <- x$coaccess
  }
  if (layer == "region_gene") {
    x$source <- x[["peak"]] %||% x[["region"]] %||% x[["source"]]
    x$target <- x[["gene"]] %||% x[["target"]]
  }
  if (layer == "tf_region") {
    x$source <- x[["TF"]] %||%
      x[["tf"]] %||%
      x[["source"]] %||%
      x[["regulator"]]
    x$target <- x[["peak"]] %||% x[["region"]] %||% x[["target"]]
  }
  keys <- benchmark_grn_extract_columns(x)
  if (layer %in% c("coaccessibility", "region_gene")) {
    x[[keys$source]] <- benchmark_peak_ids(
      x[[keys$source]],
      genome,
      coordinate_system
    )
  }
  if (layer %in% c("coaccessibility", "tf_region")) {
    x[[keys$target]] <- benchmark_peak_ids(
      x[[keys$target]],
      genome,
      coordinate_system
    )
  }
  x
}

benchmark_network_task <- function(
  task,
  fits,
  gold_standard,
  context,
  params,
  policy,
  skip_failed,
  directed,
  convert,
  candidate_edges,
  negative_edges,
  binding,
  prior_edges,
  replicates,
  top_k
) {
  if (is.null(candidate_edges) && is.null(negative_edges)) {
    stop(
      "Predefine the candidate edges or provide independently verified negative edges.",
      call. = FALSE
    )
  }
  converted <- fits
  repeat_edges <- list()
  for (m in names(fits)) {
    fit <- fits[[m]]
    if (!identical(fit$status, "success") || !is.null(fit$evaluation_error)) {
      next
    }
    evaluated <- tryCatch(
      {
        if (
          is.list(fit$value) &&
            !is.data.frame(fit$value) &&
            !is.null(fit$value[["scenario"]]) &&
            !identical(fit$value[["scenario"]], params$scenario)
        ) {
          stop("Incompatible network scenario.", call. = FALSE)
        }
        if (task == "multiome") {
          fitted_group <- benchmark_regulation_group(
            fit$value,
            params$network_layer,
            params$group,
            TRUE
          )
        }
        value <- list(edges = convert(fit$value), native_directed = directed)
        if (length(replicates[[m]])) {
          repeat_edges[[m]] <- lapply(replicates[[m]], function(r) {
            if (
              is.list(r) &&
                !is.data.frame(r) &&
                !is.null(r[["scenario"]]) &&
                !identical(r[["scenario"]], params$scenario)
            ) {
              stop("Incompatible network replicate scenario.", call. = FALSE)
            }
            if (task == "multiome") {
              replicate_group <- benchmark_regulation_group(
                r,
                params$network_layer,
                fitted_group
              )
              if (!identical(replicate_group, fitted_group)) {
                stop("Incompatible regulatory replicate group.", call. = FALSE)
              }
            }
            convert(r)
          })
        }
        value
      },
      error = function(e) {
        if (!skip_failed) {
          stop(e)
        }
        e
      }
    )
    if (inherits(evaluated, "error")) {
      converted[[m]]$evaluation_error <- conditionMessage(evaluated)
      converted[[m]]$value <- NULL
    } else {
      converted[[m]]$value <- evaluated
    }
  }
  if (!length(repeat_edges)) {
    repeat_edges <- NULL
  }
  truth <- convert(gold_standard)
  candidates <- if (!is.null(candidate_edges)) convert(candidate_edges)
  negatives <- if (!is.null(negative_edges)) convert(negative_edges)
  independent <- if (!is.null(binding)) convert(binding)
  priors <- if (!is.null(prior_edges)) convert(prior_edges)
  if (identical(params$network_layer, "region_gene")) {
    context$distance_background <- benchmark_distance_background(
      candidates,
      params$distance_breaks,
      directed
    )
    policy$distance_breaks <- context$distance_background$breaks
    policy$distance_matching <- if (!is.null(context$distance_background)) {
      "absolute_distance_strata_without_priors"
    }
  }
  context$evaluation_reference <- gold_standard
  context$solution <- benchmark_solution(list(truth, negatives))
  out <- benchmark_evaluate_grn(
    converted,
    truth,
    context,
    top_k,
    directed,
    candidates,
    skip_failed,
    FALSE,
    negatives,
    repeat_edges,
    independent,
    priors
  )
  out$task <- out$metrics$task <- task
  out$provenance$metric_values_hash <- benchmark_metric_values_hash(out$metrics)
  class(out)[1L] <- benchmark_task_subclass(task)
  out$parameters[names(params)] <- params
  out$provenance$evaluation_policy[names(policy)] <- policy
  out$artifacts$scenario <- params$scenario
  if (isTRUE(context$retain_predictions)) {
    out$artifacts$raw_predictions <- lapply(fits, function(x) x$value)
    out$artifacts$prediction_hash <- rlang::hash(out$artifacts$raw_predictions)
  }
  out
}

benchmark_atac_evaluate <- function(
  fits,
  gold_standard,
  context,
  scenario,
  genome = NULL,
  coordinate_system = NULL,
  min_overlap = .5,
  alpha = .05,
  top_k = 10L,
  k_graph = 15L,
  rare_threshold = .05,
  batch = NULL,
  original = NULL,
  sample_map = NULL,
  strata = NULL,
  feature_map = NULL,
  replicates = NULL,
  score_threshold = NULL,
  candidate_edges = NULL,
  negative_edges = NULL,
  binding = NULL,
  prior_edges = NULL,
  dar_group = NULL,
  skip_failed = TRUE,
  sample.by = NULL
) {
  scenario <- benchmark_atac_scenario(scenario)
  genome <- benchmark_atac_build(gold_standard, genome)
  benchmark_assert_number(min_overlap, "min_overlap", lower = 0, upper = 1)
  benchmark_assert_number(alpha, "alpha", lower = 0, upper = 1)
  benchmark_assert_number(top_k, "top_k", lower = 1, integer = TRUE)
  if (!is.null(score_threshold)) {
    benchmark_assert_number(score_threshold, "score_threshold")
  }
  replicates <- benchmark_named_inputs(replicates, fits, "atac")
  if (
    !is.null(replicates) &&
      (!is.list(replicates) ||
        is.null(names(replicates)) ||
        anyDuplicated(names(replicates)) ||
        !all(names(replicates) %in% names(fits)) ||
        any(vapply(
          replicates,
          function(r) {
            !is.list(r) ||
              is.data.frame(r) ||
              !length(r) ||
              anyDuplicated(names(r)) > 0L ||
              anyNA(names(r)) ||
              any(!nzchar(names(r)))
          },
          logical(1)
        )))
  ) {
    stop("Supply replicate lists keyed by method.", call. = FALSE)
  }
  if (
    !is.null(replicates) &&
      !scenario %in%
        c("peak_calling", "dar", "motif", "footprint", "coaccessibility")
  ) {
    stop("Replicates are not used for this ATAC scenario.", call. = FALSE)
  }
  if (!is.null(sample_map) && !is.null(context$source_object)) {
    sample_map <- benchmark_unit_vector(
      sample_map,
      colnames(context$source_object),
      "sample_map",
      context$source_object
    )
  }
  if (
    !is.null(sample.by) &&
      !scenario %in% c("quantification", "reduction", "gene_activity")
  ) {
    stop("sample.by applies to cell-level predictions only.", call. = FALSE)
  }
  params <- list(
    scenario = scenario,
    genome = genome,
    coordinate_system = coordinate_system,
    min_overlap = min_overlap,
    alpha = alpha,
    top_k = top_k,
    k_graph = k_graph,
    rare_threshold = rare_threshold,
    batch = batch,
    original = original,
    sample_map = sample_map,
    strata = strata,
    feature_map = feature_map,
    score_threshold = score_threshold,
    dar_group = dar_group
  )
  evidence <- list(
    candidate_edges = candidate_edges,
    negative_edges = negative_edges,
    binding = binding,
    prior_edges = prior_edges,
    replicates = replicates
  )
  policy <- list(
    scenario = scenario,
    genome = genome,
    coordinate_system = coordinate_system,
    top_k = top_k,
    alpha = alpha,
    min_overlap = min_overlap,
    matching = "maximum_cardinality_then_IoU",
    score_threshold = score_threshold,
    k_graph = k_graph,
    rare_threshold = rare_threshold,
    dar_group = dar_group,
    feature_map_hash = rlang::hash(feature_map),
    evidence_hashes = lapply(evidence, function(x) {
      if (!is.null(x)) rlang::hash(x)
    })
  )
  if (scenario == "coaccessibility") {
    convert <- function(x) {
      benchmark_regional_edges(x, "coaccessibility", genome, coordinate_system)
    }
    result <- benchmark_network_task(
      "atac",
      fits,
      gold_standard,
      context,
      params,
      policy,
      skip_failed,
      FALSE,
      convert,
      candidate_edges,
      negative_edges,
      binding,
      prior_edges,
      replicates,
      top_k
    )
    result$artifacts$evidence_inputs <- if (
      isTRUE(context$retain_predictions)
    ) {
      evidence
    }
    return(result)
  }
  if (any(!vapply(evidence[1:4], is.null, logical(1)))) {
    stop("Network evidence requires coaccessibility.", call. = FALSE)
  }
  truth <- switch(
    scenario,
    peak_calling = benchmark_atac_ranges(
      gold_standard,
      genome,
      coordinate_system
    ),
    quantification = benchmark_atac_counts(
      gold_standard,
      genome,
      coordinate_system
    ),
    reduction = benchmark_representation_truth(
      gold_standard,
      context$source_object,
      batch,
      original
    ),
    gene_activity = benchmark_numeric_matrix(
      if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
        gold_standard[["rna"]]
      } else {
        gold_standard
      },
      "independent RNA expression",
      TRUE
    ),
    benchmark_atac_rank_table(
      gold_standard,
      scenario,
      genome,
      coordinate_system,
      TRUE
    )
  )
  if (scenario == "peak_calling" && !nrow(truth)) {
    stop("Provide a non-empty reference peak set.", call. = FALSE)
  }
  if (scenario == "reduction") {
    params$batch <- if (!is.null(batch) && !is.null(truth$meta$batch)) {
      stats::setNames(truth$meta$batch, rownames(truth$meta))
    }
  }
  if (scenario == "gene_activity" && !is.null(strata)) {
    params$strata <- benchmark_unit_vector(
      strata,
      colnames(truth),
      "strata",
      context$source_object
    )
  }
  if (!is.null(sample.by)) {
    fits <- lapply(fits, function(fit) {
      if (!identical(fit$status, "success") || !is.null(fit$evaluation_error)) {
        return(fit)
      }
      tryCatch(
        {
          value <- fit$value
          if (!is.list(value) || is.data.frame(value)) {
            key <- switch(
              scenario,
              quantification = "counts",
              gene_activity = "activity",
              reduction = "embedding"
            )
            value <- stats::setNames(list(value), key)
          }
          ids <- colnames(value[["counts"]] %||% value[["activity"]]) %||%
            rownames(value[["embedding"]] %||% value[["graph"]])
          if (!length(ids)) {
            stop("Missing unit IDs for sample.by.", call. = FALSE)
          }
          declared <- if (isTRUE(fit$sample_resolved)) {
            value[["sample"]]
          } else {
            benchmark_unit_vector(
              sample.by,
              ids,
              "sample.by",
              context$source_object
            )
          }
          if (!is.null(value[["sample"]])) {
            original_sample <- benchmark_unit_vector(
              value[["sample"]],
              ids,
              "sample identities"
            )
            if (
              !identical(
                as.character(original_sample),
                as.character(declared[ids])
              )
            ) {
              stop("Sample identities conflict with sample.by.", call. = FALSE)
            }
          }
          value$sample <- declared[ids]
          fit$value <- value
          fit
        },
        error = function(e) {
          if (!skip_failed) {
            stop(e)
          }
          fit$evaluation_error <- conditionMessage(e)
          fit$value <- NULL
          fit
        }
      )
    })
  }
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      benchmark_atac_build(value, genome)
      rep <- replicates[[method]]
      if (is.list(value) && !is.data.frame(value)) {
        if (
          !is.null(value[["scenario"]]) &&
            benchmark_atac_scenario(value[["scenario"]]) != scenario
        ) {
          stop("Incompatible ATAC result type.", call. = FALSE)
        }
        if (!is.null(value[["edgeR_models"]])) {
          value <- benchmark_atac_dar(value, dar_group)
        }
        if (
          scenario == "dar" &&
            !is.null(dar_group) &&
            !is.null(value[["receipt"]][["group"]]) &&
            !identical(value[["receipt"]][["group"]], dar_group)
        ) {
          stop("DAR group does not match the fitted model.", call. = FALSE)
        }
      }
      if (length(rep)) {
        group <- dar_group %||%
          if (is.list(value) && !is.data.frame(value)) {
            value[["receipt"]][["group"]]
          }
        for (item in rep) {
          if (is.list(item) && !is.data.frame(item)) {
            if (
              !is.null(item[["scenario"]]) &&
                !identical(
                  benchmark_atac_scenario(item[["scenario"]]),
                  scenario
                )
            ) {
              stop("Incompatible ATAC replicate scenario.", call. = FALSE)
            }
            other <- item[["receipt"]][["group"]]
            if (
              scenario == "dar" &&
                !is.null(group) &&
                !is.null(other) &&
                !identical(group, other)
            ) {
              stop("DAR replicate group mismatch.", call. = FALSE)
            }
          }
        }
      }
      if (scenario %in% c("quantification", "gene_activity", "reduction")) {
        support <- function(x, expected = NULL) {
          if (!is.list(x) || is.data.frame(x) || is.null(x[["sample"]])) {
            return(NULL)
          }
          ids <- expected %||%
            colnames(x[["counts"]] %||% x[["activity"]] %||% x[["rna"]]) %||%
            rownames(x[["embedding"]] %||% x[["graph"]])
          if (!length(ids)) {
            stop("Missing unit IDs for the sample identities.", call. = FALSE)
          }
          benchmark_unit_vector(x[["sample"]], ids, "sample identities")
        }
        x <- support(value)
        y <- support(
          gold_standard,
          if (scenario == "reduction") rownames(truth$meta) else colnames(truth)
        )
        if (!is.null(x) && !is.null(y)) {
          ids <- intersect(names(x), names(y))
          if (
            !length(ids) ||
              !identical(as.character(x[ids]), as.character(y[ids]))
          ) {
            stop(
              "Sample identities differ for shared cell barcodes.",
              call. = FALSE
            )
          }
        }
      }
      switch(
        scenario,
        peak_calling = benchmark_atac_peaks(
          value,
          truth,
          genome,
          coordinate_system,
          min_overlap,
          rep
        ),
        reduction = benchmark_evaluate_representation(
          value,
          truth,
          k_graph,
          rare_threshold
        ),
        quantification = benchmark_evaluate_profiles(
          benchmark_atac_counts(value, genome, coordinate_system),
          truth,
          counts = TRUE
        ),
        gene_activity = {
          x <- if (is.list(value) && !is.data.frame(value)) {
            value[["activity"]]
          } else {
            value
          }
          benchmark_evaluate_profiles(
            x,
            truth,
            feature_map = feature_map,
            sample_map = sample_map,
            strata = params$strata
          )
        },
        benchmark_atac_rank(
          value,
          truth,
          scenario,
          genome,
          coordinate_system,
          alpha,
          top_k,
          rep,
          score_threshold
        )
      )
    },
    skip_failed
  )
  if (scenario != "reduction") {
    context$evaluation_reference <- gold_standard
  }
  context$solution <- benchmark_solution(truth)
  tables <- c(
    "per_cell",
    "per_celltype",
    "per_feature",
    "per_sample",
    "per_stratum",
    "profiles",
    "intervals",
    "replicates"
  )
  artifacts <- stats::setNames(
    lapply(tables, function(key) benchmark_bind_table(scores, key)),
    tables
  )
  if (scenario == "reduction" && isTRUE(context$retain_predictions)) {
    labels <- lapply(truth$meta, function(x) {
      stats::setNames(x, rownames(truth$meta))
    })
    labels$original <- truth$original
    if (is.list(gold_standard)) {
      labels$sample <- gold_standard[["sample"]]
    }
    artifacts$evaluation_labels <- labels
    artifacts$label_field <- if (
      is.character(gold_standard) &&
        length(gold_standard) == 1L &&
        is.null(names(gold_standard))
    ) {
      gold_standard
    } else {
      context$label_field
    }
    policy$label_hash <- rlang::hash(labels)
  }
  artifacts$models <- lapply(scores, function(x) x$model)
  artifacts$scenario <- scenario
  artifacts$evidence_inputs <- if (context$retain_predictions) evidence
  benchmark_collect_observations(
    "atac",
    fits,
    scores,
    context,
    policy,
    artifacts,
    params
  )
}
