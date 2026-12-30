benchmark_run_annotation_core <- function(
  srt,
  gold_standard,
  methods = NULL,
  reference = NULL,
  reference_label = NULL,
  method_params = list(),
  rare_threshold = 0.05,
  calibration_bins = 10L,
  allow_overlap = FALSE,
  retain_predictions = TRUE,
  skip_failed = TRUE,
  execution = c("in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  verbose = TRUE,
  ...,
  .method_defaults = list()
) {
  execution <- match.arg(execution)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.val annotation} benchmarking requires a {.cls Seurat} query object",
      message_type = "error"
    )
  }
  if (missing(gold_standard)) {
    log_message(
      "{.arg gold_standard} is required for {.val annotation} benchmarking",
      message_type = "error"
    )
  }
  validate_scalar_flag(skip_failed, "skip_failed")
  truth <- benchmark_resolve_truth(srt, gold_standard, min_classes = 1L)
  benchmark_assert_number(
    rare_threshold,
    "rare_threshold",
    lower = 0,
    upper = 1
  )
  benchmark_assert_number(
    calibration_bins,
    "calibration_bins",
    lower = 1,
    upper = 10000L,
    integer = TRUE
  )
  ref_info <- benchmark_check_reference(srt, reference, allow_overlap)
  if (
    inherits(reference, "Seurat") &&
      length(reference_label) == 1L &&
      reference_label %in% names(reference[[]])
  ) {
    labels <- as.character(reference[[reference_label, drop = TRUE]])
    ref_info$training_labels <- benchmark_solution(
      stats::setNames(labels, colnames(reference))
    )$fingerprint
  }
  prepared <- benchmark_model_input(
    srt,
    truth$labels,
    truth$source$column,
    task = "annotation"
  )
  context <- benchmark_evaluation_context(
    srt,
    truth$labels,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    ref_info,
    prepared$removed
  )
  resolve <- function(x) {
    if (tolower(x) == "majority") {
      "Majority"
    } else {
      cell_annotation_resolve_method(x)
    }
  }
  methods <- if (is.null(methods)) {
    c("SingleR", "SciBet", "KNNPredict")
  } else {
    unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  }
  method_params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
  dots <- list(...)
  cells <- colnames(srt)
  fits <- list()
  for (method in methods) {
    log_message(
      "Benchmark annotation method {.val {method}}",
      verbose = verbose
    )
    m_params <- method_params[[method]]
    if (method == "Majority") {
      assays <- stats::setNames(
        lapply(SeuratObject::Assays(prepared$object), function(a) {
          colnames(prepared$object[[a]])
        }),
        SeuratObject::Assays(prepared$object)
      )
      args <- benchmark_method_args(
        list(
          cells = cells,
          reference = reference,
          reference_label = reference_label,
          query_cells = assays
        ),
        m_params,
        dots
      )
      fits[[method]] <- benchmark_fit_method(
        "benchmark_majority",
        method,
        args,
        context,
        "raw"
      )
      next
    }
    eff_seed <- m_params[["seed"]] %||% seed
    source <- if ("seed" %in% names(m_params)) {
      "method_params"
    } else if (!is.null(seed)) {
      "benchmark"
    } else {
      "none"
    }
    m_params$seed <- NULL
    if (method == "Scmap" && "method" %in% names(m_params)) {
      if ("scmap_method" %in% names(m_params)) {
        stop("Provide only one Scmap method selector.", call. = FALSE)
      }
      names(m_params)[names(m_params) == "method"] <- "scmap_method"
    }
    args <- benchmark_method_args(
      list(
        object = prepared$object,
        method = method,
        reference = if (identical(method, "CellTypist")) NULL else reference,
        reference_label = if (identical(method, "CellTypist")) {
          NULL
        } else {
          reference_label
        },
        label_col = ".scop_bench_label",
        score_col = ".scop_bench_score",
        tool_name = ".scop_bench_annotation",
        verbose = verbose
      ),
      m_params,
      dots
    )

    for (key in c("query_group", "over_clustering")) {
      group <- args[[key]]
      if (
        is.character(group) &&
          length(group) == 1L &&
          group %in% prepared$removed ||
          length(group) == length(cells) &&
            identical(as.character(group), as.character(truth$labels))
      ) {
        stop(
          "Test truth cannot be supplied to a method as ",
          key,
          ".",
          call. = FALSE
        )
      }
    }
    exec_res <- benchmark_execute_method_call(
      fun_name = "RunCellAnnotation",
      args = args,
      execution = execution,
      extract_mode = "annotation",
      extract_opts = list(cells = cells),
      seed = eff_seed,
      requested_seed = seed,
      seed_source = source,
      timeout = timeout,
      poll_interval = poll_interval
    )

    fits[[method]] <- benchmark_fit_info(
      exec_res,
      "RunCellAnnotation",
      args,
      method
    )
  }
  benchmark_evaluate_annotation(
    fits,
    truth,
    context,
    rare_threshold,
    reference_label,
    skip_failed,
    calibration_bins = calibration_bins
  )
}

benchmark_evaluate_annotation <- function(
  fits,
  truth,
  context,
  rare_threshold = 0.05,
  reference_label = NULL,
  skip_failed = TRUE,
  known_classes = NULL,
  calibration_bins = 10L
) {
  benchmark_assert_number(
    calibration_bins,
    "calibration_bins",
    lower = 1,
    upper = 10000L,
    integer = TRUE
  )
  benchmark_assert_number(
    rare_threshold,
    "rare_threshold",
    lower = 0,
    upper = 1
  )
  cells <- names(truth$labels)
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      ids <- value$cells %||% names(value$prediction)
      if (
        is.null(ids) ||
          anyNA(ids) ||
          anyDuplicated(ids) ||
          any(!nzchar(ids)) ||
          length(ids) != length(value$prediction)
      ) {
        stop(
          "Annotation predictions require unique cell identifiers.",
          call. = FALSE
        )
      }
      if (
        !is.null(value$assigned) &&
          (!is.logical(value$assigned) ||
            length(value$assigned) != length(ids) ||
            anyNA(value$assigned))
      ) {
        stop(
          "Expected one logical assignment status per prediction.",
          call. = FALSE
        )
      }
      if (
        !is.null(value$assigned) &&
          any(value$assigned & !annotation_assigned(value$prediction))
      ) {
        stop(
          "An assigned cell requires a non-missing predicted class.",
          call. = FALSE
        )
      }
      for (field in c("prediction", "assigned", "score")) {
        labels <- names(value[[field]])
        if (!is.null(labels) && !identical(labels, ids)) {
          stop("Mismatched ", field, " identifiers.", call. = FALSE)
        }
      }
      idx <- match(cells, ids)
      prediction <- as.character(value$prediction[idx])
      if (!is.null(value$score) && length(value$score) != length(ids)) {
        stop("Scores do not match the number of predictions.", call. = FALSE)
      }
      score <- if (is.null(value$score)) {
        rep(NA_real_, length(cells))
      } else {
        as.numeric(value$score[idx])
      }
      assigned <- if (is.null(value$assigned)) {
        !is.na(prediction) & nzchar(trimws(prediction))
      } else {
        value$assigned[idx] %in% TRUE
      }
      assigned <- assigned & annotation_assigned(prediction)
      result <- if (all(is.na(idx))) {
        list(
          evaluation_status = "unscorable",
          reason = "no_matching_cells",
          n_expected = sum(!is.na(truth$labels))
        )
      } else {
        benchmark_compute_annotation_metrics(
          prediction,
          unname(truth$labels),
          score,
          rare_threshold,
          assigned
        )
      }
      if (!is.null(result$summary)) {
        result$metric_support <- c(
          accuracy = result$n_expected,
          macro_f1 = result$n_expected,
          weighted_f1 = result$n_expected,
          balanced_accuracy = result$n_expected,
          coverage = result$n_expected,
          unassigned_rate = result$n_expected,
          rare_recall = sum(result$per_class$support[result$per_class$is_rare]),
          mean_confidence = sum(
            !is.na(truth$labels) & assigned & is.finite(score)
          )
        )
      }
      evidence <- benchmark_annotation_evidence(
        value,
        truth$labels,
        prediction,
        assigned,
        !is.na(idx),
        known_classes,
        calibration_bins
      )
      if (!is.null(result$summary)) {
        result$summary <- c(result$summary, evidence$summary)
        result$metric_support <- c(
          result$metric_support,
          evidence$metric_support
        )
      }
      for (key in c(
        "calibration",
        "calibration_cells",
        "open_set",
        "reference_classes"
      )) {
        result[[key]] <- evidence[[key]]
      }
      result$prediction <- data.frame(
        cell_id = cells,
        gold_standard = unname(truth$labels),
        prediction = prediction,
        input_present = !is.na(idx),
        assignment_explicit = !is.null(value$assigned),
        assigned = assigned,
        score = score,
        score_type = value$score_type %||% "none",
        stringsAsFactors = FALSE
      )
      result
    },
    skip_failed
  )
  measures <- rbind(
    benchmark_measure(c(
      "accuracy",
      "macro_f1",
      "weighted_f1",
      "balanced_accuracy",
      "ARI",
      "NMI",
      "rare_recall"
    )),
    benchmark_measure(
      c("coverage", "unassigned_rate"),
      c("higher", "lower"),
      "completeness",
      ranking = FALSE
    ),
    benchmark_measure(
      "mean_confidence",
      category = "diagnostic",
      comparable = FALSE,
      ranking = FALSE
    ),
    benchmark_measure(
      c(
        "seen_accuracy",
        "unseen_recall",
        "unseen_precision",
        "open_set_accuracy"
      ),
      category = "open_set",
      ranking = FALSE
    ),
    benchmark_measure(
      "seen_rejection_rate",
      "lower",
      "open_set",
      ranking = FALSE
    ),
    benchmark_measure(
      c("Brier", "ECE"),
      "lower",
      "calibration",
      ranking = FALSE
    ),
    benchmark_measure(
      "probability_coverage",
      category = "completeness",
      ranking = FALSE
    )
  )
  benchmark_collect_scores(
    "annotation",
    fits,
    scores,
    measures,
    context,
    policy = list(
      rare_threshold = rare_threshold,
      rare_rule = "truth_frequency_below_threshold",
      unassigned_handling = "penalized_full_truth_support",
      ari_nmi = "scale_positive_assigned_scores_by_coverage",
      assignment_source = "method_mask_or_nonmissing_label",
      novelty = "unseen_in_training_explicit_rejection_only",
      calibration_bins = calibration_bins,
      brier = "multiclass_sum_before_rejection_missing_class_probability_zero",
      calibration = "equal_width_top_class_lexicographic_ties_before_rejection",
      training_classes = lapply(scores, function(x) x$reference_classes)
    ),
    artifacts = list(
      gold_standard = truth$source,
      evaluation_labels = truth$labels,
      per_class = benchmark_bind_table(scores, "per_class"),
      confusion = lapply(scores, function(x) x$confusion),
      calibration = benchmark_bind_table(scores, "calibration"),
      calibration_cells = benchmark_bind_table(scores, "calibration_cells"),
      open_set = benchmark_bind_table(scores, "open_set")
    ),
    parameters = list(
      reference_label = reference_label,
      rare_threshold = rare_threshold,
      calibration_bins = calibration_bins,
      known_classes = known_classes
    ),
    predictions = benchmark_bind_table(scores, "prediction")
  )
}

benchmark_sparse_ari_nmi <- function(predicted, truth) {
  n <- length(truth)
  if (n < 2L || length(predicted) != n) {
    return(c(ari = NA_real_, nmi = NA_real_))
  }
  t_fac <- as.integer(factor(as.character(truth)))
  p_fac <- as.integer(factor(as.character(predicted)))
  k_t <- max(t_fac)
  k_p <- max(p_fac)
  a <- as.numeric(tabulate(t_fac, nbins = k_t))
  b <- as.numeric(tabulate(p_fac, nbins = k_p))
  pair_keys <- paste0(t_fac, "\r", p_fac)
  u_keys <- unique(pair_keys)
  n_ij <- as.numeric(tabulate(match(pair_keys, u_keys), nbins = length(u_keys)))

  choose2 <- function(x) x * (x - 1) * 0.5
  sum_nij <- sum(choose2(n_ij))
  sum_a <- sum(choose2(a))
  sum_b <- sum(choose2(b))
  total_pairs <- choose2(as.numeric(n))
  expected <- (sum_a * sum_b) / total_pairs
  max_idx <- 0.5 * (sum_a + sum_b)
  denom_ari <- max_idx - expected
  ari <- if (abs(denom_ari) < 1e-15) {
    if (abs(sum_nij - expected) < 1e-15) 1 else 0
  } else {
    (sum_nij - expected) / denom_ari
  }

  p_t <- a / n
  p_p <- b / n
  h_t <- -sum(p_t[p_t > 0] * log(p_t[p_t > 0]))
  h_p <- -sum(p_p[p_p > 0] * log(p_p[p_p > 0]))
  u_parts <- strsplit(u_keys, "\r", fixed = TRUE)
  ti <- vapply(u_parts, function(z) as.integer(z[[1L]]), integer(1))
  pi <- vapply(u_parts, function(z) as.integer(z[[2L]]), integer(1))
  p_ij <- n_ij / n
  mi <- max(0, sum(p_ij * log(p_ij / (p_t[ti] * p_p[pi]))))
  nmi <- if (h_t + h_p <= 1e-15) {
    1
  } else {
    2 * mi / (h_t + h_p)
  }
  c(ari = as.numeric(ari), nmi = min(1, max(0, as.numeric(nmi))))
}

benchmark_compute_annotation_metrics <- function(
  prediction,
  truth,
  score = NULL,
  rare_threshold = 0.05,
  assigned = NULL
) {
  pred_chr <- as.character(prediction)
  truth_chr <- as.character(truth)
  if (length(truth_chr) != length(pred_chr)) {
    stop("Prediction and truth lengths differ.", call. = FALSE)
  }
  if (!is.null(assigned)) {
    if (!is.logical(assigned) || length(assigned) != length(pred_chr)) {
      stop("Invalid assignment mask.", call. = FALSE)
    }
    pred_chr[!assigned %in% TRUE] <- NA_character_
  }
  valid_truth <- !is.na(truth_chr) & nzchar(truth_chr)
  n_expected <- sum(valid_truth)
  keep <- valid_truth & !is.na(pred_chr) & nzchar(pred_chr)
  n_evaluated <- sum(keep)
  cov_val <- if (n_expected > 0L) n_evaluated / n_expected else NA_real_
  unassigned_val <- if (is.finite(cov_val)) 1 - cov_val else NA_real_
  if (n_expected == 0L) {
    return(list(
      summary = c(
        accuracy = NA_real_,
        macro_f1 = NA_real_,
        weighted_f1 = NA_real_,
        balanced_accuracy = NA_real_,
        ARI = NA_real_,
        NMI = NA_real_,
        rare_recall = NA_real_,
        mean_confidence = NA_real_,
        coverage = NA_real_,
        unassigned_rate = NA_real_
      ),
      per_class = data.frame(),
      n_expected = 0L,
      n_evaluated = 0L
    ))
  }

  truth_v <- truth_chr[valid_truth]
  pred_v <- pred_chr[valid_truth]
  assigned <- !is.na(pred_v) & nzchar(pred_v)
  pred_eval <- pred_v
  pred_eval[!assigned] <- NA_character_

  truth_classes <- sort(unique(truth_v))
  class_rows <- lapply(truth_classes, function(cls) {
    sup <- sum(truth_v == cls)
    tp <- sum(assigned & truth_v == cls & pred_eval == cls)
    fp <- sum(assigned & truth_v != cls & pred_eval == cls)
    prec <- if (tp + fp > 0L) tp / (tp + fp) else 0
    rec <- if (sup > 0L) tp / sup else 0
    f1 <- if (tp > 0L) 2 * prec * rec / (prec + rec) else 0
    data.frame(
      class = cls,
      support = as.integer(sup),
      precision = as.numeric(prec),
      recall = as.numeric(rec),
      f1 = as.numeric(f1),
      is_rare = (sup / n_expected) < rare_threshold,
      stringsAsFactors = FALSE
    )
  })
  per_class_df <- do.call(rbind, class_rows)
  rownames(per_class_df) <- NULL

  overall_accuracy <- sum(assigned & pred_v == truth_v) / n_expected
  macro_f1 <- if (nrow(per_class_df) > 0L) {
    mean(per_class_df$f1)
  } else {
    NA_real_
  }
  rare_sub <- per_class_df[per_class_df$is_rare, , drop = FALSE]
  rare_recall <- if (nrow(rare_sub) > 0L) {
    mean(rare_sub$recall)
  } else {
    NA_real_
  }

  ari_val <- NA_real_
  nmi_val <- NA_real_
  if (n_expected >= 2L) {
    if (n_evaluated < 2L) {
      ari_val <- 0
      nmi_val <- 0
    } else {
      sp_res <- benchmark_sparse_ari_nmi(
        predicted = pred_v[assigned],
        truth = truth_v[assigned]
      )
      ari_raw <- sp_res[["ari"]]
      nmi_raw <- sp_res[["nmi"]]
      ari_val <- if (is.finite(ari_raw)) {
        if (ari_raw >= 0) cov_val * ari_raw else ari_raw
      } else {
        NA_real_
      }
      nmi_val <- if (is.finite(nmi_raw)) {
        cov_val * nmi_raw
      } else {
        NA_real_
      }
    }
  }
  conf <- if (is.null(score)) {
    NA_real_
  } else {
    vals <- as.numeric(score)[keep]
    if (any(is.finite(vals))) mean(vals, na.rm = TRUE) else NA_real_
  }
  list(
    summary = c(
      accuracy = as.numeric(overall_accuracy),
      macro_f1 = as.numeric(macro_f1),
      weighted_f1 = sum(per_class_df$f1 * per_class_df$support) / n_expected,
      balanced_accuracy = mean(per_class_df$recall),
      ARI = as.numeric(ari_val),
      NMI = as.numeric(nmi_val),
      rare_recall = as.numeric(rare_recall),
      mean_confidence = conf,
      coverage = as.numeric(cov_val),
      unassigned_rate = as.numeric(unassigned_val)
    ),
    per_class = per_class_df,
    confusion = table(truth = truth_v, prediction = pred_eval, useNA = "ifany"),
    n_expected = as.integer(n_expected),
    n_evaluated = as.integer(n_evaluated)
  )
}

benchmark_check_composition <- function(x) {
  for (i in 1:2) {
    ids <- dimnames(x)[[i]]
    if (
      !length(ids) ||
        anyNA(ids) ||
        any(!nzchar(trimws(ids))) ||
        anyDuplicated(ids)
    ) {
      stop(
        "Composition matrices require unique non-empty sample and cell-type identifiers.",
        call. = FALSE
      )
    }
  }
}

benchmark_resolve_deconv_truth <- function(
  object,
  gold_standard,
  truth_scale = "auto",
  include_raw = FALSE
) {
  truth_scale <- match.arg(
    truth_scale,
    c("auto", "proportion", "percent", "abundance")
  )
  sample_ids <- colnames(object)
  if (is.character(gold_standard)) {
    if (anyDuplicated(gold_standard)) {
      stop("Choose unique composition metadata columns.", call. = FALSE)
    }
    if (inherits(object, "Seurat")) {
      meta <- object@meta.data
    } else {
      meta <- as.data.frame(SummarizedExperiment::colData(object))
    }
    missing_cols <- setdiff(gold_standard, colnames(meta))
    if (length(missing_cols) > 0L) {
      log_message(
        "Missing {.arg gold_standard} columns: {.val {missing_cols}}",
        message_type = "error"
      )
    }
    mat <- as.matrix(meta[sample_ids, gold_standard, drop = FALSE])
    if (!is.numeric(mat)) {
      stop("Composition truth must be numeric.", call. = FALSE)
    }
    rownames(mat) <- sample_ids
  } else if (is.matrix(gold_standard) || is.data.frame(gold_standard)) {
    mat <- as.matrix(gold_standard)
    if (!is.numeric(mat)) {
      stop("Composition truth must be numeric.", call. = FALSE)
    }
    benchmark_check_composition(mat)
    common <- intersect(sample_ids, rownames(mat))
    if (length(common) == 0L) {
      log_message(
        "No rows in {.arg gold_standard} match {.code colnames(object)}",
        message_type = "error"
      )
    }
    mat <- mat[common, , drop = FALSE]
  } else {
    log_message(
      "{.arg gold_standard} must be a proportion matrix, data.frame, or metadata column vector",
      message_type = "error"
    )
  }
  benchmark_check_composition(mat)
  if (any(!is.finite(mat)) || any(mat < 0)) {
    stop("Composition truth must be finite and non-negative.", call. = FALSE)
  }
  totals <- rowSums(benchmark_order_matrix(mat, rows = FALSE))
  if (any(totals <= 0)) {
    stop("Each truth row must have positive mass.", call. = FALSE)
  }
  if (truth_scale == "auto") {
    truth_scale <- if (all(abs(totals - 1) <= 1e-4)) {
      "proportion"
    } else if (all(abs(totals - 100) <= 0.01)) {
      "percent"
    } else {
      stop(
        "Expected proportions or percentages. Specify truth_scale = 'abundance' for non-normalized truth.",
        call. = FALSE
      )
    }
  }
  unit <- switch(truth_scale, percent = 100, proportion = 1, abundance = totals)
  if (any(abs(totals / unit - 1) > 1e-4)) {
    stop("Row sums disagree with the declared truth scale.", call. = FALSE)
  }
  if (truth_scale != "abundance") {
    totals[abs(totals / unit - 1) <= 8 * .Machine$double.eps] <- unit
  }
  truth <- mat / totals
  attr(truth, "truth_scale") <- truth_scale
  if (include_raw) list(truth = truth, raw = mat) else truth
}

benchmark_js_divergence <- function(p, q) {
  if (sum(p) <= 0 || sum(q) <= 0) {
    return(NA_real_)
  }
  p <- p / sum(p)
  q <- q / sum(q)
  m <- (p + q) / 2
  kl <- function(x) {
    keep <- x > 0
    sum(x[keep] * log2(x[keep] / m[keep]))
  }
  max(0, min(1, (kl(p) + kl(q)) / 2))
}

benchmark_compute_deconvolution_metrics <- function(
  pred_mat,
  truth_mat,
  prediction_scale = "proportion",
  celltype_map = NULL,
  sample_map = NULL,
  rare_threshold = 0.05
) {
  benchmark_assert_number(
    rare_threshold,
    "rare_threshold",
    lower = 0,
    upper = 1
  )
  prediction_scale <- match.arg(
    prediction_scale,
    c("proportion", "percent", "abundance")
  )
  pred <- as.matrix(pred_mat)
  truth <- as.matrix(truth_mat)
  benchmark_check_composition(pred)
  benchmark_check_composition(truth)
  if (
    !is.numeric(truth) ||
      any(!is.finite(truth)) ||
      any(truth < 0) ||
      any(rowSums(truth) <= 0)
  ) {
    stop(
      "Composition truth must contain finite non-negative values with positive row sums.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(pred) ||
      any(is.infinite(pred)) ||
      any(is.nan(pred)) ||
      any(pred < 0, na.rm = TRUE)
  ) {
    stop(
      "Predicted compositions must be non-negative and finite or NA.",
      call. = FALSE
    )
  }
  remap <- function(ids, mapping, expected) {
    if (is.null(mapping)) {
      return(ids)
    }
    if (
      !is.character(mapping) ||
        !length(mapping) ||
        is.null(names(mapping)) ||
        anyDuplicated(names(mapping)) ||
        !all(names(mapping) %in% ids) ||
        !all(mapping %in% expected)
    ) {
      stop("Invalid composition identifier mapping.", call. = FALSE)
    }
    ids[match(names(mapping), ids)] <- unname(mapping)
    if (anyDuplicated(ids)) {
      stop("Composition identifier mapping must be one-to-one.", call. = FALSE)
    }
    ids
  }
  rownames(pred) <- remap(rownames(pred), sample_map, rownames(truth))
  colnames(pred) <- remap(colnames(pred), celltype_map, colnames(truth))
  if (prediction_scale == "percent") {
    pred <- pred / 100
  }
  if (prediction_scale == "abundance") {
    pred <- benchmark_order_matrix(pred, rows = FALSE)
    totals <- rowSums(pred, na.rm = TRUE)
    pred <- pred / ifelse(totals > 0, totals, 1)
  }
  if (any(rowSums(pred, na.rm = TRUE) > 1 + 1e-4)) {
    stop(
      "Predicted row mass exceeds one. Check prediction_scale and all supplied cell types.",
      call. = FALSE
    )
  }
  if (
    length(intersect(rownames(pred), colnames(truth))) &&
      length(intersect(colnames(pred), rownames(truth))) &&
      (!length(intersect(rownames(pred), rownames(truth))) ||
        !length(intersect(colnames(pred), colnames(truth))))
  ) {
    stop(
      "Predicted compositions appear transposed. Supply samples in rows and cell types in columns.",
      call. = FALSE
    )
  }
  truth <- benchmark_order_matrix(truth)
  aligned <- matrix(
    NA_real_,
    nrow(truth),
    ncol(truth),
    dimnames = dimnames(truth)
  )
  rows <- intersect(rownames(truth), rownames(pred))
  cols <- intersect(colnames(truth), colnames(pred))
  aligned[rows, cols] <- pred[rows, cols, drop = FALSE]
  observed <- is.finite(aligned)
  keep <- rowSums(observed) > 0L
  present <- colSums(observed) > 0L
  coverage <- c(
    spot_coverage = mean(keep),
    celltype_coverage = mean(present),
    coverage = mean(observed)
  )
  n <- sum(keep)
  if (!n) {
    return(list(
      summary = coverage,
      per_celltype = data.frame(),
      long = data.frame(),
      n_expected = nrow(truth),
      n_evaluated = 0L,
      evaluation_status = "unscorable",
      reason = "no_matching_compositions"
    ))
  }
  p <- aligned[keep, , drop = FALSE]
  p[is.na(p)] <- 0
  t_mat <- truth[keep, , drop = FALSE]
  corr <- function(x, y, method = "pearson") {
    if (length(x) < 2L || stats::sd(x) == 0 || stats::sd(y) == 0) {
      return(NA_real_)
    }
    stats::cor(x, y, method = method)
  }
  finite_mean <- function(x) {
    if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  }
  row_js <- vapply(
    seq_len(n),
    function(i) benchmark_js_divergence(p[i, ], t_mat[i, ]),
    numeric(1)
  )
  types <- colnames(truth)
  per_ct <- do.call(
    rbind,
    lapply(seq_along(types), function(j) {
      pc <- p[, j]
      tc <- t_mat[, j]
      data.frame(
        cell_type = types[[j]],
        RMSE = sqrt(mean((pc - tc)^2)),
        MAE = mean(abs(pc - tc)),
        Pearson = corr(pc, tc),
        Spearman = corr(pc, tc, "spearman"),
        JS_distance = sqrt(benchmark_js_divergence(pc, tc)),
        present = present[[j]],
        n_observed = sum(observed[, j]),
        is_rare = mean(truth[, j]) < rare_threshold,
        stringsAsFactors = FALSE
      )
    })
  )
  pv <- as.numeric(p)
  tv <- as.numeric(t_mat)
  long <- data.frame(
    spot_id = rep(rownames(p), times = ncol(p)),
    cell_type = rep(types, each = n),
    predicted = pv,
    truth = tv,
    observed = as.vector(observed[keep, , drop = FALSE]),
    stringsAsFactors = FALSE
  )
  js_count <- sum(is.finite(row_js))
  js_types <- sum(is.finite(per_ct$JS_distance))
  result <- list(
    summary = c(
      Pearson = corr(pv, tv),
      Spearman = corr(pv, tv, "spearman"),
      RMSE = sqrt(mean((pv - tv)^2)),
      MAE = mean(abs(pv - tv)),
      JSD = finite_mean(row_js),
      celltype_JS_distance = finite_mean(per_ct$JS_distance),
      rare_RMSE = finite_mean(per_ct$RMSE[per_ct$is_rare]),
      coverage
    ),
    per_celltype = per_ct,
    long = long,
    per_sample = data.frame(
      spot_id = rownames(p),
      JSD = row_js,
      predicted_mass = rowSums(p),
      n_observed = rowSums(observed[keep, , drop = FALSE])
    ),
    metric_support = c(
      Pearson = length(tv),
      Spearman = length(tv),
      RMSE = length(tv),
      MAE = length(tv),
      JSD = js_count,
      celltype_JS_distance = js_types,
      rare_RMSE = sum(per_ct$is_rare),
      coverage = length(observed),
      spot_coverage = length(keep),
      celltype_coverage = length(present)
    ),
    n_expected = nrow(truth),
    n_evaluated = n
  )
  if (!all(observed) || js_count < n || js_types < length(types)) {
    result$evaluation_status <- "partial"
    result$reason <- if (!all(observed)) {
      "incomplete_composition"
    } else {
      "zero_mass"
    }
  }
  result
}

benchmark_run_deconvolution_core <- function(
  object,
  gold_standard,
  methods = NULL,
  reference = NULL,
  reference_label = "celltype",
  truth_scale = "auto",
  prediction_scale = "proportion",
  celltype_map = NULL,
  sample_map = NULL,
  rare_threshold = 0.05,
  allow_overlap = FALSE,
  retain_predictions = TRUE,
  method_params = list(),
  skip_failed = TRUE,
  execution = c("in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  verbose = TRUE,
  ...,
  .method_defaults = list()
) {
  execution <- match.arg(execution)
  is_spatial <- inherits(object, "Seurat")
  is_bulk <- methods::is(object, "SummarizedExperiment")
  if (!is_spatial && !is_bulk) {
    log_message(
      "{.val deconvolution} benchmarking requires a {.cls Seurat} or {.cls SummarizedExperiment} object",
      message_type = "error"
    )
  }
  if (missing(gold_standard)) {
    log_message(
      "{.arg gold_standard} is required for {.val deconvolution} benchmarking",
      message_type = "error"
    )
  }
  validate_scalar_flag(skip_failed, "skip_failed")
  resolved_truth <- benchmark_resolve_deconv_truth(
    object,
    gold_standard,
    truth_scale,
    include_raw = TRUE
  )
  truth_mat <- resolved_truth$truth
  if (is.null(methods)) {
    methods <- if (is_spatial) {
      c("RCTD", "CARD", "SPOTlight")
    } else {
      c("CIBERSORT", "MuSiC")
    }
  }
  native <- if (is_spatial) {
    spatial_deconvolution_resolve_method
  } else {
    bulk_deconvolution_resolve_method
  }
  resolve <- function(x) {
    switch(tolower(x), mean = "Mean", nnls = "NNLS", native(x))
  }
  methods <- unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  method_params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
  dots <- list(...)
  ref_info <- benchmark_check_reference(object, reference, allow_overlap)
  masked <- cbind(truth_mat, resolved_truth$raw)
  prepared <- benchmark_model_input(
    object,
    masked,
    if (is.character(gold_standard)) gold_standard,
    task = "deconvolution"
  )
  context <- benchmark_evaluation_context(
    object,
    truth_mat,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    ref_info,
    prepared$removed
  )
  context$evaluation_reference <- resolved_truth$raw
  object <- prepared$object
  if (is_bulk) {
    S4Vectors::metadata(object)[["Deconvolution"]] <- NULL
  }
  fits <- list()
  for (method in methods) {
    log_message(
      "Benchmark deconvolution method {.val {method}}",
      verbose = verbose
    )
    if (is_spatial && identical(method, "STdeconvolve")) {
      msg <- paste0(
        "STdeconvolve produces unsupervised topic weights (theta) without ",
        "named reference cell types and cannot be evaluated directly against ",
        "named cell-type gold-standard proportions"
      )
      if (!isTRUE(skip_failed)) {
        log_message(msg, message_type = "error")
      }
      fits[[method]] <- list(
        status = "unavailable",
        error = msg,
        requested_seed = as.integer(seed %||% NA_integer_)
      )
      next
    }
    m_params <- method_params[[method]] %||% list()
    if (method %in% c("Mean", "NNLS")) {
      shared <- dots
      if (method == "Mean" && length(methods) > 1L) {
        shared$sig_matrix <- NULL
      }
      args <- benchmark_method_args(
        list(
          object = object,
          method = method,
          reference = reference,
          reference_label = reference_label
        ),
        m_params,
        shared
      )
      fits[[method]] <- benchmark_fit_method(
        "benchmark_deconvolution_baseline",
        method,
        args,
        context,
        "raw"
      )
      next
    }
    if (is_spatial) {
      object@tools[[method]] <- NULL
      default_seed <- if (method == "Cell2location") 11L
      eff_seed_dec <- m_params[["seed"]] %||%
        dots[["seed"]] %||%
        seed %||%
        default_seed
      seed_src_dec <- if (!is.null(m_params[["seed"]])) {
        "method_params"
      } else if (!is.null(dots[["seed"]])) {
        "dots"
      } else if (!is.null(seed)) {
        "benchmark"
      } else if (!is.null(default_seed)) {
        "backend_default"
      } else {
        "none"
      }
      args <- benchmark_method_args(
        list(
          object = object,
          method = method,
          reference = reference,
          reference_label = reference_label,
          tool_name = method,
          verbose = verbose
        ),
        m_params[setdiff(names(m_params), "seed")],
        dots[setdiff(names(dots), "seed")]
      )
      if (method == "Cell2location") {
        args$seed <- eff_seed_dec
      }
      fun_name <- "RunSpatialDeconvolution"
      extract_mode <- "deconvolution_spatial"
    } else {
      is_bp <- identical(tolower(method), "bayesprism")
      control <- if (is_bp) dots[["gibbs.control"]] %||% list() else list()
      local_control <- if (is_bp) {
        m_params[["gibbs.control"]] %||% list()
      } else {
        list()
      }
      for (gibbs in list(control, local_control)) {
        if (!is.list(gibbs) || is.data.frame(gibbs)) {
          stop("gibbs.control must be a named list.", call. = FALSE)
        }
        validate_method_arguments(gibbs)
        if ("seed" %in% names(gibbs)) {
          benchmark_assert_number(
            gibbs[["seed"]],
            "gibbs.control seed",
            lower = 0,
            upper = .Machine$integer.max,
            integer = TRUE
          )
        }
      }
      if (
        !is.null(local_control[["seed"]]) &&
          !is.null(m_params[["seed"]]) &&
          local_control[["seed"]] != m_params[["seed"]]
      ) {
        stop("Conflicting method seed and gibbs.control seed.", call. = FALSE)
      }
      local_seed <- local_control[["seed"]] %||% m_params[["seed"]]
      common_seed <- control[["seed"]] %||% dots[["seed"]]
      default_seed <- if (is_bp || method == "CIBERSORT") 123L
      eff_seed_dec <- local_seed %||% common_seed %||% seed %||% default_seed
      seed_src_dec <- if (!is.null(local_seed)) {
        "method_params"
      } else if (!is.null(common_seed)) {
        "dots"
      } else if (!is.null(seed)) {
        "benchmark"
      } else if (!is.null(default_seed)) {
        "backend_default"
      } else {
        "none"
      }
      m_params[["seed"]] <- NULL
      if (is_bp) {
        m_params$gibbs.control <- utils::modifyList(control, local_control)
        m_params$gibbs.control$seed <- as.integer(eff_seed_dec)
      } else if (method == "CIBERSORT") {
        m_params$seed <- as.integer(eff_seed_dec)
      }
      args <- benchmark_method_args(
        list(
          object = object,
          reference = reference,
          method = method,
          group.by = reference_label,
          verbose = verbose
        ),
        m_params,
        dots[setdiff(names(dots), "seed")]
      )
      fun_name <- "RunDeconvolution"
      extract_mode <- "deconvolution_bulk"
    }

    exec_res <- benchmark_execute_method_call(
      fun_name = fun_name,
      args = args,
      execution = execution,
      extract_mode = extract_mode,
      extract_opts = list(method = method),
      seed = eff_seed_dec,
      requested_seed = seed,
      seed_source = seed_src_dec,
      timeout = timeout,
      poll_interval = poll_interval
    )

    fits[[method]] <- benchmark_fit_info(exec_res, fun_name, args, method)
  }
  benchmark_evaluate_deconvolution(
    fits,
    truth_mat,
    context,
    if (is_spatial) "spatial" else "bulk",
    reference_label,
    skip_failed,
    prediction_scale,
    celltype_map,
    sample_map,
    rare_threshold
  )
}

benchmark_evaluate_deconvolution <- function(
  fits,
  truth,
  context,
  mode = "bulk",
  reference_label = NULL,
  skip_failed = TRUE,
  prediction_scale = "proportion",
  celltype_map = NULL,
  sample_map = NULL,
  rare_threshold = 0.05
) {
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      if (
        identical(
          fits[[method]]$function_name,
          "benchmark_deconvolution_baseline"
        ) &&
          !identical(prediction_scale, "proportion")
      ) {
        stop(
          method,
          " returns proportions. Use prediction_scale = 'proportion'.",
          call. = FALSE
        )
      }
      result <- benchmark_compute_deconvolution_metrics(
        value,
        truth,
        prediction_scale,
        celltype_map,
        sample_map,
        rare_threshold
      )
      if (!isTRUE(result$n_evaluated > 0L)) {
        result$evaluation_status <- "unscorable"
        result$reason <- "no_matching_compositions"
      }
      result
    },
    skip_failed
  )
  measures <- rbind(
    benchmark_measure(c("Pearson", "Spearman")),
    benchmark_measure(
      c("RMSE", "MAE", "JSD", "celltype_JS_distance", "rare_RMSE"),
      "lower"
    ),
    benchmark_measure(
      c("spot_coverage", "celltype_coverage", "coverage"),
      category = "completeness",
      ranking = FALSE
    )
  )
  context$dimensions$n_truth_units <- nrow(truth)
  context$dimensions$n_celltypes <- ncol(truth)
  benchmark_collect_scores(
    "deconvolution",
    fits,
    scores,
    measures,
    context,
    policy = list(
      mode = mode,
      truth_scale = attr(truth, "truth_scale"),
      prediction_scale = prediction_scale,
      mapping = rlang::hash(list(celltype_map, sample_map)),
      rare_threshold = rare_threshold,
      missing_celltype_fill = 0,
      missing_spot = "exclude_and_report",
      coverage = "finite_entries_before_fill",
      JSD = "mean_row_divergence_base2",
      celltype_JS_distance = "mean_column_sqrt_divergence_base2",
      zero_mass = "exclude_from_JS_and_report_support"
    ),
    artifacts = list(
      mode = mode,
      per_celltype = benchmark_bind_table(scores, "per_celltype"),
      per_sample = benchmark_bind_table(scores, "per_sample")
    ),
    parameters = list(
      reference_label = reference_label,
      truth_scale = attr(truth, "truth_scale"),
      prediction_scale = prediction_scale,
      celltype_map = celltype_map,
      sample_map = sample_map,
      rare_threshold = rare_threshold
    ),
    predictions = benchmark_bind_table(scores, "long")
  )
}

benchmark_grn_extract_columns <- function(df) {
  cols <- colnames(df)
  src_candidates <- c("source", "regulator", "TF", "tf", "from", "Gene1")
  tgt_candidates <- c("target", "gene", "to", "Gene2")
  score_candidates <- c(
    "score",
    "importance",
    "weight",
    "raw_score",
    "coef",
    "cor"
  )
  src <- src_candidates[src_candidates %in% cols][1L]
  tgt <- tgt_candidates[tgt_candidates %in% cols][1L]
  sc <- score_candidates[score_candidates %in% cols][1L]
  if (is.na(src) || is.na(tgt)) {
    log_message(
      "Edge table must contain regulator/source and target columns",
      message_type = "error"
    )
  }
  list(source = src, target = tgt, score = sc)
}

benchmark_grn_keys <- function(edges, directed, strict = FALSE) {
  if (is.character(edges)) {
    parts <- strsplit(edges, "\t", fixed = TRUE)
    if (any(lengths(parts) != 2L)) {
      stop(
        "Use source and target columns or tab-separated edge identifiers.",
        call. = FALSE
      )
    }
    edges <- data.frame(
      source = vapply(parts, `[[`, character(1), 1L),
      target = vapply(parts, `[[`, character(1), 2L)
    )
  }
  if (!is.data.frame(edges)) {
    stop("Expected an edge table.", call. = FALSE)
  }
  columns <- benchmark_grn_extract_columns(edges)
  a <- as.character(edges[[columns$source]])
  b <- as.character(edges[[columns$target]])
  if (any(grepl("[\t\r\n]", c(a, b)))) {
    stop("Invalid control characters in an edge identifier.", call. = FALSE)
  }
  valid <- !is.na(a) & !is.na(b) & nzchar(trimws(a)) & nzchar(trimws(b))
  if (strict && any(!valid)) {
    stop(
      "Missing regulator or target identifiers in a reference network.",
      call. = FALSE
    )
  }
  if (!length(a)) {
    return(character())
  }
  if (!directed) {
    ids <- sort(unique(c(a, b)), method = "radix", na.last = TRUE)
    swap <- match(a, ids) > match(b, ids)
    original <- a[swap]
    a[swap] <- b[swap]
    b[swap] <- original
  }
  key <- paste(a, b, sep = "\t")
  key[!valid | a == b] <- NA_character_
  key
}

benchmark_grn_candidates <- function(
  candidate_edges,
  directed,
  top_k,
  gold_standard,
  negative_edges = NULL
) {
  validate_scalar_flag(directed, "directed")
  if (!is.null(top_k)) {
    benchmark_assert_number(
      top_k,
      "top_k",
      lower = 1,
      upper = .Machine$integer.max,
      integer = TRUE
    )
  }
  normalize <- function(edges) {
    keys <- benchmark_grn_keys(edges, directed, TRUE)
    sort(unique(keys[!is.na(keys)]), method = "radix")
  }
  gold <- normalize(gold_standard)
  if (!length(gold)) {
    stop("No valid positive edges in the reference network.", call. = FALSE)
  }
  source <- if (is.null(candidate_edges)) "shared_union" else "user_supplied"
  if (is.list(candidate_edges) && !is.data.frame(candidate_edges)) {
    genes <- candidate_edges[["genes"]]
    regulators <- candidate_edges[["regulators"]] %||% genes
    targets <- candidate_edges[["targets"]] %||% genes
    if (
      !length(regulators) ||
        !length(targets) ||
        (!is.null(genes) && length(candidate_edges) > 1L)
    ) {
      stop(
        "Define a candidate space using genes or both regulators and targets.",
        call. = FALSE
      )
    }
    source <- if (is.null(genes)) "regulator_target" else "all_gene_pairs"
    regulators <- unique(regulators)
    targets <- unique(targets)
    benchmark_check_edge_count(regulators, targets)
    candidate_edges <- expand.grid(
      source = regulators,
      target = targets,
      stringsAsFactors = FALSE
    )
  }
  candidates <- if (!is.null(candidate_edges)) normalize(candidate_edges)
  original <- candidates
  if (!is.null(negative_edges)) {
    negative <- normalize(negative_edges)
    if (length(intersect(gold, negative))) {
      stop(
        "A reference edge cannot be both positive and negative.",
        call. = FALSE
      )
    }
    if (!length(negative)) {
      stop("No valid verified negative edges.", call. = FALSE)
    }
    known <- union(gold, negative)
    candidates <- if (is.null(candidates)) {
      known
    } else {
      intersect(candidates, known)
    }
    source <- "verified_labels"
  }
  if (!is.null(candidates) && !length(candidates)) {
    stop("The candidate edge universe is empty.", call. = FALSE)
  }
  list(keys = candidates, source = source, gold = gold, original = original)
}

benchmark_grn_weights <- function(edges) {
  name <- benchmark_grn_extract_columns(edges)$score
  if (is.na(name)) {
    return(rep(1, nrow(edges)))
  }
  x <- edges[[name]]
  y <- if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
  if (any(!is.na(x) & !is.finite(y)) || any(is.nan(y))) {
    stop("GRN weights must be finite numeric values or NA.", call. = FALSE)
  }
  abs(y)
}

benchmark_compute_grn_metrics <- function(
  edges_df,
  gold_df,
  top_k = NULL,
  directed = TRUE,
  candidate_edges = NULL
) {
  if (!is.null(top_k)) {
    benchmark_assert_number(
      top_k,
      "top_k",
      lower = 1,
      upper = .Machine$integer.max,
      integer = TRUE
    )
  }
  gold_keys <- unique(benchmark_grn_keys(gold_df, directed))
  gold_keys <- gold_keys[!is.na(gold_keys)]
  cand_keys <- NULL
  if (!is.null(candidate_edges)) {
    cand_keys <- if (is.character(candidate_edges)) {
      candidate_edges
    } else {
      benchmark_grn_keys(candidate_edges, directed)
    }
    cand_keys <- unique(cand_keys[!is.na(cand_keys) & nzchar(cand_keys)])
    gold_keys <- intersect(gold_keys, cand_keys)
  }
  n_gold_total <- length(gold_keys)
  keys <- benchmark_grn_keys(edges_df, directed)
  edge_sc <- benchmark_grn_weights(edges_df)
  edge_valid <- !is.na(keys) & is.finite(edge_sc)
  if (!any(edge_valid) || n_gold_total == 0L) {
    return(list(
      summary = c(
        AUPRC = NA_real_,
        AUROC = NA_real_,
        EPR = NA_real_,
        F1_topK = NA_real_,
        precision_topK = NA_real_,
        recall_topK = NA_real_,
        coverage = if (n_gold_total > 0L) 0 else NA_real_
      ),
      curve = data.frame(),
      top_edges = character(),
      baseline_precision = if (!is.null(cand_keys) && length(cand_keys) > 0L) {
        n_gold_total / length(cand_keys)
      } else {
        NA_real_
      },
      k_used = as.integer(top_k %||% n_gold_total),
      n_universe = if (!is.null(cand_keys)) {
        as.integer(length(cand_keys))
      } else {
        as.integer(n_gold_total)
      },
      n_expected = as.integer(n_gold_total),
      n_evaluated = length(intersect(
        keys[edge_valid],
        cand_keys %||% keys[edge_valid]
      ))
    ))
  }

  ekeys <- keys[edge_valid]
  esc <- edge_sc[edge_valid]
  if (!is.null(cand_keys)) {
    in_cand <- ekeys %in% cand_keys
    ekeys <- ekeys[in_cand]
    esc <- esc[in_cand]
  }
  if (length(ekeys) > 0L) {
    max_sc <- tapply(esc, ekeys, max)
    ekeys <- names(max_sc)
    esc <- as.numeric(unname(max_sc))
    ord <- order(-esc, ekeys, method = "radix")
    ekeys <- ekeys[ord]
    esc <- esc[ord]
  }

  n_pred <- length(ekeys)
  k_use <- as.integer(top_k %||% n_gold_total)
  if (n_pred == 0L) {
    n_univ_0 <- if (!is.null(cand_keys)) length(cand_keys) else n_gold_total
    return(list(
      summary = c(
        AUPRC = 0,
        AUROC = NA_real_,
        EPR = 0,
        F1_topK = 0,
        precision_topK = 0,
        recall_topK = 0,
        coverage = 0
      ),
      curve = data.frame(
        recall = c(0, 1),
        precision = c(0, 0),
        fpr = c(0, 1),
        tpr = c(0, 1)
      ),
      top_edges = character(),
      baseline_precision = if (n_univ_0 > 0L) {
        n_gold_total / n_univ_0
      } else {
        NA_real_
      },
      k_used = as.integer(k_use),
      n_universe = as.integer(n_univ_0),
      n_expected = as.integer(n_gold_total),
      n_evaluated = 0L
    ))
  }

  labels_pred <- as.integer(ekeys %in% gold_keys)
  n_pos_found <- sum(labels_pred)
  cov_gold <- n_pos_found / n_gold_total

  if (!is.null(cand_keys)) {
    unpred_keys <- setdiff(cand_keys, ekeys)
    n_unpred_pos <- sum(unpred_keys %in% gold_keys)
    n_unpred_neg <- length(unpred_keys) - n_unpred_pos
    n_universe <- length(cand_keys)
  } else {
    n_unpred_pos <- n_gold_total - n_pos_found
    n_unpred_neg <- 0L
    n_universe <- max(n_pred + n_unpred_pos, n_gold_total)
  }
  n_neg_pred <- n_pred - n_pos_found
  n_neg_total <- n_neg_pred + n_unpred_neg
  baseline_prec <- n_gold_total / max(1L, n_universe)

  grp_rle <- rle(esc)
  grp_ends <- cumsum(grp_rle$lengths)
  n_grp <- length(grp_ends)
  grp_n <- grp_rle$lengths
  grp_pos <- diff(c(0, cumsum(labels_pred)[grp_ends]))
  grp_neg <- grp_n - grp_pos
  included <- pmin(1, pmax(0, (k_use - (grp_ends - grp_n)) / grp_n))
  tp_topk <- sum(grp_pos * included)
  top_edge_idx <- seq_len(min(n_pred, k_use))
  top_edges <- ekeys[top_edge_idx]
  prec_k <- tp_topk / k_use
  rec_k <- tp_topk / n_gold_total
  f1_k <- if (prec_k + rec_k > 0) 2 * prec_k * rec_k / (prec_k + rec_k) else 0
  epr <- if (is.finite(baseline_prec) && baseline_prec > 0) {
    prec_k / baseline_prec
  } else {
    NA_real_
  }

  tp_grp <- cumsum(grp_pos)
  fp_grp <- cumsum(grp_neg)
  tot_grp <- tp_grp + fp_grp
  prec_grp <- tp_grp / tot_grp
  rec_grp <- tp_grp / n_gold_total

  d_rec <- c(rec_grp[[1L]], diff(rec_grp))
  auprc <- sum(d_rec * prec_grp)

  auroc <- if (n_neg_total == 0L) {
    NA_real_
  } else {
    tpr_grp <- tp_grp / n_gold_total
    fpr_grp <- fp_grp / n_neg_total
    fpr_ext <- c(0, fpr_grp)
    tpr_ext <- c(0, tpr_grp)
    if (n_unpred_pos > 0L || n_unpred_neg > 0L) {
      fpr_ext <- c(fpr_ext, 1)
      tpr_ext <- c(tpr_ext, 1)
    }
    sum(diff(fpr_ext) * (tpr_ext[-length(tpr_ext)] + tpr_ext[-1L]) * 0.5)
  }

  idx <- unique(round(seq(1, n_grp, length.out = min(200L, n_grp))))
  rec_curve <- c(0, rec_grp[idx])
  prec_curve <- c(prec_grp[[1L]], prec_grp[idx])
  fpr_curve <- if (n_neg_total > 0L) {
    c(0, fp_grp[idx] / n_neg_total)
  } else {
    rep(NA_real_, length(idx) + 1L)
  }
  tpr_curve <- if (n_neg_total > 0L) {
    c(0, tp_grp[idx] / n_gold_total)
  } else {
    rep(NA_real_, length(idx) + 1L)
  }
  if ((n_unpred_pos > 0L || n_unpred_neg > 0L) && n_neg_total > 0L) {
    fpr_curve <- c(fpr_curve, 1)
    tpr_curve <- c(tpr_curve, 1)
    rec_curve <- c(rec_curve, NA_real_)
    prec_curve <- c(prec_curve, NA_real_)
  }
  curve_df <- data.frame(
    recall = rec_curve,
    precision = prec_curve,
    fpr = fpr_curve,
    tpr = tpr_curve,
    stringsAsFactors = FALSE
  )

  list(
    summary = c(
      AUPRC = as.numeric(auprc),
      AUROC = as.numeric(auroc),
      EPR = as.numeric(epr),
      F1_topK = as.numeric(f1_k),
      precision_topK = as.numeric(prec_k),
      recall_topK = as.numeric(rec_k),
      coverage = as.numeric(cov_gold)
    ),
    curve = curve_df,
    top_edges = top_edges,
    baseline_precision = as.numeric(baseline_prec),
    k_used = as.integer(k_use),
    n_universe = as.integer(n_universe),
    n_expected = as.integer(n_gold_total),
    n_evaluated = as.integer(n_pred)
  )
}

benchmark_pairwise_jaccard <- function(set_list) {
  nms <- names(set_list)
  k <- length(nms)
  if (k == 0L) {
    return(matrix(numeric(), 0L, 0L))
  }
  mat <- matrix(NA_real_, nrow = k, ncol = k, dimnames = list(nms, nms))
  for (i in seq_len(k)) {
    si <- unique(as.character(set_list[[i]]))
    for (j in seq_len(k)) {
      sj <- unique(as.character(set_list[[j]]))
      if (i == j) {
        mat[i, j] <- 1
      } else {
        u <- length(union(si, sj))
        mat[i, j] <- if (u == 0L) NA_real_ else length(intersect(si, sj)) / u
      }
    }
  }
  mat
}

benchmark_run_grn_core <- function(
  srt,
  gold_standard,
  methods = NULL,
  method_params = list(),
  top_k = NULL,
  directed = TRUE,
  candidate_edges = NULL,
  negative_edges = NULL,
  replicates = NULL,
  binding = NULL,
  prior_edges = NULL,
  perturbation = NULL,
  holdout_regulators = NULL,
  retain_predictions = FALSE,
  skip_failed = TRUE,
  execution = c("in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  verbose = TRUE,
  ...,
  .method_defaults = list()
) {
  execution <- match.arg(execution)
  if (missing(gold_standard) || !is.data.frame(gold_standard)) {
    log_message(
      "{.arg gold_standard} must be a reference edge {.cls data.frame} for {.val grn} benchmarking",
      message_type = "error"
    )
  }
  space <- benchmark_grn_candidates(
    candidate_edges,
    directed,
    top_k,
    gold_standard,
    negative_edges
  )
  validate_scalar_flag(skip_failed, "skip_failed")
  resolve <- function(x) {
    if (tolower(x) == "correlation") "Correlation" else grn_display_method(x)
  }
  methods <- if (is.null(methods)) {
    c("PPCOR", "GNIPLR", "GRNBoost2")
  } else {
    unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  }
  method_params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
  dots <- list(...)
  context <- benchmark_evaluation_context(
    srt,
    gold_standard,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions
  )
  fits <- list()
  for (method in methods) {
    log_message("Benchmark GRN method {.val {method}}", verbose = verbose)
    m_params <- method_params[[method]] %||% list()
    if (method == "Correlation") {
      args <- benchmark_method_args(
        list(
          object = srt,
          candidate_keys = space$original,
          directed = directed
        ),
        m_params,
        dots
      )
      fits[[method]] <- benchmark_fit_method(
        "benchmark_correlation",
        method,
        args,
        context,
        "raw"
      )
      next
    }
    seed_src <- if ("seed" %in% names(m_params)) {
      "method_params"
    } else if (!is.null(seed)) {
      "benchmark"
    } else {
      "backend_default"
    }
    eff_seed <- m_params[["seed"]] %||% seed %||% 1234L
    m_params$seed <- NULL
    args <- benchmark_method_args(
      list(
        object = srt,
        methods = method,
        return_type = "result",
        verbose = verbose,
        seed = as.integer(eff_seed)
      ),
      m_params,
      dots
    )
    exec_res <- benchmark_execute_method_call(
      fun_name = "RunGRN",
      args = args,
      execution = execution,
      extract_mode = "grn",
      seed = eff_seed,
      requested_seed = seed,
      seed_source = seed_src,
      timeout = timeout,
      poll_interval = poll_interval
    )
    fits[[method]] <- benchmark_fit_info(exec_res, "RunGRN", args, method)
  }
  context$space <- space
  benchmark_evaluate_grn(
    fits,
    gold_standard,
    context,
    top_k,
    directed,
    candidate_edges,
    skip_failed,
    verbose,
    negative_edges,
    replicates,
    binding,
    prior_edges,
    perturbation,
    holdout_regulators
  )
}

benchmark_evaluate_grn <- function(
  fits,
  gold_standard,
  context,
  top_k = NULL,
  directed = TRUE,
  candidate_edges = NULL,
  skip_failed = TRUE,
  verbose = FALSE,
  negative_edges = NULL,
  replicates = NULL,
  binding = NULL,
  prior_edges = NULL,
  perturbation = NULL,
  holdout_regulators = NULL
) {
  replicates <- benchmark_named_inputs(replicates, fits, "grn")
  if (
    !is.null(replicates) &&
      (is.null(names(replicates)) ||
        anyDuplicated(names(replicates)) ||
        !all(names(replicates) %in% names(fits)))
  ) {
    stop("Provide replicate networks keyed by fitted method.", call. = FALSE)
  }
  if (!is.null(holdout_regulators) && is.null(perturbation)) {
    stop(
      "Provide independent response data for held-out regulators.",
      call. = FALSE
    )
  }
  evidence_inputs <- list(
    replicates = replicates,
    binding = binding,
    prior_edges = prior_edges,
    perturbation = perturbation,
    holdout_regulators = holdout_regulators
  )
  space <- context$space %||%
    benchmark_grn_candidates(
      candidate_edges,
      directed,
      top_k,
      gold_standard,
      negative_edges
    )
  raw_edges <- list()
  undirected_methods <- character()
  for (method in names(fits)) {
    exec_res <- fits[[method]]
    if (identical(exec_res$status, "success")) {
      edges_val <- if (
        is.list(exec_res$value) && !is.data.frame(exec_res$value)
      ) {
        exec_res$value$edges
      } else {
        exec_res$value
      }
      if (is.list(exec_res$value) && isFALSE(exec_res$value$native_directed)) {
        undirected_methods <- c(undirected_methods, method)
      }
      if (is.data.frame(edges_val)) {
        raw_edges[[method]] <- edges_val
      }
    }
  }

  if (isTRUE(directed) && length(undirected_methods) > 0L) {
    log_message(
      "Undirected GRN method(s) {.val {undirected_methods}} evaluated under {.code directed = TRUE}; consider {.code directed = FALSE} for undirected comparison",
      message_type = "warning",
      verbose = verbose
    )
  }

  candidate_space_source <- context$candidate_source %||% space$source
  shared_candidates <- space$keys
  if (is.null(shared_candidates)) {
    candidates <- lapply(raw_edges, function(x) {
      tryCatch(
        benchmark_grn_keys(x, directed)[is.finite(benchmark_grn_weights(x))],
        error = function(e) character()
      )
    })
    shared_candidates <- sort(
      unique(c(space$gold, unlist(candidates, use.names = FALSE))),
      method = "radix",
      na.last = NA
    )
  }
  original_universe <- shared_candidates
  prior <- if (is.null(prior_edges)) {
    character()
  } else {
    intersect(
      shared_candidates,
      benchmark_grn_keys(prior_edges, directed, TRUE)
    )
  }
  shared_candidates <- setdiff(shared_candidates, prior)
  positives <- intersect(space$gold, shared_candidates)
  if (directed) {
    gold_ids <- benchmark_grn_keys(gold_standard, TRUE)
    gold_by_tf <- split(seq_along(gold_ids), sub("\t.*", "", gold_ids))
    universe_by_tf <- split(
      shared_candidates,
      sub("\t.*", "", shared_candidates)
    )
  }
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      edges <- raw_edges[[method]]
      if (!is.data.frame(edges)) {
        stop("Unable to extract edge table from GRN result.", call. = FALSE)
      }
      out <- benchmark_compute_grn_metrics(
        edges,
        gold_standard,
        top_k,
        directed,
        shared_candidates
      )
      predicted <- benchmark_grn_keys(edges, directed)
      out$summary <- c(
        out$summary,
        n_edges = nrow(edges),
        n_scored_edges = out$n_evaluated,
        candidate_coverage = if (length(shared_candidates)) {
          out$n_evaluated / length(shared_candidates)
        } else {
          NA_real_
        }
      )
      out$metric_support <- c(
        AUPRC = length(positives),
        AUROC = if (length(positives)) length(shared_candidates) else 0L,
        EPR = out$k_used,
        F1_topK = out$k_used,
        precision_topK = out$k_used,
        recall_topK = length(positives),
        coverage = length(positives),
        candidate_coverage = length(shared_candidates)
      )
      if (directed && !isFALSE(value$native_directed) && length(positives)) {
        by_tf <- split(seq_along(predicted), sub("\t.*", "", predicted))
        tfs <- intersect(names(gold_by_tf), names(universe_by_tf))
        out$per_tf <- do.call(
          rbind,
          lapply(tfs, function(tf) {
            ev <- benchmark_compute_grn_metrics(
              edges[by_tf[[tf]] %||% integer(), , drop = FALSE],
              gold_standard[gold_by_tf[[tf]], , drop = FALSE],
              top_k,
              TRUE,
              universe_by_tf[[tf]]
            )
            data.frame(
              regulator = tf,
              n_positive = ev$n_expected,
              n_scored = ev$n_evaluated,
              as.list(ev$summary),
              check.names = FALSE
            )
          })
        )
        sc <- benchmark_grn_extract_columns(edges)$score
        if (
          "sign" %in%
            names(gold_standard) &&
            ("sign" %in% names(edges) || !is.na(sc))
        ) {
          sign_pred <- if ("sign" %in% names(edges)) edges$sign else edges[[sc]]
          if (is.numeric(gold_standard$sign) && is.numeric(sign_pred)) {
            shared <- intersect(positives, predicted)
            if (
              !"sign" %in% names(edges) && !any(sign_pred < 0, na.rm = TRUE)
            ) {
              shared <- character()
            }
            unique_sign <- function(ids, signs) {
              ok <- ids %in% shared & is.finite(signs) & signs != 0
              groups <- split(sign(signs[ok]), ids[ok])
              vapply(
                groups,
                function(x) if (length(unique(x)) == 1L) x[[1L]] else NA_real_,
                numeric(1)
              )
            }
            p <- unique_sign(predicted, sign_pred)[shared]
            g <- unique_sign(gold_ids, gold_standard$sign)[shared]
            ok <- is.finite(p) & is.finite(g)
            out$summary <- c(
              out$summary,
              sign_agreement = if (any(ok)) mean(p[ok] == g[ok]) else NA_real_
            )
            out$metric_support <- c(
              out$metric_support,
              sign_agreement = sum(ok)
            )
          }
        }
      }
      if (
        !is.null(replicates[[method]]) ||
          !is.null(binding) ||
          !is.null(perturbation)
      ) {
        ev <- benchmark_network_evidence(
          edges,
          directed,
          value$native_directed,
          original_universe,
          max(1L, out$k_used),
          binding,
          prior_edges,
          perturbation,
          holdout_regulators,
          replicates[[method]],
          candidate_space_source == "shared_union"
        )
        out$summary <- c(out$summary, ev$summary)
        out$metric_support <- c(out$metric_support, ev$metric_support)
        for (key in setdiff(names(ev), c("summary", "metric_support"))) {
          out[[key]] <- ev[[key]]
        }
      }
      if (!is.null(context$distance_background)) {
        distance <- benchmark_distance_recovery(
          context$distance_background,
          edges,
          shared_candidates,
          positives,
          out$k_used,
          prior_edges,
          directed
        )
        out$distance_background <- distance$table
        out$summary <- c(
          out$summary,
          distance_matched_enrichment = distance$enrichment,
          distance_matched_coverage = distance$coverage
        )
        out$metric_support <- c(
          out$metric_support,
          distance_matched_enrichment = distance$support,
          distance_matched_coverage = distance$selected
        )
      }
      if (!isTRUE(out$n_evaluated > 0L) || !isTRUE(out$n_expected > 0L)) {
        out$evaluation_status <- "unscorable"
        out$reason <- "no_candidate_overlap"
        out$summary[intersect(
          names(out$summary),
          c("AUPRC", "AUROC", "EPR", "F1_topK", "precision_topK", "recall_topK")
        )] <- NA_real_
      }
      out$n_evaluated <- as.integer(round(
        out$summary[["coverage"]] * out$n_expected
      ))
      if (is.na(out$n_evaluated)) {
        out$n_evaluated <- 0L
      }
      out
    },
    skip_failed
  )
  good <- Filter(function(x) !is.null(x$summary), scores)
  first <- if (length(good)) good[[1L]]
  top <- lapply(good, function(x) x$top_edges)
  measures <- rbind(
    benchmark_measure(c(
      "AUPRC",
      "AUROC",
      "EPR",
      "F1_topK",
      "precision_topK",
      "recall_topK"
    )),
    if ("sign" %in% names(gold_standard)) benchmark_measure("sign_agreement"),
    if (!is.null(context$distance_background)) {
      benchmark_measure(
        c("distance_matched_enrichment", "distance_matched_coverage"),
        category = c("recovery", "completeness"),
        ranking = c(TRUE, FALSE)
      )
    },
    if (!is.null(replicates)) {
      benchmark_measure(
        c(
          "top_edge_jaccard",
          "regulon_jaccard",
          "edge_rank_correlation",
          "direction_stability"
        ),
        category = "stability",
        ranking = FALSE
      )
    },
    if (!is.null(binding)) {
      benchmark_measure(
        c("binding_recall", "binding_enrichment"),
        category = "binding",
        ranking = FALSE
      )
    },
    if (!is.null(perturbation)) {
      benchmark_measure(
        c(
          "response_rank_correlation",
          "response_direction_agreement",
          "response_recall",
          "response_enrichment",
          "response_coverage"
        ),
        category = "response",
        ranking = FALSE
      )
    },
    benchmark_measure(
      c("coverage", "candidate_coverage"),
      category = "completeness",
      ranking = FALSE
    ),
    benchmark_measure(
      c("n_edges", "n_scored_edges"),
      category = "diagnostic",
      comparable = FALSE,
      ranking = FALSE
    )
  )
  if (!length(positives)) {
    measures$ranking <- measures$comparable <- FALSE
  }
  if (identical(context$candidate_source, "shared_union")) {
    candidate_space_source <- "shared_union"
  }
  policy <- list(
    directed = directed,
    candidate_space_source = candidate_space_source,
    candidate_hash = rlang::hash(original_universe),
    original_candidate_hash = rlang::hash(space$original),
    k_rule = if (is.null(top_k)) "reference_size" else "fixed",
    k_requested = top_k,
    denominator = "requested_k_including_unfilled_slots",
    negative_policy = if (is.null(negative_edges)) {
      "unlabeled_as_background"
    } else {
      "verified_only"
    },
    self_loops = "excluded",
    duplicate_edges = "max_absolute_weight",
    graph_direction = undirected_methods,
    ap_definition = "threshold_average_precision_missing_positives_unrecovered",
    n_universe = first$n_universe %||% NA_integer_,
    k_used = first$k_used %||% NA_integer_,
    tie_handling = "group_midrank_and_proportional_topk",
    evidence_ties = "include_all_tied_edges_at_cutoff",
    prior_handling = "exclude_declared_priors_from_independent_evidence",
    prior_audit = list(
      candidates = length(original_universe),
      excluded = length(prior),
      excluded_positive = length(intersect(prior, space$gold)),
      independent_positive = length(positives)
    ),
    evidence_hashes = lapply(evidence_inputs, function(x) {
      if (!is.null(x)) rlang::hash(x)
    }),
    response_rule = "absolute_response_spearman_and_signed_effect_by_supplied_direction",
    holdout_regulators = holdout_regulators,
    holdout_source = if (!is.null(holdout_regulators)) "caller_declared"
  )
  context$dimensions$n_gold_edges <- nrow(gold_standard)
  benchmark_collect_scores(
    "grn",
    fits,
    scores,
    measures,
    context,
    policy,
    artifacts = list(
      evaluation_reference = if (isTRUE(context$retain_predictions)) {
        gold_standard
      },
      curves = benchmark_bind_table(scores, "curve"),
      overlap_jaccard = benchmark_pairwise_jaccard(top),
      per_tf = benchmark_bind_table(scores, "per_tf"),
      negative_edges = negative_edges,
      replicate_metrics = benchmark_bind_table(scores, "replicate_metrics"),
      binding_metrics = benchmark_bind_table(scores, "binding_metrics"),
      distance_background = benchmark_bind_table(scores, "distance_background"),
      response_metrics = benchmark_bind_table(scores, "response_metrics"),
      response_audit = benchmark_bind_table(scores, "response_audit"),
      response_enrichment = benchmark_bind_table(scores, "response_enrichment"),
      evidence_limits = lapply(scores, function(x) x$evidence_limits),
      evidence_inputs = if (isTRUE(context$retain_predictions)) evidence_inputs,
      top_edges = top,
      baseline_precision = first$baseline_precision %||% NA_real_,
      original_candidates = space$original,
      candidate_edges = original_universe,
      candidate_space_source = candidate_space_source,
      n_universe = policy$n_universe,
      k_used = policy$k_used,
      undirected_methods = undirected_methods
    ),
    parameters = c(list(top_k = top_k), policy)
  )
}

benchmark_ccc_positive_rows <- function(df, thresh, score_threshold) {
  if (!nrow(df)) {
    return(integer())
  }
  retained <- df[["native_retained"]]
  keep <- if (is.null(retained)) {
    rep(TRUE, nrow(df))
  } else {
    as.logical(retained) %in% TRUE
  }
  if (!is.null(score_threshold)) {
    if (!is.numeric(df[["score"]]) || !any(is.finite(df$score))) {
      stop(
        "A numeric score column with finite values is required for score filtering.",
        call. = FALSE
      )
    }
    return(which(keep & is.finite(df$score) & df$score >= score_threshold))
  }
  basis <- df[["significance_basis"]] %||% rep(NA_character_, nrow(df))
  untested <- basis %in%
    c("not_tested", "none", "cellphonedb_detection", "cellphonedb_degs")
  type <- df[["pvalue_type"]] %||% rep(NA_character_, nrow(df))
  pcols <- intersect(c("padj", "p_adj", "pvalue", "p_val"), names(df))
  compare <- function(field, rows, rank) {
    value <- df[[field]][rows]
    pv <- suppressWarnings(as.numeric(as.character(value)))
    if (
      any(!is.finite(pv) & !is.na(value)) || any(pv < 0 | pv > 1, na.rm = TRUE)
    ) {
      stop(
        "CCC probabilities and normalized ranks must be numeric values in [0, 1].",
        call. = FALSE
      )
    }
    if (!any(is.finite(pv))) {
      if (rank) {
        stop("No usable normalized CCC ranks.", call. = FALSE)
      }
      if (is.null(retained) || any(!is.na(basis[rows]))) {
        stop(
          "No usable CCC test values. Supply a declared score threshold for untested scores.",
          call. = FALSE
        )
      }
      return(keep[rows])
    }
    is.finite(pv) & pv <= thresh
  }
  ranked <- rep(FALSE, nrow(df))
  for (field in c("specificity_rank", "aggregate_rank")) {
    declared <- type %in% paste0(field, "_not_pvalue")
    implicit <- is.na(type) &
      !ranked &
      (untested | !length(pcols)) &
      field %in% names(df)
    idx <- which(declared | implicit)
    if (!length(idx)) {
      next
    }
    key <- if (field %in% names(df)) field else "pvalue"
    if (!key %in% names(df)) {
      stop("No usable normalized CCC ranks.", call. = FALSE)
    }
    keep[idx] <- keep[idx] & compare(key, idx, TRUE)
    ranked[idx] <- TRUE
  }
  if (is.null(retained)) {
    keep[untested & !ranked] <- FALSE
  }
  tested <- which(!untested & !ranked)
  if (length(tested)) {
    if (length(pcols)) {
      keep[tested] <- keep[tested] & compare(pcols[[1L]], tested, FALSE)
    } else if (
      "significant" %in% names(df) && any(!is.na(df$significant[tested]))
    ) {
      keep[tested] <- keep[tested] &
        (as.logical(df$significant[tested]) %in% TRUE)
    } else if (
      any(
        basis[tested] %in%
          c("pvalue", "padj", "cellphonedb_statistical", "spatial_permutation")
      )
    ) {
      stop(
        "No usable CCC test values. Supply the original test results.",
        call. = FALSE
      )
    }
  }
  which(keep)
}

benchmark_ccc_filter_positives <- function(
  df,
  thresh = 0.05,
  score_threshold = NULL
) {
  if (!is.data.frame(df) || !nrow(df)) {
    return(df)
  }
  df[benchmark_ccc_positive_rows(df, thresh, score_threshold), , drop = FALSE]
}

benchmark_ccc_col_valid <- function(df, col) {
  if (!col %in% colnames(df)) {
    return(rep(FALSE, nrow(df)))
  }
  vals <- as.character(df[[col]])
  !is.na(vals) & nzchar(trimws(vals))
}

benchmark_ccc_table_granularity <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(character())
  }
  v_s <- benchmark_ccc_col_valid(df, "sender")
  v_r <- benchmark_ccc_col_valid(df, "receiver")
  v_l <- benchmark_ccc_col_valid(df, "ligand")
  v_rc <- benchmark_ccc_col_valid(df, "receptor")
  v_in <- benchmark_ccc_col_valid(df, "interaction_name")
  supported <- character()
  if (any(v_s & v_r & v_l & v_rc)) {
    supported <- c(supported, "lr_pair", "interaction", "cell_pair", "lr_only")
  }
  if (any(v_s & v_r & v_in)) {
    supported <- c(supported, "interaction", "cell_pair")
  }
  if (any(v_s & v_r)) {
    supported <- c(supported, "cell_pair")
  }
  if (any(v_l & v_rc)) {
    supported <- c(supported, "lr_only")
  }
  if (
    any(
      v_s &
        v_r &
        (benchmark_ccc_col_valid(df, "pathway_name") |
          benchmark_ccc_col_valid(df, "pathway"))
    )
  ) {
    supported <- c(supported, "pathway")
  }
  unique(supported)
}

benchmark_ccc_resolve_granularity <- function(
  tables,
  gold_standard = NULL,
  granularity = c(
    "auto",
    "lr_pair",
    "interaction",
    "cell_pair",
    "lr_only",
    "pathway"
  )
) {
  granularity <- match.arg(granularity)
  if (!identical(granularity, "auto")) {
    return(granularity)
  }
  all_tbls <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, tables)
  has_gold_rows <- is.data.frame(gold_standard) && nrow(gold_standard) > 0L
  gold_caps <- if (has_gold_rows) {
    benchmark_ccc_table_granularity(gold_standard)
  } else {
    character()
  }
  if (has_gold_rows && length(gold_caps) == 0L) {
    log_message(
      "Provided {.arg gold_standard} does not contain valid CCC interaction columns or non-empty keys for any granularity",
      message_type = "error"
    )
  }
  if (length(all_tbls) == 0L) {
    if (has_gold_rows) {
      return(gold_caps[[1L]])
    }
    return("lr_pair")
  }
  caps <- lapply(all_tbls, benchmark_ccc_table_granularity)
  caps <- Filter(function(x) length(x) > 0L, caps)
  if (has_gold_rows) {
    caps <- c(caps, list(gold_caps))
  }
  if (length(caps) == 0L) {
    return("lr_pair")
  }
  shared <- Reduce(intersect, caps)
  if (all(c("lr_pair", "interaction") %in% shared)) {
    compare <- if (has_gold_rows) c(all_tbls, list(gold_standard)) else all_tbls
    lost <- function(g) {
      sum(vapply(
        compare,
        function(x) sum(is.na(benchmark_ccc_row_keys(x, g))),
        integer(1)
      ))
    }
    if (lost("interaction") < lost("lr_pair")) return("interaction")
  }
  for (g in c("lr_pair", "pathway", "interaction", "cell_pair", "lr_only")) {
    if (g %in% shared) {
      return(g)
    }
  }
  if (has_gold_rows) {
    log_message(
      "No shared CCC interaction granularity between method predictions and {.arg gold_standard}",
      message_type = "error"
    )
  }
  "interaction"
}

benchmark_ccc_row_keys <- function(df, granularity) {
  field <- function(name) {
    if (!name %in% names(df)) {
      return(rep(NA_character_, nrow(df)))
    }
    out <- trimws(as.character(df[[name]]))
    out[!nzchar(out)] <- NA_character_
    gsub("|", "%7C", gsub("%", "%25", out, fixed = TRUE), fixed = TRUE)
  }
  join <- function(...) {
    parts <- list(...)
    keys <- do.call(paste, c(parts, list(sep = "|")))
    keys[Reduce(`|`, lapply(parts, is.na))] <- NA_character_
    keys
  }
  s <- field("sender")
  r <- field("receiver")
  if (granularity == "cell_pair") {
    return(join(s, r))
  }
  if (granularity == "pathway") {
    path <- field("pathway_name")
    path[is.na(path)] <- field("pathway")[is.na(path)]
    return(join(s, r, path))
  }
  ligand <- field("ligand")
  receptor <- field("receptor")
  if (granularity == "lr_pair") {
    return(join(s, r, ligand, receptor))
  }
  if (granularity == "lr_only") {
    return(join(ligand, receptor))
  }
  name <- field("interaction_name")
  fill <- is.na(name) & !is.na(ligand) & !is.na(receptor)
  name[fill] <- paste(ligand[fill], receptor[fill], sep = "_")
  join(s, r, name)
}

benchmark_ccc_interaction_keys <- function(
  df,
  granularity = c(
    "auto",
    "lr_pair",
    "interaction",
    "cell_pair",
    "lr_only",
    "pathway"
  )
) {
  granularity <- match.arg(granularity)
  if (!is.data.frame(df) || !nrow(df)) {
    return(character())
  }
  if (granularity == "auto") {
    granularity <- benchmark_ccc_resolve_granularity(list(df))
  }
  keys <- benchmark_ccc_row_keys(df, granularity)
  unique(keys[!is.na(keys)])
}

benchmark_compute_ccc_metrics <- function(
  interaction_sets,
  gold_standard = NULL,
  granularity = c(
    "auto",
    "lr_pair",
    "interaction",
    "cell_pair",
    "lr_only",
    "pathway"
  )
) {
  granularity <- match.arg(granularity)
  jaccard_mat <- benchmark_pairwise_jaccard(interaction_sets)
  methods <- names(interaction_sets)
  gold_keys <- if (is.data.frame(gold_standard)) {
    keys <- benchmark_ccc_interaction_keys(
      gold_standard,
      granularity = granularity
    )
    if (nrow(gold_standard) > 0L && length(keys) == 0L) {
      log_message(
        "{.arg gold_standard} yielded zero valid interaction keys under granularity {.val {granularity}}",
        message_type = "error"
      )
    }
    keys
  } else if (is.character(gold_standard)) {
    keys <- unique(gold_standard[!is.na(gold_standard) & nzchar(gold_standard)])
    if (length(gold_standard) > 0L && length(keys) == 0L) {
      log_message(
        "{.arg gold_standard} contains no valid non-empty interaction keys",
        message_type = "error"
      )
    }
    keys
  } else {
    NULL
  }

  all_counts <- table(unlist(
    lapply(interaction_sets, unique),
    use.names = FALSE
  ))
  rows <- lapply(methods, function(m) {
    s <- unique(interaction_sets[[m]])
    others <- setdiff(methods, m)
    mean_j <- if (length(others) > 0L) {
      vals <- jaccard_mat[m, others]
      if (any(is.finite(vals))) mean(vals, na.rm = TRUE) else NA_real_
    } else {
      NA_real_
    }
    cons_rate <- if (length(s) > 0L && length(methods) >= 2L) {
      mean(as.integer(all_counts[s]) >= 2L)
    } else {
      NA_real_
    }
    prec <- NA_real_
    rec <- NA_real_
    f1 <- NA_real_
    if (!is.null(gold_keys) && length(gold_keys) > 0L) {
      tp <- length(intersect(s, gold_keys))
      prec <- if (length(s) > 0L) tp / length(s) else 0
      rec <- tp / length(gold_keys)
      f1 <- if (prec + rec > 0) 2 * prec * rec / (prec + rec) else 0
    }
    data.frame(
      method = m,
      mean_jaccard = as.numeric(mean_j),
      consensus_rate = as.numeric(cons_rate),
      precision = as.numeric(prec),
      recall = as.numeric(rec),
      F1 = as.numeric(f1),
      n_interactions = as.integer(length(s)),
      stringsAsFactors = FALSE
    )
  })
  list(
    summary = do.call(rbind, rows),
    jaccard = jaccard_mat,
    n_gold = length(gold_keys),
    has_gold = !is.null(gold_keys) && length(gold_keys) > 0L
  )
}

benchmark_run_ccc_core <- function(
  srt,
  group.by = NULL,
  methods = NULL,
  gold_standard = NULL,
  method_params = list(),
  thresh = 0.05,
  score_threshold = NULL,
  spatial = NULL,
  cell_groups = NULL,
  expression = NULL,
  distance_breaks = NULL,
  permutations = 0L,
  permutation_seed = 1L,
  signal_mode = "contact",
  replicates = NULL,
  candidate_edges = NULL,
  retain_predictions = FALSE,
  granularity = c(
    "auto",
    "lr_pair",
    "interaction",
    "cell_pair",
    "lr_only",
    "pathway"
  ),
  skip_failed = TRUE,
  execution = c("in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  verbose = TRUE,
  ...,
  .method_defaults = list()
) {
  granularity <- match.arg(granularity)
  execution <- match.arg(execution)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.val ccc} benchmarking requires a {.cls Seurat} object",
      message_type = "error"
    )
  }
  validate_scalar_flag(skip_failed, "skip_failed")
  resolve <- function(x) {
    if (tolower(x) == "expressionsupport") {
      "ExpressionSupport"
    } else {
      normalize_ccc_method(x)
    }
  }
  methods <- if (is.null(methods)) {
    c("CellChat", "CellphoneDB", "LIANA")
  } else {
    unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  }
  method_params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
  dots <- list(...)
  context <- benchmark_evaluation_context(
    srt,
    gold_standard,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions
  )
  fits <- list()
  context$communication <- benchmark_communication_design(
    srt,
    group.by,
    spatial,
    cell_groups,
    expression,
    distance_breaks,
    permutations,
    permutation_seed,
    signal_mode
  )
  srt@tools[["CCC"]] <- NULL
  srt@tools[["RunCCC"]] <- NULL
  for (key in methods) {
    srt@tools[[key]] <- NULL
  }
  for (method in methods) {
    log_message("Benchmark CCC method {.val {method}}", verbose = verbose)
    if (identical(method, "SpatialDM")) {
      msg <- paste0(
        "CCC method '",
        method,
        "' does not produce unified interaction edges and cannot participate in edge-level CCC benchmarking"
      )
      if (!isTRUE(skip_failed)) {
        log_message(msg, message_type = "error")
      }
      fits[[method]] <- list(
        status = "unavailable",
        error = msg,
        requested_seed = as.integer(seed %||% NA_integer_)
      )
      next
    }
    params <- method_params[[method]]
    if (method == "ExpressionSupport") {
      args <- benchmark_method_args(
        list(object = srt, group.by = group.by),
        params,
        dots
      )
      fits[[method]] <- benchmark_fit_method(
        "benchmark_expression_support",
        method,
        args,
        context,
        "raw"
      )
      next
    }
    rng <- ccc_method_seed(method, params, seed)
    eff_seed_ccc <- rng$seed
    seed_src_ccc <- rng$source
    params <- rng$params
    args <- benchmark_method_args(
      list(
        object = srt,
        group.by = group.by,
        methods = method,
        method_params = stats::setNames(list(params), method),
        skip_failed = FALSE,
        rebuild_unified = TRUE,
        thresh = thresh,
        verbose = verbose
      ),
      list(),
      dots
    )
    exec_res <- benchmark_execute_method_call(
      fun_name = "RunCCC",
      args = args,
      execution = execution,
      extract_mode = "ccc",
      extract_opts = list(method = method),
      seed = eff_seed_ccc,
      requested_seed = seed,
      seed_source = seed_src_ccc,
      timeout = timeout,
      poll_interval = poll_interval
    )

    fits[[method]] <- benchmark_fit_info(exec_res, "RunCCC", args, method)
  }
  benchmark_evaluate_ccc(
    fits,
    gold_standard,
    context,
    group.by,
    thresh,
    granularity,
    skip_failed,
    score_threshold,
    spatial,
    cell_groups,
    expression,
    distance_breaks,
    permutations,
    permutation_seed,
    signal_mode,
    replicates,
    candidate_edges
  )
}

benchmark_evaluate_ccc <- function(
  fits,
  gold_standard,
  context,
  group.by = NULL,
  thresh = 0.05,
  granularity = "auto",
  skip_failed = TRUE,
  score_threshold = NULL,
  spatial = NULL,
  cell_groups = NULL,
  expression = NULL,
  distance_breaks = NULL,
  permutations = 0L,
  permutation_seed = 1L,
  signal_mode = "contact",
  replicates = NULL,
  candidate_edges = NULL
) {
  design <- context$communication %||%
    benchmark_communication_design(
      context$source_object,
      group.by,
      spatial,
      cell_groups,
      expression,
      distance_breaks,
      permutations,
      permutation_seed,
      signal_mode
    )
  replicates <- benchmark_named_inputs(replicates, fits, "ccc")
  if (
    !is.null(replicates) &&
      (is.null(names(replicates)) ||
        anyDuplicated(names(replicates)) ||
        !all(names(replicates) %in% names(fits)))
  ) {
    stop("Supply replicate interactions keyed by method.", call. = FALSE)
  }
  score_threshold <- benchmark_named_inputs(score_threshold, fits, "ccc")
  evidence_inputs <- list(replicates = replicates)
  if (!is.null(design)) {
    geo <- design$geometry
    ids <- rownames(geo$coordinates)
    options <- list(
      coordinates = geo$coordinates,
      slice = stats::setNames(geo$slice, ids),
      k = geo$k,
      radius = geo$radius,
      unit = geo$unit,
      resolution = geo$resolution,
      adjacency = if (is.list(spatial)) spatial$adjacency
    )
    evidence_inputs <- c(
      evidence_inputs,
      list(
        spatial = options,
        cell_groups = design$groups,
        expression = design$expression
      )
    )
  }
  benchmark_assert_number(thresh, "thresh", lower = 0, upper = 1)
  if (
    !is.null(score_threshold) &&
      (!is.numeric(score_threshold) ||
        !length(score_threshold) ||
        any(!is.finite(score_threshold)) ||
        (is.null(names(score_threshold)) && length(score_threshold) != 1L) ||
        anyDuplicated(names(score_threshold)) ||
        !all(names(score_threshold) %in% names(fits)))
  ) {
    stop(
      "Supply a finite score threshold or one named threshold per selected method.",
      call. = FALSE
    )
  }
  if (
    !is.null(gold_standard) &&
      !is.data.frame(gold_standard) &&
      !is.character(gold_standard)
  ) {
    stop(
      "Supply a CCC interaction table or a vector of interaction keys.",
      call. = FALSE
    )
  }
  start <- proc.time()[["elapsed"]]
  reference <- benchmark_ccc_entities(gold_standard)
  candidate_edges <- benchmark_ccc_entities(candidate_edges)
  raw_tables <- unscorable <- audit <- thresholds <- matching <- exclusions <- list()
  for (method in names(fits)) {
    fit <- fits[[method]]
    if (!identical(fit$status, "success") || !is.null(fit$evaluation_error)) {
      next
    }
    table <- benchmark_ccc_entities(fit$value)
    if (
      !is.data.frame(table) ||
        (nrow(table) && !length(benchmark_ccc_table_granularity(table)))
    ) {
      fits[[
        method
      ]]$evaluation_error <- "Missing valid CCC interaction identifiers."
      next
    }
    cutoff <- if (is.null(names(score_threshold))) {
      score_threshold
    } else if (method %in% names(score_threshold)) {
      score_threshold[[method]]
    }
    thresholds[[method]] <- cutoff
    audit[[method]] <- data.frame(
      method = method,
      n_raw = nrow(table),
      n_filtered = NA_integer_,
      n_missing_keys = NA_integer_,
      n_duplicates = NA_integer_,
      n_outside_panel = NA_integer_,
      n_valid = NA_integer_
    )
    sources <- unique(tolower(as.character(table[["method"]])))
    if (length(sources) > 1L) {
      fits[[
        method
      ]]$evaluation_error <- "Supply each CCC method in a separate interaction table."
      next
    }
    association <- identical(tolower(method), "mdic3") || "mdic3" %in% sources
    if (association && is.null(cutoff)) {
      unscorable[[method]] <- "association_scores_require_score_threshold"
      next
    }
    issue <- benchmark_ccc_selection_issue(table, cutoff)
    if (!is.null(issue)) {
      unscorable[[method]] <- issue
      next
    }
    if (association) {
      table$interaction_name <- NULL
      table$pathway_name <- NULL
    }
    raw_tables[[method]] <- table
  }
  if (!is.null(candidate_edges)) {
    if (!is.data.frame(candidate_edges) || !nrow(candidate_edges)) {
      stop("Supply a non-empty CCC candidate_edges table.", call. = FALSE)
    }
    benchmark_check_complete(candidate_edges)
  }
  resolved <- benchmark_ccc_resolve_granularity(
    c(raw_tables, list(candidate_edges)),
    reference,
    granularity
  )
  panel <- NULL
  if (!is.null(candidate_edges)) {
    panel <- benchmark_ccc_row_keys(candidate_edges, resolved)
    if (anyNA(panel)) {
      stop(
        "Missing CCC candidate identifiers at the selected granularity.",
        call. = FALSE
      )
    }
    index <- order(panel, method = "radix")
    evidence_inputs$candidate_edges <- candidate_edges[index, , drop = FALSE]
    rownames(evidence_inputs$candidate_edges) <- NULL
    panel <- unique(panel[index])
  }
  sets <- eligible_tables <- list()
  for (method in names(raw_tables)) {
    table <- raw_tables[[method]]
    if (nrow(table) && !resolved %in% benchmark_ccc_table_granularity(table)) {
      fits[[method]]$evaluation_error <- paste(
        "Unsupported CCC granularity:",
        resolved
      )
      next
    }
    rows <- tryCatch(
      benchmark_ccc_positive_rows(table, thresh, thresholds[[method]]),
      error = identity
    )
    if (inherits(rows, "error")) {
      fits[[method]]$evaluation_error <- conditionMessage(rows)
      next
    }
    filtered <- table[rows, , drop = FALSE]
    detail <- benchmark_ccc_matching(
      filtered,
      rows,
      method,
      resolved,
      isTRUE(context$retain_predictions),
      panel
    )
    matching[[method]] <- detail$counts
    if (isTRUE(context$retain_predictions)) {
      exclusions[[method]] <- c(
        list(filtered = setdiff(seq_len(nrow(table)), rows)),
        detail$excluded
      )
    }
    counts <- detail$counts[detail$counts$selected, , drop = FALSE]
    audit[[method]] <- data.frame(
      method = method,
      n_raw = nrow(table),
      n_filtered = nrow(table) - nrow(filtered),
      n_missing_keys = counts$n_missing_keys,
      n_duplicates = counts$n_duplicates,
      n_outside_panel = counts$n_outside_panel,
      n_valid = counts$n_valid
    )
    keys <- if (nrow(filtered)) {
      benchmark_ccc_row_keys(filtered, resolved)
    } else {
      character()
    }
    unique_keys <- unique(keys[!is.na(keys)])
    selected <- if (is.null(panel)) {
      unique_keys
    } else {
      intersect(unique_keys, panel)
    }
    if (length(keys) && !length(unique_keys)) {
      unscorable[[method]] <- "no_usable_interaction_keys"
      next
    }
    if (!is.null(panel) && !length(selected) && nrow(table)) {
      reported <- if (nrow(filtered) == nrow(table)) {
        keys
      } else {
        benchmark_ccc_row_keys(table, resolved)
      }
      if (!any(reported %in% panel)) {
        unscorable[[method]] <- "no_candidate_overlap"
        next
      }
    }
    sets[[method]] <- selected
    eligible_tables[[method]] <- filtered[keys %in% selected, , drop = FALSE]
  }
  gold_keys <- if (is.data.frame(reference) && nrow(reference)) {
    benchmark_ccc_row_keys(reference, resolved)
  } else {
    reference
  }
  missing_gold <- if (is.atomic(gold_keys)) {
    sum(is.na(gold_keys) | !nzchar(gold_keys))
  } else {
    0L
  }
  if (
    !is.null(gold_standard) &&
      (!length(gold_keys) || missing_gold == length(gold_keys))
  ) {
    stop(
      "No valid reference interactions for the selected granularity.",
      call. = FALSE
    )
  }
  if (
    !is.null(panel) &&
      length(setdiff(gold_keys[!is.na(gold_keys) & nzchar(gold_keys)], panel))
  ) {
    stop(
      "Reference interactions fall outside the declared CCC candidate panel.",
      call. = FALSE
    )
  }
  result <- if (length(sets)) {
    benchmark_compute_ccc_metrics(sets, reference, resolved)
  } else {
    list(
      has_gold = !is.null(gold_standard),
      jaccard = matrix(numeric(), 0L, 0L)
    )
  }
  shared_time <- unname(proc.time()[["elapsed"]] - start)
  measures <- rbind(
    if (isTRUE(result$has_gold)) {
      benchmark_measure(c("F1", "precision", "recall"))
    },
    benchmark_measure(
      c("mean_jaccard", "consensus_rate"),
      category = "concordance",
      ranking = FALSE
    ),
    benchmark_measure(
      "n_interactions",
      category = "diagnostic",
      comparable = FALSE,
      ranking = FALSE
    ),
    if (!is.null(design)) {
      benchmark_measure(
        c(
          "adjacency_support",
          "spatial_group_coverage",
          "LR_colocalization",
          "proximity_enrichment",
          "enriched_pair_fraction"
        ),
        category = "spatial_support",
        ranking = FALSE
      )
    },
    if (!is.null(replicates)) {
      benchmark_measure(
        "replicate_jaccard",
        category = "stability",
        ranking = FALSE
      )
    }
  )
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      if (!is.null(unscorable[[method]])) {
        return(list(
          evaluation_status = "unscorable",
          reason = unscorable[[method]]
        ))
      }
      row <- result$summary[
        match(method, result$summary$method),
        intersect(measures$metric, names(result$summary)),
        drop = FALSE
      ]
      out <- benchmark_communication_support(eligible_tables[[method]], design)
      if (!is.null(replicates[[method]])) {
        reported <- unique(as.character(raw_tables[[method]][["method"]]))
        source_method <- if (length(reported) == 1L) reported else method
        out$replicate_metrics <- benchmark_communication_replicates(
          sets[[method]],
          replicates[[method]],
          source_method,
          resolved,
          thresh,
          thresholds[[method]],
          panel
        )
        j <- out$replicate_metrics$jaccard
        out$summary <- c(
          out$summary,
          replicate_jaccard = if (any(is.finite(j))) {
            mean(j, na.rm = TRUE)
          } else {
            NA_real_
          }
        )
        out$metric_support <- c(
          out$metric_support,
          replicate_jaccard = sum(is.finite(j))
        )
      }
      out$summary <- c(unlist(row, use.names = TRUE), out$summary)
      out$n_evaluated <- length(sets[[method]])
      out$metric_support <- c(
        out$metric_support,
        if (isTRUE(result$has_gold)) {
          c(
            precision = length(sets[[method]]),
            recall = result$n_gold,
            F1 = result$n_gold
          )
        }
      )
      out$n_expected <- if (isTRUE(result$has_gold)) {
        result$n_gold
      } else {
        NA_integer_
      }
      out
    },
    skip_failed
  )
  policy <- list(
    group.by = group.by,
    thresh = thresh,
    score_threshold = score_threshold,
    granularity = resolved,
    has_gold = result$has_gold,
    selection = "complex_identity_native_eligibility_then_test_rank_or_declared_score",
    candidate_space_source = if (is.null(panel)) {
      "all_reported"
    } else {
      "user_supplied"
    },
    candidate_hash = if (!is.null(panel)) rlang::hash(panel),
    n_candidates = if (!is.null(panel)) length(panel),
    signal_mode = signal_mode,
    distance_breaks = distance_breaks,
    permutations = permutations,
    permutation_seed = permutation_seed,
    spatial = design$geometry[intersect(
      names(design$geometry),
      c("k", "radius", "unit", "resolution", "hash")
    )],
    evidence_hashes = lapply(evidence_inputs, function(x) {
      if (!is.null(x)) rlang::hash(x)
    }),
    null_model = "within_slice_group_permutations_add_one_BH_per_unique_directed_pair",
    colocalization = "positive_ligand_and_receptor_on_directed_neighbor_pairs"
  )
  benchmark_collect_scores(
    "ccc",
    fits,
    scores,
    measures,
    context,
    policy,
    artifacts = list(
      evaluation_reference = if (isTRUE(context$retain_predictions)) {
        gold_standard
      },
      jaccard = result$jaccard,
      interaction_sets = sets,
      has_gold = result$has_gold,
      granularity = resolved,
      filtering = do.call(rbind, audit),
      missing_gold_keys = missing_gold,
      matching = do.call(rbind, matching),
      excluded_rows = if (isTRUE(context$retain_predictions)) exclusions,
      spatial_interactions = benchmark_bind_table(
        scores,
        "spatial_interactions"
      ),
      spatial_pairs = benchmark_bind_table(scores, "spatial_pairs"),
      distance_support = benchmark_bind_table(scores, "distance_support"),
      replicate_metrics = benchmark_bind_table(scores, "replicate_metrics"),
      evidence_inputs = if (isTRUE(context$retain_predictions)) evidence_inputs,
      shared_evaluation_time_s = shared_time
    ),
    parameters = policy
  )
}
