benchmark_annotation_evidence <- function(
  value,
  labels,
  prediction,
  assigned,
  present,
  known_classes,
  bins
) {
  if (
    !is.null(known_classes) &&
      !is.null(value$reference_classes) &&
      !setequal(known_classes, value$reference_classes)
  ) {
    stop(
      "Supplied classes conflict with the recorded training labels.",
      call. = FALSE
    )
  }
  classes <- known_classes %||% value$reference_classes
  truth <- unname(as.character(labels))
  cells <- names(labels)
  expected <- !is.na(truth)
  out <- list(
    summary = numeric(),
    metric_support = integer(),
    reference_classes = classes
  )
  if (!is.null(classes)) {
    if (
      !is.character(classes) ||
        !length(classes) ||
        anyNA(classes) ||
        any(!nzchar(trimws(classes))) ||
        anyDuplicated(classes)
    ) {
      stop(
        "known_classes must be distinct non-empty training labels.",
        call. = FALSE
      )
    }
    seen <- expected & truth %in% classes
    novel <- expected & !seen
    reject <- present & !assigned & !is.null(value$assigned)
    correct <- assigned & prediction == truth
    n <- c(
      seen_accuracy = sum(seen),
      unseen_recall = sum(novel),
      unseen_precision = sum(expected & reject),
      seen_rejection_rate = sum(seen),
      open_set_accuracy = sum(expected)
    )
    hits <- c(
      sum(seen & correct),
      sum(novel & reject),
      sum(novel & reject),
      sum(seen & reject),
      sum(seen & correct) + sum(novel & reject)
    )
    out$summary <- stats::setNames(ifelse(n > 0, hits / n, NA_real_), names(n))
    out$metric_support <- n
    out$open_set <- data.frame(
      cell_id = cells,
      seen = ifelse(expected, seen, NA),
      rejected = reject,
      correct = ifelse(expected, (seen & correct) | (novel & reject), NA)
    )
  }
  if (is.null(value$probabilities)) {
    return(out)
  }
  if (isTRUE(value$score_type %in% c("similarity", "distance"))) {
    stop(
      "Do not treat similarity or distance scores as class probabilities.",
      call. = FALSE
    )
  }
  p <- as.matrix(value$probabilities)
  ids <- rownames(p)
  categories <- colnames(p)
  if (
    !is.numeric(p) ||
      !nrow(p) ||
      !ncol(p) ||
      is.null(ids) ||
      is.null(categories) ||
      anyNA(c(ids, categories)) ||
      anyDuplicated(ids) ||
      anyDuplicated(categories) ||
      any(!nzchar(trimws(c(ids, categories)))) ||
      !setequal(ids, value$cells %||% names(value$prediction))
  ) {
    stop(
      "Supply class probabilities with unique prediction row names and class column names.",
      call. = FALSE
    )
  }
  if (
    any(!is.finite(p)) || any(p < 0 | p > 1) || any(abs(rowSums(p) - 1) > 1e-6)
  ) {
    stop(
      "Class probabilities must be finite and in [0, 1], with each row summing to one.",
      call. = FALSE
    )
  }
  keep <- expected & cells %in% ids
  if (!any(keep)) {
    return(out)
  }
  p <- p[cells[keep], order(categories, method = "radix"), drop = FALSE]
  idx <- match(truth[keep], colnames(p))
  truth_p <- numeric(nrow(p))
  ok <- !is.na(idx)
  truth_p[ok] <- p[cbind(which(ok), idx[ok])]
  brier <- rowSums(p^2) + 1 - 2 * truth_p
  top <- max.col(p, ties.method = "first")
  confidence <- p[cbind(seq_len(nrow(p)), top)]
  correct <- colnames(p)[top] == truth[keep]
  group <- pmin(bins, floor(confidence * bins) + 1L)
  curve <- do.call(
    rbind,
    lapply(split(seq_len(nrow(p)), group), function(i) {
      bin <- group[i[1L]]
      data.frame(
        bin = bin,
        lower = (bin - 1) / bins,
        upper = bin / bins,
        n = length(i),
        confidence = mean(confidence[i]),
        accuracy = mean(correct[i])
      )
    })
  )
  ece <- sum(curve$n * abs(curve$accuracy - curve$confidence)) / nrow(p)
  out$summary <- c(
    out$summary,
    Brier = mean(brier),
    ECE = ece,
    probability_coverage = nrow(p) / sum(expected)
  )
  out$metric_support <- c(
    out$metric_support,
    Brier = nrow(p),
    ECE = nrow(p),
    probability_coverage = sum(expected)
  )
  out$calibration <- curve
  out$calibration_cells <- data.frame(
    cell_id = rownames(p),
    probability_true = truth_p,
    confidence = confidence,
    top_class = colnames(p)[top],
    correct = correct,
    Brier = brier
  )
  out
}
