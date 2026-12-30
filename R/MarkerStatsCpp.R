run_sparse_wilcox <- function(
  x,
  n_group1,
  min.expression = 0,
  cores = NULL,
  reference = 0L
) {
  x <- thisutils::as_dgc_matrix(x)
  p_val <- wilcox_rank_sum_sparse(
    mat = x,
    n_group1 = as.integer(n_group1),
    min_expression = as.numeric(min.expression),
    n_threads = normalize_thread_count(cores),
    reference = reference
  )
  names(p_val) <- rownames(x)
  p_val
}

marker_tail_reference <- function(reference) {
  reference + 10L
}

marker_disk_wilcox <- function(...) {
  thismatrix::disk_wilcox_values(...)
}

marker_presto_pair <- function(data, group) {
  p <- wilcox_rank_sum_filtered_csc_cpp(
    data = data,
    labels = as.integer(group),
    n_groups = 2L,
    row_indices = seq_len(nrow(data)),
    reference = marker_tail_reference(RunDEtestPrestoReference())
  )
  stats::setNames(p[, 1L], rownames(data))
}

marker_probabilities <- function(p) {
  tiny <- which(p < 0)
  if (length(tiny)) {
    p[tiny] <- exp(p[tiny])
  }
  p
}

marker_adjust <- function(p, method, n = length(p)) {
  if (missing(n)) {
    n <- sum(!is.na(p))
  }
  tiny <- which(p < 0)
  if (!length(tiny)) {
    return(stats::p.adjust(p, method, n))
  }
  out <- stats::p.adjust(marker_probabilities(p), method, n)
  method <- match.arg(method, stats::p.adjust.methods)
  if (method == "hommel") {
    scaled <- pmin(1, marker_probabilities(p) * exp(700))
    scaled[tiny] <- exp(p[tiny] + 700)
    out[tiny] <- stats::p.adjust(scaled, method, n)[tiny] * exp(-700)
    return(out)
  }
  if (!method %in% c("bonferroni", "holm", "hochberg", "BH", "BY", "fdr")) {
    return(out)
  }
  idx <- order(p, na.last = NA)
  lp <- p[idx]
  regular <- lp >= 0
  lp[regular] <- log(lp[regular])
  rank <- seq_along(lp)
  adjusted <- if (method == "bonferroni") {
    lp + log(n)
  } else if (method == "holm") {
    cummax(lp + log(n + 1 - rank))
  } else {
    weight <- if (method == "hochberg") log(n + 1 - rank) else log(n / rank)
    if (method == "BY") {
      weight <- weight + log(sum(1 / seq_len(n)))
    }
    rev(cummin(rev(lp + weight)))
  }
  out[tiny] <- exp(adjusted[match(tiny, idx)])
  out
}
