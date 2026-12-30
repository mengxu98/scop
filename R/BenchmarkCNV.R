benchmark_cnv_input <- function(
  x,
  genome = NULL,
  coordinate_system = NULL,
  thresholds = NULL,
  check_bins = TRUE
) {
  if (!is.null(x) && is.atomic(x) && is.null(dim(x))) {
    x <- list(
      cell_info = data.frame(cell = names(x), prediction = as.character(x))
    )
  }
  if (is.data.frame(x)) {
    x <- if (all(c("start", "end") %in% names(x))) {
      list(segments = x)
    } else {
      list(cell_info = x)
    }
  }
  if (!is.list(x)) {
    stop("Expected CNV labels, profiles or genomic segments.", call. = FALSE)
  }
  if (
    is.null(x$cell_info) &&
      length(intersect(names(x), c("prediction", "cluster", "score")))
  ) {
    ids <- x[["cell"]] %||%
      names(x[["prediction"]]) %||%
      names(x[["score"]]) %||%
      names(x[["cluster"]])
    if (is.null(ids) || !length(ids)) {
      stop("Supply cell identifiers for CNV predictions.", call. = FALSE)
    }
    x$cell_info <- data.frame(cell = ids)
    for (key in intersect(c("prediction", "score", "cluster"), names(x))) {
      v <- x[[key]]
      if (is.null(v)) {
        next
      }
      if (!is.atomic(v) || !is.null(dim(v)) || length(v) != length(ids)) {
        stop("Supply one ", key, " per CNV cell.", call. = FALSE)
      }
      if (!is.null(names(v))) {
        v <- benchmark_unit_vector(v, as.character(ids), key, missing = TRUE)
      }
      x$cell_info[[key]] <- unname(v)
    }
  }
  cells <- x$cell_info
  if (!is.null(cells)) {
    if (!is.data.frame(cells)) {
      stop("CNV cell information must be a data frame.", call. = FALSE)
    }
    ids <- cells[["cell"]] %||% cells[["cell_id"]]
    if (
      is.null(ids) ||
        anyNA(ids) ||
        any(!nzchar(trimws(ids))) ||
        anyDuplicated(ids)
    ) {
      stop(
        "CNV cell predictions require unique cell identifiers.",
        call. = FALSE
      )
    }
    cells$cell <- rownames(cells) <- as.character(ids)
    cells$prediction <- cells[["prediction"]] %||%
      cells[["class"]] %||%
      cells[["label"]]
    cells$cluster <- cells[["cluster"]] %||% cells[["clone"]]
    if (
      !is.null(cells$score) &&
        (!is.numeric(cells$score) || any(is.infinite(cells$score)))
    ) {
      stop("Supply a numeric continuous CNV score.", call. = FALSE)
    }
    for (key in intersect(c("prediction", "cluster"), names(cells))) {
      v <- trimws(as.character(cells[[key]]))
      v[tolower(v) %in% c("", "not.defined", "unclassified")] <- NA_character_
      cells[[key]] <- v
    }
    cells <- cells[order(cells$cell, method = "radix"), , drop = FALSE]
  }
  build <- x$genome %||% x$parameters$genome %||% genome
  if (
    !is.null(genome) &&
      !is.null(build) &&
      benchmark_genome(build) != benchmark_genome(genome)
  ) {
    stop("Genome build mismatch.", call. = FALSE)
  }
  if (!is.null(build)) {
    build <- benchmark_genome(build)
  }
  profile <- x$profile %||% x$cnv_matrix
  if (!is.null(profile) && nrow(profile)) {
    profile <- benchmark_numeric_matrix(profile, "CNV profile", TRUE)
  } else {
    profile <- NULL
  }
  segments <- x$segments
  if (
    is.null(segments) &&
      !is.null(profile) &&
      !is.null(x$bin_info) &&
      !is.null(thresholds)
  ) {
    if (
      !is.numeric(thresholds) ||
        length(thresholds) != 2L ||
        any(!is.finite(thresholds)) ||
        thresholds[1] >= thresholds[2]
    ) {
      stop(
        "Supply increasing loss and gain thresholds on the native CNV scale.",
        call. = FALSE
      )
    }
    bins <- x$bin_info
    if (
      !is.data.frame(bins) ||
        anyDuplicated(bins$bin_id) ||
        !all(rownames(profile) %in% bins$bin_id)
    ) {
      stop(
        "Missing matching bin coordinates for the CNV profile.",
        call. = FALSE
      )
    }
    bins <- bins[match(rownames(profile), bins$bin_id), , drop = FALSE]
    segments <- bins[
      rep(seq_len(nrow(profile)), times = ncol(profile)),
      c("chr", "start", "end"),
      drop = FALSE
    ]
    segments$cell <- rep(colnames(profile), each = nrow(profile))
    level <- as.numeric(profile)
    segments$state <- ifelse(
      level < thresholds[[1L]],
      "loss",
      ifelse(level > thresholds[[2L]], "gain", "neutral")
    )
  }
  if (!is.null(segments)) {
    segments <- benchmark_interval_frame(
      segments,
      build,
      x$coordinate_system %||% coordinate_system,
      TRUE
    )
    build <- attr(segments, "genome")
    state <- tolower(as.character(segments[["state"]]))
    state[state == "-1"] <- "loss"
    state[state == "0"] <- "neutral"
    state[state == "1"] <- "gain"
    if (
      !"state" %in% names(segments) ||
        any(!state %in% c("gain", "loss", "neutral"))
    ) {
      stop("CNV states must be gain, loss or neutral.", call. = FALSE)
    }
    segments$state <- state
  }
  if (is.null(cells) && is.null(segments) && is.null(profile)) {
    stop("No CNV predictions were supplied.", call. = FALSE)
  }
  bins <- x$bin_info
  if (check_bins && !is.null(profile) && !is.null(bins)) {
    if (
      !is.data.frame(bins) ||
        anyDuplicated(bins$bin_id) ||
        !all(rownames(profile) %in% bins$bin_id)
    ) {
      stop(
        "Missing matching bin coordinates for the CNV profile.",
        call. = FALSE
      )
    }
    bins <- bins[match(rownames(profile), bins$bin_id), , drop = FALSE]
    if (
      all(c("chr", "start", "end") %in% names(bins)) &&
        !anyNA(bins[, c("chr", "start", "end")])
    ) {
      bins$chr <- sub("^chr", "", as.character(bins$chr), ignore.case = TRUE)
      bins$chr[bins$chr == "M"] <- "MT"
      if (
        !is.numeric(bins$start) ||
          !is.numeric(bins$end) ||
          any(!is.finite(bins$start) | !is.finite(bins$end))
      ) {
        stop("Invalid CNV profile coordinates.", call. = FALSE)
      }
      if (
        identical(
          x$coordinate_system %||% coordinate_system,
          "0-based-half-open"
        )
      ) {
        bins$start <- bins$start + 1
      }
      if (
        any(!nzchar(trimws(bins$chr))) ||
          any(
            bins$start < 1 |
              bins$start != floor(bins$start) |
              bins$end < bins$start |
              bins$end != floor(bins$end)
          )
      ) {
        stop("Invalid CNV bin coordinates.", call. = FALSE)
      }
      bins <- stats::setNames(
        paste(bins$chr, bins$start, bins$end, sep = ":"),
        bins$bin_id
      )
    } else {
      stop("Incomplete CNV bin coordinates.", call. = FALSE)
    }
  } else {
    bins <- NULL
  }
  list(
    cell_info = cells,
    segments = segments,
    profile = profile,
    genome = build,
    bins = bins
  )
}

benchmark_cnv_breakpoints <- function(segments) {
  i <- seq_len(max(nrow(segments) - 1L, 0L))
  keep <- segments$group[i] == segments$group[i + 1L] &
    segments$state[i] != segments$state[i + 1L] &
    segments$end[i] + 1 == segments$start[i + 1L]
  split(segments$end[i[keep]], segments$group[i[keep]])
}

benchmark_cnv_regions <- function(pred, truth, tolerance) {
  if (nrow(pred) && !length(intersect(truth$cell, pred$cell))) {
    stop("No shared CNV cell identifiers.", call. = FALSE)
  }
  pred <- pred[pred$cell %in% truth$cell, , drop = FALSE]
  hits <- benchmark_interval_hits(pred, truth)
  p <- hits$predicted
  t <- hits$reference
  w <- hits$overlap
  i <- seq_len(nrow(truth) - 1L)
  blocks <- cumsum(c(
    TRUE,
    truth$group[i] != truth$group[i + 1L] |
      truth$end[i] + 1 != truth$start[i + 1L]
  ))
  if (nrow(hits)) {
    parts <- paste(p, blocks[t], sep = ":")
    clipped <- tapply(w, parts, sum)
    hits$iou <- w / (as.numeric(clipped[parts]) + truth$width[t] - w)
  }
  same <- pred$state[p] == truth$state[t]
  bases <- sum(truth$width)
  match_bases <- sum(w[same])
  overlap <- if (nrow(hits)) {
    best <- tapply(ifelse(same, hits$iou, 0), t, max)
    sum(best * truth$width[as.integer(names(best))]) / bases
  } else {
    0
  }
  state_rates <- do.call(
    rbind,
    lapply(c("gain", "loss", "neutral"), function(state) {
      call <- pred$state[p] == state
      true <- truth$state[t] == state
      tp <- sum(w[call & true])
      positive <- sum(truth$width[truth$state == state])
      data.frame(
        state = state,
        n_true = positive,
        n_called = sum(w[call]),
        n_correct = tp,
        as.list(benchmark_confusion_rates(tp, sum(w[call]), positive))
      )
    })
  )
  truth$group <- as.character(blocks)
  shared <- data.frame(
    group = truth$group[t],
    start = pmax(pred$start[p], truth$start[t]),
    end = pmin(pred$end[p], truth$end[t]),
    state = pred$state[p]
  )
  shared <- shared[order(shared$group, shared$start), , drop = FALSE]
  bp <- benchmark_cnv_breakpoints(shared)
  ref <- benchmark_cnv_breakpoints(truth)
  matched <- 0L
  differences <- list()
  for (key in names(ref)) {
    x <- bp[[key]]
    y <- ref[[key]]
    if (!length(x)) {
      next
    }
    pos <- findInterval(y, x)
    differences[[key]] <- pmin(
      abs(y - x[pmax(1L, pos)]),
      abs(y - x[pmin(length(x), pos + 1L)])
    )
    i <- j <- 1L
    while (i <= length(x) && j <= length(y)) {
      if (abs(x[i] - y[j]) <= tolerance) {
        matched <- matched + 1L
        i <- i + 1L
        j <- j + 1L
      } else if (x[i] < y[j]) {
        i <- i + 1L
      } else {
        j <- j + 1L
      }
    }
  }
  distances <- unlist(differences, use.names = FALSE)
  n_pred <- sum(lengths(bp))
  n_true <- sum(lengths(ref))
  rates <- benchmark_confusion_rates(matched, n_pred, n_true)
  names(rates) <- paste0("breakpoint_", names(rates))
  observations <- rbind(
    benchmark_observations(
      c(
        length_weighted_agreement = match_bases / bases,
        segment_overlap = overlap,
        gain_F1 = state_rates$F1[1L],
        loss_F1 = state_rates$F1[2L]
      ),
      c(bases, bases, state_rates$n_true[1:2]),
      category = "region"
    ),
    benchmark_observations(
      rates,
      c(n_pred, n_true, n_true + n_pred),
      category = "breakpoint"
    ),
    benchmark_observations(
      c(
        breakpoint_distance = if (length(distances)) {
          mean(distances)
        } else {
          NA_real_
        }
      ),
      length(distances),
      "lower",
      "breakpoint"
    ),
    benchmark_observations(
      c(
        region_coverage = sum(w) / bases,
        breakpoint_coverage = if (n_true) {
          length(distances) / n_true
        } else {
          NA_real_
        }
      ),
      c(bases, n_true),
      category = "completeness",
      ranking = FALSE
    )
  )
  rows <- data.frame(
    cell = truth$cell[t],
    chr = truth$chr[t],
    start = pmax(pred$start[p], truth$start[t]),
    end = pmin(pred$end[p], truth$end[t]),
    prediction = pred$state[p],
    gold_standard = truth$state[t],
    n_bases = w,
    iou = hits$iou
  )
  list(observations = observations, state_rates = state_rates, intervals = rows)
}

benchmark_cnv_truth <- function(
  gold_standard,
  object,
  genome,
  coordinate_system
) {
  if (
    is.character(gold_standard) &&
      length(gold_standard) == 1L &&
      is.null(names(gold_standard)) &&
      inherits(object, "Seurat")
  ) {
    gold_standard <- benchmark_unit_vector(
      gold_standard,
      colnames(object),
      "CNV labels",
      object,
      missing = TRUE
    )
  }
  truth <- benchmark_cnv_input(gold_standard, genome, coordinate_system)
  if (
    is.null(truth$segments) &&
      is.null(truth$profile) &&
      !any(c("prediction", "cluster") %in% names(truth$cell_info))
  ) {
    stop(
      "Supply independent classification, clone, profile or segment truth.",
      call. = FALSE
    )
  }
  if (!is.null(truth$profile) && is.null(truth$genome)) {
    stop("Specify the genome build for CNV profiles.", call. = FALSE)
  }
  if (!is.null(truth$segments) && !nrow(truth$segments)) {
    stop("Empty reference segments.", call. = FALSE)
  }
  truth
}

benchmark_evaluate_cnv <- function(
  fits,
  truth,
  context,
  skip_failed = TRUE,
  positive = "aneuploid",
  class_map = NULL,
  genome = NULL,
  coordinate_system = NULL,
  thresholds = NULL,
  breakpoint_tolerance = 0
) {
  validate_scalar_string(positive, "positive")
  benchmark_assert_number(
    breakpoint_tolerance,
    "breakpoint_tolerance",
    lower = 0,
    integer = TRUE
  )
  if (
    !is.null(class_map) &&
      (!is.character(class_map) ||
        is.null(names(class_map)) ||
        anyNA(class_map) ||
        anyDuplicated(names(class_map)) ||
        any(!nzchar(names(class_map))) ||
        any(!nzchar(class_map)))
  ) {
    stop(
      "Supply a named mapping from native CNV classes to truth classes.",
      call. = FALSE
    )
  }
  prepared <- list()
  excluded <- character()
  for (method in names(fits)) {
    fit <- fits[[method]]
    if (!identical(fit$status, "success") || !is.null(fit$evaluation_error)) {
      next
    }
    pred <- tryCatch(
      {
        pred <- benchmark_cnv_input(
          fit$value,
          genome,
          coordinate_system,
          thresholds,
          !is.null(truth$profile)
        )
        if (
          !is.null(truth$genome) &&
            !is.null(pred$genome) &&
            !identical(truth$genome, pred$genome)
        ) {
          stop("Genome build mismatch.", call. = FALSE)
        }
        if (!is.null(pred$profile) && !is.null(truth$profile)) {
          if (!identical(truth$genome, pred$genome)) {
            stop("Genome build mismatch for CNV profiles.", call. = FALSE)
          }
          bins <- intersect(rownames(truth$profile), rownames(pred$profile))
          if (
            !length(bins) ||
              !length(intersect(
                colnames(truth$profile),
                colnames(pred$profile)
              ))
          ) {
            stop("No shared CNV profile identifiers.", call. = FALSE)
          }
          if (
            !is.null(truth$bins) &&
              (is.null(pred$bins) ||
                !identical(pred$bins[bins], truth$bins[bins]))
          ) {
            stop(
              "CNV bin coordinates differ or are unavailable.",
              call. = FALSE
            )
          }
        }
        if (
          !is.null(pred$segments) &&
            !is.null(truth$segments) &&
            nrow(pred$segments) &&
            !length(intersect(pred$segments$cell, truth$segments$cell))
        ) {
          stop("No shared CNV cell identifiers.", call. = FALSE)
        }
        if (
          !is.null(pred$cell_info) &&
            !is.null(truth$cell_info) &&
            !length(intersect(pred$cell_info$cell, truth$cell_info$cell))
        ) {
          stop("No shared CNV cell identifiers.", call. = FALSE)
        }
        if (is.list(fit$value) && !is.null(fit$value[["reference_cells"]])) {
          ids <- fit$value[["reference_cells"]]
          if (
            !is.character(ids) ||
              anyNA(ids) ||
              anyDuplicated(ids) ||
              any(!nzchar(ids))
          ) {
            stop("Invalid CNV reference cells.", call. = FALSE)
          }
          excluded <- union(excluded, ids)
        }
        pred
      },
      error = function(e) {
        if (!skip_failed) {
          stop(e)
        }
        e
      }
    )
    if (inherits(pred, "error")) {
      fits[[method]]$evaluation_error <- conditionMessage(pred)
    } else {
      prepared[[method]] <- pred
    }
  }
  excluded <- sort(union(
    excluded,
    context$excluded_reference_cells %||% character()
  ))
  if (length(excluded)) {
    if (!is.null(truth$cell_info)) {
      truth$cell_info <- truth$cell_info[
        !truth$cell_info$cell %in% excluded,
        ,
        drop = FALSE
      ]
      if (!nrow(truth$cell_info)) truth$cell_info <- NULL
    }
    if (!is.null(truth$segments)) {
      truth$segments <- truth$segments[
        !truth$segments$cell %in% excluded,
        ,
        drop = FALSE
      ]
      if (!nrow(truth$segments)) truth$segments <- NULL
    }
    if (!is.null(truth$profile)) {
      truth$profile <- truth$profile[,
        !colnames(truth$profile) %in% excluded,
        drop = FALSE
      ]
      if (!ncol(truth$profile)) truth$profile <- NULL
    }
    if (
      is.null(truth$cell_info) &&
        is.null(truth$profile) &&
        is.null(truth$segments)
    ) {
      stop(
        "No test cells remain after excluding CNV reference cells.",
        call. = FALSE
      )
    }
  }
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      pred <- prepared[[method]]
      observed <- reference <- character()
      rows <- out <- list()
      if (!is.null(truth$cell_info)) {
        ref <- truth$cell_info
        ids <- ref$cell
        needed <- (!is.na(
          ref$prediction %||% rep(NA_character_, length(ids))
        )) |
          (!is.na(ref$cluster %||% rep(NA_character_, length(ids))))
        reference <- union(reference, ids[needed])
        idx <- match(ids, pred$cell_info$cell)
        info <- if (!is.null(pred$cell_info)) {
          pred$cell_info[idx, , drop = FALSE]
        }
        cls <- if (!is.null(info$prediction)) {
          info$prediction
        } else {
          rep(NA_character_, length(ids))
        }
        if (!is.null(class_map)) {
          mapped <- cls %in% names(class_map)
          cls[mapped] <- unname(class_map[cls[mapped]])
        }
        if (!is.null(ref$prediction)) {
          valid <- !is.na(ref$prediction)
          assigned <- !is.na(cls)
          ok <- valid & assigned
          observed <- union(observed, ids[ok])
          if (any(valid) && !is.null(info$prediction) && any(!is.na(idx))) {
            result <- benchmark_compute_annotation_metrics(cls, ref$prediction)
            rows$cell <- benchmark_observations(
              result$summary[c("accuracy", "balanced_accuracy", "macro_f1")],
              sum(valid),
              category = "classification"
            )
            out$per_class <- result$per_class
            out$confusion <- result$confusion
          }
          rows$cell_coverage <- benchmark_observations(
            c(
              unclassified_rate = if (any(valid)) {
                1 - sum(ok) / sum(valid)
              } else {
                NA_real_
              }
            ),
            sum(valid),
            "lower",
            "completeness",
            ranking = FALSE
          )
          if (!is.null(info$score)) {
            scored <- valid & is.finite(info$score)
            if (
              length(unique(info$score[scored])) > 2L &&
                positive %in% ref$prediction[scored]
            ) {
              auc <- benchmark_binary_ranking(
                info$score[scored],
                ref$prediction[scored] == positive
              )
              rows$rank <- benchmark_observations(
                auc,
                sum(scored),
                category = "classification"
              )
              observed <- union(observed, ids[scored])
            }
            rows$score_coverage <- benchmark_observations(
              c(
                score_coverage = if (any(valid)) {
                  sum(scored) / sum(valid)
                } else {
                  NA_real_
                }
              ),
              sum(valid),
              category = "completeness",
              ranking = FALSE
            )
          }
        }
        if (!is.null(ref$cluster) && !is.null(info$cluster)) {
          ok <- !is.na(ref$cluster) & !is.na(info$cluster)
          observed <- union(observed, ids[ok])
          if (sum(ok) >= 2L) {
            metrics <- benchmark_sparse_ari_nmi(
              info$cluster[ok],
              ref$cluster[ok]
            )
            rows$clone <- benchmark_observations(
              stats::setNames(unname(metrics), c("clone_ARI", "clone_NMI")),
              sum(ok),
              category = "clone"
            )
          }
          n <- sum(!is.na(ref$cluster))
          rows$clone_coverage <- benchmark_observations(
            c(clone_coverage = if (n) sum(ok) / n else NA_real_),
            n,
            category = "completeness",
            ranking = FALSE
          )
        }
        out$prediction <- data.frame(
          cell_id = ids,
          gold_standard = ref$prediction %||% NA_character_,
          prediction = cls,
          score = info$score %||% NA_real_,
          reference_clone = ref$cluster %||% NA_character_,
          clone = info$cluster %||% NA_character_
        )
      }
      if (!is.null(truth$segments)) {
        reference <- union(reference, truth$segments$cell)
        if (!is.null(pred$segments)) {
          comparison <- benchmark_cnv_regions(
            pred$segments,
            truth$segments,
            breakpoint_tolerance
          )
          rows$regions <- comparison$observations
          out$state_rates <- comparison$state_rates
          out$intervals <- comparison$intervals
          observed <- union(observed, comparison$intervals$cell)
        }
      }
      if (!is.null(truth$profile)) {
        reference <- union(reference, colnames(truth$profile))
        if (!is.null(pred$profile)) {
          units <- intersect(colnames(truth$profile), colnames(pred$profile))
          bins <- intersect(rownames(truth$profile), rownames(pred$profile))
          corr <- vapply(
            units,
            function(u) {
              benchmark_pair_correlation(
                pred$profile[bins, u],
                truth$profile[bins, u]
              )
            },
            numeric(1)
          )
          observed <- union(observed, units[is.finite(corr)])
          out$profiles <- data.frame(
            cell_id = units,
            correlation = unname(corr)
          )
          rows$profile <- benchmark_observations(
            c(
              profile_correlation = if (any(is.finite(corr))) {
                mean(corr, na.rm = TRUE)
              } else {
                NA_real_
              }
            ),
            sum(is.finite(corr)),
            category = "profile"
          )
          rows$profile_coverage <- benchmark_observations(
            c(
              profile_coverage = length(units) *
                as.numeric(length(bins)) /
                length(truth$profile)
            ),
            length(truth$profile),
            category = "completeness",
            ranking = FALSE
          )
        }
      }
      out$n_expected <- length(reference)
      out$n_evaluated <- length(intersect(observed, reference))
      out$observations <- dplyr::bind_rows(rows)
      out
    },
    skip_failed
  )
  params <- list(
    genome = genome,
    coordinate_system = coordinate_system,
    thresholds = thresholds,
    positive = positive,
    class_map = class_map,
    breakpoint_tolerance = breakpoint_tolerance
  )
  policy <- c(
    params,
    list(
      reference_genome = truth$genome,
      excluded_reference_hash = rlang::hash(excluded),
      states = "loss_neutral_gain",
      universe = "truth_intervals_only",
      breakpoints = "one_to_one_changes_on_contiguous_intervals",
      overlap = "truth_length_weighted_best_same_state_iou",
      rank_scores = "at_least_three_distinct_values"
    )
  )
  context$evaluation_reference <- truth
  context$solution <- benchmark_solution(truth)
  benchmark_collect_observations(
    "cnv",
    fits,
    scores,
    context,
    policy,
    artifacts = list(
      excluded_reference_cells = excluded,
      per_class = benchmark_bind_table(scores, "per_class"),
      confusion = lapply(scores, function(x) x$confusion),
      state_rates = benchmark_bind_table(scores, "state_rates"),
      intervals = benchmark_bind_table(scores, "intervals"),
      profiles = benchmark_bind_table(scores, "profiles")
    ),
    parameters = params,
    predictions = benchmark_bind_table(scores, "prediction")
  )
}

benchmark_run_cnv_core <- function(
  srt,
  ...,
  gold_standard,
  methods = "copykat",
  method_params = list(),
  positive = "aneuploid",
  class_map = NULL,
  genome = NULL,
  coordinate_system = NULL,
  thresholds = NULL,
  breakpoint_tolerance = 0L,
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
    stop(
      "CNV analysis requires single-cell counts in a Seurat object.",
      call. = FALSE
    )
  }
  truth <- benchmark_cnv_truth(gold_standard, srt, genome, coordinate_system)
  labels <- truth$cell_info
  hidden <- if (!is.null(labels)) {
    labels[,
      intersect(names(labels), c("prediction", "cluster", "score")),
      drop = FALSE
    ]
  }
  input <- benchmark_model_input(
    srt,
    hidden,
    if (is.character(gold_standard) && is.null(names(gold_standard))) {
      gold_standard
    },
    task = "cnv"
  )
  resolve <- function(x) {
    if (tolower(x) == "referencestate") {
      "ReferenceState"
    } else {
      cnv_match_method(x)
    }
  }
  methods <- unique(vapply(methods, resolve, character(1), USE.NAMES = FALSE))
  params <- normalize_method_params(
    method_params,
    methods,
    resolve,
    defaults = .method_defaults
  )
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
  common <- list(...)
  for (method in methods) {
    args <- benchmark_method_args(
      list(
        object = input$object,
        method = method,
        tool_name = ".scop_bench_cnv",
        verbose = verbose
      ),
      params[[method]],
      common
    )
    if (!is.null(genome)) {
      if (
        !is.null(args$genome) &&
          benchmark_genome(args$genome) != benchmark_genome(genome)
      ) {
        stop("Conflicting CNV genome builds.", call. = FALSE)
      }
      args$genome <- benchmark_genome(genome)
    }
    if (
      any(
        c(args$reference.by, args$group.by, args$sample.by) %in% input$removed
      )
    ) {
      stop(
        "A CNV reference or group cannot use evaluation truth.",
        call. = FALSE
      )
    }
    if (method == "ReferenceState") {
      args[c("method", "tool_name", "verbose")] <- NULL
      fits[[method]] <- benchmark_fit_method(
        "benchmark_reference_state",
        method,
        args,
        context,
        "raw"
      )
      fits[[method]]$parameters$reference <- args[["reference"]]
      next
    }
    fits[[method]] <- benchmark_fit_method(
      "RunCNV",
      method,
      args,
      context,
      "cnv",
      list(method = method, tool_name = args$tool_name)
    )
  }
  benchmark_evaluate_cnv(
    fits,
    truth,
    context,
    skip_failed,
    positive,
    class_map,
    genome,
    coordinate_system,
    thresholds,
    breakpoint_tolerance
  )
}
