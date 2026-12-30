benchmark_edge_scores <- function(edges, directed, universe) {
  keys <- benchmark_grn_keys(edges, directed)
  weight <- benchmark_grn_weights(edges)
  col <- benchmark_grn_extract_columns(edges)$score
  signed <- if ("sign" %in% names(edges)) {
    edges$sign
  } else if (!is.na(col)) {
    x <- suppressWarnings(as.numeric(as.character(edges[[col]])))
    if (any(x < 0, na.rm = TRUE)) x
  }
  if (is.null(signed)) {
    signed <- rep(NA_real_, nrow(edges))
  }
  if (!is.numeric(signed)) {
    stop("Supply numeric signs for directed networks.", call. = FALSE)
  }
  keep <- which(!is.na(keys) & is.finite(weight) & keys %in% universe)
  idx <- keep[order(-weight[keep], keys[keep], method = "radix")]
  idx <- idx[!duplicated(keys[idx])]
  direction <- sign(signed[idx])
  direction[!is.finite(direction) | direction == 0] <- NA_real_
  if (anyDuplicated(keys[keep])) {
    best <- match(keys[keep], keys[idx])
    conflict <- weight[keep] == weight[idx[best]] &
      !(sign(signed[keep]) == direction[best])
    direction[unique(best[conflict %in% TRUE])] <- NA_real_
  }
  data.frame(
    key = keys[idx],
    weight = weight[idx],
    sign = direction,
    stringsAsFactors = FALSE
  )
}

benchmark_top_edges <- function(scores, k) {
  if (!nrow(scores) || k < 1L) {
    return(character())
  }
  scores$key[scores$weight >= scores$weight[min(k, nrow(scores))]]
}

benchmark_edge_enrichment <- function(selected, positive, universe) {
  selected <- intersect(selected, universe)
  positive <- intersect(positive, universe)
  hit <- length(intersect(selected, positive))
  fold <- if (length(selected) && length(positive)) {
    hit *
      as.numeric(length(universe)) /
      (length(selected) * as.numeric(length(positive)))
  } else {
    NA_real_
  }
  p <- if (is.finite(fold)) {
    stats::phyper(
      hit - 1,
      length(positive),
      length(universe) - length(positive),
      length(selected),
      lower.tail = FALSE
    )
  } else {
    NA_real_
  }
  data.frame(
    n_universe = length(universe),
    n_selected = length(selected),
    n_positive = length(positive),
    n_supported = hit,
    recall = if (length(positive)) hit / length(positive) else NA_real_,
    enrichment = fold,
    p_value = p
  )
}

benchmark_network_replicates <- function(
  scores,
  replicates,
  universe,
  k,
  directed,
  exploratory
) {
  if (
    !is.list(replicates) || !length(replicates) || is.data.frame(replicates)
  ) {
    stop(
      "Supply replicate networks as a list of independent edge tables.",
      call. = FALSE
    )
  }
  ids <- names(replicates) %||% as.character(seq_along(replicates))
  if (anyDuplicated(ids) || anyNA(ids) || any(!nzchar(ids))) {
    stop("Invalid replicate names.", call. = FALSE)
  }
  top <- benchmark_top_edges(scores, k)
  jaccard <- function(x, y) {
    n <- length(union(x, y))
    if (n) length(intersect(x, y)) / n else NA_real_
  }
  sets <- function(x) split(x, sub("\t.*", "", x))
  regs <- sets(top)
  do.call(
    rbind,
    lapply(seq_along(replicates), function(i) {
      edges <- replicates[[i]]
      benchmark_check_complete(edges)
      if (directed && isFALSE(attr(edges, "directed", exact = TRUE))) {
        stop(
          "An undirected replicate cannot be evaluated as a directed network.",
          call. = FALSE
        )
      }
      candidates <- if (exploratory) {
        union(universe, benchmark_grn_keys(edges, directed))
      } else {
        universe
      }
      r <- benchmark_edge_scores(edges, directed, candidates)
      other <- benchmark_top_edges(r, k)
      ids_common <- intersect(scores$key, r$key)
      a <- scores[match(ids_common, scores$key), , drop = FALSE]
      b <- r[match(ids_common, r$key), , drop = FALSE]
      ok <- is.finite(a$sign) & is.finite(b$sign)
      if (directed) {
        reg <- sets(other)
        regulators <- union(names(regs), names(reg))
        overlaps <- vapply(
          regulators,
          function(tf) jaccard(regs[[tf]], reg[[tf]]),
          numeric(1)
        )
      }
      data.frame(
        replicate_id = ids[i],
        n_common = nrow(a),
        n_signed = sum(ok),
        n_selected = length(other),
        top_edge_jaccard = jaccard(top, other),
        regulon_jaccard = if (directed && length(overlaps)) {
          mean(overlaps)
        } else {
          NA_real_
        },
        edge_rank_correlation = if (
          nrow(a) >= 2L &&
            length(unique(a$weight)) > 1L &&
            length(unique(b$weight)) > 1L
        ) {
          stats::cor(a$weight, b$weight, method = "spearman")
        } else {
          NA_real_
        },
        direction_stability = if (directed && any(ok)) {
          mean(a$sign[ok] == b$sign[ok])
        } else {
          NA_real_
        }
      )
    })
  )
}

benchmark_network_evidence <- function(
  edges,
  directed,
  native_directed,
  universe,
  k,
  binding,
  prior_edges,
  perturbation,
  holdout_regulators,
  replicates,
  exploratory
) {
  signed <- directed && !isFALSE(native_directed)
  scores <- benchmark_edge_scores(edges, directed, universe)
  value <- numeric()
  support <- integer()
  out <- list()
  add <- function(metric, score, n) {
    value[metric] <<- score
    support[metric] <<- n
  }
  if (!is.null(replicates)) {
    stability <- benchmark_network_replicates(
      scores,
      replicates,
      universe,
      k,
      directed,
      exploratory
    )
    if (!signed) {
      stability$direction_stability <- stability$regulon_jaccard <- NA_real_
    }
    for (metric in c(
      "top_edge_jaccard",
      "regulon_jaccard",
      "edge_rank_correlation",
      "direction_stability"
    )) {
      vals <- stability[[metric]]
      valid <- is.finite(vals)
      add(metric, if (any(valid)) mean(vals[valid]) else NA_real_, sum(valid))
    }
    out$replicate_metrics <- stability
  }
  prior <- if (!is.null(prior_edges)) {
    unique(benchmark_grn_keys(prior_edges, directed, TRUE))
  } else {
    character()
  }
  independent <- setdiff(universe, prior)
  independent_scores <- scores[scores$key %in% independent, , drop = FALSE]
  selected <- benchmark_top_edges(independent_scores, k)
  if (!is.null(binding)) {
    keys <- benchmark_grn_keys(binding, directed, TRUE)
    binding_space <- if (exploratory) {
      union(independent, setdiff(keys[!is.na(keys)], prior))
    } else {
      independent
    }
    if (is.data.frame(binding) && "context" %in% names(binding)) {
      if (
        anyNA(binding$context) || any(!nzchar(as.character(binding$context)))
      ) {
        stop("Binding context labels cannot be missing.", call. = FALSE)
      }
      groups <- split(keys, as.character(binding$context))
    } else {
      groups <- list(all = keys)
    }
    overall <- benchmark_edge_enrichment(selected, keys, binding_space)
    add("binding_recall", overall$recall, overall$n_positive)
    add("binding_enrichment", overall$enrichment, overall$n_selected)
    by_tf <- if (signed) split(binding_space, sub("\t.*", "", binding_space))
    out$binding_metrics <- do.call(
      rbind,
      lapply(names(groups), function(label) {
        known <- groups[[label]]
        rows <- data.frame(
          context = label,
          regulator = NA_character_,
          n_prior = length(intersect(prior, known)),
          n_outside = length(setdiff(known, union(prior, binding_space))),
          benchmark_edge_enrichment(selected, known, binding_space)
        )
        if (!signed) {
          return(rows)
        }
        for (tf in intersect(names(by_tf), unique(sub("\t.*", "", known)))) {
          set <- by_tf[[tf]]
          rows <- rbind(
            rows,
            data.frame(
              context = label,
              regulator = tf,
              n_prior = sum(sub("\t.*", "", intersect(prior, known)) == tf),
              n_outside = sum(
                sub("\t.*", "", setdiff(known, union(prior, binding_space))) ==
                  tf,
                na.rm = TRUE
              ),
              benchmark_edge_enrichment(selected, known, set)
            )
          )
        }
        rows
      })
    )
    out$binding_metrics$p_adjusted <- stats::p.adjust(
      out$binding_metrics$p_value,
      "BH"
    )
  }
  if (!is.null(perturbation)) {
    if (
      !is.data.frame(perturbation) ||
        !is.numeric(perturbation$response) ||
        any(!is.finite(perturbation$response))
    ) {
      stop(
        "Provide independent perturbation edges with finite numeric response values.",
        call. = FALSE
      )
    }
    if (
      !is.null(perturbation$responsive) &&
        (!is.logical(perturbation$responsive) || anyNA(perturbation$responsive))
    ) {
      stop("Responsive calls must be explicit logical values.", call. = FALSE)
    }
    if (
      !is.null(perturbation$direction) &&
        !all(perturbation$direction %in% c(-1, 1))
    ) {
      stop("Perturbation directions must be -1 or 1.", call. = FALSE)
    }
    keys <- benchmark_grn_keys(perturbation, TRUE, TRUE)
    if (anyDuplicated(keys[!is.na(keys)])) {
      stop(
        "Repeated perturbation edge observations must be summarized separately.",
        call. = FALSE
      )
    }
    if (!signed) {
      out$evidence_limits <- "response_requires_directed_network"
    } else {
      keep <- !is.na(keys) &
        !keys %in% prior &
        (exploratory | keys %in% independent)
      out$response_audit <- data.frame(
        n_input = length(keys),
        n_prior = sum(keys %in% prior),
        n_outside = sum(!is.na(keys) & !keys %in% prior & !keep),
        n_invalid = sum(is.na(keys))
      )
      tf <- sub("\t.*", "", keys)
      if (!is.null(holdout_regulators)) {
        if (
          !is.character(holdout_regulators) ||
            !length(holdout_regulators) ||
            !all(holdout_regulators %in% tf)
        ) {
          stop(
            "Held-out regulators must occur in the independent response table.",
            call. = FALSE
          )
        }
        keep <- keep & tf %in% holdout_regulators
      }
      ids <- keys[keep]
      obs <- perturbation[keep, , drop = FALSE]
      idx <- match(ids, scores$key)
      weight <- scores$weight[idx]
      predicted <- scores$sign[idx]
      actual <- sign(obs$response)
      if (!is.null(obs$direction)) {
        predicted <- predicted * obs$direction
      }
      agreed <- ifelse(
        is.finite(predicted) & actual != 0,
        predicted == actual,
        NA
      )
      selected_response <- benchmark_top_edges(
        independent_scores[independent_scores$key %in% ids, , drop = FALSE],
        k
      )
      ok <- !is.na(idx)
      rank <- if (
        sum(ok) >= 2 &&
          length(unique(weight[ok])) > 1L &&
          length(unique(abs(obs$response[ok]))) > 1L
      ) {
        stats::cor(weight[ok], abs(obs$response[ok]), method = "spearman")
      } else {
        NA_real_
      }
      add("response_rank_correlation", rank, sum(ok))
      add(
        "response_direction_agreement",
        if (any(!is.na(agreed))) mean(agreed, na.rm = TRUE) else NA_real_,
        sum(!is.na(agreed))
      )
      add(
        "response_coverage",
        if (length(ids)) mean(ok) else NA_real_,
        length(ids)
      )
      if (!is.null(obs$responsive)) {
        enrichment <- benchmark_edge_enrichment(
          selected_response,
          ids[obs$responsive],
          ids
        )
        add("response_recall", enrichment$recall, enrichment$n_positive)
        add("response_enrichment", enrichment$enrichment, enrichment$n_selected)
        out$response_enrichment <- enrichment
      }
      out$response_metrics <- data.frame(
        regulator = tf[keep],
        target = sub("^[^\t]*\t", "", ids),
        weight,
        response = obs$response,
        predicted_sign = predicted,
        agreement = agreed,
        selected = ids %in% selected_response,
        declared_holdout = tf[keep] %in% holdout_regulators
      )
    }
  }
  out$summary <- value
  out$metric_support <- support
  out
}
