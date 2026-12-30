benchmark_regulation_group <- function(
  x,
  layer,
  group = NULL,
  require_group = FALSE
) {
  if (inherits(x, "GRNResult")) {
    return(grn_select_group(names(x$groups), group))
  }
  declarations <- function(value) {
    groups <- attr(value, "group", exact = TRUE)
    if (is.list(value)) {
      groups <- c(groups, as.character(value[["group"]]))
      if (!is.data.frame(value)) {
        for (key in intersect(c("receipt", "links", "edges"), names(value))) {
          groups <- c(groups, declarations(value[[key]]))
        }
        if (!is.null(value[["layers"]])) {
          groups <- c(groups, declarations(value[["layers"]][[layer]]))
        }
      }
    }
    groups
  }
  declared <- unique(as.character(declarations(x)))
  if (
    length(declared) > 1L ||
      anyNA(declared) ||
      any(!nzchar(trimws(declared))) ||
      (!is.null(group) &&
        (require_group || length(declared)) &&
        !identical(declared, group))
  ) {
    stop(
      "The requested group does not match the fitted network.",
      call. = FALSE
    )
  }
  if (length(declared)) declared else group
}

benchmark_regulation_edges <- function(
  x,
  layer,
  group,
  genome,
  coordinate_system
) {
  if (is.null(x)) {
    return(NULL)
  }
  benchmark_check_complete(x)
  benchmark_regulation_group(x, layer, group)
  directed <- attr(x, "directed", exact = TRUE)
  if (!is.null(directed) && !isTRUE(directed)) {
    stop("Expected directed regulatory associations.", call. = FALSE)
  }
  if (inherits(x, "GRNResult")) {
    if (
      !grn_normalize_method_key(x[["method"]]) %in%
        c("pando", "linger", "scenicplus")
    ) {
      stop("Use a multiome regulatory result.", call. = FALSE)
    }
    if (layer == "regulon") {
      sets <- GetGRN(x, group = group, what = "gene_sets")
      if (
        !is.list(sets) ||
          is.null(names(sets)) ||
          anyDuplicated(names(sets)) ||
          !all(vapply(sets, is.character, logical(1)))
      ) {
        stop("Invalid regulatory gene sets.", call. = FALSE)
      }
      x <- data.frame(
        source = rep(names(sets), lengths(sets)),
        target = unlist(sets, use.names = FALSE),
        score = rep(1, sum(lengths(sets)))
      )
    } else {
      x <- GetGRN(x, group = group, layer = layer)
    }
  }
  if (is.list(x) && !is.data.frame(x)) {
    if (
      !is.null(x[["network_layer"]]) && !identical(x[["network_layer"]], layer)
    ) {
      stop("Incompatible regulatory network layer.", call. = FALSE)
    }
    if (!is.null(x[["layers"]])) {
      benchmark_check_complete(x[["layers"]])
      current <- x[["layers"]][[layer]]
      if (is.null(current)) {
        stop("The requested network layer is missing.", call. = FALSE)
      }
      if (layer %in% c("region_gene", "tf_region")) {
        genome <- benchmark_atac_build(x, genome)
        coordinate_system <- benchmark_coordinate_system(
          x,
          current,
          fallback = coordinate_system
        )
      }
      x <- current
    }
  }
  benchmark_check_complete(x)
  if (is.list(x) && !is.data.frame(x) && !is.null(x[["receipt"]])) {
    receipt <- x[["receipt"]]
    links <- x[["links"]]
    if (
      (!is.null(receipt$n_links) &&
        (is.null(links) || NROW(links) != receipt$n_links)) ||
        (!is.null(receipt$output_hash) &&
          !is.null(receipt$n_links) &&
          !identical(receipt$output_hash, rlang::hash(links)))
    ) {
      stop("Peak-gene links are missing or have changed.", call. = FALSE)
    }
  }
  if (is.data.frame(x) && "layer" %in% names(x) && any(!x$layer %in% layer)) {
    stop("Do not mix regulatory layers.", call. = FALSE)
  }
  if (layer %in% c("region_gene", "tf_region")) {
    edges <- benchmark_regional_edges(x, layer, genome, coordinate_system)
  } else {
    edges <- if (is.list(x) && !is.data.frame(x)) x[["edges"]] else x
    benchmark_check_complete(edges)
    if (!is.data.frame(edges)) {
      stop("Use a regulatory edge table.", call. = FALSE)
    }
    if (layer == "regulon" && "regulon" %in% names(edges)) {
      edges$source <- edges$regulon
    }
  }
  directed <- attr(edges, "directed", exact = TRUE)
  if (!is.null(directed) && !isTRUE(directed)) {
    stop("Expected directed regulatory associations.", call. = FALSE)
  }
  if ("directed" %in% names(edges) && any(!edges$directed %in% TRUE)) {
    stop("Expected directed regulatory associations.", call. = FALSE)
  }
  if (!is.null(edges$layer) && any(!edges$layer %in% layer)) {
    stop("Incompatible regulatory network layer.", call. = FALSE)
  }
  edges
}

benchmark_distance_background <- function(candidates, breaks, directed) {
  if (is.null(candidates) || !"distance" %in% names(candidates)) {
    if (!is.null(breaks)) {
      stop(
        "Provide candidate distances for a distance-matched background.",
        call. = FALSE
      )
    }
    return(NULL)
  }
  keys <- benchmark_grn_keys(candidates, directed, TRUE)
  x <- candidates[["distance"]]
  if (
    anyNA(keys) || anyDuplicated(keys) || !is.numeric(x) || any(!is.finite(x))
  ) {
    stop(
      "Each candidate needs a unique association and a finite distance.",
      call. = FALSE
    )
  }
  breaks <- breaks %||% c(0, 10000, 50000, 100000, 250000, Inf)
  if (
    !is.numeric(breaks) ||
      length(breaks) < 2L ||
      anyNA(breaks) ||
      breaks[1] != 0 ||
      is.unsorted(breaks, strictly = TRUE) ||
      utils::tail(breaks, 1L) <= max(abs(x))
  ) {
    stop(
      "Use increasing distance breaks from zero to above all candidate distances.",
      call. = FALSE
    )
  }
  list(
    breaks = breaks,
    bin = stats::setNames(findInterval(abs(x), breaks), keys)
  )
}

benchmark_distance_recovery <- function(
  background,
  edges,
  universe,
  positives,
  k,
  prior_edges,
  directed
) {
  if (!is.null(prior_edges)) {
    universe <- setdiff(
      universe,
      benchmark_grn_keys(prior_edges, directed, TRUE)
    )
  }
  if (anyNA(background$bin[universe])) {
    stop("Missing candidate distances in the evaluation space.", call. = FALSE)
  }
  scores <- benchmark_edge_scores(edges, directed, universe)
  w <- numeric(length(universe))
  w[match(scores$key, universe)] <- benchmark_top_weights(scores$weight, k)
  truth <- universe %in% positives
  bins <- split(seq_along(universe), background$bin[universe])
  table <- do.call(
    rbind,
    lapply(names(bins), function(key) {
      i <- bins[[key]]
      hit <- truth[i]
      bin <- as.integer(key)
      data.frame(
        lower = background$breaks[bin],
        upper = background$breaks[bin + 1L],
        n = length(i),
        positives = sum(hit),
        selected = sum(w[i]),
        observed = sum(w[i] * hit),
        expected = sum(w[i]) * mean(hit),
        matched = any(hit) && !all(hit)
      )
    })
  )
  if (is.null(table)) {
    table <- data.frame()
  }
  ok <- table$matched
  expected <- sum(table$expected[ok])
  observed <- sum(table$observed[ok])
  list(
    table = table,
    enrichment = if (expected > 0) observed / expected else NA_real_,
    support = sum(table$n[ok]),
    coverage = if (sum(w) > 0) {
      min(1, sum(table$selected[ok]) / sum(w))
    } else {
      NA_real_
    },
    selected = min(k, nrow(scores))
  )
}
