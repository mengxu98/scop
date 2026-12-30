benchmark_ccc_predictions <- function(entry) {
  consensus <- entry$consensus_table
  if (is.data.frame(consensus) && nrow(consensus)) {
    return(consensus)
  }
  primary <- entry$primary_table
  if (
    is.data.frame(primary) &&
      nrow(primary) &&
      any(
        primary[["pvalue_type"]] %in%
          c("specificity_rank_not_pvalue", "aggregate_rank_not_pvalue")
      )
  ) {
    return(primary)
  }
  table <- entry$long_table %||% primary
  if (
    identical(entry[["method"]], "LIANA") &&
      !is.null(entry[["results"]]) &&
      is.data.frame(table) &&
      !("significance_basis" %in% names(table))
  ) {
    table <- standardize_liana_result(
      entry[["results"]],
      entry[["parameters"]][["method"]]
    )
  }
  table
}

benchmark_ccc_entities <- function(table) {
  if (!is.data.frame(table) || !nrow(table)) {
    return(table)
  }
  for (field in c("ligand", "receptor")) {
    complex <- ccc_pick_col(table, paste0(field, "_complex"))
    if (is.null(complex)) {
      next
    }
    name <- trimws(as.character(table[[complex]]))
    usable <- !is.na(name) & nzchar(name)
    entity <- if (field %in% names(table)) {
      as.character(table[[field]])
    } else {
      rep(NA_character_, nrow(table))
    }
    entity[usable] <- name[usable]
    table[[field]] <- entity
  }
  table
}

benchmark_ccc_selection_issue <- function(table, cutoff) {
  if (!nrow(table)) {
    return(NULL)
  }
  members <- unique(stats::na.omit(table[["liana_method"]]))
  if (length(members) > 1L) {
    return("liana_methods_require_consensus_or_separate_tables")
  }
  if (!is.null(cutoff)) {
    return(NULL)
  }
  untested <- !is.null(table[["significance_basis"]]) &&
    all(table[["significance_basis"]] %in% c("not_tested", "none"))
  rank_values <- any(
    c("specificity_rank", "aggregate_rank") %in% names(table)
  ) ||
    any(
      table[["pvalue_type"]] %in%
        c("specificity_rank_not_pvalue", "aggregate_rank_not_pvalue")
    )
  if (untested && !rank_values && is.null(table[["native_retained"]])) {
    return("untested_scores_require_score_threshold")
  }
  NULL
}

benchmark_ccc_matching <- function(
  table,
  rows,
  method,
  selected,
  retain,
  panel = NULL
) {
  rules <- c("lr_pair", "interaction", "cell_pair", "lr_only", "pathway")
  counts <- list()
  removed <- list()
  for (rule in rules) {
    keys <- if (nrow(table)) {
      benchmark_ccc_row_keys(table, rule)
    } else {
      character()
    }
    missing <- is.na(keys)
    repeated <- !missing & duplicated(keys)
    outside <- if (rule == selected && !is.null(panel)) {
      !missing & !repeated & !keys %in% panel
    } else {
      rep(FALSE, length(keys))
    }
    counts[[rule]] <- data.frame(
      method = method,
      granularity = rule,
      selected = rule == selected,
      n_eligible = nrow(table),
      n_missing_keys = sum(missing),
      n_duplicates = sum(repeated),
      n_outside_panel = if (rule == selected) sum(outside) else NA_integer_,
      n_valid = sum(!missing & !repeated & !outside)
    )
    if (retain) {
      removed[[rule]] <- list(
        missing_key = rows[missing],
        duplicate = rows[repeated],
        outside_panel = rows[outside]
      )
    }
  }
  list(counts = do.call(rbind, counts), excluded = removed)
}

benchmark_communication_design <- function(
  object,
  group.by,
  spatial,
  cell_groups,
  expression,
  distance_breaks,
  permutations,
  permutation_seed,
  signal_mode
) {
  if (is.null(spatial) || isFALSE(spatial)) {
    if (
      permutations > 0L ||
        !is.null(expression) ||
        !is.null(distance_breaks) ||
        !is.null(cell_groups)
    ) {
      stop(
        "Supply spatial information for proximity-based communication evaluation.",
        call. = FALSE
      )
    }
    return(NULL)
  }
  benchmark_assert_number(
    permutations,
    "permutations",
    lower = 0,
    integer = TRUE
  )
  benchmark_assert_number(
    permutation_seed,
    "permutation_seed",
    lower = 0,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  signal_mode <- match.arg(signal_mode, c("contact", "diffusible"))
  ids <- if (inherits(object, "Seurat")) {
    colnames(object)
  } else {
    names(cell_groups) %||%
      if (is.list(spatial) && !is.data.frame(spatial)) {
        rownames(spatial$coordinates)
      } else {
        rownames(spatial)
      }
  }
  if (!length(ids) || anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids))) {
    stop("Use unique spatial cell identifiers.", call. = FALSE)
  }
  ids <- sort(ids, method = "radix")
  geometry <- benchmark_spatial_geometry(spatial, ids, object)
  if (signal_mode == "diffusible" && is.null(geometry$radius)) {
    stop(
      "Diffusible signals require a declared radius, coordinate unit and resolution.",
      call. = FALSE
    )
  }
  groups <- benchmark_unit_vector(
    cell_groups %||% group.by,
    ids,
    "cell_groups",
    object
  )
  if (!is.null(expression)) {
    expression <- benchmark_numeric_matrix(
      expression,
      "ligand and receptor expression",
      TRUE
    )
    if (
      !all(ids %in% colnames(expression)) ||
        matrix_value_issue(expression) != 0L
    ) {
      stop(
        "Expression must contain non-negative measurements for each cell in columns.",
        call. = FALSE
      )
    }
    expression <- expression[, ids, drop = FALSE]
  }
  if (
    !is.null(distance_breaks) &&
      (!is.numeric(distance_breaks) ||
        !length(distance_breaks) ||
        any(!is.finite(distance_breaks)) ||
        any(distance_breaks <= 0) ||
        is.unsorted(distance_breaks, strictly = TRUE))
  ) {
    stop("Use strictly increasing positive distance breaks.", call. = FALSE)
  }
  list(
    geometry = geometry,
    groups = stats::setNames(as.character(groups), ids),
    expression = expression,
    distance_breaks = distance_breaks,
    permutations = permutations,
    seed = permutation_seed,
    signal_mode = signal_mode
  )
}

benchmark_communication_support <- function(filtered, design) {
  if (
    is.null(design) ||
      !nrow(filtered) ||
      !all(c("sender", "receiver") %in% names(filtered))
  ) {
    return(list())
  }
  fields <- intersect(
    c(
      "sender",
      "receiver",
      "ligand",
      "receptor",
      "interaction_name",
      "pathway_name"
    ),
    names(filtered)
  )
  tbl <- unique(filtered[, fields, drop = FALSE])
  tbl[] <- lapply(tbl, function(x) trimws(as.character(x)))
  g <- design$geometry
  from <- c(g$edges$i, g$edges$j)
  to <- c(g$edges$j, g$edges$i)
  distance <- rep(g$edges$distance, 2L)
  groups <- design$groups
  lv <- sort(unique(groups), method = "radix")
  pair <- function(a, b) {
    (match(a, lv) - 1) * as.numeric(length(lv)) + match(b, lv)
  }
  keys <- pair(tbl$sender, tbl$receiver)
  known <- !is.na(keys)
  observed <- pair(groups[from], groups[to])
  targets <- unique(keys[known])
  count <- function(x) tabulate(match(x, targets), length(targets))
  n <- count(observed)
  tbl$contacts <- n[match(keys, targets)]
  tbl$signal_mode <- design$signal_mode
  tbl$adjacent <- tbl$contacts > 0L
  tbl$colocalization <- NA_real_
  expr <- design$expression
  if (!is.null(expr) && all(c("ligand", "receptor") %in% names(tbl))) {
    rows <- which(
      known & tbl$ligand %in% rownames(expr) & tbl$receptor %in% rownames(expr)
    )
    matched <- split(seq_along(observed), observed)
    for (i in rows) {
      pos <- matched[[as.character(keys[i])]]
      tbl$colocalization[i] <- if (length(pos)) {
        mean(
          expr[tbl$ligand[i], from[pos]] > 0 &
            expr[tbl$receptor[i], to[pos]] > 0
        )
      } else {
        0
      }
    }
  }
  bins <- cut(
    distance,
    c(0, design$distance_breaks, Inf),
    include.lowest = TRUE
  )
  by_distance <- do.call(
    rbind,
    lapply(levels(bins), function(bin) {
      idx <- bins == bin
      data.frame(
        distance_band = bin,
        n_edges = sum(idx) / 2L,
        n_pairs = length(targets),
        supported_pairs = sum(count(observed[idx]) > 0L),
        support = if (length(targets)) {
          mean(count(observed[idx]) > 0L)
        } else {
          NA_real_
        }
      )
    })
  )
  pairs <- tbl[
    match(targets, keys),
    c("sender", "receiver", "contacts"),
    drop = FALSE
  ]
  pairs$null_mean <- pairs$enrichment <- pairs$p_value <- pairs$p_adjusted <- rep(
    NA_real_,
    nrow(pairs)
  )
  if (design$permutations > 0 && length(targets)) {
    restore <- rng_seed_restorer()
    on.exit(restore(), add = TRUE)
    set.seed(design$seed)
    blocks <- split(seq_along(groups), g$slice)
    hits <- total <- numeric(length(targets))
    for (i in seq_len(design$permutations)) {
      permuted <- groups
      for (block in blocks) {
        permuted[block] <- groups[block[sample.int(length(block))]]
      }
      null <- count(pair(permuted[from], permuted[to]))
      total <- total + null
      hits <- hits + (null >= n)
    }
    pairs$null_mean <- total / design$permutations
    pairs$enrichment <- (n + 1) / (pairs$null_mean + 1)
    pairs$p_value <- (hits + 1) / (design$permutations + 1)
    pairs$p_adjusted <- stats::p.adjust(pairs$p_value, method = "BH")
  }
  mean_valid <- function(x) {
    if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  }
  list(
    summary = c(
      adjacency_support = mean_valid(as.numeric(tbl$adjacent)),
      spatial_group_coverage = mean(known),
      LR_colocalization = mean_valid(tbl$colocalization),
      proximity_enrichment = mean_valid(pairs$enrichment),
      enriched_pair_fraction = mean_valid(as.numeric(pairs$p_adjusted <= .05))
    ),
    metric_support = c(
      adjacency_support = sum(known),
      spatial_group_coverage = nrow(tbl),
      LR_colocalization = sum(is.finite(tbl$colocalization)),
      proximity_enrichment = sum(is.finite(pairs$enrichment)),
      enriched_pair_fraction = sum(is.finite(pairs$p_adjusted))
    ),
    spatial_interactions = tbl,
    spatial_pairs = pairs,
    distance_support = by_distance
  )
}

benchmark_communication_replicates <- function(
  observed,
  tables,
  method,
  granularity,
  thresh,
  cutoff,
  panel = NULL
) {
  if (!is.list(tables) || !length(tables) || is.data.frame(tables)) {
    stop("Supply a list of replicate interaction tables.", call. = FALSE)
  }
  labels <- names(tables) %||% as.character(seq_along(tables))
  if (anyNA(labels) || anyDuplicated(labels) || any(!nzchar(labels))) {
    stop("Invalid communication replicate identifiers.", call. = FALSE)
  }
  do.call(
    rbind,
    lapply(seq_along(tables), function(i) {
      table <- benchmark_ccc_entities(tables[[i]])
      if (
        !is.data.frame(table) ||
          (nrow(table) &&
            !granularity %in% benchmark_ccc_table_granularity(table))
      ) {
        stop(
          "Replicate interaction table has incompatible granularity.",
          call. = FALSE
        )
      }
      benchmark_check_complete(table)
      sources <- unique(tolower(as.character(table[["method"]])))
      if (length(sources) == 1L && !identical(sources, tolower(method))) {
        stop(
          "A communication replicate must come from the same method.",
          call. = FALSE
        )
      }
      if (
        length(sources) > 1L ||
          ("mdic3" %in% sources && is.null(cutoff)) ||
          !is.null(benchmark_ccc_selection_issue(table, cutoff))
      ) {
        stop(
          "Replicate interaction tables require one method and compatible selection rules.",
          call. = FALSE
        )
      }
      z <- benchmark_ccc_filter_positives(table, thresh, cutoff)
      keys <- if (nrow(z)) {
        benchmark_ccc_row_keys(z, granularity)
      } else {
        character()
      }
      keys <- unique(keys[!is.na(keys)])
      if (!is.null(panel)) {
        keys <- intersect(keys, panel)
      }
      n <- length(union(observed, keys))
      data.frame(
        replicate_id = labels[i],
        n_observed = length(observed),
        n_replicate = length(keys),
        jaccard = if (n) length(intersect(observed, keys)) / n else NA_real_
      )
    })
  )
}
