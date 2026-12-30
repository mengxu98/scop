benchmark_split_options <- function(split) {
  if (is.data.frame(split)) {
    split <- list(strategy = "custom", assignments = split)
  }
  if (is.character(split)) {
    split <- list(strategy = split)
  }
  if (!is.list(split) || !length(split)) {
    stop("Supply a split strategy or an assignment table.", call. = FALSE)
  }
  validate_method_arguments(split)
  strategy <- split$strategy %||%
    if (!is.null(split[["test"]]) || !is.null(split$assignments)) "custom"
  validate_scalar_string(strategy, "split strategy")
  strategy <- tolower(gsub("[- ]", "_", strategy))
  strategy <- switch(
    strategy,
    k_fold = "kfold",
    repeated_k_fold = "repeated_kfold",
    user_defined = "custom",
    cross_dataset = "leave_one_dataset_out",
    strategy
  )
  if (
    !strategy %in%
      c(
        "random",
        "stratified",
        "kfold",
        "repeated_kfold",
        "leave_one_batch_out",
        "leave_one_donor_out",
        "leave_one_sample_out",
        "leave_one_dataset_out",
        "spatial_block",
        "held_out_modality",
        "held_out_tf",
        "custom"
      )
  ) {
    stop("Unknown split strategy: ", strategy, ".", call. = FALSE)
  }
  split$strategy <- strategy
  allowed <- c(
    "strategy",
    "group.by",
    "strata",
    "k",
    "folds",
    "repeats",
    "test_fraction",
    "train",
    "test",
    "validation",
    "assignments",
    "coordinates",
    "block_size",
    "buffer",
    "slice",
    "regulators",
    "dataset",
    "fold",
    "replicate_id"
  )
  unknown <- setdiff(names(split), allowed)
  if (length(unknown)) {
    stop(
      "Unsupported split option: ",
      paste(unknown, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!is.null(split$k) && !is.null(split$folds)) {
    stop("Supply either k or folds.", call. = FALSE)
  }
  split$k <- split$k %||% split$folds
  split$folds <- NULL
  if (!is.null(split$dataset)) {
    validate_scalar_string(split$dataset, "dataset")
  }
  assignment <- c("train", "test", "validation", "assignments")
  if (strategy != "custom" && any(assignment %in% names(split))) {
    stop("Explicit assignments require a custom split.", call. = FALSE)
  }
  if (strategy == "custom") {
    if (
      any(
        c(
          "k",
          "repeats",
          "strata",
          "test_fraction",
          "buffer",
          "block_size",
          "coordinates",
          "slice"
        ) %in%
          names(split)
      )
    ) {
      stop(
        "Provide fixed assignments without random or geometry options.",
        call. = FALSE
      )
    }
    if (
      !is.null(split$assignments) &&
        any(c("train", "test", "validation") %in% names(split))
    ) {
      stop(
        "Use an assignment table or individual sets, not both.",
        call. = FALSE
      )
    }
  }
  if (
    !is.null(split$block_size) &&
      (strategy != "spatial_block" || !is.null(split$group.by))
  ) {
    stop(
      "Use either predefined spatial groups or coordinate blocks.",
      call. = FALSE
    )
  }
  if (
    any(c("buffer", "coordinates", "slice") %in% names(split)) &&
      strategy != "spatial_block"
  ) {
    stop("Spatial options require spatial_block.", call. = FALSE)
  }
  split
}

benchmark_seed_offset <- function(seed, step) {
  as.integer(
    (as.double(seed) + 104729 * as.double(step)) %% .Machine$integer.max
  )
}

benchmark_split_labels <- function(object, task, args) {
  if (task %in% c("annotation", "spatial_domain")) {
    if (is.null(args$gold_standard)) {
      stop("Supply gold_standard for resampling.", call. = FALSE)
    }
    return(
      benchmark_resolve_truth(
        object,
        args$gold_standard,
        min_classes = 1L
      )$labels
    )
  }
  NULL
}

benchmark_split_units <- function(object, task, args, spec) {
  if (task == "grn" || spec$strategy == "held_out_tf") {
    if (task != "grn") {
      stop("Held-out regulators require a GRN benchmark.", call. = FALSE)
    }
    if (isFALSE(args$directed)) {
      stop(
        "Use a directed candidate space for held-out regulators.",
        call. = FALSE
      )
    }
    edges <- args$gold_standard
    key <- benchmark_grn_extract_columns(edges)$source
    measured <- unique(as.character(edges[[key]]))
    ids <- spec$regulators %||% measured
    if (!is.character(ids) || !all(ids %in% measured)) {
      stop("Supply regulators with independent reference edges.", call. = FALSE)
    }
    if (is.null(args$candidate_edges)) {
      stop(
        "Supply candidate_edges independently of the held-out reference.",
        call. = FALSE
      )
    }
  } else {
    ids <- colnames(object)
    if (task == "cnv" && length(args$.fixed_reference)) {
      ids <- setdiff(ids, args$.fixed_reference)
    }
  }
  if (
    length(ids) < 2L ||
      anyNA(ids) ||
      any(!nzchar(trimws(ids))) ||
      anyDuplicated(ids)
  ) {
    stop(
      "Resampling requires at least two distinct, named units.",
      call. = FALSE
    )
  }
  sort(unname(ids), method = "radix")
}

benchmark_split_geometry <- function(object, args, spec, ids) {
  spatial <- args$spatial
  if (is.data.frame(spatial) || is.matrix(spatial)) {
    spatial <- list(coordinates = spatial)
  }
  if (!is.list(spatial)) {
    spatial <- list()
  }
  xy <- spec$coordinates %||% spatial$coordinates
  if (is.null(xy) || is.character(xy)) {
    xy <- resolve_spatial_spot_coords(
      object,
      ids,
      image = spatial$image,
      coord.cols = xy %||% c("x", "y")
    )
  }
  xy <- as.matrix(benchmark_numeric_matrix(xy, "split coordinates"))
  if (ncol(xy) < 2L || !all(ids %in% rownames(xy))) {
    stop("Provide two coordinates per spot.", call. = FALSE)
  }
  xy <- xy[ids, 1:2, drop = FALSE]
  slice <- spec$slice %||% spatial$slice
  slices <- if (is.null(slice)) {
    rep("slide", length(ids))
  } else {
    as.character(benchmark_unit_vector(slice, ids, "slice", object))
  }
  names(slices) <- ids
  list(xy = xy, slice = slices)
}

benchmark_spatial_blocks <- function(geometry, block_size) {
  if (
    !is.numeric(block_size) ||
      !length(block_size) %in% 1:2 ||
      any(!is.finite(block_size)) ||
      any(block_size <= 0)
  ) {
    stop(
      "Set a positive spatial block_size in coordinate units or provide group.by with predefined blocks.",
      call. = FALSE
    )
  }
  xy <- geometry$xy
  for (idx in split(seq_len(nrow(xy)), geometry$slice)) {
    xy[idx, ] <- sweep(
      xy[idx, , drop = FALSE],
      2L,
      apply(xy[idx, , drop = FALSE], 2L, min),
      "-"
    )
  }
  coords <- floor(sweep(xy, 2L, rep_len(block_size, 2L), "/"))
  stats::setNames(
    paste(geometry$slice, coords[, 1L], coords[, 2L], sep = "/"),
    rownames(xy)
  )
}

benchmark_split_groups <- function(object, spec, ids, geometry = NULL) {
  field <- spec$group.by
  if (is.null(field) && startsWith(spec$strategy, "leave_one_")) {
    type <- sub("^leave_one_(.*)_out$", "\\1", spec$strategy)
    cols <- if (inherits(object, "Seurat")) {
      names(object[[]])
    } else {
      names(SummarizedExperiment::colData(object))
    }
    field <- intersect(c(type, paste0(type, "_id")), cols)[1L]
    if (is.na(field)) {
      stop("Provide group.by for ", spec$strategy, ".", call. = FALSE)
    }
  }
  if (!is.null(field)) {
    return(stats::setNames(
      as.character(benchmark_unit_vector(field, ids, "group.by", object)),
      ids
    ))
  }
  if (spec$strategy == "spatial_block") {
    return(benchmark_spatial_blocks(geometry, spec$block_size))
  }
  stats::setNames(ids, ids)
}

benchmark_buffer_roles <- function(role, geometry, buffer) {
  if (is.null(buffer)) {
    return(role)
  }
  benchmark_assert_number(buffer, "buffer", lower = 0)
  if (is.null(geometry)) {
    stop("A buffer requires spatial coordinates.", call. = FALSE)
  }
  for (ids in split(names(role), geometry$slice[names(role)])) {
    held <- ids[role[ids] == "test"]
    train <- ids[role[ids] == "train"]
    if (!length(held) || !length(train)) {
      next
    }
    nearest <- benchmark_neighbors(
      geometry$xy[held, , drop = FALSE],
      1L,
      query = geometry$xy[train, , drop = FALSE]
    )
    role[train[nearest$distance[, 1L] <= buffer]] <- "excluded"
  }
  role
}

benchmark_check_assignment <- function(rows, ids, groups) {
  if (
    !is.data.frame(rows) ||
      !all(c("unit_id", "role") %in% names(rows)) ||
      anyDuplicated(rows$unit_id) ||
      !setequal(rows$unit_id, ids) ||
      !all(rows$role %in% c("train", "validation", "test", "excluded")) ||
      !all(c("train", "test") %in% rows$role)
  ) {
    stop(
      "Every split needs one assignment per unit, disjoint training and test sets, and no unknown units.",
      call. = FALSE
    )
  }
  used <- rows$role != "excluded"
  combinations <- unique(data.frame(
    group = unname(groups[as.character(rows$unit_id[used])]),
    role = rows$role[used]
  ))
  if (anyDuplicated(combinations$group)) {
    stop(
      "A grouping unit overlaps training, validation or test data.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

benchmark_manual_splits <- function(spec, ids, groups, seed) {
  assignments <- spec$assignments
  if (is.null(assignments)) {
    test <- spec[["test"]]
    valid <- spec[["validation"]] %||% character()
    train <- spec[["train"]] %||% setdiff(ids, c(valid, test))
    all <- c(train, valid, test)
    if (
      !is.character(all) ||
        anyNA(all) ||
        anyDuplicated(all) ||
        !all(all %in% ids)
    ) {
      stop(
        "Use distinct named units in disjoint training, validation and test sets.",
        call. = FALSE
      )
    }
    roles <- ifelse(
      ids %in% test,
      "test",
      ifelse(
        ids %in% train,
        "train",
        ifelse(ids %in% valid, "validation", "excluded")
      )
    )
    assignments <- data.frame(unit_id = ids, role = roles)
  }
  if (
    !is.data.frame(assignments) ||
      anyDuplicated(names(assignments)) ||
      !nrow(assignments) ||
      !all(c("unit_id", "role") %in% names(assignments))
  ) {
    stop("Provide a split table with unit_id and role.", call. = FALSE)
  }
  assignments$fold <- assignments[["fold"]] %||% 1L
  assignments$replicate_id <- assignments[["replicate_id"]] %||% 1L
  for (nm in c("unit_id", "role", "fold", "replicate_id")) {
    if (
      anyNA(assignments[[nm]]) ||
        any(!nzchar(trimws(as.character(assignments[[nm]]))))
    ) {
      stop("Incomplete split identifiers.", call. = FALSE)
    }
  }
  assignments$unit_id <- as.character(assignments$unit_id)
  assignments$role <- as.character(assignments$role)
  if ("group" %in% names(assignments)) {
    recorded <- as.character(assignments$group)
    if (
      anyNA(recorded) ||
        any(!nzchar(recorded)) ||
        anyDuplicated(
          unique(data.frame(unit = assignments$unit_id, group = recorded))$unit
        )
    ) {
      stop("Inconsistent saved split groups.", call. = FALSE)
    }
    declared <- stats::setNames(recorded, assignments$unit_id)[ids]
    if (
      !is.null(spec$group.by) && !identical(unname(declared), unname(groups))
    ) {
      stop("The saved groups disagree with group.by.", call. = FALSE)
    }
    groups <- declared
  }
  fields <- c(
    "unit_id",
    "role",
    "group",
    "replicate_id",
    "fold",
    "fold_seed",
    "development"
  )
  assignments <- assignments[intersect(fields, names(assignments))]
  assignments <- assignments[
    order(assignments$replicate_id, assignments$fold, method = "radix"),
    ,
    drop = FALSE
  ]
  rows <- benchmark_split_rows(assignments)
  result <- lapply(seq_along(rows), function(i) {
    part <- assignments[rows[[i]], , drop = FALSE]
    benchmark_check_assignment(part, ids, groups)
    part <- part[match(ids, part$unit_id), , drop = FALSE]
    part$group <- unname(groups[ids])
    fold_seed <- unique(
      part[["fold_seed"]] %||% benchmark_seed_offset(seed, i - 1L)
    )
    benchmark_assert_number(
      fold_seed,
      "fold_seed",
      integer = TRUE,
      lower = 0,
      upper = .Machine$integer.max
    )
    part$fold_seed <- as.integer(fold_seed)
    part
  })
  do.call(rbind, result)
}

benchmark_balanced_folds <- function(groups, strata, k) {
  units <- sort(unique(unname(groups)), method = "radix")
  n <- length(units)
  if (n < k || k < 2L) {
    stop(
      "Choose between two and the number of independent units for k.",
      call. = FALSE
    )
  }
  id <- match(groups, units)
  labels <- if (is.null(strata)) {
    rep("all", length(groups))
  } else {
    as.character(strata)
  }
  if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
    stop("All stratification labels must be observed.", call. = FALSE)
  }
  if (n == length(groups)) {
    folds <- integer(n)
    offset <- 0L
    for (j in split(seq_along(id), labels)) {
      ordered <- j[sample.int(length(j))]
      folds[ordered] <- 1L + (seq_along(j) - 1L + offset) %% k
      offset <- (length(j) + offset) %% k
    }
    return(folds)
  }
  counts <- as.matrix(table(factor(id, levels = seq_len(n)), labels))
  totals <- colSums(counts)
  assigned <- matrix(0, k, ncol(counts))
  sizes <- numeric(k)
  fold <- integer(n)
  for (i in order(-rowSums(counts), stats::runif(n))) {
    score <- drop(assigned %*% (counts[i, ] / totals)) + sizes / sum(totals)
    empty <- which(sizes == 0)
    best <- if (length(empty)) empty else which(score == min(score))
    j <- best[sample.int(length(best), 1L)]
    assigned[j, ] <- assigned[j, ] + counts[i, ]
    sizes[j] <- sizes[j] + sum(counts[i, ])
    fold[i] <- j
  }
  fold[id]
}

benchmark_holdout <- function(groups, strata, fraction) {
  benchmark_assert_number(
    fraction,
    "test_fraction",
    lower = 0,
    upper = 1,
    strict = TRUE
  )
  units <- sort(unique(groups), method = "radix")
  if (length(units) < 2L) {
    stop("At least two independent units are required.", call. = FALSE)
  }
  if (is.null(strata)) {
    n <- max(1L, min(length(units) - 1L, round(fraction * length(units))))
    return(groups %in% units[sample.int(length(units), n)])
  }
  if (anyNA(strata)) {
    stop("Missing stratification labels.", call. = FALSE)
  }
  if (length(units) != length(groups)) {
    sizes <- as.matrix(table(
      factor(groups, levels = units),
      as.character(strata)
    ))
    target <- colSums(sizes) * fraction
    remaining <- seq_along(units)
    chosen <- integer()
    observed <- numeric(length(target))
    loss <- function(observed) sum((observed - target)^2 / pmax(target, 1))
    while (length(remaining) > 1L) {
      costs <- vapply(
        remaining,
        function(i) loss(observed + sizes[i, ]),
        numeric(1)
      )
      if (length(chosen) && min(costs) >= loss(observed)) {
        break
      }
      best <- remaining[costs == min(costs)]
      next_unit <- best[sample.int(length(best), 1L)]
      observed <- observed + sizes[next_unit, ]
      chosen <- c(chosen, next_unit)
      remaining <- setdiff(remaining, next_unit)
    }
    return(groups %in% units[chosen])
  }
  held <- logical(length(groups))
  for (j in split(seq_along(groups), strata, drop = TRUE)) {
    if (length(j) == 1L) {
      next
    }
    n <- min(length(j) - 1L, max(1L, round(fraction * length(j))))
    held[j[sample.int(length(j), n)]] <- TRUE
  }
  held
}

benchmark_reference_splits <- function(table, object, spec, refs, complete) {
  parts <- benchmark_split_rows(table)
  rows <- lapply(parts, function(idx) {
    part <- table[idx, , drop = FALSE]
    if (complete) {
      is_ref <- part$unit_id %in% refs
      if (any(!part$role[is_ref] %in% c("train", "excluded"))) {
        stop("Do not score fixed reference cells.", call. = FALSE)
      }
      if (is.null(part$development)) {
        part$development <- FALSE
      }
      if (
        !is.logical(part$development) ||
          anyNA(part$development) ||
          any(
            part$development & (is_ref | part$role %in% c("test", "validation"))
          )
      ) {
        stop("Invalid CNV training pool.", call. = FALSE)
      }
      part$development <- part$development | (!is_ref & part$role == "train")
      part$role[!is_ref & part$role == "train"] <- "excluded"
    } else {
      reference_groups <- benchmark_split_groups(object, spec, refs)
      if (
        !is.null(spec$assignments) &&
          is.null(spec$group.by) &&
          !all(part$group == part$unit_id)
      ) {
        stop(
          "Supply group.by for all CNV units including fixed references.",
          call. = FALSE
        )
      }
      held <- part$group[part$role %in% c("test", "validation")]
      baseline <- data.frame(
        unit_id = refs,
        role = ifelse(reference_groups %in% held, "excluded", "train"),
        group = unname(reference_groups),
        replicate_id = part$replicate_id[1],
        fold = part$fold[1],
        fold_seed = part$fold_seed[1],
        development = FALSE
      )
      part$development <- part$role == "train"
      part$role[part$development] <- "excluded"
      part <- rbind(part, baseline)
    }
    if (!any(part$role == "train")) {
      stop("No independent training reference cells remain.", call. = FALSE)
    }
    part[order(part$unit_id, method = "radix"), , drop = FALSE]
  })
  do.call(rbind, rows)
}

benchmark_make_splits <- function(
  object,
  task,
  args,
  split,
  seed = 1L,
  pool = NULL
) {
  spec <- benchmark_split_options(split)
  strategy <- spec$strategy
  if (!is.null(spec$regulators) && task != "grn") {
    stop("Regulators are specific to GRN splits.", call. = FALSE)
  }
  if (strategy == "held_out_modality" && task != "multiome") {
    stop("Held-out modalities require paired multiome data.", call. = FALSE)
  }
  if (
    strategy == "spatial_block" &&
      !task %in% c("spatial_domain", "deconvolution", "annotation", "ccc")
  ) {
    stop("Spatial blocks require spatial measurements.", call. = FALSE)
  }
  if (task == "grn" && !strategy %in% c("held_out_tf", "custom")) {
    stop("For GRN validation, hold out regulators.", call. = FALSE)
  }
  ids <- benchmark_split_units(object, task, args, spec)
  if (!is.null(pool)) {
    if (anyDuplicated(pool) || length(pool) < 2L || !all(pool %in% ids)) {
      stop("Invalid training pool.", call. = FALSE)
    }
    ids <- ids[ids %in% pool]
  }
  refs <- args$.fixed_reference
  full <- length(refs) > 0L &&
    !is.null(spec$assignments) &&
    any(refs %in% spec$assignments$unit_id)
  if (full) {
    ids <- sort(c(ids, refs), method = "radix")
  }
  geometry <- if (
    !is.null(spec$buffer) ||
      (strategy == "spatial_block" && is.null(spec$group.by))
  ) {
    benchmark_split_geometry(object, args, spec, ids)
  }
  groups <- benchmark_split_groups(object, spec, ids, geometry)
  seed <- seed %||% 1L
  benchmark_assert_number(
    seed,
    "seed",
    integer = TRUE,
    lower = 0,
    upper = .Machine$integer.max
  )
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  if (strategy == "custom") {
    result <- benchmark_manual_splits(spec, ids, groups, seed)
  } else {
    repeats <- spec$repeats %||% if (strategy == "repeated_kfold") 3L else 1L
    benchmark_assert_number(
      repeats,
      "repeats",
      integer = TRUE,
      lower = 1,
      upper = .Machine$integer.max
    )
    by_group <- startsWith(strategy, "leave_one_") ||
      (strategy == "spatial_block" && is.null(spec$k))
    holdout <- strategy %in%
      c("random", "stratified") ||
      (strategy == "held_out_modality" && is.null(spec$k))
    if (!is.null(spec$k) && (by_group || holdout)) {
      stop("This split strategy determines its own fold count.", call. = FALSE)
    }
    if (by_group && repeats != 1L) {
      stop(
        "Leave-one-group-out splits have no random repetitions.",
        call. = FALSE
      )
    }
    if (!holdout && !is.null(spec$test_fraction)) {
      stop("test_fraction applies to holdout splits.", call. = FALSE)
    }
    fraction <- spec$test_fraction %||% .2
    if (holdout) {
      benchmark_assert_number(
        fraction,
        "test_fraction",
        lower = 0,
        upper = 1,
        strict = TRUE
      )
      if (fraction >= 1) stop("test_fraction must be below one.", call. = FALSE)
    }
    strata <- spec$strata
    if (strategy == "stratified" && is.null(strata)) {
      strata <- benchmark_split_labels(object, task, args)
      if (is.null(strata)) stop("Define strata for this task.", call. = FALSE)
    }
    if (!is.null(strata)) {
      strata <- benchmark_unit_vector(strata, ids, "strata", object)
    }
    unique_groups <- sort(unique(groups), method = "radix")
    if (length(unique_groups) < 2L) {
      stop("At least two independent units are required.", call. = FALSE)
    }
    k <- if (by_group) {
      length(unique_groups)
    } else if (holdout) {
      1L
    } else {
      spec$k %||% min(5L, length(unique_groups))
    }
    benchmark_assert_number(
      k,
      "k",
      integer = TRUE,
      lower = if (holdout) 1 else 2,
      upper = length(unique_groups)
    )
    if (as.double(k) * repeats * length(ids) > .Machine$integer.max) {
      stop("Split table is too large.", call. = FALSE)
    }
    partitions <- vector("list", k * repeats)
    for (i in seq_len(repeats)) {
      membership <- if (by_group) {
        match(groups, unique_groups)
      } else if (holdout) {
        as.integer(benchmark_holdout(groups, strata, fraction))
      } else {
        benchmark_balanced_folds(groups, strata, k)
      }
      for (j in seq_len(k)) {
        index <- (i - 1L) * k + j
        role <- stats::setNames(ifelse(membership == j, "test", "train"), ids)
        role <- benchmark_buffer_roles(role, geometry, spec$buffer)
        part <- data.frame(
          unit_id = ids,
          role = unname(role),
          group = unname(groups),
          replicate_id = i,
          fold = j,
          fold_seed = benchmark_seed_offset(seed, index - 1L),
          stringsAsFactors = FALSE
        )
        benchmark_check_assignment(part, ids, groups)
        partitions[[index]] <- part
      }
    }
    result <- do.call(rbind, partitions)
  }
  if (length(refs)) {
    result <- benchmark_reference_splits(result, object, spec, refs, full)
  }
  for (field in c("fold", "replicate_id")) {
    selected <- spec[[field]]
    if (is.null(selected)) {
      next
    }
    if (
      !(is.numeric(selected) || is.character(selected)) ||
        !is.null(dim(selected)) ||
        !length(selected) ||
        anyNA(selected) ||
        anyDuplicated(selected) ||
        !all(selected %in% result[[field]])
    ) {
      stop(
        "Unknown requested ",
        field,
        " or duplicate identifiers.",
        call. = FALSE
      )
    }
    result <- result[result[[field]] %in% selected, , drop = FALSE]
  }
  if (
    !is.null(spec$fold) &&
      !is.null(spec$replicate_id) &&
      nrow(unique(result[c("fold", "replicate_id")])) !=
        length(spec$fold) * as.double(length(spec$replicate_id))
  ) {
    stop(
      "The requested fold and replicate_id combinations are incomplete.",
      call. = FALSE
    )
  }
  rownames(result) <- NULL
  result
}

benchmark_split_rows <- function(assignments) {
  escape <- function(v) {
    keys <- unique(as.character(v))
    utils::URLencode(keys, reserved = TRUE, repeated = TRUE)[match(
      as.character(v),
      keys
    )]
  }
  id <- paste(
    escape(assignments$replicate_id),
    escape(assignments$fold),
    sep = "/"
  )
  split(seq_len(nrow(assignments)), factor(id, levels = unique(id)))
}
