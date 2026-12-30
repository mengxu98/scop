benchmark_simulate_mixtures <- function(
  object,
  group.by,
  assay = NULL,
  layer = "counts",
  n_samples = 30L,
  cells_per_sample = 100L,
  proportions = NULL,
  alpha = 1,
  reference_size = NULL,
  reference_cells = NULL,
  missing_types = character(),
  depth = NULL,
  spatial = FALSE,
  regions = NULL,
  seed = 1L
) {
  if (!inherits(object, "Seurat")) {
    stop("Mixtures require a single-cell Seurat object.", call. = FALSE)
  }
  benchmark_assert_number(
    seed,
    "seed",
    lower = 0,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  benchmark_assert_number(n_samples, "n_samples", lower = 1, integer = TRUE)
  benchmark_assert_number(
    cells_per_sample,
    "cells_per_sample",
    lower = 1,
    integer = TRUE
  )
  validate_scalar_flag(spatial, "spatial")
  if (!is.null(reference_size)) {
    benchmark_assert_number(
      reference_size,
      "reference_size",
      lower = 1,
      integer = TRUE
    )
  }
  if (!is.null(reference_size) && !is.null(reference_cells)) {
    stop(
      "Specify either reference cells or a reference size per type.",
      call. = FALSE
    )
  }
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  counts <- GetAssayData5(
    object = object,
    assay = assay %||% SeuratObject::DefaultAssay(object),
    layer = layer
  )
  counts <- benchmark_numeric_matrix(counts, "single-cell counts", TRUE)
  if (matrix_value_issue(counts, 0) != 0L) {
    stop(
      "Use a non-negative integer count layer for mixture simulation.",
      call. = FALSE
    )
  }
  ids <- sort(colnames(counts)[disk_col_sums(counts) > 0], method = "radix")
  labels <- benchmark_unit_vector(group.by, ids, "cell types", object)
  groups <- split(ids, as.character(labels))
  types <- sort(names(groups), method = "radix")
  if (length(types) < 2L) {
    stop("Provide at least two cell types.", call. = FALSE)
  }
  if (
    !all(missing_types %in% types) || !length(setdiff(types, missing_types))
  ) {
    stop("Invalid missing reference types.", call. = FALSE)
  }
  if (
    !is.null(reference_cells) &&
      (anyDuplicated(reference_cells) ||
        !all(reference_cells %in% ids) ||
        any(labels[reference_cells] %in% missing_types))
  ) {
    stop("Invalid reference cell identifiers.", call. = FALSE)
  }
  ref <- unlist(
    lapply(setdiff(types, missing_types), function(type) {
      members <- groups[[type]]
      if (is.null(reference_cells)) {
        n <- reference_size %||% floor(length(members) / 2)
        if (!n || n >= length(members)) {
          stop(
            "Insufficient independent mixture and reference cells for ",
            type,
            ".",
            call. = FALSE
          )
        }
        members[sample.int(length(members), n)]
      } else {
        selected <- intersect(members, reference_cells)
        if (!length(selected) || length(selected) == length(members)) {
          stop(
            "Each modeled type needs disjoint reference and source cells.",
            call. = FALSE
          )
        }
        selected
      }
    }),
    use.names = FALSE
  )
  pool <- lapply(groups[types], setdiff, ref)
  samples <- paste0(if (spatial) "spot" else "bulk", seq_len(n_samples))
  if (!is.null(names(depth))) {
    depth <- benchmark_unit_vector(depth, samples, "depth")
  }
  if (!is.null(names(regions))) {
    regions <- benchmark_unit_vector(regions, samples, "regions")
  }
  width <- ceiling(sqrt(n_samples))
  coordinates <- data.frame(
    x = (seq_len(n_samples) - 1L) %% width,
    y = (seq_len(n_samples) - 1L) %/% width,
    row.names = samples
  )
  if (!is.null(regions)) {
    if (
      !spatial ||
        length(regions) != n_samples ||
        anyNA(regions) ||
        any(!nzchar(regions))
    ) {
      stop("Supply one region per simulated spatial spot.", call. = FALSE)
    }
    coordinates$region <- as.character(regions)
  } else if (spatial) {
    coordinates$region <- ifelse(coordinates$x < width / 2, "left", "right")
  }
  if (!is.null(proportions)) {
    if (is.numeric(proportions) && is.null(dim(proportions))) {
      proportions <- matrix(
        proportions,
        1,
        dimnames = list(NULL, names(proportions))
      )
    }
    proportions <- as.matrix(proportions)
    if (
      !is.numeric(proportions) ||
        any(!is.finite(proportions)) ||
        any(proportions < 0) ||
        anyDuplicated(colnames(proportions)) ||
        !setequal(colnames(proportions), types) ||
        any(abs(rowSums(proportions) - 1) > 1e-8)
    ) {
      stop(
        "Provide named non-negative mixture proportions summing to one across all source types.",
        call. = FALSE
      )
    }
    keys <- rownames(proportions)
    if (
      !is.null(keys) &&
        (anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))
    ) {
      stop(
        "Mixture profiles require unique, non-empty row names.",
        call. = FALSE
      )
    }
    idx <- if (nrow(proportions) == 1L) {
      rep(1L, n_samples)
    } else if (spatial && all(coordinates$region %in% rownames(proportions))) {
      match(coordinates$region, rownames(proportions))
    } else if (nrow(proportions) == n_samples) {
      if (!is.null(keys) && !setequal(samples, keys)) {
        stop(
          "Named mixture profiles must match samples or regions.",
          call. = FALSE
        )
      }
      if (!is.null(keys)) match(samples, keys) else seq_len(n_samples)
    } else {
      stop(
        "Use one, per-sample or per-region mixture proportions.",
        call. = FALSE
      )
    }
    target <- proportions[idx, types, drop = FALSE]
    mode <- "fixed"
  } else {
    if (
      !is.numeric(alpha) ||
        !length(alpha) ||
        any(!is.finite(alpha)) ||
        any(alpha <= 0)
    ) {
      stop("Dirichlet concentrations must be positive.", call. = FALSE)
    }
    if (
      length(alpha) > 1L &&
        (!setequal(names(alpha), types) || anyDuplicated(names(alpha)))
    ) {
      stop("Name one concentration per source type.", call. = FALSE)
    }
    alpha <- if (length(alpha) == 1L) {
      rep(alpha, length(types))
    } else {
      alpha[types]
    }
    target <- matrix(
      stats::rgamma(n_samples * length(types), shape = alpha),
      nrow = n_samples,
      byrow = TRUE
    )
    if (spatial) {
      region <- match(coordinates$region, unique(coordinates$region))
      idx <- cbind(seq_len(n_samples), (region - 1L) %% length(types) + 1L)
      target[idx] <- target[idx] + sum(alpha)
    }
    if (any(rowSums(target) == 0)) {
      stop("Concentrations are too small for finite mixtures.", call. = FALSE)
    }
    target <- target / rowSums(target)
    mode <- if (spatial) "regional_dirichlet" else "dirichlet"
  }
  dimnames(target) <- list(samples, types)
  numbers <- t(vapply(
    seq_len(n_samples),
    function(i) {
      expected <- target[i, ] * cells_per_sample
      n <- floor(expected)
      extra <- cells_per_sample - sum(n)
      if (extra > 0L) {
        use <- order(-(expected - n), types, method = "radix")[seq_len(extra)]
        n[use] <- n[use] + 1L
      }
      n
    },
    numeric(length(types))
  ))
  dimnames(numbers) <- dimnames(target)
  sampled <- unlist(
    lapply(seq_len(n_samples), function(i) {
      unlist(
        lapply(seq_along(pool), function(j) {
          members <- pool[[j]]
          members[sample.int(length(members), numbers[i, j], replace = TRUE)]
        }),
        use.names = FALSE
      )
    }),
    use.names = FALSE
  )
  allocations <- Matrix::sparseMatrix(
    i = match(sampled, colnames(counts)),
    j = rep(seq_len(n_samples), each = cells_per_sample),
    x = 1,
    dims = c(ncol(counts), n_samples),
    dimnames = list(colnames(counts), samples)
  )
  mixtures <- if (is_disk_matrix(counts)) {
    draws <- factor(rep(samples, each = cells_per_sample), levels = samples)
    disk_sparse_group_sums(counts[, sampled, drop = FALSE], draws)
  } else {
    counts %*% allocations
  }
  if (!is.null(depth)) {
    if (
      !is.numeric(depth) ||
        !length(depth) ||
        !length(depth) %in% c(1L, n_samples) ||
        any(!is.finite(depth)) ||
        any(depth < 1 | depth > .Machine$integer.max | depth != floor(depth))
    ) {
      stop("Supply a positive integer depth per sample.", call. = FALSE)
    }
    depth <- rep_len(depth, n_samples)
    sampled_counts <- vapply(
      seq_len(n_samples),
      function(i) {
        as.numeric(stats::rmultinom(1L, depth[i], as.numeric(mixtures[, i])))
      },
      numeric(nrow(counts))
    )
    dim(sampled_counts) <- dim(mixtures)
    dimnames(sampled_counts) <- dimnames(mixtures)
    mixtures <- Matrix::Matrix(sampled_counts, sparse = TRUE)
  }
  output <- if (spatial) {
    SeuratObject::CreateSeuratObject(
      counts = mixtures,
      assay = "Spatial",
      meta.data = coordinates[, c("x", "y"), drop = FALSE]
    )
  } else {
    SummarizedExperiment::SummarizedExperiment(assays = list(counts = mixtures))
  }
  key <- if (length(group.by) == 1L && is.null(names(group.by))) {
    group.by
  } else {
    "cell_type"
  }
  reference <- SeuratObject::CreateSeuratObject(
    counts = counts[, ref, drop = FALSE],
    assay = assay %||% SeuratObject::DefaultAssay(object)
  )
  reference[[key]] <- labels[colnames(reference)]
  list(
    object = output,
    reference = reference,
    reference_label = key,
    reference_labels = labels[ref],
    gold_standard = numbers / cells_per_sample,
    target = target,
    source_cells = unique(sampled),
    reference_cells = ref,
    allocation = allocations[unique(sampled), , drop = FALSE],
    coordinates = if (spatial) coordinates,
    parameters = list(
      seed = seed,
      mode = mode,
      alpha = if (mode != "fixed") alpha,
      n_samples = n_samples,
      cells_per_sample = cells_per_sample,
      replacement = TRUE,
      reference_size = reference_size,
      missing_types = missing_types,
      depth = Matrix::colSums(mixtures),
      truth = "realized_cell_fractions",
      rounding = "largest_remainders"
    )
  )
}
