benchmark_cross_dataset <- function(objects, labels) {
  if (
    !is.list(objects) ||
      length(objects) < 2L ||
      is.null(names(objects)) ||
      anyDuplicated(names(objects)) ||
      anyNA(names(objects)) ||
      any(!nzchar(trimws(names(objects)))) ||
      !all(vapply(objects, inherits, logical(1), "Seurat"))
  ) {
    stop("Use named Seurat datasets.", call. = FALSE)
  }
  validate_scalar_string(labels, "gold_standard")
  objects <- objects[order(names(objects), method = "radix")]
  counts <- lapply(objects, function(x) {
    GetAssayData5(x, assay = SeuratObject::DefaultAssay(x), layer = "counts")
  })
  features <- Reduce(intersect, lapply(counts, rownames))
  if (!length(features)) {
    stop("Datasets have no measured features in common.", call. = FALSE)
  }
  for (i in seq_along(counts)) {
    for (j in seq_len(i - 1L)) {
      overlap <- intersect(colnames(counts[[i]]), colnames(counts[[j]]))
      if (!length(overlap)) {
        next
      }
      left <- counts[[i]][features, overlap, drop = FALSE]
      right <- counts[[j]][features, overlap, drop = FALSE]
      duplicated_cells <- if (is_disk_matrix(left) || is_disk_matrix(right)) {
        any(vapply(
          disk_column_chunks(left),
          function(cols) {
            delta <- disk_ensure_dgc(left, cells = cols) -
              disk_ensure_dgc(right, cells = cols)
            any(Matrix::colSums(abs(delta)) == 0)
          },
          logical(1L)
        ))
      } else {
        any(Matrix::colSums(abs(left - right)) == 0)
      }
      if (duplicated_cells) {
        stop(
          "Duplicated cell identities and measurements across datasets.",
          call. = FALSE
        )
      }
    }
  }
  cells <- lapply(seq_along(objects), function(i) {
    m <- counts[[i]][features, , drop = FALSE]
    if (!setequal(colnames(m), colnames(objects[[i]]))) {
      stop("Incomplete expression layer.", call. = FALSE)
    }
    colnames(m) <- paste0("d", i, "-", colnames(m))
    m
  })
  fields <- Reduce(intersect, lapply(objects, function(x) names(x[[]])))
  if (!labels %in% fields || labels == "dataset") {
    stop("Choose a shared cell label column other than dataset.", call. = FALSE)
  }
  meta <- do.call(
    rbind,
    lapply(seq_along(objects), function(i) {
      v <- objects[[i]][[]][colnames(counts[[i]]), fields, drop = FALSE]
      rownames(v) <- colnames(cells[[i]])
      v$dataset <- names(objects)[i]
      v
    })
  )
  m <- if (any(vapply(cells, is_disk_matrix, logical(1L)))) {
    disk_merge_layers(cells)
  } else {
    do.call(cbind, cells)
  }
  if (any(disk_col_sums(m) <= 0)) {
    stop(
      "Cells without expression on shared features cannot be compared.",
      call. = FALSE
    )
  }
  x <- SeuratObject::CreateSeuratObject(
    m,
    meta.data = meta,
    project = "CrossDataset"
  )
  SeuratObject::LayerData(x, layer = "data") <- if (is_disk_matrix(m)) {
    thismatrix::normalize_disk_matrix(m)
  } else {
    Seurat::NormalizeData(m, verbose = FALSE)
  }
  x
}

benchmark_resampling_problem <- function(
  object,
  task,
  methods,
  args,
  split,
  seed
) {
  spec <- benchmark_split_options(split)
  explicit_scenario <- args$scenario
  if (any(c('.fixed_reference', '.method_defaults') %in% names(args))) {
    stop('Reserved dataset arguments.', call. = FALSE)
  }
  requested <- methods
  data <- NULL
  defaults <- NULL
  source <- NULL
  if (inherits(object, "benchmark_data")) {
    data <- object
    if (
      data$task == "annotation" &&
        any(
          c(
            "reference",
            "reference_label",
            "gold_standard",
            "allow_overlap"
          ) %in%
            names(args)
        )
    ) {
      stop(
        "Prepared resampling uses only the fixed training reference and labels.",
        call. = FALSE
      )
    }
    input <- benchmark_unpack_data(data, task, methods, args)
    task <- input$task
    methods <- input$methods
    args <- input$arguments
    defaults <- args$.method_defaults
    args$.method_defaults <- NULL
    seed <- seed %||% data$metadata$seed
    source <- input$evidence$metadata
    source$public_comparison <- FALSE
    if (task == "annotation") {
      object <- args[["reference"]]
      if (is.null(object) || !inherits(object, "Seurat")) {
        stop("No independent training pool to resample.", call. = FALSE)
      }
      y <- resolve_reference_labels(object, args$reference_label)
      args$gold_standard <- stats::setNames(as.character(y), colnames(object))
      args[c("reference", "reference_label")] <- NULL
      source$resampling_scope <- "training_reference_only"
    } else {
      object <- data$object
      if (task == "cnv") {
        args$.fixed_reference <- data$split$unit_id[data$split$role == "train"]
      }
      if (
        task == "multiome" &&
          (spec$strategy == "held_out_modality" ||
            (!is.null(args$direction) && spec$strategy == "custom")) &&
          is.null(args$gold_standard) &&
          identical(data$arguments$scenario, "matching")
      ) {
        args$scenario <- explicit_scenario %||% "prediction"
        methods <- requested
      }
      source$resampling_scope <- "analysis_units"
    }
  }
  if (is.null(task)) {
    stop("Choose a task to resample.", call. = FALSE)
  }
  validate_scalar_string(task, "task")
  task <- benchmark_normalize_task(task)
  if (
    !inherits(object, "Seurat") && !methods::is(object, "SummarizedExperiment")
  ) {
    if (task != "annotation") {
      stop(
        "Use a Seurat or SummarizedExperiment object for resampling.",
        call. = FALSE
      )
    }
    object <- benchmark_cross_dataset(object, args$gold_standard)
  }
  if (
    task == "annotation" &&
      (!is.null(args[["reference"]]) || !is.null(args$reference_label))
  ) {
    stop(
      "Use one annotated pool for resampling. Each training fold supplies its own reference.",
      call. = FALSE
    )
  }
  if (
    !is.null(methods) &&
      (!is.character(methods) ||
        !length(methods) ||
        anyNA(methods) ||
        any(!nzchar(trimws(methods))))
  ) {
    stop("Specify one or more methods.", call. = FALSE)
  }
  if (task == "annotation" && is.null(methods)) {
    methods <- c("SingleR", "SciBet", "KNNPredict")
  }
  if (
    task == "multiome" &&
      (spec$strategy == "held_out_modality" || !is.null(args$direction))
  ) {
    if (
      !is.null(args$scenario) &&
        benchmark_multiome_scenario(args$scenario) != "prediction"
    ) {
      stop("Held-out modalities require prediction.", call. = FALSE)
    }
    args$scenario <- "prediction"
    methods <- methods %||% c("Mean", "KNN")
  }
  if (
    !task %in% c("ccc", "metabolism", "multiome", "cnv") &&
      !is.null(args$group.by)
  ) {
    if (!is.null(spec$group.by) && !identical(spec$group.by, args$group.by)) {
      stop("Conflicting grouping columns.", call. = FALSE)
    }
    if (!is.null(spec$block_size)) {
      stop(
        "Use either predefined spatial groups or coordinate blocks.",
        call. = FALSE
      )
    }
    spec$group.by <- args$group.by
    args$group.by <- NULL
  }
  if (task == "metabolism") {
    groups <- list()
    for (cfg in c(defaults, args$method_params)) {
      if (!is.list(cfg)) {
        stop("Supply a method parameter list.", call. = FALSE)
      }
      if (any(c("sample_map", "strata") %in% names(cfg))) {
        stop(
          "Set sample_map and strata for the whole benchmark.",
          call. = FALSE
        )
      }
      if ("group.by" %in% names(cfg)) {
        validate_scalar_string(cfg[["group.by"]], "group.by")
        groups <- c(groups, list(cfg[["group.by"]]))
      }
    }
    if (length(groups)) {
      groups <- unique(c(unlist(groups, use.names = FALSE), args[["group.by"]]))
      if (length(groups) != 1L) {
        stop("All methods must use the same grouping column.", call. = FALSE)
      }
      args$group.by <- groups[[1L]]
    }
    if (!is.null(args$group.by) && !is.null(args$sample_map)) {
      stop("Choose group.by or sample_map.", call. = FALSE)
    }
    if (is.null(spec$group.by) && !startsWith(spec$strategy, "leave_one_")) {
      spec$group.by <- args$group.by %||% args$sample_map
    }
  }
  if (task == "multiome" && is.null(spec$group.by) && !is.null(args$split.by)) {
    spec$group.by <- args$split.by
  }
  if (!is.null(data)) {
    ids <- data$samples$unit_id
    for (key in c("group.by", "strata")) {
      field <- spec[[key]]
      if (
        is.character(field) &&
          length(field) == 1L &&
          is.null(names(field)) &&
          field %in% names(data$samples)
      ) {
        spec[[key]] <- stats::setNames(data$samples[[field]], ids)
      }
    }
    if (startsWith(spec$strategy, "leave_one_") && is.null(spec$group.by)) {
      type <- sub("^leave_one_(.*)_out$", "\\1", spec$strategy)
      for (field in intersect(
        c(type, paste0(type, "_id")),
        names(data$samples)
      )) {
        if (all(!is.na(data$samples[[field]]))) {
          spec$group.by <- stats::setNames(data$samples[[field]], ids)
          break
        }
      }
    }
  }
  list(
    object = object,
    task = task,
    methods = methods,
    args = args,
    spec = spec,
    seed = seed %||% 1L,
    source = source,
    samples = data$samples,
    defaults = defaults,
    observations = benchmark_observation_hash(object),
    dataset = spec$dataset %||% source$dataset_id %||% "Dataset_1"
  )
}

benchmark_split_object <- function(object, ids) {
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% colnames(object))) {
    stop("Invalid analysis units.", call. = FALSE)
  }
  if (methods::is(object, "SummarizedExperiment")) {
    return(object[, ids, drop = FALSE])
  }
  paired <- SeuratObject::Misc(object, "scop_multiome_input")
  if (!is.null(paired)) {
    reason <- assay_receipt_problem(
      object,
      paired$peak_assay,
      "PairedInput",
      paired
    )
    if (nzchar(reason)) stop(reason, call. = FALSE)
  }
  x <- object[, ids]
  if (!is.null(paired)) {
    if (!all(ids %in% paired$cells)) {
      stop("Unpaired resampling units.", call. = FALSE)
    }
    paired$cells <- colnames(x[[paired$peak_assay]])
    SeuratObject::Misc(x, "scop_multiome_input") <- paired
  }
  owned <- unlist(
    lapply(object@tools, function(t) {
      if (is.list(t) && identical(t[["task"]], "annotation")) {
        c(t$outputs$label, t$outputs$score, t$provenance$owned_columns)
      }
    }),
    use.names = FALSE
  )
  if (length(owned)) {
    x@meta.data <- x@meta.data[, setdiff(names(x[[]]), owned), drop = FALSE]
  }
  x@tools <- x@commands <- x@graphs <- x@neighbors <- x@reductions <- list()
  SeuratObject::Idents(x) <- rep("unlabeled", ncol(x))
  for (assay in SeuratObject::Assays(x)) {
    layer <- x[[assay]]
    if (inherits(layer, "StdAssay")) {
      columns <- variable_feature_columns(layer[[]])
      if (!length(columns)) {
        next
      }
      for (column in columns) {
        layer[[column]] <- NULL
      }
    } else {
      if (!length(SeuratObject::VariableFeatures(layer))) {
        next
      }
      SeuratObject::VariableFeatures(layer) <- character()
    }
    x[[assay]] <- layer
  }
  x
}

benchmark_slice_edges <- function(edges, regulators) {
  if (is.null(edges)) {
    return(NULL)
  }
  if (!is.data.frame(edges)) {
    stop("Use a regulator-target table for evaluation evidence.", call. = FALSE)
  }
  from <- as.character(edges[[benchmark_grn_extract_columns(edges)$source]])
  edges[from %in% regulators, , drop = FALSE]
}

benchmark_fold_network <- function(args, held, train) {
  if (isFALSE(args$directed)) {
    stop("Use directed edges for held-out regulators.", call. = FALSE)
  }
  args$gold_standard <- benchmark_slice_edges(args$gold_standard, held)
  candidates <- args$candidate_edges
  if (is.data.frame(candidates)) {
    args$candidate_edges <- benchmark_slice_edges(candidates, held)
  } else {
    from <- candidates$regulators %||% candidates$genes
    targets <- candidates$targets %||% candidates$genes
    args$candidate_edges <- list(
      regulators = intersect(from, held),
      targets = targets
    )
  }
  args$negative_edges <- benchmark_slice_edges(args$negative_edges, held)
  args$binding <- benchmark_slice_edges(args$binding, held)
  if (nrow(benchmark_slice_edges(args$prior_edges, held) %||% data.frame())) {
    stop("Held-out regulators overlap declared prior edges.", call. = FALSE)
  }
  if (!is.null(args$perturbation)) {
    args$perturbation <- benchmark_slice_edges(args$perturbation, held)
    args$holdout_regulators <- held
  }
  args
}

benchmark_fold_evidence <- function(args, task, object, held) {
  truth <- args$gold_standard
  if (task == "deconvolution") {
    if (!is.character(truth)) {
      if (!all(held %in% rownames(truth))) {
        stop("Missing held-out mixtures.", call. = FALSE)
      }
      args$gold_standard <- truth[held, , drop = FALSE]
    }
  } else if (task == "metabolism") {
    ids <- held
    if (!is.null(args$group.by)) {
      ids <- unique(as.character(benchmark_unit_vector(
        args$group.by,
        held,
        "group.by",
        object
      )))
    } else if (!is.null(args$sample_map)) {
      args$sample_map <- benchmark_unit_vector(
        args$sample_map,
        held,
        "sample_map",
        object
      )
      ids <- unique(as.character(args$sample_map))
    }
    if (!is.null(args$strata)) {
      args$strata <- benchmark_unit_vector(args$strata, ids, "strata", object)
    }
    aligned <- function(mat, units) {
      if (is.null(mat)) {
        return(NULL)
      }
      if (!all(units %in% colnames(mat))) {
        stop("Missing held-out profiles.", call. = FALSE)
      }
      mat[, units, drop = FALSE]
    }
    delta <- ids
    for (field in c("contrasts", "replicate_pairs")) {
      pairs <- args[[field]]
      if (!is.null(pairs)) {
        keys <- if (field == "contrasts") {
          c("case", "control")
        } else {
          c("first", "second")
        }
        if (!is.data.frame(pairs) || !all(keys %in% names(pairs))) {
          stop("Invalid sample pair table.", call. = FALSE)
        }
        pairs <- pairs[keys]
        keep <- pairs[[1L]] %in% ids & pairs[[2L]] %in% ids
        args[[field]] <- if (any(keep)) pairs[keep, , drop = FALSE]
        if (field == "contrasts") {
          delta <- if (any(keep)) {
            paste(pairs[[1L]][keep], pairs[[2L]][keep], sep = " vs ")
          } else {
            character()
          }
        }
      }
    }
    args$changed <- if (length(delta)) aligned(args$changed, delta)
    if (is.list(truth) && !is.data.frame(truth)) {
      for (nm in intersect(
        names(truth),
        c("activity", "scores", "flux", "balance")
      )) {
        truth[[nm]] <- aligned(truth[[nm]], ids)
      }
      truth$changed <- if (length(delta)) aligned(truth$changed, delta)
      args$gold_standard <- truth
    } else {
      args$gold_standard <- aligned(truth, ids)
    }
  } else if (task == "atac" && !is.null(truth)) {
    if (is.atomic(truth) && is.null(dim(truth)) && !is.null(names(truth))) {
      args$gold_standard <- truth[held]
    }
    if (!is.null(dim(truth)) && all(held %in% colnames(truth))) {
      args$gold_standard <- truth[, held, drop = FALSE]
    }
  } else if (
    task == "multiome" &&
      !is.null(truth) &&
      is.atomic(truth) &&
      !is.null(names(truth))
  ) {
    args$gold_standard <- truth[held]
  }
  if (
    task %in% c("atac", "multiome", "integration") && !is.null(args$original)
  ) {
    if (!all(held %in% rownames(args$original))) {
      stop("Missing original profiles for held-out units.", call. = FALSE)
    }
    args$original <- args$original[held, , drop = FALSE]
  }
  args
}

benchmark_fold_input <- function(problem, part) {
  task <- problem$task
  object <- problem$object
  args <- problem$args
  train <- as.character(part$unit_id[part$role == "train"])
  held <- as.character(part$unit_id[part$role == "test"])
  if (task == "metabolism") {
    for (cfg in args$method_params) {
      if (
        "group.by" %in%
          names(cfg) &&
          !identical(cfg[["group.by"]], args[["group.by"]])
      ) {
        stop("All methods must use the same grouping column.", call. = FALSE)
      }
    }
  }
  if (
    task == "metabolism" &&
      (!is.null(args$group.by) || !is.null(args$sample_map))
  ) {
    units <- benchmark_unit_vector(
      args$group.by %||% args$sample_map,
      part$unit_id,
      "sample",
      object
    )
    benchmark_check_assignment(part, part$unit_id, units)
  }
  scope <- "refit_on_held_out_units"
  training_classes <- test_classes <- NULL
  if (task == "grn") {
    args <- benchmark_fold_network(args, held, train)
    x <- object
    scope <- "held_out_regulator_evidence"
  } else if (
    task == "multiome" &&
      benchmark_multiome_scenario(
        args$scenario %||% problem$methods[[1L]] %||% "joint"
      ) ==
        "prediction"
  ) {
    if (any(c("train_cells", "test_cells", "test_groups") %in% names(args))) {
      stop("Choose one source for modality splits.", call. = FALSE)
    }
    if (is.null(args$direction)) {
      stop("Specify direction as atac_to_rna or rna_to_atac.", call. = FALSE)
    }
    args$train_cells <- train
    args$test_cells <- held
    x <- benchmark_split_object(object, c(train, held))
    if (!is.null(args$gold_standard)) {
      target <- if (is.list(args$gold_standard)) {
        args$gold_standard[[
          if (args$direction == "rna_to_atac") "atac" else "rna"
        ]]
      } else {
        args$gold_standard
      }
      if (!all(held %in% colnames(target))) {
        stop("Missing target modality for held-out cells.", call. = FALSE)
      }
      args$gold_standard <- target[, held, drop = FALSE]
    }
    scope <- "paired_modality_prediction"
  } else if (task == "cnv") {
    refs <- cnv_reference_cells(
      object,
      "ReferenceState",
      args[["reference.by"]],
      args[["reference"]]
    )
    selected <- intersect(train, refs)
    args$.fixed_reference <- NULL
    if (length(refs) && !length(selected)) {
      stop("Training fold has no CNV reference cells.", call. = FALSE)
    }
    x <- benchmark_split_object(object, c(selected, held))
    if (length(selected)) {
      x$benchmark_reference <- ifelse(
        colnames(x) %in% selected,
        "baseline",
        "query"
      )
      args$reference.by <- "benchmark_reference"
      args$reference <- "baseline"
      scope <- "training_reference_only"
    }
    truth <- benchmark_cnv_truth(
      args$gold_standard,
      object,
      args$genome,
      args$coordinate_system
    )
    if (!is.null(truth$cell_info)) {
      truth$cell_info <- truth$cell_info[
        truth$cell_info$cell %in% held,
        ,
        drop = FALSE
      ]
    }
    if (!is.null(truth$segments)) {
      truth$segments <- truth$segments[
        truth$segments$cell %in% held,
        ,
        drop = FALSE
      ]
    }
    if (!is.null(truth$profile)) {
      truth$profile <- truth$profile[, held, drop = FALSE]
    }
    if (is.null(truth$segments) && is.null(truth$profile)) {
      args$gold_standard <- truth$cell_info
    } else {
      args$gold_standard <- truth
    }
    benchmark_check_cnv_split(x, args, selected, held)
  } else {
    x <- benchmark_split_object(object, held)
    y <- benchmark_split_labels(object, task, args)
    if (!is.null(y)) {
      training_classes <- sort(unique(as.character(y[train])), method = "radix")
      test_classes <- sort(unique(as.character(y[held])), method = "radix")
      args$gold_standard <- y[held]
    }
    if (task == "annotation") {
      if (anyNA(y[train])) {
        stop("All training units need reference labels.", call. = FALSE)
      }
      ref <- benchmark_split_object(object, train)
      ref$benchmark_label <- as.character(y[colnames(ref)])
      args$reference <- ref
      args$reference_label <- "benchmark_label"
      args$allow_overlap <- FALSE
      if (
        any(vapply(
          problem$methods,
          function(m) {
            tolower(m) != "majority" &&
              cell_annotation_resolve_method(m) == "KNNPredict"
          },
          logical(1)
        ))
      ) {
        params <- args$method_params %||% list()
        keys <- names(params)
        knn <- keys[vapply(
          keys,
          function(m) {
            tolower(m) != "majority" &&
              cell_annotation_resolve_method(m) == "KNNPredict"
          },
          logical(1)
        )]
        key <- if (length(knn)) knn[[1L]] else "KNNPredict"
        if (
          is.null(params[[key]]$feature_source) && is.null(args$feature_source)
        ) {
          params[[key]]$feature_source <- "ref"
        }
        args$method_params <- params
      }
      scope <- "train_reference_predict_query"
    } else if (task == "spatial_domain") {
      inferred <- !is.null(problem$methods) &&
        all(
          vapply(problem$methods, benchmark_spatial_method, character(1)) ==
            "BANKSY"
        )
      if (
        is.null(args$n_clusters) &&
          !inferred &&
          !identical(args$k_mode, "inferred_k")
      ) {
        if (length(training_classes) < 2L) {
          stop(
            "Specify n_clusters or provide at least two training domains.",
            call. = FALSE
          )
        }
        args$n_clusters <- length(training_classes)
        if (identical(args$k_mode, "known_k")) {
          stop("Known test K cannot be used in resampling.", call. = FALSE)
        }
      }
    } else {
      args <- benchmark_fold_evidence(args, task, object, held)
    }
  }
  if (is.null(args$retain_predictions)) {
    args$retain_predictions <- TRUE
  }
  list(
    object = x,
    args = args,
    training_classes = training_classes,
    test_classes = test_classes,
    unseen_classes = setdiff(test_classes, training_classes),
    scope = scope
  )
}

benchmark_fold_dataset <- function(problem, input, part) {
  if (is.null(problem$source)) {
    return(input)
  }
  args <- input$args
  params <- args$method_params
  args$method_params <- problem$defaults
  if (problem$task == "cnv") {
    refs <- cnv_reference_cells(
      input$object,
      "ReferenceState",
      args[["reference.by"]],
      args[["reference"]]
    )
    part <- data.frame(
      unit_id = colnames(input$object),
      role = ifelse(colnames(input$object) %in% refs, "train", "test")
    )
  }
  metadata <- problem$source
  metadata$evidence <- "resampled"
  metadata$public_comparison <- FALSE
  metadata$split_checksum <- digest::digest(
    part,
    algo = "sha256",
    serializeVersion = 2L
  )
  samples <- problem$samples[
    match(part$unit_id, problem$samples$unit_id),
    ,
    drop = FALSE
  ]
  if (anyNA(samples$unit_id)) {
    samples <- benchmark_sample_table(part$unit_id)
  }
  samples$role <- part$role
  rownames(samples) <- NULL
  x <- list(
    object = input$object,
    task = problem$task,
    methods = problem$methods,
    arguments = args,
    metadata = metadata,
    split = part,
    samples = samples,
    qc = list()
  )
  x$metadata$checksum <- benchmark_data_checksum(x)
  class(x) <- c("benchmark_data", "list")
  input$object <- x
  input$args <- if (length(params)) list(method_params = params) else list()
  input
}

benchmark_split_receipt <- function(problem, part) {
  spec <- problem$spec
  strategy <- spec$strategy
  holdout <- strategy %in%
    c("random", "stratified") ||
    (strategy == "held_out_modality" && is.null(spec$k))
  fixed <- startsWith(strategy, "leave_one_") ||
    (strategy == "spatial_block" && is.null(spec$k))
  describe <- function(x) {
    if (is.null(x)) {
      return(NULL)
    }
    if (is.character(x) && length(x) == 1L && is.null(names(x))) {
      x
    } else {
      "provided"
    }
  }
  custom <- strategy == "custom"
  protocol <- list(
    k = if (!holdout && !fixed && !custom) {
      as.integer(spec$k %||% min(5L, length(unique(part$group))))
    },
    grouping = describe(spec$group.by) %||%
      if (custom && any(part$group != part$unit_id)) "provided",
    strata = describe(spec$strata),
    test_fraction = if (holdout) spec$test_fraction %||% .2,
    block_size = spec$block_size,
    buffer = spec$buffer,
    slice = describe(spec$slice)
  )
  ids <- order(part$unit_id, method = "radix")
  key <- list(part$unit_id[ids], part$group[ids])
  round <- if (!custom && !fixed) problem$seed
  strata <- spec$strata
  if (!is.null(strata) && !is.null(names(strata))) {
    strata <- strata[order(names(strata), method = "radix")]
  }
  if (
    is.character(strata) &&
      length(strata) == 1L &&
      is.null(names(strata)) &&
      inherits(problem$object, "Seurat")
  ) {
    strata <- problem$object[[]][[strata]]
  }
  list(
    protocol = protocol,
    grouping_hash = rlang::hash(key),
    strata_hash = if (!is.null(strata)) rlang::hash(strata),
    allocation_hash = rlang::hash(c(key, list(part$role[ids]))),
    round_id = rlang::hash(list(round, part$replicate_id[1L]))
  )
}

benchmark_fit_fold <- function(problem, part, controls, params = NULL) {
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  rownames(part) <- NULL
  set.seed(part$fold_seed[[1L]])
  if (!is.null(params)) {
    problem$args$method_params <- params
  }
  input <- benchmark_fold_input(problem, part)
  scope <- if (problem$task == "metabolism") {
    colnames(benchmark_metabolism_matrix(
      input$args$gold_standard,
      benchmark_metabolism_scenario(input$args$scenario %||% "activity")
    ))
  } else {
    part$unit_id[part$role == "test"]
  }
  training_k <- problem$task == "spatial_domain" &&
    is.null(problem$args$n_clusters) &&
    !is.null(input$args$n_clusters)
  if (training_k) {
    supplied <- c(problem$defaults, problem$args$method_params)
    external_k <- vapply(
      supplied,
      function(params) any(c("q", "n_clusters") %in% names(params)),
      logical(1)
    )
    if (any(external_k)) training_k <- FALSE
  }
  input <- benchmark_fold_dataset(problem, input, part)
  controls$seed <- part$fold_seed[[1L]]
  controls$keep_object <- controls$keep_object %||% FALSE
  result <- do.call(
    RunBenchmark,
    c(
      list(
        object = input$object,
        task = problem$task,
        methods = problem$methods
      ),
      controls,
      input$args
    )
  )
  result$provenance$resampling <- c(
    benchmark_split_receipt(problem, part),
    list(
      strategy = problem$spec$strategy,
      scope = input$scope,
      observations = problem$observations,
      dataset = problem$dataset,
      source = problem$source$dataset_id,
      source_metadata = problem$source,
      source_version = problem$source$dataset_version,
      k_source = if (training_k) "training",
      source_evidence = problem$source$evidence,
      scored_units = scope,
      partition_hash = rlang::hash(part),
      fold = part$fold[1L],
      replicate_id = part$replicate_id[1L],
      requested_seed = problem$seed,
      fold_seed = part$fold_seed[1L],
      training_classes = input$training_classes,
      test_classes = input$test_classes,
      unseen_classes = input$unseen_classes
    )
  )
  result$artifacts$resampling <- part
  result$provenance$resampling_hash <- rlang::hash(result$provenance$resampling)
  if (!is.null(result$object)) {
    key <- result$artifacts$tool_name
    if (inherits(result$object, "Seurat")) {
      result$object@tools[[key]] <- benchmark_strip_object(result)
    } else {
      S4Vectors::metadata(result$object)[[key]] <- benchmark_strip_object(
        result
      )
    }
  }
  result
}

benchmark_fold_hash <- function(x) {
  rlang::hash(x[c("split", "folds", "predictions", "provenance")])
}

benchmark_fold_collection <- function(results, assignments, problem) {
  n <- length(results)
  parts <- benchmark_split_rows(assignments)
  seeds <- vapply(parts, function(i) assignments$fold_seed[i[1L]], integer(1))
  if (n != length(parts)) {
    stop("Fold results are incomplete.", call. = FALSE)
  }
  collection <- benchmark_combine(
    unname(results),
    dataset = rep(problem$dataset, n),
    seed = unname(seeds),
    n_bootstrap = 0L
  )
  collection$split <- assignments
  collection$provenance$partition_hash <- rlang::hash(assignments)
  collection$provenance$source <- problem$source
  collection$resampling_hash <- benchmark_fold_hash(collection)
  collection
}

benchmark_restore_folds <- function(collection) {
  results <- collection$results
  splits <- lapply(results, function(x) x$artifacts[["resampling"]])
  if (all(vapply(splits, is.null, logical(1)))) {
    return(collection)
  }
  if (any(vapply(splits, is.null, logical(1)))) {
    stop("Cannot mix resampled and unsplit results.", call. = FALSE)
  }
  n <- length(results)
  receipts <- lapply(results, function(x) x$provenance$resampling)
  key <- dplyr::bind_rows(lapply(receipts, function(p) {
    data.frame(fold = p$fold, replicate_id = p$replicate_id)
  }))
  indexed <- anyDuplicated(key) > 0L || length(collection$datasets) > 1L
  assignments <- dplyr::bind_rows(unname(splits))
  groups <- rep(seq_len(n), vapply(splits, nrow, integer(1)))
  if (indexed) {
    assignments$result_id <- groups
  }
  for (nm in c("runs", "metrics_long")) {
    df <- collection[[nm]]
    df$fold <- key$fold[df$result_id]
    df$replicate_id <- key$replicate_id[df$result_id]
    collection[[nm]] <- df
  }
  details <- lapply(seq_len(n), function(i) {
    part <- splits[[i]]
    p <- receipts[[i]]
    data.frame(
      replicate_id = p$replicate_id,
      fold = p$fold,
      seed = p$fold_seed,
      scope = p$scope,
      n_train = sum(part$role == "train"),
      n_validation = sum(part$role == "validation"),
      n_test = sum(part$role == "test"),
      n_excluded = sum(part$role == "excluded"),
      held_out_units = I(list(unique(part$group[part$role == "test"]))),
      training_classes = I(list(p$training_classes)),
      test_classes = I(list(p$test_classes)),
      unseen_classes = I(list(p$unseen_classes))
    )
  })
  collection$folds <- do.call(rbind, details)
  collection$split <- assignments
  collection$predictions <- dplyr::bind_rows(lapply(seq_len(n), function(i) {
    x <- results[[i]]$predictions
    if (!is.data.frame(x) || !nrow(x)) {
      return(NULL)
    }
    if (indexed) {
      x$result_id <- i
    }
    x$replicate_id <- key$replicate_id[i]
    x$fold <- key$fold[i]
    x
  }))
  sources <- unique(lapply(receipts, `[[`, "source_metadata"))
  source <- if (length(sources) == 1L && !is.null(sources[[1L]])) {
    sources[[1L]]
  } else if (all(vapply(sources, is.null, logical(1)))) {
    unique(unlist(lapply(receipts, `[[`, "source")))
  } else {
    Filter(Negate(is.null), sources)
  }
  collection$provenance <- list(
    strategy = unique(vapply(receipts, `[[`, character(1), "strategy")),
    seed = unique(unlist(lapply(receipts, `[[`, "requested_seed"))),
    partition_hash = rlang::hash(assignments),
    source = source,
    independent_groups = nrow(unique(data.frame(
      dataset = collection$design$dataset[groups],
      group = assignments$group
    ))),
    aggregation = "equal_folds"
  )
  collection$resampling_hash <- benchmark_fold_hash(collection)
  collection$table_hash <- benchmark_collection_digest(collection)
  collection
}

benchmark_cross_validate <- function(
  object,
  task,
  methods,
  args,
  split,
  seed,
  controls
) {
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  problem <- benchmark_resampling_problem(
    object,
    task,
    methods,
    args,
    split,
    seed
  )
  assignments <- benchmark_make_splits(
    problem$object,
    problem$task,
    problem$args,
    problem$spec,
    problem$seed
  )
  parts <- benchmark_split_rows(assignments)
  results <- lapply(parts, function(i) {
    benchmark_fit_fold(problem, assignments[i, , drop = FALSE], controls)
  })
  benchmark_fold_collection(results, assignments, problem)
}

benchmark_saved_resampling <- function(result) {
  receipt <- result$provenance[["resampling"]]
  expected <- result$provenance[["resampling_hash"]]
  part <- result$artifacts[["resampling"]]
  if (is.null(receipt) && is.null(expected) && is.null(part)) {
    return(NULL)
  }
  if (
    !is.data.frame(part) ||
      !identical(rlang::hash(part), receipt$partition_hash) ||
      !identical(rlang::hash(receipt), expected)
  ) {
    stop(
      "The original resampling assignment or provenance has changed.",
      call. = FALSE
    )
  }
  part$unit_id[part$role == "test"]
}

benchmark_check_regulator_fold <- function(held, gold_standard, dots) {
  if (!length(held)) {
    return(invisible(NULL))
  }
  if (isFALSE(dots$directed)) {
    stop("Held-out regulators require directed scoring.", call. = FALSE)
  }
  sources <- function(x) {
    if (is.null(x)) {
      return(character())
    }
    if (is.list(x) && !is.data.frame(x)) {
      return(x$regulators %||% x$genes)
    }
    unique(sub("\t.*$", "", benchmark_grn_keys(x, TRUE, TRUE)))
  }
  if (any(sources(dots$prior_edges) %in% held)) {
    stop("Held-out regulators overlap declared prior edges.", call. = FALSE)
  }
  if (!setequal(sources(gold_standard), held)) {
    stop(
      "Retain exactly the held-out regulators in the reference.",
      call. = FALSE
    )
  }
  for (nm in c(
    "candidate_edges",
    "negative_edges",
    "binding",
    "perturbation"
  )) {
    if (length(setdiff(sources(dots[[nm]]), held))) {
      stop("Only held-out regulators may enter ", nm, ".", call. = FALSE)
    }
  }
  invisible(NULL)
}
