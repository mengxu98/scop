benchmark_multiome_scenario <- function(x) {
  validate_scalar_string(x, "scenario")
  switch(
    grn_normalize_method_key(x),
    joint = ,
    embedding = ,
    jointembedding = ,
    wnn = ,
    multimap = ,
    glue = ,
    rnaonly = ,
    ataconly = "joint_embedding",
    matching = ,
    modalitymatching = ,
    cosine = ,
    euclidean = ,
    pearson = "matching",
    prediction = ,
    modalityprediction = ,
    mean = ,
    knn = "prediction",
    linkpeaks = ,
    runlinkpeaks = ,
    peakgene = ,
    peakgenelinking = "peak_gene",
    regulatory = ,
    network = ,
    regulatorynetwork = ,
    pando = ,
    linger = ,
    scenicplus = "regulatory_network",
    stop("Unsupported multiome scenario or method: ", x, ".", call. = FALSE)
  )
}

benchmark_multiome_pairing <- function(
  pairing,
  object = NULL,
  scenario = NULL
) {
  receipt <- if (inherits(object, "Seurat")) {
    SeuratObject::Misc(object, "scop_multiome_input")
  }
  if (!is.null(receipt)) {
    problem <- assay_receipt_problem(
      object,
      receipt$peak_assay,
      "PairedInput",
      receipt
    )
    if (nzchar(problem)) {
      stop(problem, call. = FALSE)
    }
    if (is.null(pairing)) {
      pairing <- receipt$pairing %||% "same_nucleus"
    }
    if (!is.null(receipt$pairing) && !identical(pairing, receipt$pairing)) {
      stop("Conflicting pairing declarations.", call. = FALSE)
    }
  }
  if (is.null(pairing)) {
    stop(
      "Declare pairing for multiome evaluation. Matching barcodes alone do not establish biological identity.",
      call. = FALSE
    )
  }
  validate_scalar_string(pairing, "pairing")
  if (
    !pairing %in%
      c("same_cell", "same_nucleus", "same_donor", "unpaired", "cross_cohort")
  ) {
    stop(
      "Use same_cell, same_nucleus, same_donor, unpaired or cross_cohort for pairing.",
      call. = FALSE
    )
  }
  if (
    !pairing %in% c("same_cell", "same_nucleus") &&
      (!identical(scenario, "joint_embedding") || !is.null(receipt))
  ) {
    stop(
      "This evaluation requires verified same_cell or same_nucleus pairs.",
      call. = FALSE
    )
  }
  pairing
}

benchmark_multiome_declarations <- function(
  x,
  pairing,
  scenario,
  layer = NULL
) {
  benchmark_check_complete(x)
  field <- function(key) {
    extra <- attr(x, key, exact = TRUE)
    if (is.list(x) && !is.null(x[[key]])) {
      declared <- unique(x[[key]])
      if (!is.null(extra) && !identical(declared, extra)) {
        stop("Conflicting multiome declarations for ", key, ".", call. = FALSE)
      }
      return(declared)
    }
    extra
  }
  if (!is.null(field("pairing")) && !identical(field("pairing"), pairing)) {
    stop("Conflicting pairing declarations.", call. = FALSE)
  }
  if (
    !is.null(field("scenario")) &&
      !identical(benchmark_multiome_scenario(field("scenario")), scenario)
  ) {
    stop("Incompatible multiome prediction scenario.", call. = FALSE)
  }
  if (
    scenario == "matching" &&
      !is.null(field("identity_masked")) &&
      !isTRUE(field("identity_masked"))
  ) {
    stop("Unmasked matching predictions.", call. = FALSE)
  }
  if (is.list(x) && !is.data.frame(x)) {
    if (!is.null(layer) && !is.null(x[["layers"]])) {
      benchmark_multiome_declarations(
        x[["layers"]][[layer]],
        pairing,
        scenario,
        layer
      )
    }
    for (key in intersect(
      c(
        "prediction",
        "pairs",
        "matches",
        "distances",
        "embedding",
        "graph",
        "rna",
        "atac",
        "links",
        "edges",
        "receipt"
      ),
      names(x)
    )) {
      if (!is.null(x[[key]])) {
        benchmark_multiome_declarations(x[[key]], pairing, scenario, layer)
      }
    }
  }
  invisible(NULL)
}

benchmark_multiome_representation <- function(object, method, outputs = NULL) {
  if (method == "WNN") {
    if (
      !"WNNSNN" %in% SeuratObject::Graphs(object) ||
        (!is.null(outputs) && !"WNNSNN" %in% outputs$graphs)
    ) {
      stop("The WNN graph is missing.", call. = FALSE)
    }
    refs <- SeuratObject::Misc(object, "WNN_reduction_list")
    keys <- paste0(sub("(pca|lsi)$", "", refs), ".weight")
    if (length(refs) != 2L || !all(keys %in% names(object[[]]))) {
      keys <- grep("\\.weight$", outputs$meta.data, value = TRUE)
    }
    weights <- if (length(keys) == 2L && all(keys %in% names(object[[]]))) {
      as.matrix(object[[]][, keys, drop = FALSE])
    }
    return(list(
      graph = object[["WNNSNN"]],
      modality_weights = weights,
      scenario = "joint_embedding",
      native_method = method
    ))
  }
  if (
    !method %in% SeuratObject::Reductions(object) ||
      (!is.null(outputs) && !method %in% outputs$reductions)
  ) {
    stop("Missing joint reduction for ", method, ".", call. = FALSE)
  }
  list(
    embedding = SeuratObject::Embeddings(object[[method]]),
    scenario = "joint_embedding",
    native_method = method
  )
}

benchmark_multiome_execute <- function(
  object,
  method,
  assays,
  params,
  verbose,
  seed
) {
  if (method == "LinkPeaks") {
    args <- benchmark_method_args(
      list(
        object = object,
        assay = assays$atac,
        expression.assay = assays$rna,
        verbose = verbose,
        seed = seed
      ),
      params
    )
    linked <- do.call(RunLinkPeaks, args)
    receipt <- SeuratObject::Misc(linked[[assays$atac]], "scop_link_peaks")
    return(list(
      links = methods::slot(linked[[assays$atac]], "links"),
      receipt = receipt,
      scenario = "peak_gene",
      coordinate_system = "1-based-closed"
    ))
  }
  if (method %in% c("Pando", "SCENIC+", "LINGER")) {
    args <- benchmark_method_args(
      list(
        object = object,
        methods = grn_normalize_method_key(method),
        assay = assays$rna,
        atac_assay = assays$atac,
        return_type = "result",
        verbose = verbose,
        seed = seed
      ),
      params
    )
    validate_method_arguments(args, RunGRN.default)
    return(do.call(RunGRN.default, args))
  }
  if (method == "ATACOnly") {
    args <- benchmark_method_args(
      list(
        object = object,
        assay = assays$atac,
        seed = seed,
        verbose = verbose,
        reduction.name = "benchmarkLSI",
        reduction.key = "benchLSI_"
      ),
      params
    )
    args$n <- args$n %||%
      min(30L, ncol(object) - 1L, nrow(object[[assays$atac]]) - 1L)
    out <- do.call(RunLSI, args)
    return(list(
      embedding = SeuratObject::Embeddings(out[["benchmarkLSI"]]),
      scenario = "joint_embedding"
    ))
  }
  if (method == "RNAOnly") {
    SeuratObject::DefaultAssay(object) <- assays$rna
    input <- Seurat::NormalizeData(
      object,
      assay = assays$rna,
      verbose = verbose
    )
    n <- params$nfeatures %||% min(2000L, nrow(input))
    params$nfeatures <- NULL
    input <- Seurat::FindVariableFeatures(
      input,
      nfeatures = n,
      verbose = verbose
    )
    input <- Seurat::ScaleData(input, verbose = verbose)
    params$npcs <- params$npcs %||%
      min(
        30L,
        length(SeuratObject::VariableFeatures(input)) - 1L,
        ncol(input) - 1L
      )
    args <- benchmark_method_args(
      list(
        object = input,
        assay = assays$rna,
        seed.use = seed,
        verbose = verbose,
        reduction.name = "benchmarkPCA",
        reduction.key = "benchPC_"
      ),
      params
    )
    out <- do.call(Seurat::RunPCA, args)
    return(list(
      embedding = SeuratObject::Embeddings(out[["benchmarkPCA"]]),
      scenario = "joint_embedding"
    ))
  }
  fun <- switch(
    method,
    WNN = WNN_integrate,
    MultiMAP = MultiMAP_integrate,
    GLUE = GLUE_integrate,
    stop("Unknown joint embedding method.", call. = FALSE)
  )
  args <- benchmark_method_args(
    list(
      srt_merge = object,
      assay = c(assays$rna, assays$atac),
      srt_list = NULL,
      seed = seed,
      verbose = verbose
    ),
    params
  )
  args$nonlinear_reduction <- args$nonlinear_reduction %||% character()
  args$linear_reduction_dims <- args$linear_reduction_dims %||%
    min(30L, ncol(object) - 1L)
  validate_method_arguments(args, fun)
  out <- do.call(fun, args)
  benchmark_multiome_representation(out, method)
}

benchmark_multiome_projection <- function(
  value,
  truth,
  k_graph,
  rare_threshold
) {
  if (!is.list(value) || is.data.frame(value)) {
    value <- list(embedding = value)
  }
  for (key in intersect(
    names(value),
    c("embedding", "graph", "modality_weights")
  )) {
    benchmark_check_complete(value[[key]])
  }
  score <- benchmark_evaluate_representation(
    value,
    truth,
    k_graph,
    rare_threshold
  )
  weights <- value[["modality_weights"]]
  if (!is.null(weights)) {
    weights <- benchmark_numeric_matrix(weights, "modality weights", TRUE)
    ids <- score$per_cell$cell_id
    if (
      ncol(weights) != 2L ||
        !setequal(rownames(weights), ids) ||
        any(matrix_values(weights) < 0) ||
        any(abs(Matrix::rowSums(weights) - 1) > 1e-6)
    ) {
      stop("Invalid per-cell modality weights.", call. = FALSE)
    }
    score$per_cell$modality_balance <- 1 -
      abs(weights[ids, 1L] - weights[ids, 2L])
    score$observations <- rbind(
      score$observations,
      benchmark_observations(
        c(modality_balance = mean(score$per_cell$modality_balance)),
        length(ids),
        category = "diagnostic",
        ranking = FALSE
      )
    )
  }
  score
}

benchmark_evaluate_multiome <- function(
  fits,
  gold_standard,
  context,
  scenario,
  pairing = NULL,
  identity_masked = NULL,
  direction = NULL,
  top_k = 10L,
  k_graph = 15L,
  rare_threshold = .05,
  batch = NULL,
  original = NULL,
  donor = NULL,
  modality = NULL,
  strata = NULL,
  feature_map = NULL,
  network_layer = NULL,
  group = NULL,
  genome = NULL,
  coordinate_system = NULL,
  candidate_edges = NULL,
  negative_edges = NULL,
  binding = NULL,
  prior_edges = NULL,
  replicates = NULL,
  distance_breaks = NULL,
  block_size = 256L,
  skip_failed = FALSE
) {
  scenario <- benchmark_multiome_scenario(scenario)
  object <- context$source_object
  pairing <- benchmark_multiome_pairing(pairing, object, scenario)
  benchmark_assert_number(top_k, "top_k", lower = 1L, integer = TRUE)
  benchmark_multiome_declarations(gold_standard, pairing, scenario)
  policy <- list(scenario = scenario, pairing = pairing, top_k = top_k)
  params <- c(policy, list(block_size = block_size))
  if (scenario %in% c("peak_gene", "regulatory_network")) {
    if (!is.null(group)) {
      validate_scalar_string(group, "group")
      if (scenario == "peak_gene") {
        stop(
          "A stored LinkPeaks result has no regulatory group selector.",
          call. = FALSE
        )
      }
    }
    replicates <- benchmark_named_inputs(replicates, fits, "multiome")
    if (
      !is.null(replicates) &&
        (!is.list(replicates) ||
          !length(replicates) ||
          is.null(names(replicates)) ||
          anyDuplicated(names(replicates)) ||
          !all(names(replicates) %in% names(fits)) ||
          any(vapply(
            replicates,
            function(x) {
              !is.list(x) ||
                is.data.frame(x) ||
                !length(x) ||
                anyDuplicated(names(x)) > 0L ||
                anyNA(names(x)) ||
                any(!nzchar(names(x)))
            },
            logical(1)
          )))
    ) {
      stop("Supply replicate networks keyed by fitted method.", call. = FALSE)
    }
    network_layer <- network_layer %||%
      if (scenario == "peak_gene") "region_gene" else "tf_gene"
    validate_scalar_string(network_layer, "network_layer")
    if (
      !network_layer %in% c("tf_gene", "region_gene", "tf_region", "regulon") ||
        (scenario == "peak_gene" && network_layer != "region_gene")
    ) {
      stop("Invalid network layer for this scenario.", call. = FALSE)
    }
    if (!is.null(distance_breaks) && network_layer != "region_gene") {
      stop("Distance matching requires region_gene edges.", call. = FALSE)
    }
    if (network_layer %in% c("region_gene", "tf_region")) {
      genome <- benchmark_atac_build(gold_standard, genome)
    }
    evidence <- list(
      candidate_edges = candidate_edges,
      negative_edges = negative_edges,
      binding = binding,
      prior_edges = prior_edges,
      replicates = replicates
    )
    policy <- c(
      policy,
      list(
        network_layer = network_layer,
        group = group,
        genome = genome,
        coordinate_system = coordinate_system,
        evidence_hashes = lapply(evidence, function(x) {
          if (!is.null(x)) rlang::hash(x)
        })
      )
    )
    params <- c(
      params,
      list(
        network_layer = network_layer,
        group = group,
        genome = genome,
        coordinate_system = coordinate_system,
        distance_breaks = distance_breaks
      )
    )
    convert <- function(x) {
      benchmark_multiome_declarations(x, pairing, scenario, network_layer)
      benchmark_regulation_edges(
        x,
        network_layer,
        group,
        genome,
        coordinate_system
      )
    }
    result <- benchmark_network_task(
      "multiome",
      fits,
      gold_standard,
      context,
      params,
      policy,
      skip_failed,
      TRUE,
      convert,
      candidate_edges,
      negative_edges,
      binding,
      prior_edges,
      replicates,
      top_k
    )
    result$artifacts$evidence_inputs <- if (context$retain_predictions) evidence
    result$artifacts$regulatory_sources <- lapply(fits, function(fit) {
      x <- fit$value
      if (inherits(x, "GRNResult")) {
        return(lapply(x$groups, function(g) {
          list(
            implementation = g$implementation,
            versions = g$package_versions,
            layer_specs = g$layer_specs,
            gene_sets = g$gene_sets,
            chains = g$chains
          )
        }))
      }
      if (is.list(x) && !is.data.frame(x)) x[["receipt"]]
    })
    return(result)
  }
  if (
    any(
      !vapply(
        list(
          network_layer,
          group,
          candidate_edges,
          negative_edges,
          binding,
          prior_edges,
          replicates,
          distance_breaks
        ),
        is.null,
        logical(1)
      )
    )
  ) {
    stop(
      "Regulatory evidence requires a network or peak-gene scenario.",
      call. = FALSE
    )
  }
  if (scenario == "matching") {
    if (!isTRUE(identity_masked)) {
      stop(
        "Matching requires identity_masked = TRUE and a blinded input.",
        call. = FALSE
      )
    }
    truth <- benchmark_modality_pairs(gold_standard)
    if (
      identical(
        context$mask_source,
        "independent_permutations_and_anonymous_matrices"
      )
    ) {
      if (
        !identical(as.vector(truth), as.vector(names(truth))) ||
          !setequal(names(truth), context$input$chromatin$cells)
      ) {
        stop(
          "The supplied matching truth conflicts with verified paired cell identities.",
          call. = FALSE
        )
      }
    }
    labels <- if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
      gold_standard[["celltype"]]
    }
    if (!is.null(strata) || !is.null(labels)) {
      labels <- benchmark_unit_vector(
        strata %||% labels,
        names(truth),
        "celltype",
        object
      )
    }
    reference <- list(pairs = truth, celltype = labels)
    params$identity_masked <- TRUE
    params$strata <- labels
    policy <- c(
      policy,
      list(
        identity_masked = TRUE,
        identity_source = context$mask_source %||% "caller_declared",
        tie_handling = "fractional_top_k_midrank_FOSCTTM_expected_reciprocal_rank",
        query = "RNA",
        target = "ATAC"
      )
    )
  } else if (scenario == "joint_embedding") {
    truth <- benchmark_representation_truth(
      gold_standard,
      object,
      batch,
      original,
      donor,
      modality
    )
    reference <- lapply(truth$meta, function(x) {
      stats::setNames(x, rownames(truth$meta))
    })
    reference$original <- truth$original
    policy <- c(
      policy,
      list(k_graph = k_graph, rare_threshold = rare_threshold)
    )
    params <- c(
      params,
      list(k_graph = k_graph, rare_threshold = rare_threshold)
    )
    for (field in c("batch", "donor", "modality", "original")) {
      if (!is.null(get(field))) params[[field]] <- reference[[field]]
    }
  } else {
    if (
      !is.character(direction) ||
        length(direction) != 1L ||
        !direction %in% c("atac_to_rna", "rna_to_atac")
    ) {
      stop("Specify direction as atac_to_rna or rna_to_atac.", call. = FALSE)
    }
    binary <- direction == "rna_to_atac"
    wrapper <- if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
      gold_standard
    }
    raw <- if (is.null(wrapper)) {
      gold_standard
    } else {
      wrapper[[if (binary) "atac" else "rna"]]
    }
    genome <- genome %||%
      wrapper[["genome"]] %||%
      attr(gold_standard, "genome", exact = TRUE) %||%
      attr(raw, "genome", exact = TRUE) %||%
      wrapper[["receipt"]][["genome"]]
    if (!is.null(genome)) {
      genome <- benchmark_atac_build(
        raw,
        benchmark_atac_build(gold_standard, genome)
      )
    }
    truth <- benchmark_modality_matrix(
      gold_standard,
      binary,
      TRUE,
      genome,
      coordinate_system
    )
    system <- if (
      binary && all(grepl("^.+[:-][0-9]+-[0-9]+$", rownames(raw)))
    ) {
      benchmark_coordinate_system(wrapper, raw, fallback = coordinate_system)
    }
    coordinate_system <- coordinate_system %||% system
    stored <- context$split
    context$split <- benchmark_validate_modality_split(
      stored,
      truth,
      raw,
      genome,
      system
    )
    if (
      binary &&
        !is.null(feature_map) &&
        !identical(rownames(truth), rownames(raw))
    ) {
      stop(
        "Use a common accessibility interval set instead of a second feature map.",
        call. = FALSE
      )
    }
    if (!is.null(strata)) {
      strata <- benchmark_unit_vector(strata, colnames(truth), "strata", object)
    }
    reference <- gold_standard
    params <- c(
      params,
      list(
        direction = direction,
        feature_map = feature_map,
        strata = strata,
        genome = genome,
        coordinate_system = coordinate_system
      )
    )
    policy <- c(
      policy,
      list(
        direction = direction,
        genome = genome,
        coordinate_system = coordinate_system,
        feature_map_hash = rlang::hash(feature_map),
        split = context$split,
        scale = if (binary) "binary_accessibility" else "continuous_expression"
      )
    )
  }
  scores <- benchmark_scored(
    fits,
    function(value, method) {
      benchmark_multiome_declarations(value, pairing, scenario)
      if (scenario == "matching") {
        return(benchmark_match_scores(value, truth, top_k, labels, block_size))
      }
      if (scenario == "joint_embedding") {
        native <- if (is.list(value) && !is.data.frame(value)) {
          value[["native_method"]]
        }
        if (
          (native %||% method) %in%
            c("WNN", "MultiMAP", "GLUE") &&
            !pairing %in% c("same_cell", "same_nucleus")
        ) {
          stop(
            "A paired joint representation requires the same cells or nuclei.",
            call. = FALSE
          )
        }
        return(benchmark_multiome_projection(
          value,
          truth,
          k_graph,
          rare_threshold
        ))
      }
      if (is.list(value) && !is.data.frame(value)) {
        if (
          !is.null(value[["direction"]]) &&
            !identical(value[["direction"]], direction)
        ) {
          stop("Incompatible prediction direction.", call. = FALSE)
        }
      }
      split <- if (is.list(value) && !is.data.frame(value)) value[["split"]]
      if (
        is.list(split) &&
          !is.null(system) &&
          is.null(split[["coordinate_system"]]) &&
          !is.null(split[["features"]])
      ) {
        if (
          !is.null(stored[["coordinate_system"]]) &&
            setequal(split$features, stored$features)
        ) {
          split$coordinate_system <- stored$coordinate_system
        } else if (!setequal(split$features, rownames(raw))) {
          split$coordinate_system <- benchmark_coordinate_system(
            value,
            value[["prediction"]],
            fallback = coordinate_system
          )
        }
      }
      split <- benchmark_validate_modality_split(
        split,
        truth,
        raw,
        genome,
        system
      )
      value <- benchmark_modality_matrix(
        value,
        binary,
        FALSE,
        genome,
        coordinate_system
      )
      if (any(!colnames(value) %in% colnames(truth))) {
        stop(
          "Prediction contains cells outside the held-out set.",
          call. = FALSE
        )
      }
      result <- benchmark_evaluate_profiles(
        value,
        truth,
        binary,
        feature_map = feature_map,
        strata = strata
      )
      result$split <- split
      result
    },
    skip_failed
  )
  if (scenario == "prediction") {
    context$split <- benchmark_consistent_holdout(scores, context$split)
    policy$split <- context$split
  }
  tables <- c(
    "per_cell",
    "per_celltype",
    "per_feature",
    "per_sample",
    "per_stratum"
  )
  artifacts <- stats::setNames(
    lapply(tables, function(key) benchmark_bind_table(scores, key)),
    tables
  )
  artifacts$scenario <- scenario
  artifacts$split <- context$split
  context$solution <- benchmark_solution(reference)
  if (isTRUE(context$retain_predictions)) {
    artifacts$evaluation_reference <- reference
    artifacts$label_field <- if (
      is.character(gold_standard) &&
        length(gold_standard) == 1L &&
        is.null(names(gold_standard))
    ) {
      gold_standard
    } else {
      context$label_field
    }
  }
  benchmark_collect_observations(
    "multiome",
    fits,
    scores,
    context,
    policy,
    artifacts,
    params
  )
}

benchmark_run_multiome_core <- function(
  srt,
  ...,
  methods = NULL,
  method_params = list(),
  scenario = NULL,
  gold_standard = NULL,
  assay = NULL,
  pairing = NULL,
  genome = NULL,
  coordinate_system = NULL,
  direction = NULL,
  layer = "counts",
  features = NULL,
  feature_map = NULL,
  test_cells = NULL,
  train_cells = NULL,
  split.by = NULL,
  test_groups = NULL,
  top_k = 10L,
  k_graph = 15L,
  rare_threshold = .05,
  batch = NULL,
  original = NULL,
  donor = NULL,
  modality = NULL,
  strata = NULL,
  network_layer = NULL,
  group = NULL,
  candidate_edges = NULL,
  negative_edges = NULL,
  binding = NULL,
  prior_edges = NULL,
  replicates = NULL,
  distance_breaks = NULL,
  block_size = 256L,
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
    stop("Use a paired Seurat object for multiome analysis.", call. = FALSE)
  }
  scenario <- benchmark_multiome_scenario(
    scenario %||% methods[[1L]] %||% "joint_embedding"
  )
  default <- switch(
    scenario,
    joint_embedding = "WNN",
    matching = "Cosine",
    prediction = "KNN",
    peak_gene = "LinkPeaks",
    regulatory_network = "Pando"
  )
  normalize <- function(x) {
    m <- switch(
      grn_normalize_method_key(x),
      wnn = "WNN",
      multimap = "MultiMAP",
      glue = "GLUE",
      rnaonly = "RNAOnly",
      ataconly = "ATACOnly",
      cosine = "Cosine",
      pearson = "Pearson",
      euclidean = "Euclidean",
      knn = "KNN",
      mean = "Mean",
      runlinkpeaks = ,
      linkpeaks = "LinkPeaks",
      pando = "Pando",
      linger = "LINGER",
      scenicplus = "SCENIC+",
      stop("Unknown multiome method: ", x, ".", call. = FALSE)
    )
    if (benchmark_multiome_scenario(m) != scenario) {
      stop("Choose methods from a single multiome scenario.", call. = FALSE)
    }
    m
  }
  methods <- unique(vapply(
    methods %||% default,
    normalize,
    character(1),
    USE.NAMES = FALSE
  ))
  by_method <- normalize_method_params(
    method_params,
    methods,
    normalize,
    defaults = .method_defaults
  )
  pairing <- benchmark_multiome_pairing(pairing, srt)
  assays <- wnn_assays(srt, assay)
  chromatin <- benchmark_atac_assay(srt, assays$atac, genome)
  genome <- chromatin$genome
  ids <- colnames(srt)
  if (
    !setequal(ids, chromatin$cells) ||
      !setequal(ids, colnames(srt[[assays$rna]]))
  ) {
    stop("Align both assays to all paired cells explicitly.", call. = FALSE)
  }
  receipt <- SeuratObject::Misc(srt, "scop_multiome_input")
  if (
    !is.null(receipt) &&
      (!all(ids %in% receipt$cells) ||
        !identical(assays$atac, receipt$peak_assay) ||
        !identical(assays$rna, receipt$expression_assay))
  ) {
    stop("The assays differ from the recorded paired input.", call. = FALSE)
  }
  if (
    scenario != "prediction" &&
      !all(vapply(
        list(
          direction,
          features,
          test_cells,
          train_cells,
          split.by,
          test_groups
        ),
        is.null,
        logical(1)
      ))
  ) {
    stop(
      "Direction, target features and training splits require the prediction scenario.",
      call. = FALSE
    )
  }
  if (!is.null(feature_map) && scenario != "matching") {
    stop(
      "Use feature_map for matching measured genes to chromatin peaks.",
      call. = FALSE
    )
  }
  withheld <- character()
  split <- NULL
  if (scenario %in% c("matching", "prediction")) {
    rna <- benchmark_numeric_matrix(
      GetAssayData5(srt, assay = assays$rna, layer = layer),
      "measured RNA",
      TRUE
    )
    atac <- GetAssayData5(srt, assay = assays$atac, layer = "counts")
    if (!setequal(colnames(rna), ids) || !setequal(colnames(atac), ids)) {
      stop("Missing paired cell layers.", call. = FALSE)
    }
    rna <- rna[, ids, drop = FALSE]
    atac <- atac[, ids, drop = FALSE]
    if (scenario == "matching") {
      benchmark_multiome_declarations(gold_standard, pairing, scenario)
      pairs <- stats::setNames(ids, ids)
      if (is.null(gold_standard)) {
        gold_standard <- pairs
      }
      if (
        is.list(gold_standard) &&
          !is.data.frame(gold_standard) &&
          is.null(gold_standard[["pairs"]])
      ) {
        gold_standard$pairs <- pairs
      }
      supplied <- benchmark_modality_pairs(gold_standard)
      if (
        !setequal(names(supplied), ids) ||
          !identical(as.vector(supplied[ids]), as.vector(ids))
      ) {
        stop(
          "The supplied matching truth conflicts with verified paired cell identities.",
          call. = FALSE
        )
      }
      common <- benchmark_feature_links(
        srt,
        assays$atac,
        rna,
        atac,
        feature_map,
        genome
      )
      blind <- benchmark_blind_pairs(common, seed %||% 1L)
      withheld <- c(
        "cell identities",
        "paired order",
        "metadata",
        "original feature IDs"
      )
    } else {
      if (
        is.null(direction) ||
          length(direction) != 1L ||
          !direction %in% c("atac_to_rna", "rna_to_atac")
      ) {
        stop("Specify direction as atac_to_rna or rna_to_atac.", call. = FALSE)
      }
      split <- benchmark_modality_split(
        srt,
        ids,
        test_cells,
        train_cells,
        split.by,
        test_groups
      )
      binary <- direction == "rna_to_atac"
      source <- if (binary) rna else atac
      target <- if (binary) (atac > 0) * 1 else rna
      if (!is.null(features)) {
        if (
          !is.character(features) ||
            !length(features) ||
            anyDuplicated(features) ||
            !all(features %in% rownames(target))
        ) {
          stop("Supply distinct target feature names.", call. = FALSE)
        }
        target <- target[features, , drop = FALSE]
      }
      split$features <- rownames(target)
      if (binary) {
        split$coordinate_system <- "1-based-closed"
      }
      if (is.null(gold_standard)) {
        gold_standard <- target[, split$test_cells, drop = FALSE]
        if (binary) coordinate_system <- "1-based-closed"
      }
      ref <- if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
        gold_standard[[if (binary) "atac" else "rna"]]
      } else {
        gold_standard
      }
      if (binary) {
        expected <- benchmark_peak_ids(
          rownames(target),
          genome,
          "1-based-closed"
        )
        observed <- rownames(benchmark_modality_matrix(
          gold_standard,
          TRUE,
          TRUE,
          genome,
          coordinate_system
        ))
      } else {
        expected <- rownames(target)
        observed <- rownames(ref)
      }
      if (
        !setequal(colnames(ref), split$test_cells) ||
          !setequal(observed, expected)
      ) {
        stop("Use the complete held-out target matrix.", call. = FALSE)
      }
      learning <- list(
        train = source[, split$train_cells, drop = FALSE],
        query = source[, split$test_cells, drop = FALSE],
        response = target[, split$train_cells, drop = FALSE]
      )
      withheld <- c("held-out target modality", "metadata")
    }
  } else {
    hidden <- if (scenario == "joint_embedding") {
      benchmark_representation_truth(
        gold_standard,
        srt,
        batch,
        original,
        donor,
        modality
      )$meta
    }
    input <- benchmark_model_input(srt, hidden, task = "multiome")
    withheld <- input$removed
  }
  context <- benchmark_evaluation_context(
    srt,
    gold_standard,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    withheld = withheld
  )
  context$source_object <- srt
  context$input$chromatin <- chromatin
  context$input$pairing <- pairing
  context$input$expression_assay <- assays$rna
  context$input$expression_layer <- layer
  context$split <- split
  if (scenario == "matching") {
    context$mask_source <- "independent_permutations_and_anonymous_matrices"
    context$input$projection <- list(
      n_genes = nrow(common$rna),
      n_links = common$n_links,
      feature_hash = common$feature_hash,
      mask_seed = seed %||% 1L
    )
  }
  fits <- list()
  for (m in methods) {
    params <- benchmark_method_args(
      list(),
      by_method[[m]] %||% list(),
      list(...)
    )
    if (scenario == "matching") {
      args <- benchmark_method_args(c(blind$input, list(method = m)), params)
      validate_method_arguments(args, benchmark_match_modalities)
      fit <- benchmark_fit_method(
        "benchmark_match_modalities",
        m,
        args,
        context,
        "raw"
      )
      if (identical(fit$status, "success")) {
        for (key in names(blind$cells)) {
          colnames(fit$value[[key]]) <- blind$cells[[key]]
        }
        fit$value$identity_masked <- TRUE
      }
    } else if (scenario == "prediction") {
      args <- benchmark_method_args(
        c(learning, list(method = m)),
        params,
        list(block_size = block_size)
      )
      validate_method_arguments(args, benchmark_predict_modality)
      fit <- benchmark_fit_method(
        "benchmark_predict_modality",
        m,
        args,
        context,
        "raw"
      )
      if (identical(fit$status, "success")) {
        fit$value <- list(
          prediction = fit$value,
          direction = direction,
          split = split,
          genome = genome,
          coordinate_system = if (binary) "1-based-closed"
        )
      }
    } else {
      native_seed <- if (m == "GLUE") {
        glue_random_seed(
          params[["GLUE_params"]],
          params[["seed"]],
          check_conflict = TRUE
        )
      } else {
        params[["seed"]]
      }
      params$seed <- NULL
      if (scenario == "peak_gene") {
        params$expression.slot <- params$expression.slot %||% layer
      }
      if (scenario == "regulatory_network") {
        params$layer <- params$layer %||% layer
      }
      args <- list(
        object = input$object,
        method = m,
        assays = assays,
        params = params,
        verbose = verbose,
        seed = native_seed
      )
      default_seed <- if (scenario == "regulatory_network") {
        1234L
      } else if (m == "ATACOnly") {
        42L
      } else {
        11L
      }
      fit <- benchmark_fit_method(
        "benchmark_multiome_execute",
        m,
        args,
        context,
        "raw",
        default_seed = default_seed,
        pass_seed = TRUE
      )
      fit$function_name <- switch(
        m,
        LinkPeaks = "RunLinkPeaks",
        Pando = ,
        LINGER = ,
        `SCENIC+` = "RunGRN",
        RNAOnly = "Seurat::RunPCA",
        ATACOnly = "RunLSI",
        paste0(m, "_integrate")
      )
    }
    if (is.list(fit$value) && !inherits(fit$value, "GRNResult")) {
      fit$value$pairing <- pairing
      fit$value$scenario <- scenario
    }
    fits[[m]] <- fit
  }
  benchmark_evaluate_multiome(
    fits,
    gold_standard,
    context,
    scenario,
    pairing,
    if (scenario == "matching") TRUE,
    direction,
    top_k,
    k_graph,
    rare_threshold,
    batch,
    original,
    donor,
    modality,
    strata,
    network_layer = network_layer,
    group = group,
    genome = genome,
    coordinate_system = coordinate_system,
    candidate_edges = candidate_edges,
    negative_edges = negative_edges,
    binding = binding,
    prior_edges = prior_edges,
    replicates = replicates,
    distance_breaks = distance_breaks,
    block_size = block_size,
    skip_failed = skip_failed
  )
}
