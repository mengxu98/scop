benchmark_merge_integration_outputs <- function(srt_out, extracted) {
  if (!is.list(extracted)) {
    return(srt_out)
  }
  for (nm in names(extracted$assays)) {
    srt_out[[nm]] <- extracted$assays[[nm]]
  }
  if (length(extracted$reductions) > 0L) {
    for (nm in names(extracted$reductions)) {
      srt_out[[nm]] <- extracted$reductions[[nm]]
    }
  }
  if (length(extracted$graphs) > 0L) {
    for (nm in names(extracted$graphs)) {
      srt_out@graphs[[nm]] <- extracted$graphs[[nm]]
    }
  }
  if (length(extracted$neighbors) > 0L) {
    for (nm in names(extracted$neighbors)) {
      srt_out@neighbors[[nm]] <- extracted$neighbors[[nm]]
    }
  }
  if (is.data.frame(extracted$meta) && ncol(extracted$meta) > 0L) {
    idx <- match(colnames(srt_out), rownames(extracted$meta))
    for (col in colnames(extracted$meta)) {
      srt_out[[col]] <- extracted$meta[[col]][idx]
    }
  }
  if (length(extracted$tools) > 0L) {
    for (nm in names(extracted$tools)) {
      srt_out@tools[[nm]] <- extracted$tools[[nm]]
    }
  }
  srt_out
}

benchmark_run_integration_core <- function(
  srt,
  batch,
  celltype = NULL,
  methods = c("Uncorrected", "Harmony"),
  linear_reduction = "pca",
  nHVF = 2000,
  linear_reduction_dims = 50,
  linear_reduction_dims_use = NULL,
  nonlinear_reduction = "umap",
  perplexity = 30,
  k_graph = 15,
  bio_weight = 0.6,
  batch_weight = 0.4,
  skip_failed = TRUE,
  execution = c("in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  tool_name = "IntegrationBenchmark",
  verbose = TRUE,
  retain_predictions = FALSE,
  original = NULL,
  trajectory = NULL,
  trajectory_root = NULL,
  hvg_n = 2000L,
  ...,
  .method_defaults = list(),
  keep_object = TRUE
) {
  execution <- match.arg(execution)
  integration_benchmark_weights(bio_weight, batch_weight)
  benchmark_assert_number(
    k_graph,
    "k_graph",
    lower = 1,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  benchmark_assert_number(perplexity, "perplexity", lower = 0, strict = TRUE)
  validate_scalar_flag(skip_failed, "skip_failed")
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    missing(batch) || length(batch) != 1L || !batch %in% colnames(srt@meta.data)
  ) {
    log_message(
      "{.arg batch} must be one metadata column in {.arg object}",
      message_type = "error"
    )
  }
  if (!is.null(celltype) && !celltype %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg celltype} must be a metadata column in {.arg object}",
      message_type = "error"
    )
  }
  methods <- unique(vapply(
    methods,
    integration_resolve_method,
    character(1),
    USE.NAMES = FALSE
  ))
  if (length(methods) == 0L) {
    log_message(
      "{.arg methods} must contain at least one integration method",
      message_type = "error"
    )
  }
  extra <- list(...)
  method_params <- normalize_method_params(
    extra[["method_params"]] %||% list(),
    methods,
    integration_resolve_method,
    defaults = .method_defaults
  )
  extra$method_params <- NULL
  labels <- if (!is.null(celltype)) srt[[celltype, drop = TRUE]]
  reference <- benchmark_integration_reference(
    original,
    trajectory,
    trajectory_root,
    srt,
    colnames(srt),
    k_graph,
    hvg_n
  )
  masked <- if (is.null(reference$trajectory)) {
    labels
  } else if (is.null(labels)) {
    reference$trajectory
  } else {
    cbind(
      stats::setNames(as.character(labels), colnames(srt)),
      reference$trajectory
    )
  }
  prepared <- benchmark_model_input(
    srt,
    masked,
    celltype,
    protect = batch,
    task = "integration"
  )
  srt_base <- prepared$object
  context <- benchmark_evaluation_context(
    srt,
    labels,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    withheld = prepared$removed
  )
  context$preservation <- reference
  context$keep_object <- keep_object
  fits <- list()
  base_reductions <- SeuratObject::Reductions(srt_base)
  base_graphs <- SeuratObject::Graphs(srt_base)
  base_neighbors <- SeuratObject::Neighbors(srt_base)
  base_meta_cols <- colnames(srt_base@meta.data)
  base_tools <- names(srt_base@tools)
  for (method in methods) {
    log_message(
      "Benchmark integration method {.val {method}}",
      verbose = verbose
    )
    params <- method_params[[method]]
    seed_src_int <- if ("seed" %in% names(params)) {
      "method_params"
    } else if (!is.null(seed)) {
      "benchmark"
    } else {
      "backend_default"
    }
    eff_seed_int <- params[["seed"]] %||% seed %||% 11L
    if (method == "GLUE") {
      model_seed <- glue_random_seed(
        params[["GLUE_params"]] %||% extra[["GLUE_params"]],
        params[["seed"]],
        check_conflict = TRUE
      )
      if (!is.null(model_seed)) {
        eff_seed_int <- model_seed
        seed_src_int <- "method_params"
      }
    }
    params$seed <- NULL
    defaults <- list(
      linear_reduction = linear_reduction,
      nHVF = nHVF,
      linear_reduction_dims = linear_reduction_dims,
      linear_reduction_dims_use = linear_reduction_dims_use,
      nonlinear_reduction = nonlinear_reduction
    )
    args <- benchmark_method_args(
      list(
        srt_merge = srt_base,
        batch = batch,
        append = TRUE,
        integration_methods = method,
        compute_lisi = FALSE,
        compute_metrics = FALSE,
        verbose = verbose,
        seed = as.integer(eff_seed_int)
      ),
      params,
      c(defaults, extra)
    )
    if (
      method == "Scanorama" && !is.null(args[["Scanorama_params"]][["seed"]])
    ) {
      benchmark_assert_number(
        args[["Scanorama_params"]][["seed"]],
        "seed",
        lower = 0,
        upper = .Machine$integer.max,
        integer = TRUE
      )
    }
    if (
      method == "Coralysis" &&
        !is.null(args[["RunParallelDivisiveICP_params"]][["RNGseed"]])
    ) {
      benchmark_assert_number(
        args[["RunParallelDivisiveICP_params"]][["RNGseed"]],
        "RNGseed",
        lower = 0,
        upper = .Machine$integer.max,
        integer = TRUE
      )
    }
    if (
      method == "Harmony" && !is.null(args[["RunHarmony_params"]][["seed.use"]])
    ) {
      benchmark_assert_number(
        args[["RunHarmony_params"]][["seed.use"]],
        "seed.use",
        lower = 0,
        upper = .Machine$integer.max,
        integer = TRUE
      )
    }
    exec_res <- benchmark_execute_method_call(
      fun_name = "RunIntegration",
      args = args,
      execution = execution,
      extract_mode = "integration",
      extract_opts = list(
        method = method,
        linear_reduction = args$linear_reduction,
        base_assays = SeuratObject::Assays(srt_base),
        keep_object = keep_object,
        base_reductions = base_reductions,
        base_graphs = base_graphs,
        base_neighbors = base_neighbors,
        base_meta_cols = base_meta_cols,
        base_tools = base_tools
      ),
      seed = eff_seed_int,
      requested_seed = seed,
      seed_source = seed_src_int,
      timeout = timeout,
      poll_interval = poll_interval
    )
    fits[[method]] <- benchmark_fit_info(
      exec_res,
      "RunIntegration",
      args,
      method
    )
  }
  benchmark_evaluate_integration(
    srt,
    fits,
    context,
    batch,
    celltype,
    perplexity,
    k_graph,
    bio_weight,
    batch_weight,
    skip_failed,
    tool_name,
    verbose,
    linear_reduction,
    nHVF
  )
}

benchmark_evaluate_integration <- function(
  srt,
  fits,
  context,
  batch,
  celltype = NULL,
  perplexity = 30,
  k_graph = 15,
  bio_weight = 0.6,
  batch_weight = 0.4,
  skip_failed = TRUE,
  tool_name = "IntegrationBenchmark",
  verbose = FALSE,
  linear_reduction = NULL,
  nHVF = NULL,
  original = NULL,
  trajectory = NULL,
  trajectory_root = NULL,
  hvg_n = 2000L
) {
  weights <- integration_benchmark_weights(bio_weight, batch_weight)
  benchmark_assert_number(
    k_graph,
    "k_graph",
    lower = 1,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  benchmark_assert_number(perplexity, "perplexity", lower = 0, strict = TRUE)
  srt_base <- srt_out <- srt
  native <- inherits(srt_base, "Seurat")
  metadata <- if (native) srt_base@meta.data else srt_base
  cells <- rownames(metadata)
  reference <- context$preservation %||%
    benchmark_integration_reference(
      original,
      trajectory,
      trajectory_root,
      srt,
      cells,
      k_graph,
      hvg_n
    )
  evidence <- list()
  context$solution <- if (!is.null(celltype)) {
    benchmark_solution(stats::setNames(metadata[[celltype]], cells))
  }
  if (!is.null(celltype) && identical(batch, celltype)) {
    stop("Batch and biological labels require distinct columns.", call. = FALSE)
  }
  lisi_outputs <- list()
  methods <- names(fits)
  effective_params <- lapply(fits, function(x) x$parameters)
  metrics_list <- runs <- list()
  rep_types <- character()
  lisi_labels <- unique(c(batch, celltype))
  lisi_labels <- lisi_labels[!is.na(lisi_labels) & nzchar(lisi_labels)]
  execution <- context$execution
  poll_interval <- context$poll_interval
  seed <- context$seed
  timeout <- context$timeout
  for (method in methods) {
    exec_res <- fits[[method]]
    if (!identical(exec_res$status, "success")) {
      msg <- exec_res$error
      log_message(
        "Integration method {.val {method}} failed: {msg}",
        message_type = "warning",
        verbose = verbose
      )
      runs[[method]] <- benchmark_fit_summary(method, exec_res, NULL)
      runs[[method]]$representation_type <- NA_character_
      runs[[method]]$latent <- NA_character_
      runs[[method]]$umap <- NA_character_
      if (!isTRUE(skip_failed)) {
        log_message(msg, message_type = "error")
      }
      next
    }
    if (!is.null(exec_res$evaluation_error)) {
      runs[[method]] <- benchmark_fit_summary(
        method,
        exec_res,
        list(
          evaluation_status = "failed",
          error = exec_res$evaluation_error,
          reason = "invalid_representation"
        )
      )
      runs[[method]]$representation_type <- NA_character_
      runs[[method]]$latent <- NA_character_
      runs[[method]]$umap <- NA_character_
      next
    }
    extracted <- exec_res$value
    fits[[method]]$value$assays <- NULL
    latent <- extracted$latent %||% NA_character_
    graph_name <- extracted$graph %||% NA_character_
    umap <- extracted$umap %||% NA_character_
    cluster_col <- extracted$cluster_col %||% NA_character_
    use_graph <- is.na(latent) && !is.na(graph_name)
    if (is.na(latent) && is.na(graph_name)) {
      msg <- paste0(
        "No corrected embedding or integration graph found for ",
        method
      )
      runs[[method]] <- benchmark_fit_summary(
        method,
        exec_res,
        list(
          evaluation_status = "failed",
          error = msg,
          reason = "missing_representation"
        )
      )
      runs[[method]]$representation_type <- NA_character_
      runs[[method]]$latent <- NA_character_
      runs[[method]]$umap <- umap
      if (!isTRUE(skip_failed)) {
        log_message(msg, message_type = "error")
      }
      next
    }

    eval_t0 <- proc.time()[["elapsed"]]
    eval_pack <- tryCatch(
      {
        meta <- metadata
        cluster <- NULL
        if (!is.na(cluster_col) && !is.null(extracted$meta[[cluster_col]])) {
          cluster <- make.unique(c(names(meta), ".scop_cluster"))[[
            ncol(meta) + 1L
          ]]
          meta[[cluster]] <- extracted$meta[cells, cluster_col]
        }
        if (use_graph) {
          graph <- extracted$graphs[[graph_name]]
          if (
            is.null(graph) ||
              !setequal(rownames(graph), cells) ||
              !setequal(colnames(graph), cells)
          ) {
            stop("Unaligned integration graph.")
          }
          g_eval <- collect_integration_graph_metrics(
            meta,
            graph,
            batch,
            celltype,
            cluster
          )
          lisi <- as.data.frame(
            g_eval$lisi_scores,
            row.names = cells,
            check.names = FALSE
          )
          raw <- g_eval$metrics
          raw$n_evaluated <- rep(NA_integer_, nrow(raw))
          type <- "graph"
        } else {
          emb <- SeuratObject::Embeddings(extracted$reductions[[latent]])
          if (!setequal(rownames(emb), cells) || anyDuplicated(rownames(emb))) {
            stop("Unaligned integration embedding.")
          }
          emb <- emb[cells, , drop = FALSE]
          lisi <- thisutils::compute_lisi(
            X = emb,
            meta_data = meta,
            label_colnames = lisi_labels,
            perplexity = perplexity,
            tol = 1e-5,
            max_iter = 50,
            knn_algorithm = "auto",
            cores = NULL
          )
          lisi <- lisi[cells, , drop = FALSE]
          type <- extracted$representation_type %||% "embedding"
        }
        colnames(lisi) <- make.names(
          paste0(method, "_", lisi_labels, "_LISI"),
          unique = TRUE
        )
        lisi_result <- list(
          scores = lisi,
          label_colnames = lisi_labels,
          colnames = names(lisi),
          reductions = latent,
          reduction = latent,
          graph = graph_name,
          perplexity = perplexity,
          dims = if (!use_graph) {
            stats::setNames(list(seq_len(ncol(emb))), latent)
          },
          knn_algorithm = if (!use_graph) "auto",
          tol = if (!use_graph) 1e-5,
          max_iter = if (!use_graph) 50
        )
        if (!use_graph) {
          raw <- collect_integration_metrics(
            meta,
            emb,
            batch,
            celltype,
            cluster,
            lisi_tool_name = lisi_result,
            lisi_prefix = method,
            k_graph = k_graph
          )
        }
        if (!is.data.frame(raw) || !nrow(raw)) {
          stop("No integration metrics could be computed.")
        }
        detail <- benchmark_integration_evidence(
          reference,
          cells,
          meta[[batch]],
          if (!is.null(celltype)) meta[[celltype]],
          if (!use_graph) emb,
          if (use_graph) graph,
          extracted$features,
          k_graph
        )
        if (!is.null(detail$metrics)) {
          raw <- rbind(raw, detail$metrics[, names(raw), drop = FALSE])
          evidence[[method]] <- detail
        }
        if (
          native &&
            !identical(context$producer, "EvaluateBenchmark") &&
            !identical(context$keep_object, FALSE)
        ) {
          collisions <- intersect(
            c(names(extracted$meta), names(lisi)),
            lisi_labels
          )
          if (length(collisions)) {
            stop(
              "Integration output conflicts with evaluation metadata: ",
              paste(collisions, collapse = ", "),
              ". Rename the input field."
            )
          }
          srt_next <- benchmark_merge_integration_outputs(srt_out, extracted)
          srt_next@meta.data[, names(lisi)] <- lisi
          srt_next@tools[[paste0(method, "_LISI")]] <- lisi_result
          srt_out <- srt_next
        }
        lisi_outputs[[method]] <- lisi
        list(ok = TRUE, raw = raw, rep_type = type)
      },
      error = function(e) list(ok = FALSE, error = conditionMessage(e))
    )
    eval_time_s <- unname(proc.time()[["elapsed"]] - eval_t0)
    if (!isTRUE(eval_pack$ok)) {
      msg <- eval_pack$error
      log_message(
        "Integration evaluation for {.val {method}} failed: {msg}",
        message_type = "warning",
        verbose = verbose
      )
      runs[[method]] <- benchmark_fit_summary(
        method,
        exec_res,
        list(
          evaluation_status = "failed",
          error = msg,
          reason = "evaluation_error",
          evaluation_time_s = eval_time_s
        )
      )
      runs[[method]]$representation_type <- if (use_graph) {
        "graph"
      } else {
        "embedding"
      }
      runs[[method]]$latent <- latent
      runs[[method]]$umap <- umap
      if (!isTRUE(skip_failed)) {
        log_message(msg, message_type = "error")
      }
      next
    }

    raw <- eval_pack$raw
    raw$method <- method
    metrics_list[[method]] <- raw
    rep_types[[method]] <- eval_pack$rep_type
    measured <- is.finite(raw$scaled) & raw$category %in% c("bio", "batch")
    required <- names(weights)[weights > 0]
    state <- if (!any(measured)) {
      "unscorable"
    } else if (
      all(required %in% raw$category[measured]) &&
        all(is.finite(raw$scaled[raw$category %in% required]))
    ) {
      "success"
    } else {
      "partial"
    }
    runs[[method]] <- benchmark_fit_summary(
      method,
      exec_res,
      list(
        evaluation_status = state,
        evaluation_time_s = eval_time_s,
        reason = if (state == "unscorable") {
          "no_evaluable_components"
        } else if (state == "partial") {
          "missing_integration_metrics"
        } else {
          ""
        }
      )
    )
    runs[[method]]$representation_type <- eval_pack$rep_type
    runs[[method]]$latent <- latent
    runs[[method]]$umap <- umap
  }

  included <- lapply(metrics_list, function(raw) {
    sort(
      as.character(raw$metric[
        is.finite(raw$scaled) & raw$category %in% names(weights)[weights > 0]
      ]),
      method = "radix"
    )
  })
  comparison <- vapply(
    names(metrics_list),
    function(m) paste(c(rep_types[[m]], included[[m]]), collapse = "/"),
    character(1)
  )
  policy <- list(
    batch = batch,
    celltype = celltype,
    k_graph = k_graph,
    perplexity = perplexity,
    metric_version = "1.0",
    bio_weight = bio_weight,
    batch_weight = batch_weight,
    normalized_weights = weights,
    representation_types = rep_types,
    components = included,
    comparison_groups = comparison,
    batch_fingerprint = benchmark_solution(stats::setNames(
      metadata[[batch]],
      cells
    ))$fingerprint,
    silhouette = list(
      sampling = "stratified_without_replacement",
      max_cells = 800L,
      seed = 11L
    ),
    graph_lisi = "positive_edge_mass_without_self",
    embedding_lisi = "euclidean_perplexity_weighted",
    k_effective = min(k_graph, length(cells) - 1L),
    reference_hash = benchmark_solution(reference$original)$fingerprint,
    trajectory_hash = benchmark_solution(reference$trajectory)$fingerprint,
    trajectory_root = reference$root,
    root_source = reference$root_source,
    hvg_n = reference$hvg_n,
    trajectory_distance = "unweighted_union_knn_shortest_path_spearman",
    feature_rule = "common_gene_variance_overlap_and_per_cell_pearson",
    isolated_label = "mean_within_label_knn_recall_for_single_batch_types"
  )
  if (length(metrics_list) == 0L) {
    failed <- lapply(runs, function(x) {
      list(
        evaluation_status = x$evaluation_status,
        error = x$error,
        reason = x$reason,
        evaluation_time_s = x$evaluation_time_s
      )
    })
    result <- benchmark_collect_scores(
      "integration",
      fits,
      failed,
      rbind(
        benchmark_measure("overall"),
        benchmark_measure("bio", category = "bio"),
        benchmark_measure("batch", category = "batch")
      ),
      context,
      policy,
      artifacts = list(
        tool_name = tool_name,
        batch = batch,
        celltype = celltype,
        original = if (isTRUE(context$retain_predictions)) reference$original,
        trajectory = if (isTRUE(context$retain_predictions)) {
          reference$trajectory
        },
        evaluation_data = if (isTRUE(context$retain_predictions)) {
          metadata[, lisi_labels, drop = FALSE]
        }
      ),
      parameters = list(
        perplexity = perplexity,
        k_graph = k_graph,
        bio_weight = bio_weight,
        batch_weight = batch_weight,
        hvg_n = reference$hvg_n,
        trajectory_root = if (reference$root_source == "user") reference$root
      )
    )
    if (
      native &&
        !identical(context$producer, "EvaluateBenchmark") &&
        !identical(context$keep_object, FALSE)
    ) {
      srt_out@tools[[tool_name]] <- benchmark_strip_object(result)
    }
    return(list(object = srt_out, result = result))
  }
  metrics_raw_df <- do.call(rbind, metrics_list)
  rownames(metrics_raw_df) <- NULL
  overall_df <- integration_overall_scores(
    metrics_raw_df,
    bio_weight = bio_weight,
    batch_weight = batch_weight
  )
  runs_df <- do.call(rbind, runs)
  runs_df$comparison_group <- unname(comparison[as.character(runs_df$method)])
  rownames(runs_df) <- NULL
  summary_df <- integration_summary_wide(metrics_raw_df, overall_df, runs_df)
  pm_idx <- match(summary_df$method, runs_df$method)
  summary_df$peak_memory_mb <- ifelse(
    is.na(pm_idx),
    NA_real_,
    as.numeric(runs_df$peak_memory_mb[pm_idx])
  )
  if (!"error" %in% colnames(summary_df)) {
    err_idx <- match(summary_df$method, runs_df$method)
    summary_df$error <- ifelse(is.na(err_idx), "", runs_df$error[err_idx])
  }
  failed_runs <- runs_df[runs_df$status != "success", , drop = FALSE]
  if (nrow(failed_runs) > 0L) {
    failed_missing <- setdiff(failed_runs$method, summary_df$method)
    if (length(failed_missing) > 0L) {
      failed_sub <- failed_runs[
        failed_runs$method %in% failed_missing,
        ,
        drop = FALSE
      ]
      pad_rows <- summary_df[rep(1L, nrow(failed_sub)), , drop = FALSE]
      for (col in colnames(pad_rows)) {
        if (is.numeric(pad_rows[[col]])) {
          pad_rows[[col]] <- NA_real_
        } else {
          pad_rows[[col]] <- NA_character_
        }
      }
      pad_rows$method <- failed_sub$method
      pad_rows$status <- failed_sub$status
      pad_rows$error <- failed_sub$error
      pad_rows$runtime_s <- failed_sub$runtime_s
      pad_rows$peak_memory_mb <- failed_sub$peak_memory_mb
      if ("latent" %in% colnames(pad_rows)) {
        pad_rows$latent <- failed_sub$latent
      }
      if ("umap" %in% colnames(pad_rows)) {
        pad_rows$umap <- failed_sub$umap
      }
      summary_df <- rbind(summary_df, pad_rows)
      rownames(summary_df) <- NULL
    }
  }

  metrics_df <- metrics_raw_df
  metrics_df$raw_value <- metrics_df$value
  core_mask <- metrics_df$category %in% c("bio", "batch")
  metrics_df$value[core_mask] <- metrics_df$scaled[core_mask]
  metrics_df$direction[core_mask] <- "higher"
  metrics_df$status <- "success"
  agg_rows <- do.call(
    rbind,
    lapply(seq_len(nrow(overall_df)), function(i) {
      data.frame(
        method = overall_df$method[[i]],
        metric = c("overall", "bio", "batch"),
        category = c("accuracy", "bio", "batch"),
        value = c(
          overall_df$overall[[i]],
          overall_df$bio[[i]],
          overall_df$batch[[i]]
        ),
        scaled = c(
          overall_df$overall[[i]],
          overall_df$bio[[i]],
          overall_df$batch[[i]]
        ),
        raw_value = c(
          overall_df$overall[[i]],
          overall_df$bio[[i]],
          overall_df$batch[[i]]
        ),
        direction = rep("higher", 3L),
        status = rep("success", 3L),
        stringsAsFactors = FALSE
      )
    })
  )
  metrics_df <- rbind(
    agg_rows,
    metrics_df[, colnames(agg_rows), drop = FALSE]
  )
  eff_metrics <- benchmark_resource_metrics(context, summary_df$peak_memory_mb)
  eff_rows <- do.call(
    rbind,
    lapply(seq_len(nrow(summary_df)), function(i) {
      vals <- as.numeric(unlist(
        summary_df[i, eff_metrics, drop = FALSE],
        use.names = FALSE
      ))
      data.frame(
        method = summary_df$method[[i]],
        metric = eff_metrics,
        category = rep("efficiency", length(eff_metrics)),
        value = vals,
        scaled = vals,
        raw_value = vals,
        direction = rep("lower", length(eff_metrics)),
        status = rep(summary_df$status[[i]], length(eff_metrics)),
        stringsAsFactors = FALSE
      )
    })
  )
  metrics_df <- rbind(metrics_df, eff_rows)
  rownames(metrics_df) <- NULL
  metrics_df$comparison_group <- unname(comparison[as.character(
    metrics_df$method
  )])
  metrics_df$group_ranking <- metrics_df$category %in%
    c("bio", "batch", "accuracy")
  metrics_df$group_comparable <- metrics_df$group_ranking |
    metrics_df$category == "efficiency"
  metrics_df$ranking <- metrics_df$group_ranking &
    length(unique(comparison)) == 1L
  metrics_df$comparable <- metrics_df$ranking |
    metrics_df$category == "efficiency"
  metrics_df$target <- NA_real_
  metrics_df$n_evaluated <- ifelse(
    metrics_df$category != "efficiency" & is.finite(metrics_df$value),
    length(cells),
    NA_integer_
  )
  for (method in names(lisi_outputs)) {
    source <- metrics_list[[method]]
    selected <- metrics_df$method == method &
      metrics_df$metric %in% c("batch_ASW_mixing", "celltype_ASW")
    metrics_df$n_evaluated[selected] <- source$n_evaluated[match(
      metrics_df$metric[selected],
      source$metric
    )]
    extra <- evidence[[method]]$metrics
    if (!is.null(extra)) {
      use <- metrics_df$method == method & metrics_df$metric %in% extra$metric
      metrics_df$n_evaluated[use] <- extra$n_evaluated[match(
        metrics_df$metric[use],
        extra$metric
      )]
      metrics_df$group_comparable[use] <- TRUE
      metrics_df$comparable[use] <- length(unique(comparison)) == 1L
    }
    for (i in seq_along(lisi_labels)) {
      use <- metrics_df$method == method &
        metrics_df$metric %in%
          c(c("iLISI", "cLISI")[[i]], paste0(lisi_labels[[i]], "_LISI_mean"))
      metrics_df$n_evaluated[use] <- sum(is.finite(lisi_outputs[[method]][, i]))
    }
    for (key in c("bio", "batch", "overall")) {
      row <- metrics_df$method == method & metrics_df$metric == key
      if (!any(is.finite(metrics_df$value[row]))) {
        next
      }
      group <- if (key == "overall") names(weights)[weights > 0] else key
      matched <- metrics_df$method == method &
        metrics_df$category %in% group &
        !metrics_df$metric %in% c("bio", "batch") &
        is.finite(metrics_df$value)
      support <- unique(metrics_df$n_evaluated[matched])
      metrics_df$n_evaluated[row] <- if (length(support) == 1L) {
        support
      } else {
        NA_integer_
      }
    }
  }

  result <- new_benchmark_result(
    task = "integration",
    summary = summary_df,
    metrics = metrics_df,
    predictions = NULL,
    artifacts = list(
      raw_predictions = if (isTRUE(context$retain_predictions)) {
        lapply(fits, function(fit) fit$value)
      },
      prediction_scope = if (isTRUE(context$retain_predictions)) {
        "complete"
      } else {
        "native"
      },
      prediction_hash = if (isTRUE(context$retain_predictions)) {
        rlang::hash(lapply(fits, function(fit) fit$value))
      },
      evaluation_data = if (isTRUE(context$retain_predictions)) {
        metadata[, lisi_labels, drop = FALSE]
      },
      batch = batch,
      celltype = celltype,
      tool_name = tool_name,
      representation_types = rep_types,
      reductions = stats::setNames(runs_df$latent, runs_df$method),
      umaps = stats::setNames(runs_df$umap, runs_df$method),
      lisi_cols = unlist(lapply(lisi_outputs, names), use.names = FALSE),
      preservation = benchmark_bind_table(evidence, "per_cell"),
      isolated_labels = lapply(evidence, function(x) x$isolated),
      original = if (isTRUE(context$retain_predictions)) reference$original,
      trajectory = if (isTRUE(context$retain_predictions)) reference$trajectory,
      lisi_scores = lisi_outputs
    ),
    runs = runs_df,
    object = NULL,
    provenance = benchmark_collect_provenance(
      producer = if (context$producer == "EvaluateBenchmark") {
        context$producer
      } else {
        "RunBenchmark"
      },
      extra = list(
        withheld = context$withheld,
        input = context$input,
        solution = context$solution
      ),
      execution = execution,
      poll_interval = poll_interval,
      timing_scope = "fit_only",
      input_dimensions = list(
        n_features = if (native) nrow(srt_base) else NA_integer_,
        n_cells = length(cells)
      ),
      evaluation_policy = policy
    ),
    parameters = list(
      methods = methods,
      method_params = effective_params,
      linear_reduction = if (length(methods) == 1L) {
        effective_params[[1L]]$linear_reduction
      } else {
        linear_reduction
      },
      nHVF = if (length(methods) == 1L) effective_params[[1L]]$nHVF else nHVF,
      hvg_n = reference$hvg_n,
      trajectory_root = if (reference$root_source == "user") reference$root,
      perplexity = perplexity,
      k_graph = k_graph,
      bio_weight = bio_weight,
      batch_weight = batch_weight,
      execution = execution,
      seed = seed,
      timeout = timeout
    ),
    extra = list(
      batch = batch,
      celltype = celltype
    )
  )
  if (
    native &&
      !identical(context$producer, "EvaluateBenchmark") &&
      !identical(context$keep_object, FALSE)
  ) {
    srt_out@tools[[tool_name]] <- benchmark_strip_object(result)
  }
  list(object = srt_out, result = result)
}
