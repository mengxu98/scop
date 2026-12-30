run_integration_methods <- function(
  args,
  integration_methods,
  runner = RunIntegration
) {
  result <- NULL

  for (i in seq_along(integration_methods)) {
    method_args <- args
    if (i > 1L) {
      method_args[["srt_merge"]] <- result
      method_args[["srt_list"]] <- NULL
    }
    method_args[["integration_method"]] <- NULL
    method_args[["integration_methods"]] <- integration_methods[[i]]
    result <- invoke_fun(runner, method_args)
  }

  result
}

collect_integration_metrics <- function(
  srt,
  reduction,
  batch_col,
  celltype_col = NULL,
  cluster_col = NULL,
  lisi_tool_name = NULL,
  lisi_prefix = NULL,
  k_graph = 15
) {
  meta <- if (is.data.frame(srt)) srt else srt@meta.data
  emb <- if (is.data.frame(srt)) {
    reduction
  } else {
    Seurat::Embeddings(srt, reduction = reduction)
  }
  summary_list <- list()
  support <- integer()
  if (!is.null(batch_col) && batch_col %in% colnames(meta)) {
    silhouette <- metric_silhouette(
      embeddings = emb,
      labels = meta[[batch_col]],
      maximize = FALSE
    )
    summary_list[["batch_ASW_mixing"]] <- silhouette$value
    support[["batch_ASW_mixing"]] <- silhouette$n_evaluated
  }
  if (!is.null(celltype_col) && celltype_col %in% colnames(meta)) {
    silhouette <- metric_silhouette(
      embeddings = emb,
      labels = meta[[celltype_col]],
      maximize = TRUE
    )
    summary_list[["celltype_ASW"]] <- silhouette$value
    support[["celltype_ASW"]] <- silhouette$n_evaluated
    summary_list[["celltype_graph_connectivity"]] <- tryCatch(
      metric_graph_connectivity(
        embeddings = emb,
        labels = meta[[celltype_col]],
        k = k_graph
      ),
      error = function(e) NA_real_
    )
  }
  if (
    !is.null(cluster_col) &&
      cluster_col %in% colnames(meta) &&
      !is.null(celltype_col) &&
      celltype_col %in% colnames(meta)
  ) {
    metrics <- classification_metrics_compute(
      predicted = meta[[cluster_col]],
      truth = meta[[celltype_col]]
    )
    summary_list[["celltype_NMI"]] <- metrics[["nmi"]]
    summary_list[["celltype_ARI"]] <- metrics[["ari"]]
    summary_list[["celltype_purity"]] <- metrics[["purity"]]
  }
  if (
    is.list(lisi_tool_name) ||
      (!is.null(lisi_tool_name) &&
        !is.data.frame(srt) &&
        lisi_tool_name %in% names(srt@tools))
  ) {
    lisi_res <- if (is.list(lisi_tool_name)) {
      lisi_tool_name
    } else {
      srt@tools[[lisi_tool_name]]
    }
    if (!is.null(lisi_res$label_colnames) && !is.null(lisi_res$scores)) {
      for (label in lisi_res$label_colnames) {
        cols <- colnames(lisi_res$scores)
        cols <- cols[endsWith(cols, paste0("_", make.names(label), "_LISI"))]
        if (!is.null(lisi_prefix)) {
          cols <- cols[
            startsWith(cols, paste0(make.names(lisi_prefix), "_")) |
              grepl(
                paste0(".", make.names(lisi_prefix), "_"),
                cols,
                fixed = TRUE
              )
          ]
        }
        if (length(cols) > 0) {
          summary_list[[paste0(label, "_LISI_mean")]] <- mean(
            as.numeric(as.matrix(lisi_res$scores[, cols, drop = FALSE])),
            na.rm = TRUE
          )
        }
      }
    }
  }
  if (length(summary_list) == 0L) {
    raw_df <- data.frame(
      metric = character(),
      value = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    raw_df <- data.frame(
      metric = names(summary_list),
      value = unlist(summary_list, use.names = FALSE),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }
  result <- format_integration_metrics(
    raw_df = raw_df,
    srt = srt,
    batch_col = batch_col,
    celltype_col = celltype_col
  )
  result$n_evaluated <- unname(support[result$metric])
  result
}

resolve_cluster_algorithm_index <- function(cluster_algorithm) {
  cluster_algorithms <- c("louvain", "slm", "leiden")
  if (!cluster_algorithm %in% cluster_algorithms) {
    log_message(
      "{.arg cluster_algorithm} must be one of {.val {cluster_algorithms}}",
      message_type = "error"
    )
  }

  switch(
    EXPR = tolower(cluster_algorithm),
    "louvain" = 1,
    "slm" = 3,
    "leiden" = 4
  )
}

validate_nonlinear_reductions <- function(
  nonlinear_reduction,
  allowed = c(
    "umap",
    "umap-naive",
    "tsne",
    "dm",
    "phate",
    "pacmap",
    "trimap",
    "largevis",
    "fr"
  )
) {
  if (any(!nonlinear_reduction %in% allowed)) {
    log_message(
      "{.arg nonlinear_reduction} must be one of {.val {allowed}}",
      message_type = "error"
    )
  }

  invisible(nonlinear_reduction)
}

validate_integration_input_cells <- function(srt_list, srt_merge) {
  if (is.null(srt_list) && is.null(srt_merge)) {
    log_message(
      "{.arg srt_list} and {.arg srt_merge} were all empty",
      message_type = "error"
    )
  }
  if (!is.null(srt_list) && !is.null(srt_merge)) {
    list_cells <- sort(unique(unlist(lapply(srt_list, colnames))))
    merge_cells <- sort(unique(colnames(srt_merge)))
    if (!identical(list_cells, merge_cells)) {
      log_message(
        "{.arg srt_list} and {.arg srt_merge} have different cells",
        message_type = "error"
      )
    }
  }
  invisible(TRUE)
}

find_neighbors_and_clusters <- function(
  srt,
  reduction,
  dims_use,
  graph_prefix,
  graph_snn,
  cluster_colname,
  HVF,
  neighbor_metric,
  neighbor_k,
  cluster_algorithm,
  cluster_algorithm_index,
  cluster_resolution,
  run_find_neighbors = TRUE,
  verbose,
  stop_on_error = FALSE,
  seed = 0L
) {
  neighbor_k_use <- min(as.integer(neighbor_k), max(1L, ncol(srt) - 1L))
  if (!identical(neighbor_k_use, as.integer(neighbor_k))) {
    log_message(
      "Adjust neighbor k from {.val {neighbor_k}} to {.val {neighbor_k_use}} for small-sample clustering",
      verbose = verbose
    )
  }
  srt <- tryCatch(
    {
      if (isTRUE(run_find_neighbors)) {
        srt <- FindNeighbors(
          object = srt,
          reduction = reduction,
          dims = dims_use,
          annoy.metric = neighbor_metric,
          k.param = neighbor_k_use,
          graph.name = paste0(graph_prefix, c("KNN", "SNN")),
          verbose = FALSE
        )
      }

      log_message(
        "Perform {.fn Seurat::FindClusters} with {.val {cluster_algorithm}}",
        verbose = verbose
      )
      cluster <- function(...) {
        FindClusters(
          object = srt,
          resolution = cluster_resolution,
          algorithm = cluster_algorithm_index,
          random.seed = seed,
          graph.name = graph_snn,
          verbose = FALSE,
          ...
        )
      }
      srt <- if (
        identical(tolower(cluster_algorithm), "leiden") &&
          "leiden_method" %in%
            names(formals(utils::getS3method(
              "FindClusters",
              "Seurat",
              envir = asNamespace("Seurat")
            )))
      ) {
        cluster(leiden_method = "igraph")
      } else {
        cluster()
      }
      log_message("Reorder clusters...")
      srt <- srt_reorder(
        srt,
        features = HVF,
        reorder_by = "seurat_clusters",
        layer = "data"
      )
      srt[["seurat_clusters"]] <- NULL
      srt[[cluster_colname]] <- SeuratObject::Idents(srt)
      srt
    },
    error = function(error) {
      if (isTRUE(stop_on_error)) {
        stop(error)
      }
      err_msg <- conditionMessage(error)
      err_msg <- gsub("{", "{{", err_msg, fixed = TRUE)
      err_msg <- gsub("}", "}}", err_msg, fixed = TRUE)
      log_message(err_msg, message_type = "warning", verbose = verbose)
      log_message(
        "Error when performing {.fn Seurat::FindClusters}. Skip this step",
        message_type = "warning",
        verbose = verbose
      )
      srt
    }
  )

  return(srt)
}

resolve_linear_dims_use <- function(
  srt,
  reduction,
  linear_reduction_dims_use = NULL,
  normalization_method = "LogNormalize",
  reduction_method = NULL,
  verbose = FALSE
) {
  if (!is.null(linear_reduction_dims_use)) {
    return(linear_reduction_dims_use)
  }
  RunDimsEstimate(
    object = srt,
    reduction = reduction,
    reduction_method = reduction_method,
    skip_first = normalization_method == "TFIDF",
    use_stored = TRUE,
    verbose = verbose
  )
}

run_nonlinear_reduction <- function(
  srt,
  prefix,
  reduction_use = NULL,
  reduction_dims = NULL,
  graph_use = NULL,
  neighbor_use = NULL,
  nonlinear_reduction,
  nonlinear_reduction_dims,
  nonlinear_reduction_params,
  force_nonlinear_reduction,
  seed,
  verbose
) {
  if (
    !is.null(reduction_use) && reduction_use %in% SeuratObject::Reductions(srt)
  ) {
    available_dims <- seq_len(
      ncol(Seurat::Embeddings(srt, reduction = reduction_use))
    )
    reduction_dims <- intersect(reduction_dims, available_dims)
    if (length(reduction_dims) == 0) {
      log_message(
        "No valid dimensions remain for {.arg reduction_use = '{reduction_use}'}",
        message_type = "warning",
        verbose = verbose
      )
      return(srt)
    }
  }
  if (
    "umap" %in%
      nonlinear_reduction &&
      length(unique(nonlinear_reduction_dims)) > 1L &&
      !is.null(reduction_use) &&
      is.null(graph_use) &&
      is.null(neighbor_use)
  ) {
    old_cache <- options(
      scop.integration_umap_cache = new.env(parent = emptyenv())
    )
    on.exit(options(old_cache), add = TRUE)
  }
  srt <- tryCatch(
    {
      for (nr in nonlinear_reduction) {
        params_use <- nonlinear_reduction_params
        if (nr %in% c("fr")) {
          params_use[["n.neighbors"]] <- NULL
        }
        for (n in nonlinear_reduction_dims) {
          srt <- RunDimsReduction(
            srt,
            prefix = prefix,
            reduction_use = reduction_use,
            reduction_dims = reduction_dims,
            graph_use = graph_use,
            neighbor_use = neighbor_use,
            nonlinear_reduction = nr,
            nonlinear_reduction_dims = n,
            nonlinear_reduction_params = params_use,
            force_nonlinear_reduction = force_nonlinear_reduction,
            verbose = verbose,
            seed = seed
          )
        }
      }
      srt
    },
    error = function(error) {
      err_msg <- conditionMessage(error)
      err_msg <- gsub("{", "{{", err_msg, fixed = TRUE)
      err_msg <- gsub("}", "}}", err_msg, fixed = TRUE)
      log_message(err_msg, message_type = "warning", verbose = verbose)
      log_message(
        "Error when performing nonlinear dimension reduction. Skip this step",
        message_type = "warning",
        verbose = verbose
      )
      srt
    }
  )

  return(srt)
}

finalize_integration_workflow <- function(
  srt_integrated,
  srt_merge_raw,
  assay,
  prefix,
  HVF,
  reduction = NULL,
  dims_use = NULL,
  graph_prefix = paste0(prefix, "_"),
  graph_snn = paste0(prefix, "_SNN"),
  cluster_colname = paste0(prefix, "clusters"),
  hvf_key = paste0(prefix, "_HVF"),
  append_pattern = paste0(assay, "|", prefix, "|Default_reduction"),
  neighbor_use = NULL,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_algorithm_index = 1,
  cluster_resolution = 0.6,
  run_find_neighbors = TRUE,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  append = TRUE,
  extra_misc = list(),
  join_raw_assay5 = FALSE,
  restore_after_append = FALSE,
  seed = 11,
  verbose = TRUE
) {
  srt_integrated <- find_neighbors_and_clusters(
    srt = srt_integrated,
    reduction = reduction,
    dims_use = dims_use,
    graph_prefix = graph_prefix,
    graph_snn = graph_snn,
    cluster_colname = cluster_colname,
    HVF = HVF,
    neighbor_metric = neighbor_metric,
    neighbor_k = neighbor_k,
    cluster_algorithm = cluster_algorithm,
    cluster_algorithm_index = cluster_algorithm_index,
    cluster_resolution = cluster_resolution,
    seed = seed,
    run_find_neighbors = run_find_neighbors,
    verbose = verbose
  )

  srt_integrated <- run_nonlinear_reduction(
    srt = srt_integrated,
    prefix = prefix,
    reduction_use = reduction,
    reduction_dims = dims_use,
    graph_use = graph_snn,
    neighbor_use = neighbor_use,
    nonlinear_reduction = nonlinear_reduction,
    nonlinear_reduction_dims = nonlinear_reduction_dims,
    nonlinear_reduction_params = nonlinear_reduction_params,
    force_nonlinear_reduction = force_nonlinear_reduction,
    seed = seed,
    verbose = verbose
  )

  SeuratObject::DefaultAssay(srt_integrated) <- assay
  SeuratObject::VariableFeatures(srt_integrated) <- HVF
  srt_integrated@misc[[hvf_key]] <- HVF
  for (nm in names(extra_misc)) {
    srt_integrated@misc[[nm]] <- extra_misc[[nm]]
  }

  if (isTRUE(append) && !is.null(srt_merge_raw)) {
    srt_output <- srt_merge_raw
    if (
      isTRUE(join_raw_assay5) &&
        assay %in% SeuratObject::Assays(srt_output) &&
        inherits(Seurat::GetAssay(srt_output, assay = assay), "Assay5")
    ) {
      srt_output <- disk_join_seurat_layers(srt_output, assay = assay)
    }
    srt_output <- srt_append(
      srt_raw = srt_output,
      srt_append = srt_integrated,
      pattern = append_pattern,
      overwrite = TRUE,
      verbose = FALSE
    )
    if (isTRUE(restore_after_append)) {
      SeuratObject::DefaultAssay(srt_output) <- assay
      SeuratObject::VariableFeatures(srt_output) <- HVF
      srt_output@misc[[hvf_key]] <- HVF
      for (nm in names(extra_misc)) {
        srt_output@misc[[nm]] <- extra_misc[[nm]]
      }
    }
    return(srt_output)
  }
  srt_integrated
}

metric_graph_connectivity <- function(
  embeddings,
  labels,
  k = 15,
  backend = "r"
) {
  backend <- match.arg(backend, "r")

  embeddings <- as.matrix(embeddings)
  storage.mode(embeddings) <- "double"
  if (nrow(embeddings) != length(labels)) {
    log_message(
      "{.arg embeddings} rows must match {.arg labels} length",
      message_type = "error"
    )
  }

  labels <- as.factor(labels)
  keep <- !is.na(labels)
  embeddings <- embeddings[keep, , drop = FALSE]
  labels <- droplevels(labels[keep])
  if (nrow(embeddings) < 3 || nlevels(labels) < 1) {
    return(NA_real_)
  }

  k_use <- min(as.integer(k), nrow(embeddings) - 1L)
  if (k_use < 1) {
    return(NA_real_)
  }

  edges <- graph_conn_edges_r(
    embeddings = embeddings,
    k = k_use
  )

  graph_conn_score(
    edges = edges,
    labels = labels
  )
}

graph_conn_edges_from_index <- function(
  index,
  k,
  remove_self = TRUE
) {
  rows <- seq_len(nrow(index))
  nn <- lapply(rows, function(i) {
    idx <- as.integer(index[i, ])
    idx <- idx[!is.na(idx) & idx >= 1L]
    if (isTRUE(remove_self)) {
      idx <- idx[idx != i]
    }
    idx[seq_len(min(k, length(idx)))]
  })

  cbind(
    rep(rows, lengths(nn)),
    unlist(nn, use.names = FALSE)
  )
}

graph_conn_edges_r <- function(embeddings, k) {
  if (
    isTRUE(check_r("BiocNeighbors", install = FALSE, verbose = FALSE)[[
      "BiocNeighbors"
    ]])
  ) {
    find_knn <- get_namespace_fun("BiocNeighbors", "findKNN")
    kmknn_param <- get_namespace_fun("BiocNeighbors", "KmknnParam")
    knn <- find_knn(
      embeddings,
      k = k,
      BNPARAM = kmknn_param(distance = "Euclidean"),
      num.threads = 1L
    )
    return(graph_conn_edges_from_index(
      index = knn$index,
      k = k,
      remove_self = FALSE
    ))
  }
  if (ncol(embeddings) > 0L && all(is.finite(embeddings))) {
    return(graph_conn_edges_from_index(
      graph_knn_double(embeddings, k),
      k = k,
      remove_self = FALSE
    ))
  }
  n <- nrow(embeddings)
  dist_values <- as.vector(stats::dist(embeddings))
  index <- matrix(NA_integer_, nrow = n, ncol = k)
  for (i in seq_len(n)) {
    row_dist <- numeric(n)
    if (i > 1L) {
      j <- seq_len(i - 1L)
      row_dist[j] <- dist_values[n * (j - 1L) - j * (j - 1L) / 2L + (i - j)]
    }
    if (i < n) {
      j <- seq.int(i + 1L, n)
      row_dist[j] <- dist_values[n * (i - 1L) - i * (i - 1L) / 2L + (j - i)]
    }
    row_dist[i] <- Inf
    index[i, ] <- as.integer(order(row_dist)[seq_len(k)])
  }
  graph_conn_edges_from_index(
    index = index,
    k = k,
    remove_self = FALSE
  )
}


graph_conn_score <- function(edges, labels) {
  if (is.null(edges) || nrow(edges) == 0L) {
    return(NA_real_)
  }

  graph <- igraph::graph_from_edgelist(edges, directed = FALSE)
  graph <- igraph::simplify(graph)
  per_label <- tapply(seq_along(labels), labels, function(idx) {
    if (length(idx) <= 1) {
      return(1)
    }
    comps <- igraph::components(igraph::induced_subgraph(graph, vids = idx))
    max(comps$csize) / length(idx)
  })
  mean(unlist(per_label), na.rm = TRUE)
}
silhouette_sample <- function(labels, n_max, seed) {
  n <- length(labels)
  if (!is.finite(n_max) || n_max < 10L || n <= n_max) {
    return(seq_len(n))
  }
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  groups <- split(seq_len(n), labels, drop = TRUE)
  if (length(groups) >= n_max) {
    return(sample.int(n, n_max))
  }
  sizes <- lengths(groups)
  quota <- n_max * (sizes / n)
  minimum <- pmin(sizes, 2L)
  if (sum(minimum) > n_max) {
    minimum[] <- 1L
  }
  take <- pmax(minimum, floor(quota))
  while (sum(take) > n_max) {
    i <- which.max(ifelse(take > minimum, take - quota, -Inf))
    take[i] <- take[i] - 1L
  }
  while (sum(take) < n_max) {
    i <- which.max(ifelse(take < sizes, quota - take, -Inf))
    take[i] <- take[i] + 1L
  }
  index <- unlist(
    Map(
      function(ids, count) {
        ids[sample.int(length(ids), count)]
      },
      groups,
      take
    ),
    use.names = FALSE
  )
  stopifnot(length(index) == n_max, !anyDuplicated(index))
  index
}

metric_silhouette <- function(
  embeddings,
  labels,
  maximize = TRUE,
  n_max = 800L,
  seed = 11
) {
  check_r("cluster", install = FALSE, strict = TRUE, verbose = FALSE)
  keep <- which(!is.na(labels))
  labels <- droplevels(as.factor(labels[keep]))
  idx <- silhouette_sample(labels, as.integer(n_max), seed)
  labels <- droplevels(labels[idx])
  if (
    length(idx) < 3L || nlevels(labels) < 2L || nlevels(labels) >= length(idx)
  ) {
    return(list(value = NA_real_, n_evaluated = 0L))
  }
  sil <- cluster::silhouette(
    x = as.integer(labels),
    dist = stats::dist(embeddings[keep[idx], , drop = FALSE])
  )
  widths <- sil[, "sil_width"]
  valid <- is.finite(widths)
  score <- if (any(valid)) mean(widths[valid]) else NA_real_
  list(
    value = if (maximize) score else 1 - abs(score),
    n_evaluated = sum(valid)
  )
}
