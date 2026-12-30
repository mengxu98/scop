scale_ilisi <- function(mean_lisi, n_labels) {
  if (!is.finite(mean_lisi) || !is.finite(n_labels) || n_labels <= 1) {
    return(NA_real_)
  }
  max(0, min(1, (mean_lisi - 1) / (n_labels - 1)))
}

scale_clisi <- function(mean_lisi, n_labels) {
  if (!is.finite(mean_lisi) || !is.finite(n_labels) || n_labels <= 1) {
    return(NA_real_)
  }
  max(0, min(1, 1 - (mean_lisi - 1) / (n_labels - 1)))
}

scale_asw_bio <- function(asw) {
  if (!is.finite(asw)) {
    return(NA_real_)
  }
  max(0, min(1, (asw + 1) / 2))
}

n_label_levels <- function(srt, col) {
  meta <- if (is.data.frame(srt)) srt else srt@meta.data
  if (is.null(col) || !col %in% colnames(meta)) {
    return(NA_integer_)
  }
  length(unique(stats::na.omit(as.character(meta[[col]]))))
}

resolve_integration_latent_reduction <- function(
  srt,
  method,
  linear_reduction = "pca",
  reduc = SeuratObject::Reductions(srt)
) {
  if (tolower(method) %in% c("bbknn", "conos")) {
    if (method %in% reduc) {
      return(method)
    }
    return(NA_character_)
  }
  candidates <- unique(c(
    if (method == "Uncorrected") paste0(method, linear_reduction),
    method,
    paste0(method, linear_reduction),
    paste0(method, "pca"),
    paste0(method, "lsi"),
    paste0(method, "svd")
  ))
  hit <- candidates[candidates %in% reduc]
  if (length(hit) > 0L) {
    return(hit[[1L]])
  }
  NA_character_
}

resolve_integration_graph <- function(
  srt,
  method,
  graphs = SeuratObject::Graphs(srt)
) {
  candidates <- unique(c(
    method,
    paste0(method, "_SNN"),
    paste0(method, "_KNN"),
    paste0(method, "SNN"),
    paste0(method, "KNN")
  ))
  hit <- candidates[candidates %in% graphs]
  if (length(hit) > 0L) {
    return(hit[[1L]])
  }
  NA_character_
}

collect_integration_graph_metrics <- function(
  srt,
  graph_name,
  batch_col,
  celltype_col = NULL,
  cluster_col = NULL
) {
  meta <- if (is.data.frame(srt)) srt else srt@meta.data
  g_mat <- if (is.data.frame(srt)) graph_name else srt@graphs[[graph_name]]
  if (is.null(g_mat)) {
    return(data.frame(
      metric = character(),
      category = character(),
      value = numeric(),
      scaled = numeric(),
      direction = character(),
      stringsAsFactors = FALSE
    ))
  }
  g_dg <- methods::as(g_mat, "dgCMatrix")
  cells <- rownames(meta)
  if (
    !is.null(rownames(g_dg)) &&
      !is.null(colnames(g_dg)) &&
      all(cells %in% rownames(g_dg)) &&
      all(cells %in% colnames(g_dg))
  ) {
    g_dg <- g_dg[cells, cells, drop = FALSE]
  }
  if (any(!is.finite(g_dg@x)) || any(g_dg@x < 0)) {
    stop("Invalid integration graph weights.", call. = FALSE)
  }
  Matrix::diag(g_dg) <- 0
  g_dg <- Matrix::drop0(g_dg)
  g_t <- Matrix::t(g_dg)
  n_cells <- nrow(g_dg)
  graph_lisi <- function(labels) {
    lbl <- as.character(labels)
    p_ptr <- g_t@p
    i_idx <- g_t@i + 1L
    x_val <- g_t@x
    out <- rep(NA_real_, n_cells)
    for (ci in seq_len(n_cells)) {
      st <- p_ptr[ci] + 1L
      en <- p_ptr[ci + 1L]
      if (en < st) {
        next
      }
      nbrs <- i_idx[st:en]
      w <- pmax(as.numeric(x_val[st:en]), 0)
      ok <- !is.na(lbl[nbrs]) & nzchar(lbl[nbrs]) & w > 0
      if (!any(ok)) {
        next
      }
      w_ok <- w[ok]
      w_ok <- w_ok / sum(w_ok)
      probs <- tapply(w_ok, lbl[nbrs[ok]], sum)
      denom <- sum(probs^2)
      if (is.finite(denom) && denom > 0) {
        out[[ci]] <- 1 / denom
      }
    }
    out
  }

  summary_list <- list()
  lisi_scores <- list()
  if (!is.null(batch_col) && batch_col %in% colnames(meta)) {
    bl <- graph_lisi(meta[[batch_col]])
    lisi_scores[[batch_col]] <- bl
    if (any(is.finite(bl))) {
      summary_list[[paste0(batch_col, "_LISI_mean")]] <- mean(bl, na.rm = TRUE)
    }
  }
  if (!is.null(celltype_col) && celltype_col %in% colnames(meta)) {
    ct_lbl <- as.character(meta[[celltype_col]])
    cl <- graph_lisi(ct_lbl)
    lisi_scores[[celltype_col]] <- cl
    if (any(is.finite(cl))) {
      summary_list[[paste0(celltype_col, "_LISI_mean")]] <- mean(
        cl,
        na.rm = TRUE
      )
    }
    if (requireNamespace("igraph", quietly = TRUE)) {
      g_sym <- g_dg + Matrix::t(g_dg)
      cts <- unique(ct_lbl[!is.na(ct_lbl) & nzchar(ct_lbl)])
      conn_vals <- vapply(
        cts,
        function(ct) {
          idx <- which(ct_lbl == ct)
          if (length(idx) <= 1L) {
            return(1)
          }
          sub_g <- igraph::graph_from_adjacency_matrix(
            g_sym[idx, idx, drop = FALSE] > 0,
            mode = "undirected",
            diag = FALSE
          )
          max(igraph::components(sub_g)$csize) / length(idx)
        },
        numeric(1)
      )
      if (length(conn_vals) > 0L) {
        summary_list[["celltype_graph_connectivity"]] <- mean(
          conn_vals,
          na.rm = TRUE
        )
      }
    }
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
  raw_df <- if (length(summary_list) == 0L) {
    data.frame(
      metric = character(),
      value = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      metric = names(summary_list),
      value = unlist(summary_list, use.names = FALSE),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }
  formatted <- format_integration_metrics(
    raw_df = raw_df,
    srt = srt,
    batch_col = batch_col,
    celltype_col = celltype_col
  )
  list(metrics = formatted, lisi_scores = lisi_scores)
}

resolve_integration_umap_reduction <- function(
  srt,
  method,
  reduc = SeuratObject::Reductions(srt)
) {
  candidates <- c(
    paste0(method, "UMAP2D"),
    paste0(method, "umap"),
    paste0(method, "UMAP")
  )
  hit <- candidates[candidates %in% reduc]
  if (length(hit) > 0L) {
    return(hit[[1L]])
  }
  NA_character_
}

resolve_integration_cluster_col <- function(
  srt,
  method,
  linear_reduction = "pca",
  columns = colnames(srt@meta.data)
) {
  candidates <- c(
    if (method == "Uncorrected") paste0(method, linear_reduction, "clusters"),
    paste0(method, "clusters"),
    paste0(method, linear_reduction, "clusters"),
    paste0(method, "pcaclusters")
  )
  hit <- candidates[candidates %in% columns]
  if (length(hit) > 0L) {
    return(hit[[1L]])
  }
  NA_character_
}

integration_metric_category <- function(metric) {
  category <- rep("other", length(metric))
  category[metric %in% c("iLISI", "batch_ASW_mixing")] <- "batch"
  category[
    metric %in%
      c(
        "cLISI",
        "celltype_ASW",
        "celltype_graph_connectivity",
        "celltype_NMI",
        "celltype_ARI",
        "celltype_purity"
      )
  ] <- "bio"
  category
}

format_integration_metrics <- function(
  raw_df,
  srt,
  batch_col,
  celltype_col = NULL,
  method = NULL
) {
  if (is.null(raw_df) || nrow(raw_df) == 0L) {
    return(raw_df[integer(), , drop = FALSE])
  }
  out <- raw_df
  out$metric <- as.character(out$metric)
  out$value <- as.numeric(out$value)
  n_batch <- n_label_levels(srt, batch_col)
  n_type <- n_label_levels(srt, celltype_col)
  extra <- list()
  if (!is.null(batch_col)) {
    batch_lisi <- paste0(batch_col, "_LISI_mean")
    if (batch_lisi %in% out$metric) {
      extra[[length(extra) + 1L]] <- data.frame(
        metric = "iLISI",
        value = out$value[match(batch_lisi, out$metric)],
        stringsAsFactors = FALSE
      )
    }
  }
  if (!is.null(celltype_col)) {
    type_lisi <- paste0(celltype_col, "_LISI_mean")
    if (type_lisi %in% out$metric) {
      extra[[length(extra) + 1L]] <- data.frame(
        metric = "cLISI",
        value = out$value[match(type_lisi, out$metric)],
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(extra) > 0L) {
    out <- rbind(out, do.call(rbind, extra))
  }
  out$category <- integration_metric_category(out$metric)
  lower_raw <- c("cLISI")
  if (!is.null(celltype_col)) {
    lower_raw <- c(lower_raw, paste0(celltype_col, "_LISI_mean"))
  }
  out$direction <- ifelse(out$metric %in% lower_raw, "lower", "higher")
  out$scaled <- NA_real_
  i_ilisi <- out$metric == "iLISI"
  out$scaled[i_ilisi] <- vapply(
    out$value[i_ilisi],
    scale_ilisi,
    numeric(1),
    n_labels = n_batch
  )
  i_clisi <- out$metric == "cLISI"
  out$scaled[i_clisi] <- vapply(
    out$value[i_clisi],
    scale_clisi,
    numeric(1),
    n_labels = n_type
  )
  i_asw <- out$metric == "celltype_ASW"
  out$scaled[i_asw] <- vapply(out$value[i_asw], scale_asw_bio, numeric(1))
  already_unit <- out$metric %in%
    c(
      "batch_ASW_mixing",
      "celltype_graph_connectivity",
      "celltype_NMI",
      "celltype_ARI",
      "celltype_purity"
    )
  out$scaled[already_unit] <- pmax(0, pmin(1, out$value[already_unit]))
  defined_scaled <- i_ilisi | i_clisi | i_asw | already_unit
  other <- !defined_scaled & is.na(out$scaled)
  out$scaled[other] <- out$value[other]
  if (!is.null(method)) {
    out$method <- method
  }
  out[,
    c(
      intersect(
        c("method", "metric", "category", "value", "scaled", "direction"),
        colnames(out)
      )
    ),
    drop = FALSE
  ]
}

integration_benchmark_weights <- function(bio_weight, batch_weight) {
  benchmark_assert_number(bio_weight, "bio_weight", lower = 0)
  benchmark_assert_number(batch_weight, "batch_weight", lower = 0)
  weights <- c(bio = unname(bio_weight), batch = unname(batch_weight))
  if (max(weights) == 0) {
    stop("At least one integration weight must be positive.", call. = FALSE)
  }
  weights <- weights / max(weights)
  weights / sum(weights)
}

integration_overall_scores <- function(
  metrics_df,
  bio_weight = 0.6,
  batch_weight = 0.4
) {
  weights <- integration_benchmark_weights(bio_weight, batch_weight)
  methods <- unique(as.character(metrics_df$method))
  rows <- lapply(methods, function(method) {
    sub <- metrics_df[metrics_df$method == method, , drop = FALSE]
    core <- sub[
      sub$category %in% c("bio", "batch"),
      ,
      drop = FALSE
    ]
    bio <- mean(core$scaled[core$category == "bio"], na.rm = TRUE)
    batch <- mean(core$scaled[core$category == "batch"], na.rm = TRUE)
    if (!is.finite(bio)) {
      bio <- NA_real_
    }
    if (!is.finite(batch)) {
      batch <- NA_real_
    }
    active <- weights > 0
    components <- c(bio, batch)
    overall <- if (all(is.finite(components[active]))) {
      sum(weights[active] * components[active])
    } else {
      NA_real_
    }
    data.frame(
      method = method,
      bio = bio,
      batch = batch,
      overall = overall,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

integration_summary_wide <- function(metrics_df, overall_df, runs_df = NULL) {
  methods <- unique(as.character(metrics_df$method))
  pick <- function(method, metric) {
    hit <- metrics_df$scaled[
      metrics_df$method == method & metrics_df$metric == metric
    ]
    if (length(hit) == 0L) {
      return(NA_real_)
    }
    hit[[1L]]
  }
  out <- overall_df
  for (metric in c(
    "iLISI",
    "cLISI",
    "batch_ASW_mixing",
    "celltype_ASW",
    "celltype_graph_connectivity",
    "celltype_NMI",
    "celltype_ARI"
  )) {
    out[[metric]] <- vapply(out$method, pick, numeric(1), metric = metric)
  }
  if (!is.null(runs_df) && nrow(runs_df) > 0L) {
    run_keep <- intersect(
      c("method", "status", "runtime_s", "latent", "umap"),
      colnames(runs_df)
    )
    out <- merge(
      out,
      runs_df[, run_keep, drop = FALSE],
      by = "method",
      all.x = TRUE,
      sort = FALSE
    )
  }
  preferred <- c(
    "method",
    "status",
    "overall",
    "bio",
    "batch",
    "iLISI",
    "cLISI",
    "celltype_ASW",
    "batch_ASW_mixing",
    "celltype_graph_connectivity",
    "celltype_ARI",
    "celltype_NMI",
    "runtime_s"
  )
  keep <- intersect(preferred, colnames(out))
  extra <- setdiff(colnames(out), keep)
  out[match(methods, out$method), c(keep, extra), drop = FALSE]
}
