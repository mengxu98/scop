scenic_plot_network_graph <- function(
  srt,
  tool_name,
  features = NULL,
  network_tf = NULL,
  highlight_tf = NULL,
  max_targets = 30,
  max_edges = Inf,
  network_layout = "auto",
  label_nodes = "auto",
  network_label_top_n = 60,
  network_include_regions = TRUE,
  palette = "RdYlBu",
  palcolor = NULL,
  rank_table = NULL,
  regulon_label = "auto",
  network_display_targets = Inf
) {
  layout_use <- if (
    is.null(network_layout) || identical(network_layout, "auto")
  ) {
    "fr"
  } else {
    network_layout
  }
  scenic_plot_one_network(
    srt = srt,
    tool_name = tool_name,
    tfs = scenic_network_tf_candidates(network_tf %||% features),
    max_targets = max_targets,
    max_edges = max_edges,
    network_layout = layout_use,
    label_nodes = label_nodes,
    highlight_tf = highlight_tf,
    include_regions = network_include_regions,
    filter_tfs = FALSE,
    palette = palette,
    palcolor = palcolor,
    curvature = if (layout_use %in% c("star", "hub", "kk", "fr")) {
      0.08
    } else {
      0.12
    },
    rank_table = rank_table,
    regulon_label = regulon_label,
    label_top_n = network_label_top_n,
    display_targets = network_display_targets
  )
}

scenic_plot_network <- function(
  srt,
  tool_name,
  top_table,
  features = NULL,
  network_tf = NULL,
  highlight_tf = NULL,
  max_targets = 30,
  network_layout = "auto",
  label_nodes = "auto",
  network_include_regions = TRUE,
  palette = "RdYlBu",
  palcolor = NULL,
  rank_table = NULL,
  regulon_label = "auto"
) {
  tf_candidates <- scenic_network_tf_candidates(
    network_tf %||% features %||% highlight_tf %||% unique(top_table[["TF"]])
  )
  if (length(tf_candidates) == 0L) {
    log_message(
      "No TFs were available for the SCENIC network plot",
      message_type = "error"
    )
  }
  layout_use <- if (
    identical(network_layout, "auto") || is.null(network_layout)
  ) {
    if (length(tf_candidates) <= 1L) "star" else "hub"
  } else {
    network_layout
  }
  scenic_plot_one_network(
    srt = srt,
    tool_name = tool_name,
    tfs = tf_candidates,
    max_targets = max_targets,
    max_edges = Inf,
    network_layout = layout_use,
    label_nodes = label_nodes,
    highlight_tf = highlight_tf,
    include_regions = network_include_regions,
    filter_tfs = TRUE,
    palette = palette,
    palcolor = palcolor,
    curvature = if (layout_use %in% c("star", "hub")) 0 else 0.16,
    rank_table = rank_table %||% top_table,
    regulon_label = regulon_label
  )
}

scenic_plot_egrn <- function(
  srt,
  tool_name,
  top_table,
  features = NULL,
  network_tf = NULL,
  highlight_tf = NULL,
  max_targets = 20,
  network_layout = "auto",
  label_nodes = "auto",
  palette = "RdYlBu",
  palcolor = NULL,
  rank_table = NULL,
  regulon_label = "auto"
) {
  tf_candidates <- scenic_network_tf_candidates(
    network_tf %||% features %||% highlight_tf %||% unique(top_table[["TF"]])
  )
  layout_use <- if (
    identical(network_layout, "auto") || is.null(network_layout)
  ) {
    if (length(tf_candidates) <= 1L) "star" else "kk"
  } else {
    network_layout
  }
  triplets <- scenic_get_triplets(srt, tool_name)
  if (is.null(triplets)) {
    log_message(
      "{.val egrn} plots need TF-region-gene triplets; drawing a TF-gene network instead",
      message_type = "warning"
    )
  }
  scenic_plot_one_network(
    srt = srt,
    tool_name = tool_name,
    tfs = tf_candidates,
    max_targets = max_targets,
    max_edges = Inf,
    network_layout = layout_use,
    label_nodes = label_nodes,
    highlight_tf = highlight_tf,
    include_regions = TRUE,
    filter_tfs = TRUE,
    palette = palette,
    palcolor = palcolor,
    curvature = if (identical(layout_use, "star")) 0 else 0.08,
    rank_table = rank_table %||% top_table,
    regulon_label = regulon_label
  )
}

scenic_plot_overlap <- function(
  srt,
  tool_name,
  top_table,
  features = NULL,
  top_n = 12,
  heatmap_palette = NULL,
  heatmap_palcolor = NULL,
  heatmap_group_palette = "Chinese",
  heatmap_group_palcolor = NULL,
  heatmap_limits = NULL,
  heatmap_args = list(),
  title = NULL
) {
  regulon_list <- scenic_get_regulon_list(srt, tool_name)
  regulons <- scenic_resolve_regulon_features(
    features = features,
    available = names(regulon_list),
    top_table = top_table,
    max_features = if (is.null(features)) top_n else NULL
  )
  mat <- scenic_regulon_jaccard(regulon_list[regulons])
  heatmap_result <- scenic_plot_feature_heatmap_from_matrix(
    mat = mat,
    group_names = colnames(mat),
    features = rownames(mat),
    legend_title = "Jaccard",
    title = title %||% "SCENIC eRegulon overlap",
    show_row_names = TRUE,
    show_column_names = TRUE,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_names_side = "right",
    column_names_side = "top",
    row_names_rot = 0,
    column_names_rot = 45,
    border = TRUE,
    heatmap_palette = heatmap_palette %||% "YlOrRd",
    heatmap_palcolor = heatmap_palcolor,
    group_palette = heatmap_group_palette,
    group_palcolor = heatmap_group_palcolor,
    heatmap_limits = heatmap_limits %||% c(0, 1),
    heatmap_args = heatmap_args
  )
  plot <- heatmap_result[["plot"]]
  plot_data <- scenic_matrix_to_long(mat, "regulon_1", "regulon_2", "jaccard")
  list(
    plot = plot,
    plots = list(plot),
    data = plot_data,
    heatmap = heatmap_result
  )
}

scenic_plot_one_network <- function(
  srt,
  tool_name,
  tfs,
  max_targets,
  max_edges,
  network_layout,
  label_nodes,
  highlight_tf,
  include_regions,
  filter_tfs,
  palette,
  palcolor,
  curvature,
  rank_table = NULL,
  regulon_label = "auto",
  label_top_n = Inf,
  display_targets = Inf
) {
  edge_data <- scenic_network_edges(
    srt = srt,
    tool_name = tool_name,
    tfs = tfs,
    max_targets = max_targets,
    max_edges = max_edges,
    include_regions = include_regions,
    filter_tfs = filter_tfs
  )
  network_data <- scenic_network_plot_data(
    edge_data = edge_data,
    layout = network_layout
  )
  focal_tfs <- scenic_network_focal_tfs(network_data[["nodes"]], tfs)
  display_data <- if (identical(display_targets, Inf)) {
    network_data
  } else {
    scenic_network_display_data(
      edge_data,
      focal_tfs,
      network_layout,
      display_targets
    )
  }
  has_regions <- any(
    edge_data[["edge_type"]] %in% c("tf_region", "region_gene")
  )
  default_labels <- if (
    network_layout %in% c("star", "tripartite") || has_regions
  ) {
    "all"
  } else {
    "tfs"
  }
  label_data <- scenic_network_label_data(
    node_data = display_data[["nodes"]],
    edge_data = display_data[["edges"]],
    label_nodes = label_nodes,
    highlight_tf = highlight_tf,
    top_n = label_top_n,
    default = default_labels,
    focal_tfs = if (isTRUE(filter_tfs)) NULL else focal_tfs
  )
  tf_annotations <- scenic_network_tf_annotations(
    rank_table = rank_table,
    tfs = network_data[["nodes"]][
      as.character(network_data[["nodes"]][["node_type"]]) == "TF",
      "name"
    ],
    regulon_label = regulon_label
  )
  plot <- scenic_network_ggplot(
    node_data = display_data[["nodes"]],
    edge_plot = display_data[["edge_plot"]],
    edge_data = display_data[["edges"]],
    label_data = label_data,
    label_nodes = label_nodes,
    layout = network_layout,
    palette = palette,
    palcolor = palcolor,
    curvature = curvature,
    rank_table = rank_table,
    regulon_label = regulon_label,
    tf_annotations = tf_annotations
  )
  list(
    plot = plot,
    plots = list(plot),
    data = list(
      edges = network_data[["edges"]],
      nodes = network_data[["nodes"]],
      annotations = tf_annotations,
      display_edges = display_data[["edges"]],
      display_nodes = display_data[["nodes"]],
      display_targets = display_targets
    )
  )
}

scenic_network_display_data <- function(
  edge_data,
  focal_tfs,
  layout = "fr",
  target_limit = 6
) {
  if (
    !is.numeric(target_limit) ||
      length(target_limit) != 1L ||
      is.na(target_limit) ||
      target_limit <= 0 ||
      (is.finite(target_limit) && target_limit != floor(target_limit))
  ) {
    log_message(
      "{.emph network_display_targets} must be a positive integer or Inf.",
      message_type = "error"
    )
  }
  if (is.infinite(target_limit)) {
    return(scenic_network_plot_data(edge_data, layout))
  }
  direct <- which(
    edge_data$from %in%
      focal_tfs &
      edge_data$edge_type %in% c("tf_gene", "tf_region")
  )
  if (!length(direct)) {
    return(scenic_network_plot_data(edge_data, layout))
  }
  pairs <- unique(edge_data[direct, c("from", "to"), drop = FALSE])
  shared <- names(which(table(pairs$to) > 1L))
  ranked <- direct[order(
    -abs(edge_data$weight[direct]),
    edge_data$from[direct],
    edge_data$to[direct]
  )]
  top <- unlist(
    lapply(
      split(ranked, edge_data$from[ranked]),
      utils::head,
      n = target_limit
    ),
    use.names = FALSE
  )
  # Retain weak shared-target and TF-to-TF connections as well as top targets.
  keep <- union(top, direct[edge_data$to[direct] %in% c(shared, focal_tfs)])
  regions <- edge_data$to[keep][edge_data$edge_type[keep] == "tf_region"]
  keep <- union(
    keep,
    which(edge_data$edge_type == "region_gene" & edge_data$from %in% regions)
  )
  # The input table and direction/sign fields remain intact in original row order.
  scenic_network_plot_data(edge_data[sort(keep), , drop = FALSE], layout)
}

scenic_network_tf_candidates <- function(...) {
  values <- unique(unlist(lapply(list(...), function(x) {
    if (is.null(x)) {
      return(character())
    }
    scenic_tf_from_regulon(as.character(x))
  })))
  values[nzchar(values)]
}

scenic_get_triplets <- function(srt, tool_name) {
  result <- srt@tools[[tool_name]]
  triplets <- result[["triplets"]]
  if (is.null(triplets) || nrow(triplets) == 0L) {
    return(NULL)
  }
  triplets <- as.data.frame(triplets, stringsAsFactors = FALSE)
  if (!all(c("TF", "region", "gene") %in% colnames(triplets))) {
    return(NULL)
  }
  triplets
}

scenic_network_edges <- function(
  srt,
  tool_name,
  tfs = NULL,
  max_targets = 30,
  max_edges = Inf,
  include_regions = TRUE,
  filter_tfs = FALSE
) {
  triplets <- if (isTRUE(include_regions)) {
    scenic_get_triplets(srt, tool_name)
  } else {
    NULL
  }
  use_triplets <- !is.null(triplets)
  if (isTRUE(use_triplets) && length(tfs) > 0L) {
    use_triplets <- any(triplets[["TF"]] %in% tfs) ||
      (!isTRUE(filter_tfs) && any(triplets[["gene"]] %in% tfs))
  }
  if (isTRUE(use_triplets)) {
    if (length(tfs) > 0L) {
      keep <- triplets[["TF"]] %in% tfs
      if (!isTRUE(filter_tfs)) {
        keep <- keep | triplets[["gene"]] %in% tfs
      }
      triplets <- triplets[keep, , drop = FALSE]
    }
    if (nrow(triplets) == 0L) {
      use_triplets <- FALSE
    } else {
      return(scenic_triplet_edges(triplets, max_targets = max_targets))
    }
  }

  adjacency <- scenic_get_adjacency(srt, tool_name)
  if (isTRUE(filter_tfs)) {
    if (length(tfs) == 0L) {
      log_message(
        "No SCENIC adjacency edges found for requested TFs",
        message_type = "error"
      )
    }
    adjacency <- adjacency[adjacency[["TF"]] %in% tfs, , drop = FALSE]
  } else if (length(tfs) > 0L) {
    adjacency <- adjacency[
      adjacency[["TF"]] %in% tfs | adjacency[["target"]] %in% tfs,
      ,
      drop = FALSE
    ]
  }
  if (nrow(adjacency) == 0L) {
    log_message(
      "No SCENIC adjacency edges found for the requested network",
      message_type = "error"
    )
  }
  adjacency <- scenic_top_edges(adjacency, max_targets = max_targets)
  adjacency <- scenic_limit_edges(adjacency, max_edges = max_edges)
  scenic_adjacency_edges(adjacency)
}

scenic_adjacency_edges <- function(adjacency) {
  weight <- as.numeric(adjacency[["importance"]])
  weight[!is.finite(weight)] <- 1
  scenic_clean_edges(data.frame(
    from = as.character(adjacency[["TF"]]),
    to = as.character(adjacency[["target"]]),
    weight = weight,
    edge_type = "tf_gene",
    edge_sign = ifelse(weight < 0, "negative", "positive"),
    stringsAsFactors = FALSE
  ))
}

scenic_triplet_edges <- function(triplets, max_targets = 20) {
  if ("score" %in% colnames(triplets)) {
    triplets <- triplets[
      order(abs(triplets[["score"]]), decreasing = TRUE),
      ,
      drop = FALSE
    ]
  }
  kept <- do.call(
    rbind,
    lapply(split(triplets, triplets[["TF"]]), function(df) {
      genes <- utils::head(unique(as.character(df[["gene"]])), max_targets)
      df <- df[df[["gene"]] %in% genes, , drop = FALSE]
      regions <- unique(as.character(df[["region"]]))
      if (length(regions) > max_targets) {
        df <- df[
          df[["region"]] %in% utils::head(regions, max_targets),
          ,
          drop = FALSE
        ]
      }
      df
    })
  )
  rownames(kept) <- NULL
  if (is.null(kept) || nrow(kept) == 0L) {
    log_message(
      "No SCENIC+ triplets remain after target filtering",
      message_type = "error"
    )
  }
  weight <- if ("score" %in% colnames(kept)) {
    as.numeric(kept[["score"]])
  } else {
    rep(1, nrow(kept))
  }
  weight[!is.finite(weight)] <- 1
  edge_sign <- ifelse(weight < 0, "negative", "positive")
  scenic_aggregate_edges(rbind(
    data.frame(
      from = as.character(kept[["TF"]]),
      to = as.character(kept[["region"]]),
      weight = abs(weight),
      edge_type = "tf_region",
      edge_sign = edge_sign,
      stringsAsFactors = FALSE
    ),
    data.frame(
      from = as.character(kept[["region"]]),
      to = as.character(kept[["gene"]]),
      weight = abs(weight),
      edge_type = "region_gene",
      edge_sign = edge_sign,
      stringsAsFactors = FALSE
    )
  ))
}

scenic_aggregate_edges <- function(edge_data) {
  edge_data <- scenic_clean_edges(edge_data)
  if (nrow(edge_data) == 0L) {
    return(edge_data)
  }
  key <- paste(
    edge_data[["from"]],
    edge_data[["to"]],
    edge_data[["edge_type"]],
    sep = "\r"
  )
  ranked <- order(
    factor(key),
    -abs(edge_data[["weight"]]),
    na.last = NA,
    method = "radix"
  )
  pairs <- edge_data[ranked, c("from", "to", "edge_type"), drop = FALSE]
  out <- edge_data[ranked[!duplicated(pairs)], , drop = FALSE]
  rownames(out) <- NULL
  out
}

scenic_clean_edges <- function(edge_data) {
  edge_data <- edge_data[
    edge_data[["from"]] != edge_data[["to"]],
    ,
    drop = FALSE
  ]
  edge_data <- edge_data[
    stats::complete.cases(edge_data[, c("from", "to"), drop = FALSE]),
    ,
    drop = FALSE
  ]
  if (nrow(edge_data) == 0L) {
    log_message(
      "No valid TF-target edges remain for SCENIC network plotting",
      message_type = "error"
    )
  }
  edge_data
}

scenic_network_plot_data <- function(edge_data, layout = "star") {
  graph <- igraph::graph_from_data_frame(edge_data, directed = TRUE)
  node_names <- igraph::V(graph)$name
  node_type <- scenic_network_node_types(node_names, edge_data)
  xy <- scenic_network_layout(graph, layout = layout, node_type = node_type)
  node_data <- data.frame(
    name = node_names,
    x = xy[node_names, 1],
    y = xy[node_names, 2],
    node_type = unname(node_type[node_names]),
    degree = as.numeric(igraph::degree(graph, mode = "all")),
    out_degree = as.numeric(igraph::degree(graph, mode = "out")),
    in_degree = as.numeric(igraph::degree(graph, mode = "in")),
    stringsAsFactors = FALSE
  )
  node_data[["label"]] <- scenic_network_node_labels(
    node_data[["name"]],
    node_data[["node_type"]]
  )
  node_data[["node_type"]] <- factor(
    node_data[["node_type"]],
    levels = intersect(
      c("TF", "region", "gene"),
      unique(node_data[["node_type"]])
    )
  )
  edge_plot <- merge(
    edge_data,
    node_data[, c("name", "x", "y"), drop = FALSE],
    by.x = "from",
    by.y = "name"
  )
  edge_plot <- merge(
    edge_plot,
    node_data[, c("name", "x", "y"), drop = FALSE],
    by.x = "to",
    by.y = "name",
    suffixes = c("", "_end")
  )
  list(
    edges = edge_data,
    nodes = node_data,
    edge_plot = edge_plot,
    graph = graph
  )
}

scenic_network_node_types <- function(node_names, edge_data) {
  tfs <- unique(edge_data[["from"]][
    edge_data[["edge_type"]] %in% c("tf_gene", "tf_region")
  ])
  regions <- unique(c(
    edge_data[["to"]][edge_data[["edge_type"]] == "tf_region"],
    edge_data[["from"]][edge_data[["edge_type"]] == "region_gene"]
  ))
  node_type <- stats::setNames(rep("gene", length(node_names)), node_names)
  node_type[node_names %in% regions] <- "region"
  node_type[node_names %in% tfs] <- "TF"
  node_type
}

scenic_network_node_labels <- function(names, node_type) {
  vapply(
    seq_along(names),
    function(idx) {
      if (!identical(node_type[[idx]], "region")) {
        return(names[[idx]])
      }
      parsed <- scenic_parse_genomic_region(names[[idx]])
      if (nrow(parsed) == 0L || is.na(parsed[["start"]][[1]])) {
        return(names[[idx]])
      }
      pos <- parsed[["start"]][[1]]
      pos_lab <- if (pos >= 1e6) {
        sprintf("%.2fMb", pos / 1e6)
      } else if (pos >= 1e3) {
        sprintf("%.0fkb", pos / 1e3)
      } else {
        as.character(as.integer(pos))
      }
      paste0(parsed[["seqnames"]][[1]], ":", pos_lab)
    },
    character(1)
  )
}


scenic_network_layout <- function(graph, layout = "kk", node_type = NULL) {
  names <- igraph::V(graph)$name
  if (is.null(node_type)) {
    node_type <- stats::setNames(
      ifelse(igraph::degree(graph, mode = "out") > 0, "TF", "gene"),
      names
    )
  }
  node_type <- node_type[names]
  xy <- switch(
    layout,
    star = scenic_layout_star(graph, node_type),
    hub = scenic_layout_hubs(graph, node_type),
    tripartite = scenic_layout_tripartite(graph, node_type),
    fr = scenic_layout_force(graph, method = "fr"),
    scenic_layout_force(graph, method = "kk")
  )
  if (is.null(dim(xy))) {
    xy <- matrix(xy, ncol = 2)
  }
  if (ncol(xy) < 2) {
    xy <- cbind(xy[, 1], 0)
  }
  if (is.null(rownames(xy))) {
    rownames(xy) <- names
  }
  xy[names, , drop = FALSE]
}

scenic_layout_force <- function(graph, method = "fr") {
  names <- igraph::V(graph)$name
  layout_weights <- NULL
  if ("weight" %in% igraph::edge_attr_names(graph)) {
    layout_weights <- abs(igraph::E(graph)$weight)
    layout_weights[!is.finite(layout_weights) | layout_weights <= 0] <- 1
  }
  start <- igraph::layout_in_circle(graph)
  xy <- if (identical(method, "kk")) {
    igraph::layout_with_kk(graph, coords = start, weights = layout_weights)
  } else {
    igraph::layout_with_fr(
      graph,
      coords = start,
      niter = 500,
      weights = layout_weights
    )
  }
  if (is.null(rownames(xy))) {
    rownames(xy) <- names
  }
  xy
}

scenic_circle_coords <- function(n, radius = 1, start = pi / 2) {
  if (n <= 0) {
    return(matrix(numeric(), ncol = 2))
  }
  if (n == 1L) {
    return(matrix(c(0, radius), ncol = 2))
  }
  angles <- start - 2 * pi * (seq_len(n) - 1) / n
  cbind(radius * cos(angles), radius * sin(angles))
}

scenic_layout_star <- function(graph, node_type) {
  names <- igraph::V(graph)$name
  tfs <- names[node_type[names] == "TF"]
  if (length(tfs) != 1L) {
    return(scenic_layout_hubs(graph, node_type))
  }
  xy <- matrix(
    0,
    nrow = length(names),
    ncol = 2,
    dimnames = list(names, c("x", "y"))
  )
  xy[tfs, ] <- c(0, 0)
  regions <- names[node_type[names] == "region"]
  genes <- names[node_type[names] == "gene"]
  edges <- igraph::as_data_frame(graph, what = "edges")
  if (length(regions) > 0L) {
    region_genes <- vapply(
      regions,
      function(region) {
        hits <- as.character(edges[["to"]][edges[["from"]] == region])
        scenic_first(hits[hits %in% genes], region)
      },
      character(1)
    )
    regions <- regions[order(region_genes, regions)]
    xy[regions, ] <- scenic_circle_coords(length(regions), radius = 1)
    if (length(genes) > 0L) {
      for (gene in genes) {
        regs <- unique(as.character(edges[["from"]][
          edges[["to"]] == gene & edges[["from"]] %in% regions
        ]))
        if (length(regs) == 0L) {
          next
        }
        pos <- colMeans(xy[regs, , drop = FALSE])
        r <- sqrt(sum(pos^2))
        if (!is.finite(r) || r < 1e-8) {
          xy[gene, ] <- c(0, 1.85)
        } else {
          xy[gene, ] <- pos / r * 1.85
        }
      }
      placed <- genes[rowSums(abs(xy[genes, , drop = FALSE])) > 0]
      missing <- setdiff(genes, placed)
      if (length(missing) > 0L) {
        xy[missing, ] <- scenic_circle_coords(length(missing), radius = 1.85)
      }
      dup <- duplicated(round(xy[genes, , drop = FALSE], 6))
      if (any(dup)) {
        n <- length(genes)
        xy[genes, ] <- scenic_circle_coords(n, radius = 1.85)
        if (length(regions) == n) {
          xy[regions, ] <- scenic_circle_coords(n, radius = 1)
        }
      }
    }
  } else if (length(genes) > 0L) {
    xy[genes, ] <- scenic_circle_coords(length(genes), radius = 1.35)
  }
  xy
}

scenic_layout_hubs <- function(graph, node_type) {
  names <- igraph::V(graph)$name
  tfs <- names[node_type[names] == "TF"]
  xy <- matrix(
    0,
    nrow = length(names),
    ncol = 2,
    dimnames = list(names, c("x", "y"))
  )
  n_tf <- length(tfs)
  if (n_tf == 0L) {
    xy <- igraph::layout_in_circle(graph)
    if (is.null(rownames(xy))) {
      rownames(xy) <- names
    }
    return(xy)
  }
  tf_radius <- if (n_tf == 1L) 0 else max(2.4, 0.58 * n_tf)
  xy[tfs, ] <- scenic_circle_coords(n_tf, radius = tf_radius)
  parents <- scenic_network_parent_tfs(graph, node_type)
  local_r <- list(region = 0.55, gene = 1.05)
  for (tf in tfs) {
    for (type_use in c("region", "gene")) {
      members <- names[node_type[names] == type_use]
      unique_members <- members[vapply(
        members,
        function(node) {
          p <- parents[[node]]
          length(p) == 1L && identical(p[[1]], tf)
        },
        logical(1)
      )]
      if (length(unique_members) == 0L) {
        next
      }
      n_mem <- length(unique_members)
      r_use <- local_r[[type_use]] * (1 + 0.14 * max(0L, n_mem - 3L))
      if (n_tf > 1L) {
        base_ang <- atan2(xy[tf, 2], xy[tf, 1])
        arc_span <- min(1.55 * pi, max(0.65 * pi, 0.22 * pi * n_mem))
        angs <- if (n_mem == 1L) {
          base_ang
        } else {
          seq(
            base_ang - arc_span / 2,
            base_ang + arc_span / 2,
            length.out = n_mem
          )
        }
        xy[unique_members, 1] <- xy[tf, 1] + r_use * cos(angs)
        xy[unique_members, 2] <- xy[tf, 2] + r_use * sin(angs)
      } else {
        local <- scenic_circle_coords(n_mem, radius = r_use)
        xy[unique_members, 1] <- xy[tf, 1] + local[, 1]
        xy[unique_members, 2] <- xy[tf, 2] + local[, 2]
      }
    }
  }
  shared <- setdiff(names, tfs)
  shared <- shared[vapply(
    shared,
    function(node) length(parents[[node]]) > 1L,
    logical(1)
  )]
  for (node in shared) {
    tf_xy <- xy[parents[[node]], , drop = FALSE]
    center <- colMeans(tf_xy)
    if (!any(is.finite(center)) || identical(as.numeric(center), c(0, 0))) {
      center <- c(0.35, 0)
    } else {
      center <- 0.55 * center
    }
    xy[node, ] <- center
  }
  at_origin <- abs(xy[, 1]) < 1e-12 & abs(xy[, 2]) < 1e-12
  orphans <- setdiff(names[at_origin], tfs)
  if (length(orphans) > 0L) {
    xy[orphans, ] <- scenic_circle_coords(
      length(orphans),
      radius = tf_radius + 1.6
    )
  }
  xy
}

scenic_layout_tripartite <- function(graph, node_type) {
  names <- igraph::V(graph)$name
  tfs <- names[node_type[names] == "TF"]
  regions <- names[node_type[names] == "region"]
  genes <- names[node_type[names] == "gene"]
  if (length(regions) == 0L) {
    return(scenic_layout_bipartite(graph, node_type))
  }
  parents <- scenic_network_parent_tfs(graph, node_type)
  tfs <- sort(unique(as.character(tfs)))
  regions <- scenic_order_by_barycenter(regions, parents, tfs)
  genes <- scenic_order_by_barycenter(genes, parents, tfs)
  xy <- matrix(
    0,
    nrow = length(names),
    ncol = 2,
    dimnames = list(names, c("x", "y"))
  )
  scenic_place_column <- function(nodes, x) {
    n <- length(nodes)
    if (n == 0L) {
      return(invisible())
    }
    y <- if (n == 1L) 0 else seq(1, -1, length.out = n)
    xy[nodes, 1] <<- x
    xy[nodes, 2] <<- y
  }
  scenic_place_column(tfs, 0)
  scenic_place_column(regions, 1.55)
  scenic_place_column(genes, 3.1)
  xy
}

scenic_layout_bipartite <- function(graph, node_type) {
  names <- igraph::V(graph)$name
  tfs <- sort(unique(as.character(names[node_type[names] == "TF"])))
  others <- names[node_type[names] != "TF"]
  parents <- scenic_network_parent_tfs(graph, node_type)
  others <- scenic_order_by_barycenter(others, parents, tfs)
  xy <- matrix(
    0,
    nrow = length(names),
    ncol = 2,
    dimnames = list(names, c("x", "y"))
  )
  if (length(tfs) > 0L) {
    xy[tfs, 1] <- 0
    xy[tfs, 2] <- if (length(tfs) == 1L) {
      0
    } else {
      seq(1, -1, length.out = length(tfs))
    }
  }
  if (length(others) > 0L) {
    xy[others, 1] <- 1
    xy[others, 2] <- if (length(others) == 1L) {
      0
    } else {
      seq(1, -1, length.out = length(others))
    }
  }
  xy
}

scenic_network_parent_tfs <- function(graph, node_type) {
  names <- igraph::V(graph)$name
  tfs <- names[node_type[names] == "TF"]
  edges <- igraph::as_data_frame(graph, what = "edges")
  parents <- stats::setNames(vector("list", length(names)), names)
  for (node in names) {
    if (node %in% tfs) {
      parents[[node]] <- node
      next
    }
    frontier <- node
    found <- character()
    seen <- node
    while (length(frontier) > 0L) {
      incoming <- unique(edges[["from"]][edges[["to"]] %in% frontier])
      incoming <- setdiff(incoming, seen)
      found <- unique(c(found, intersect(incoming, tfs)))
      frontier <- setdiff(incoming, tfs)
      seen <- unique(c(seen, incoming))
    }
    parents[[node]] <- found
  }
  parents
}

scenic_order_by_barycenter <- function(nodes, parents, parent_order) {
  if (length(nodes) <= 1L) {
    return(nodes)
  }
  parent_idx <- stats::setNames(seq_along(parent_order), parent_order)
  scores <- vapply(
    nodes,
    function(node) {
      p <- intersect(parents[[node]], parent_order)
      if (length(p) == 0L) {
        return(Inf)
      }
      mean(parent_idx[p])
    },
    numeric(1)
  )
  nodes[order(scores, nodes)]
}

scenic_network_label_data <- function(
  node_data,
  edge_data,
  label_nodes = c("auto", "tfs", "all", "none"),
  highlight_tf = NULL,
  top_n = 60,
  default = "tfs",
  focal_tfs = NULL
) {
  auto <- identical(label_nodes, "auto") && !is.null(focal_tfs)
  if (identical(label_nodes, "auto")) {
    label_nodes <- default
  }
  label_nodes <- match.arg(label_nodes, c("auto", "tfs", "all", "none"))
  if (identical(label_nodes, "auto")) {
    label_nodes <- default
  }
  label_data <- switch(
    label_nodes,
    all = node_data,
    tfs = {
      tf_nodes <- node_data[
        as.character(node_data[["node_type"]]) == "TF",
        ,
        drop = FALSE
      ]
      tf_nodes <- tf_nodes[
        order(tf_nodes[["degree"]], decreasing = TRUE),
        ,
        drop = FALSE
      ]
      utils::head(tf_nodes, top_n)
    },
    none = node_data[FALSE, , drop = FALSE],
    node_data
  )
  if (isTRUE(auto)) {
    tf_nodes <- node_data[node_data[["name"]] %in% focal_tfs, , drop = FALSE]
    tf_nodes <- tf_nodes[
      order(-tf_nodes[["degree"]], tf_nodes[["name"]]),
      ,
      drop = FALSE
    ]
    tf_nodes <- utils::head(tf_nodes, top_n)
    focal_edges <- edge_data[["from"]] %in% focal_tfs
    types <- edge_data[["edge_type"]]
    parents <- stats::setNames(
      edge_data[
        focal_edges & types == "tf_gene",
        c("from", "to"),
        drop = FALSE
      ],
      c("TF", "target")
    )
    tf_regions <- unique(stats::setNames(
      edge_data[
        focal_edges & types == "tf_region",
        c("from", "to"),
        drop = FALSE
      ],
      c("TF", "region")
    ))
    if (nrow(tf_regions)) {
      region_targets <- stats::setNames(
        edge_data[types == "region_gene", c("from", "to"), drop = FALSE],
        c("region", "target")
      )
      paths <- merge(
        tf_regions,
        unique(region_targets),
        by = "region",
        sort = FALSE
      )
      parents <- rbind(parents, paths[c("TF", "target")])
    }
    counts <- table(unique(parents)[["target"]])
    n_parent <- unname(counts[match(node_data[["name"]], names(counts))])
    keep <- which(
      !is.na(n_parent) &
        n_parent > 1L &
        as.character(node_data[["node_type"]]) == "gene" &
        !node_data[["name"]] %in% focal_tfs
    )
    targets <- node_data[keep, , drop = FALSE]
    targets <- targets[
      order(
        -n_parent[keep],
        -targets[["in_degree"]],
        -targets[["degree"]],
        targets[["name"]]
      ),
      ,
      drop = FALSE
    ]
    target_n <- min(6, max(0, top_n - nrow(tf_nodes)))
    label_data <- rbind(tf_nodes, utils::head(targets, target_n))
  }
  if (!is.null(highlight_tf) && !identical(label_nodes, "none")) {
    highlight_tf <- scenic_tf_from_regulon(highlight_tf)
    highlight_data <- node_data[
      node_data[["name"]] %in% highlight_tf,
      ,
      drop = FALSE
    ]
    label_data <- unique(rbind(label_data, highlight_data))
  }
  label_data
}

scenic_network_focal_tfs <- function(node_data, tfs = NULL) {
  tf_nodes <- node_data[
    as.character(node_data[["node_type"]]) == "TF",
    ,
    drop = FALSE
  ]
  selected <- intersect(as.character(tfs), node_data[["name"]])
  if (length(selected) > 0L || nrow(tf_nodes) == 0L) {
    return(selected)
  }
  if (!"out_degree" %in% colnames(tf_nodes)) {
    return(tf_nodes[["name"]])
  }
  # Without explicit TFs, emphasize sources with substantial outgoing degree.
  tf_nodes[["name"]][
    tf_nodes[["out_degree"]] >= max(1, max(tf_nodes[["out_degree"]]) / 4)
  ]
}


scenic_network_label_contrast <- function(color) {
  rgb <- grDevices::col2rgb(color)[, 1]
  if (sum(rgb) > 255 * 2) {
    "black"
  } else {
    "white"
  }
}

scenic_network_edge_width <- function(weight, width_range = c(0.32, 1.05)) {
  weight <- abs(as.numeric(weight))
  weight[!is.finite(weight)] <- 1
  if (length(weight) == 0L) {
    return(numeric())
  }
  if (length(unique(weight)) == 1L) {
    return(rep(mean(width_range), length(weight)))
  }
  scales::rescale(weight, to = width_range)
}

scenic_network_edge_source_tf <- function(edge_data) {
  source <- as.character(edge_data[["from"]])
  region_gene <- which(edge_data[["edge_type"]] == "region_gene")
  tf_region <- which(edge_data[["edge_type"]] == "tf_region")
  parent <- match(source[region_gene], edge_data[["to"]][tf_region])
  tf <- source[tf_region[parent]]
  matched <- !is.na(parent) & nzchar(tf)
  source[region_gene[matched]] <- tf[matched]
  source
}

scenic_network_style_data <- function(
  node_data,
  edge_plot,
  edge_data,
  palette = "Chinese",
  palcolor = NULL
) {
  if (identical(palette, "RdYlBu")) {
    palette <- "Chinese"
  }
  tfs <- sort(unique(as.character(node_data[["name"]][
    as.character(node_data[["node_type"]]) == "TF"
  ])))
  if (length(tfs) == 0L) {
    tfs <- sort(unique(scenic_network_edge_source_tf(edge_data)))
  }
  tf_cols <- palette_colors(tfs, palette = palette, palcolor = palcolor)

  fill_color <- character(nrow(node_data))
  border_color <- character(nrow(node_data))
  node_size <- numeric(nrow(node_data))
  for (idx in seq_len(nrow(node_data))) {
    node_type <- as.character(node_data[["node_type"]][[idx]])
    node_name <- as.character(node_data[["name"]][[idx]])
    if (identical(node_type, "TF")) {
      fill_color[[idx]] <- unname(tf_cols[[node_name]])
      border_color[[idx]] <- "#1A1A1A"
      node_size[[idx]] <- 8
    } else if (identical(node_type, "region")) {
      fill_color[[idx]] <- "#2E2E2E"
      border_color[[idx]] <- "#2E2E2E"
      node_size[[idx]] <- 3.5
    } else {
      fill_color[[idx]] <- "#E0E0E0"
      border_color[[idx]] <- "#3F3F3F"
      node_size[[idx]] <- 4
    }
  }
  node_data[["node_color"]] <- fill_color
  node_data[["border_color"]] <- border_color
  node_data[["node_size"]] <- node_size
  node_data[["label_color"]] <- vapply(
    fill_color,
    scenic_network_label_contrast,
    character(1)
  )

  edge_plot[["source_tf"]] <- if ("edge_type" %in% colnames(edge_plot)) {
    scenic_network_edge_source_tf(edge_plot)
  } else {
    as.character(edge_plot[["from"]])
  }
  edge_plot[["edge_color"]] <- unname(tf_cols[edge_plot[["source_tf"]]])
  edge_plot[["edge_color"]][
    is.na(edge_plot[["edge_color"]]) | !nzchar(edge_plot[["edge_color"]])
  ] <- "#B3B3B3"
  edge_plot[["linewidth_scaled"]] <- scenic_network_edge_width(edge_plot[[
    "weight"
  ]])
  if ("edge_type" %in% colnames(edge_plot)) {
    r2g <- edge_plot[["edge_type"]] == "region_gene"
    edge_plot[["linewidth_scaled"]][r2g] <- edge_plot[["linewidth_scaled"]][
      r2g
    ] *
      0.82
  }

  list(
    nodes = node_data,
    edges = edge_plot,
    tf_cols = tf_cols
  )
}


scenic_network_tf_annotations <- function(
  rank_table,
  tfs,
  regulon_label = c("auto", "regulon", "tf")
) {
  regulon_label <- match.arg(regulon_label)
  tfs <- unique(as.character(tfs))
  tfs <- tfs[!is.na(tfs) & nzchar(tfs)]
  out <- data.frame(
    TF = tfs,
    regulon = rep(NA_character_, length(tfs)),
    group = rep(NA_character_, length(tfs)),
    specificity_score = rep(NA_real_, length(tfs)),
    regulons_per_tf = rep(0L, length(tfs)),
    show_regulon = rep(FALSE, length(tfs)),
    legend_label = tfs,
    stringsAsFactors = FALSE
  )
  if (length(tfs) == 0L || is.null(rank_table) || nrow(rank_table) == 0L) {
    return(out)
  }
  df <- as.data.frame(rank_table, stringsAsFactors = FALSE)
  tf_id <- if ("TF" %in% colnames(df)) {
    as.character(df[["TF"]])
  } else if ("regulon" %in% colnames(df)) {
    scenic_tf_from_regulon(df[["regulon"]])
  } else {
    return(out)
  }
  keep <- !is.na(tf_id) & tf_id %in% tfs
  df <- df[keep, , drop = FALSE]
  tf_id <- tf_id[keep]
  if (nrow(df) == 0L) {
    return(out)
  }
  df[["tf_id"]] <- tf_id
  df[["regulon_id"]] <- if ("regulon" %in% colnames(df)) {
    as.character(df[["regulon"]])
  } else {
    tf_id
  }
  regulon_counts <- vapply(
    split(df[["regulon_id"]], df[["tf_id"]]),
    function(x) length(unique(x[!is.na(x) & nzchar(x)])),
    integer(1)
  )

  score <- rep(NA_real_, nrow(df))
  if ("specificity_score" %in% colnames(df)) {
    score <- as.numeric(df[["specificity_score"]])
    score_order <- score
    score_order[!is.finite(score_order)] <- -Inf
    ord <- order(df[["tf_id"]], -score_order, seq_len(nrow(df)))
  } else if ("rank" %in% colnames(df)) {
    rank_order <- as.numeric(df[["rank"]])
    rank_order[!is.finite(rank_order)] <- Inf
    ord <- order(df[["tf_id"]], rank_order, seq_len(nrow(df)))
  } else {
    ord <- order(df[["tf_id"]], seq_len(nrow(df)))
  }
  df <- df[ord, , drop = FALSE]
  score <- score[ord]
  df[["specificity_score_value"]] <- score
  df <- df[!duplicated(df[["tf_id"]]), , drop = FALSE]
  row_idx <- match(df[["tf_id"]], out[["TF"]])
  out[["regulon"]][row_idx] <- df[["regulon_id"]]
  if ("group" %in% colnames(df)) {
    out[["group"]][row_idx] <- as.character(df[["group"]])
  }
  out[["specificity_score"]][row_idx] <- df[["specificity_score_value"]]
  count_idx <- match(out[["TF"]], names(regulon_counts))
  has_count <- !is.na(count_idx)
  out[["regulons_per_tf"]][has_count] <- unname(regulon_counts[count_idx[
    has_count
  ]])
  out[["show_regulon"]] <- switch(
    regulon_label,
    tf = rep(FALSE, nrow(out)),
    regulon = !is.na(out[["regulon"]]) & nzchar(out[["regulon"]]),
    auto = out[["regulons_per_tf"]] > 1L
  )
  base_label <- out[["TF"]]
  base_label[out[["show_regulon"]]] <- out[["regulon"]][out[["show_regulon"]]]
  out[["legend_label"]] <- base_label
  out
}

scenic_network_ggplot <- function(
  node_data,
  edge_plot,
  edge_data,
  label_data,
  label_nodes = "auto",
  layout = "star",
  palette = "RdYlBu",
  palcolor = NULL,
  curvature = 0,
  edge_width_range = c(0.32, 1.05),
  rank_table = NULL,
  regulon_label = "auto",
  tf_annotations = NULL
) {
  styled <- scenic_network_style_data(
    node_data = node_data,
    edge_plot = edge_plot,
    edge_data = edge_data,
    palette = palette,
    palcolor = palcolor
  )
  node_data <- styled[["nodes"]]
  edge_plot <- styled[["edges"]]
  tf_cols <- styled[["tf_cols"]]
  if (length(edge_width_range) == 2L) {
    edge_plot[["linewidth_scaled"]] <- scenic_network_edge_width(
      edge_plot[["weight"]],
      width_range = edge_width_range
    )
  }

  if (is.null(label_data) || !"name" %in% names(label_data)) {
    label_data <- node_data
  }
  tf_nodes <- node_data[
    as.character(node_data[["node_type"]]) == "TF",
    ,
    drop = FALSE
  ]
  tf_labels <- tf_nodes[tf_nodes$name %in% label_data$name, , drop = FALSE]
  region_nodes <- node_data[
    as.character(node_data[["node_type"]]) == "region",
    ,
    drop = FALSE
  ]
  gene_nodes <- node_data[
    as.character(node_data[["node_type"]]) == "gene",
    ,
    drop = FALSE
  ]
  use_radial <- identical(layout, "star") && nrow(tf_nodes) == 1L
  show_gene_text <- !identical(label_nodes, "none") &&
    !identical(label_nodes, "tfs")
  if (identical(label_nodes, "tfs")) {
    show_gene_text <- FALSE
  }

  p <- ggplot2::ggplot()
  if (abs(curvature) < 1e-8) {
    p <- p +
      ggplot2::geom_segment(
        data = edge_plot,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          xend = .data[["x_end"]],
          yend = .data[["y_end"]],
          color = .data[["edge_color"]],
          linewidth = .data[["linewidth_scaled"]]
        ),
        alpha = 0.62,
        lineend = "round",
        show.legend = FALSE
      )
  } else {
    p <- p +
      ggplot2::geom_curve(
        data = edge_plot,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          xend = .data[["x_end"]],
          yend = .data[["y_end"]],
          color = .data[["edge_color"]],
          linewidth = .data[["linewidth_scaled"]]
        ),
        curvature = curvature,
        alpha = 0.55,
        lineend = "round",
        show.legend = FALSE
      )
  }

  if (nrow(region_nodes) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = region_nodes,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          fill = .data[["node_color"]],
          color = .data[["border_color"]],
          size = .data[["node_size"]]
        ),
        shape = 23,
        stroke = 0.35,
        show.legend = FALSE
      )
  }
  if (nrow(gene_nodes) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = gene_nodes,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          fill = .data[["node_color"]],
          color = .data[["border_color"]],
          size = .data[["node_size"]]
        ),
        shape = 21,
        stroke = 0.45,
        show.legend = FALSE
      )
  }
  if (nrow(tf_nodes) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = tf_nodes,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          fill = .data[["node_color"]],
          size = .data[["node_size"]]
        ),
        shape = 21,
        color = "#1A1A1A",
        stroke = 0.9,
        show.legend = FALSE
      )
  }

  if (nrow(tf_labels) > 0L && !identical(label_nodes, "none")) {
    p <- p +
      ggplot2::geom_text(
        data = tf_labels,
        ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]],
          label = .data[["label"]],
          color = .data[["label_color"]],
          size = 2.6
        ),
        fontface = "bold",
        show.legend = FALSE
      )
  }

  gene_labels <- gene_nodes[
    gene_nodes$name %in% label_data$name,
    ,
    drop = FALSE
  ]
  if (!isTRUE(show_gene_text)) {
    gene_labels <- gene_nodes[FALSE, , drop = FALSE]
  }
  region_labels <- region_nodes[
    region_nodes$name %in% label_data$name,
    ,
    drop = FALSE
  ]
  if (identical(label_nodes, "all")) {
    region_labels <- region_labels[
      !grepl("^(chr|CHR)[^[:space:]]*[:_-][0-9]", region_labels[["name"]]),
      ,
      drop = FALSE
    ]
  } else {
    region_labels <- region_nodes[FALSE, , drop = FALSE]
  }
  other_labels <- rbind(gene_labels, region_labels)
  if (nrow(other_labels) > 0L) {
    if (isTRUE(use_radial)) {
      origin <- c(tf_nodes[["x"]][[1]], tf_nodes[["y"]][[1]])
      other_labels <- scenic_radial_label_coords(
        other_labels,
        origin = origin,
        expand = 1.22
      )
      p <- p +
        ggplot2::geom_text(
          data = other_labels,
          ggplot2::aes(
            x = .data[["label_x"]],
            y = .data[["label_y"]],
            label = .data[["label"]],
            hjust = .data[["hjust"]],
            size = 2.85
          ),
          color = "grey15",
          show.legend = FALSE
        )
    } else {
      p <- p +
        ggrepel::geom_text_repel(
          data = other_labels,
          ggplot2::aes(
            x = .data[["x"]],
            y = .data[["y"]],
            label = .data[["label"]],
            size = 2.7
          ),
          color = "grey20",
          max.overlaps = Inf,
          box.padding = 0.18,
          point.padding = 0.22,
          segment.color = "grey75",
          segment.size = 0.15,
          min.segment.length = 0.08,
          show.legend = FALSE
        )
    }
  }

  p <- p +
    ggplot2::scale_color_identity(guide = "none") +
    ggplot2::scale_fill_identity(guide = "none")
  if (length(tf_cols) > 0L && length(tf_cols) <= 20L) {
    tfs <- names(tf_cols)
    if (is.null(tf_annotations)) {
      tf_annotations <- scenic_network_tf_annotations(
        rank_table,
        tfs,
        regulon_label
      )
    }
    annotation_idx <- match(tfs, tf_annotations$TF)
    groups <- tf_annotations$group[annotation_idx]
    regulons <- tf_annotations$regulon[annotation_idx]
    has_group <- !is.na(groups) & nzchar(groups)
    has_regulon <- !is.na(regulons) & nzchar(regulons)
    show_group <- identical(regulon_label, "auto") & has_group
    show_regulon <- has_regulon &
      (identical(regulon_label, "regulon") |
        (identical(regulon_label, "auto") &
          tf_annotations$show_regulon[annotation_idx]))
    show_regulon[is.na(show_regulon)] <- FALSE
    if (length(tfs) > 1L || any(show_group | show_regulon)) {
      legend_labels <- tfs
      legend_labels[show_regulon] <- regulons[show_regulon]
      legend_labels[show_group] <- paste0(
        legend_labels[show_group],
        " (",
        groups[show_group],
        ")"
      )
      legend_df <- data.frame(
        x = mean(node_data[["x"]]),
        y = mean(node_data[["y"]]),
        TF = tfs,
        stringsAsFactors = FALSE
      )
      legend_name <- if (identical(regulon_label, "regulon")) {
        "Top regulon"
      } else if (any(show_group)) {
        "TF (top cell type)"
      } else {
        "TF"
      }
      p <- p +
        ggnewscale::new_scale_fill() +
        ggplot2::geom_point(
          data = legend_df,
          ggplot2::aes(
            x = .data[["x"]],
            y = .data[["y"]],
            fill = .data[["TF"]]
          ),
          shape = 21,
          size = 4,
          alpha = 0,
          color = "#1A1A1A",
          stroke = 0.5,
          inherit.aes = FALSE
        ) +
        ggplot2::scale_fill_manual(
          name = legend_name,
          values = tf_cols,
          breaks = tfs,
          labels = legend_labels,
          guide = ggplot2::guide_legend(
            override.aes = list(
              alpha = 1,
              size = 4,
              shape = 21,
              color = "#1A1A1A"
            )
          )
        )
    }
  }

  extra <- NULL
  if (
    isTRUE(use_radial) &&
      nrow(other_labels) > 0L &&
      "label_x" %in% colnames(other_labels)
  ) {
    extra <- other_labels
  }
  limits <- scenic_network_limits(
    node_data,
    extra %||% other_labels,
    use_radial = isTRUE(use_radial)
  )
  p +
    ggplot2::scale_size_identity() +
    ggplot2::scale_linewidth_identity(guide = "none") +
    ggplot2::coord_equal(
      xlim = limits[["x"]],
      ylim = limits[["y"]],
      clip = "off"
    ) +
    theme_scop() +
    ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      panel.background = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 11),
      legend.text = ggplot2::element_text(size = 10),
      legend.position = "right",
      plot.margin = ggplot2::margin(8, 16, 8, 16)
    ) +
    ggplot2::labs(title = NULL, subtitle = NULL, x = NULL, y = NULL)
}

scenic_radial_label_coords <- function(
  label_data,
  origin = c(0, 0),
  expand = 1.18
) {
  dx <- label_data[["x"]] - origin[[1]]
  dy <- label_data[["y"]] - origin[[2]]
  r <- sqrt(dx^2 + dy^2)
  center <- r < 1e-8
  r[center] <- 1
  label_data[["label_x"]] <- origin[[1]] + dx / r * (r * expand)
  label_data[["label_y"]] <- origin[[2]] + dy / r * (r * expand)
  label_data[["label_x"]][center] <- origin[[1]]
  label_data[["label_y"]][center] <- origin[[2]]
  label_data[["hjust"]] <- ifelse(label_data[["label_x"]] >= origin[[1]], 0, 1)
  label_data[["hjust"]][center] <- 0.5
  label_data[["vjust"]] <- 0.5
  label_data
}

scenic_network_limits <- function(node_data, label_data, use_radial = FALSE) {
  xs <- node_data[["x"]]
  ys <- node_data[["y"]]
  if (
    isTRUE(use_radial) &&
      nrow(label_data) > 0L &&
      "label_x" %in% colnames(label_data)
  ) {
    xs <- c(xs, label_data[["label_x"]])
    ys <- c(ys, label_data[["label_y"]])
  }
  pad <- 0.32 * max(diff(range(xs)), diff(range(ys)), 1)
  list(
    x = range(xs) + c(-pad, pad),
    y = range(ys) + c(-pad, pad)
  )
}

scenic_regulon_jaccard <- function(regulon_list) {
  regulons <- names(regulon_list)
  n <- length(regulons)
  mat <- matrix(0, nrow = n, ncol = n, dimnames = list(regulons, regulons))
  sets <- lapply(regulon_list, function(x) unique(as.character(x)))
  for (i in seq_len(n)) {
    for (j in i:n) {
      a <- sets[[i]]
      b <- sets[[j]]
      union_n <- length(union(a, b))
      value <- if (union_n == 0L) 0 else length(intersect(a, b)) / union_n
      mat[i, j] <- value
      mat[j, i] <- value
    }
  }
  mat
}
