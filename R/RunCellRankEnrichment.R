#' @title Enrich CellRank trend modules
#'
#' @description
#' Run over-representation analysis for each stored CellRank trend module and
#' keep complete tables and an execution manifest in the Seurat object.
#'
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A Seurat object returned by [RunCellRankTrends].
#' @param lineage CellRank lineage whose trend modules should be enriched.
#' @param db Annotation databases accepted by [PrepareDB].
#' @param species Species passed to [PrepareDB].
#' @param universe Background genes. `NULL` uses genes tested for CellRank
#' lineage drivers.
#' @param minGSSize Minimum gene-set size.
#' @param maxGSSize Maximum gene-set size.
#' @param pvalue_cutoff Nominal enrichment cutoff.
#' @param qvalue_cutoff Adjusted enrichment cutoff.
#' @param p_adjust_method Multiple-testing method.
#' @param show_category Number of terms shown in each dot plot.
#' @param output_dir Optional directory for CSV/PDF exports.
#' @param continue_on_error Whether to keep other modules when one enrichment
#' call fails. Failures are recorded in the manifest.
#' @param verbose Whether to print progress messages.
#'
#' @return The Seurat object with results under
#' `object@tools$CellRank$enrichment[[lineage]]`. Each table in `databases`
#' includes `Groups` and `Database` columns accepted by [EnrichmentPlot].
#'
#' @details
#' Plot a stored database table with
#' `EnrichmentPlot(res = list(enrichment = table), db = "GO_BP")`.
#' The `Groups` column identifies the fitted gene module. PDF exports use
#' the same [EnrichmentPlot] interface.
#'
#' @seealso [EnrichmentPlot], [RunCellRankTrends], [RunDynamicEnrichment]
#' @export
RunCellRankEnrichment <- function(
  object,
  lineage,
  db = c("MSigDB_C2", "GO_BP", "GO_CC", "GO_MF", "MSigDB_H"),
  species = "Mus_musculus",
  universe = NULL,
  minGSSize = 10L,
  maxGSSize = 500L,
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.2,
  p_adjust_method = "BH",
  show_category = 8L,
  output_dir = NULL,
  continue_on_error = FALSE,
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  species <- normalize_species_name(species)
  if (!inherits(srt, "Seurat")) {
    log_message("{.arg srt} must be a Seurat object", message_type = "error")
  }
  trends <- srt@tools$CellRank$trends[[lineage]]
  if (is.null(trends) || is.null(trends$cluster_table)) {
    log_message(
      "Run {.fn RunCellRankTrends} before enrichment",
      message_type = "error"
    )
  }
  check_r("clusterProfiler", verbose = FALSE)
  enricher_fun <- get_namespace_fun("clusterProfiler", "enricher")
  db <- unique(as.character(db))
  if (is.null(universe)) {
    drivers <- srt@tools$CellRank$lineage_drivers
    universe <- if (!is.null(drivers)) {
      rownames(drivers)
    } else {
      unique(trends$cluster_table$gene)
    }
  }
  universe <- unique(as.character(universe))
  clusters <- split(trends$cluster_table$gene, trends$cluster_table$cluster)
  results <- list()
  manifest <- list()
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  for (db_i in db) {
    db_list <- PrepareDB(
      species = species,
      db = db_i,
      db_IDtypes = "symbol",
      convert_species = TRUE,
      verbose = verbose
    )
    db_entry <- db_list[[species]][[db_i]]
    if (is.null(db_entry)) {
      manifest[[db_i]] <- list(
        status = "unavailable",
        n_clusters = length(clusters)
      )
      next
    }
    term2gene_info <- cellrank_term2gene(
      db_entry$TERM2GENE,
      universe = universe
    )
    term2gene <- term2gene_info$data
    restricted <- identical(
      getOption("enrichment_force_universe", FALSE),
      FALSE
    ) &&
      !anyNA(universe) &&
      !anyNA(term2gene$gene)
    annotation <- NULL
    if (restricted) {
      keep <- term2gene$gene %in% universe
      if (any(keep) && !all(keep)) annotation <- term2gene[keep, , drop = FALSE]
    }
    annotated_genes <- unique(annotation$gene)
    term2name <- cellrank_term2name(db_entry$TERM2NAME)
    db_results <- list()
    db_errors <- list()
    for (cluster_i in names(clusters)) {
      genes_i <- intersect(
        unique(as.character(clusters[[cluster_i]])),
        universe
      )
      if (!length(genes_i)) {
        db_results[[cluster_i]] <- data.frame()
        next
      }
      enrich <- tryCatch(
        enricher_fun(
          gene = genes_i,
          universe = universe,
          TERM2GENE = if (any(genes_i %in% annotated_genes)) {
            annotation
          } else {
            term2gene
          },
          TERM2NAME = term2name,
          minGSSize = as.integer(minGSSize),
          maxGSSize = as.integer(maxGSSize),
          pvalueCutoff = pvalue_cutoff,
          qvalueCutoff = qvalue_cutoff,
          pAdjustMethod = p_adjust_method
        ),
        error = function(e) e
      )
      tab <- if (inherits(enrich, "error") || is.null(enrich)) {
        if (inherits(enrich, "error")) {
          db_errors[[cluster_i]] <- conditionMessage(enrich)
          if (!isTRUE(continue_on_error)) {
            log_message(
              "Enrichment failed for {.val {db_i}} / cluster {.val {cluster_i}}: {.val {conditionMessage(enrich)}}",
              message_type = "error"
            )
          }
        }
        data.frame()
      } else {
        as.data.frame(enrich)
      }
      if (nrow(tab)) {
        tab$cluster <- cluster_i
        tab$database <- db_i
        tab$Groups <- cluster_i
        tab$Database <- db_i
      }
      db_results[[cluster_i]] <- tab
    }
    combined <- do.call(rbind, db_results)
    if (is.null(combined)) {
      combined <- data.frame()
    }
    results[[db_i]] <- combined
    manifest[[db_i]] <- list(
      status = if (length(db_errors)) {
        "failed"
      } else if (nrow(combined)) {
        "ok"
      } else {
        "no_significant_terms"
      },
      n_clusters = length(clusters),
      n_terms = nrow(combined),
      term_column = term2gene_info$term_column,
      gene_column = term2gene_info$gene_column,
      errors = db_errors
    )
    if (!is.null(output_dir)) {
      utils::write.csv(
        combined,
        file.path(
          output_dir,
          paste0(make.names(lineage), "_", make.names(db_i), "_enrichment.csv")
        ),
        row.names = FALSE
      )
    }
  }
  bundle <- list(
    lineage = lineage,
    databases = results,
    manifest = manifest,
    universe = universe,
    parameters = list(
      species = species,
      minGSSize = minGSSize,
      maxGSSize = maxGSSize,
      pvalue_cutoff = pvalue_cutoff,
      qvalue_cutoff = qvalue_cutoff,
      p_adjust_method = p_adjust_method
    )
  )
  srt@tools$CellRank$enrichment[[lineage]] <- bundle
  if (!is.null(output_dir)) {
    for (database in names(results)) {
      if (!nrow(results[[database]])) {
        next
      }
      plot <- EnrichmentPlot(
        res = list(enrichment = results[[database]]),
        db = database,
        plot_type = "comparison",
        topTerm = show_category,
        padjustCutoff = 1
      )
      ggplot2::ggsave(
        file.path(
          output_dir,
          paste0(
            make.names(lineage),
            "_",
            make.names(database),
            "_enrichment.pdf"
          )
        ),
        plot,
        width = 8,
        height = 5
      )
    }
  }
  srt
}

cellrank_term2gene <- function(term2gene, universe) {
  term2gene <- as.data.frame(term2gene, stringsAsFactors = FALSE)
  if (ncol(term2gene) < 2L) {
    log_message(
      "CellRank enrichment TERM2GENE must contain term and gene columns",
      message_type = "error"
    )
  }
  term_col <- names(term2gene)[1L]
  gene_cols <- names(term2gene)[-1L]
  universe <- unique(as.character(universe))
  overlap <- vapply(
    gene_cols,
    function(column) {
      length(intersect(universe, unique(as.character(term2gene[[column]]))))
    },
    integer(1)
  )
  if (any(overlap > 0L)) {
    gene_col <- gene_cols[which.max(overlap)]
  } else {
    symbol_col <- gene_cols[grepl(
      "symbol|gene.?name",
      gene_cols,
      ignore.case = TRUE
    )]
    gene_col <- if (length(symbol_col)) symbol_col[[1L]] else gene_cols[[1L]]
  }
  out <- data.frame(
    term = as.character(term2gene[[term_col]]),
    gene = as.character(term2gene[[gene_col]]),
    stringsAsFactors = FALSE
  )
  out <- unique(out[nzchar(out$term) & nzchar(out$gene), , drop = FALSE])
  list(data = out, term_column = term_col, gene_column = gene_col)
}

cellrank_term2name <- function(term2name) {
  if (is.null(term2name)) {
    return(NULL)
  }
  term2name <- as.data.frame(term2name, stringsAsFactors = FALSE)
  if (ncol(term2name) < 2L) {
    return(NULL)
  }
  data.frame(
    term = as.character(term2name[[1L]]),
    name = as.character(term2name[[2L]]),
    stringsAsFactors = FALSE
  )
}
