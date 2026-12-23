#' @title Perform the enrichment analysis (GSEA) on the genes
#'
#' @md
#' @inheritParams RunEnrichment
#' @param geneScore A numeric vector that specifies the gene scores,
#' for example, the log2(fold change) values of gene expression.
#' @param scoreType This parameter defines the GSEA score type.
#' Possible options are "std", "pos", "neg".
#' By default ("std") the enrichment score is computed as in the original GSEA.
#' The "pos" and "neg" score types are intended to be used for one-tailed tests
#' (i.e. when one is interested only in positive ("pos") or negateive ("neg") enrichment).
#' @param nPermSimple Number of initial simple permutations used by fgsea.
#' @param eps Lower bound for P-value estimation. Use `0` to estimate P-values
#' without a positive lower bound.
#'
#' @return
#' If input is a Seurat object, returns the modified Seurat object with the enrichment result stored in the tools slot.
#' If input is a geneID vector with or without geneID_groups, return the enrichment result directly.
#' Enrichment result is a list with the following component:
#' \itemize{
#'  \item `enrichment`: A data.frame containing all enrichment results.
#'  \item `results`: A list of `gseaResult` objects from the DOSE package.
#'  \item `geneMap`: A data.frame containing the ID mapping table for input gene IDs.
#'  \item `input`: A data.frame containing the input gene IDs and gene ID groups.
#'  \item `DE_threshold`: A specific threshold for differential expression analysis (only returned if input is a Seurat object).
#' }
#'
#' @seealso
#' [PrepareDB], [ListDB], [GSEAPlot], [RunEnrichment], [EnrichmentPlot]
#'
#' @export
#'
#' @examples
#' term2gene <- data.frame(
#'   Term = c(
#'     rep("Endocrine markers", 5),
#'     rep("Exocrine markers", 5),
#'     rep("Ductal markers", 5)
#'   ),
#'   symbol = c(
#'     "INS", "GCG", "SST", "IAPP", "PCSK1",
#'     "PRSS1", "CPA1", "CELA3A", "REG1A", "CTRB1",
#'     "KRT19", "SOX9", "MUC1", "CFTR", "KRT7"
#'   )
#' )
#' genes <- unique(term2gene$symbol)
#' scores <- seq_along(genes)
#' names(scores) <- genes
#' gsea_out <- RunGSEA(
#'   geneID = genes,
#'   geneScore = scores,
#'   geneID_groups = rep("Cluster1", length(genes)),
#'   TERM2GENE = term2gene,
#'   minGSSize = 2,
#'   nPermSimple = 10000,
#'   eps = 0
#' )
#' GSEAPlot(
#'   res = gsea_out,
#'   db = "custom",
#'   plot_type = "comparison"
#' )
RunGSEA <- function(
  object = NULL,
  group.by = NULL,
  test.use = "wilcox",
  DE_threshold = "p_val_adj < 0.05",
  scoreType = "std",
  geneID = NULL,
  geneScore = NULL,
  geneID_groups = NULL,
  geneID_exclude = NULL,
  IDtype = "symbol",
  result_IDtype = "symbol",
  species = "Homo_sapiens",
  db = "GO_BP",
  db_update = FALSE,
  db_version = "latest",
  db_combine = FALSE,
  convert_species = TRUE,
  Ensembl_version = NULL,
  mirror = NULL,
  features = NULL,
  TERM2GENE = NULL,
  TERM2NAME = NULL,
  minGSSize = 10,
  maxGSSize = 500,
  unlimited_db = c("Chromosome", "GeneType", "TF", "Enzyme", "CSPA"),
  GO_simplify = FALSE,
  GO_simplify_cutoff = "p.adjust < 0.05",
  simplify_method = "Wang",
  simplify_similarityCutoff = 0.7,
  verbose = TRUE,
  nPermSimple = 1e5,
  eps = 0,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  log_message("Start {.pkg GSEA} analysis", verbose = verbose)
  species <- normalize_species_name(species)

  use_object <- !is.null(srt)
  if (is.null(geneID) && !is.null(srt)) {
    log_message(
      "Resolving {.fn RunDEtest} results for {.arg group.by} = {.val {group.by %||% 'custom'}} and {.arg test.use} = {.val {test.use}} ...",
      verbose = verbose
    )
    de_df <- resolve_detest_result(
      object = srt,
      group.by = group.by,
      test.use = test.use
    )
    log_message(
      "Filtering DE results with {.arg DE_threshold}: {.val {DE_threshold}} ...",
      verbose = verbose
    )
    de_df <- filter_de_results(
      de_results = de_df,
      DE_threshold = DE_threshold
    )
    de_use <- prepare_de_for_pathway(
      de_results = de_df,
      require_score = TRUE
    )
    if (is.null(de_use) || nrow(de_use) == 0) {
      log_message(
        "Cannot find filtered DEtest results. You may perform {.fn RunDEtest} first or relax {.arg DE_threshold}.",
        message_type = "error"
      )
    }
    geneID <- de_use$gene
    geneScore <- de_use$avg_log2FC
    geneID_groups <- de_use$comparison
    log_message(
      "Using {.val {length(geneID)}} ranked genes across {.val {length(unique(geneID_groups))}} group(s) for GSEA.",
      verbose = verbose
    )
  }

  if (is.null(geneID_groups)) {
    geneID_groups <- rep(" ", length(geneID))
  }
  if (!is.factor(geneID_groups)) {
    geneID_groups <- factor(geneID_groups, levels = unique(geneID_groups))
  }
  geneID_groups <- factor(
    geneID_groups,
    levels = levels(geneID_groups)[levels(geneID_groups) %in% geneID_groups]
  )
  if (length(geneID_groups) != length(geneID)) {
    log_message(
      "{.arg geneID_groups} must be the same length with {.arg geneID}",
      message_type = "error"
    )
  }
  if (length(geneScore) != length(geneID)) {
    log_message(
      "{.arg geneScore} must be the same length with {.arg geneID}",
      message_type = "error"
    )
  }
  keep <- !geneID %in% geneID_exclude
  missing_score <- keep & is.na(geneScore)
  if (any(missing_score)) {
    log_message(
      "Ignore {.val {sum(missing_score)}} NA {.arg geneScore}",
      verbose = verbose
    )
  }
  keep <- keep & !missing_score
  if (!any(keep)) {
    log_message(
      "No ranked genes remain after exclusions and missing scores.",
      message_type = "error"
    )
  }
  scored <- geneScore[!is.na(geneScore)]
  if (all(scored > 0) && scoreType != "pos") {
    scoreType <- "pos"
    log_message(
      "All values in the {.arg geneScore} are greater than zero. Set scoreType = 'pos'",
      message_type = "warning"
    )
  }
  if (all(scored < 0) && scoreType != "neg") {
    scoreType <- "neg"
    log_message(
      "All values in the {.arg geneScore} are less than zero. Set scoreType = 'neg'",
      message_type = "warning"
    )
  }

  input <- data.frame(
    geneID = geneID,
    geneScore = geneScore,
    geneID_groups = geneID_groups
  )
  input <- input[keep, , drop = FALSE]
  input[
    is.infinite(input$geneScore) & input$geneScore < 0,
    "geneScore"
  ] <- min(input[!is.infinite(input$geneScore), "geneScore"])
  input[
    is.infinite(input$geneScore) & input$geneScore > 0,
    "geneScore"
  ] <- max(input[!is.infinite(input$geneScore), "geneScore"])

  geneID <- input$geneID
  geneScore <- input$geneScore
  geneID_groups <- input$geneID_groups
  names(geneID_groups) <- geneID
  names(geneScore) <- paste(geneID, geneID_groups, sep = ".")

  dots <- list(...)
  bpparam <- dots[["BPPARAM"]]
  if ("BPPARAM" %in% names(dots)) {
    dots[["BPPARAM"]] <- NULL
  }

  if (!is.null(features) || !is.null(TERM2GENE)) {
    log_message(
      if (!is.null(features)) {
        "Preparing custom GSEA database from {.arg features} ..."
      } else {
        "Preparing custom GSEA database from {.arg TERM2GENE}/{.arg TERM2NAME} ..."
      },
      verbose = verbose
    )
    db <- "custom"
    db_list <- gene_set_custom_database(
      species,
      features,
      TERM2GENE,
      TERM2NAME,
      IDtype
    )
  } else {
    log_message(
      "Preparing GSEA database(s): {.val {paste(db, collapse = ', ')}} for species {.val {species}} ...",
      verbose = verbose
    )
    if (isTRUE(db_update)) {
      log_message(
        "{.arg db_update = TRUE} forces database refresh and may be slow on machines with limited network access.",
        message_type = "warning",
        verbose = verbose
      )
    }
    db_list <- do.call(
      PrepareDB,
      c(
        list(
          species = species,
          db = db,
          db_update = db_update,
          db_version = db_version,
          db_IDtypes = IDtype,
          convert_species = convert_species,
          Ensembl_version = Ensembl_version,
          mirror = mirror,
          verbose = verbose
        ),
        dots
      )
    )
  }
  if (isTRUE(db_combine)) {
    log_message(
      "Create {.val Combined} database ...",
      verbose = verbose
    )
    db <- "Combined"
    db_list[[species]][[db]] <- combine_annotation_databases(
      db_list[[species]],
      IDtype,
      combined = db_list[[species]][[db]]
    )
  }

  if (length(unique(c(IDtype, result_IDtype))) != 1) {
    log_message(
      "Converting gene IDs from {.val {IDtype}} to {.val {result_IDtype}} ...",
      verbose = verbose
    )
    res <- GeneConvert(
      geneID = unique(geneID),
      geneID_from_IDtype = IDtype,
      geneID_to_IDtype = result_IDtype,
      species_from = species,
      species_to = species,
      Ensembl_version = Ensembl_version,
      mirror = mirror
    )
    geneMap <- res[["geneID_collapse"]]
    colnames(geneMap)[colnames(geneMap) == "from_geneID"] <- IDtype
  } else {
    geneMap <- data.frame(
      from_geneID = unique(geneID),
      row.names = unique(geneID)
    )
    colnames(geneMap)[1] <- IDtype
  }

  map_index <- match(as.character(input$geneID), rownames(geneMap))
  missing_map <- is.na(map_index)
  input[[IDtype]] <- geneMap[map_index, IDtype]
  input[[result_IDtype]] <- geneMap[map_index, result_IDtype]
  input[[IDtype]][missing_map] <- as.character(input$geneID[missing_map])
  input[[result_IDtype]][missing_map] <- as.character(input$geneID[missing_map])
  rank_input <- input[!is.na(input[[IDtype]]), , drop = FALSE]
  input <- unnest_fun(input, cols = c(IDtype, result_IDtype))
  input <- input[!is.na(input[[IDtype]]), , drop = FALSE]
  log_message(
    "Prepared {.val {nrow(input)}} ranked gene rows after ID mapping.",
    verbose = verbose
  )

  if (!identical(IDtype, result_IDtype) || !is.character(geneMap[[IDtype]])) {
    map_gene_ids <- make_enrichment_id_mapper(
      geneMap,
      IDtype,
      result_IDtype,
      known_ids = input[[IDtype]]
    )
  }

  rank_groups <- levels(geneID_groups)
  rank_rows <- if (!anyNA(rank_input$geneID_groups)) {
    split(seq_len(nrow(rank_input)), rank_input$geneID_groups)
  }
  ranked_groups <- lapply(seq_along(rank_groups), function(i) {
    index <- if (is.null(rank_rows)) {
      rank_input$geneID_groups == rank_groups[[i]]
    } else {
      rank_rows[[i]]
    }
    score <- rank_input[index, "geneScore"]
    names(score) <- rank_input[index, IDtype]
    mapped <- rank_input[index, result_IDtype]
    ord <- order(score, decreasing = TRUE)
    list(score = score[ord], mapped = mapped[ord])
  })
  comb <- expand.grid(
    group = rank_groups,
    term = db,
    stringsAsFactors = FALSE
  )

  term_inputs <- stats::setNames(
    lapply(db, function(term) {
      TERM2GENE_tmp <- db_list[[species]][[term]][["TERM2GENE"]][, c(
        "Term",
        IDtype
      )]
      TERM2NAME_tmp <- db_list[[species]][[term]][["TERM2NAME"]]
      dup <- duplicated(TERM2GENE_tmp)
      na <- Matrix::rowSums(is.na(TERM2GENE_tmp)) > 0
      TERM2GENE_tmp <- TERM2GENE_tmp[!(dup | na), , drop = FALSE]
      TERM2NAME_tmp <- TERM2NAME_tmp[
        TERM2NAME_tmp[["Term"]] %in% TERM2GENE_tmp[["Term"]],
        ,
        drop = FALSE
      ]
      list(
        TERM2GENE = TERM2GENE_tmp,
        TERM2NAME = TERM2NAME_tmp,
        version = paste0(
          as.character(db_list[[species]][[term]][["version"]]),
          collapse = ";"
        )
      )
    }),
    db
  )

  check_r("clusterProfiler", verbose = FALSE)
  log_message(
    "Running GSEA for {.val {nrow(comb)}} group/database combination(s) ...",
    verbose = verbose
  )
  res_list <- lapply(
    seq_len(nrow(comb)),
    function(i) {
      group <- comb[i, "group"]
      term <- comb[i, "term"]
      rank <- ranked_groups[[match(group, rank_groups)]]
      geneList <- rank$score
      gene_mapid <- rank$mapped
      log_message(
        "Running GSEA: group {.val {group}}, database {.val {term}}, genes {.val {length(geneList)}} ...",
        verbose = verbose
      )
      term_input <- term_inputs[[term]]
      TERM2GENE_tmp <- term_input[["TERM2GENE"]]
      TERM2NAME_tmp <- term_input[["TERM2NAME"]]
      enrich_res <- gsea_fgsea_result(
        geneList = geneList,
        minGSSize = ifelse(term %in% unlimited_db, 1, minGSSize),
        maxGSSize = ifelse(term %in% unlimited_db, Inf, maxGSSize),
        nPermSimple = nPermSimple,
        eps = eps,
        scoreType = scoreType,
        pAdjustMethod = "BH",
        pvalueCutoff = Inf,
        TERM2GENE = TERM2GENE_tmp,
        TERM2NAME = TERM2NAME_tmp,
        verbose = FALSE,
        BPPARAM = bpparam
      )

      if (!is.null(enrich_res) && nrow(enrich_res@result) > 0) {
        result <- enrich_res@result
        result[["Groups"]] <- group
        result[["Database"]] <- term
        result[["Version"]] <- term_input[["version"]]
        if (
          identical(IDtype, result_IDtype) && is.character(geneMap[[IDtype]])
        ) {
          IDlist <- strsplit(result$core_enrichment, "/")
          result$core_enrichment <- vapply(
            IDlist,
            paste0,
            character(1),
            collapse = "/"
          )
        } else {
          result$core_enrichment <- map_gene_ids(result$core_enrichment)
        }
        enrich_res@result <- result
        enrich_res@gene2Symbol <- as.character(gene_mapid)

        if (
          isTRUE(GO_simplify) && term %in% c("GO", "GO_BP", "GO_CC", "GO_MF")
        ) {
          sim_res <- enrich_res
          if (term == "GO") {
            sim_res@result[["ONTOLOGY"]] <- stats::setNames(
              TERM2NAME_tmp[["ONTOLOGY"]],
              TERM2NAME_tmp[["Term"]]
            )[enrich_res@result[["ID"]]]
            sim_res@setType <- "GOALL"
          } else {
            sim_res@setType <- gsub(pattern = "GO_", replacement = "", x = term)
          }
          nterm_simplify <- sum(with(
            sim_res@result,
            eval(rlang::parse_expr(GO_simplify_cutoff))
          ))
          if (nterm_simplify > 0) {
            sim_res@result <- sim_res@result[
              with(
                sim_res@result,
                eval(rlang::parse_expr(GO_simplify_cutoff))
              ),
              ,
              drop = FALSE
            ]
          }
          if (nterm_simplify <= 1) {
            log_message(
              "{.pkg {term}} | {.val {group}} has no term to simplify",
              message_type = "warning",
              verbose = verbose
            )
          } else {
            sem_data <- db_list[[species]][[term]][["semData"]]
            sim_res <- clusterProfiler::simplify(
              sim_res,
              measure = simplify_method,
              cutoff = simplify_similarityCutoff,
              semData = sem_data
            )
          }
          if (nrow(sim_res@result) > 0) {
            result_sim <- sim_res@result
            result_sim[["Groups"]] <- group
            result_sim[["Database"]] <- paste0(term, "_sim")
            result_sim[["Version"]] <- paste0(
              as.character(db_list[[species]][[term]][["version"]]),
              collapse = ";"
            )
            result_sim[["ONTOLOGY"]] <- NULL
            sim_res@result <- result_sim
            enrich_res <- list(enrich_res, sim_res)
            names(enrich_res) <- paste(
              group,
              c(term, paste0(term, "_sim")),
              sep = "-"
            )
          }
        }
      } else {
        enrich_res <- NULL
      }
      log_message(
        "Finished GSEA: group {.val {group}}, database {.val {term}}.",
        verbose = verbose
      )
      enrich_res
    }
  )

  nm <- paste(comb$group, comb$term, sep = "-")
  sim_index <- sapply(res_list, function(x) length(x) == 2)
  sim_list <- unlist(res_list[sim_index], recursive = FALSE)
  raw_list <- res_list[!sim_index]
  names(raw_list) <- nm[!sim_index]
  results <- c(raw_list, sim_list)
  results <- results[!sapply(results, is.null)]
  results <- results[intersect(c(nm, paste0(nm, "_sim")), names(results))]
  enrichment <- do.call(rbind, lapply(results, function(x) x@result))
  if (is.null(enrichment)) {
    enrichment <- data.frame()
  }
  rownames(enrichment) <- NULL

  log_message(
    "{.pkg GSEA} analysis done",
    message_type = "success",
    verbose = verbose
  )

  res <- list(
    enrichment = enrichment,
    results = results,
    geneMap = geneMap,
    input = input
  )
  if (isTRUE(use_object) && inherits(srt, "Seurat")) {
    group.by <- group.by %||% "custom"
    result_key <- paste("GSEA", group.by, test.use, sep = "_")
    if (!is.null(srt@tools[[result_key]][["enrichment"]])) {
      old_enrichment <- srt@tools[[result_key]][["enrichment"]]
      old_results <- srt@tools[[result_key]][["results"]] %||% list()
      if (
        isTRUE(GO_simplify) &&
          all(c("Database", "Groups") %in% colnames(old_enrichment))
      ) {
        go_terms <- intersect(db, c("GO", "GO_BP", "GO_CC", "GO_MF"))
        sim_missing <- paste0(go_terms, "_sim")
        sim_missing <- sim_missing[
          !sim_missing %in%
            unique(c(enrichment[["Database"]], old_enrichment[["Database"]]))
        ]
        if (length(sim_missing) > 0) {
          sim_rows <- old_enrichment[
            old_enrichment[["Database"]] %in% sub("_sim$", "", sim_missing),
            ,
            drop = FALSE
          ]
          if (nrow(sim_rows) > 0) {
            sim_rows[["Database"]] <- paste0(sim_rows[["Database"]], "_sim")
            enrichment <- dplyr::bind_rows(enrichment, sim_rows)
            for (sim_db in unique(sim_rows[["Database"]])) {
              raw_db <- sub("_sim$", "", sim_db)
              sim_groups <- unique(sim_rows[
                sim_rows[["Database"]] == sim_db,
                "Groups"
              ])
              for (sim_group in sim_groups) {
                raw_name <- paste(sim_group, raw_db, sep = "-")
                sim_name <- paste(sim_group, sim_db, sep = "-")
                raw_res <- res[["results"]][[raw_name]]
                if (is.null(raw_res)) {
                  raw_res <- old_results[[raw_name]]
                }
                if (!is.null(raw_res)) {
                  sim_res <- raw_res
                  sim_result <- sim_res@result
                  sim_result[["Database"]] <- sim_db
                  sim_res@result <- sim_result
                  res[["results"]][[sim_name]] <- sim_res
                }
              }
            }
          }
        }
      }
      enrichment <- unique(dplyr::bind_rows(old_enrichment, enrichment))
      res[["enrichment"]] <- enrichment
      if (!is.null(srt@tools[[result_key]][["results"]])) {
        merged_results <- old_results
        merged_results[names(res[["results"]])] <- res[["results"]]
        res[["results"]] <- merged_results
      }
    }
    srt@tools[[result_key]] <- utils::modifyList(
      res,
      list(DE_threshold = DE_threshold)
    )
    return(srt)
  }
  if (isTRUE(use_object) && inherits(srt, "SummarizedExperiment")) {
    return(
      store_meta(
        srt,
        "GSEA",
        utils::modifyList(res, list(DE_threshold = DE_threshold))
      )
    )
  } else {
    return(res)
  }
}

gsea_default_bpparam <- function() {
  if (
    !isTRUE(check_r("BiocParallel", install = FALSE, verbose = FALSE)[[
      "BiocParallel"
    ]])
  ) {
    return(NULL)
  }
  get_namespace_fun("BiocParallel", "SerialParam")(progressbar = FALSE)
}

# clusterProfiler 4.20 replaced its fgsea dispatcher with enrichit. Keep the
# requested numerical engine; use enrichit's public result converter only.
gsea_fgsea_result <- function(
  geneList,
  minGSSize,
  maxGSSize,
  nPermSimple,
  eps,
  scoreType,
  pAdjustMethod,
  pvalueCutoff,
  TERM2GENE,
  TERM2NAME,
  verbose,
  BPPARAM = NULL
) {
  if (is.null(BPPARAM)) {
    BPPARAM <- gsea_default_bpparam()
  }
  if ("by" %in% names(formals(clusterProfiler::GSEA))) {
    gsea_args <- list(
      geneList = geneList,
      minGSSize = minGSSize,
      maxGSSize = maxGSSize,
      nPermSimple = nPermSimple,
      eps = eps,
      scoreType = scoreType,
      pAdjustMethod = pAdjustMethod,
      pvalueCutoff = pvalueCutoff,
      TERM2GENE = TERM2GENE,
      TERM2NAME = TERM2NAME,
      by = "fgsea",
      verbose = verbose
    )
    if (!is.null(BPPARAM)) {
      gsea_args$BPPARAM <- BPPARAM
    }
    return(do.call(clusterProfiler::GSEA, gsea_args))
  }
  check_r(c("fgsea", "enrichit"), verbose = FALSE)
  gene_sets <- lapply(
    split(as.character(TERM2GENE[[2L]]), TERM2GENE[[1L]]),
    unique
  )
  fgsea_args <- list(
    pathways = gene_sets,
    stats = geneList,
    minSize = minGSSize,
    maxSize = maxGSSize,
    nPermSimple = nPermSimple,
    eps = eps,
    scoreType = scoreType,
    gseaParam = 1,
    nproc = 0
  )
  if (!is.null(BPPARAM)) {
    fgsea_args$BPPARAM <- BPPARAM
  }
  res <- as.data.frame(do.call(fgsea::fgsea, fgsea_args))
  res$padj <- stats::p.adjust(res$pval, method = pAdjustMethod)
  res <- res[
    !is.na(res$pval) &
      res$pval <= pvalueCutoff &
      !is.na(res$padj) &
      res$padj <= pvalueCutoff,
    ,
    drop = FALSE
  ]
  if (!nrow(res)) {
    return(NULL)
  }
  res$Description <- as.character(TERM2NAME[[2L]])[
    match(res$pathway, TERM2NAME[[1L]])
  ]
  result <- enrichit::as_gseaResult(
    res,
    geneList = geneList,
    geneSets = gene_sets,
    exponent = 1,
    scoreType = scoreType,
    pAdjustMethod = pAdjustMethod
  )
  result@result <- result@result[
    order(result@result$p.adjust, -abs(result@result$NES)),
    ,
    drop = FALSE
  ]
  result@params <- c(
    result@params,
    list(
      pvalueCutoff = pvalueCutoff,
      eps = eps,
      pAdjustMethod = pAdjustMethod,
      minGSSize = minGSSize,
      maxGSSize = maxGSSize,
      backend = "fgsea"
    )
  )
  result
}
