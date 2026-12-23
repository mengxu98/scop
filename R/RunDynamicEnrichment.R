#' @title RunDynamicEnrichment
#'
#' @description
#' Calculates gene-set scores from the specified database (`db`) for each lineage using the specified scoring method (`score_method`).
#' It then treats these scores as expression values and uses them as input to the RunDynamicFeatures function to identify dynamically enriched terms along the lineage.
#'
#' @md
#' @inheritParams RunEnrichment
#' @inheritParams DynamicHeatmap
#' @inheritParams CellScoring
#' @param score_method The method to use for scoring.
#' Can be `"Seurat"`, `"AUCell"`, `"UCell"`, `"GSVA"`, `"ssGSEA"`,
#' `"zscore"`, `"PLAGE"`, or `"VISION"`.
#' Multiple methods can be supplied at once; each method will be written to a
#' method-suffixed assay before dynamic-feature fitting.
#'
#' @seealso
#' [RunDynamicFeatures], [DynamicHeatmap]
#'
#' @export
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunSlingshot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   reduction = "UMAP"
#' )
#' pancreas_sub <- RunDynamicFeatures(
#'   pancreas_sub,
#'   lineages = "Lineage1",
#'   fit_method = "pretsa",
#'   n_candidates = 200
#' )
#' ht1 <- DynamicHeatmap(
#'   pancreas_sub,
#'   lineages = "Lineage1",
#'   cell_annotation = "CellType",
#'   n_split = 3
#' )
#'
#' pancreas_sub <- RunDynamicEnrichment(
#'   pancreas_sub,
#'   lineages = "Lineage1",
#'   score_method = "AUCell",
#'   db = "GO_BP",
#'   species = "Mus_musculus"
#' )
#' ht2 <- DynamicHeatmap(
#'   pancreas_sub,
#'   assay = "GO_BP",
#'   lineages = "Lineage1_GO_BP",
#'   cell_annotation = "CellType",
#'   n_split = 3,
#'   split_method = "kmeans-peaktime"
#' )
RunDynamicEnrichment <- function(
  object,
  lineages,
  score_method = "AUCell",
  layer = "data",
  assay = NULL,
  min_expcells = 20,
  r.sq = 0.2,
  dev.expl = 0.2,
  padjust = 0.05,
  IDtype = "symbol",
  species = "Homo_sapiens",
  db = "GO_BP",
  db_update = FALSE,
  db_version = "latest",
  convert_species = TRUE,
  Ensembl_version = NULL,
  mirror = NULL,
  features = NULL,
  TERM2GENE = NULL,
  TERM2NAME = NULL,
  minGSSize = 10,
  maxGSSize = 500,
  backend = c("cpp", "r"),
  cores = 1,
  verbose = TRUE,
  seed = 11,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  species <- normalize_species_name(species)
  set.seed(seed)
  dots <- list(...)
  backend_missing <- missing(backend)
  score_method <- unique(vapply(
    as.character(score_method),
    normalize_gene_set_scoring_method,
    FUN.VALUE = character(1),
    arg_name = "score_method"
  ))
  backend <- match.arg(backend)
  cpp_supported_methods <- c(
    "AUCell",
    "UCell",
    "Seurat",
    "GSVA",
    "ssGSEA",
    "zscore",
    "PLAGE"
  )
  score_method_cpp_unsupported <- setdiff(score_method, cpp_supported_methods)
  if (
    !identical(backend, "r") &&
      length(score_method_cpp_unsupported) > 0L &&
      !isTRUE(backend_missing)
  ) {
    log_message(
      "{.arg backend = 'cpp'} currently supports {.arg score_method} values {.val {cpp_supported_methods}} only",
      message_type = "error"
    )
  }
  assay <- assay %||% DefaultAssay(srt)

  feature_union <- c()
  for (l in lineages) {
    if (!paste0("DynamicFeatures_", l) %in% names(srt@tools)) {
      log_message(
        "{.val {l}} info not found in the srt object. Should perform {.fn RunDynamicFeatures} first",
        message_type = "error"
      )
    }
    DynamicFeatures <- srt@tools[[paste0("DynamicFeatures_", l)]][[
      "DynamicFeatures"
    ]]
    DynamicFeatures <- DynamicFeatures[
      DynamicFeatures$exp_ncells > min_expcells &
        DynamicFeatures$r.sq > r.sq &
        DynamicFeatures$dev.expl > dev.expl &
        DynamicFeatures$padjust < padjust,
      ,
      drop = FALSE
    ]
    feature_union <- c(feature_union, DynamicFeatures[, "features"])
  }
  feature_union <- unique(feature_union)

  assay_features <- rownames(srt[[assay]])
  if (!is.null(features)) {
    feature_list <- normalize_feature_list_input(features)
  } else if (is.null(TERM2GENE)) {
    db_list <- PrepareDB(
      species = species,
      db = db,
      db_update = db_update,
      db_version = db_version,
      db_IDtypes = IDtype,
      convert_species = convert_species,
      Ensembl_version = Ensembl_version,
      mirror = mirror,
      ...
    )
  } else {
    db <- "custom"
    db_list <- gene_set_custom_database(
      species,
      NULL,
      TERM2GENE,
      TERM2NAME,
      IDtype
    )
  }

  db_to_score <- if (!is.null(features)) {
    "custom"
  } else {
    db
  }

  for (term in db_to_score) {
    if (is.null(features)) {
      TERM2GENE_tmp <- db_list[[species]][[term]][["TERM2GENE"]][, c(
        "Term",
        IDtype
      )]
      TERM2NAME_tmp <- db_list[[species]][[term]][["TERM2NAME"]]
      dup <- duplicated(TERM2GENE_tmp)
      na <- Matrix::rowSums(is.na(TERM2GENE_tmp)) > 0
      TERM2GENE_tmp <- TERM2GENE_tmp[!(dup | na), , drop = FALSE]
      term_use <- unique(TERM2GENE_tmp[
        TERM2GENE_tmp[, IDtype] %in% feature_union,
        "Term"
      ])
      TERM2GENE_tmp <- TERM2GENE_tmp[
        TERM2GENE_tmp[, "Term"] %in% term_use,
        ,
        drop = FALSE
      ]
      TERM2NAME_tmp <- TERM2NAME_tmp[
        TERM2NAME_tmp[, "Term"] %in% term_use,
        ,
        drop = FALSE
      ]
      feature_list <- gene_set_scoring_split_terms(
        TERM2GENE_tmp,
        TERM2NAME_tmp,
        IDtype
      )
    }

    gene_sets <- seq_along(feature_list)
    member_sets <- rep.int(gene_sets, lengths(feature_list))
    members <- unlist(feature_list, use.names = FALSE) %||% character()
    scoring_features <- list()
    for (signed in unique(score_method == "UCell")) {
      ids <- if (signed) sub("[+-]$", "", members, perl = TRUE) else members
      present <- ids %in% assay_features
      measured <- split(
        ids[present],
        factor(member_sets[present], levels = gene_sets)
      )
      if (signed) {
        measured <- lapply(measured, unique)
      }
      names(measured) <- names(feature_list)
      sizes <- lengths(measured)
      keep <- sizes > 0L & sizes >= minGSSize & sizes <= maxGSSize
      if (!is.null(features)) {
        keep <- keep &
          vapply(measured, function(gs) any(gs %in% feature_union), logical(1))
      }
      scoring_features[[if (signed) "UCell" else "other"]] <- if (signed) {
        feature_list[keep]
      } else {
        measured[keep]
      }
    }

    for (method_i in score_method) {
      backend_i <- backend
      if (!identical(backend, "r") && !method_i %in% cpp_supported_methods) {
        log_message(
          "{.arg score_method = {.val {method_i}}} does not have a C++ backend yet; using {.arg backend = 'r'} for this run.",
          message_type = "warning",
          verbose = verbose
        )
        backend_i <- "r"
      }
      assay_name_i <- if (length(score_method) > 1L) {
        paste(term, method_i, sep = "_")
      } else {
        term
      }
      srt <- do.call(
        CellScoring,
        c(
          list(
            object = srt,
            features = scoring_features[[
              if (method_i == "UCell") "UCell" else "other"
            ]],
            method = method_i,
            classification = FALSE,
            layer = layer,
            assay = assay,
            name = assay_name_i,
            new_assay = TRUE,
            minGSSize = minGSSize,
            maxGSSize = maxGSSize,
            backend = backend_i,
            cores = cores,
            verbose = verbose
          ),
          dots
        )
      )
      srt <- RunDynamicFeatures(
        object = srt,
        lineages = lineages,
        features = rownames(srt[[assay_name_i]]),
        suffix = paste(lineages, assay_name_i, sep = "_"),
        assay = assay_name_i,
        cores = cores,
        verbose = verbose
      )
    }
  }

  log_message(
    "Dynamic enrichment analysis completed",
    message_type = "success",
    verbose = verbose
  )

  return(srt)
}
