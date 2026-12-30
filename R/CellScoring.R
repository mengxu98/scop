#' @title Cell scoring
#'
#' @description
#' Score gene sets in a Seurat object or compute AUCell scores in one pass
#' over expression blocks. For Seurat input without blocking, the function
#' calculates scores for a given set of features and stores them in `meta.data`
#' and/or a score assay, depending on `new_assay` and `store_metadata`.
#' Scoring provenance is retained for downstream plot functions such as
#' [CellScoringPlot()].
#'
#' @md
#' @inheritParams thisutils::parallelize_fun
#' @inheritParams CellDimPlot
#' @inheritParams RunEnrichment
#' @inheritParams RunStandardWorkflow
#' @inheritParams FeatureDimPlot
#' @inheritParams RunGSVA
#' @param object A Seurat object. For `method = "AUCell"` and `backend = "cpp"`,
#'   also accepts a genes-by-cells matrix, a non-empty list of matrices or Seurat
#'   objects, or a function `object(i)` returning block `i` starting at 1 and
#'   `NULL` at the end. Blocks must have identical gene names in the same order.
#' @param layer Expression layer for Seurat inputs. Defaults to `"data"` for a
#'   single object and `"counts"` for Seurat objects supplied in blocks.
#' @param split.by Metadata column used to score cell groups separately. For
#' ssGSEA, groups share the assay-wide set of expressed genes; normalization,
#' when enabled, is applied separately within each group. Both ssGSEA backends read DiskMatrix inputs in cell blocks and use one score range per group across all blocks. DiskMatrix GSVA uses the C++ backend to estimate distributions across each group. Empirical scoring of raw uint32 counts uses bounded frequency tables when possible. For supported ordered uint32 views, Gaussian and Poisson scoring reuse temporary count blocks with cell positions after fitting, avoiding a second scan of the source. For raw counts, packed blocks store counts separately from cell gaps so that fitting can skip the gaps. Temporary storage depends on count sizes and the spacing of nonzero cells.
#' @param features A named list of gene sets for scoring. Every gene set is
#' scored in every cell; list names are program labels and do not need to be
#' cell types. If `NULL`, `db` will be used to create feature sets.
#' @param termnames A vector of term names to be used from the database. Default is `NULL`, in which case all features from the database are used.
#' @param method The method to use for scoring. Can be `"Seurat"`, `"AUCell"`,
#' `"UCell"`, `"GSVA"`, `"ssGSEA"`, `"zscore"`, `"PLAGE"`, or `"VISION"`.
#' Multiple methods can be supplied at once; in that case each method is run
#' separately and stored with a method suffix such as `"GO_AUCell"` or
#' `"GO_GSVA"`.
#' @param backend Scoring backend. `"cpp"` is the default for supported methods.
#' `"r"` uses the original package implementation. `"cpp"` currently supports
#' `method = "Seurat"`, `method = "AUCell"`, `method = "GSVA"`,
#' `method = "UCell"`, `method = "ssGSEA"`, `method = "zscore"`, and
#' `method = "PLAGE"`. `method = "VISION"` falls back to `"r"` when
#' `backend` is not explicitly set. For `method = "GSVA"` with
#' `kcdf = "Gaussian"`, `backend = "cpp"` uses the package C++ kernel.
#' For AUCell, both backends use the same deterministic gene-order tie rule by
#' default. Supplying an AUCell option such as `aucMaxRank` uses AUCell's own
#' rankings. The R backend then also delegates AUC calculation to AUCell.
#' @param classification Whether to perform classification based on the scores.
#' @param name Assay to store the scores in. Only used if new_assay is TRUE. Default is `""`.
#' @param new_assay Whether to create a new assay for storing the scores.
#' @param store_metadata Whether to also store score columns in `meta.data`.
#' When `NULL`, manual `features = list(...)` input is stored in `meta.data` by default,
#' while database-derived results stay assay-only when `new_assay = TRUE`.
#' @param ... Additional scoring options. Matrix and block inputs require named
#'   `features` and accept `auc_threshold` (default `0.05`), `tie_method`
#'   (`"first"`, `"hash"` or `"numpy"`) and `expressed_features` (genes detected
#'   across all blocks). If omitted, global detection and normalization are
#'   resolved in one pass.
#' @return For a Seurat object, the updated object. For matrix, list or function
#'   input, a list with `scores` (cells by gene sets, in input order), `gene_sets`,
#'   `auc_max_rank`, `n_universe`, `n_cells` and `n_blocks`.
#' @param seed Random seed. Defaults to 11 for Seurat input. For matrix and
#'   block inputs, the seed defaults to 0 and applies to randomized ties.
#' @param cores Number of CPU cores. With `NULL`, matrix and block scoring uses
#'   one thread. Single Seurat input uses the process OpenMP team for C++
#'   kernels and one R worker otherwise.
#'
#' @export
#'
#' @examples
#' x <- matrix(seq_len(120), nrow = 30, dimnames = list(paste0("g", 1:30), NULL))
#' blocks <- list(x[, 1:2], x[, 3:4])
#' CellScoring(blocks, list(program = c("g29", "g30")), method = "AUCell")$scores
#'
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' features_all <- rownames(pancreas_sub)
#' pancreas_sub <- CellScoring(
#'   pancreas_sub,
#'   features = list(
#'     A = features_all[1:100],
#'     B = features_all[101:200]
#'   ),
#'   method = "AUCell",
#'   name = "test"
#' )
#' CellDimPlot(pancreas_sub, "test_classification")
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   features = "test_A"
#' )
#'
#' pancreas_sub <- CellScoring(
#'   pancreas_sub,
#'   features = list(A = features_all[1:100]),
#'   method = c("AUCell", "GSVA")
#' )
#' FeatureStatPlot(
#'   pancreas_sub,
#'   stat.by = c("AUCell_A", "GSVA_A"),
#'   group.by = "CellType",
#'   plot.by = "feature",
#'   plot_type = "violin",
#'   stack = TRUE
#' )
#'
#' FeatureDimPlot(
#'   pancreas_sub,
#'   features = c("AUCell_A", "GSVA_A"),
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
#'
#' GroupHeatmap(
#'   pancreas_sub,
#'   features = c("AUCell_A", "GSVA_A", "Sox9", "Anxa2", "Bicc1"),
#'   group.by = "CellType"
#' )
CellScoring <- function(
  object,
  features = NULL,
  layer = "data",
  assay = NULL,
  split.by = NULL,
  IDtype = "symbol",
  species = "Homo_sapiens",
  db = "GO_BP",
  termnames = NULL,
  db_update = FALSE,
  db_version = "latest",
  convert_species = TRUE,
  Ensembl_version = NULL,
  mirror = NULL,
  minGSSize = 10,
  maxGSSize = 500,
  method = "Seurat",
  backend = c("cpp", "r"),
  classification = TRUE,
  name = "",
  new_assay = FALSE,
  store_metadata = NULL,
  seed = 11,
  cores = NULL,
  verbose = TRUE,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  matrix_input <- is.matrix(srt) || inherits(srt, c("Matrix", "DiskMatrix"))
  if (
    !inherits(srt, "Seurat") &&
      (matrix_input ||
        is.function(srt) ||
        (is.list(srt) && !is.data.frame(srt)))
  ) {
    if (
      length(method) != 1L ||
        normalize_gene_set_scoring_method(method) != "AUCell" ||
        match.arg(backend) != "cpp"
    ) {
      log_message(
        "Matrix and block inputs require {.code method = \"AUCell\"} and {.code backend = \"cpp\"}",
        message_type = "error"
      )
    }
    if (
      !is.null(split.by) ||
        new_assay ||
        isTRUE(store_metadata) ||
        (!missing(classification) && isTRUE(classification))
    ) {
      log_message(
        "Grouping, classification and score storage require a Seurat object",
        message_type = "error"
      )
    }
    dots <- list(...)
    if (
      length(dots) &&
        (is.null(names(dots)) ||
          anyDuplicated(names(dots)) ||
          !all(
            names(dots) %in%
              c(
                "auc_threshold",
                "expressed_features",
                "tie_method",
                "chunk_size"
              )
          ))
    ) {
      log_message(
        "Block scoring accepts only {.arg auc_threshold}, {.arg expressed_features}, {.arg tie_method}, and {.arg chunk_size} in {.arg ...}",
        message_type = "error"
      )
    }
    blocks_arg <- if (inherits(srt, "DiskMatrix")) {
      nc_dm <- ncol(srt)
      cs_dm <- as.integer(max(1L, dots[["chunk_size"]] %||% 20000L))
      starts_dm <- seq.int(1L, nc_dm, by = cs_dm)
      function(block_idx) {
        if (block_idx > length(starts_dm)) {
          return(NULL)
        }
        s_dm <- starts_dm[[block_idx]]
        e_dm <- min(nc_dm, s_dm + cs_dm - 1L)
        methods::as(srt[, s_dm:e_dm, drop = FALSE], "dgCMatrix")
      }
    } else if (matrix_input) {
      list(srt)
    } else {
      srt
    }
    return(aucell_score_blocks(
      blocks = blocks_arg,
      gene_sets = features,
      layer = if (missing(layer)) "counts" else layer,
      assay = assay,
      auc_threshold = dots[["auc_threshold"]] %||% 0.05,
      expressed_features = dots[["expressed_features"]],
      tie_method = dots[["tie_method"]] %||% "first",
      seed = if (missing(seed)) 0L else seed,
      cores = cores %||% 1L
    ))
  }
  species <- normalize_species_name(species)
  log_message(
    "Start cell scoring",
    verbose = verbose
  )
  set.seed(seed)
  dots <- list(...)

  method <- unique(vapply(
    as.character(method),
    normalize_gene_set_scoring_method,
    FUN.VALUE = character(1),
    arg_name = "method"
  ))
  if (length(method) > 1L) {
    for (method_i in method) {
      name_i <- if (nzchar(name)) {
        paste(name, method_i, sep = "_")
      } else {
        method_i
      }
      srt <- do.call(
        CellScoring,
        c(
          list(
            object = srt,
            features = features,
            layer = layer,
            assay = assay,
            split.by = split.by,
            IDtype = IDtype,
            species = species,
            db = db,
            termnames = termnames,
            db_update = db_update,
            db_version = db_version,
            convert_species = convert_species,
            Ensembl_version = Ensembl_version,
            mirror = mirror,
            minGSSize = minGSSize,
            maxGSSize = maxGSSize,
            method = method_i,
            backend = backend,
            classification = classification,
            name = name_i,
            new_assay = new_assay,
            store_metadata = store_metadata,
            seed = seed,
            cores = cores,
            verbose = verbose
          ),
          dots
        )
      )
    }
    return(srt)
  }
  method <- method[[1]]
  backend_missing <- missing(backend)
  backend <- match.arg(backend)
  cpp_supported_methods <- c(
    "Seurat",
    "AUCell",
    "UCell",
    "GSVA",
    "ssGSEA",
    "zscore",
    "PLAGE"
  )
  if (!identical(backend, "r") && !method %in% cpp_supported_methods) {
    if (isTRUE(backend_missing)) {
      log_message(
        "{.arg method = {.val {method}}} does not have a C++ backend yet; using {.arg backend = 'r'} for this run.",
        message_type = "warning",
        verbose = verbose
      )
      backend <- "r"
    } else {
      log_message(
        "{.arg backend = 'cpp'} currently supports {.arg method} values {.val {cpp_supported_methods}} only",
        message_type = "error"
      )
    }
  }
  assay <- assay %||% DefaultAssay(srt)
  if (layer == "counts") {
    status <- CheckDataType(srt, layer = "counts", assay = assay)
    if (status != "raw_counts") {
      log_message(
        "Data is not raw counts",
        message_type = "warning",
        verbose = verbose
      )
    }
  }
  if (layer == "data") {
    status <- CheckDataType(srt, layer = "data", assay = assay)
    if (status == "raw_counts") {
      log_message(
        "Perform {.fn NormalizeData} with {.arg normalization.method = 'LogNormalize'} on {.arg srt}"
      )
      srt <- NormalizeData(
        object = srt,
        assay = assay,
        normalization.method = "LogNormalize",
        verbose = FALSE
      )
    }
    if (status == "raw_normalized_counts") {
      log_message(
        "Perform {.fn NormalizeData} with {.arg normalization.method = 'LogNormalize'} on {.arg srt}"
      )
      srt <- NormalizeData(
        object = srt,
        assay = assay,
        normalization.method = "LogNormalize",
        verbose = FALSE
      )
    }
  }
  if (name == "" && isTRUE(new_assay)) {
    log_message(
      "{.arg name} must be specified when {.arg new_assay = TRUE}",
      message_type = "error"
    )
  }
  features_input_supplied <- !is.null(features)
  if (is.null(store_metadata)) {
    store_metadata <- isTRUE(features_input_supplied) || !isTRUE(new_assay)
  } else {
    if (
      !is.logical(store_metadata) ||
        length(store_metadata) != 1L ||
        is.na(store_metadata)
    ) {
      log_message(
        "{.arg store_metadata} must be TRUE, FALSE, or NULL",
        message_type = "error"
      )
    }
  }
  if (is.null(features)) {
    for (single_db in db) {
      db_list <- PrepareDB(
        species = species,
        db = single_db,
        db_update = db_update,
        db_version = db_version,
        db_IDtypes = IDtype,
        convert_species = convert_species,
        Ensembl_version = Ensembl_version,
        mirror = mirror,
        ...
      )
      db_data <- db_list[[species]][[single_db]]
      term2gene_tmp <- db_data[["TERM2GENE"]][, c("Term", IDtype)]
      term2name_tmp <- db_data[["TERM2NAME"]]
      keep_term_gene <- !duplicated(term2gene_tmp) &
        stats::complete.cases(term2gene_tmp)
      term2gene_tmp <- term2gene_tmp[keep_term_gene, , drop = FALSE]
      term2name_tmp <- term2name_tmp[
        term2name_tmp[, "Term"] %in% term2gene_tmp[, "Term"],
        ,
        drop = FALSE
      ]

      features_tmp <- gene_set_scoring_split_terms(
        term2gene_tmp,
        unique(term2name_tmp),
        IDtype
      )
      if (is.null(termnames)) {
        gssize <- sapply(features_tmp, length)
        features_tmp <- features_tmp[gssize >= minGSSize & gssize <= maxGSSize]
      } else {
        term_order <- order(match(names(features_tmp), termnames), na.last = NA)
        if (length(term_order)) {
          features_tmp <- features_tmp[term_order]
        } else {
          log_message(
            "None of termnames found in the db: {.val {single_db}}",
            message_type = "error"
          )
        }
      }
      features <- c(features, features_tmp)
    }
  }

  if (!is.list(features) || length(names(features)) == 0) {
    log_message(
      "{.arg features} must be a named list",
      message_type = "error"
    )
  }
  dots <- list(...)
  kcdf <- dots[["kcdf"]] %||%
    if (identical(layer, "counts")) "Poisson" else "Gaussian"
  kcdf <- match.arg(kcdf, c("Gaussian", "Poisson", "none"))
  cpp_chunk_size <- dots[["cpp_chunk_size"]] %||% NULL
  abs.ranking <- dots[["abs.ranking"]] %||% FALSE
  min.sz <- dots[["min.sz"]] %||% minGSSize
  max.sz <- dots[["max.sz"]] %||% maxGSSize
  mx.diff <- dots[["mx.diff"]] %||% TRUE
  tau <- dots[["tau"]] %||% 1
  ssgsea.norm <- dots[["ssgsea.norm"]] %||% TRUE
  expr_data <- GetAssayData5(
    srt,
    layer = layer,
    assay = assay
  )
  expressed_features_arg <- dots[["expressed_features"]]
  seurat_exact_sampling <- identical(method, "Seurat") &&
    identical(dots[["sampling"]], "seurat") &&
    is.null(expressed_features_arg)
  if (method != "UCell") {
    if (seurat_exact_sampling) {
      features_expressed <- rownames(expr_data)
    } else if (!is.null(expressed_features_arg)) {
      features_expressed <- intersect(
        unique(as.character(expressed_features_arg)),
        rownames(expr_data)
      )
      if (
        identical(method, "ssGSEA") &&
          length(features_expressed) < nrow(expr_data)
      ) {
        expressed_rows <- match(features_expressed, rownames(expr_data))
        expr_data <- expr_data[expressed_rows, , drop = FALSE]
      }
    } else {
      expressed <- if (method %in% c("GSVA", "ssGSEA", "zscore", "PLAGE")) {
        gene_set_scoring_nonzero_rows(expr_data)
      } else {
        disk_row_nnz(expr_data) > 0
      }
      expressed_rows <- which(expressed)
      features_expressed <- rownames(expr_data)[expressed_rows]
      if (
        identical(method, "ssGSEA") &&
          length(features_expressed) < nrow(expr_data)
      ) {
        expr_data <- expr_data[expressed_rows, , drop = FALSE]
      }
    }
    if (
      all(vapply(
        features,
        function(x) is.character(x) && is.null(attributes(x)),
        logical(1)
      ))
    ) {
      genes <- as.character(unlist(features, use.names = FALSE))
      keep <- genes %in% features_expressed
      sets <- rep.int(seq_along(features), lengths(features))
      features <- stats::setNames(
        split(genes[keep], factor(sets[keep], levels = seq_along(features))),
        names(features)
      )
    } else {
      features <- lapply(features, function(genes) {
        genes[genes %in% features_expressed]
      })
    }
  }
  nonempty <- lengths(features) > 0L
  if (any(!nonempty)) {
    features_none <- names(features)[!nonempty]
    log_message(
      "The following features were filtered because not found in the srt assay: {.val {features_none}}",
      message_type = "warning",
      verbose = verbose
    )
  }
  features <- features[nonempty]
  labels <- names(features)
  names(features) <- make.unique(make.names(labels))
  score_cols <- stats::setNames(
    make.unique(gene_set_scoring_make_score_colnames(labels, prefix = name)),
    names(features)
  )
  log_message(
    "Number of feature lists to be scored: {.val {length(features)}}",
    verbose = verbose
  )

  if (!is.null(split.by)) {
    split_groups <- srt@meta.data[[split.by]]
    names(split_groups) <- colnames(srt)
    split_cells <- split(
      colnames(srt),
      split_groups,
      drop = TRUE
    )
    split_cells <- split_cells[lengths(split_cells) > 0L]
  } else {
    split_cells <- list(All = colnames(srt))
  }
  scores_list <- list()
  for (i in seq_along(split_cells)) {
    cells_sp <- split_cells[[i]]
    if (method == "Seurat") {
      if (identical(backend, "cpp")) {
        expr_sp <- if (
          (inherits(expr_data, "dgCMatrix") || is_disk_matrix(expr_data)) &&
            identical(cells_sp, colnames(expr_data)) &&
            !anyDuplicated(cells_sp) &&
            (is_disk_matrix(expr_data) || !length(expr_data@factors))
        ) {
          expr_data
        } else {
          expr_data[, cells_sp, drop = FALSE]
        }
        module_scores <- run_seurat_module_scores(
          expr_data = expr_sp,
          features = features,
          pool = dots[["pool"]] %||% NULL,
          nbin = dots[["nbin"]] %||% 24,
          ctrl = dots[["ctrl"]] %||% 100,
          seed = seed,
          cores = normalize_thread_count(cores),
          sampling = dots[["sampling"]] %||% "legacy"
        )
        filtered <- names(features)[
          !names(features) %in% colnames(module_scores)
        ]
        if (length(filtered) > 0) {
          log_message(
            "The following features were filtered when scoring: {.val {filtered}}",
            message_type = "warning",
            verbose = verbose
          )
        }
        features_keep <- features[!names(features) %in% filtered]
        features_nm <- names(features_keep)
        scores <- as.data.frame(
          as_matrix(module_scores)
        )[, names(features_keep), drop = FALSE]
      } else {
        srt_sp <- srt[, cells_sp, drop = FALSE]
        srt_tmp <- AddModuleScore2(
          srt_sp,
          features = features,
          name = name,
          layer = layer,
          assay = assay,
          seed = seed,
          cores = cores,
          verbose = verbose,
          ...
        )
        if (name != "") {
          scores <- srt_tmp[[paste0(name, seq_along(features))]]
        } else {
          scores <- srt_tmp[[paste0("X", seq_along(features))]]
        }
        features_nm <- names(features)
      }
    } else if (method == "UCell") {
      if (identical(backend, "cpp")) {
        ties_method <- dots[["ties.method"]] %||% "average"
        if (identical(ties_method, "random")) {
          log_message(
            "{.arg ties.method = 'random'} requires {.arg backend = 'r'}",
            message_type = "error"
          )
        }
        expr_sp <- expr_data[, cells_sp, drop = FALSE]
        ucell_scores <- run_ucell_scores(
          expr_counts = expr_sp,
          gene_sets = features,
          max_rank = dots[["maxRank"]] %||% 1500,
          negative_weight = dots[["w_neg"]] %||% 1,
          missing_genes = dots[["missing_genes"]] %||% "impute",
          ties_method = ties_method,
          cores = normalize_thread_count(cores)
        )
        filtered <- names(features)[
          !names(features) %in% colnames(ucell_scores)
        ]
        features_keep <- features[!names(features) %in% filtered]
        features_nm <- names(features_keep)
        scores <- as.data.frame(
          as_matrix(ucell_scores)
        )[, names(features_keep), drop = FALSE]
      } else {
        check_r("UCell", verbose = FALSE)
        srt_sp <- srt[, cells_sp, drop = FALSE]
        srt_tmp <- UCell::AddModuleScore_UCell(
          srt_sp,
          features = features,
          name = name,
          slot = layer,
          assay = assay,
          ...
        )
        filtered <- names(features)[
          !paste0(names(features), name) %in% colnames(srt_tmp@meta.data)
        ]
        features_keep <- features[!names(features) %in% filtered]
        features_nm <- names(features_keep)
        scores <- srt_tmp[[paste0(names(features_keep), name)]]
      }
      if (length(filtered) > 0) {
        log_message(
          "The following features were filtered when scoring: {.val {filtered}}",
          message_type = "warning",
          verbose = verbose
        )
      }
    } else if (method == "AUCell") {
      expr_sp <- if (
        inherits(expr_data, "dgCMatrix") &&
          identical(cells_sp, colnames(expr_data)) &&
          !anyDuplicated(cells_sp) &&
          !length(expr_data@factors)
      ) {
        expr_data
      } else {
        expr_data[, cells_sp, drop = FALSE]
      }
      aucell_option_names <- c(
        "featureType",
        "plotStats",
        "splitByBlocks",
        "BPPARAM",
        "keepZeroesAsNA",
        "normAUC",
        "aucMaxRank"
      )
      use_official_rankings <- any(names(dots) %in% aucell_option_names)
      if (isTRUE(use_official_rankings)) {
        check_r("AUCell", verbose = FALSE)
        build_names <- c(
          "featureType",
          "plotStats",
          "splitByBlocks",
          "BPPARAM",
          "keepZeroesAsNA",
          "nCores",
          "mctype"
        )
        build_args <- dots[intersect(names(dots), build_names)]
        build_args <- utils::modifyList(
          list(
            exprMat = as_matrix(expr_sp),
            plotStats = FALSE,
            verbose = verbose
          ),
          build_args
        )
        norm_auc <- dots[["normAUC"]] %||% TRUE
        auc_max_rank <- aucell_rank_cutoff(
          dots[["aucMaxRank"]] %||% ceiling(0.05 * nrow(expr_sp)),
          norm_auc,
          if (is.null(dots[["aucMaxRank"]])) 0.05
        )
        rankings <- do.call(AUCell::AUCell_buildRankings, build_args)
        if (identical(backend, "cpp")) {
          auc_scores <- run_aucell_scores_from_official_rankings(
            rankings,
            features,
            auc_max_rank = auc_max_rank,
            norm_auc = norm_auc
          )
        } else {
          calc_args <- dots[intersect(
            names(dots),
            c("nCores", "normAUC", "aucMaxRank")
          )]
          calc_args <- utils::modifyList(
            list(geneSets = features, rankings = rankings, verbose = verbose),
            calc_args
          )
          calc_args$aucMaxRank <- auc_max_rank
          calc_args$normAUC <- TRUE
          cutoff <- auc_max_rank
          auc_scores <- as_matrix(Matrix::t(AUCell::getAUC(do.call(
            AUCell::AUCell_calcAUC,
            calc_args
          ))))
          if (isFALSE(norm_auc)) {
            if (cutoff == 1L) {
              auc_scores[] <- 0
            } else {
              present <- lengths(lapply(
                features[colnames(auc_scores)],
                intersect,
                y = rownames(rankings)
              ))
              hits <- pmin(present, cutoff - 1)
              normalized_max <- hits * (cutoff - (hits + 1) / 2)
              numerator <- round(sweep(auc_scores, 2L, normalized_max, "*"))
              auc_scores <- sweep(numerator, 2L, cutoff * present, "/")
            }
          }
        }
        filtered <- names(features)[!names(features) %in% colnames(auc_scores)]
      } else if (identical(backend, "cpp")) {
        if (inherits(expr_sp, "DiskMatrix")) {
          nc_dm <- ncol(expr_sp)
          cs_dm <- as.integer(max(1L, dots[["chunk_size"]] %||% 20000L))
          starts_dm <- seq.int(1L, nc_dm, by = cs_dm)
          blk_gen <- function(block_idx) {
            if (block_idx > length(starts_dm)) {
              return(NULL)
            }
            s_dm <- starts_dm[[block_idx]]
            e_dm <- min(nc_dm, s_dm + cs_dm - 1L)
            methods::as(expr_sp[, s_dm:e_dm, drop = FALSE], "dgCMatrix")
          }
          auc_scores <- aucell_score_blocks(
            blocks = blk_gen,
            gene_sets = features,
            auc_threshold = dots[["auc_threshold"]] %||% 0.05,
            tie_method = "first",
            cores = normalize_thread_count(cores)
          )$scores
        } else {
          auc_scores <- run_aucell_scores(
            expr_counts = expr_sp,
            gene_sets = features,
            strategy = "topk",
            tie_method = "first",
            auc_threshold = dots[["auc_threshold"]] %||% 0.05,
            cores = normalize_thread_count(cores)
          )
        }
        filtered <- names(features)[
          !names(features) %in% colnames(auc_scores)
        ]
      } else {
        auc_scores <- do.call(
          run_aucell_official_scores,
          c(
            list(
              expr_counts = expr_sp,
              gene_sets = features,
              tie_method = "first",
              cores = normalize_thread_count(cores)
            ),
            dots
          )
        )
        filtered <- names(features)[
          !names(features) %in% colnames(auc_scores)
        ]
      }
      if (length(filtered) > 0) {
        log_message(
          "The following features were filtered when scoring: {.val {filtered}}",
          message_type = "warning",
          verbose = verbose
        )
      }
      features_keep <- features[!names(features) %in% filtered]
      features_nm <- names(features_keep)
      scores <- as.data.frame(
        as_matrix(auc_scores)
      )[, names(features_keep), drop = FALSE]
    } else if (method %in% c("GSVA", "ssGSEA", "zscore", "PLAGE")) {
      expr_sp <- expr_data[, cells_sp, drop = FALSE]
      min_size <- max(minGSSize, min.sz)
      max_size <- min(maxGSSize, max.sz)
      if (is_disk_matrix(expr_sp) && backend == "r" && method == "ssGSEA") {
        mapped <- lapply(features, intersect, y = rownames(expr_sp))
        mapped <- mapped[
          lengths(mapped) >= min_size & lengths(mapped) <= max_size
        ]
        gs_scores <- t(disk_official_ssgsea(
          expr_sp,
          mapped,
          min_size,
          max_size,
          tau,
          ssgsea.norm,
          verbose,
          dots[["BPPARAM"]]
        ))
        filtered <- setdiff(names(features), colnames(gs_scores))
      } else if (identical(backend, "cpp")) {
        if (method == "GSVA") {
          gs_scores <- run_gsva_scores(
            expr_counts = expr_sp,
            gene_sets = features,
            kcdf = kcdf,
            min_gs_size = min_size,
            max_gs_size = max_size,
            max_diff = mx.diff,
            abs_ranking = abs.ranking,
            tau = tau,
            chunk_size = cpp_chunk_size,
            cores = normalize_thread_count(cores)
          )
        } else if (method == "ssGSEA") {
          gs_scores <- run_ssgsea_scores(
            expr_counts = expr_sp,
            gene_sets = features,
            min_gs_size = min_size,
            max_gs_size = max_size,
            alpha = tau,
            normalize = ssgsea.norm,
            keep_zero_rows = TRUE,
            cores = cores
          )
        } else if (method == "zscore") {
          gs_scores <- run_zscore_scores(
            expr_counts = expr_sp,
            gene_sets = features,
            min_gs_size = min_size,
            max_gs_size = max_size
          )
        } else {
          gs_scores <- run_plage_scores(
            expr_counts = expr_sp,
            gene_sets = features,
            min_gs_size = min_size,
            max_gs_size = max_size,
            dense_standardize = TRUE
          )
        }
        filtered <- names(features)[
          !names(features) %in% colnames(gs_scores)
        ]
      } else {
        check_r("GSVA", verbose = FALSE)
        if (is_disk_matrix(expr_sp)) {
          stop("Use backend = 'cpp' for DiskMatrix gene set scoring.")
        }
        if (identical(method, "GSVA") && inherits(expr_sp, "sparseMatrix")) {
          expr_mat <- gene_set_scoring_to_dgC(expr_sp)
          expr_mat <- gene_set_scoring_drop_stored_zeros(expr_mat)
          expr_mat <- expr_mat[
            gene_set_scoring_nonzero_rows(expr_mat),
            ,
            drop = FALSE
          ]
        } else {
          expr_mat <- as_matrix(expr_sp)
          if (!identical(method, "ssGSEA")) {
            expr_mat <- expr_mat[
              gene_set_scoring_nonzero_rows(expr_mat),
              ,
              drop = FALSE
            ]
          }
        }
        gene_sets_filtered <- lapply(features, function(gs) {
          intersect(gs, rownames(expr_mat))
        })
        keep <- lengths(gene_sets_filtered) >= min_size &
          lengths(gene_sets_filtered) <= max_size
        gene_sets_filtered <- gene_sets_filtered[keep]
        if (length(gene_sets_filtered) == 0L) {
          log_message(
            "No gene sets remain after intersecting with the expression matrix",
            message_type = "error"
          )
        }
        if (method == "GSVA") {
          param <- gsva_ecdf_param(
            exprData = expr_mat,
            geneSets = gene_sets_filtered,
            minSize = min_size,
            maxSize = max_size,
            kcdf = kcdf,
            tau = tau,
            maxDiff = mx.diff,
            absRanking = abs.ranking
          )
        } else if (method == "ssGSEA") {
          param <- GSVA::ssgseaParam(
            exprData = expr_mat,
            geneSets = gene_sets_filtered,
            minSize = min_size,
            maxSize = max_size,
            alpha = tau,
            normalize = ssgsea.norm
          )
        } else if (method == "zscore") {
          param <- GSVA::zscoreParam(
            exprData = expr_mat,
            geneSets = gene_sets_filtered,
            minSize = min_size,
            maxSize = max_size
          )
        } else {
          param <- GSVA::plageParam(
            exprData = expr_mat,
            geneSets = gene_sets_filtered,
            minSize = min_size,
            maxSize = max_size
          )
        }
        gs_scores <- if (is.null(dots[["BPPARAM"]])) {
          GSVA::gsva(param = param, verbose = verbose)
        } else {
          GSVA::gsva(
            param = param,
            verbose = verbose,
            BPPARAM = dots[["BPPARAM"]]
          )
        }
        if (inherits(gs_scores, "SummarizedExperiment")) {
          gs_scores <- SummarizedExperiment::assay(gs_scores)
        }
        if (!is.matrix(gs_scores)) {
          gs_scores <- as.matrix(gs_scores)
        }
        if (identical(method, "PLAGE")) {
          gs_scores <- orient_plage_scores(
            scores = gs_scores,
            expr = expr_mat,
            gene_sets = gene_sets_filtered
          )
        }
        filtered <- names(features)[
          !names(features) %in% rownames(gs_scores)
        ]
        gs_scores <- Matrix::t(as_matrix(gs_scores))
      }
      if (length(filtered) > 0) {
        log_message(
          "The following features were filtered when scoring: {.val {filtered}}",
          message_type = "warning",
          verbose = verbose
        )
      }
      features_keep <- features[!names(features) %in% filtered]
      features_nm <- names(features_keep)
      scores <- as.data.frame(
        as_matrix(gs_scores)
      )[, names(features_keep), drop = FALSE]
    } else if (method == "VISION") {
      expr_sp <- expr_data[, cells_sp, drop = FALSE]
      vision_scores <- run_vision_scores(
        expr_counts = expr_sp,
        gene_sets = features,
        scale_by_library = identical(layer, "counts")
      )
      filtered <- names(features)[
        !names(features) %in% colnames(vision_scores)
      ]
      if (length(filtered) > 0) {
        log_message(
          "The following features were filtered when scoring: {.val {filtered}}",
          message_type = "warning",
          verbose = verbose
        )
      }
      features_keep <- features[!names(features) %in% filtered]
      features_nm <- names(features_keep)
      scores <- as.data.frame(
        as_matrix(vision_scores)
      )[, names(features_keep), drop = FALSE]
    }
    colnames(scores) <- unname(score_cols[features_nm])
    scores_list[[i]] <- scores
  }
  features_used <- Reduce(intersect, lapply(scores_list, colnames))
  features_nm_used <- stats::setNames(labels, unname(score_cols))[features_used]
  scores_mat <- if (
    length(scores_list) == 1L &&
      identical(rownames(scores_list[[1L]]), colnames(srt)) &&
      !anyDuplicated(rownames(scores_list[[1L]])) &&
      !anyDuplicated(colnames(scores_list[[1L]]))
  ) {
    scores_list[[1L]]
  } else {
    do.call(
      rbind,
      lapply(
        scores_list,
        function(x) {
          x[intersect(rownames(x), colnames(srt)), features_used, drop = FALSE]
        }
      )
    )
  }

  if (isTRUE(new_assay)) {
    srt[[name]] <- Seurat::AddMetaData(
      object = Seurat::CreateAssayObject(
        counts = Matrix::t(
          as_matrix(
            scores_mat[colnames(srt), , drop = FALSE]
          )
        )
      ),
      metadata = data.frame(
        termnames = features_nm_used[colnames(scores_mat)]
      )
    )
  }
  if (isTRUE(store_metadata)) {
    srt <- SeuratObject::AddMetaData(
      object = srt,
      metadata = scores_mat
    )
  }

  feature_labels <- features_nm_used[colnames(scores_mat)]
  feature_labels[is.na(feature_labels)] <- colnames(scores_mat)[is.na(
    feature_labels
  )]
  display_labels <- make.unique(as.character(unname(feature_labels)))
  class_col <- NULL
  if (isTRUE(classification)) {
    best_score <- rep.int(-Inf, nrow(scores_mat))
    best_feature <- rep.int(NA_integer_, nrow(scores_mat))
    for (j in seq_along(scores_mat)) {
      score <- scores_mat[[j]]
      higher <- which(score >= 0 & score > best_score)
      best_feature[which(score == best_score)] <- NA_integer_
      best_feature[higher] <- j
      best_score[higher] <- score[higher]
    }
    classification_labels <- if (length(split_cells) > 1L) {
      colnames(scores_mat)
    } else {
      display_labels
    }
    assignments <- if (all(is.na(best_feature))) {
      rep.int(NA, length(best_feature))
    } else {
      classification_labels[best_feature]
    }
    names(assignments) <- rownames(scores_mat)
    class_col <- gene_set_scoring_make_classification_colname(
      prefix = name,
      fallback = method
    )
    srt[[class_col]] <- assignments[rownames(scores_mat)]
  }

  record <- list(
    method = method,
    features = stats::setNames(colnames(scores_mat), display_labels),
    assay_features = if (isTRUE(new_assay)) {
      stats::setNames(rownames(srt[[name]]), display_labels)
    } else {
      NULL
    },
    metadata = isTRUE(store_metadata),
    assay = if (isTRUE(new_assay)) name else NULL,
    classification = class_col,
    name = name
  )
  provenance <- srt@misc[["CellScoring"]]
  if (!is.list(provenance) || !is.list(provenance$records)) {
    provenance <- list(records = list())
  }
  provenance$records[[length(provenance$records) + 1L]] <- record
  srt@misc[["CellScoring"]] <- provenance

  log_message(
    "Cell scoring completed",
    message_type = "success",
    verbose = verbose
  )

  return(srt)
}

AddModuleScore2 <- function(
  object,
  features,
  assay = NULL,
  layer = "data",
  pool = NULL,
  nbin = 24,
  ctrl = 100,
  name = "Cluster",
  seed = 11,
  search = FALSE,
  cores = 1,
  verbose = TRUE,
  sampling = c("legacy", "seurat"),
  ...
) {
  sampling <- match.arg(sampling)
  if (!is.null(seed)) {
    set.seed(seed = seed)
  }
  assay_raw <- SeuratObject::DefaultAssay(object = object)
  assay <- assay %||% assay_raw
  SeuratObject::DefaultAssay(object = object) <- assay
  expr_data <- GetAssayData5(
    object = object,
    layer = layer
  )
  features_raw <- features

  features <- lapply(
    X = features,
    FUN = function(x) {
      features_missing <- setdiff(x, y = rownames(object))
      if (length(features_missing) > 0) {
        log_message(
          "The following features were not found in the object: {.val {features_missing}}",
          ifelse(
            test = search,
            yes = ", attempting to find updated synonyms",
            no = ", not searching for symbol synonyms"
          ),
          message_type = "warning"
        )
        if (search) {
          tryCatch(
            expr = {
              features_updated <- Seurat::UpdateSymbolList(
                symbols = features_missing,
                ...
              )
              names(features_updated) <- features_missing
              for (miss in names(features_updated)) {
                index <- which(x == miss)
                x[index] <- features_updated[miss]
              }
            },
            error = function(...) {
              log_message(
                "Could not reach HGNC's gene names database",
                message_type = "warning"
              )
            }
          )
          features_missing <- setdiff(x, y = rownames(object))
          if (length(features_missing) > 0) {
            log_message(
              "The following features were not found in the object: {.val {features_missing}}",
              message_type = "warning"
            )
          }
        }
      }
      intersect(x, y = rownames(object))
    }
  )

  cluster_length <- length(features)
  if (!all(check_length(values = features))) {
    log_message(
      "Could not find enough features in the object from the following feature lists: {.val {names(which(!check_length(values = features)))}}\n",
      "Attempting to match case...",
      message_type = "warning"
    )
    features <- lapply(
      X = features_raw,
      FUN = Seurat::CaseMatch,
      match = rownames(object)
    )
  }
  if (!all(check_length(values = features))) {
    log_message(
      "The following feature lists do not have enough features present in the object: {.val {names(which(!check_length(values = features)))}}",
      message_type = "error"
    )
  }
  pool <- pool %||% rownames(object)
  data_avg <- disk_row_means(
    expr_data[pool, , drop = FALSE]
  )
  data_avg <- data_avg[order(data_avg)]
  data_cut <- ggplot2::cut_number(
    data_avg + stats::rnorm(n = length(data_avg)) / 1e+30,
    n = nbin,
    labels = FALSE,
    right = FALSE
  )
  names(data_cut) <- names(data_avg)
  sample_controls <- if (identical(sampling, "seurat")) {
    module_score_seurat_control_sampler(data_cut)
  } else {
    module_score_control_sampler(data_cut)
  }
  if (cluster_length > 1L && inherits(expr_data, "dgCMatrix")) {
    expr_data <- methods::as(expr_data, "RsparseMatrix")
  }

  if (is_disk_matrix(expr_data)) {
    controls <- parallelize_fun(
      seq_len(cluster_length),
      function(i) sample_controls(features[[i]], ctrl),
      cores = cores,
      verbose = verbose
    )
    used <- unique(unlist(c(features, controls), use.names = FALSE))
    selected <- expr_data[used, , drop = FALSE]
    features_scores_use <- do.call(
      cbind,
      lapply(disk_column_chunks(selected), function(cells) {
        block <- disk_ensure_dgc(selected, cells = cells)
        if (cluster_length > 1L) {
          block <- methods::as(block, "RsparseMatrix")
        }
        do.call(
          rbind,
          lapply(seq_len(cluster_length), function(i) {
            Matrix::colMeans(block[features[[i]], , drop = FALSE]) -
              Matrix::colMeans(block[controls[[i]], , drop = FALSE])
          })
        )
      })
    )
  } else {
    scores <- parallelize_fun(
      seq_len(cluster_length),
      function(i) {
        features_use <- features[[i]]
        ctrl_use <- sample_controls(features_use, ctrl)
        ctrl_scores_i <- Matrix::colMeans(
          expr_data[ctrl_use, , drop = FALSE]
        )
        features_scores_i <- Matrix::colMeans(
          expr_data[features_use, , drop = FALSE]
        )
        list(ctrl_scores_i, features_scores_i)
      },
      cores = cores,
      verbose = verbose
    )
    ctrl_scores <- do.call(rbind, lapply(scores, `[[`, 1))
    features_scores <- do.call(rbind, lapply(scores, `[[`, 2))

    features_scores_use <- features_scores - ctrl_scores
  }
  if (name == "") {
    rownames(features_scores_use) <- paste0("X", seq_len(cluster_length))
  } else {
    rownames(features_scores_use) <- paste0(name, seq_len(cluster_length))
  }
  features_scores_use <- as.data.frame(t(features_scores_use))
  rownames(features_scores_use) <- colnames(object)
  object[[colnames(features_scores_use)]] <- features_scores_use
  SeuratObject::CheckGC()
  SeuratObject::DefaultAssay(object = object) <- assay_raw

  return(object)
}

check_length <- function(
  values,
  cutoff = 0
) {
  vapply(
    X = values,
    FUN = function(x) {
      length(x) > cutoff
    },
    FUN.VALUE = logical(1)
  )
}
