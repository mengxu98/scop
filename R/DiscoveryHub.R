#' @title List supported analysis, benchmarking, and visualization methods
#'
#' @md
#' @description
#' List available analysis methods across analysis hubs, multi-task
#' benchmarking (`RunBenchmark()`), and visualization hubs. Returns a tidy
#' table mapping each method to its domain task, analysis hub, standalone
#' runner, benchmark eligibility, visualization hub, and native result type.
#' This query neither runs methods nor installs dependencies. Use
#' `analysis_hub` when a method has no separately exported `runner`.
#' Controls for a benchmark are identified by `RunBenchmark`.
#'
#' @param task Optional character vector of domain task names to filter by
#'   (for example `"spatial_domain"`, `"integration"`, `"annotation"`,
#'   `"deconvolution"`, `"grn"`, `"ccc"`, `"cnv"`, `"metabolism"`,
#'   `"atac"`, `"multiome"`, `"estimate"`, or `"gwas"`). `NULL` returns all supported methods.
#' @param benchmark_only Logical. If `TRUE`, return only methods supported by
#'   [RunBenchmark()].
#'
#' @return A `data.frame` with columns `task`, `method`, `analysis_hub`,
#'   `runner`, `benchmark`, `benchmark_constraints`, `plot_hub`, and
#'   `result_type`.
#' @seealso [ListResults()], [GetResult()], [RunBenchmark()], [BenchmarkPlot()]
#' @export
#' @examples
#' ListMethods("ccc")
#' ListMethods(benchmark_only = TRUE)
ListMethods <- function(task = NULL, benchmark_only = FALSE) {
  validate_scalar_flag(benchmark_only, "benchmark_only")
  choices <- function(fun, arg = "method") {
    as.character(eval(formals(fun)[[arg]], envir = baseenv()))
  }
  show_methods <- function(
    task,
    method,
    analysis_hub,
    plot_hub,
    result_type,
    benchmark = TRUE,
    benchmark_constraints = "",
    runner = paste0("Run", method)
  ) {
    n <- length(method)
    list(
      task = rep_len(task, n),
      method = method,
      analysis_hub = rep_len(analysis_hub, n),
      runner = rep_len(runner, n),
      benchmark = rep_len(benchmark, n),
      benchmark_constraints = rep_len(benchmark_constraints, n),
      plot_hub = rep_len(plot_hub, n),
      result_type = rep_len(result_type, n)
    )
  }
  integration <- choices(RunIntegration, "integration_methods")
  graph <- integration %in% c("BBKNN", "Conos")
  multi <- integration %in% c("WNN", "MultiMAP", "GLUE")
  chromatin <- integration %in% c("PeakVI", "PoissonVI")
  spatial <- choices(RunSpatialDeconvolution)
  topic <- spatial == "STdeconvolve"
  grn <- vapply(
    grn_supported_methods(),
    grn_display_method,
    character(1),
    USE.NAMES = FALSE
  )
  multi_grn <- grn %in% c("Pando", "LINGER", "SCENIC+")
  ccc <- ccc_supported_methods()
  interaction <- ccc %in% c("SpatialCellChat", "SpatialDM", "SpaTalk")
  ccc_type <- ifelse(
    interaction,
    "spatial_interaction",
    ifelse(
      ccc == "COMMOT",
      "spatial_transport",
      ifelse(
        ccc == "MDIC3",
        "cell_pair_association",
        ifelse(
          ccc %in% c("Nichenetr", "MultiNichenetr"),
          "ligand_target",
          "interaction"
        )
      )
    )
  )
  cnv <- choices(RunCNV)
  groups <- list(
    show_methods(
      "spatial_domain",
      choices(RunSpatialDomain),
      "RunSpatialDomain",
      "SpatialSpotPlot",
      "spatial_domain"
    ),
    show_methods(
      "integration",
      integration,
      "RunIntegration",
      "CellDimPlot",
      ifelse(
        graph,
        "graph",
        ifelse(
          chromatin,
          "chromatin_embedding",
          ifelse(multi, "multimodal_embedding", "embedding")
        )
      ),
      benchmark_constraints = ifelse(
        graph,
        "Graph-native metrics only",
        ifelse(
          chromatin,
          "Requires ChromatinAssay input",
          ifelse(multi, "Requires multi-modal assay input", "")
        )
      ),
      runner = ifelse(
        chromatin,
        "scVI_integrate",
        paste0(integration, "_integrate")
      )
    ),
    show_methods(
      "annotation",
      choices(RunCellAnnotation),
      "RunCellAnnotation",
      "CellDimPlot",
      "cell_label"
    ),
    show_methods(
      "deconvolution",
      spatial,
      "RunSpatialDeconvolution",
      "SpatialDeconvolutionPlot",
      ifelse(topic, "spatial_topic", "spatial_proportion"),
      !topic,
      ifelse(
        topic,
        "Reference-free topic model without supervised cell-type labels",
        ""
      )
    ),
    show_methods(
      "deconvolution",
      choices(RunDeconvolution.SummarizedExperiment),
      "RunDeconvolution",
      "DeconvolutionPlot",
      "bulk_proportion"
    ),
    show_methods(
      "grn",
      grn,
      "RunGRN",
      "GRNPlot",
      ifelse(
        grn == "SCENIC+",
        "multiome_regulon",
        ifelse(
          multi_grn,
          "multiome_network",
          ifelse(grn == "SCENIC", "regulon", "network")
        )
      ),
      benchmark_constraints = ifelse(
        multi_grn,
        "Requires multiome (RNA + ATAC) input",
        ifelse(
          grn %in% c("PPCOR", "PIDC", "scSGL"),
          "Undirected network; prefer directed = FALSE",
          ""
        )
      ),
      runner = paste0(
        "Run",
        ifelse(
          grn == "SCENIC+",
          "SCENICPlus",
          ifelse(grn == "LINGER", "Linger", grn)
        )
      )
    ),
    show_methods(
      "grn",
      c("Dorothea", "CellOracle", "scTenifoldKnk", "scTenifoldNet"),
      NA_character_,
      "GRNPlot",
      c("tf_activity", "perturbation", "perturbation", "differential_network"),
      FALSE,
      "Does not infer a single de novo regulatory network"
    ),
    show_methods(
      "ccc",
      sub("Nichenetr$", "NicheNet", ccc),
      "RunCCC",
      "CCCPlot",
      ccc_type,
      ccc != "SpatialDM",
      ifelse(
        ccc == "SpatialDM",
        "No unified interaction edge table",
        ifelse(
          interaction | ccc == "COMMOT",
          "Requires spatial coordinates",
          ifelse(
            ccc_type == "ligand_target",
            "Requires a receiver and experimental design",
            ifelse(
              ccc == "MDIC3",
              "Requires a regulatory network or GRN method",
              ""
            )
          )
        )
      ),
      runner = paste0("Run", ccc)
    ),
    show_methods(
      "ccc",
      c("MistyR", "StatialKontextual"),
      NA_character_,
      "CCCPlot",
      c("spatial_view", "spatial_context"),
      FALSE,
      "No unified interaction edge table"
    ),
    show_methods(
      "cnv",
      cnv,
      "RunCNV",
      "CNVPlot",
      ifelse(cnv == "numbat", "cnv_posterior", "cnv_matrix"),
      TRUE,
      runner = "RunCNV"
    ),
    show_methods(
      "metabolism",
      choices(RunMetabolism),
      "RunMetabolism",
      "MetabolismPlot",
      "pathway_score",
      TRUE,
      "Pathway activity",
      runner = "RunMetabolism"
    ),
    show_methods(
      "metabolism",
      "scFEA",
      "RunscFEA",
      "MetabolismPlot",
      "metabolic_flux",
      TRUE,
      "Flux or metabolite balance"
    ),
    show_methods(
      "atac",
      c(
        "MACS2",
        "Recount",
        "StreamingLSI",
        "LSI",
        "GeneActivity",
        "edgeR",
        "MotifEnrichment",
        "Footprint",
        "Cicero"
      ),
      c(
        "CallATACPeaks",
        "RecountATAC",
        "RunLSI",
        "Signac::RunSVD",
        "RunGeneActivity",
        "RunDEtest",
        "RunMotifEnrichment",
        "RunATACFootprint",
        "RunATACCoaccessibility"
      ),
      c(
        NA,
        NA,
        "CellDimPlot",
        "CellDimPlot",
        "FeatureDimPlot",
        "VolcanoPlot",
        "ATACMotifPlot",
        "ATACFootprintPlot",
        NA
      ),
      c(
        "peak_calling",
        "quantification",
        "reduction",
        "reduction",
        "gene_activity",
        "dar",
        "motif",
        "footprint",
        "coaccessibility"
      ),
      TRUE,
      c(
        "Fragments and MACS2",
        "Fragments and common ranges",
        "Peak counts",
        "Peak counts",
        "Fragments and annotation",
        "Biological samples and a contrast",
        "Motif incidence and foreground",
        "Fragments and sequence",
        "Coordinates and genome lengths"
      ),
      runner = c(
        "CallATACPeaks",
        "RecountATAC",
        "RunLSI",
        NA,
        "RunGeneActivity",
        "RunDEtest",
        "RunMotifEnrichment",
        "RunATACFootprint",
        "RunATACCoaccessibility"
      )
    ),
    show_methods(
      "multiome",
      c("WNN", "MultiMAP", "GLUE", "RNAOnly", "ATACOnly"),
      c(rep("RunIntegration", 3L), rep("RunBenchmark", 2L)),
      "BenchmarkPlot",
      "joint_embedding",
      TRUE,
      "Paired measured RNA and ATAC",
      runner = c(
        "WNN_integrate",
        "MultiMAP_integrate",
        "GLUE_integrate",
        "RunBenchmark",
        "RunLSI"
      )
    ),
    show_methods(
      "multiome",
      c("Cosine", "Pearson", "Euclidean", "KNN", "Mean"),
      "RunBenchmark",
      "BenchmarkPlot",
      c(rep("matching", 3L), rep("prediction", 2L)),
      TRUE,
      c(
        rep("Blinded identities and a fixed peak-gene map", 3L),
        rep("Disjoint training and held-out cells", 2L)
      ),
      runner = "RunBenchmark"
    ),
    show_methods(
      "multiome",
      "LinkPeaks",
      "RunLinkPeaks",
      "BenchmarkPlot",
      "peak_gene",
      TRUE,
      "Paired assays, sequence statistics and a fixed candidate space"
    ),
    show_methods(
      "multiome",
      grn[multi_grn],
      "RunGRN",
      "GRNPlot",
      "regulatory_network",
      TRUE,
      "Paired assays, a specified regulatory layer and a fixed candidate space",
      runner = "RunGRN"
    ),
    show_methods(
      c(
        "annotation",
        "spatial_domain",
        "deconvolution",
        "deconvolution",
        "grn",
        "ccc",
        "cnv",
        "atac"
      ),
      c(
        "Majority",
        "KMeans",
        "Mean",
        "NNLS",
        "Correlation",
        "ExpressionSupport",
        "ReferenceState",
        "PeakSupport"
      ),
      "RunBenchmark",
      "BenchmarkPlot",
      c(
        "cell_label",
        "spatial_domain",
        "proportion",
        "proportion",
        "network",
        "interaction",
        "cnv_state",
        "peak_calling"
      ),
      TRUE,
      c(
        "Annotated training cells",
        "Expression only",
        "Reference cell frequencies",
        "Independent signatures",
        "Undirected Pearson correlations",
        "Prespecified ligand-receptor pairs",
        "Fixed diploid state",
        "Measured candidate intervals"
      ),
      runner = "RunBenchmark"
    ),
    show_methods(
      "estimate",
      "ESTIMATE",
      "RunESTIMATE",
      "EstimatePlot",
      "tme_score",
      FALSE
    ),
    show_methods(
      "gwas",
      "scPagwas",
      "RunscPagwas",
      "scPagwasPlot",
      "trait_score",
      FALSE
    )
  )
  tbl <- as.data.frame(
    do.call(Map, c(list(f = c), groups)),
    stringsAsFactors = FALSE
  )
  tbl$runner[!tbl$runner %in% getNamespaceExports("scop")] <- NA_character_
  if (!is.null(task)) {
    if (!is.character(task) || length(task) == 0L || anyNA(task)) {
      log_message(
        "{.arg task} must be a non-empty character vector",
        message_type = "error"
      )
    }
    norm_task <- vapply(
      task,
      function(tk) {
        key <- tolower(gsub("[^A-Za-z0-9]", "", tk))
        switch(
          key,
          spatial = "spatial_domain",
          spatialdomain = "spatial_domain",
          integration = "integration",
          annotation = "annotation",
          cellannotation = "annotation",
          deconvolution = "deconvolution",
          spatialdeconvolution = "spatial_deconvolution",
          bulkdeconvolution = "bulk_deconvolution",
          grn = "grn",
          ccc = "ccc",
          cnv = "cnv",
          metabolism = "metabolism",
          estimate = "estimate",
          gwas = "gwas",
          tolower(trimws(tk))
        )
      },
      character(1),
      USE.NAMES = FALSE
    )
    unknown <- setdiff(
      norm_task,
      c(unique(tbl$task), "spatial_deconvolution", "bulk_deconvolution")
    )
    if (length(unknown) > 0L) {
      log_message(
        "Unknown {.arg task}: {.val {unknown}}. Available tasks are {.val {unique(tbl$task)}}",
        message_type = "error"
      )
    }
    keep <- tbl$task %in% norm_task
    if ("spatial_deconvolution" %in% norm_task) {
      keep <- keep | tbl$analysis_hub %in% "RunSpatialDeconvolution"
    }
    if ("bulk_deconvolution" %in% norm_task) {
      keep <- keep | tbl$analysis_hub %in% "RunDeconvolution"
    }
    if (any(norm_task %in% c("spatial_deconvolution", "bulk_deconvolution"))) {
      keep <- keep |
        (tbl$task == "deconvolution" & tbl$result_type == "proportion")
    }
    tbl <- tbl[keep, , drop = FALSE]
  }
  if (isTRUE(benchmark_only)) {
    tbl <- tbl[tbl$benchmark %in% TRUE, , drop = FALSE]
  }
  rownames(tbl) <- NULL
  tbl
}

#' @title Inspect stored analysis and benchmark results on an object
#'
#' @md
#' @description
#' Discover analysis outputs, standardized benchmarks, and specialized tool
#' results stored in a `Seurat` or `SummarizedExperiment` object without needing
#' to remember internal `@tools` or `metadata` keys.
#'
#' @param object A `Seurat` or `SummarizedExperiment` object, an individual
#'   benchmark result, a collection or a tuning record.
#' @param task Optional character vector of tasks to filter by.
#' @param tool_name Optional exact storage key. An explicit key also includes
#'   native outputs otherwise represented by a standardized result.
#'
#' @return A `data.frame` with columns `task`, `method`, `storage`, `key`,
#'   `class`, `plot_hub`, `recommended_plot_types`, `assay`, `valid`, and `problem`.
#' @seealso [GetResult()], [ListMethods()]
#' @export
#' @examples
#' \dontrun{
#' ListResults(srt)
#' }
ListResults <- function(object, task = NULL, tool_name = NULL) {
  if (!is.null(tool_name)) {
    validate_scalar_string(tool_name, "tool_name")
  }
  if (!is.null(task)) {
    if (
      !is.character(task) ||
        !length(task) ||
        anyNA(task) ||
        any(!nzchar(trimws(task)))
    ) {
      stop("task must contain non-empty task names.", call. = FALSE)
    }
    task <- unique(vapply(
      task,
      benchmark_normalize_task,
      character(1),
      USE.NAMES = FALSE
    ))
  }
  rows <- list()
  add_row <- function(
    tk,
    method,
    storage,
    key,
    cls,
    plot_hub,
    rec_types,
    assay = NA_character_,
    problem = ""
  ) {
    if (!is.null(task) && !tk %in% task) {
      return(invisible(NULL))
    }
    if (!is.null(tool_name) && !identical(key, tool_name)) {
      return(invisible(NULL))
    }
    if (is.null(method)) {
      method <- key
    }
    rows[[length(rows) + 1L]] <<- data.frame(
      task = tk,
      method = method,
      storage = storage,
      key = key,
      class = cls,
      plot_hub = plot_hub,
      recommended_plot_types = rec_types,
      assay = assay,
      valid = !nzchar(problem),
      problem = problem,
      stringsAsFactors = FALSE
    )
  }

  storage_name <- if (inherits(object, "Seurat")) {
    "tools"
  } else if (methods::is(object, "SummarizedExperiment")) {
    "metadata"
  } else {
    "object"
  }
  tools <- result_tools(object)
  shadowed <- unlist(
    lapply(tools, function(x) {
      if (is.list(x) && is.list(x[["outputs"]])) x[["outputs"]][["native_tool"]]
    }),
    use.names = FALSE
  )
  for (nm in names(tools)) {
    entry <- tools[[nm]]
    cls <- paste(class(entry), collapse = "/")
    if (inherits(entry, c("benchmark_collection", "benchmark_tuning"))) {
      tuning <- inherits(entry, "benchmark_tuning")
      problem <- tryCatch(
        {
          if (tuning) {
            benchmark_validate_tuning(entry)
          } else {
            benchmark_checked_collection(entry)
          }
          ""
        },
        error = conditionMessage
      )
      add_row(
        "benchmark",
        entry$task,
        storage_name,
        nm,
        cls,
        "BenchmarkPlot",
        if (tuning) "search, stability, test" else "rank, heatmap, forest",
        problem = problem
      )
      next
    }
    if (benchmark_is_result(entry)) {
      b_task <- if (benchmark_is_legacy_integration_bundle(entry)) {
        "integration"
      } else {
        benchmark_infer_task(entry)
      }
      add_row(
        tk = "benchmark",
        method = b_task,
        problem = tryCatch(
          {
            benchmark_get_result(entry)
            ""
          },
          error = conditionMessage
        ),
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "BenchmarkPlot",
        rec_types = paste(
          benchmark_allowed_plot_types(b_task),
          collapse = ", "
        )
      )
      next
    }
    if (inherits(entry, "GRNResult")) {
      if (
        "multiome" %in%
          task &&
          !is.null(entry$method) &&
          grn_normalize_method_key(entry$method) %in%
            c("pando", "scenicplus", "linger")
      ) {
        add_row(
          "multiome",
          grn_display_method(entry$method),
          storage_name,
          nm,
          cls,
          "GRNPlot",
          "network, layered, overlap, genomic",
          problem = grn_result_problem(entry)
        )
      }
      add_row(
        tk = "grn",
        method = entry$method %||% nm,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "GRNPlot",
        problem = grn_result_problem(entry),
        rec_types = "network, layered, overlap, genomic"
      )
      next
    }
    if (!is.list(entry) && !isS4(entry)) {
      next
    }
    info <- if (is.list(entry)) entry else list()
    declared <- info[["task"]]
    params <- info[["parameters"]]
    index <- info[["result_index"]]
    method <- info[["method"]] %||% if (is.list(params)) params[["method"]]
    if (
      !is.character(method) ||
        length(method) != 1L ||
        is.na(method) ||
        !nzchar(method)
    ) {
      method <- NULL
    }
    long <- info[["long_table"]]
    edges <- is.data.frame(long) &&
      all(c("sender", "receiver") %in% names(long))
    composition <- any(vapply(
      info[intersect(c("weights", "theta", "proportions"), names(info))],
      function(x) length(dim(x)) == 2L,
      logical(1)
    ))
    if (is.null(declared)) {
      if (
        identical(
          info[["result_type"]],
          "spatial_ligand_receptor_association"
        ) &&
          identical(method, "SpatialDM")
      ) {
        declared <- "ccc"
      }
      if (edges) {
        declared <- "ccc"
      } else if (composition && is.list(params)) {
        declared <- "deconvolution"
      }
    }
    legacy <- is.null(declared)
    if (
      identical(declared, "annotation") ||
        (legacy &&
          ("native_label_col" %in%
            names(info) ||
            identical(nm, "CellAnnotation")))
    ) {
      if (
        is.null(tool_name) &&
          nm %in% shadowed &&
          !identical(info$provenance$producer, "RunCellAnnotation")
      ) {
        next
      }
      add_row(
        "annotation",
        method %||% "CellAnnotation",
        storage_name,
        nm,
        cls,
        "CellDimPlot",
        "dim, tree",
        problem = result_reference_problem(object, info, "annotation")
      )
      next
    }
    if (
      is.character(declared) &&
        length(declared) == 1L &&
        declared %in% c("integration", "multiome") &&
        is.list(info[["outputs"]])
    ) {
      add_row(
        declared,
        method,
        storage_name,
        nm,
        cls,
        "CellDimPlot",
        "dim, composition",
        problem = result_reference_problem(object, info, declared)
      )
      next
    }
    if (
      identical(declared, "cnv") ||
        (legacy &&
          is.list(info[["methods"]]) &&
          !is.null(info[["active_method"]]) &&
          tolower(info[["active_method"]]) %in%
            c("copykat", "fastcnv", "infercnv", "scevan", "numbat"))
    ) {
      for (m in names(info[["methods"]])) {
        add_row(
          "cnv",
          m,
          storage_name,
          nm,
          cls,
          "CNVPlot",
          "heatmap, chromosome, score"
        )
      }
      next
    }
    if (
      identical(declared, "spatial_domain") ||
        (legacy &&
          ((is.list(index) &&
            (index[["method"]] %||% "") %in%
              c("SmoothClust", "BANKSY", "BayesSpace")) ||
            nm %in% c("BayesSpace", "BANKSY", "SmoothClust")))
    ) {
      m <- if (is.list(index)) index[["method"]]
      add_row(
        "spatial_domain",
        m %||% method %||% nm,
        storage_name,
        nm,
        cls,
        "SpatialSpotPlot",
        "domain, boundary",
        problem = result_reference_problem(object, info, "spatial_domain")
      )
      next
    }
    if (
      identical(info[["feature_type"]], "peak") &&
        length(info[["edgeR_models"]])
    ) {
      add_row("atac", "edgeR", storage_name, nm, cls, "VolcanoPlot", "dar")
      next
    }
    if (
      identical(nm, "scFEA") &&
        (!is.null(info[["flux"]]) || !is.null(info[["balance"]]))
    ) {
      add_row(
        "metabolism",
        "scFEA",
        storage_name,
        nm,
        cls,
        "MetabolismPlot",
        "heatmap, volcano, balance"
      )
      next
    }
    if (
      identical(declared, "metabolism") || (legacy && grepl("^Metabolism_", nm))
    ) {
      add_row(
        "metabolism",
        method %||% sub("^Metabolism_", "", nm),
        storage_name,
        nm,
        cls,
        "MetabolismPlot",
        "heatmap, dot, violin"
      )
      next
    }
    if (
      (legacy && identical(nm, "Deconvolution")) ||
        (identical(declared, "deconvolution") &&
          !is.null(info[["active_method"]]))
    ) {
      m <- sub("^deconv_", "", info[["active_method"]] %||% "BulkDeconvolution")
      add_row(
        "deconvolution",
        m,
        storage_name,
        nm,
        cls,
        "DeconvolutionPlot",
        "bar, heatmap",
        problem = deconvolution_result_problem(object, info, bulk = TRUE)
      )
      next
    }
    if (
      legacy &&
        nm %in%
          c(
            "SCENIC",
            "SCENICPlus",
            "Dorothea",
            "CellOracle",
            "scTenifoldKnk",
            "scTenifoldNet"
          )
    ) {
      rec <- switch(
        nm,
        SCENIC = "rss_rank, rss_heatmap, network_graph",
        SCENICPlus = "heatmap_dotplot, rss_rank, egrn",
        Dorothea = "bar, lollipop, volcano, targets",
        CellOracle = "quiver, flow, effect, network",
        scTenifoldKnk = "qq, effect, network, manifold",
        scTenifoldNet = "qq, effect, network, manifold"
      )
      add_row(
        tk = "grn",
        method = nm,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "GRNPlot",
        rec_types = rec
      )
      next
    }
    if (
      identical(declared, "ccc") ||
        (legacy &&
          nm %in%
            c(
              "CCC",
              "CellChat",
              "CellphoneDB",
              "LIANA",
              "NicheNet",
              "Nichenetr",
              "MultiNicheNet",
              "MultiNichenetr",
              "MDIC3",
              "SpatialCellChat",
              "SpatialDM",
              "COMMOT",
              "SpaTalk",
              "MistyR",
              "StatialKontextual"
            ))
    ) {
      rec <- switch(
        nm,
        COMMOT = "network, matrix, direction",
        MistyR = "improvements, contributions",
        SpaTalk = "network, bubble, pathway, tf",
        SpatialCellChat = "spatial_network, lr_spatial, pathway",
        SpatialDM = "global, weights, local",
        StatialKontextual = "auto",
        "heatmap, dot, circle, chord, bipartite, pathway_summary"
      )
      method_lbl <- if (
        is.list(entry) &&
          is.character(method) &&
          length(method) == 1L &&
          !is.na(method) &&
          nzchar(method)
      ) {
        method
      } else {
        nm
      }
      add_row(
        tk = "ccc",
        method = method_lbl,
        problem = ccc_stored_problem(tools, nm, method_lbl),
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "CCCPlot",
        rec_types = rec
      )
      next
    }
    if (
      identical(declared, "deconvolution") ||
        (legacy &&
          nm %in%
            c(
              "RCTD",
              "CARD",
              "SPOTlight",
              "Cell2location",
              "STdeconvolve",
              "CytoSPACE"
            ))
    ) {
      method_lbl <- if (
        is.list(entry) &&
          is.character(method) &&
          length(method) == 1L &&
          !is.na(method) &&
          nzchar(method)
      ) {
        method
      } else {
        nm
      }
      add_row(
        tk = "deconvolution",
        method = method_lbl,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "SpatialDeconvolutionPlot",
        problem = deconvolution_result_problem(object, info),
        rec_types = if (identical(method_lbl, "Cell2location")) {
          "point, abundance, dominant, pie"
        } else {
          "point, dominant, pie"
        }
      )
      next
    }
    if (!legacy) {
      next
    }
    if (grepl("^Enrichment_", nm)) {
      add_row(
        tk = "enrichment",
        method = nm,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "EnrichmentPlot",
        rec_types = "bar, dot, lollipop, mirror, scatter, effect"
      )
      next
    }
    if (grepl("^GSEA_", nm)) {
      add_row(
        tk = "gsea",
        method = nm,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "GSEAPlot",
        rec_types = "gsea, bar, network, enrichmap"
      )
      next
    }
    if (
      grepl("^CNV", nm, ignore.case = TRUE) ||
        nm %in% c("infercnv", "copykat", "numbat", "scevan", "fastcnv")
    ) {
      add_row(
        tk = "cnv",
        method = nm,
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "CNVPlot",
        rec_types = "heatmap"
      )
      next
    }
    if (identical(nm, "ESTIMATE")) {
      add_row(
        tk = "estimate",
        method = "ESTIMATE",
        storage = storage_name,
        key = nm,
        cls = cls,
        plot_hub = "EstimatePlot",
        rec_types = "violin, box, heatmap, cor"
      )
      next
    }
  }

  if (inherits(object, "Seurat")) {
    assays_avail <- SeuratObject::Assays(object)
    for (ak in assays_avail) {
      assay_obj <- object[[ak]]
      if ("assay" %in% task) {
        add_row(
          "assay",
          ak,
          "assays",
          ak,
          class(assay_obj)[[1L]],
          NA_character_,
          "",
          assay = ak
        )
      }
      misc <- SeuratObject::Misc(assay_obj)
      for (key in names(misc)) {
        receipt <- misc[[key]]
        if (!is.list(receipt)) {
          next
        }
        native <- switch(
          key,
          scop_gene_activity = "GeneActivity",
          scop_chromvar = "ChromVAR",
          scop_footprints = "Footprint",
          scop_link_peaks = "LinkPeaks",
          scop_atac_motifs = "Motifs",
          scop_peak_annotation = "PeakAnnotation",
          scop_atac_recount = "Recount",
          scop_peak_filter = "PeakFilter",
          scop_atac_input = "Peaks",
          scop_atac_doublets = "Doublets",
          scop_frip = "FRiP",
          if (
            all(
              c("connections", "aggregation", "peaks", "cells") %in%
                names(receipt)
            )
          ) {
            "Coaccessibility"
          }
        )
        if (is.null(native)) {
          next
        }
        tk <- if (native == "LinkPeaks") "multiome" else "atac"
        add_row(
          tk,
          native,
          "assay.misc",
          key,
          class(receipt)[[1L]],
          NA_character_,
          "",
          assay = ak,
          problem = assay_receipt_problem(object, ak, native, receipt)
        )
      }
    }
    if (is.null(task) || "atac" %in% task) {
      for (key in SeuratObject::Reductions(object)) {
        reduction <- object[[key]]
        ak <- SeuratObject::DefaultAssay(reduction)
        if (
          !length(ak) ||
            !ak %in% assays_avail ||
            !is_peak_assay(object, ak)
        ) {
          next
        }
        info <- SeuratObject::Misc(reduction)
        streaming <- isTRUE(
          info[["algorithm"]] %in%
            c(
              "randomized_block_krylov",
              "randomized_subspace_iteration",
              "adaptive_block_krylov"
            )
        )
        if (
          !streaming &&
            is.null(info[["scop_atac_representation"]]) &&
            !grepl("lsi$", key, ignore.case = TRUE)
        ) {
          next
        }
        method <- if (streaming) "StreamingLSI" else "LSI"
        add_row(
          "atac",
          method,
          "reductions",
          key,
          "DimReduc",
          "CellDimPlot",
          "dim",
          assay = ak,
          problem = if (
            !setequal(
              rownames(SeuratObject::Embeddings(reduction)),
              colnames(object[[ak]])
            )
          ) {
            "Unaligned reduction cells"
          } else {
            ""
          }
        )
      }
    }
    if ("reduction" %in% task) {
      for (key in SeuratObject::Reductions(object)) {
        add_row(
          "reduction",
          key,
          "reductions",
          key,
          class(object[[key]])[[1L]],
          "CellDimPlot",
          "dim"
        )
      }
    }
    if ("graph" %in% task) {
      for (key in SeuratObject::Graphs(object)) {
        add_row(
          "graph",
          key,
          "graphs",
          key,
          class(object@graphs[[key]])[[1L]],
          NA_character_,
          ""
        )
      }
    }
    paired <- SeuratObject::Misc(object, "scop_multiome_input")
    if (!is.null(paired)) {
      add_row(
        "multiome",
        "PairedInput",
        "misc",
        "scop_multiome_input",
        "list",
        NA_character_,
        "",
        assay = paired$peak_assay %||% NA_character_,
        problem = assay_receipt_problem(
          object,
          paired$peak_assay,
          "PairedInput",
          paired
        )
      )
    }
    if (
      is.null(object@tools[["scFEA"]]) &&
        any(c("scFEAflux", "scFEAbalance") %in% assays_avail)
    ) {
      add_row(
        tk = "metabolism",
        method = "scFEA",
        storage = "assays",
        key = paste(
          intersect(c("scFEAflux", "scFEAbalance"), assays_avail),
          collapse = ", "
        ),
        cls = "Assay",
        plot_hub = "MetabolismPlot",
        rec_types = "heatmap, volcano, balance"
      )
    }
    meta_cols <- colnames(object@meta.data)
    if (any(grepl("^scPagwas\\.", meta_cols))) {
      add_row(
        tk = "gwas",
        method = "scPagwas",
        storage = "meta.data",
        key = paste(
          grep("^scPagwas\\.", meta_cols, value = TRUE),
          collapse = ", "
        ),
        cls = "numeric",
        plot_hub = "scPagwasPlot",
        rec_types = "umap, tsne"
      )
    }
  }

  out <- if (length(rows) > 0L) {
    do.call(rbind, rows)
  } else {
    data.frame(
      task = character(),
      method = character(),
      storage = character(),
      key = character(),
      class = character(),
      plot_hub = character(),
      recommended_plot_types = character(),
      assay = character(),
      valid = logical(),
      problem = character(),
      stringsAsFactors = FALSE
    )
  }
  rownames(out) <- NULL
  out
}

#' @title Retrieve a stored analysis or benchmark result
#'
#' @md
#' @description
#' Unified accessor for stored results in a `Seurat` or `SummarizedExperiment`
#' object or a benchmark result, collection or tuning record. Uses domain accessors (
#' [GetGRN()], [GetCCCObject()], [GetSpatialResult()], [GetSpatialDMResult()])
#' or direct `@tools` / `metadata` lookup while preserving each result's native
#' structure.
#'
#' @param object A `Seurat` or `SummarizedExperiment` object, an individual
#'   benchmark result, a collection or a tuning record.
#' @param task Optional task category (`"benchmark"`, `"grn"`, `"ccc"`,
#'   `"spatial_domain"`, `"deconvolution"`, `"annotation"`, `"cnv"`,
#'   `"metabolism"`, `"estimate"`, `"enrichment"`, `"gsea"`).
#' @param method Optional method or benchmark task filter. For example, use
#'   `task = "benchmark", method = "integration"` to retrieve an integration comparison.
#' @param tool_name Optional exact storage key in `object@tools` or `metadata`.
#' @param assay Optional exact assay name for results in assay metadata.
#' @param ... Additional arguments forwarded to the domain accessor (for example
#'   `what = "edges"` for [GetGRN()]).
#'
#' @return The native stored result object (such as `benchmark_result`,
#'   `GRNResult`, CCC object/bundle, or tool result list).
#' @seealso [ListResults()], [ListMethods()],
#'   [GetGRN()], [GetCCCObject()], [GetSpatialResult()]
#' @export
#' @examples
#' \dontrun{
#' res <- GetResult(srt, task = "benchmark", method = "spatial_domain")
#' grn <- GetResult(srt, task = "grn")
#' }
GetResult <- function(
  object,
  task = NULL,
  method = NULL,
  tool_name = NULL,
  ...,
  assay = NULL
) {
  selected <- resolve_stored_result(object, task, method, tool_name, assay)
  key <- selected$key[[1L]]
  task <- selected$task[[1L]]
  storage <- selected$storage[[1L]]
  dots <- list(...)
  validate_method_arguments(dots)
  if (task == "benchmark") {
    if (length(dots)) {
      stop(
        "Unused benchmark result arguments: ",
        paste(names(dots), collapse = ", "),
        call. = FALSE
      )
    }
    entry <- result_tools(object)[[key]]
    if (inherits(entry, c("benchmark_collection", "benchmark_tuning"))) {
      return(entry)
    }
    return(benchmark_get_result(
      object,
      task = selected$method[[1L]],
      tool_name = key
    ))
  }
  if (storage == "assay.misc") {
    source <- object[[selected$assay[[1L]]]]
    receipt <- SeuratObject::Misc(source, key)
    what <- match.arg(dots[["what"]] %||% "result", c("result", "provenance"))
    if (length(setdiff(names(dots), "what"))) {
      stop("Only what is supported for assay results.", call. = FALSE)
    }
    if (what == "provenance") {
      return(receipt)
    }
    return(switch(
      selected$method[[1L]],
      GeneActivity = ,
      ChromVAR = ,
      Peaks = ,
      Recount = ,
      PeakFilter = source,
      LinkPeaks = methods::slot(source, "links"),
      Motifs = methods::slot(source, "motifs"),
      Footprint = methods::slot(source, "positionEnrichment")[names(receipt)],
      receipt
    ))
  }
  if (storage == "misc") {
    return(SeuratObject::Misc(object, key))
  }
  if (storage == "graphs") {
    return(object@graphs[[key]])
  }
  if (storage == "reductions") {
    return(object@reductions[[key]])
  }
  if (storage == "assays") {
    keys <- if (task == "assay") {
      key
    } else {
      trimws(strsplit(key, ",", fixed = TRUE)[[1L]])
    }
    if (length(keys) == 1L) {
      return(object[[keys]])
    }
    return(stats::setNames(lapply(keys, function(k) object[[k]]), keys))
  }
  if (storage == "meta.data") {
    keys <- trimws(strsplit(key, ",", fixed = TRUE)[[1L]])
    return(object@meta.data[, keys, drop = FALSE])
  }
  entry <- result_tools(object)[[key]]
  if (inherits(entry, "GRNResult")) {
    if (!"what" %in% names(dots)) {
      dots$what <- "result"
    }
    return(do.call(GetGRN, c(list(object = entry), dots)))
  }
  if (task == "ccc" && selected$method[[1L]] == "SpatialDM") {
    return(do.call(GetSpatialDMResult, c(list(object = entry), dots)))
  }
  if (task == "cnv" && is.list(entry) && is.list(entry[["methods"]])) {
    return(entry[["methods"]][[selected$method[[1L]]]])
  }
  if (length(dots)) {
    if (
      task %in%
        c("spatial_domain", "deconvolution") &&
        inherits(object, "Seurat")
    ) {
      return(do.call(
        GetSpatialResult,
        c(list(object = object, method = key), dots)
      ))
    }
    stop("This result has no additional extraction arguments.", call. = FALSE)
  }
  entry
}

result_tools <- function(object) {
  if (inherits(object, "Seurat")) {
    return(object@tools)
  }
  if (methods::is(object, "SummarizedExperiment")) {
    return(S4Vectors::metadata(object))
  }
  if (inherits(object, "GRNResult")) {
    key <- object[["tool_name"]] %||% paste0("GRN_", object[["method"]])
  } else if (inherits(object, c("benchmark_collection", "benchmark_tuning"))) {
    key <- if (inherits(object, "benchmark_collection")) {
      "BenchmarkCollection"
    } else {
      "BenchmarkTuning"
    }
  } else if (benchmark_is_result(object)) {
    key <- benchmark_result_key(object)
  } else if (
    is.list(object) &&
      identical(
        object[["result_type"]],
        "spatial_ligand_receptor_association"
      ) &&
      identical(object[["method"]], "SpatialDM")
  ) {
    key <- object[["tool_name"]] %||% "SpatialDM"
  } else if (is.list(object) && identical(object[["task"]], "ccc")) {
    key <- object[["tool_name"]] %||% object[["method"]]
  } else if (
    is.list(object) &&
      is.data.frame(object[["long_table"]]) &&
      all(c("sender", "receiver") %in% names(object[["long_table"]]))
  ) {
    method <- object[["method"]] %||% object[["parameters"]][["method"]]
    if (is.null(method)) {
      unique_method <- unique(as.character(object[["long_table"]][["method"]]))
      method <- if (length(unique_method) == 1L) unique_method else "CCC"
    }
    key <- object[["tool_name"]] %||% method
  } else {
    stop(
      "object must be a Seurat, SummarizedExperiment, GRNResult, CCC bundle or benchmark_result.",
      call. = FALSE
    )
  }
  validate_scalar_string(key, "tool_name")
  stats::setNames(list(object), key)
}

result_reference_problem <- function(object, entry, task) {
  if (!inherits(object, "Seurat")) {
    return("")
  }
  outputs <- entry[["outputs"]]
  valid_names <- function(x) unique(x[!is.na(x) & nzchar(x)])
  metadata <- colnames(object@meta.data)
  if (task == "annotation") {
    cols <- if (is.list(outputs)) {
      valid_names(c(outputs$label, outputs$score))
    } else {
      valid_names(c(
        entry[["label_col"]],
        entry[["score_col"]],
        entry[["native_label_col"]],
        entry[["native_score_col"]]
      ))
    }
    if (!length(cols)) {
      return("Missing annotation output locations")
    }
    absent <- setdiff(cols, metadata)
    if (length(absent)) {
      return(paste(
        "Missing annotation columns",
        paste(absent, collapse = ", ")
      ))
    }
    fingerprint <- entry$provenance$output_hash
    if (
      !is.null(fingerprint) &&
        !identical(fingerprint, result_column_hash(object, cols))
    ) {
      return("Annotation columns or cell identities have changed since fitting")
    }
    if (
      !is.null(entry$provenance$assignment_hash) &&
        !identical(
          rlang::hash(entry$assigned),
          entry$provenance$assignment_hash
        )
    ) {
      return("Annotation assignment status has changed")
    }
    if (
      !is.null(entry$provenance$class_hash) &&
        !identical(
          rlang::hash(entry$reference_classes),
          entry$provenance$class_hash
        )
    ) {
      return("Annotation training classes have changed")
    }
    probability_key <- outputs[["probabilities"]]
    if (!is.null(probability_key)) {
      probability <- entry[[probability_key]]
      if (length(dim(probability)) != 2L || !all(dim(probability) > 0L)) {
        return("Missing native annotation probabilities")
      }
      if (
        !is.null(entry$provenance$probability_hash) &&
          !identical(
            entry$provenance$probability_hash,
            rlang::hash(probability)
          )
      ) {
        return("Native annotation probabilities have changed")
      }
    }
    if (
      identical(entry$provenance$producer, "RunSciBet") &&
        !is.null(outputs[["model"]])
    ) {
      if (
        !is.matrix(entry$model) ||
          !identical(colnames(entry$model), entry$classes) ||
          !identical(rownames(entry$model), entry$features) ||
          !identical(rlang::hash(entry$model), entry$provenance$model_hash)
      ) {
        return("Native SciBet model is missing or has changed")
      }
    }
    tool <- outputs[["native_tool"]]
    if (!is.null(tool) && isTRUE(entry$provenance$native_retained)) {
      native <- object@tools[[tool]]
      if (is.null(native)) {
        return("Native annotation result is missing")
      }
      expected <- entry$provenance$native_hash
      if (
        !is.null(expected) &&
          (!is.list(native) ||
            !is.null(native$outputs$native_tool) ||
            !identical(expected, native$provenance$output_hash) ||
            !identical(
              result_reference_problem(object, native, "annotation"),
              ""
            ))
      ) {
        return("Native annotation result has changed since fitting")
      }
    }
  }
  if (task == "spatial_domain") {
    col <- entry$result_index$cluster_colname %||%
      entry$parameters$cluster_colname
    if (is.null(col)) {
      return("Missing spatial domain output location")
    }
    if (!col %in% metadata) return(paste("Missing spatial domain column", col))
  }
  if (task %in% c("integration", "multiome")) {
    for (slot in c(
      "reductions",
      "graphs",
      "assays",
      "neighbors",
      "meta.data"
    )) {
      keys <- valid_names(outputs[[slot]])
      if (!length(keys)) {
        next
      }
      available <- if (slot == "meta.data") {
        metadata
      } else {
        names(methods::slot(object, slot))
      }
      absent <- setdiff(keys, available)
      if (length(absent)) {
        return(paste("Missing", slot, paste(absent, collapse = ", ")))
      }
    }
    for (red in outputs$reductions) {
      if (
        !setequal(
          rownames(SeuratObject::Embeddings(object[[red]])),
          colnames(object)
        )
      ) {
        return("Reduction cell identities have changed")
      }
    }
    for (key in outputs$graphs) {
      graph <- object@graphs[[key]]
      if (
        !setequal(rownames(graph), colnames(object)) ||
          !setequal(colnames(graph), colnames(object))
      ) {
        return("Graph cell identities have changed")
      }
    }
    if (
      !is.null(entry$provenance$assay_hash) &&
        !identical(
          entry$provenance$assay_hash,
          integration_assay_hash(object, outputs$assays)
        )
    ) {
      return("Integration assay values have changed since fitting")
    }
    if (
      !is.null(entry$provenance$output_hash) &&
        !identical(
          entry$provenance$output_hash,
          integration_output_hash(object, outputs)
        )
    ) {
      return("Integration output values have changed since fitting")
    }
    if (
      !is.null(entry$provenance$cell_hash) &&
        !identical(
          entry$provenance$cell_hash,
          rlang::hash(sort(colnames(object), method = "radix"))
        )
    ) {
      return("Integration cell identities have changed since fitting")
    }
  }
  ""
}

assay_receipt_problem <- function(object, assay, method, receipt) {
  assays <- SeuratObject::Assays(object)
  if (is.null(assay) || !assay %in% assays) {
    return("Missing result assay")
  }
  native <- object[[assay]]
  if (method == "Motifs") {
    motif <- if ("motifs" %in% methods::slotNames(native)) {
      methods::slot(native, "motifs")
    }
    if (is.null(motif)) {
      return("Missing native motif object")
    }
    incidence <- methods::slot(motif, "data")
    if (
      !identical(rownames(incidence), receipt$peaks) ||
        !identical(colnames(incidence), receipt$motifs)
    ) {
      return("Motif peak or motif identities have changed")
    }
  }
  if (
    method %in%
      c("PairedInput", "LinkPeaks") &&
      (is.null(receipt$expression_assay) ||
        identical(assay, receipt$expression_assay) ||
        is.null(receipt$cells))
  ) {
    return("Missing distinct paired assay identities")
  }
  if (method == "Footprint") {
    native_keys <- if ("positionEnrichment" %in% methods::slotNames(native)) {
      names(methods::slot(native, "positionEnrichment"))
    }
    if (is.null(names(receipt)) || !all(names(receipt) %in% native_keys)) {
      return("Missing native footprint profiles")
    }
    if (!length(receipt)) {
      return("Missing footprint sources")
    }
    problems <- vapply(
      receipt,
      function(x) assay_receipt_problem(object, assay, "FootprintSource", x),
      character(1)
    )
    return(paste(unique(problems[nzchar(problems)]), collapse = ", "))
  }
  if (!is.list(receipt)) {
    return("Invalid assay result description")
  }
  source <- receipt[["source_assay"]] %||% assay
  expression <- receipt[["expression_assay"]]
  if (!all(c(source, expression) %in% assays)) {
    return("Missing source assay")
  }
  cells <- receipt[["cells"]]
  if (!is.null(cells) && is.character(cells)) {
    if (
      anyNA(cells) ||
        anyDuplicated(cells) ||
        !all(cells %in% colnames(object[[assay]])) ||
        !all(cells %in% colnames(object[[source]]))
    ) {
      return("Source cell identities no longer match")
    }
    if (
      !is.null(expression) && !all(cells %in% colnames(object[[expression]]))
    ) {
      return("Unpaired source cells")
    }
  }
  if (
    is.character(receipt[["peaks"]]) &&
      !all(receipt[["peaks"]] %in% rownames(object[[source]]))
  ) {
    return("Missing source peaks")
  }
  if (
    is.character(receipt[["genes"]]) &&
      !all(receipt[["genes"]] %in% rownames(object[[expression %||% assay]]))
  ) {
    return("Missing source genes")
  }
  if (method == "LinkPeaks" && !is.null(receipt$n_links)) {
    links <- tryCatch(
      methods::slot(object[[assay]], "links"),
      error = function(e) NULL
    )
    if (
      is.null(links) ||
        length(links) != receipt$n_links ||
        (!is.null(receipt$output_hash) &&
          !identical(rlang::hash(links), receipt$output_hash))
    ) {
      return("Peak-gene links are missing or have changed")
    }
  }
  if (
    method == "Coaccessibility" &&
      !is.null(receipt$reduction) &&
      !receipt$reduction %in% SeuratObject::Reductions(object)
  ) {
    return("Missing source reduction")
  }
  ""
}

grn_result_problem <- function(entry) {
  tryCatch(
    {
      for (group in entry[["groups"]]) {
        for (spec in group[["layer_specs"]]) {
          if (!identical(spec[["status"]], "computed")) {
            next
          }
          grn_layer_table(group, spec)
        }
      }
      ""
    },
    error = conditionMessage
  )
}

deconvolution_result_problem <- function(object, entry, bulk = FALSE) {
  status <- entry[["status"]]
  if (is.list(status)) {
    status <- status[["status"]]
  }
  if (identical(status, "failed")) {
    return("Deconvolution fit failed")
  }
  if (bulk) {
    samples <- unique(as.character(entry[["results"]][["sample"]]))
    if (!length(samples)) {
      return("Missing deconvolution sample predictions")
    }
    if (!setequal(samples, colnames(object))) {
      return("Deconvolution sample identities have changed")
    }
  } else if (inherits(object, "Seurat")) {
    values <- entry[["proportions"]] %||%
      entry[["theta"]] %||%
      entry[["weights"]]
    if (length(dim(values)) != 2L || !all(dim(values) > 0L)) {
      return("Missing deconvolution composition matrix")
    }
    if (
      is.null(rownames(values)) ||
        anyDuplicated(rownames(values)) ||
        !all(rownames(values) %in% colnames(object))
    ) {
      return("Missing source spots in deconvolution result")
    }
  }
  ""
}

ccc_stored_problem <- function(tools, key, method) {
  if (!is.null(attr(tools[[key]], "scop_last_failure", exact = TRUE))) {
    return(
      "The latest RunCCC attempt failed; retained data belong to an earlier fit"
    )
  }
  entry <- tools[[key]]
  if (is.list(entry)) {
    if (identical(method, "SpatialDM")) {
      if (!is.data.frame(entry[["global"]]) || !is.list(entry[["local"]])) {
        return("Missing SpatialDM associations")
      }
    } else if (
      !any(
        c(
          "long_table",
          "primary_table",
          "results",
          "result",
          "table",
          "object",
          "cellchat",
          "net",
          "interactions",
          "lr_table",
          "communication",
          "ligand_activities"
        ) %in%
          names(entry)
      )
    ) {
      return("Missing native communication results")
    } else if (
      "long_table" %in% names(entry) && !is.data.frame(entry[["long_table"]])
    ) {
      return("Invalid communication table")
    }
  }
  last <- tools[["RunCCC"]]
  if (is.list(last) && isTRUE(last[["per_result_status"]])) {
    return("")
  }
  if (!is.list(last) || !length(last$failed_methods)) {
    return("")
  }
  if (
    (key == "CCC" && !length(last$completed_methods)) ||
      method %in% last$failed_methods
  ) {
    return(
      "The latest RunCCC attempt failed; retained data belong to an earlier fit"
    )
  }
  ""
}

result_method_key <- function(task, method) {
  resolve <- switch(
    task,
    annotation = cell_annotation_resolve_method,
    spatial_domain = spatial_domain_resolve_method,
    ccc = normalize_ccc_method,
    benchmark = benchmark_normalize_task,
    identity
  )
  canonical <- tryCatch(resolve(method), error = function(e) method)
  if (
    task == "atac" &&
      tolower(trimws(canonical)) %in% c("cicero", "coaccessibility")
  ) {
    return("cicero")
  }
  if (task %in% c("grn", "multiome")) {
    return(grn_normalize_method_key(canonical))
  }
  if (task == "deconvolution") {
    canonical <- sub("^deconv_", "", canonical)
  }
  tolower(trimws(canonical))
}

resolve_stored_result <- function(
  object,
  task = NULL,
  method = NULL,
  tool_name = NULL,
  assay = NULL
) {
  if (!is.null(task)) {
    validate_scalar_string(task, "task")
    task <- benchmark_normalize_task(task)
  }
  if (!is.null(method)) {
    validate_scalar_string(method, "method")
  }
  if (!is.null(tool_name)) {
    validate_scalar_string(tool_name, "tool_name")
  }
  if (!is.null(assay)) {
    validate_scalar_string(assay, "assay")
  }
  avail <- ListResults(object, task, tool_name)
  if (!is.null(assay)) {
    avail <- avail[avail$assay %in% assay, , drop = FALSE]
  }
  if (!is.null(method)) {
    match <- vapply(
      seq_len(nrow(avail)),
      function(i) {
        tk <- avail$task[[i]]
        if (tk == "grn" && tolower(method) == "grn") {
          return(grepl("GRNResult", avail$class[[i]], fixed = TRUE))
        }
        identical(
          result_method_key(tk, method),
          result_method_key(tk, avail$method[[i]])
        )
      },
      logical(1)
    )
    avail <- avail[match, , drop = FALSE]
  }
  if (!nrow(avail)) {
    if (!is.null(tool_name)) {
      stop(
        "Result key ",
        tool_name,
        " was not found or conflicts with the requested task, method or assay.",
        call. = FALSE
      )
    }
    if (identical(task, "grn")) {
      stop("No stored GRN result matching the requested method.", call. = FALSE)
    }
    stop(
      "No matching stored results. Inspect ListResults(object).",
      call. = FALSE
    )
  }
  if (nrow(avail) > 1L) {
    choices <- paste0(
      avail$task,
      "/",
      avail$method,
      " [",
      ifelse(is.na(avail$assay), "", paste0(avail$assay, "/")),
      avail$key,
      "]"
    )
    stop(
      "Multiple stored results matched: ",
      paste(choices, collapse = ", "),
      ". Specify tool_name, task, method or assay.",
      call. = FALSE
    )
  }
  if (!avail$valid[[1L]]) {
    stop(
      "Incomplete result ",
      avail$key[[1L]],
      ": ",
      avail$problem[[1L]],
      call. = FALSE
    )
  }
  avail
}
