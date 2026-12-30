benchmark_resolve_execution <- function(
  execution = c("auto", "in_process", "isolated"),
  default = "in_process"
) {
  if (is.null(execution)) {
    return(default)
  }
  execution <- match.arg(execution, c("auto", "in_process", "isolated"))
  if (identical(execution, "auto")) {
    default
  } else {
    execution
  }
}

benchmark_available_cores <- local({
  limit <- count <- NULL
  function() {
    if (!startsWith(R.version$os, "darwin")) {
      return(thisutils::detect_cores())
    }
    current <- Sys.getenv("OMP_THREAD_LIMIT")
    if (!identical(current, limit)) {
      count <<- thisutils::detect_cores()
      limit <<- current
    }
    count
  }
})

benchmark_collect_provenance <- function(
  producer = "RunBenchmark",
  execution = c("in_process", "isolated"),
  memory_method = NULL,
  poll_interval = NA_real_,
  timing_scope = "fit_only",
  input_dimensions = NULL,
  evaluation_policy = NULL,
  extra = list()
) {
  execution <- match.arg(execution)
  if (is.null(memory_method)) {
    memory_method <- if (identical(execution, "isolated")) {
      "sampled process-tree RSS"
    } else {
      "none"
    }
  }
  pkg_ver <- function(pkg) {
    if (isNamespaceLoaded(pkg)) {
      return(as.character(getNamespaceVersion(pkg)))
    }
    tryCatch(
      as.character(utils::packageVersion(pkg)),
      error = function(e) NA_character_
    )
  }
  prov <- list(
    producer = as.character(producer)[[1L]],
    execution = execution,
    isolated = identical(execution, "isolated"),
    timing_scope = as.character(timing_scope)[[1L]],
    memory_method = memory_method,
    poll_interval = if (identical(execution, "isolated")) {
      as.numeric(poll_interval)
    } else {
      NA_real_
    },
    input_dimensions = input_dimensions,
    evaluation_policy = evaluation_policy,
    scop_version = pkg_ver("scop"),
    r_version = R.version.string,
    platform = R.version$platform,
    hardware = list(
      machine = Sys.info()[["machine"]],
      available_cores = benchmark_available_cores()
    ),
    rng_kind = RNGkind(),
    memory_limit_mb = if (execution == "isolated") {
      getOption("scop.benchmark.memory_limit_mb", Inf)
    } else {
      NA_real_
    },
    dependency_versions = vapply(
      intersect(
        c(
          "Matrix",
          "Seurat",
          "SeuratObject",
          "SummarizedExperiment",
          "Signac",
          "SingleR",
          "scmap",
          "harmony",
          "GENIE3",
          "CellChat",
          "smoothclust",
          "AUCell",
          "GSVA",
          "reticulate",
          "BiocNeighbors",
          "callr",
          "ps",
          "thisutils"
        ),
        loadedNamespaces()
      ),
      pkg_ver,
      character(1)
    ),
    seurat_version = pkg_ver("Seurat"),
    seurat_object_version = pkg_ver("SeuratObject"),
    threads = list(
      omp = Sys.getenv("OMP_NUM_THREADS", unset = ""),
      openblas = Sys.getenv("OPENBLAS_NUM_THREADS", unset = ""),
      mkl = Sys.getenv("MKL_NUM_THREADS", unset = ""),
      accelerate = Sys.getenv("VECLIB_MAXIMUM_THREADS", unset = ""),
      mc_cores = getOption("mc.cores", NA_integer_)
    ),
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  if (is.list(extra) && length(extra) > 0L) {
    for (nm in names(extra)) {
      prov[[nm]] <- extra[[nm]]
    }
  }
  prov
}

benchmark_extract_task_output <- function(
  output,
  extract_mode = "raw",
  extract_opts = list()
) {
  switch(
    extract_mode,
    raw = output,
    annotation = {
      cells <- extract_opts$cells
      meta <- output@meta.data
      if (!is.null(cells) && length(cells) > 0L) {
        missing_cells <- setdiff(cells, rownames(meta))
        if (length(missing_cells) > 0L) {
          log_message(
            "Annotation output is missing {.val {length(missing_cells)}} expected cell identifier(s)",
            message_type = "error"
          )
        }
        meta <- meta[cells, , drop = FALSE]
      }
      receipt <- extract_opts$receipt %||%
        output@tools[[".scop_bench_annotation"]]
      label <- receipt$outputs$label %||%
        receipt$label_col %||%
        ".scop_bench_label"
      score_col <- receipt$outputs$score %||%
        receipt$score_col %||%
        ".scop_bench_score"
      if (!label %in% names(meta)) {
        stop(
          "Annotation output is missing its predicted labels.",
          call. = FALSE
        )
      }
      pred <- as.character(meta[[label]])
      score <- if (
        !identical(receipt$score_type, "none") && score_col %in% names(meta)
      ) {
        as.numeric(meta[[score_col]])
      } else {
        rep(NA_real_, nrow(meta))
      }
      native <- receipt$outputs$native_tool
      source <- if (!is.null(native)) output@tools[[native]] else receipt
      probabilities <- source[["match_prob"]] %||% source[["probabilities"]]
      if (
        !is.null(probabilities) &&
          !is.null(rownames(probabilities)) &&
          !all(rownames(meta) %in% rownames(probabilities))
      ) {
        group <- source$parameters$query_group %||%
          source$other_params$query_group
        if (!is.null(group) && length(group) == 1L && group %in% names(meta)) {
          group <- meta[[group]]
        }
        if (
          length(group) == nrow(meta) &&
            all(as.character(group) %in% rownames(probabilities))
        ) {
          probabilities <- probabilities[as.character(group), , drop = FALSE]
          rownames(probabilities) <- rownames(meta)
        } else {
          probabilities <- NULL
        }
      }
      mask <- receipt$assigned %||% source$assigned
      if (!is.null(names(mask))) {
        mask <- mask[rownames(meta)]
      }
      list(
        cells = rownames(meta),
        prediction = pred,
        score = score,
        score_type = receipt$score_type %||%
          receipt$outputs$score_type %||%
          "score",
        effective_parameters = receipt$effective_parameters,
        reference_classes = receipt$reference_classes %||% source$classes,
        assigned = unname(mask %||% annotation_assigned(pred)),
        probabilities = probabilities
      )
    },
    deconvolution_spatial = {
      spatial_deconvolution_matrix(
        output,
        tool_name = extract_opts$method,
        check_coordinates = FALSE
      )
    },
    deconvolution_bulk = {
      deconv_meta <- S4Vectors::metadata(output)[[
        extract_opts$tool_name %||% "Deconvolution"
      ]]
      if (is.null(deconv_meta) || !is.list(deconv_meta)) {
        log_message(
          "No {.val Deconvolution} metadata found on bulk deconvolution output",
          message_type = "error"
        )
      }
      if (
        is.list(deconv_meta$status) &&
          !is.null(deconv_meta$status$status) &&
          !tolower(as.character(deconv_meta$status$status)[[1L]]) %in%
            c("ok", "success", "completed")
      ) {
        reason <- deconv_meta$status$reason %||% ""
        if (
          !is.character(reason) ||
            length(reason) != 1L ||
            !nzchar(trimws(reason))
        ) {
          reason <- paste0(
            "Bulk deconvolution status: ",
            deconv_meta$status$status
          )
        }
        log_message(reason, message_type = "error")
      }
      method_key <- extract_opts$method %||% ""
      canonical_key <- paste0("deconv_", method_key)
      bundle <- NULL
      if (is.list(deconv_meta$methods)) {
        if (canonical_key %in% names(deconv_meta$methods)) {
          bundle <- deconv_meta$methods[[canonical_key]]
        } else if (method_key %in% names(deconv_meta$methods)) {
          bundle <- deconv_meta$methods[[method_key]]
        } else if (
          !is.null(deconv_meta$active_method) &&
            deconv_meta$active_method %in% names(deconv_meta$methods)
        ) {
          bundle <- deconv_meta$methods[[deconv_meta$active_method]]
        }
      }
      if (is.null(bundle) && method_key %in% names(deconv_meta)) {
        bundle <- deconv_meta[[method_key]]
      }
      if (
        is.list(bundle) &&
          !is.null(bundle$status) &&
          !tolower(as.character(bundle$status)[[1L]]) %in%
            c("ok", "success", "completed")
      ) {
        log_message(
          bundle$reason %||%
            paste0("Bulk deconvolution method failed: ", bundle$status),
          message_type = "error"
        )
      }
      mat <- NULL
      if (is.list(bundle) && is.list(bundle$details)) {
        mat <- bundle$details$proportion_matrix %||% NULL
      }
      if (is.null(mat) && is.list(deconv_meta$details)) {
        mat <- deconv_meta$details$proportion_matrix %||% NULL
      }
      if (is.null(mat) && is.list(bundle) && is.data.frame(bundle$results)) {
        mat <- deconv_mat(bundle$results)
      }
      if (is.null(mat) && is.data.frame(deconv_meta$results)) {
        mat <- deconv_mat(deconv_meta$results)
      }
      if (is.null(mat) && is.list(bundle) && !is.null(bundle$proportions)) {
        raw_p <- as.matrix(bundle$proportions)
        sample_ids <- colnames(output)
        if (
          !is.null(colnames(raw_p)) &&
            any(colnames(raw_p) %in% sample_ids) &&
            !any(rownames(raw_p) %in% sample_ids)
        ) {
          mat <- t(raw_p)
        } else {
          mat <- raw_p
        }
      }
      if (is.null(mat) || (!is.matrix(mat) && !is.data.frame(mat))) {
        log_message(
          "Unable to extract bulk deconvolution proportion matrix for {.val {method_key}}",
          message_type = "error"
        )
      }
      mat <- as.matrix(mat)
      storage.mode(mat) <- "double"
      mat
    },
    grn = {
      benchmark_check_complete(output)
      if (inherits(output, "GRNResult")) {
        for (group in output$groups) {
          benchmark_check_complete(group)
          for (layer in list(group$native, group$layers)) {
            benchmark_check_complete(layer)
            if (is.list(layer)) {
              invisible(lapply(layer, benchmark_check_complete))
            }
          }
        }
      }
      edges <- if (is.data.frame(output)) {
        output
      } else {
        GetGRN(output, what = "edges")
      }
      dir_flag <- NA
      if (
        inherits(output, "GRNResult") &&
          is.list(output$groups) &&
          length(output$groups) > 0L
      ) {
        g1 <- output$groups[[1L]]
        if (is.list(g1$layer_specs) && is.list(g1$layer_specs$tf_gene)) {
          d_raw <- g1$layer_specs$tf_gene$directed
          if (is.logical(d_raw) && length(d_raw) == 1L) {
            dir_flag <- d_raw
          }
        }
      }
      list(edges = edges, native_directed = dir_flag)
    },
    ccc = {
      interactions <- benchmark_ccc_predictions(output@tools[[
        extract_opts$method
      ]]) %||%
        output@tools[["CCC"]][["long_table"]]
      if (!is.data.frame(interactions)) {
        stop("No interaction table was returned.", call. = FALSE)
      }
      interactions
    },
    metabolism = {
      entry <- output@tools[[extract_opts$tool_name]]
      if (is.null(entry)) {
        stop("Missing metabolic predictions.", call. = FALSE)
      }
      benchmark_metabolism_output(entry)
    },
    cnv = {
      entry <- output@tools[[extract_opts$tool_name]]$methods[[
        extract_opts$method
      ]]
      if (is.null(entry$cell_info)) {
        stop("Missing CNV method predictions.", call. = FALSE)
      }
      entry$raw <- NULL
      entry
    },
    integration = {
      method <- extract_opts$method
      linear_reduction <- extract_opts$linear_reduction %||% "pca"
      base_reductions <- extract_opts$base_reductions %||% character()
      base_graphs <- extract_opts$base_graphs %||% character()
      base_neighbors <- extract_opts$base_neighbors %||% character()
      base_meta_cols <- extract_opts$base_meta_cols %||% character()
      base_tools <- extract_opts$base_tools %||% character()
      receipt <- output@tools[[paste0("Integration_", method)]]$outputs
      current <- receipt$reductions %||%
        setdiff(SeuratObject::Reductions(output), base_reductions)
      current_graphs <- receipt$graphs %||%
        setdiff(SeuratObject::Graphs(output), base_graphs)
      current_meta <- receipt$meta.data %||%
        setdiff(colnames(output@meta.data), base_meta_cols)
      latent <- resolve_integration_latent_reduction(
        output,
        method,
        linear_reduction,
        current
      )
      graph_name <- resolve_integration_graph(output, method, current_graphs)
      umap <- resolve_integration_umap_reduction(output, method, current)
      cluster_col <- resolve_integration_cluster_col(
        output,
        method,
        linear_reduction,
        current_meta
      )
      all_reds <- SeuratObject::Reductions(output)
      keep_reds <- unique(c(
        setdiff(all_reds, base_reductions),
        intersect(c(latent, umap), all_reds)
      ))
      keep_reds <- keep_reds[!is.na(keep_reds) & nzchar(keep_reds)]
      red_objs <- stats::setNames(
        lapply(keep_reds, function(r) output[[r]]),
        keep_reds
      )
      all_graphs <- SeuratObject::Graphs(output)
      keep_graphs <- unique(c(
        setdiff(all_graphs, base_graphs),
        intersect(graph_name, all_graphs)
      ))
      keep_graphs <- keep_graphs[!is.na(keep_graphs) & nzchar(keep_graphs)]
      graph_objs <- stats::setNames(
        lapply(keep_graphs, function(g) output@graphs[[g]]),
        keep_graphs
      )
      assay_objs <- if (isTRUE(extract_opts$keep_object)) {
        linked <- unlist(
          lapply(c(red_objs, graph_objs), SeuratObject::DefaultAssay),
          use.names = FALSE
        )
        keep <- union(receipt$assays, setdiff(linked, extract_opts$base_assays))
        output@assays[intersect(keep, SeuratObject::Assays(output))]
      }
      all_nbrs <- SeuratObject::Neighbors(output)
      keep_nbrs <- setdiff(all_nbrs, base_neighbors)
      nbr_objs <- stats::setNames(
        lapply(keep_nbrs, function(nb) output@neighbors[[nb]]),
        keep_nbrs
      )
      all_meta <- colnames(output@meta.data)
      keep_meta <- unique(c(
        setdiff(all_meta, base_meta_cols),
        intersect(cluster_col, all_meta)
      ))
      keep_meta <- keep_meta[!is.na(keep_meta) & nzchar(keep_meta)]
      meta_df <- if (length(keep_meta) > 0L) {
        output@meta.data[, keep_meta, drop = FALSE]
      } else {
        NULL
      }
      new_tools <- union(
        setdiff(names(output@tools), base_tools),
        intersect(paste0("Integration_", method), names(output@tools))
      )
      tool_objs <- if (length(new_tools) > 0L) {
        output@tools[new_tools]
      } else {
        list()
      }
      list(
        latent = latent,
        graph = graph_name,
        umap = umap,
        cluster_col = cluster_col,
        assays = assay_objs,
        reductions = red_objs,
        graphs = graph_objs,
        neighbors = nbr_objs,
        meta = meta_df,
        tools = tool_objs
      )
    },
    output
  )
}

benchmark_save_child_result <- function(result, done_path, result_path) {
  file.create(done_path)
  staging <- paste0(result_path, ".partial")
  on.exit(unlink(staging), add = TRUE)
  saveRDS(result, staging, compress = FALSE)
  if (!file.rename(staging, result_path)) {
    stop(
      "Unable to finish writing the isolated benchmark result.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

benchmark_worker_released_memory <- function(pid) {
  tryCatch(
    {
      handle <- ps::ps_handle(pid)
      if (ps::ps_status(handle) %in% c("zombie", "dead")) {
        return(TRUE)
      }
      if (is_windows()) {
        return(FALSE)
      }
      memory <- ps::ps_memory_info(handle)
      isTRUE(memory[["vms"]] == 0 && memory[["rss"]] == 0)
    },
    no_such_process = function(e) TRUE,
    error = function(e) FALSE
  )
}

benchmark_monitor_child <- function(
  process,
  ready_path,
  go_path,
  done_path,
  result_path,
  stderr_path,
  stdout_path,
  timeout,
  poll_interval
) {
  start <- proc.time()[["elapsed"]]
  on.exit(
    if (process$is_alive()) benchmark_kill_process_tree(process),
    add = TRUE
  )
  limit <- getOption("scop.benchmark.memory_limit_mb", Inf)
  baseline <- peak <- startup <- NA_real_
  ready <- FALSE
  record <- function(status, error = "", reason = "") {
    list(
      status = status,
      error = error,
      reason = reason,
      baseline = baseline,
      peak = peak,
      startup = startup
    )
  }
  while (process$is_alive()) {
    elapsed <- proc.time()[["elapsed"]] - start
    current <- benchmark_process_tree_rss(process$get_pid())
    if (!is.finite(current) || current <= 0) {
      current <- NA_real_
      if (ready && is.finite(limit) && process$is_alive()) {
        if (file.exists(done_path) && file.exists(result_path)) {
          released <- benchmark_worker_released_memory(process$get_pid())
          remaining <- timeout - (proc.time()[["elapsed"]] - start)
          if (remaining > 0) {
            process$wait(
              timeout = as.integer(min(
                if (released) 5000 else 100,
                remaining * 1000
              ))
            )
          }
          elapsed <- proc.time()[["elapsed"]] - start
        }
        if (elapsed < timeout && process$is_alive()) {
          return(record(
            "failed",
            "Unable to monitor the requested memory limit.",
            "memory_unavailable"
          ))
        }
      }
    } else {
      peak <- max(peak, current, na.rm = TRUE)
    }
    if (is.finite(current) && current > limit * 1024^2) {
      return(record(
        "failed",
        paste("Process tree exceeded memory limit of", limit, "MiB"),
        "memory_limit"
      ))
    }
    if (elapsed >= timeout) {
      message <- if (!ready) {
        "Timed out before backend execution started"
      } else if (file.exists(done_path)) {
        "Benchmark result serialization exceeded timeout"
      } else {
        "Benchmark method exceeded timeout"
      }
      return(record("timeout", message, "timeout"))
    }
    if (!ready && file.exists(ready_path)) {
      ready <- TRUE
      startup <- elapsed
      baseline <- current
      if (is.finite(limit) && !is.finite(baseline)) {
        return(record(
          "failed",
          "Unable to monitor the requested memory limit.",
          "memory_unavailable"
        ))
      }
      if (!file.create(go_path)) {
        return(record(
          "failed",
          "Unable to signal the isolated process.",
          "process_error"
        ))
      }
    }
    process$wait(
      timeout = as.integer(max(
        1,
        min(
          if (!ready) 50 else 1000,
          poll_interval * 1000,
          (timeout - elapsed) * 1000
        )
      ))
    )
  }
  process$wait(timeout = 5000)
  if (
    !ready ||
      !file.exists(result_path) ||
      !isTRUE(process$get_exit_status() == 0L)
  ) {
    return(record(
      "failed",
      benchmark_process_error(stderr_path, stdout_path),
      "process_error"
    ))
  }
  record("success")
}

benchmark_backend_versions <- function() {
  packages <- sort(loadedNamespaces(), method = "radix")
  vapply(
    packages,
    function(x) as.character(getNamespaceVersion(x)),
    character(1)
  )
}

benchmark_measure_size <- function(x) {
  if (is.null(x)) NA_real_ else as.numeric(utils::object.size(x)) / 1024^2
}

benchmark_generic_child_entry <- function(
  payload_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  source_path
) {
  if (!is.null(source_path)) {
    pkgload::load_all(
      source_path,
      quiet = TRUE,
      compile = FALSE,
      helpers = FALSE,
      export_all = FALSE,
      attach_testthat = FALSE
    )
  } else {
    loadNamespace("scop")
  }
  options(scop.benchmark = TRUE)
  payload <- readRDS(payload_path)
  file.create(ready_path)
  go_deadline <- proc.time()[["elapsed"]] +
    getOption("scop_benchmark_go_timeout", 600)
  while (!file.exists(go_path)) {
    if (proc.time()[["elapsed"]] > go_deadline) {
      thisutils::log_message(
        "Timed out waiting for the benchmark start signal",
        message_type = "error"
      )
    }
    Sys.sleep(0.05)
  }
  if (!is.null(payload$seed) && is.finite(payload$seed)) {
    set.seed(as.integer(payload$seed))
  }
  ns <- asNamespace("scop")
  fun <- get(payload$fun_name, envir = ns, inherits = TRUE)
  extract_fn <- get(
    "benchmark_extract_task_output",
    envir = ns,
    inherits = FALSE
  )
  start <- proc.time()[["elapsed"]]
  fit_out <- tryCatch(
    list(ok = TRUE, value = do.call(fun, payload$args), error = ""),
    error = function(e) {
      list(ok = FALSE, value = NULL, error = conditionMessage(e))
    }
  )
  fit_time_s <- unname(proc.time()[["elapsed"]] - start)
  result <- if (isTRUE(fit_out$ok)) {
    ext_start <- proc.time()[["elapsed"]]
    tryCatch(
      {
        extracted_val <- extract_fn(
          output = fit_out$value,
          extract_mode = payload$extract_mode,
          extract_opts = payload$extract_opts
        )
        list(
          ok = TRUE,
          error = "",
          value = extracted_val,
          fit_time_s = fit_time_s,
          extraction_time_s = unname(proc.time()[["elapsed"]] - ext_start)
        )
      },
      error = function(e) {
        list(
          ok = FALSE,
          error = conditionMessage(e),
          value = NULL,
          fit_time_s = fit_time_s,
          extraction_time_s = unname(proc.time()[["elapsed"]] - ext_start)
        )
      }
    )
  } else {
    list(
      ok = FALSE,
      error = fit_out$error,
      value = NULL,
      fit_time_s = fit_time_s,
      extraction_time_s = NA_real_
    )
  }
  result$backend_versions <- get("benchmark_backend_versions", envir = ns)()
  get("benchmark_save_child_result", envir = ns)(result, done_path, result_path)
}

benchmark_execute_method_call <- function(
  fun_name,
  args,
  execution = c("in_process", "isolated"),
  extract_mode = "raw",
  extract_opts = list(),
  seed = NULL,
  requested_seed = seed,
  seed_source = NULL,
  timeout = 3600,
  poll_interval = 0.05
) {
  execution <- match.arg(execution)
  if (!is.null(getOption("scop.benchmark.checkpoint"))) {
    return(benchmark_saved_method(
      list(
        fun_name,
        args,
        execution,
        extract_mode,
        extract_opts,
        seed,
        requested_seed,
        seed_source
      ),
      benchmark_execute_method_call(
        fun_name,
        args,
        execution,
        extract_mode,
        extract_opts,
        seed,
        requested_seed,
        seed_source,
        timeout,
        poll_interval
      )
    ))
  }
  old_options <- options(scop.benchmark = TRUE)
  on.exit(options(old_options), add = TRUE)
  if (!is.null(seed)) {
    benchmark_assert_number(
      seed,
      "seed",
      lower = 0,
      upper = .Machine$integer.max,
      integer = TRUE
    )
  }
  started_at <- Sys.time()
  wall_t0 <- proc.time()[["elapsed"]]
  req_seed_int <- if (is.null(requested_seed) || !is.finite(requested_seed)) {
    NA_integer_
  } else {
    as.integer(requested_seed)
  }
  eff_seed_int <- if (is.null(seed) || !is.finite(seed)) {
    NA_integer_
  } else {
    as.integer(seed)
  }
  seed_src <- seed_source %||%
    if (!is.na(eff_seed_int)) "benchmark" else "none"

  if (identical(execution, "in_process")) {
    restore_seed <- rng_seed_restorer()
    on.exit(restore_seed(), add = TRUE)
    if (!is.na(eff_seed_int)) {
      set.seed(eff_seed_int)
    }
    ns <- asNamespace("scop")
    fun <- get(fun_name, envir = ns, inherits = TRUE)
    t0 <- proc.time()[["elapsed"]]
    raw <- tryCatch(
      list(ok = TRUE, value = do.call(fun, args), error = ""),
      error = function(e) {
        list(ok = FALSE, value = NULL, error = conditionMessage(e))
      }
    )
    fit_time_s <- unname(proc.time()[["elapsed"]] - t0)
    if (!isTRUE(raw$ok)) {
      return(list(
        status = "failed",
        error = raw$error,
        value = NULL,
        fit_time_s = fit_time_s,
        extraction_time_s = NA_real_,
        wall_time_s = unname(proc.time()[["elapsed"]] - wall_t0),
        baseline_memory_mb = NA_real_,
        peak_memory_mb = NA_real_,
        memory_delta_mb = NA_real_,
        memory_method = "none",
        seed = eff_seed_int,
        requested_seed = req_seed_int,
        effective_seed = eff_seed_int,
        seed_source = seed_src,
        started_at = started_at,
        finished_at = Sys.time()
      ))
    }
    ext_t0 <- proc.time()[["elapsed"]]
    extracted <- tryCatch(
      list(
        ok = TRUE,
        value = benchmark_extract_task_output(
          output = raw$value,
          extract_mode = extract_mode,
          extract_opts = extract_opts
        ),
        error = ""
      ),
      error = function(e) {
        list(ok = FALSE, value = NULL, error = conditionMessage(e))
      }
    )
    extraction_time_s <- unname(proc.time()[["elapsed"]] - ext_t0)
    return(list(
      status = if (isTRUE(extracted$ok)) "success" else "failed",
      error = extracted$error,
      value = extracted$value,
      backend_versions = benchmark_backend_versions(),
      fit_time_s = fit_time_s,
      extraction_time_s = extraction_time_s,
      wall_time_s = unname(proc.time()[["elapsed"]] - wall_t0),
      baseline_memory_mb = NA_real_,
      peak_memory_mb = NA_real_,
      memory_delta_mb = NA_real_,
      memory_method = "none",
      seed = eff_seed_int,
      requested_seed = req_seed_int,
      effective_seed = eff_seed_int,
      seed_source = seed_src,
      started_at = started_at,
      finished_at = Sys.time()
    ))
  }

  benchmark_require_runtime()
  run_dir <- tempfile("scop_bench_run_")
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(run_dir, recursive = TRUE, force = TRUE), add = TRUE)

  payload_path <- file.path(run_dir, "payload.rds")
  result_path <- file.path(run_dir, "result.rds")
  ready_path <- file.path(run_dir, "ready")
  go_path <- file.path(run_dir, "go")
  done_path <- file.path(run_dir, "done")
  stdout_path <- file.path(run_dir, "stdout.log")
  stderr_path <- file.path(run_dir, "stderr.log")

  saveRDS(
    list(
      fun_name = fun_name,
      args = args,
      seed = if (is.na(eff_seed_int)) NULL else eff_seed_int,
      extract_mode = extract_mode,
      extract_opts = extract_opts
    ),
    payload_path,
    compress = FALSE
  )

  pkg_ctx <- benchmark_package_context()

  mb <- 1024^2
  fail_rec <- function(
    status,
    error,
    fit_time_s = NA_real_,
    extraction_time_s = NA_real_,
    baseline_bytes = NA_real_,
    peak_bytes = NA_real_
  ) {
    list(
      status = status,
      error = error,
      value = NULL,
      fit_time_s = as.numeric(fit_time_s),
      extraction_time_s = as.numeric(extraction_time_s),
      wall_time_s = unname(proc.time()[["elapsed"]] - wall_t0),
      baseline_memory_mb = as.numeric(baseline_bytes) / mb,
      peak_memory_mb = as.numeric(peak_bytes) / mb,
      memory_delta_mb = if (
        is.finite(baseline_bytes) && is.finite(peak_bytes)
      ) {
        max(0, peak_bytes - baseline_bytes) / mb
      } else {
        NA_real_
      },
      memory_method = "sampled process-tree RSS",
      seed = eff_seed_int,
      requested_seed = req_seed_int,
      effective_seed = eff_seed_int,
      seed_source = seed_src,
      started_at = started_at,
      finished_at = Sys.time()
    )
  }

  process <- tryCatch(
    callr::r_bg(
      func = benchmark_generic_child_entry,
      args = list(
        payload_path = payload_path,
        result_path = result_path,
        ready_path = ready_path,
        go_path = go_path,
        done_path = done_path,
        source_path = pkg_ctx$source_path
      ),
      libpath = pkg_ctx$libpath,
      stdout = stdout_path,
      stderr = stderr_path,
      supervise = TRUE,
      user_profile = FALSE,
      system_profile = FALSE
    ),
    error = function(e) e
  )
  if (inherits(process, "error")) {
    failure <- fail_rec("failed", conditionMessage(process))
    failure$reason <- "process_error"
    return(failure)
  }

  monitor <- benchmark_monitor_child(
    process,
    ready_path,
    go_path,
    done_path,
    result_path,
    stderr_path,
    stdout_path,
    timeout,
    poll_interval
  )
  baseline_bytes <- monitor$baseline
  peak_bytes <- monitor$peak
  if (monitor$status != "success") {
    failure <- fail_rec(
      monitor$status,
      monitor$error,
      baseline_bytes = baseline_bytes,
      peak_bytes = peak_bytes
    )
    failure$reason <- monitor$reason
    failure$startup_time_s <- monitor$startup
    return(failure)
  }
  child <- tryCatch(readRDS(result_path), error = function(e) e)
  if (inherits(child, "error") || !is.list(child)) {
    msg <- if (inherits(child, "error")) {
      paste(
        "Failed to read isolated benchmark result:",
        conditionMessage(child)
      )
    } else {
      "Isolated benchmark returned an invalid result object"
    }
    return(fail_rec(
      "failed",
      msg,
      baseline_bytes = baseline_bytes,
      peak_bytes = peak_bytes
    ))
  }
  list(
    status = if (isTRUE(child$ok)) "success" else "failed",
    error = child$error %||% "",
    value = child$value,
    backend_versions = child$backend_versions,
    startup_time_s = monitor$startup,
    fit_time_s = as.numeric(child$fit_time_s %||% NA_real_),
    extraction_time_s = as.numeric(child$extraction_time_s %||% NA_real_),
    wall_time_s = unname(proc.time()[["elapsed"]] - wall_t0),
    baseline_memory_mb = as.numeric(baseline_bytes) / mb,
    peak_memory_mb = as.numeric(peak_bytes) / mb,
    memory_delta_mb = if (is.finite(baseline_bytes) && is.finite(peak_bytes)) {
      max(0, peak_bytes - baseline_bytes) / mb
    } else {
      NA_real_
    },
    memory_method = "sampled process-tree RSS",
    seed = eff_seed_int,
    requested_seed = req_seed_int,
    effective_seed = eff_seed_int,
    seed_source = seed_src,
    started_at = started_at,
    finished_at = Sys.time()
  )
}

benchmark_method_args <- function(required, params, common = list()) {
  validate_method_arguments(common)
  conflict <- intersect(names(required), union(names(params), names(common)))
  if (length(conflict)) {
    stop(
      "Reserved benchmark argument(s): ",
      paste(conflict, collapse = ", "),
      call. = FALSE
    )
  }
  c(required, params, common[setdiff(names(common), names(params))])
}

benchmark_model_input <- function(
  object,
  solution = NULL,
  columns = character(),
  protect = character(),
  task = NULL
) {
  seurat <- inherits(object, "Seurat")
  meta <- if (seurat) {
    object@meta.data
  } else {
    as.data.frame(SummarizedExperiment::colData(object))
  }
  cells <- colnames(object)
  if (
    is.null(cells) ||
      anyNA(cells) ||
      any(!nzchar(cells)) ||
      anyDuplicated(cells)
  ) {
    stop(
      "Benchmark input must have unique non-empty unit names.",
      call. = FALSE
    )
  }
  labels <- if (is.null(solution)) {
    list()
  } else if (length(dim(solution)) == 2L) {
    solution <- as.matrix(solution)
    if (!is.null(rownames(solution))) {
      solution <- solution[match(cells, rownames(solution)), , drop = FALSE]
    }
    lapply(seq_len(ncol(solution)), function(j) solution[, j])
  } else {
    list(if (is.null(names(solution))) solution else solution[cells])
  }
  same <- function(x) {
    if (!is.atomic(x) || !is.null(dim(x)) || length(x) != length(cells)) {
      return(FALSE)
    }
    any(vapply(
      labels,
      function(y) {
        if (length(y) != length(x)) {
          return(FALSE)
        }
        keep <- !is.na(y)
        if (!any(keep)) {
          return(FALSE)
        }
        identical(as.character(x[keep]), as.character(y[keep]))
      },
      logical(1)
    ))
  }
  hidden <- unique(c(
    intersect(columns, names(meta)),
    names(meta)[vapply(meta, same, logical(1))]
  ))
  if (any(hidden %in% protect)) {
    stop(
      "The same metadata field cannot define both model input and evaluation truth.",
      call. = FALSE
    )
  }
  if (seurat) {
    hidden <- union(hidden, grep("^\\.scop_bench_", names(meta), value = TRUE))
    tools <- object@tools
    discard <- vapply(
      tools,
      function(x) {
        inherits(x, "benchmark_result") ||
          (is.list(x) && isTRUE(x[["task"]] %in% c("annotation", task)))
      },
      logical(1)
    )
    if (identical(task, "annotation")) {
      prior <- unlist(
        lapply(tools[discard], function(x) {
          if (is.list(x$outputs)) {
            c(x$outputs$label, x$outputs$score, x$provenance$owned_columns)
          }
        }),
        use.names = FALSE
      )
      hidden <- union(hidden, setdiff(intersect(prior, names(meta)), protect))
    }
    object@tools <- tools[
      !discard & !startsWith(names(tools) %||% character(), ".scop_bench_")
    ]
    if (length(hidden)) {
      object@meta.data <- meta[, setdiff(names(meta), hidden), drop = FALSE]
    }
    if (same(SeuratObject::Idents(object)[cells])) {
      object@active.ident <- stats::setNames(
        factor(rep("query", length(cells))),
        cells
      )
    }
  } else {
    if (length(hidden)) {
      SummarizedExperiment::colData(object) <- SummarizedExperiment::colData(
        object
      )[, setdiff(names(meta), hidden), drop = FALSE]
    }
    info <- S4Vectors::metadata(object)
    S4Vectors::metadata(object) <- info[
      !vapply(info, inherits, logical(1), "benchmark_result")
    ]
  }
  list(object = object, removed = hidden)
}

benchmark_sparse_content <- function(x) {
  disk <- is_disk_matrix(x)
  if (!disk && !inherits(x, "dgCMatrix")) {
    return(x)
  }
  if (
    !disk &&
      (class(x)[[1L]] != "dgCMatrix" ||
        !all(
          names(attributes(x)) %in%
            c("i", "p", "Dim", "Dimnames", "x", "factors", "class")
        ) ||
        !is.null(attributes(x@x)) ||
        !is.null(attributes(x@i)) ||
        !is.null(attributes(x@p)) ||
        length(x@factors) > 0L)
  ) {
    return(x)
  }
  nr <- nrow(x)
  nc <- ncol(x)
  width <- max(1L, floor(2^22 / max(1L, nr)))
  hash <- function(p, i, v) {
    rlang::hash(list(
      p,
      writeBin(i, raw(), endian = "little"),
      writeBin(v, raw(), endian = "little")
    ))
  }
  block <- function(start) {
    end <- min(nc, start + width - 1L)
    if (disk) {
      m <- disk_ensure_dgc(x, cells = seq.int(start, end))
      return(hash(m@p, m@i, m@x))
    }
    if (start == 1L && end == nc) {
      return(hash(x@p, x@i, x@x))
    }
    p <- x@p[seq.int(start, end + 1)]
    from <- p[[1L]]
    at <- seq.int(from = from + 1, length.out = p[[length(p)]] - from)
    hash(p - from, x@i[at], x@x[at])
  }
  list(
    dimensions = dim(x),
    dimnames = dimnames(x),
    blocks = if (!nc) {
      character()
    } else {
      vapply(seq.int(1L, nc, by = width), block, character(1))
    }
  )
}

benchmark_assay_content <- function(assay) {
  fields <- attributes(assay)
  if (inherits(assay, "StdAssay")) {
    fields$layers[] <- lapply(fields$layers, benchmark_sparse_content)
  } else if (inherits(assay, "Assay")) {
    for (key in c("counts", "data", "scale.data")) {
      fields[[key]] <- benchmark_sparse_content(fields[[key]])
    }
  } else {
    return(assay)
  }
  fields
}

benchmark_input_content <- function(object) {
  delayed <- function(x) {
    if (!inherits(x, c("IterableMatrix", "DelayedArray"))) {
      return(NULL)
    }
    if (!ncol(x)) {
      return(character())
    }
    width <- max(1L, min(ncol(x), floor(2^20 / max(1L, nrow(x)))))
    vapply(
      seq.int(1L, ncol(x), by = width),
      function(start) {
        columns <- seq.int(start, min(ncol(x), start + width - 1L))
        rlang::hash(as.matrix(x[, columns, drop = FALSE]))
      },
      character(1)
    )
  }
  if (inherits(object, "Seurat")) {
    disk <- lapply(object@assays, function(assay) {
      if (inherits(assay, "StdAssay")) lapply(assay@layers, delayed)
    })
    return(rlang::hash(list(
      lapply(object@assays, benchmark_assay_content),
      disk,
      object@active.assay,
      object@meta.data,
      object@active.ident,
      object@reductions,
      object@graphs,
      object@images
    )))
  }
  if (methods::is(object, "SummarizedExperiment")) {
    assays <- SummarizedExperiment::assays(object, withDimnames = FALSE)
    return(rlang::hash(list(
      S4Vectors::endoapply(assays, benchmark_sparse_content),
      lapply(assays, delayed),
      SummarizedExperiment::colData(object),
      SummarizedExperiment::rowData(object),
      dimnames(object)
    )))
  }
  rlang::hash(list(benchmark_sparse_content(object), delayed(object)))
}

benchmark_check_reference <- function(query, reference, allow_overlap) {
  validate_scalar_flag(allow_overlap, "allow_overlap")
  if (is.null(reference)) {
    return(NULL)
  }
  overlap <- intersect(colnames(query), colnames(reference))
  if (length(overlap) && !allow_overlap) {
    stop(
      "Reference and test data share ",
      length(overlap),
      " identifiers. Use independent data or set allow_overlap = TRUE for an explicitly non-independent diagnostic.",
      call. = FALSE
    )
  }
  list(
    dimensions = dim(reference),
    overlap = length(overlap),
    independent = !length(overlap),
    fingerprint = rlang::hash(list(rownames(reference), colnames(reference))),
    content = benchmark_input_content(reference)
  )
}

benchmark_observation_hash <- function(object) {
  if (inherits(object, "Seurat")) {
    assay <- object[[SeuratObject::DefaultAssay(object)]]
    layers <- SeuratObject::Layers(assay)
    counts <- grep("^counts($|[.])", layers, value = TRUE)
    layers <- if (length(counts)) counts else layers[1L]
    matrices <- lapply(layers, function(layer) {
      SeuratObject::LayerData(assay, layer = layer)
    })
  } else if (methods::is(object, "SummarizedExperiment")) {
    keys <- SummarizedExperiment::assayNames(object)
    if (!length(SummarizedExperiment::assays(object))) {
      return(NULL)
    }
    matrices <- list(SummarizedExperiment::assay(
      object,
      if ("counts" %in% keys) "counts" else 1L
    ))
  } else {
    return(NULL)
  }
  hashes <- lapply(matrices, function(x) {
    rows <- if (is.null(rownames(x))) seq_len(nrow(x)) else order(rownames(x))
    cols <- if (is.null(colnames(x))) seq_len(ncol(x)) else order(colnames(x))
    chunks <- split(
      cols,
      ceiling(seq_along(cols) / max(1L, floor(2^20 / max(1L, nrow(x)))))
    )
    blocks <- vapply(
      chunks,
      function(i) {
        block <- as.matrix(x[, sort(i), drop = FALSE])
        rlang::hash(as.numeric(block[rows, match(i, sort(i)), drop = FALSE]))
      },
      character(1)
    )
    rlang::hash(list(dim(x), rownames(x)[rows], colnames(x)[cols], blocks))
  })
  rlang::hash(sort(unlist(hashes, use.names = FALSE)))
}

benchmark_input_info <- function(object) {
  if (is.null(object)) {
    return(NULL)
  }
  assays <- if (inherits(object, "Seurat")) {
    stats::setNames(
      lapply(SeuratObject::Assays(object), function(a) {
        list(
          class = class(object[[a]])[[1L]],
          layers = SeuratObject::Layers(object[[a]]),
          dimensions = dim(object[[a]])
        )
      }),
      SeuratObject::Assays(object)
    )
  } else if (methods::is(object, "SummarizedExperiment")) {
    SummarizedExperiment::assayNames(object)
  }
  list(
    class = class(object)[[1L]],
    dimensions = dim(object),
    assays = assays,
    observations = benchmark_observation_hash(object),
    identifiers = rlang::hash(list(rownames(object), colnames(object))),
    content = benchmark_input_content(object)
  )
}

benchmark_fit_info <- function(fit, fun, args, method) {
  fit$function_name <- fun
  fit$backend_id <- args[["backend"]] %||% method
  fit$parameters <- result_parameters(
    args,
    c("srt", "srt_merge", "object", "reference", "verbose")
  )
  if (identical(fun, "RunCellAnnotation") && is.list(fit$value)) {
    effective <- fit$value[["effective_parameters"]]
    if (length(effective)) {
      requested <- fit$parameters[intersect(
        names(fit$parameters),
        names(effective)
      )]
      fit$parameters[names(effective)] <- effective
      fit$parameters$requested <- requested
    }
  }
  fit$backend_seed <- args[["seed.use"]] %||%
    args[["debug_seed"]] %||%
    args[["seed"]] %||%
    args[["gibbs.control"]][["seed"]] %||%
    fit$effective_seed
  if (identical(fun, "RunIntegration") && identical(method, "Harmony")) {
    fit$backend_seed <- args[["RunHarmony_params"]][["seed.use"]] %||%
      fit$backend_seed
  }
  if (identical(fun, "RunIntegration") && identical(method, "Coralysis")) {
    fit$backend_seed <- args[["RunParallelDivisiveICP_params"]][[
      "RNGseed"
    ]] %||%
      fit$backend_seed
  }
  if (identical(fun, "RunIntegration") && identical(method, "Scanorama")) {
    fit$backend_seed <- args[["Scanorama_params"]][["seed"]] %||%
      fit$backend_seed
  }
  if (identical(fun, "RunCNV")) {
    fit$parameters$reference <- args[["reference"]]
  }
  if (identical(fun, "RunCCC")) {
    params <- args[["method_params"]][[method]]
    fit$backend_seed <- params[["seed.use"]] %||%
      params[["debug_seed"]] %||%
      params[["seed"]] %||%
      fit$effective_seed
  }
  benchmark_classify_backend_failure(fit)
}

benchmark_classify_backend_failure <- function(fit) {
  if (
    identical(fit$status, "failed") &&
      isTRUE(grepl(
        paste0(
          "Required package .* is not available|there is no package called|",
          "Missing Python dependencies|No module named|environment .* not found|",
          "not installed|unable to load shared object|DLL load failed|",
          "cannot open shared object file|Library not loaded:"
        ),
        fit$error,
        ignore.case = TRUE
      ))
  ) {
    fit$status <- "unavailable"
  }
  fit
}

benchmark_fit_summary <- function(method, fit, evaluated = NULL) {
  evaluation <- evaluated$evaluation_status %||% "not_run"
  status <- if (identical(evaluation, "failed")) "failed" else fit$status
  execution <- fit$execution_status %||% fit$status
  eval_elapsed <- evaluated$evaluation_time_s %||% NA_real_
  time <- function(x) {
    if (is.null(x) || !length(x)) NA_character_ else as.character(x)[[1L]]
  }
  data.frame(
    method = method,
    status = status,
    execution_status = execution,
    evaluation_status = evaluation,
    error = evaluated$error %||% fit$error %||% "",
    reason = evaluated$reason %||% fit$reason %||% "",
    seed = fit$seed %||% NA_integer_,
    requested_seed = fit$requested_seed %||% NA_integer_,
    effective_seed = fit$effective_seed %||% NA_integer_,
    seed_source = fit$seed_source %||% "unknown",
    backend_seed = fit$backend_seed %||% NA_integer_,
    backend_versions = I(list(fit$backend_versions %||% character())),
    startup_time_s = fit$startup_time_s %||% NA_real_,
    output_size_mb = fit$output_size_mb %||% benchmark_measure_size(fit$value),
    gpu_memory_mb = fit$gpu_memory_mb %||% NA_real_,
    tuning_time_s = fit$tuning_time_s %||% NA_real_,
    fit_time_s = fit$fit_time_s %||% NA_real_,
    runtime_s = fit$fit_time_s %||% NA_real_,
    extraction_time_s = fit$extraction_time_s %||% NA_real_,
    evaluation_time_s = evaluated$evaluation_time_s %||% NA_real_,
    execution_wall_time_s = fit$execution_wall_time_s %||%
      fit$wall_time_s %||%
      NA_real_,
    wall_time_s = (fit$execution_wall_time_s %||%
      fit$wall_time_s %||%
      NA_real_) +
      if (is.finite(eval_elapsed)) eval_elapsed else 0,
    baseline_memory_mb = fit$baseline_memory_mb %||% NA_real_,
    peak_memory_mb = fit$peak_memory_mb %||% NA_real_,
    memory_delta_mb = fit$memory_delta_mb %||% NA_real_,
    memory_method = fit$memory_method %||% "unknown",
    started_at = time(fit$started_at),
    finished_at = time(fit$finished_at),
    function_name = fit$function_name %||% NA_character_,
    backend_id = fit$backend_id %||% method,
    parameters = I(list(fit$parameters %||% list())),
    stringsAsFactors = FALSE
  )
}

benchmark_fit_method <- function(
  fun,
  method,
  args,
  context,
  extract_mode,
  extract_opts = list(),
  default_seed = NULL,
  pass_seed = FALSE
) {
  seed <- args[["seed"]] %||% context$seed %||% default_seed
  source <- if (!is.null(args[["seed"]])) {
    "method_params"
  } else if (!is.null(context$seed)) {
    "benchmark"
  } else if (!is.null(default_seed)) {
    "backend_default"
  } else {
    "none"
  }
  args$seed <- if (pass_seed) seed
  fit <- benchmark_execute_method_call(
    fun,
    args,
    execution = context$execution,
    extract_mode = extract_mode,
    extract_opts = extract_opts,
    seed = seed,
    requested_seed = context$seed,
    seed_source = source,
    timeout = context$timeout,
    poll_interval = context$poll_interval
  )
  benchmark_fit_info(fit, fun, args, method)
}

benchmark_saved_method <- function(identity, fit) {
  checkpoint <- getOption("scop.benchmark.checkpoint")
  if (is.null(checkpoint)) {
    return(fit)
  }
  old <- options(scop.benchmark.checkpoint = NULL)
  on.exit(options(old), add = TRUE)
  key <- rlang::hash(list(checkpoint$key, identity))
  path <- file.path(checkpoint$folder, paste0(key, ".rds"))
  if (checkpoint$resume && file.exists(path)) {
    cached <- tryCatch(
      {
        record <- readRDS(path)
        if (identical(record$hash, rlang::hash(list(key, record$bytes)))) {
          unserialize(record$bytes)
        }
      },
      error = function(e) NULL
    )
    if (identical(cached$status, "success")) {
      return(cached)
    }
    warning("Ignoring an invalid method checkpoint.", call. = FALSE)
  }
  if (identical(fit$status, "success") && is.null(fit$evaluation_error)) {
    if (
      !dir.exists(checkpoint$folder) &&
        !dir.create(checkpoint$folder, mode = "0700")
    ) {
      stop("Cannot create the method checkpoint directory.", call. = FALSE)
    }
    benchmark_write_checkpoint(fit, key, path)
  }
  fit
}

benchmark_write_checkpoint <- function(result, key, path) {
  bytes <- serialize(result, NULL)
  temp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temp), add = TRUE)
  hash <- rlang::hash(list(key, bytes))
  saveRDS(list(key = key, hash = hash, bytes = bytes), temp)
  if (!file.rename(temp, path)) {
    stop("Could not save benchmark result.", call. = FALSE)
  }
}

benchmark_checkpoint_versions <- function(args = list()) {
  installed <- utils::installed.packages(noCache = TRUE)
  python <- Sys.getenv("RETICULATE_PYTHON", unset = "")
  if (reticulate::py_available(initialize = FALSE)) {
    python <- reticulate::py_config()$python
  }
  configured <- function(x) {
    if (!is.list(x) || is.object(x)) {
      return(NULL)
    }
    c(x[["envname"]], unlist(lapply(x, configured), use.names = FALSE))
  }
  profiles <- vapply(
    env_module_requirements(),
    function(x) x$environment %||% "",
    ""
  )
  environments <- unique(c(
    get_envname(),
    "scop_env",
    "scenic_env",
    "celloracle_env",
    profiles[nzchar(profiles)],
    configured(args)
  ))
  dirs <- unique(c(
    strsplit(Sys.getenv("CONDA_ENVS_PATH"), .Platform$path.sep, fixed = TRUE)[[
      1L
    ]],
    tryCatch(get_conda_envs_dirs(), error = function(e) NULL)
  ))
  paths <- unlist(
    lapply(environments, conda_env_paths, envs_dir = dirs),
    use.names = FALSE
  )
  roots <- c(
    paths[dir.exists(paths)],
    Sys.getenv(c("CONDA_PREFIX", "VIRTUAL_ENV")),
    if (nzchar(python)) dirname(dirname(python))
  )
  roots <- unique(roots[nzchar(roots)])
  extra <- strsplit(
    Sys.getenv("PYTHONPATH"),
    .Platform$path.sep,
    fixed = TRUE
  )[[1L]]
  packages <- unlist(lapply(roots, function(root) {
    paths <- Sys.glob(file.path(root, c("lib/python*", "Lib"), "site-packages"))
    list.files(paths, pattern = "[.](dist|egg)-info$", full.names = TRUE)
  }))
  list(
    installed[, c("Package", "Version", "LibPath"), drop = FALSE],
    python,
    environments,
    roots,
    packages,
    extra,
    list.files(
      extra[nzchar(extra)],
      pattern = "[.](dist|egg)-info$",
      full.names = TRUE
    )
  )
}

benchmark_saved_run <- function(object, args, directory, resume, run) {
  if (
    !dir.exists(directory) &&
      !dir.create(directory, recursive = TRUE, mode = "0700")
  ) {
    stop("Cannot create save_dir.", call. = FALSE)
  }
  identity <- function(x) {
    if (inherits(x, "benchmark_data")) {
      return(list(
        benchmark_data_checksum(x),
        x$metadata$checksum,
        identity(x$object),
        identity(x$arguments)
      ))
    }
    if (inherits(x, "Seurat") || methods::is(x, "SummarizedExperiment")) {
      return(list(benchmark_input_content(x), rlang::hash(x)))
    }
    if (is.list(x) && !is.object(x)) {
      return(lapply(x, identity))
    }
    x
  }
  key <- rlang::hash(list(
    identity(object),
    identity(args),
    getRversion(),
    benchmark_checkpoint_versions(list(
      args,
      if (inherits(object, "benchmark_data")) object$arguments
    )),
    as.character(utils::packageVersion("scop")),
    benchmark_schema_version()
  ))
  path <- file.path(directory, paste0("scop-", key, ".rds"))
  if (resume && file.exists(path)) {
    value <- tryCatch(
      {
        record <- readRDS(path)
        if (
          !identical(key, record$key) ||
            !identical(rlang::hash(list(key, record$bytes)), record$hash)
        ) {
          stop("Invalid saved result.", call. = FALSE)
        }
        x <- unserialize(record$bytes)
        if (inherits(x, "benchmark_collection")) {
          benchmark_checked_collection(x)
        } else {
          benchmark_validate_evidence(x)
        }
        x
      },
      error = function(e) {
        warning(
          "Ignoring an invalid checkpoint: ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      }
    )
    if (!is.null(value)) return(value)
  }
  folder <- file.path(directory, paste0(".scop-", key))
  old <- options(
    scop.benchmark.checkpoint = list(
      key = key,
      folder = folder,
      resume = resume
    )
  )
  on.exit(options(old), add = TRUE)
  result <- run()
  if (
    !isTRUE(all(
      result$runs$execution_status == "success" &
        result$runs$evaluation_status == "success"
    ))
  ) {
    return(result)
  }
  benchmark_write_checkpoint(result, key, path)
  if (dir.exists(folder)) {
    files <- list.files(
      folder,
      pattern = "^[a-f0-9]{32}[.]rds$",
      full.names = TRUE
    )
    unlink(files)
    if (!length(list.files(folder, all.files = TRUE, no.. = TRUE))) {
      unlink(folder, recursive = TRUE)
    }
  }
  result
}
