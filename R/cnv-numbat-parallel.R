# Numbat 1.5.2 computes each cell's expression posterior independently
# given one shared segmentation, gene table and pre-selected reference.
# Keep HMM fitting, allele posteriors, clone assignment and NNI on the master.
cnv_numbat_parallel <- function(run_fun, pool) {
  worker <- function(task, common) {
    compute <- thisutils::get_namespace_fun("numbat", "get_exp_post")
    do.call(compute, c(task, common))
  }
  # Do not serialize the master process or its socket handles to workers.
  environment(worker) <- baseenv()
  partition <- function(segs_consensus, count_mat, gtf, lambdas_ref, sc_refs,
                        diploid_chroms = NULL, use_loh = NULL, segs_loh = NULL,
                        ncores = 1L, verbose = TRUE, debug = FALSE) {
    ids <- names(sc_refs)
    if (!length(ids) || anyDuplicated(ids) || !all(ids %in% colnames(count_mat))) {
      log_message("Numbat reference cell IDs do not match counts", message_type = "error")
    }
    chunks <- parallel::splitIndices(length(ids), min(length(pool), length(ids)))
    tasks <- lapply(chunks, function(i) {
      list(count_mat = count_mat[, ids[i], drop = FALSE], sc_refs = sc_refs[i])
    })
    common <- list(
      segs_consensus = segs_consensus, gtf = gtf, lambdas_ref = lambdas_ref,
      diploid_chroms = diploid_chroms, use_loh = use_loh, segs_loh = segs_loh,
      ncores = 1L, verbose = verbose, debug = debug
    )
    pieces <- parallel::clusterApply(pool, tasks, worker, common = common)
    dplyr::bind_rows(pieces)
  }
  # A private binding on this invocation leaves the package namespace intact.
  environment(run_fun) <- list2env(list(get_exp_post = partition), parent = environment(run_fun))
  run_fun
}

cnv_numbat_worker_init <- function(libs) {
  .libPaths(libs)
  thisutils::check_r("numbat", install = FALSE, verbose = FALSE, strict = TRUE)
  invisible(TRUE)
}
