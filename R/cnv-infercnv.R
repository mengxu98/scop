# infercnv 1.23.0 (broadinstitute/infercnv 1def6c9), samples mode only.
# The native entry point owns all filtering, normalization and log transforms.
cnv_infercnv_supported <- function(run_fun, dots) {
  allowed <- c("cutoff", "min_cells_per_gene", "window_length", "num_threads")
  width <- dots[["window_length"]] %||% 101L
  isNamespace(environment(run_fun)) &&
    getNamespaceName(environment(run_fun)) == "infercnv" &&
    as.character(getNamespaceVersion("infercnv")) == "1.23.0" &&
    all(c("up_to_step", "analysis_mode") %in% names(formals(run_fun))) &&
    (!length(dots) || (length(names(dots)) == length(dots) && all(names(dots) %in% allowed))) &&
    is.numeric(width) && length(width) == 1L && is.finite(width) &&
    width >= 3 && width <= .Machine$integer.max && width %% 2 == 1 &&
    !any(vapply(dots, is.null, logical(1)))
}

cnv_infercnv_center <- function(x, refs) {
  if (!length(refs)) {
    log_message("Expected retained reference cells for inferCNV", message_type = "error")
  }

  # SCOP creates a single reference class. Its lower and upper bounds
  # coincide, so native bound subtraction reduces to subtracting one mean.
  x <- x - rowMeans(x[, refs, drop = FALSE])
  # Filtering can leave a zero-depth cell. Native bound subtraction leaves
  # incomparable entries at zero, including rows with a missing bound.
  if (anyNA(x)) x[is.na(x)] <- 0
  x[x > 3] <- 3
  x[x < -3] <- -3
  x
}

cnv_infercnv_profiles <- function(run_fun, args) {
  args$up_to_step <- 4L
  obj <- cnv_call_fun(run_fun, args)
  refs <- unlist(obj@reference_grouped_cell_indices, use.names = FALSE)
  x <- cnv_infercnv_center(as.matrix(obj@expr.data), refs)
  chr <- as.character(obj@gene_order$chr)
  runs <- rle(chr)
  if (anyDuplicated(runs$values)) {
    log_message("inferCNV chromosome blocks must be contiguous", message_type = "error")
  }
  x <- cnv_pyramid_cpp(x, runs$lengths, args$window_length %||% 101L)
  medians <- apply(x, 2L, stats::median)
  x <- sweep(x, 2L, medians, "-", check.margin = FALSE)
  obj@expr.data <- 2^(x - rowMeans(x[, refs, drop = FALSE]))

  # Preserve the final native sample clustering, including the references.
  cluster <- get_namespace_fun("infercnv", "define_signif_tumor_subclusters")
  cluster(obj,
    p_val = 0.1, hclust_method = "ward.D2", cluster_by_groups = FALSE,
    partition_method = "none", per_chr_hmm_subclusters = FALSE,
    z_score_filter = 0.8
  )[[1L]]
}
