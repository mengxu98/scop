run_sparse_wilcox <- function(
  x,
  n_group1,
  min.expression = 0,
  cores = NULL,
  reference = 0L
) {
  if (!inherits(x, "dgCMatrix")) {
    x <- methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
  }
  p_val <- wilcox_rank_sum_sparse(
    mat = x,
    n_group1 = as.integer(n_group1),
    min_expression = as.numeric(min.expression),
    n_threads = normalize_thread_count(cores),
    reference = reference
  )
  names(p_val) <- rownames(x)
  p_val
}
