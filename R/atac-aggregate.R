count_block_reader <- function(counts) {
  force(counts)
  function(first, last) disk_ensure_dgc(counts, cells = seq.int(first, last))
}

peak_cluster <- function(pca, k) {
  if (
    nrow(pca) > 30000L &&
      isTRUE(check_r("mbkmeans", install = FALSE, verbose = FALSE)[[
        "mbkmeans"
      ]])
  ) {
    return(mbkmeans::mbkmeans(t(pca), k, num_init = 3L)$Clusters)
  }
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  points <- t(pca)
  pool <- kernel$distinct_points(points)
  if (length(pool) < k) {
    stop("Fewer distinct peaks than requested groups.")
  }
  initial <- replicate(3L, pool[sample.int(length(pool), k)])
  groups <- kernel$peak_partition(points, initial)
  if (!length(groups)) {
    fits <- lapply(seq_len(ncol(initial)), function(j) {
      stats::kmeans(pca, pca[initial[, j], , drop = FALSE], iter.max = 100L)
    })
    groups <- fits[[which.min(vapply(
      fits,
      function(f) f$tot.withinss,
      numeric(1)
    ))]]$cluster
  }
  groups
}

peak_fit_matrix <- function(counts, sums) {
  capacity <- sum(thisutils::row_nnz(counts))
  if (capacity > .Machine$integer.max) {
    stop("Too many nonzeros in the ATAC training subset.")
  }
  parts <- Rcpp::Module("scop_native", PACKAGE = "scop")$peak_tfidf(
    count_block_reader(counts),
    sums,
    ncol(counts),
    as.integer(capacity)
  )
  methods::new(
    "dgCMatrix",
    Dim = as.integer(dim(counts)),
    Dimnames = dimnames(counts),
    i = parts$i,
    p = parts$p,
    x = parts$x
  )
}

aggregate_atac_counts <- function(counts, dims, k) {
  if (
    length(k) != 1L ||
      !is.numeric(k) ||
      !is.finite(k) ||
      k < 2 ||
      k != floor(k) ||
      !length(dims) ||
      any(!is.finite(dims) | dims < 1 | dims != floor(dims))
  ) {
    stop("Invalid ATAC feature aggregation settings.")
  }
  training <- counts
  if (ncol(counts) > 20000L) {
    cells <- utils::head(
      order(disk_col_sums(counts), decreasing = TRUE),
      20000L
    )
    training <- disk_slice_view(counts, cells = cells)
  }
  sums <- disk_row_sums(training)
  keep <- which(sums >= 1)
  if (length(keep) <= k) {
    stop("Insufficient detected peaks for feature aggregation.")
  }
  fit <- peak_fit_matrix(disk_slice_view(training, features = keep), sums[keep])
  pcs <- BiocSingular::runPCA(
    fit,
    BSPARAM = BiocSingular::IrlbaParam(),
    center = FALSE,
    rank = max(dims)
  )$x[, dims, drop = FALSE]
  groups <- peak_cluster(pcs, k)
  lookup <- integer(nrow(counts))
  lookup[keep] <- groups
  out <- Rcpp::Module("scop_native", PACKAGE = "scop")$aggregate_count_rows(
    count_block_reader(counts),
    lookup,
    ncol(counts),
    k
  )
  dimnames(out) <- list(paste0("feat", seq_len(k)), colnames(counts))
  thisutils::as_dgc_matrix(out)
}
