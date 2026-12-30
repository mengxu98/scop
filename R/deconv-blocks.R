deconv_apply <- function(x, margin, fun, limit = 2^20) {
  size <- dim(x)
  if (prod(size) <= limit || size[margin] == 1L) {
    return(fun(if (is_disk_matrix(x)) disk_ensure_dgc(x) else x))
  }
  blocks <- disk_analysis_blocks(
    size[margin],
    size[3L - margin],
    cap = size[margin],
    limit = limit
  )
  do.call(
    rbind,
    lapply(blocks, function(i) {
      block <- if (margin == 1L) x[i, , drop = FALSE] else x[, i, drop = FALSE]
      fun(if (is_disk_matrix(block)) disk_ensure_dgc(block) else block)
    })
  )
}

deconv_group_means <- function(x, labels, depth = NULL, complement = FALSE) {
  stopifnot(
    is.factor(labels),
    length(labels) == ncol(x),
    !anyNA(labels),
    is.null(depth) || length(depth) == ncol(x)
  )
  groups <- split(seq_along(labels), labels)
  deconv_apply(x, 1L, function(block) {
    reduce <- function(i) {
      if (!length(i)) {
        return(numeric(nrow(block)))
      }
      part <- block[, i, drop = FALSE]
      if (is.null(depth)) {
        return(Matrix::rowMeans(part))
      }
      Matrix::rowSums(sweep(part, 2L, depth[i], "/")) / length(i)
    }
    values <- lapply(groups, reduce)
    if (complement) {
      rest <- lapply(groups, function(i) reduce(setdiff(seq_along(labels), i)))
      values <- c(values, rest)
    }
    result <- do.call(cbind, values)
    dimnames(result) <- list(rownames(block), names(values))
    result
  })
}

deconv_shared_features <- function(spatial, reference) {
  disk_row_sums(spatial) > 0 & disk_row_sums(reference) > 0
}

deconv_native <- function() {
  Rcpp::Module("scop_native", PACKAGE = "scop")
}

deconv_marker_means <- function(x, labels) {
  result <- deconv_native()$deconv_means(
    count_block_reader(x),
    as.integer(labels),
    nlevels(labels),
    nrow(x)
  )
  dimnames(result) <- list(rownames(x), rep(levels(labels), 2L))
  result
}
