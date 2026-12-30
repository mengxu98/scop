doublet_features <- function(counts, nfeatures) {
  if (matrix_value_issue(counts) != 0L) {
    stop("Expected finite non-negative counts.")
  }
  if (any(disk_col_sums(counts) < 200)) {
    warning("Some cells have fewer than 200 counts.")
  }
  if (length(nfeatures) > 1L) {
    if (
      !is.character(nfeatures) ||
        anyDuplicated(nfeatures) ||
        !all(nfeatures %in% rownames(counts))
    ) {
      stop("Invalid doublet feature names.")
    }
    genes <- nfeatures
  } else {
    if (
      length(nfeatures) != 1L ||
        !is.numeric(nfeatures) ||
        !is.finite(nfeatures) ||
        nfeatures < 2 ||
        nfeatures %% 1 != 0
    ) {
      stop("Expected at least two features.")
    }
    genes <- if (nfeatures < nrow(counts)) {
      order(disk_row_sums(counts) / ncol(counts), decreasing = TRUE)[seq_len(
        nfeatures
      )]
    }
  }
  disk_ensure_dgc(counts, features = genes)
}

doublet_simulate <- function(x, n, halfSize, resamp, trim.q) {
  depth <- Matrix::colSums(x)
  bounds <- stats::quantile(depth, sort(trim.q))
  pool <- which(depth > 0 & depth >= bounds[1L] & depth <= bounds[2L])
  size <- length(pool)
  if (size < 2L || !is.finite(n) || n < 1 || n > .Machine$integer.max / 2) {
    stop("Insufficient cells to simulate doublets.")
  }
  if (as.double(size)^2 <= n) {
    pairs <- as.matrix(expand.grid(seq_len(size), seq_len(size)))
  } else {
    pairs <- matrix(sample.int(size, 2 * n, replace = 2 * n >= size), ncol = 2L)
  }
  pairs <- pairs[pairs[, 1L] != pairs[, 2L], , drop = FALSE]
  total <- nrow(pairs)
  if (total < 2L) {
    stop("Too few distinct doublet pairs.")
  }
  artificial <- x[, pool[pairs[, 1L]], drop = FALSE] +
    x[, pool[pairs[, 2L]], drop = FALSE]
  half <- sample.int(total, ceiling(halfSize * total))
  draw <- if (resamp == halfSize) {
    half
  } else {
    sample.int(total, ceiling(resamp * total))
  }
  artificial@x <- Rcpp::Module("scop_native", PACKAGE = "scop")$resample(
    artificial@p,
    artificial@x,
    half,
    draw
  )
  artificial <- if (resamp > 0) Matrix::drop0(artificial) else round(artificial)
  colnames(artificial) <- paste0("rDbl.", seq_len(total))
  artificial
}

doublet_cxds <- function(x, real) {
  threshold <- 1
  if (length(x@x) > length(x) / 2) {
    freq <- Matrix::rowMeans(x > 0)
    x <- x[utils::head(order(freq), 500L), , drop = FALSE]
    threshold <- max(1, stats::quantile(x@x, mean(freq) / 2))
  }
  binary <- x >= threshold
  freq <- Matrix::rowMeans(binary)
  if (length(freq) > 500L) {
    keep <- order(freq * (1 - freq), decreasing = TRUE)[seq_len(500L)]
    binary <- binary[keep, , drop = FALSE]
    freq <- freq[keep]
  }
  score <- cxds_quadratic(binary, freq, real)
  if (all(score == 0)) {
    return(integer(ncol(x)))
  }
  score <- score - min(score)
  names(score) <- colnames(x)
  score / max(score)
}

cxds_quadratic <- function(binary, freq, real, scaled = TRUE) {
  sparse <- Matrix::drop0(binary)
  observed <- Rcpp::Module("scop_native", PACKAGE = "scop")$discordance(
    sparse@p,
    sparse@i,
    nrow(sparse),
    real
  )
  p <- outer(freq, 1 - freq)
  upper <- upper.tri(p)
  penalty <- matrix(0, nrow(p), ncol(p))
  penalty[upper] <- stats::pbinom(
    observed[upper] - 1,
    real,
    (p + t(p))[upper],
    lower.tail = FALSE,
    log.p = TRUE
  )
  penalty <- penalty + t(penalty)
  if (all(penalty == 0)) {
    return(numeric(ncol(binary)))
  }
  infinite <- is.infinite(penalty)
  if (!scaled && any(infinite)) {
    return(-Matrix::colSums(binary * (penalty %*% binary)))
  }
  if (any(infinite)) {
    penalty[infinite] <- min(penalty[!infinite])
  }
  Rcpp::Module("scop_native", PACKAGE = "scop")$quadratic(
    sparse@p,
    sparse@i,
    penalty
  )
}

doublet_neighbors <- function(pca, real, k) {
  threads <- max(
    1L,
    min(4L, normalize_thread_count(Sys.getenv("OMP_NUM_THREADS", "1")))
  )
  knn <- suppressWarnings(BiocNeighbors::findKNN(
    as.matrix(pca),
    max(k),
    num.threads = threads,
    BNPARAM = if (utils::packageVersion("scDblFinder") < "1.28.0") {
      BiocNeighbors::AnnoyParam()
    }
  ))
  data <- Rcpp::Module("scop_native", PACKAGE = "scop")$neighbors(
    knn$index,
    knn$distance,
    as.integer(k),
    real
  )
  type <- factor(
    seq_len(nrow(pca)) > real,
    levels = c(FALSE, TRUE),
    labels = c("real", "doublet")
  )
  tab <- data.frame(type = type, data[1:5], row.names = rownames(pca))
  for (i in seq_along(k)) {
    tab[[paste0("ratio.k", k[i])]] <- data$ratio[, i]
  }
  tab
}

doublet_boost <- function(
  x,
  labels,
  keep,
  nrounds,
  max_depth,
  metric,
  threads
) {
  params <- list(
    objective = "binary:logistic",
    max_depth = max_depth,
    tree_method = "exact",
    eval_metric = metric,
    eta = 0.3,
    nthread = threads
  )
  train <- xgboost::xgb.DMatrix(x[keep, , drop = FALSE], label = labels[keep])
  if (nrounds <= 1) {
    cv <- xgboost::xgb.cv(
      params = c(params, list(subsample = 0.75)),
      data = train,
      nrounds = 200L,
      nfold = 5L,
      early_stopping_rounds = 2L,
      verbose = FALSE
    )
    best <- cv$best_iteration %||% cv$early_stop$best_iteration
    if (length(best) != 1L) {
      stop("Cannot determine XGBoost cross-validation iteration.")
    }
    if (nrounds > 0) {
      log <- cv$evaluation_log
      loss <- log[[grep("^test.+mean$", names(log))]]
      spread <- log[[grep("^test.+std$", names(log))]]
      best <- which(loss <= loss[best] + nrounds * spread[best])[1L]
    }
    nrounds <- best
  }
  model <- xgboost::xgb.train(
    params = params,
    data = train,
    nrounds = nrounds,
    verbose = 0L
  )
  stats::predict(model, x)
}

doublet_classify <- function(
  tab,
  pcs,
  score,
  iter,
  dbr,
  dbr.sd,
  dbr.per1k,
  nrounds,
  max_depth,
  metric,
  removeUnidentifiable,
  unident.th,
  BPPARAM
) {
  if (utils::packageVersion("scDblFinder") >= "1.28.0") {
    classify <- get_namespace_fun("scDblFinder", ".scDblscore")
    if (!is.function(classify)) {
      stop("Unsupported scDblFinder classifier.")
    }
    result <- classify(
      S4Vectors::DataFrame(tab),
      scoreType = score,
      addVals = pcs,
      threshold = TRUE,
      dbr = dbr,
      dbr.sd = dbr.sd,
      nrounds = nrounds,
      dbr.per1k = dbr.per1k,
      max_depth = max_depth,
      iter = iter,
      verbose = FALSE,
      metric = metric,
      filterUnidentifiable = removeUnidentifiable,
      unident.th = unident.th
    )
    return(as.data.frame(result))
  }
  real <- tab$type == "real"
  if (is.null(dbr.sd)) {
    dbr.sd <- 0.025 + 0.3 * (dbr %||% (dbr.per1k * sum(real) / 1000))
  }
  cutoff <- function(data, stringency) {
    scDblFinder::doubletThresholding(
      data,
      dbr = dbr,
      dbr.sd = dbr.sd,
      dbr.per1k = dbr.per1k,
      stringency = stringency
    )
  }
  if (score == "weighted") {
    tab$score <- tab$weighted
  } else {
    ratios <- grep("^ratio[.]k", names(tab), value = TRUE)
    fields <- c(
      "weighted",
      "distanceToNearestReal",
      ratios,
      "lsizes",
      "nfeatures",
      "nAbove2",
      "cxds_score"
    )
    x <- cbind(as.matrix(tab[, fields, drop = FALSE]), pcs)
    ratio <- tab[[utils::tail(ratios, 1L)]]
    tab$score <- (tab$cxds_score + ratio / max(ratio)) / 2
    for (iteration in seq_len(iter)) {
      omit <- real & tab$score > cutoff(tab, 0.7)
      if (sum(omit) > sum(real) / 3) {
        omit[] <- FALSE
        omit[utils::head(
          order(!real, -tab$score),
          floor(sum(real) * 0.2)
        )] <- TRUE
      }
      if (removeUnidentifiable) {
        low <- !real & tab$score < unident.th
        if (sum(low) > sum(!real) / 4) {
          low[] <- FALSE
          low[utils::head(
            order(real, tab$score),
            floor(sum(!real) * 0.1)
          )] <- TRUE
        }
        omit <- omit | low
      }
      if (!any(omit)) {
        break
      }
      tab$score <- doublet_boost(
        x,
        as.integer(!real),
        !omit,
        nrounds,
        max_depth,
        metric,
        BiocParallel::bpnworkers(BPPARAM)
      )
    }
    tab$include.in.training <- !omit
  }
  threshold <- cutoff(tab, 0.5)
  tab$class <- ifelse(tab$score >= threshold, "doublet", "singlet")
  attr(tab, "threshold") <- threshold
  tab
}

doublet_native <- function(
  counts,
  dbr,
  nfeatures = 1352,
  artificialDoublets = NULL,
  dims = 20,
  k = NULL,
  includePCs = 19,
  halfSize = 0.25,
  resamp = 0.25,
  trim.q = c(0.05, 0.95),
  iter = 3,
  nrounds = 0.25,
  max_depth = 4,
  dbr.sd = NULL,
  dbr.per1k = 0.008,
  metric = "logloss",
  unident.th = 0.2,
  removeUnidentifiable = TRUE,
  score = "xgb",
  processing = "default",
  BPPARAM = BiocParallel::SerialParam(),
  ...
) {
  if (...length()) {
    stop("Unsupported doublet options. Use backend = 'r' for custom models.")
  }
  if (
    !is.numeric(iter) ||
      length(iter) != 1L ||
      !is.finite(iter) ||
      iter < 1 ||
      iter %% 1 != 0
  ) {
    stop("iter must be a positive integer.")
  }
  nrounds <- nrounds %||% 0
  if (
    !is.numeric(nrounds) ||
      length(nrounds) != 1L ||
      !is.finite(nrounds) ||
      nrounds < 0
  ) {
    stop("Invalid nrounds.")
  }
  score <- match.arg(score, c("xgb", "weighted"))
  processing <- match.arg(processing, c("default", "rawPCA", "normFeatures"))
  for (value in list(dbr, dbr.sd, dbr.per1k, halfSize, resamp)) {
    if (
      !is.null(value) &&
        (!is.numeric(value) ||
          length(value) != 1L ||
          !is.finite(value) ||
          value < 0 ||
          value > 1)
    ) {
      stop("Expected a probability in [0, 1].")
    }
  }
  stopifnot(length(trim.q) == 2L, length(resamp) == 1L, length(halfSize) == 1L)
  if (!BiocParallel::bpisup(BPPARAM)) {
    BiocParallel::bpstart(BPPARAM)
    on.exit(BiocParallel::bpstop(BPPARAM))
  }
  real <- ncol(counts)
  if (real < 100) {
    warning("Doublet calling may be unreliable below 100 cells.")
  }
  if (is.null(k)) {
    maximum <- max(25, ceiling(sqrt(real / 2)))
    k <- unique(pmin(c(3, 10, 15, 20, 25, 50, maximum), maximum))
  } else {
    k <- k[k <= ceiling(real / 2)]
  }
  if (!length(k) || any(!is.finite(k) | k < 2 | k %% 1 != 0)) {
    stop("Invalid k.")
  }
  x <- doublet_features(counts, nfeatures)
  n <- artificialDoublets %||% min(25000, max(1500, ceiling(0.8 * real)))
  if (
    !is.numeric(n) ||
      length(n) != 1L ||
      !is.finite(n) ||
      n <= 0 ||
      (n > 2 && n %% 1 != 0)
  ) {
    stop("Invalid artificialDoublets.")
  }
  if (n <= 2) {
    n <- min(25000, ceiling(n * real))
  }
  simulated <- doublet_simulate(x, n, halfSize, resamp, trim.q)
  e <- cbind(x, simulated)
  cxds <- doublet_cxds(e, real)
  normalized <- if (
    processing == "normFeatures" ||
      (processing == "default" && ncol(e) <= 50000L)
  ) {
    scuttle::normalizeCounts(e)
  } else {
    e
  }
  pca <- if (processing == "normFeatures") {
    as.matrix(Matrix::t(normalized))
  } else {
    scater::calculatePCA(
      normalized,
      ncomponents = dims %||% 20,
      subset_row = seq_len(nrow(e)),
      ntop = nrow(e),
      BSPARAM = BiocSingular::IrlbaParam()
    )
  }
  if (is.list(pca)) {
    pca <- pca$x
  }
  rownames(pca) <- colnames(e)
  tab <- doublet_neighbors(pca, real, k)
  tab$lsizes <- Matrix::colSums(e)
  tab$nfeatures <- Matrix::colSums(e > 0)
  tab$nAbove2 <- Matrix::colSums(e > 2)
  tab$src <- factor(tab$type, labels = c("real", "artificial"))
  tab$cxds_score <- cxds
  tab$include.in.training <- TRUE
  if (length(includePCs) == 1L) {
    includePCs <- seq_len(includePCs)
  }
  doublet_classify(
    tab,
    pca[, includePCs[includePCs < ncol(pca)], drop = FALSE],
    score,
    iter,
    dbr,
    dbr.sd,
    dbr.per1k,
    nrounds,
    max_depth,
    metric,
    removeUnidentifiable,
    unident.th,
    BPPARAM
  )
}

doublet_split <- function(
  counts,
  captures,
  dbr,
  atac = FALSE,
  BPPARAM = BiocParallel::SerialParam(),
  ...
) {
  if (
    length(captures) != ncol(counts) ||
      anyNA(captures) ||
      any(!nzchar(as.character(captures)))
  ) {
    stop("Invalid capture IDs.")
  }
  groups <- split(seq_len(ncol(counts)), as.factor(captures), drop = TRUE)
  args <- list(...)
  if (identical(args$multiSampleMode, "split")) {
    args$multiSampleMode <- NULL
  }
  if (
    length(args) &&
      (is.null(names(args)) ||
        any(!nzchar(names(args))) ||
        anyDuplicated(names(args)))
  ) {
    stop("Use named arguments for split captures.")
  }
  args[c("iter", "nrounds", "max_depth", "metric")] <- NULL
  if (!BiocParallel::bpisup(BPPARAM)) {
    BiocParallel::bpstart(BPPARAM)
    on.exit(BiocParallel::bpstop(BPPARAM))
  }
  parts <- BiocParallel::bplapply(
    groups,
    function(idx) {
      x <- disk_slice_view(counts, cells = idx)
      if (atac) {
        dims <- args$dims %||% 20L
        if (length(dims) == 1L) {
          dims <- seq_len(dims)[-1L]
        }
        x <- aggregate_atac_counts(x, dims, args$nfeatures)
      }
      model <- do.call(doublet_native, c(list(counts = x, dbr = dbr), args))
      model[
        colnames(x),
        c("score", "class", "weighted", "cxds_score"),
        drop = FALSE
      ]
    },
    BPPARAM = BPPARAM
  )
  out <- do.call(rbind, unname(parts))[colnames(counts), , drop = FALSE]
  out$sample <- as.factor(as.character(captures))
  out$class <- factor(out$class, levels = c("singlet", "doublet"))
  out[, c("sample", "class", "score", "weighted", "cxds_score"), drop = FALSE]
}
