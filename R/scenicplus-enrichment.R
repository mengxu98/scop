motif_roc_threshold <- function(fg, bg) {
  fg <- fg[fg > 0]
  bg <- bg[bg > 0]
  if (!length(fg) || !length(bg)) {
    return(Inf)
  }
  x <- c(fg, bg)
  idx <- order(x, decreasing = TRUE)
  last <- which(!duplicated(x[idx], fromLast = TRUE))
  tp <- cumsum(idx <= length(fg))[last]
  fp <- last - tp
  keep <- if (length(last) > 2L) {
    c(
      TRUE,
      diff(tp, differences = 2L) != 0 | diff(fp, differences = 2L) != 0,
      TRUE
    )
  } else {
    rep(TRUE, length(last))
  }
  gain <- tp[keep] / length(fg) - fp[keep] / length(bg)
  c(Inf, x[idx[last[keep]]])[which.max(c(0, gain))]
}

motif_enrichment <- function(prior) {
  dem <- !is.null(prior[["scores"]])
  if (
    dem == !is.null(prior[["rankings"]]) ||
      !is.null(prior[["hits"]]) ||
      !is.null(prior[["pfm"]])
  ) {
    stop("Supply one motif database.")
  }
  x <- if (dem) prior[["scores"]] else prior[["rankings"]]
  ids <- colnames(x)
  regions <- rownames(x)
  valid <- function(v) {
    is.character(v) &&
      length(v) &&
      !anyNA(v) &&
      all(nzchar(v)) &&
      !anyDuplicated(v)
  }
  fg <- prior[["foreground"]]
  bg <- if (dem) prior[["background"]]
  feather <- is.character(x) && length(x) == 1L
  if (feather) {
    if (!valid(fg) || (dem && !valid(bg)) || length(intersect(fg, bg))) {
      stop("Supply unique disjoint region IDs.")
    }
    folder <- tempfile("scop-motifs-")
    if (!dir.create(folder)) {
      stop("Cannot create temporary motif directory.")
    }
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    regions <- c(fg, bg)
    db <- motif_feather(x, regions, prior[["motifs"]], folder)
    ids <- db$ids
  }
  if (
    !valid(ids) ||
      !valid(regions) ||
      !valid(fg) ||
      (dem && !valid(bg)) ||
      length(intersect(fg, bg)) ||
      !all(c(fg, bg) %in% regions)
  ) {
    stop(
      "Supply unique motif and region IDs and disjoint, matched region sets."
    )
  }
  rows <- match(c(fg, bg), regions)
  width <- max(1L, min(128L, floor(2^20 / length(rows))))
  blocks <- function(i) split(i, ceiling(seq_along(i) / width))
  read <- if (feather) {
    db$read
  } else {
    function(i) as.matrix(x[rows, i, drop = FALSE])
  }
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  if (dem) {
    disk <- is_disk_matrix(x)
    full <- disk && nrow(x) <= 4 * length(rows)
    if (full) {
      width <- min(width, 64L)
    }
    selected <- if (full) NULL else sort(rows)
    positions <- if (full) rows else match(rows, selected)
    saved <- new.env(parent = emptyenv())
    capacity <- floor(2^19 / length(rows))
    s <- matrix(0, 3L, length(ids))
    for (i in blocks(seq_along(ids))) {
      block <- if (disk) {
        disk_ensure_dgc(x, features = selected, cells = i)
      } else if (feather) {
        read(i)
      } else {
        as.matrix(x[selected, i, drop = FALSE])
      }
      part <- kernel$dem_statistics(block, length(fg), positions)
      s[, i] <- part
      candidates <- which(
        abs(part[3, ]) >= stats::qnorm(0.975) &
          part[1, ] >= 0 &
          part[1, ] >= 2 * part[2, ]
      )
      if (capacity > 0 && length(candidates)) {
        for (j in utils::head(candidates, capacity)) {
          saved[[as.character(i[j])]] <- as.numeric(block[positions, j])
          capacity <- capacity - 1L
        }
      }
    }
    ratios <- (s[1, ] + 1e-12) / (s[2, ] + 1e-12)
    ratios[which(ratios < 0)] <- NaN
    tab <- data.frame(
      Log2FC = log2(ratios),
      Adjusted_pval = stats::p.adjust(2 * stats::pnorm(-abs(s[3, ])), "BH"),
      Mean_fg = s[1, ],
      Mean_bg = s[2, ],
      row.names = ids
    )
    pick <- which(
      tab$Adjusted_pval <= 0.05 & tab$Log2FC >= 1 & tab$Mean_fg >= 0
    )
    pick <- pick[order(-tab$Log2FC[pick], tab$Adjusted_pval[pick])]
  } else {
    total <- if (feather) db$total else prior[["total_regions"]] %||% nrow(x)
    if (
      length(total) != 1L ||
        !is.numeric(total) ||
        !is.finite(total) ||
        total < length(regions) ||
        total > .Machine$integer.max ||
        total != floor(total)
    ) {
      stop("Invalid total_regions for the ranking database.")
    }
    limit <- floor(total * 0.05)
    cutoff <- round(total * 0.005)
    if (cutoff < 1) {
      stop("Ranking database too small for cisTarget AUC.")
    }
    delta <- matrix(0, limit, 2L)
    auc <- numeric(length(ids))
    for (i in blocks(seq_along(ids))) {
      part <- kernel$recovery_moments(read(i), total, limit, cutoff)
      delta <- delta + part$delta
      auc[i] <- part$auc
    }
    mu <- cumsum(delta[, 1]) / length(ids)
    baseline <- mu + 2 * sqrt(pmax(0, cumsum(delta[, 2]) / length(ids) - mu^2))
    spread <- sqrt(mean((auc - mean(auc))^2))
    nes <- if (spread > 0) (auc - mean(auc)) / spread else rep(0, length(ids))
    tab <- data.frame(NES = nes, AUC = auc, row.names = ids)
    pick <- which(nes >= 3)
    pick <- pick[order(-nes[pick])]
  }
  tab <- tab[pick, , drop = FALSE]
  hits <- vector("list", length(pick))
  threshold <- numeric(length(pick))
  for (i in blocks(seq_along(pick))) {
    cached <- if (dem) {
      vapply(
        pick[i],
        function(k) exists(as.character(k), saved, inherits = FALSE),
        logical(1)
      )
    } else {
      rep(FALSE, length(i))
    }
    missing <- which(!cached)
    if (length(missing)) {
      mat <- read(pick[i[missing]])
    }
    for (j in seq_along(i)) {
      v <- if (cached[j]) {
        saved[[as.character(pick[i[j]])]]
      } else {
        mat[, match(j, missing)]
      }
      if (dem) {
        f <- seq_along(fg)
        threshold[i[j]] <- motif_roc_threshold(v[f], v[-f])
        hits[[i[j]]] <- which(v[f] > threshold[i[j]])
      } else {
        curve <- cumsum(tabulate(v[v < limit] + 1, nbins = limit))
        threshold[i[j]] <- which.max(curve - baseline) - 1L
        hits[[i[j]]] <- which(v <= threshold[i[j]])
      }
    }
  }
  tab[[if (dem) "Motif_hit_thr" else "Rank_at_max"]] <- threshold
  tab$Motif_hits <- lengths(hits)
  h <- Matrix::sparseMatrix(
    i = as.integer(unlist(hits)),
    j = rep(seq_along(pick), lengths(hits)),
    x = rep(1, sum(lengths(hits))),
    dims = c(length(fg), length(pick)),
    dimnames = list(fg, ids[pick])
  )
  map <- prior[["regions_to_db"]]
  if (!is.null(map)) {
    if (
      !is.data.frame(map) ||
        !all(c("Target", "Query") %in% names(map)) ||
        anyNA(map[c("Target", "Query")])
    ) {
      stop("Expected Target and Query region mapping.")
    }
    map <- unique(map[map$Query %in% fg, c("Target", "Query")])
    target <- unique(as.character(map$Target))
    if (!length(target)) {
      stop("No matching database regions.")
    }
    links <- Matrix::sparseMatrix(
      i = match(map$Target, target),
      j = match(map$Query, fg),
      x = 1,
      dims = c(length(target), length(fg)),
      dimnames = list(target, fg)
    )
    h <- links %*% h
    h@x[] <- 1
  }
  list(hits = h, statistics = tab, motif_to_tf = prior[["motif_to_tf"]])
}
