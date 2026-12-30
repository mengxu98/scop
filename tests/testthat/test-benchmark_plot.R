brute_force_max_assignment <- function(mat) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  n <- max(nr, nc)
  padded <- matrix(0, nrow = n, ncol = n)
  padded[seq_len(nr), seq_len(nc)] <- mat
  best <- -Inf
  permute <- function(idx, used, acc) {
    if (idx > n) {
      if (acc > best) {
        best <<- acc
      }
      return(invisible(NULL))
    }
    for (j in seq_len(n)) {
      if (!used[j]) {
        used[j] <- TRUE
        permute(idx + 1L, used, acc + padded[idx, j])
        used[j] <- FALSE
      }
    }
  }
  permute(1L, rep(FALSE, n), 0)
  best
}

make_spatial_visium_benchmark <- function() {
  data("visium_human_pancreas_sub", package = "scop", envir = environment())
  vis <- visium_human_pancreas_sub
  spots <- colnames(vis)
  truth <- as.character(vis$coda_label)
  keep_domains <- c("acini", "collagen", "islets", "smooth muscle")
  truth[!truth %in% keep_domains] <- "collagen"

  set.seed(42)
  pred_a <- truth
  flip_a <- sample(seq_along(spots), 90L)
  pred_a[flip_a] <- "collagen"
  perm_a <- c(
    acini = "C3",
    collagen = "C1",
    islets = "C4",
    `smooth muscle` = "C2"
  )
  pred_a_raw <- unname(perm_a[pred_a])

  pred_b <- truth
  flip_b <- sample(seq_along(spots), 260L)
  pred_b[flip_b] <- "smooth muscle"
  perm_b <- c(
    acini = "D2",
    collagen = "D4",
    islets = "D1",
    `smooth muscle` = "D3"
  )
  pred_b_raw <- unname(perm_b[pred_b])
  pred_b_raw[seq_len(15L)] <- "D5"
  pred_b_raw[16:25] <- NA_character_

  m_a <- benchmark_compute_metrics(pred_a_raw, truth)
  valid_b <- !is.na(pred_b_raw)
  m_b <- benchmark_compute_metrics(pred_b_raw[valid_b], truth[valid_b])

  summary_df <- data.frame(
    method = c("BayesSpace", "BANKSY"),
    ARI = c(m_a[["ARI"]], m_b[["ARI"]]),
    NMI = c(m_a[["NMI"]], m_b[["NMI"]]),
    purity = c(m_a[["purity"]], m_b[["purity"]]),
    runtime_s = c(1.8, 14.5),
    baseline_memory_mb = c(90, 120),
    peak_memory_mb = c(210, 960),
    memory_delta_mb = c(120, 840),
    n_evaluated = c(length(spots), sum(valid_b)),
    n_clusters = c(4L, 5L),
    status = c("success", "success"),
    error = c("", ""),
    stringsAsFactors = FALSE
  )
  metric_names <- c("ARI", "NMI", "purity", "runtime_s", "peak_memory_mb")
  metrics_df <- do.call(
    rbind,
    lapply(seq_len(nrow(summary_df)), function(i) {
      data.frame(
        method = summary_df$method[[i]],
        metric = metric_names,
        value = unlist(summary_df[i, metric_names], use.names = FALSE),
        workflow = "SpatialDomain",
        category = c(
          "quality",
          "quality",
          "quality",
          "efficiency",
          "efficiency"
        ),
        direction = c("higher", "higher", "higher", "lower", "lower"),
        status = "success",
        stringsAsFactors = FALSE
      )
    })
  )
  predictions <- rbind(
    data.frame(
      spot_id = spots,
      gold_standard = truth,
      method = "BayesSpace",
      prediction = pred_a_raw,
      stringsAsFactors = FALSE
    ),
    data.frame(
      spot_id = spots,
      gold_standard = truth,
      method = "BANKSY",
      prediction = pred_b_raw,
      stringsAsFactors = FALSE
    )
  )
  res <- new_benchmark_result(
    task = "spatial_domain",
    summary = summary_df,
    metrics = metrics_df,
    predictions = predictions,
    parameters = list(metrics = c("ARI", "NMI", "purity"))
  )
  list(srt = vis, result = res)
}

test_that("pure-R Hungarian assignment matches brute-force optimum on square and rectangular matrices", {
  set.seed(123)
  dims <- list(c(3L, 3L), c(4L, 4L), c(5L, 5L), c(5L, 3L), c(3L, 5L), c(6L, 4L))
  for (d in dims) {
    for (rep_i in seq_len(5L)) {
      mat <- matrix(
        sample(0:50, d[1] * d[2], replace = TRUE),
        nrow = d[1],
        ncol = d[2]
      )
      assign_idx <- benchmark_hungarian_assign(mat)
      expect_length(assign_idx, d[1])
      matched <- which(!is.na(assign_idx))
      expect_false(anyDuplicated(assign_idx[matched]) > 0L)
      got <- if (length(matched) == 0L) {
        0
      } else {
        sum(mat[cbind(matched, assign_idx[matched])])
      }
      expected <- brute_force_max_assignment(mat)
      expect_equal(got, expected)
    }
  }
})

test_that("benchmark_align_labels preserves extra unmatched clusters and NA spots", {
  truth <- c("L1", "L1", "L1", "L2", "L2", "L2", "L3", "L3", "L3")
  pred <- c("C9", "C9", "C9", "C2", "C2", "C7", "C4", "C4", NA_character_)
  al_one <- benchmark_align_labels(pred, truth, mode = "one_to_one")
  expect_identical(al_one$aligned[1:3], rep("L1", 3))
  expect_identical(al_one$aligned[4:5], rep("L2", 2))
  expect_identical(al_one$aligned[6], "Cluster C7")
  expect_identical(al_one$aligned[7:8], rep("L3", 2))
  expect_true(is.na(al_one$aligned[9]))
  expect_identical(al_one$extra_levels, "Cluster C7")

  al_many <- benchmark_align_labels(pred, truth, mode = "many_to_one")
  expect_identical(al_many$aligned[6], "L2")
})

test_that("BenchmarkPlot renders SpatialSpotPlot-aligned spatial and agreement diagnostics", {
  fixture <- make_spatial_visium_benchmark()
  p_sp <- BenchmarkPlot(
    data = fixture$result,
    object = fixture$srt,
    plot_type = "spatial",
    overlay_image = TRUE
  )
  expect_s3_class(p_sp, "patchwork")
  expect_true(is.list(attr(p_sp, "label_alignment")))
  expect_true(all(
    c("BayesSpace", "BANKSY") %in% names(attr(p_sp, "label_alignment"))
  ))

  p_sp_list <- BenchmarkPlot(
    data = fixture$result,
    object = fixture$srt,
    plot_type = "spatial",
    overlay_image = TRUE,
    combine = FALSE
  )
  expect_true(is.list(p_sp_list))
  expect_named(p_sp_list, "spatial")

  p_ag <- BenchmarkPlot(
    data = fixture$result,
    object = fixture$srt,
    plot_type = "agreement",
    overlay_image = TRUE
  )
  expect_s3_class(p_ag, "patchwork")
  expect_no_error(ggplot2::ggplot_build(p_ag[[1]]))

  p_multi <- BenchmarkPlot(
    data = fixture$result,
    object = fixture$srt,
    plot_type = c("quality", "heatmap"),
    combine = FALSE
  )
  expect_named(p_multi, c("quality", "heatmap"))
  expect_s3_class(p_multi$quality, "ggplot")
  expect_s3_class(p_multi$heatmap, "ggplot")

  expect_error(
    BenchmarkPlot(fixture$result, plot_type = c("auto", "quality")),
    "cannot be combined"
  )
  expect_error(
    BenchmarkPlot(fixture$result, plot_type = "qual"),
    "Unsupported"
  )
  expect_error(
    BenchmarkPlot(fixture$result, plot_type = "spatial"),
    "require the spatial"
  )
})

test_that("BenchmarkPlot supports integration task with bar, heatmap, overview, and box views", {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(1:20, nrow = 2, dimnames = list(c("g1", "g2"), paste0("c", 1:10))),
      sparse = TRUE
    )
  )
  set.seed(7)
  srt$tech <- rep(c("A", "B"), each = 5)
  srt$celltype <- rep(c("alpha", "beta"), times = 5)
  srt$Uncorrected_tech_LISI <- stats::runif(10, 1.0, 1.4)
  srt$Harmony_tech_LISI <- stats::runif(10, 1.8, 2.0)
  srt$Uncorrected_celltype_LISI <- stats::runif(10, 1.0, 1.2)
  srt$Harmony_celltype_LISI <- stats::runif(10, 1.0, 1.3)
  res <- new_benchmark_result(
    task = "integration",
    summary = data.frame(
      method = c("Uncorrected", "Harmony"),
      status = c("success", "success"),
      overall = c(0.56, 0.81),
      bio = c(0.80, 0.84),
      batch = c(0.20, 0.77),
      runtime_s = c(0.4, 2.6),
      peak_memory_mb = c(NA_real_, NA_real_),
      error = c("", ""),
      stringsAsFactors = FALSE
    ),
    metrics = data.frame(
      method = rep(c("Uncorrected", "Harmony"), each = 4),
      metric = rep(
        c("iLISI", "cLISI", "batch_ASW_mixing", "celltype_ASW"),
        2
      ),
      category = rep(c("batch", "bio", "batch", "bio"), 2),
      value = c(1.2, 1.1, 0.35, 0.60, 1.85, 1.15, 0.78, 0.68),
      scaled = c(0.20, 0.90, 0.35, 0.80, 0.85, 0.85, 0.78, 0.84),
      direction = "higher",
      stringsAsFactors = FALSE
    ),
    artifacts = list(batch = "tech", celltype = "celltype"),
    runs = data.frame(
      method = c("Uncorrected", "Harmony"),
      status = c("success", "success"),
      runtime_s = c(0.4, 2.6),
      umap = c(NA_character_, NA_character_),
      stringsAsFactors = FALSE
    ),
    object = NULL,
    extra = list(batch = "tech", celltype = "celltype")
  )
  srt@tools$IntegrationBenchmark <- benchmark_strip_object(res)

  p_auto <- BenchmarkPlot(srt)
  expect_s3_class(p_auto, "ggplot")

  p_rt <- BenchmarkPlot(
    srt,
    plot_type = "bar",
    metrics = c("overall", "runtime_s")
  )
  expect_s3_class(p_rt, "ggplot")

  p_ov <- BenchmarkPlot(srt, plot_type = "overview")
  expect_s3_class(p_ov, "patchwork")

  p_multi <- BenchmarkPlot(
    srt,
    plot_type = c("bar", "heatmap", "box"),
    combine = FALSE
  )
  expect_named(p_multi, c("bar", "heatmap", "box"))

  p_legacy <- BenchmarkPlot(
    srt,
    plot_type = c("box", "scatter"),
    combine = FALSE
  )
  expect_named(p_legacy, c("box", "scatter"))

  p_legacy_eff <- BenchmarkPlot(srt, plot_type = "efficiency")
  expect_s3_class(p_legacy_eff, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_legacy_eff))
})

test_that("BenchmarkPlot handles negative metrics cleanly with per-facet zero lines", {
  summ <- data.frame(
    method = c("M1", "M2", "M3"),
    status = rep("success", 3),
    ARI = c(0.72, 0.18, -0.15),
    NMI = c(0.68, 0.34, 0.12),
    stringsAsFactors = FALSE
  )
  res <- new_benchmark_result(
    task = "spatial_domain",
    summary = summ,
    metrics = data.frame(
      method = rep(summ$method, 2),
      metric = rep(c("ARI", "NMI"), each = 3),
      value = c(summ$ARI, summ$NMI),
      direction = "higher",
      stringsAsFactors = FALSE
    ),
    runs = data.frame(
      method = summ$method,
      status = summ$status,
      runtime_s = c(1, 2, 3),
      stringsAsFactors = FALSE
    )
  )
  p <- BenchmarkPlot(res, plot_type = "bar", metrics = c("ARI", "NMI"))
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_equal(p$data$label_hjust[p$data$value < 0], 1.12)
  expect_true(all(p$data$label_hjust[p$data$value >= 0] == -0.12))
})
