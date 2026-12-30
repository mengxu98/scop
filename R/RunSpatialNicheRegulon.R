#' @title Spatially calibrated niche-regulon coupling
#'
#' @md
#' @description
#' Test whether local physical-distance ligand exposure `E_il(h)` interacts
#' with receiver receptor expression `R_ik` to explain intracellular
#' downstream regulon activity `Y_ir` beyond tissue confounders (cell type,
#' local neighborhood composition, anatomical layer, sequencing depth, donor),
#' calibrated via exact Freedman-Lane spatial-block residual permutations
#' strictly within `(slice, stratum)` groups and matched annular far-field
#' control exposures.
#'
#' @param coords Numeric matrix (`n_cells x 2`) of physical spatial coordinates
#'   with unique non-null rownames identifying cells/spots.
#' @param ligand_expr Numeric matrix (`n_cells x n_lr`) of ligand expression
#'   with rownames identical to `rownames(coords)`.
#' @param receptor_expr Numeric matrix (`n_cells x n_lr`) of receiver receptor
#'   expression with rownames identical to `rownames(coords)`.
#' @param regulon_activity Numeric matrix (`n_cells x n_reg`) of downstream
#'   regulon activities (computed strictly excluding LR genes) with rownames
#'   identical to `rownames(coords)`.
#' @param cell_type Factor/character vector of cell/spot types (no `NA`).
#' @param radii Numeric vector of physical Gaussian exposure length scales `h`.
#' @param far_range Length-2 numeric vector `c(far_inner, far_outer)`. Defaults
#'   to `c(3 * max(radii), 6 * max(radii))`.
#' @param slice Optional factor/character vector of tissue slice IDs (no `NA`).
#'   KD-tree neighborhoods and permutation blocks never cross slice boundaries.
#' @param confounders Optional numeric matrix (`n_cells x p`) of confounders.
#' @param stratum Optional factor/character vector of permutation strata (no
#'   `NA`), e.g., cortical layers.
#' @param block_size Target number of spatially contiguous cells per equal-size
#'   exchangeable block within each `(slice, stratum)` group. When `NULL`,
#'   automatically chosen as `max(4L, floor(sqrt(median_group_size)))`.
#' @param pairs Optional data frame with columns `lr` and `regulon`.
#' @param include_local_comp Whether to append local neighborhood cell-type
#'   composition from each radius to confounders, default `TRUE`.
#' @param include_spatial_basis Whether to append per-slice 2D discrete cosine
#'   transform (DCT) smooth spatial eigenmodes (`cos(pi*m*u)*cos(pi*k*v)` for
#'   `1 <= m + k <= spatial_basis_order`) to confounders to absorb macro-scale
#'   spatially autocorrelated tissue fields, default `TRUE`.
#' @param spatial_basis_order Maximum total frequency order of the 2D DCT
#'   spatial eigenmodes when `include_spatial_basis = TRUE`, default `5L`
#'   (20 smooth 2D spatial modes per slice).
#' @param contrast_mode `"local_diff"` (default) tests the local paracrine
#'   excess `E_near(h) - E_far` (canceling smooth macro-tissue fields while
#'   retaining short-range paracrine peaks); `"raw"` tests raw `E_near(h)`.
#' @param drop_isolated Whether to exclude cells with 0 near neighbors from
#'   regression testing, default `TRUE`.
#' @param n_perm Number of Freedman-Lane spatial-block permutations, default
#'   `200L`.
#' @param seed Random seed.
#' @param cores Number of OpenMP threads (`NULL` uses scop default).
#'
#' @return A list with `results` (including per-radius and global BH-FDR), and
#'   `diagnostics` (isolated cell counts, exchangeable block counts, neighbor
#'   coverage).
#' @export
RunSpatialNicheRegulon <- function(
  coords,
  ligand_expr,
  receptor_expr,
  regulon_activity,
  cell_type,
  radii,
  far_range = NULL,
  slice = NULL,
  confounders = NULL,
  stratum = NULL,
  block_size = NULL,
  pairs = NULL,
  include_local_comp = TRUE,
  include_spatial_basis = TRUE,
  spatial_basis_order = 5L,
  contrast_mode = c("local_diff", "raw"),
  drop_isolated = TRUE,
  n_perm = 200L,
  seed = 42L,
  cores = NULL
) {
  contrast_mode <- match.arg(contrast_mode)
  coords <- as.matrix(coords)
  ligand_expr <- as.matrix(ligand_expr)
  receptor_expr <- as.matrix(receptor_expr)
  regulon_activity <- as.matrix(regulon_activity)
  n <- nrow(coords)
  if (
    ncol(coords) != 2L ||
      nrow(ligand_expr) != n ||
      nrow(receptor_expr) != n ||
      nrow(regulon_activity) != n ||
      ncol(ligand_expr) != ncol(receptor_expr)
  ) {
    log_message(
      "RunSpatialNicheRegulon: input dimension mismatch",
      message_type = "error"
    )
  }

  # Strict cell-ID alignment contract: all 4 matrices MUST have unique identical cell rownames
  rn_list <- list(
    rownames(coords),
    rownames(ligand_expr),
    rownames(receptor_expr),
    rownames(regulon_activity)
  )
  has_rn <- vapply(rn_list, function(z) !is.null(z), logical(1))
  if (!all(has_rn)) {
    log_message(
      "RunSpatialNicheRegulon: coords, ligand_expr, receptor_expr, and regulon_activity must all have non-null cell rownames",
      message_type = "error"
    )
  }
  ref_rn <- rn_list[[1]]
  if (anyDuplicated(ref_rn) || anyNA(ref_rn) || any(!nzchar(ref_rn))) {
    log_message(
      "RunSpatialNicheRegulon: cell rownames must be unique and non-missing",
      message_type = "error"
    )
  }
  for (k in 2:4) {
    if (!identical(ref_rn, rn_list[[k]])) {
      log_message(
        "RunSpatialNicheRegulon: cell rownames do not match in identical order across inputs",
        message_type = "error"
      )
    }
  }

  if (
    length(cell_type) != n ||
      anyNA(cell_type) ||
      any(!nzchar(as.character(cell_type)))
  ) {
    log_message(
      "RunSpatialNicheRegulon: cell_type must have length n with no NA or empty strings",
      message_type = "error"
    )
  }
  ct_fac <- factor(as.character(cell_type))
  ct_id <- as.integer(ct_fac)
  n_types <- nlevels(ct_fac)

  if (is.null(slice)) {
    slice_id <- rep.int(1L, n)
  } else {
    if (
      length(slice) != n || anyNA(slice) || any(!nzchar(as.character(slice)))
    ) {
      log_message(
        "RunSpatialNicheRegulon: slice must have length n with no NA",
        message_type = "error"
      )
    }
    slice_id <- as.integer(factor(as.character(slice)))
  }

  if (is.null(stratum)) {
    stratum_id <- rep.int(1L, n)
  } else {
    if (
      length(stratum) != n ||
        anyNA(stratum) ||
        any(!nzchar(as.character(stratum)))
    ) {
      log_message(
        "RunSpatialNicheRegulon: stratum must have length n with no NA",
        message_type = "error"
      )
    }
    stratum_id <- as.integer(factor(as.character(stratum)))
  }

  n_lr <- ncol(ligand_expr)
  n_reg <- ncol(regulon_activity)
  lr_names <- colnames(ligand_expr) %||% paste0("LR_", seq_len(n_lr))
  reg_names <- colnames(regulon_activity) %||% paste0("Reg_", seq_len(n_reg))

  radii <- as.numeric(radii)
  if (is.null(far_range)) {
    far_range <- c(3.0 * max(radii), 6.0 * max(radii))
  }
  n_threads <- normalize_thread_count(cores)

  # Step 1: Slice-aware physical KD-tree exposure + annular far-field + local composition
  exp_res <- spatial_niche_exposure_cpp(
    x = as.numeric(coords[, 1]),
    y = as.numeric(coords[, 2]),
    ligand_expr = ligand_expr,
    radii = radii,
    far_inner = as.numeric(far_range[1]),
    far_outer = as.numeric(far_range[2]),
    cell_type = ct_id,
    n_types = n_types,
    slice_id = slice_id,
    cutoff_mult = 3.0,
    n_threads = n_threads
  )

  # Validate optional confounders once
  cm_user <- NULL
  if (!is.null(confounders)) {
    cm_user <- as.matrix(confounders)
    if (nrow(cm_user) != n) {
      log_message(
        "RunSpatialNicheRegulon: confounders nrow mismatch",
        message_type = "error"
      )
    }
    if (!is.null(rownames(cm_user)) && !identical(rownames(cm_user), ref_rn)) {
      log_message(
        "RunSpatialNicheRegulon: confounders rownames do not match coords",
        message_type = "error"
      )
    }
  }

  # Build (lr, reg) pair index list
  if (is.null(pairs)) {
    grid_p <- expand.grid(lr = seq_len(n_lr), reg = seq_len(n_reg))
    pair_lr <- as.integer(grid_p$lr)
    pair_reg <- as.integer(grid_p$reg)
  } else {
    pair_lr <- if (is.character(pairs$lr)) {
      match(pairs$lr, lr_names)
    } else {
      as.integer(pairs$lr)
    }
    pair_reg <- if (is.character(pairs$regulon)) {
      match(pairs$regulon, reg_names)
    } else {
      as.integer(pairs$regulon)
    }
    ok_p <- !is.na(pair_lr) & !is.na(pair_reg)
    pair_lr <- pair_lr[ok_p]
    pair_reg <- pair_reg[ok_p]
  }

  # Step 2: Run calibrated Freedman-Lane niche-regulon test independently per radius
  # (each radius computes its own isolated-cell mask, local composition, and exchangeable blocks
  # so results are 100% invariant to the ordering of `radii`!)
  scale_tables <- vector("list", length(radii))
  scale_diags <- vector("list", length(radii))
  for (s in seq_along(radii)) {
    nb_s <- as.numeric(exp_res$n_near_neighbors[, s])
    n_iso_s <- sum(nb_s <= 0)
    keep <- if (isTRUE(drop_isolated)) which(nb_s > 0) else seq_len(n)
    if (length(keep) < 15L) {
      log_message(
        "RunSpatialNicheRegulon: fewer than 15 non-isolated cells remain at radius {radii[s]}",
        message_type = "error"
      )
    }

    conf_list <- list()
    ct_kept <- droplevels(ct_fac[keep])
    if (nlevels(ct_kept) > 1L) {
      conf_list$ct <- stats::model.matrix(~ct_kept)[, -1, drop = FALSE]
    }
    if (!is.null(cm_user)) {
      conf_list$user <- cm_user[keep, , drop = FALSE]
    }
    if (isTRUE(include_local_comp) && n_types > 1L) {
      conf_list$local_comp <- exp_res$local_composition[[s]][
        keep,
        -n_types,
        drop = FALSE
      ]
    }
    if (
      isTRUE(include_spatial_basis) && as.integer(spatial_basis_order) >= 1L
    ) {
      # Per-slice 2D DCT smooth spatial eigenmodes (analytical Moran eigenvectors)
      ord_max <- as.integer(spatial_basis_order)
      u_s <- numeric(length(keep))
      v_s <- numeric(length(keep))
      for (sl_u in unique(slice_id[keep])) {
        idx_sl <- which(slice_id[keep] == sl_u)
        xv <- coords[keep[idx_sl], 1]
        yv <- coords[keep[idx_sl], 2]
        rx <- max(xv) - min(xv)
        ry <- max(yv) - min(yv)
        u_s[idx_sl] <- if (rx > 0) (xv - min(xv)) / rx else 0.5
        v_s[idx_sl] <- if (ry > 0) (yv - min(yv)) / ry else 0.5
      }
      b_cols <- list()
      for (m_f in 0:ord_max) {
        for (k_f in 0:(ord_max - m_f)) {
          if (m_f + k_f > 0L) {
            b_cols[[paste0("dct_", m_f, "_", k_f)]] <- cos(pi * m_f * u_s) *
              cos(pi * k_f * v_s)
          }
        }
      }
      conf_list$spatial_basis <- do.call(cbind, b_cols)
    }
    C_mat <- if (length(conf_list) > 0L) {
      do.call(cbind, conf_list)
    } else {
      matrix(0.0, nrow = length(keep), ncol = 0L)
    }

    grp_fac <- factor(paste(slice_id[keep], stratum_id[keep], sep = "::"))
    group_id <- as.integer(grp_fac)
    coords_k <- coords[keep, , drop = FALSE]
    n_k <- length(keep)
    block_id <- integer(n_k)

    grp_sizes <- as.integer(table(group_id))
    bsize_s <- if (is.null(block_size)) {
      as.integer(max(4L, min(25L, floor(sqrt(stats::median(grp_sizes))))))
    } else {
      as.integer(max(2L, block_size))
    }

    next_blk <- 1L
    for (g in unique(group_id)) {
      idx <- which(group_id == g)
      ng <- length(idx)
      n_full <- ng %/% bsize_s
      if (n_full < 2L) {
        next
      }
      cx <- coords_k[idx, 1]
      cy <- coords_k[idx, 2]
      n_strips <- max(1L, as.integer(round(sqrt(n_full))))
      strip <- if (n_strips == 1L) {
        rep.int(1L, ng)
      } else {
        as.integer(cut(
          rank(cy, ties.method = "first"),
          breaks = n_strips,
          labels = FALSE
        ))
      }
      key_x <- ifelse(strip %% 2L == 1L, cx, -cx)
      ord <- idx[order(strip, key_x)]
      for (b in seq_len(n_full)) {
        b_cells <- ord[((b - 1L) * bsize_s + 1L):(b * bsize_s)]
        block_id[b_cells] <- next_blk
        next_blk <- next_blk + 1L
      }
    }

    E_near_s <- exp_res$E_near[[s]][keep, , drop = FALSE]
    E_far_s <- exp_res$E_far[keep, , drop = FALSE]
    E_test_s <- if (identical(contrast_mode, "local_diff")) {
      E_near_s - E_far_s
    } else {
      E_near_s
    }
    # Radius-value-keyed seed so permuting `radii` order yields identical permutation p-values
    rad_hash <- as.integer((abs(round(radii[s] * 1000)) %% 1000000L) * 1009L)
    df_s <- spatial_niche_regulon_test_cpp(
      E_near = E_test_s,
      E_far = E_far_s,
      R_mat = receptor_expr[keep, , drop = FALSE],
      Y_mat = regulon_activity[keep, , drop = FALSE],
      C_mat = C_mat,
      block_id = block_id,
      group_id = group_id,
      pair_lr = pair_lr,
      pair_reg = pair_reg,
      n_perm = as.integer(n_perm),
      seed = as.integer((as.numeric(seed) + rad_hash) %% 2147483647),
      n_threads = n_threads
    )
    df_s$radius <- radii[s]
    df_s$lr <- lr_names[df_s$lr_idx]
    df_s$regulon <- reg_names[df_s$reg_idx]
    df_s$q_emp_interaction_scale <- stats::p.adjust(
      df_s$p_emp_interaction,
      method = "BH"
    )
    df_s$q_emp_r2_scale <- stats::p.adjust(df_s$p_emp_r2, method = "BH")
    df_s$q_analytic_scale <- stats::p.adjust(df_s$p_analytic, method = "BH")
    scale_tables[[s]] <- df_s
    scale_diags[[s]] <- data.frame(
      radius = radii[s],
      n_cells_tested = n_k,
      n_isolated_cells = n_iso_s,
      block_size = bsize_s,
      n_exchangeable_blocks = if (nrow(df_s) > 0L) {
        df_s$n_exchangeable_blocks[1]
      } else {
        0L
      },
      median_near_neighbors = stats::median(nb_s[keep]),
      median_far_neighbors = stats::median(exp_res$n_far_neighbors[keep]),
      stringsAsFactors = FALSE
    )
  }
  results <- do.call(rbind, scale_tables)
  rownames(results) <- NULL
  per_scale_diag <- do.call(rbind, scale_diags)

  # Global BH-FDR across ALL tested (radius, lr, regulon) combinations
  results$q_emp_interaction <- stats::p.adjust(
    results$p_emp_interaction,
    method = "BH"
  )
  results$q_emp_r2 <- stats::p.adjust(results$p_emp_r2, method = "BH")
  results$q_analytic <- stats::p.adjust(results$p_analytic, method = "BH")

  list(
    results = results,
    diagnostics = list(
      n_cells_input = n,
      n_lr = n_lr,
      n_regulons = n_reg,
      radii = radii,
      far_range = far_range,
      n_exchangeable_blocks = min(per_scale_diag$n_exchangeable_blocks),
      per_scale = per_scale_diag
    )
  )
}
