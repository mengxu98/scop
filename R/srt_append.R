#' @title Append a Seurat object to another
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param srt_raw A Seurat object to be appended.
#' @param srt_append New Seurat object to append.
#' @param slots Slots names.
#' @param pattern A character string containing a regular expression.
#' All data with matching names will be considered for appending.
#' @param overwrite Whether to overwrite.
#'
#' @export
srt_append <- function(
  srt_raw,
  srt_append,
  slots = methods::slotNames(srt_append),
  pattern = NULL,
  overwrite = FALSE,
  verbose = TRUE
) {
  srt_append_slots(srt_raw, srt_append, slots, pattern, overwrite, verbose)
}

srt_append_slots <- function(
  srt_raw,
  srt_append,
  slots,
  pattern,
  overwrite,
  verbose,
  replace_assays = character()
) {
  if (!inherits(srt_raw, "Seurat") || !inherits(srt_append, "Seurat")) {
    log_message(
      "{.arg srt_raw} or {.arg srt_append} is not a {.cls Seurat}",
      message_type = "error"
    )
  }

  pattern <- pattern %||% ""
  for (slot_nm in methods::slotNames(srt_append)) {
    if (!slot_nm %in% slots) {
      log_message(
        "Slot {.val {slot_nm}} is not appended",
        verbose = verbose
      )
      next
    }
    if (identical(slot_nm, "active.ident")) {
      if (!isTRUE(overwrite)) {
        next
      }
      identities <- methods::slot(srt_append, name = "active.ident")
      cell_index <- match(colnames(srt_raw), names(identities))
      if (anyNA(cell_index) || anyDuplicated(names(identities))) {
        log_message(
          "Cannot overwrite Seurat identities: each target cell must have a uniquely named source identity.",
          message_type = "error"
        )
      }
      methods::slot(srt_raw, name = "active.ident") <- identities[cell_index]
      next
    }
    slot_data <- methods::slot(srt_append, name = slot_nm)
    for (info in names(slot_data)) {
      if (is.null(info)) {
        if (length(slot_data) > 0 && isTRUE(overwrite)) {
          methods::slot(srt_raw, name = slot_nm) <- slot_data
        }
        next
      }
      if (!grepl(pattern = pattern, x = info)) {
        log_message(
          "{.val {info}} in slot {.val {slot_nm}} is not appended",
          verbose = verbose
        )
        next
      }
      if (
        !info %in% names(methods::slot(srt_raw, name = slot_nm)) ||
          isTRUE(overwrite)
      ) {
        if (
          slot_nm %in%
            c("assays", "graphs", "neighbors", "reductions", "images")
        ) {
          if (identical(slot_nm, "graphs")) {
            g <- srt_append[[info]]
            raw_cells <- colnames(srt_raw)
            if (
              !is.null(rownames(g)) &&
                !is.null(colnames(g)) &&
                !identical(rownames(g), raw_cells) &&
                all(raw_cells %in% rownames(g)) &&
                all(raw_cells %in% colnames(g))
            ) {
              g_assay <- tryCatch(g@assay.used, error = function(e) NULL)
              g <- SeuratObject::as.Graph(g[raw_cells, raw_cells, drop = FALSE])
              if (!is.null(g_assay)) {
                g@assay.used <- g_assay
              }
            }
            srt_raw@graphs[[info]] <- g
          } else if (identical(slot_nm, "reductions")) {
            red <- srt_append[[info]]
            raw_cells <- colnames(srt_raw)
            emb <- red@cell.embeddings
            if (
              !is.null(rownames(emb)) &&
                !identical(rownames(emb), raw_cells) &&
                all(raw_cells %in% rownames(emb))
            ) {
              red@cell.embeddings <- emb[raw_cells, , drop = FALSE]
            }
            srt_raw[[info]] <- red
          } else if (identical(slot_nm, "assays")) {
            if (
              info %in%
                replace_assays ||
                !info %in% SeuratObject::Assays(srt_raw)
            ) {
              srt_raw[[info]] <- srt_append[[info]]
            } else {
              raw_cells <- colnames(srt_raw)
              available <- SeuratObject::Layers(srt_append[[info]], search = NA)
              for (lyr in c("counts", "data")) {
                if (
                  !any(
                    available == lyr | startsWith(available, paste0(lyr, "."))
                  )
                ) {
                  next
                }
                new_mat <- GetAssayData5(
                  srt_append,
                  assay = info,
                  layer = lyr
                )
                if (
                  !is.null(colnames(new_mat)) &&
                    !identical(colnames(new_mat), raw_cells) &&
                    all(raw_cells %in% colnames(new_mat))
                ) {
                  new_mat <- new_mat[, raw_cells, drop = FALSE]
                }
                if (
                  is_disk_matrix(new_mat) &&
                    inherits(srt_raw@assays[[info]], "Assay5")
                ) {
                  assay_raw <- srt_raw[[info]]
                  new_mat <- disk_align_layer(new_mat, assay_raw)
                  SeuratObject::LayerData(assay_raw, layer = lyr) <- new_mat
                  srt_raw[[info]] <- assay_raw
                } else {
                  srt_raw <- SeuratObject::SetAssayData(
                    object = srt_raw,
                    layer = lyr,
                    assay = info,
                    new.data = new_mat
                  )
                }
              }
              if (inherits(Seurat::GetAssay(srt_raw, assay = info), "Assay5")) {
                assay_raw <- srt_raw@assays[[info]]
                assay_raw@key <- srt_append@assays[[info]]@key
                assay_raw <- sync_assay_variable_features(
                  assay_raw = assay_raw,
                  assay_append = srt_append@assays[[info]]
                )
                srt_raw@assays[[info]] <- assay_raw
              } else {
                assay_raw <- srt_raw[[info]]
                assay_raw@key <- srt_append[[info]]@key
                assay_raw <- sync_assay_variable_features(
                  assay_raw = assay_raw,
                  assay_append = srt_append[[info]]
                )
                srt_raw[[info]] <- assay_raw
              }
              srt_raw[[info]]@misc <- srt_append[[info]]@misc
              meta_features <- cbind(
                GetFeaturesData(srt_raw, assay = info),
                GetFeaturesData(srt_append, assay = info)[
                  rownames(GetFeaturesData(srt_raw, assay = info)),
                  setdiff(
                    colnames(GetFeaturesData(srt_append, assay = info)),
                    colnames(GetFeaturesData(srt_raw, assay = info))
                  )
                ]
              )
              srt_raw <- AddFeaturesData(
                srt_raw,
                features = meta_features,
                assay = info
              )
            }
          } else {
            srt_raw[[info]] <- srt_append[[info]]
          }
        } else if (identical(slot_nm, "meta.data")) {
          srt_raw@meta.data[, info] <- NULL
          srt_raw@meta.data[[info]] <- srt_append@meta.data[
            colnames(srt_raw),
            info
          ]
        } else {
          methods::slot(srt_raw, name = slot_nm)[[info]] <- methods::slot(
            srt_append,
            name = slot_nm
          )[[info]]
        }
      }
    }
  }
  return(srt_raw)
}

sync_assay_variable_features <- function(
  assay_raw,
  assay_append
) {
  variable_features <- SeuratObject::VariableFeatures(assay_append)
  variable_features <- intersect(variable_features, rownames(assay_raw))
  SeuratObject::VariableFeatures(assay_raw) <- variable_features
  assay_raw
}
