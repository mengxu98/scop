#' @title Run CellTypist cell type annotation
#'
#' @description
#' CellTypist is an automated cell type annotation tool for scRNA-seq datasets
#' based on logistic regression classifiers. This function runs CellTypist annotation
#' on a Seurat object or AnnData object.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunCellRank
#' @inheritParams FeatureDimPlot
#' @param adata Optional AnnData object used as input.
#' @param assay Which assay to use.
#' @param model Model name or path.
#' Supports three formats:
#' 1. Model name (e.g., `"Immune_All_Low.pkl"`): automatically searched in `~/.celltypist/data/models/`
#' 2. Full path (contains `/`): use the provided path directly
#' 3. `NULL`: use default model
#' 4. A summary list returned by [TrainCellTypist()]: use its `model_path`
#' @param mode Prediction mode: `"best match"` or `"prob match"`.
#' @param p_thres Probability threshold for `"prob match"` mode.
#' @param majority_voting Whether to use majority voting.
#' @param over_clustering Over-clustering result. Can be:
#' - String: column name in Seurat metadata or AnnData obs
#' - Vector: over-clustering labels
#' - `NULL`: use heuristic over-clustering
#' @param min_prop Minimum proportion for majority voting.
#' @param use_GPU Whether to use GPU for over-clustering.
#' @param insert_labels Whether to insert predicted labels.
#' @param insert_conf Whether to insert confidence scores.
#' @param insert_conf_by Which prediction type to base confidence on.
#' @param insert_prob Whether to insert probability matrix.
#' @param insert_decision Whether to insert decision matrix.
#' @param prefix Prefix for inserted columns.
#'
#' @return
#' An AnnData object or a Seurat object depending on the `return_seurat` argument.
#'
#' @seealso
#' [CellTypistModels], [TrainCellTypist], [RunSingleR], [RunScmap]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' check_python(c("celltypist", "anndata"))
#' data(pbmcmultiome_sub)
#' pbmcmultiome_sub <- RunStandardWorkflow(
#'   pbmcmultiome_sub,
#'   assay = "RNA", linear_reduction_dims = 10
#' )
#' pbmcmultiome_sub <- RunCellTypist(
#'   pbmcmultiome_sub,
#'   model = "Immune_All_Low.pkl", verbose = FALSE
#' )
#' }
RunCellTypist <- function(
  object = NULL,
  adata = NULL,
  assay = "RNA",
  layer = "data",
  model = "Immune_All_Low.pkl",
  mode = "best match",
  p_thres = 0.5,
  majority_voting = FALSE,
  over_clustering = NULL,
  min_prop = 0,
  use_GPU = FALSE,
  insert_labels = TRUE,
  insert_conf = TRUE,
  insert_conf_by = "predicted_labels",
  insert_prob = FALSE,
  insert_decision = FALSE,
  prefix = "celltypist_",
  return_seurat = !is.null(object),
  verbose = TRUE
) {
  srt <- object
  log_message(
    "Running {.pkg CellTypist} annotation...",
    verbose = verbose
  )
  PrepareEnv(modules = "celltypist")
  check_python("celltypist==1.7.1", verbose = verbose)
  if (all(is.null(srt), is.null(adata))) {
    log_message(
      "One of {.arg object} or {.arg adata} must be provided",
      message_type = "error"
    )
  }

  if (is.list(model)) {
    if (is.null(model[["model_path"]]) || !nzchar(model[["model_path"]])) {
      log_message(
        "{.arg model} summary list must contain a valid {.field model_path}",
        message_type = "error"
      )
    }
    model <- model[["model_path"]]
  }

  args <- mget(names(formals()))
  args <- runner_python_arguments(args, parent.frame())

  params <- c(
    "object",
    "assay",
    "layer",
    "return_seurat"
  )
  args <- args[!names(args) %in% params]

  if (!is.null(over_clustering)) {
    if (is.character(over_clustering) && length(over_clustering) == 1) {
      if (!is.null(srt)) {
        if (over_clustering %in% colnames(srt[[]])) {
          args[["over_clustering"]] <- over_clustering
        } else {
          log_message(
            "{.val {over_clustering}} not found in Seurat metadata. Will use heuristic over-clustering",
            message_type = "warning",
            verbose = verbose
          )
          args[["over_clustering"]] <- NULL
        }
      } else {
        args[["over_clustering"]] <- over_clustering
      }
    } else {
      args[["over_clustering"]] <- over_clustering
    }
  }

  if (!is.null(srt)) {
    args[["adata"]] <- python_anndata_from_matrix(
      GetAssayData5(srt, assay = assay, layer = layer)
    )
    if (
      !is.null(over_clustering) &&
        is.character(over_clustering) &&
        length(over_clustering) == 1 &&
        over_clustering %in% colnames(srt[[]])
    ) {
      args[["over_clustering"]] <- as.character(srt[[over_clustering]][, 1])
    }
  }
  direct_obs_return <- !is.null(srt) &&
    isTRUE(return_seurat) &&
    !isTRUE(insert_prob) &&
    !isTRUE(insert_decision)
  args[["return_obs"]] <- direct_obs_return
  track_assignment <- !is.null(srt) &&
    isTRUE(return_seurat) &&
    isTRUE(insert_labels) &&
    (identical(mode, "prob match") || isTRUE(majority_voting))
  if (track_assignment) {
    args[["return_assignment"]] <- TRUE
  }

  functions <- import_bundled_python("functions", convert = TRUE)
  celltypist_result <- do.call(functions$CellTypist, args)
  assigned <- NULL
  if (track_assignment) {
    assigned <- as.logical(py_to_r2(celltypist_result[[2L]]))
    names(assigned) <- as.character(py_to_r2(celltypist_result[[3L]]))
    celltypist_result <- celltypist_result[[1L]]
  }

  if (isTRUE(return_seurat)) {
    key <- paste0(prefix, "predicted_labels")
    store <- function(output, columns) {
      label <- if (
        isTRUE(majority_voting) &&
          paste0(prefix, "majority_voting") %in% columns
      ) {
        paste0(prefix, "majority_voting")
      } else {
        key
      }
      score <- if (isTRUE(insert_conf)) paste0(prefix, "conf_score")
      if (label %in% columns) {
        output@tools[[key]] <- annotation_native_result(
          output,
          "CellTypist",
          key,
          label,
          score,
          "confidence",
          owned = columns,
          assigned = assigned
        )
      }
      output
    }
    if (is.null(srt)) {
      adata <- celltypist_result
      srt_out <- adata_to_srt(adata)
      return(srt_out)
    } else if (isTRUE(insert_prob) || isTRUE(insert_decision)) {
      adata <- celltypist_result
      srt_out <- adata_to_srt(adata)
      columns <- colnames(srt_out[[]])
      columns <- columns[startsWith(columns, prefix)]
      srt <- annotation_prepare_output(srt, "CellTypist", key, columns)
      srt_out1 <- srt_append(
        srt_raw = srt,
        srt_append = srt_out
      )
      srt_out2 <- srt_append(
        srt_raw = srt_out1,
        srt_append = srt_out,
        pattern = paste0("^", prefix),
        overwrite = TRUE,
        verbose = FALSE
      )
      return(store(srt_out2, columns))
    } else {
      obs <- as.data.frame(py_to_r2(celltypist_result))
      append_cols <- if (nzchar(prefix)) {
        colnames(obs)[startsWith(colnames(obs), prefix)]
      } else {
        colnames(obs)
      }
      missing_cells <- setdiff(colnames(srt), rownames(obs))
      if (length(missing_cells) > 0L) {
        log_message(
          "Unable to align {.pkg CellTypist} annotations to Seurat cells",
          message_type = "error"
        )
      }
      srt <- annotation_prepare_output(srt, "CellTypist", key, append_cols)
      for (col in append_cols) {
        srt[[col]] <- obs[colnames(srt), col, drop = TRUE]
      }
      return(store(srt, append_cols))
    }
  } else {
    return(celltypist_result)
  }
}

#' @title Train a CellTypist model
#'
#' @description
#' Train a CellTypist model from a Seurat object, AnnData object, or h5ad file.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunCellTypist
#' @param h5ad Optional path to an input `.h5ad` file.
#' @param labels Cell labels used for training. Can be a metadata column name when
#' `object`/`adata` is supplied, or a vector aligned with cells.
#' @param genes Optional gene names. Usually inferred from the input object.
#' @param transpose_input Whether to transpose the input matrix before training.
#' @param with_mean Whether to center features during scaling.
#' @param check_expression Whether to validate expected CellTypist input format.
#' @param C Inverse regularization strength for logistic regression.
#' @param solver Optional solver passed to CellTypist.
#' @param max_iter Optional maximum iterations.
#' @param n_jobs Number of CPUs used by CellTypist training.
#' @param use_SGD Whether to use SGD training.
#' @param alpha Regularization strength for SGD training.
#' @param mini_batch Whether to enable mini-batch training.
#' @param batch_number Number of batches per epoch for mini-batch training.
#' @param batch_size Batch size for mini-batch training.
#' @param epochs Number of epochs for mini-batch training.
#' @param balance_cell_type Whether to balance cell types during mini-batch training.
#' @param feature_selection Whether to run CellTypist feature selection.
#' @param top_genes Number of top genes used during feature selection.
#' @param date,details,url,source,version Free-text metadata stored in the model.
#' @param model_path Optional output path for the trained model.
#' @param return Return mode. One of `"summary"`, `"path"`, or `"model"`.
#'
#' @return
#' Depends on `return`: a summary list, the model path, or a Python model object.
#'
#' @seealso
#' [RunCellTypist], [CellTypistModels]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' check_python(c("celltypist", "anndata"))
#' data(pbmcmultiome_sub)
#' pbmcmultiome_sub <- RunStandardWorkflow(
#'   pbmcmultiome_sub,
#'   assay = "RNA", linear_reduction_dims = 10
#' )
#' model_info <- TrainCellTypist(
#'   object = pbmcmultiome_sub, labels = "CellType",
#'   model_path = tempfile(fileext = ".pkl")
#' )
#' }
TrainCellTypist <- function(
  object = NULL,
  adata = NULL,
  h5ad = NULL,
  assay = "RNA",
  layer = "data",
  labels,
  genes = NULL,
  transpose_input = FALSE,
  with_mean = TRUE,
  check_expression = TRUE,
  C = 1,
  solver = NULL,
  max_iter = NULL,
  n_jobs = 1,
  use_SGD = FALSE,
  alpha = 1e-04,
  use_GPU = FALSE,
  mini_batch = FALSE,
  batch_number = 100,
  batch_size = 1000,
  epochs = 10,
  balance_cell_type = FALSE,
  feature_selection = FALSE,
  top_genes = 300,
  date = "",
  details = "",
  url = "",
  source = "",
  version = "",
  model_path = NULL,
  return = c("summary", "path", "model"),
  verbose = TRUE
) {
  srt <- object
  return <- match.arg(return)
  log_message(
    "Training {.pkg CellTypist} model...",
    verbose = verbose
  )
  PrepareEnv(modules = "celltypist")
  check_python("celltypist==1.7.1", verbose = verbose)

  if (is.null(srt) && is.null(adata) && is.null(h5ad)) {
    log_message(
      "One of {.arg object}, {.arg adata}, or {.arg h5ad} must be provided",
      message_type = "error"
    )
  }

  if (!is.null(srt) && !inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }

  if (!is.null(srt) && !is.character(labels)) {
    if (length(labels) != ncol(srt)) {
      log_message(
        "{.arg labels} length must match the number of cells in {.arg object}",
        message_type = "error"
      )
    }
  }

  if (!is.null(adata) && !is.character(labels)) {
    n_obs <- tryCatch(adata$n_obs, error = function(e) NULL)
    if (!is.null(n_obs) && length(labels) != n_obs) {
      log_message(
        "{.arg labels} length must match the number of cells in {.arg adata}",
        message_type = "error"
      )
    }
  }

  if (!is.null(srt)) {
    adata <- srt_to_adata(
      object = srt,
      assay_x = assay,
      layer_x = layer
    )
    if (is.character(labels) && length(labels) == 1) {
      if (!labels %in% colnames(srt[[]])) {
        log_message(
          "{.arg labels} must be a valid metadata column in {.cls Seurat}",
          message_type = "error"
        )
      }
    }
  }

  functions <- import_bundled_python("functions", convert = TRUE)

  model <- functions$TrainCellTypist(
    adata = adata,
    h5ad = h5ad,
    labels = labels,
    genes = genes,
    transpose_input = transpose_input,
    with_mean = with_mean,
    check_expression = check_expression,
    C = C,
    solver = solver,
    max_iter = max_iter,
    n_jobs = as.integer(n_jobs),
    use_SGD = use_SGD,
    alpha = alpha,
    use_GPU = use_GPU,
    mini_batch = mini_batch,
    batch_number = as.integer(batch_number),
    batch_size = as.integer(batch_size),
    epochs = as.integer(epochs),
    balance_cell_type = balance_cell_type,
    feature_selection = feature_selection,
    top_genes = as.integer(top_genes),
    date = date,
    details = details,
    url = url,
    source = source,
    version = version,
    model_path = model_path,
    return_model = identical(return, "model"),
    verbose = verbose
  )

  if (identical(return, "model")) {
    return(model)
  }

  model <- reticulate::py_to_r(model)
  if (identical(return, "path")) {
    return(model$model_path)
  }

  model
}

#' @title Get available CellTypist models
#'
#' @description
#' Unified CellTypist model management interface. Use it to list available models,
#' download models, inspect model metadata, extract model markers, subset models,
#' convert models, or delete local models.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param action Action to perform. One of `"list"`, `"download"`, `"info"`,
#' `"markers"`, `"subset"`, `"convert"`, or `"delete"`.
#' @param on_the_fly If `TRUE`, only show downloaded models.
#' If `FALSE`, show all available models (fetch list from server).
#' Used when `action = "list"`. Default is `FALSE`.
#' @param model Model name(s) used for actions other than `"list"`.
#' @param force_update Whether to refresh the model index before downloading.
#' Used when `action = "download"`.
#' @param cell_type Cell type used when `action = "markers"`.
#' @param top_n Number of markers to extract when `action = "markers"`.
#' @param only_positive Whether to return only positive markers.
#' @param keep_cell_types Cell types retained when `action = "subset"`.
#' @param exclude_cell_types Cell types removed when `action = "subset"`.
#' @param output_model_path Optional output path used by `"subset"` or `"convert"`.
#' If `NULL`, the original model file will be overwritten.
#' @param map_file Optional two-column gene mapping file used by `action = "convert"`.
#' @param sep Delimiter used by `map_file`.
#' @param convert_from,convert_to Column indices used by `map_file`.
#' @param unique_only Whether to use only one-to-one mappings in `action = "convert"`.
#' @param collapse How to collapse one-to-many mappings in `action = "convert"`.
#' @param random_state Random seed used when `collapse = "random"`.
#'
#' @return
#' Depends on `action`: a data frame, a summary list, or a character vector.
#'
#' @seealso
#' [RunCellTypist], [TrainCellTypist]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' check_python("celltypist")
#' models <- CellTypistModels(action = "list", on_the_fly = TRUE)
#' head(models)
#' CellTypistModels(action = "info", model = "Immune_All_Low.pkl")
#' }
CellTypistModels <- function(
  action = c(
    "list",
    "download",
    "info",
    "markers",
    "subset",
    "convert",
    "delete"
  ),
  on_the_fly = FALSE,
  model = NULL,
  force_update = FALSE,
  cell_type = NULL,
  top_n = 10,
  only_positive = TRUE,
  keep_cell_types = NULL,
  exclude_cell_types = NULL,
  output_model_path = NULL,
  map_file = NULL,
  sep = ",",
  convert_from = NULL,
  convert_to = NULL,
  unique_only = TRUE,
  collapse = c("average", "random"),
  random_state = 0,
  verbose = TRUE
) {
  action <- match.arg(action)
  collapse <- match.arg(collapse)

  log_message(
    "Running {.pkg CellTypist} model action: {.val {action}}",
    verbose = verbose
  )
  PrepareEnv(modules = "celltypist")
  check_python("celltypist==1.7.1", verbose = verbose)
  functions <- import_bundled_python("functions", convert = TRUE)

  result <- functions$CellTypistModels(
    action = action,
    on_the_fly = on_the_fly,
    model = model,
    force_update = force_update,
    cell_type = cell_type,
    top_n = as.integer(top_n),
    only_positive = only_positive,
    keep_cell_types = keep_cell_types,
    exclude_cell_types = exclude_cell_types,
    output_model_path = output_model_path,
    map_file = map_file,
    sep = sep,
    convert_from = convert_from,
    convert_to = convert_to,
    unique_only = unique_only,
    collapse = collapse,
    random_state = as.integer(random_state),
    verbose = verbose
  )

  if (is.null(result)) {
    return(NULL)
  }

  reticulate::py_to_r(result)
}
