#' @title Run scOMM label prediction
#'
#' @description
#' Run `scOMM` on shared features between a reference object and a query object,
#' write predicted labels and class scores into query metadata, and optionally
#' evaluate predictions against a truth label.
#'
#' @md
#' @inheritParams RunStandardWorkflow
#' @param reference Reference `Seurat` object used for supervision.
#' @param reference_assay Assay used in the reference object.
#' @param query_assay Assay used in the query object.
#' @param reference_label Metadata column in the reference used as supervision labels.
#' @param features Shared features passed to `scOMM`. If `NULL`, reference variable
#' features are used.
#' @param prediction_prefix Prefix added to prediction metadata columns. The
#' default creates `scomm_prediction`, `scomm_score.<class>`, and
#' `scomm_score.max`.
#' @param evaluate Whether to compute prediction metrics against a truth label.
#' @param truth_col Metadata column in `object` used as the truth label when
#' `evaluate = TRUE`.
#' @param tool_name Name used to store detailed results in `srt@tools`.
#' @param rare_threshold Maximum class proportion used to define rare classes
#' when calculating `rare_recall`.
#' @param scomm_python Python executable with TensorFlow 2.16.2 and tf_keras 2.16.0.
#' If `NULL`, `SCOP_SCOMM_PYTHON` is checked before the managed scOMM environment.
#' Training uses the CPU and tf_keras independently of standalone Keras.
#' @param scomm_hidden_nodes,scomm_epochs,scomm_batch_size,scomm_threshold,scomm_seed
#' Training and classification settings for scOMM. As in `ds_dnn_model_1`, the first
#' width is used for the input dense layer and again for the first hidden layer.
#' The extra `unclassified` output is reserved and excluded from class selection.
#' Use a numeric threshold or `"AUTO"` to fit class cutoffs with pROC on the last
#' 20% of the labeled reference. Each class needs positive and negative examples
#' in this validation set.
#'
#' @return A `Seurat` object with `scOMM` predictions stored in metadata and `tools`.
#' @export
#' @examples
#' \dontrun{
#' data("pbmcmultiome_sub", package = "scop")
#' pbmcmultiome_sub <- RunStandardWorkflow(pbmcmultiome_sub, assay = "RNA")
#' ref_cells <- colnames(pbmcmultiome_sub)[1:250]
#' query_cells <- colnames(pbmcmultiome_sub)[251:500]
#' reference <- subset(pbmcmultiome_sub, cells = ref_cells)
#' query <- subset(pbmcmultiome_sub, cells = query_cells)
#' query <- RunscOMM(
#'   object = query,
#'   reference = reference,
#'   reference_assay = "RNA",
#'   query_assay = "RNA",
#'   reference_label = "CellType",
#'   scomm_epochs = 1
#' )
#' CellDimPlot(
#'   query,
#'   group.by = c(
#'     "CellType",
#'     "scomm_prediction"
#'   ),
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
#'
#' FeatureDimPlot(
#'   query,
#'   features = c(
#'     "scomm_score.B",
#'     "scomm_score.max"
#'   ),
#'   xlab = "UMAP_1",
#'   ylab = "UMAP_2"
#' )
#' }
RunscOMM <- function(
  object,
  reference,
  reference_assay = NULL,
  query_assay = NULL,
  reference_label = NULL,
  features = NULL,
  prediction_prefix = "scomm_",
  evaluate = FALSE,
  truth_col = NULL,
  tool_name = "scOMM",
  rare_threshold = 0.05,
  scomm_python = NULL,
  scomm_hidden_nodes = c(128, 64),
  scomm_epochs = 10,
  scomm_batch_size = 32,
  scomm_threshold = 0.5,
  scomm_seed = 11,
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} is not a {.cls Seurat}",
      message_type = "error"
    )
  }
  if (!inherits(reference, "Seurat")) {
    log_message(
      "{.arg reference} is not a {.cls Seurat}",
      message_type = "error"
    )
  }

  reference_assay <- reference_assay %||% SeuratObject::DefaultAssay(reference)
  query_assay <- query_assay %||% SeuratObject::DefaultAssay(srt)
  tool_name <- tool_name %||% "scOMM"
  if (!reference_assay %in% SeuratObject::Assays(reference)) {
    log_message(
      "{.arg reference_assay} not found in {.arg reference}",
      message_type = "error"
    )
  }
  if (!query_assay %in% SeuratObject::Assays(srt)) {
    log_message(
      "{.arg query_assay} not found in {.arg srt}",
      message_type = "error"
    )
  }

  scomm_res <- run_scomm(
    reference = reference,
    query = srt,
    reference_assay = reference_assay,
    query_assay = query_assay,
    reference_label = reference_label,
    features = features,
    python = scomm_python,
    hidden_nodes = scomm_hidden_nodes,
    epochs = scomm_epochs,
    batch_size = scomm_batch_size,
    threshold = scomm_threshold,
    seed = scomm_seed,
    verbose = verbose
  )
  pred_res <- add_prediction_meta(
    srt = srt,
    ids = scomm_res$ids,
    probabilities = scomm_res$probabilities,
    prediction_prefix = prediction_prefix
  )
  srt <- pred_res$srt

  if (isTRUE(evaluate)) {
    if (is.null(truth_col) || !truth_col %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg truth_col} must be provided in {.arg srt@meta.data} when {.arg evaluate = TRUE}",
        message_type = "error"
      )
    }
    eval_res <- collect_mapping_metrics(
      srt = srt,
      predicted_col = pred_res$predicted_col,
      truth_col = truth_col,
      probability_col = pred_res$probability_col,
      rare_threshold = rare_threshold
    )
  } else {
    eval_res <- NULL
  }

  srt@tools[[tool_name]] <- list(
    method = "scOMM",
    predicted_col = pred_res$predicted_col,
    probability_col = pred_res$probability_col,
    probability_cols = pred_res$probability_cols,
    truth_col = truth_col,
    metrics = eval_res,
    reference_assay = reference_assay,
    query_assay = query_assay,
    reference_label = reference_label,
    features = scomm_res$features,
    runtime = scomm_res$runtime
  )
  srt
}

add_prediction_meta <- function(
  srt,
  ids,
  probabilities = NULL,
  prediction_prefix = "scomm_"
) {
  pred_col <- paste0(prediction_prefix, "prediction")
  srt[[pred_col]] <- factor(ids)
  prob_col <- NULL
  prob_cols <- character(0)
  if (!is.null(probabilities)) {
    prob_df <- as.data.frame(probabilities, check.names = FALSE)
    prob_cols <- paste0(
      prediction_prefix,
      "score.",
      make.unique(c("max", make.names(colnames(prob_df))))[-1L]
    )
    colnames(prob_df) <- prob_cols
    rownames(prob_df) <- colnames(srt)
    srt <- SeuratObject::AddMetaData(srt, metadata = prob_df)
    prob_col <- paste0(prediction_prefix, "score.max")
    check_r("matrixStats", verbose = FALSE)
    srt[[prob_col]] <- matrixStats::rowMaxs(as.matrix(prob_df), na.rm = TRUE)
  }
  list(
    srt = srt,
    predicted_col = pred_col,
    probability_col = prob_col,
    probability_cols = prob_cols
  )
}

run_scomm <- function(
  reference,
  query,
  reference_assay,
  query_assay,
  reference_label,
  features = NULL,
  python = NULL,
  hidden_nodes = c(128, 64),
  epochs = 10,
  batch_size = 32,
  threshold = 0.5,
  seed = 11,
  verbose = TRUE
) {
  python <- python %||% Sys.getenv("SCOP_SCOMM_PYTHON", unset = NA_character_)
  if (is.na(python)) {
    PrepareEnv(modules = "scomm")
    python <- tryCatch(
      getOption("scop_env_cache", default = NULL)[["python"]],
      error = function(...) NULL
    )
    python <- python %||%
      tryCatch(
        conda_python(envname = get_envname(), conda = resolve_conda("auto")),
        error = function(...) ""
      )
  }
  if (
    is.null(reference_label) ||
      !reference_label %in% colnames(reference@meta.data)
  ) {
    log_message(
      "{.arg reference_label} must be present in {.arg reference@meta.data} for {.val method = 'scOMM'}.",
      message_type = "error"
    )
  }
  features <- features %||%
    SeuratObject::VariableFeatures(reference, assay = reference_assay)
  ref_mat <- GetAssayData5(reference, assay = reference_assay, layer = "data")
  query_mat <- GetAssayData5(query, assay = query_assay, layer = "data")
  features <- Reduce(
    intersect,
    list(features, rownames(ref_mat), rownames(query_mat))
  )
  if (length(features) < 10) {
    log_message(
      "Need at least 10 shared features for {.val method = 'scOMM'}",
      message_type = "error"
    )
  }
  labels <- reference[[reference_label, drop = TRUE]][match(
    colnames(ref_mat),
    colnames(reference)
  )]
  keep <- which(!is.na(labels))
  labels <- factor(labels[keep])
  if (nlevels(labels) < 2L) {
    stop("scOMM requires at least two reference classes.")
  }
  if (is.na(python) || !nzchar(python)) {
    stop("Provide a TensorFlow Python executable for scOMM.")
  }
  preds <- run_scomm_subprocess(
    split_data = list(
      train_x = ref_mat[features, keep, drop = FALSE],
      labels = labels
    ),
    query_mat = query_mat[features, , drop = FALSE],
    python = python,
    hidden_nodes = hidden_nodes,
    epochs = epochs,
    batch_size = batch_size,
    threshold = threshold,
    seed = seed
  )
  preds$features <- features
  preds
}

scomm_write_columns <- function(x, prefix) {
  offsets <- file(paste0(prefix, ".p"), "wb")
  on.exit(close(offsets), add = TRUE)
  indices <- file(paste0(prefix, ".i"), "wb")
  on.exit(close(indices), add = TRUE)
  values <- file(paste0(prefix, ".x"), "wb")
  on.exit(close(values), add = TRUE)
  for (cells in disk_analysis_blocks(ncol(x), nrow(x), cap = 1024L)) {
    block <- disk_ensure_dgc(x, cells = cells)
    if (any(!is.finite(block@x))) {
      stop("Non-finite scOMM expression.")
    }
    writeBin(diff(block@p), offsets, endian = "little")
    writeBin(block@i, indices, endian = "little")
    writeBin(block@x, values, size = 4L, endian = "little")
  }
}

scomm_validation_thresholds <- function(scores, labels, classes) {
  roc <- get_namespace_fun("pROC", "roc")
  coords <- get_namespace_fun("pROC", "coords")
  vapply(
    seq_along(classes),
    function(j) {
      positive <- labels == classes[j]
      if (all(positive) || !any(positive)) {
        stop(
          "AUTO requires positive and negative validation examples for ",
          classes[j],
          "."
        )
      }
      curve <- roc(as.integer(positive), scores[, j], quiet = TRUE)
      best <- coords(
        curve,
        x = "best",
        best.method = "closest.topleft",
        transpose = FALSE
      )
      best$threshold[1L]
    },
    numeric(1L)
  )
}

run_scomm_subprocess <- function(
  split_data,
  query_mat,
  python,
  hidden_nodes,
  epochs,
  batch_size,
  threshold,
  seed
) {
  tmpdir <- tempfile(pattern = "scop-scomm-")
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmpdir, recursive = TRUE, force = TRUE), add = TRUE)

  train_x <- split_data$train_x
  labels <- split_data$labels
  class_names <- levels(labels)
  if ("unclassified" %in% class_names) {
    stop("The label 'unclassified' is reserved by scOMM.")
  }
  if (
    !length(hidden_nodes) ||
      !is.numeric(hidden_nodes) ||
      any(
        !is.finite(hidden_nodes) |
          hidden_nodes < 1 |
          hidden_nodes != floor(hidden_nodes)
      )
  ) {
    stop("scOMM hidden layer sizes must be positive integers.")
  }
  automatic <- identical(threshold, "AUTO")
  if (!automatic) {
    threshold_vec <- if (length(threshold) == 1L) {
      rep(threshold, length(class_names))
    } else {
      threshold[class_names]
    }
    if (!is.numeric(threshold_vec) || anyNA(threshold_vec)) {
      stop("Supply thresholds for every scOMM class.")
    }
  }
  train_x_file <- file.path(tmpdir, "train")
  train_y_file <- file.path(tmpdir, "labels")
  query_x_file <- file.path(tmpdir, "query")
  prob_file <- file.path(tmpdir, "probabilities.bin")
  script_file <- file.path(tmpdir, "run_scomm_child.py")
  scomm_write_columns(train_x, train_x_file)
  scomm_write_columns(query_mat, query_x_file)
  writeBin(as.integer(labels), train_y_file, endian = "little")
  writeLines(scomm_python_script(), con = script_file, useBytes = TRUE)

  args <- c(
    script_file,
    train_x_file,
    train_y_file,
    query_x_file,
    prob_file,
    as.character(length(class_names) + 1L),
    paste(hidden_nodes, collapse = ","),
    as.character(epochs),
    as.character(batch_size),
    as.character(seed),
    as.character(nrow(train_x)),
    as.character(as.integer(automatic))
  )
  result <- processx::run(
    python,
    args,
    env = scomm_subprocess_env(python),
    error_on_status = FALSE,
    stderr = "2>&1"
  )
  if (result$status != 0L || !file.exists(prob_file)) {
    output <- result$stdout
    log_message(
      c(
        "{.val method = 'scOMM'} subprocess failed.",
        output
      ),
      message_type = "error"
    )
  }
  read_probabilities <- function(path, cells) {
    columns <- c("unclassified", class_names)
    size <- as.double(cells) * length(columns)
    if (!isTRUE(file.size(path) == size * 4)) {
      stop("Incomplete scOMM predictions.")
    }
    values <- readBin(path, numeric(), n = size, size = 4L, endian = "little")
    if (length(values) != size || any(!is.finite(values))) {
      stop("Invalid scOMM predictions.")
    }
    matrix(values, nrow = cells, byrow = TRUE, dimnames = list(NULL, columns))
  }
  probs <- read_probabilities(prob_file, ncol(query_mat))
  runtime <- readLines(paste0(prob_file, ".versions"), warn = FALSE)
  names(runtime) <- c("tensorflow", "tf_keras")
  if (!identical(unname(runtime), c("2.16.2", "2.16.0"))) {
    warning(
      "For reproducible scOMM results use tensorflow 2.16.2 and tf_keras 2.16.0."
    )
  }
  if (automatic) {
    validation <- read_probabilities(
      paste0(prob_file, ".validation"),
      length(labels) - floor(length(labels) * 0.8)
    )
    threshold_vec <- scomm_validation_thresholds(
      validation[, -1L, drop = FALSE],
      utils::tail(labels, nrow(validation)),
      class_names
    )
  }
  names(threshold_vec) <- class_names
  predicted <- scomm_assign_labels(probs[, -1L, drop = FALSE], threshold_vec)
  list(
    ids = factor(predicted),
    runtime = runtime,
    probabilities = as.data.frame(
      probs,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  )
}

scomm_python_script <- function() {
  c(
    "import os",
    "import sys",
    "import numpy as np",
    "os.environ.setdefault('OMP_NUM_THREADS', '1')",
    "os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')",
    "os.environ.setdefault('MKL_NUM_THREADS', '1')",
    "os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')",
    "os.environ.setdefault('NUMEXPR_NUM_THREADS', '1')",
    "os.environ.setdefault('NUMBA_NUM_THREADS', '1')",
    "import tensorflow as tf",
    "try:",
    "    import tf_keras as keras",
    "except ImportError as err:",
    "    raise ImportError('scOMM requires tensorflow==2.16.2 and tf_keras==2.16.0') from err",
    "prob_file = sys.argv[4]",
    "with open(prob_file + '.versions', 'w') as f:",
    "    print(tf.__version__, keras.__version__, sep=chr(10), file=f)",
    "n_classes = int(sys.argv[5])",
    "hidden_nodes = [int(x) for x in sys.argv[6].split(',') if x]",
    "epochs = int(sys.argv[7])",
    "batch_size = int(sys.argv[8])",
    "seed = int(sys.argv[9])",
    "def columns(prefix):",
    "    size = np.fromfile(prefix + '.p', dtype='<i4')",
    "    offsets = np.r_[np.int64(0), np.cumsum(size, dtype=np.int64)]",
    "    if not offsets[-1]:",
    "        return offsets, None, None",
    "    rows = np.memmap(prefix + '.i', dtype='<i4', mode='r')",
    "    vals = np.memmap(prefix + '.x', dtype='<f4', mode='r')",
    "    if len(rows) != offsets[-1] or len(vals) != len(rows):",
    "        raise ValueError('Incomplete scOMM input')",
    "    return offsets, rows, vals",
    "",
    "train = columns(sys.argv[1])",
    "query = columns(sys.argv[3])",
    "width = int(sys.argv[10])",
    "n_train = len(train[0]) - 1",
    "n_query = len(query[0]) - 1",
    "labels = np.fromfile(sys.argv[2], dtype='<i4')",
    "train_y = keras.utils.to_categorical(labels, num_classes=n_classes)",
    "",
    "def gather(index):",
    "    batch = np.zeros((len(index), width), dtype=np.float32)",
    "    for k, cell in enumerate(index.reshape(-1)):",
    "        source = train if cell < n_train else query",
    "        cell = int(cell) if cell < n_train else int(cell) - n_train",
    "        p, i, x = source",
    "        lo, hi = p[cell], p[cell + 1]",
    "        if lo < hi:",
    "            batch[k, i[lo:hi]] = x[lo:hi]",
    "    return batch",
    "",
    "def fetch(index):",
    "    return tf.ensure_shape(tf.numpy_function(gather, [index], tf.float32), [None, width])",
    "",
    "train_x = np.arange(n_train, dtype=np.int64).reshape(-1, 1)",
    "query_x = np.arange(n_train, n_train + n_query, dtype=np.int64).reshape(-1, 1)",
    "keras.utils.set_random_seed(seed)",
    "model = keras.Sequential()",
    "model.add(keras.layers.Input(shape=(1,), dtype='int64'))",
    "model.add(keras.layers.Lambda(fetch, output_shape=(width,)))",
    "for i, units in enumerate([hidden_nodes[0]] + hidden_nodes):",
    "    constraint = keras.constraints.MaxNorm(2) if i else None",
    "    model.add(keras.layers.Dense(units, activation='relu', kernel_constraint=constraint))",
    "    model.add(keras.layers.Dropout(rate=0.2))",
    "model.add(keras.layers.Dense(units=n_classes, activation='softmax'))",
    "model.compile(optimizer=keras.optimizers.Adam(learning_rate=0.001), loss='categorical_crossentropy', metrics=['accuracy'])",
    "early = keras.callbacks.EarlyStopping(monitor='val_loss', patience=2, restore_best_weights=True)",
    "model.fit(train_x, train_y, epochs=epochs, batch_size=batch_size, validation_split=0.2, callbacks=[early], verbose=0)",
    "probs = model.predict(query_x, verbose=0)",
    "probs.astype('<f4', copy=False).tofile(prob_file)",
    "if int(sys.argv[11]):",
    "    val = model.predict(train_x[int(n_train * 0.8):], verbose=0)",
    "    val.astype('<f4', copy=False).tofile(prob_file + '.validation')"
  )
}

scomm_assign_labels <- function(
  probabilities,
  threshold_vec,
  unclassified = "unclassified"
) {
  probabilities <- as.matrix(probabilities)
  thresholds <- threshold_vec[colnames(probabilities)]
  if (anyNA(probabilities) || anyNA(thresholds)) {
    return(apply(probabilities, 1, function(x) {
      valid <- x >= thresholds[names(x)]
      if (any(valid)) {
        names(which.max(x[valid]))[[1]]
      } else {
        unclassified
      }
    }))
  }
  valid <- sweep(probabilities, 2, thresholds, FUN = ">=")
  has_valid <- rowSums(valid) > 0L
  out <- rep(unclassified, nrow(probabilities))
  if (any(has_valid)) {
    masked <- probabilities[has_valid, , drop = FALSE]
    masked[!valid[has_valid, , drop = FALSE]] <- -Inf
    out[has_valid] <- colnames(probabilities)[
      max.col(masked, ties.method = "first")
    ]
  }
  out
}

scomm_subprocess_env <- function(python) {
  python <- normalizePath(python, mustWork = FALSE)
  python_dir <- dirname(python)
  env_path <- dirname(python_dir)
  join_env <- function(var, values) {
    values <- values[nzchar(values)]
    values <- values[file.exists(values)]
    current <- Sys.getenv(var, unset = "")
    current_values <- strsplit(current, .Platform$path.sep, fixed = TRUE)[[1]]
    current_values <- current_values[nzchar(current_values)]
    paste(unique(c(values, current_values)), collapse = .Platform$path.sep)
  }
  env <- c(
    HOME = Sys.getenv("HOME", unset = "~"),
    TMPDIR = Sys.getenv("TMPDIR", unset = tempdir()),
    LANG = Sys.getenv("LANG", unset = "C.UTF-8"),
    LC_ALL = Sys.getenv("LC_ALL", unset = "C.UTF-8"),
    RETICULATE_PYTHON = python,
    RETICULATE_PYTHON_ENV = "",
    PYTHONNOUSERSITE = "1",
    PYTHONPATH = "",
    PYTHONHOME = "",
    PIP_USER = "0",
    PATH = join_env(
      "PATH",
      c(
        python_dir,
        file.path(env_path, "bin"),
        file.path(env_path, "Library", "bin"),
        file.path(env_path, "Scripts")
      )
    ),
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    NUMBA_NUM_THREADS = "1",
    KMP_WARNINGS = "0",
    KMP_DUPLICATE_LIB_OK = "TRUE"
  )
  if (is_linux()) {
    env <- c(
      env,
      LD_LIBRARY_PATH = join_env(
        "LD_LIBRARY_PATH",
        c(
          file.path(env_path, "lib"),
          file.path(env_path, "lib64"),
          file.path(env_path, "Library", "lib")
        )
      )
    )
  }
  if (is_osx()) {
    env <- c(
      env,
      DYLD_FALLBACK_LIBRARY_PATH = join_env(
        "DYLD_FALLBACK_LIBRARY_PATH",
        c(
          file.path(env_path, "lib"),
          file.path(env_path, "lib64")
        )
      )
    )
  }
  env <- c(
    env,
    TF_USE_LEGACY_KERAS = "1",
    TF_NUM_INTRAOP_THREADS = "1",
    TF_NUM_INTEROP_THREADS = "1",
    CUDA_VISIBLE_DEVICES = "-1"
  )
  if (.Platform$OS.type == "windows") {
    env <- c(
      env,
      Sys.getenv(c(
        "SystemRoot",
        "TEMP",
        "TMP",
        "USERPROFILE",
        "APPDATA",
        "LOCALAPPDATA"
      ))
    )
  }
  env
}
