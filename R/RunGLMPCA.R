#' @title Run generalized principal components analysis (GLMPCA)
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunUMAP2
#' @param object An object.
#' Can be a Seurat object, an assay object, or a matrix-like object.
#' @param L The number of components to be computed.
#' @param fam The family of the generalized linear model to be used.
#' Currently supported values are `"poi"`, `"nb"`, `"nb2"`, `"binom"`, `"mult"`, and `"bern"`.
#' @param rev.gmlpca Whether to perform reverse GLMPCA (i.e., transpose the input matrix) before running the analysis.
#' @param ndims.print The dimensions (number of components) to print in the output.
#' @param nfeatures.print The number of features to print in the output.
#' @param reduction.name Reduction to be stored in the Seurat object.
#' @param reduction.key The prefix for the column names of the basis vectors.
#' @param ... Arguments passed to other functions.
#' @rdname RunGLMPCA
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunGLMPCA(pancreas_sub)
#' CellDimPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   reduction = "glmpca"
#' )
RunGLMPCA <- function(object, ...) {
  UseMethod(generic = "RunGLMPCA", object = object)
}

#' @rdname RunGLMPCA
#' @method RunGLMPCA Seurat
#' @export
RunGLMPCA.Seurat <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  L = 5,
  fam = c("poi", "nb", "nb2", "binom", "mult", "bern"),
  rev.gmlpca = FALSE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.name = "glmpca",
  reduction.key = "GLMPC_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  features <- features %||% SeuratObject::VariableFeatures(object = object)
  assay <- assay %||% SeuratObject::DefaultAssay(object = object)
  assay.data <- Seurat::GetAssay(object = object, assay = assay)
  reduction.data <- RunGLMPCA(
    object = assay.data,
    assay = assay,
    layer = layer,
    features = features,
    L = L,
    fam = fam,
    rev.gmlpca = rev.gmlpca,
    ndims.print = ndims.print,
    nfeatures.print = nfeatures.print,
    reduction.key = reduction.key,
    verbose = verbose,
    ...
  )
  object[[reduction.name]] <- reduction.data
  object <- Seurat::LogSeuratCommand(object = object)
  return(object)
}

#' @rdname RunGLMPCA
#' @method RunGLMPCA Assay
#' @export
RunGLMPCA.Assay <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  L = 5,
  fam = c("poi", "nb", "nb2", "binom", "mult", "bern"),
  rev.gmlpca = FALSE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.key = "GLMPC_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  features <- features %||% SeuratObject::VariableFeatures(object = object)
  data.use <- GetAssayData5(
    object = object,
    layer = layer,
    ...
  )
  data.use <- disk_variable_features(data.use, features)
  reduction.data <- RunGLMPCA(
    object = data.use,
    assay = assay,
    layer = layer,
    L = L,
    fam = fam,
    rev.gmlpca = rev.gmlpca,
    ndims.print = ndims.print,
    nfeatures.print = nfeatures.print,
    reduction.key = reduction.key,
    verbose = verbose,
    ...
  )
  return(reduction.data)
}

#' @rdname RunGLMPCA
#' @method RunGLMPCA Assay5
#' @export
RunGLMPCA.Assay5 <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  L = 5,
  fam = c("poi", "nb", "nb2", "binom", "mult", "bern"),
  rev.gmlpca = FALSE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.key = "GLMPC_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  RunGLMPCA.Assay(
    object = object,
    assay = assay,
    layer = layer,
    features = features,
    L = L,
    fam = fam,
    rev.gmlpca = rev.gmlpca,
    ndims.print = ndims.print,
    nfeatures.print = nfeatures.print,
    reduction.key = reduction.key,
    verbose = verbose,
    seed.use = seed.use,
    ...
  )
}

#' @rdname RunGLMPCA
#' @method RunGLMPCA default
#' @export
RunGLMPCA.default <- function(
  object,
  assay = NULL,
  layer = "counts",
  features = NULL,
  L = 5,
  fam = c("poi", "nb", "nb2", "binom", "mult", "bern"),
  rev.gmlpca = FALSE,
  ndims.print = 1:5,
  nfeatures.print = 30,
  reduction.key = "GLMPC_",
  verbose = TRUE,
  seed.use = 11,
  ...
) {
  check_r("glmpca", verbose = FALSE)
  if (!is.null(features)) {
    object <- disk_variable_features(object, features)
  }
  object <- disk_backend_matrix(object, "GLMPCA", dense = TRUE)
  if (inherits(object, "dgCMatrix")) {
    object <- as_matrix(object)
  }
  fam <- match.arg(fam)
  fit <- get_namespace_fun("glmpca", "glmpca")
  if (identical(fam, "poi")) {
    fit <- glmpca_poisson_scope(fit)
  }
  glmpca_results <- fit(Y = object, L = L, fam = fam, ...)
  glmpca_dimnames <- paste0(reduction.key, seq_len(L))
  factors <- as_matrix(glmpca_results$factors)
  loadings <- as_matrix(glmpca_results$loadings)
  colnames(x = factors) <- glmpca_dimnames
  colnames(x = loadings) <- glmpca_dimnames
  factors_l2_norm <- sqrt(Matrix::colSums(factors^2))
  class(glmpca_results) <- NULL
  glmpca_results$factors <- glmpca_results$loadings <- NULL
  reduction.data <- Seurat::CreateDimReducObject(
    embeddings = factors,
    key = reduction.key,
    loadings = loadings,
    stdev = factors_l2_norm,
    assay = assay,
    global = TRUE,
    misc = list(slot = layer, glmpca.results = glmpca_results)
  )
  if (verbose) {
    msg <- utils::capture.output(
      print(
        x = reduction.data,
        dims = ndims.print,
        nfeatures = nfeatures.print
      )
    )
    log_message(
      paste(msg, collapse = "\n"),
      multiline_indent = FALSE,
      timestamp = FALSE
    )
  }
  return(reduction.data)
}

glmpca_poisson_scope <- function(fit) {
  if (
    !is.function(fit) ||
      !identical(as.character(utils::packageVersion("glmpca")), "0.2.0") ||
      !capabilities("long.double") ||
      !identical(Sys.info()[["sysname"]], "Linux") ||
      !identical(Sys.info()[["machine"]], "x86_64")
  ) {
    return(fit)
  }
  namespace <- environment(fit)
  avagrad <- get_namespace_fun("glmpca", "avagrad_optimizer")
  if (!is.function(avagrad) || !identical(environment(avagrad), namespace)) {
    return(fit)
  }
  b <- body(avagrad)
  old_dev <- quote(dev[t] <- gf$dev_func(Y, rfunc(U, V, offsets), sz = sz))
  old_ig <- quote(
    ig <- gf$infograd(Y, rfunc(U, V, offsets), sz = sz, grad_only = TRUE)
  )
  loop_position <- which(vapply(
    as.list(b),
    function(x) {
      is.call(x) &&
        length(x) == 4L &&
        identical(x[[1L]], quote(`for`)) &&
        identical(x[[2L]], quote(t))
    },
    logical(1)
  ))
  if (length(loop_position) != 1L) {
    return(fit)
  }
  loop <- b[[loop_position]]
  statements <- as.list(loop[[4L]])
  match_stmt <- function(expr) {
    which(vapply(
      statements,
      identical,
      logical(1),
      expr,
      ignore.srcref = TRUE
    ))
  }
  d <- match_stmt(old_dev)
  g <- match_stmt(old_ig)
  if (length(d) != 1L || length(g) != 1L || d >= g) {
    return(fit)
  }
  statements[[d]] <- substitute(
    {
      fast_score <- if (
        identical(gf$glmpca_fam, "poi") && is.matrix(Y) && is.double(Y)
      ) {
        glmpca_poisson_devgrad_cpp(Y, rfunc(U, V, offsets))
      }
      if (length(fast_score)) dev[t] <- fast_score$dev else ORIGINAL
    },
    list(ORIGINAL = old_dev)
  )
  statements[[g]] <- substitute(
    {
      if (length(fast_score)) ig <- fast_score else ORIGINAL
    },
    list(ORIGINAL = old_ig)
  )
  loop[[4L]] <- as.call(statements)
  b[[loop_position]] <- loop
  scoped <- new.env(parent = namespace)
  scoped$glmpca_poisson_devgrad_cpp <- glmpca_poisson_devgrad_cpp
  environment(avagrad) <- scoped
  body(avagrad) <- b
  scoped$avagrad_optimizer <- avagrad
  environment(fit) <- scoped
  fit
}
