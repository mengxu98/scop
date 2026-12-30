spatalk_package_version <- function() {
  desc <- tryCatch(utils::packageDescription("SpaTalk"), error = function(e) {
    NULL
  })
  if (is.null(desc)) {
    NA_character_
  } else {
    as.character(desc$Version %||% NA_character_)
  }
}

spatalk_component <- function(object, name, default = NULL) {
  if (isS4(object) && name %in% methods::slotNames(object)) {
    return(methods::slot(object, name))
  }
  if (is.list(object) && name %in% names(object)) {
    return(object[[name]])
  }
  default
}

spatalk_load_data <- function(name, species) {
  env <- new.env(parent = emptyenv())
  utils::data(list = name, package = "SpaTalk", envir = env)
  if (!exists(name, envir = env, inherits = FALSE)) {
    log_message(
      "The {.pkg SpaTalk} dataset {.val {name}} is unavailable",
      message_type = "error"
    )
  }
  value <- get(name, envir = env, inherits = FALSE)
  value <- as.data.frame(value, stringsAsFactors = FALSE, check.names = FALSE)
  species_col <- intersect(c("species", "Species"), colnames(value))[1L]
  if (!is.na(species_col)) {
    keep <- tolower(as.character(value[[species_col]])) == tolower(species)
    value <- value[keep, , drop = FALSE]
  }
  if (nrow(value) == 0L) {
    log_message(
      "No {.pkg SpaTalk} {.val {name}} rows are available for {.val {species}}",
      message_type = "error"
    )
  }
  value
}

spatalk_call <- function(fun, args, extra = list()) {
  if (
    length(extra) > 0L && (is.null(names(extra)) || any(!nzchar(names(extra))))
  ) {
    log_message(
      "SpaTalk backend arguments in {.arg ...} must be named",
      message_type = "error"
    )
  }
  formal_names <- names(formals(fun))
  if (!"..." %in% formal_names) {
    extra <- extra[intersect(names(extra), setdiff(formal_names, names(args)))]
  }
  do.call(fun, c(args, extra))
}


spatalk_scoped_cci <- function(fun, extra) {
  if (!identical(extra$if_doParallel, FALSE)) {
    return(fun)
  }
  enclosing <- environment(fun)
  original <- mget(
    c(".lr_distance", ".get_tf_res", ".random_walk"),
    envir = enclosing,
    inherits = TRUE,
    ifnotfound = list(NULL)
  )
  signatures <- vapply(
    c(list(fun), original),
    function(f) {
      if (!is.function(f)) {
        return("")
      }
      rlang::hash(deparse(
        list(formals(f), body(f)),
        width.cutoff = 500L,
        control = "keepInteger"
      ))
    },
    character(1),
    USE.NAMES = FALSE
  )
  if (
    !identical(
      signatures,
      c(
        "28fc1a542928d00e94fd566d8402064e",
        "ade6bc1d314efdf9b4568c5aa4634bb2",
        "a21d6975fe298ff41bb3165baafa012c",
        "899ac206a72929486b0470063627aaaa"
      )
    )
  ) {
    return(fun)
  }
  local <- new.env(parent = enclosing)
  model <- original[[2L]]
  environment(model) <- environment(fun) <- local
  local$.get_tf_res <- model

  old_walk <- original[[3L]]
  local$.random_walk <- function(receptor_tf, ggi_res) {
    r <- unique(receptor_tf$receptor)
    if (
      length(r) != 1L ||
        anyNA(r) ||
        anyNA(ggi_res$src) ||
        anyNA(ggi_res$dest) ||
        anyNA(receptor_tf$tf)
    ) {
      return(old_walk(receptor_tf, ggi_res))
    }
    ids <- unique(c(r, ggi_res$src, ggi_res$dest))
    src <- match(ggi_res$src, ids)
    dst <- match(ggi_res$dest, ids)
    dest <- split(dst, factor(src, levels = seq_along(ids)))
    degrees <- lengths(dest)
    is_tf <- match(ids, receptor_tf$tf, nomatch = 0L)
    count <- integer(nrow(receptor_tf))
    for (i in seq_len(10000L)) {
      node <- 1L
      for (hop in seq_len(10L)) {
        n <- degrees[node]
        if (!n) {
          break
        }
        node <- dest[[node]][sample.int(n, 1L)]
        j <- is_tf[node]
        if (j) count[j] <- count[j] + 1L
      }
    }
    count / 10000
  }

  old_distance <- original[[1L]]
  mask <- source_matrix <- genes <- NULL
  usable <- FALSE
  local$.lr_distance <- function(
    st_data,
    cell_pair,
    lrdb,
    celltype_sender,
    celltype_receiver,
    per_num,
    pvalue
  ) {
    cols <- c("ligand", "receptor")
    if (!identical(st_data, source_matrix) || !identical(genes, lrdb[cols])) {
      source_matrix <<- st_data
      genes <<- lrdb[cols]
      v <- if (inherits(st_data, "dgCMatrix")) st_data@x else NULL
      selected <- unique(c(lrdb$ligand, lrdb$receptor))
      usable <<- nrow(lrdb) > 1L &&
        inherits(st_data, "dgCMatrix") &&
        !anyNA(selected) &&
        as.double(length(selected)) * ncol(st_data) <= 8e6 &&
        all(selected %in% rownames(st_data)) &&
        all(is.finite(v)) &&
        all(v == 0 | v >= sqrt(.Machine$double.xmin)) &&
        ncol(st_data) > 1L
      mask <<- if (usable) {
        as.matrix(st_data[selected, , drop = FALSE]) > 0
      } else {
        NULL
      }
    }
    m <- nrow(cell_pair)
    if (
      !usable ||
        !m ||
        m > .Machine$integer.max %/% 2L ||
        length(per_num) != 1L ||
        !is.finite(per_num) ||
        per_num < 1 ||
        per_num > .Machine$integer.max ||
        per_num != trunc(per_num) ||
        anyNA(match(
          c(cell_pair$cell_sender, cell_pair$cell_receiver),
          colnames(mask)
        ))
    ) {
      return(old_distance(
        st_data,
        cell_pair,
        lrdb,
        celltype_sender,
        celltype_receiver,
        per_num,
        pvalue
      ))
    }
    lhs <- match(lrdb$ligand, rownames(mask))
    rhs <- match(lrdb$receptor, rownames(mask))
    both <- function(s, t) {
      rowSums(mask[lhs, s, drop = FALSE] & mask[rhs, t, drop = FALSE])
    }
    observed <- both(cell_pair$cell_sender, cell_pair$cell_receiver)
    exceed <- integer(length(observed))
    half <- seq_len(m)
    restore_seed <- rng_seed_restorer()
    on.exit(restore_seed(), add = TRUE)
    for (j in seq_len(per_num)) {
      set.seed(j)
      ids <- sample.int(ncol(mask), m * 2L, replace = TRUE)
      exceed <- exceed + (both(ids[half], ids[m + half]) >= observed)
    }
    lrdb$celltype_sender <- celltype_sender
    lrdb$celltype_receiver <- celltype_receiver
    lrdb$lr_co_exp_num <- (observed / m) * m
    lrdb$lr_co_ratio <- observed / m
    lrdb$lr_co_ratio_pvalue <- exceed / per_num
    rownames(lrdb) <- NULL
    lrdb[lrdb$lr_co_ratio_pvalue < pvalue, , drop = FALSE]
  }
  fun
}

spatalk_validate_matrix <- function(x, name) {
  if (!is.matrix(x) && !methods::is(x, "Matrix") && !is_disk_matrix(x)) {
    log_message(
      "{.arg {name}} must resolve to a matrix",
      message_type = "error"
    )
  }
  if (
    is.null(rownames(x)) ||
      is.null(colnames(x)) ||
      anyNA(rownames(x)) ||
      anyNA(colnames(x)) ||
      any(!nzchar(rownames(x))) ||
      any(!nzchar(colnames(x))) ||
      anyDuplicated(rownames(x)) ||
      anyDuplicated(colnames(x))
  ) {
    log_message(
      "{.arg {name}} must have unique, non-missing row and column names",
      message_type = "error"
    )
  }
  if (matrix_value_issue(x) != 0L) {
    log_message(
      "{.arg {name}} must contain finite non-negative expression values",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

spatalk_input <- function(srt, group.by, assay, layer, image, coord.cols) {
  input <- spatial_communication_input(
    srt,
    group.by,
    assay,
    layer,
    image,
    coord.cols,
    "SpaTalk",
    function(x) spatalk_validate_matrix(x, "srt expression")
  )
  list(
    expression = input$expression,
    coords = input$coords$data,
    source = input$coords$source,
    cells = input$cells,
    labels = input$groups,
    assay = input$assay,
    plot_coordinates = input$plot_coordinates$coordinates,
    plot_source = input$plot_coordinates$source
  )
}

spatalk_reference_input <- function(
  reference,
  reference.group.by,
  assay,
  layer
) {
  if (!inherits(reference, "Seurat")) {
    log_message(
      "Spot-mode {.arg reference} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    !is.character(reference.group.by) ||
      length(reference.group.by) != 1L ||
      !reference.group.by %in% colnames(reference[[]])
  ) {
    log_message(
      "{.arg reference.group.by} must be one reference metadata column",
      message_type = "error"
    )
  }
  assay <- assay %||% SeuratObject::DefaultAssay(reference)
  expression <- GetAssayData5(reference, assay = assay, layer = layer)
  spatalk_validate_matrix(expression, "reference expression")
  labels <- as.character(reference[[]][
    colnames(expression),
    reference.group.by
  ])
  if (anyNA(labels) || any(!nzchar(labels))) {
    log_message(
      "{.arg reference.group.by} contains missing or empty labels",
      message_type = "error"
    )
  }
  list(expression = expression, labels = labels, assay = assay)
}

spatalk_normalize_ids <- function(x) {
  gsub("[ -]", "_", as.character(x))
}

spatalk_prepare_dec_result <- function(
  dec_result,
  spot_ids,
  reference_labels,
  source
) {
  if (!is.matrix(dec_result) && !methods::is(dec_result, "Matrix")) {
    log_message(
      "SpaTalk {.arg dec_result} from {.val {source}} must be a numeric matrix",
      message_type = "error"
    )
  }
  dec_result <- as.matrix(dec_result)
  if (
    !is.numeric(dec_result) ||
      nrow(dec_result) == 0L ||
      ncol(dec_result) == 0L ||
      is.null(rownames(dec_result)) ||
      is.null(colnames(dec_result)) ||
      anyNA(rownames(dec_result)) ||
      anyNA(colnames(dec_result)) ||
      any(!nzchar(rownames(dec_result))) ||
      any(!nzchar(colnames(dec_result))) ||
      anyDuplicated(rownames(dec_result)) ||
      anyDuplicated(colnames(dec_result))
  ) {
    log_message(
      "SpaTalk {.arg dec_result} from {.val {source}} must have unique spot and cell-type names",
      message_type = "error"
    )
  }
  if (any(!is.finite(dec_result)) || any(dec_result < 0)) {
    log_message(
      "SpaTalk {.arg dec_result} from {.val {source}} must contain finite non-negative weights",
      message_type = "error"
    )
  }
  missing_spots <- setdiff(spot_ids, rownames(dec_result))
  if (length(missing_spots) > 0L) {
    log_message(
      "SpaTalk {.arg dec_result} from {.val {source}} is missing {.val {length(missing_spots)}} selected spot{?s}",
      message_type = "error"
    )
  }
  dec_result <- dec_result[spot_ids, , drop = FALSE]
  if (any(rowSums(dec_result) <= 0)) {
    log_message(
      "SpaTalk {.arg dec_result} from {.val {source}} has selected spots with zero total weight",
      message_type = "error"
    )
  }
  normalized_types <- spatalk_normalize_ids(colnames(dec_result))
  normalized_reference <- spatalk_normalize_ids(unique(reference_labels))
  if (anyDuplicated(normalized_types) || anyDuplicated(normalized_reference)) {
    log_message(
      "SpaTalk cell-type names become duplicated after replacing spaces or hyphens with underscores",
      message_type = "error"
    )
  }
  unknown_types <- setdiff(normalized_types, normalized_reference)
  if (length(unknown_types) > 0L) {
    log_message(
      "SpaTalk {.arg dec_result} cell types are absent from {.arg reference.group.by}: {.val {paste(unknown_types, collapse = ', ')}}",
      message_type = "error"
    )
  }
  dec_result
}

spatalk_deconvolution_spec <- function(
  srt,
  input,
  reference_input,
  deconvolution,
  rctd.tool,
  dots
) {
  dec_result <- dots$dec_result %||% NULL
  dots$dec_result <- NULL
  if (identical(deconvolution, "NNLM")) {
    if (!is.null(dec_result)) {
      log_message(
        "Do not supply {.arg dec_result} with {.arg deconvolution = 'NNLM'}; use {.val RCTD} or {.val none}",
        message_type = "error"
      )
    }
    return(list(
      method = 1L,
      dec_result = NULL,
      source = "SpaTalk NNLM",
      dots = dots
    ))
  }
  source <- "dec_result argument"
  if (identical(deconvolution, "RCTD") && is.null(dec_result)) {
    if (
      !is.character(rctd.tool) ||
        length(rctd.tool) != 1L ||
        is.na(rctd.tool) ||
        !nzchar(rctd.tool)
    ) {
      log_message(
        "{.arg rctd.tool} must be one non-empty tool name",
        message_type = "error"
      )
    }
    stored <- srt@tools[[rctd.tool]]
    dec_result <- stored$weights %||% NULL
    source <- paste0("srt@tools$", rctd.tool, "$weights")
    if (is.null(dec_result)) {
      log_message(
        "Stored RCTD weights are absent at {.code {source}}; run {.fn RunRCTD} first or provide {.arg dec_result}",
        message_type = "error"
      )
    }
    spatial_require_coordinate_contract(stored, "RunRCTD()")
  }
  if (is.null(dec_result)) {
    log_message(
      "{.arg deconvolution = 'none'} requires a named {.arg dec_result} matrix in {.arg ...}",
      message_type = "error"
    )
  }
  dec_result <- spatalk_prepare_dec_result(
    dec_result = dec_result,
    spot_ids = input$cells,
    reference_labels = reference_input$labels,
    source = source
  )
  list(method = 2L, dec_result = dec_result, source = source, dots = dots)
}

spatalk_pick_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0L) NULL else hit[[1L]]
}

spatalk_plot_composition <- function(deconv, spot_ids) {
  deconv <- as.matrix(deconv)
  if (nrow(deconv) == 0L || ncol(deconv) == 0L) {
    log_message(
      "SpaTalk spot results do not contain a deconvolution matrix for spatial plotting",
      message_type = "error"
    )
  }
  row_hit <- !is.null(rownames(deconv)) && all(spot_ids %in% rownames(deconv))
  col_hit <- !is.null(colnames(deconv)) && all(spot_ids %in% colnames(deconv))
  if (isTRUE(row_hit) && isTRUE(col_hit)) {
    log_message(
      "SpaTalk deconvolution orientation is ambiguous for spatial plotting",
      message_type = "error"
    )
  }
  if (isTRUE(col_hit)) {
    deconv <- t(deconv)
  }
  if (!isTRUE(row_hit) && !isTRUE(col_hit)) {
    log_message(
      "SpaTalk deconvolution does not contain all selected spot identifiers",
      message_type = "error"
    )
  }
  deconv[spot_ids, , drop = FALSE]
}

spatalk_long_table <- function(lr_table) {
  lr_table <- as.data.frame(
    lr_table %||% data.frame(),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (nrow(lr_table) == 0L) {
    log_message(
      "The official {.pkg SpaTalk} backend returned no ligand-receptor interactions",
      message_type = "error"
    )
  }
  required_map <- list(
    sender = c("celltype_sender", "sender", "source"),
    receiver = c("celltype_receiver", "receiver", "target"),
    ligand = "ligand",
    receptor = "receptor"
  )
  out <- lr_table
  for (target in names(required_map)) {
    source <- spatalk_pick_col(out, required_map[[target]])
    if (is.null(source)) {
      log_message(
        "SpaTalk LR output is missing {.field {target}}",
        message_type = "error"
      )
    }
    out[[target]] <- as.character(out[[source]])
  }
  score_col <- spatalk_pick_col(out, c("score", "lr_co_ratio", "lr_co_exp_num"))
  pvalue_col <- spatalk_pick_col(out, "lr_co_ratio_pvalue")
  pathway_col <- spatalk_pick_col(
    out,
    c("pathway_name", "pathway", "classification")
  )
  out$interaction_name <- paste(out$ligand, out$receptor, sep = "_")
  out$pathway_name <- if (is.null(pathway_col)) {
    NA_character_
  } else {
    as.character(out[[pathway_col]])
  }
  out$score <- if (is.null(score_col)) {
    NA_real_
  } else {
    suppressWarnings(as.numeric(out[[score_col]]))
  }
  out$pvalue <- if (is.null(pvalue_col)) {
    NA_real_
  } else {
    suppressWarnings(as.numeric(out[[pvalue_col]]))
  }
  out$score_type <- if (identical(score_col, "score")) {
    "spatalk_score"
  } else {
    (score_col %||% "not_reported")
  }
  out$method <- "SpaTalk"
  standardize_long_df(out)
}

spatalk_pathway_table <- function(object, lr_table) {
  lr_path <- spatalk_component(object, "lr_path", list())
  pathways <- as.data.frame(
    lr_path$pathways %||% data.frame(),
    stringsAsFactors = FALSE
  )
  if (nrow(pathways) == 0L || nrow(lr_table) == 0L) {
    return(data.frame())
  }
  genes <- unique(c(
    as.character(lr_table$ligand),
    as.character(lr_table$receptor)
  ))
  src <- spatalk_pick_col(pathways, c("src", "source", "from"))
  dest <- spatalk_pick_col(pathways, c("dest", "target", "to"))
  keep <- rep(FALSE, nrow(pathways))
  if (!is.null(src)) {
    keep <- keep | as.character(pathways[[src]]) %in% genes
  }
  if (!is.null(dest)) {
    keep <- keep | as.character(pathways[[dest]]) %in% genes
  }
  unique(pathways[keep, , drop = FALSE])
}


#' @title Run official SpaTalk spatial communication analysis
#'
#' @description
#' Run official SpaTalk for single-cell spatial data or spot data
#' with a single-cell reference. Results are stored as a compact method bundle
#' and added to SCOP's unified CCC table.
#'
#' @param srt Deprecated alias for `object`; supply exactly one of the two. It
#' will be removed in scop 1.0.0.
#' @param object A `Seurat` spatial object.
#' @param group.by Metadata column containing cell labels for single-cell mode.
#' @param mode Analysis mode. `"auto"` selects spot mode when `reference` is
#'   supplied and single-cell mode otherwise.
#' @param reference Optional single-cell `Seurat` reference for spot mode.
#' @param reference.group.by Cell-type column in `reference`.
#' @param species SpaTalk species database.
#' @param assay,layer Spatial assay and raw-count layer.
#' @param reference.assay,reference.layer Reference assay and raw-count layer.
#' @param image Explicit spatial image. Required for multi-image objects.
#' @param coord.cols Metadata coordinate columns used when no image is present.
#' @param deconvolution Spot deconvolution mode. `"NNLM"` runs SpaTalk method 1;
#'   `"RCTD"` reuses `srt@tools[[rctd.tool]]$weights` from [RunRCTD()] (or an
#'   explicitly supplied `dec_result`); `"none"` requires a named external
#'   `dec_result` matrix in `...`. Imported matrices use SpaTalk method 2.
#' @param rctd.tool Tool key containing stored RCTD weights when
#'   `deconvolution = "RCTD"`.
#' @param result.name Stored result name.
#' @param store.object Whether to store the full upstream SpaTalk object.
#' @param overwrite Whether to replace an existing named result.
#' @param backend Backend used only for SCOP CCC result aggregation.
#' @param verbose Whether to print progress messages.
#' @param ... Arguments passed to other functions.
#' @return The input `Seurat` object with `srt@tools$SpaTalk` and unified CCC
#'   results updated.
#' @references <https://github.com/ZJUFanLab/SpaTalk>
#' @export
#'
#' @examples
#' \dontrun{
#' example_dir <- system.file("extdata", package = "SpaTalk")
#' load(file.path(example_dir, "starmap_data.rda"))
#' load(file.path(example_dir, "starmap_meta.rda"))
#' rownames(starmap_meta) <- starmap_meta$cell
#' spatial <- SeuratObject::CreateSeuratObject(
#'   counts = Matrix::Matrix(as.matrix(starmap_data), sparse = TRUE),
#'   meta.data = starmap_meta
#' )
#' set.seed(1)
#' spatial <- RunSpaTalk(
#'   spatial, group.by = "celltype", mode = "single_cell",
#'   species = "Mouse", coord.cols = c("x", "y"),
#'   if_doParallel = FALSE, backend = "r"
#' )
#' SpaTalkPlot(spatial, plot_type = "network")
#' SpaTalkPlot(spatial, plot_type = "bubble", top_n = 8)
#' SpaTalkPlot(spatial, plot_type = "pathway", top_n = 8)
#' SpaTalkPlot(spatial, plot_type = "tf")
#' CCCNetworkPlot(spatial, method = "SpaTalk", plot_type = "spatial")
#' }
RunSpaTalk <- function(
  object,
  group.by,
  mode = c("auto", "single_cell", "spot"),
  reference = NULL,
  reference.group.by = NULL,
  species = c("Human", "Mouse"),
  assay = NULL,
  layer = "counts",
  reference.assay = NULL,
  reference.layer = "counts",
  image = NULL,
  coord.cols = c("col", "row"),
  deconvolution = c("NNLM", "RCTD", "none"),
  rctd.tool = "RCTD",
  result.name = "default",
  store.object = c("minimal", "full"),
  overwrite = FALSE,
  backend = c("cpp", "r"),
  verbose = TRUE,
  srt = NULL,
  ...
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  mode <- match.arg(mode)
  species <- match.arg(species)
  deconvolution <- match.arg(deconvolution)
  store.object <- match.arg(store.object)
  backend <- match.arg(backend)
  if (identical(mode, "auto")) {
    mode <- if (is.null(reference)) "single_cell" else "spot"
  }
  if (
    !is.character(result.name) ||
      length(result.name) != 1L ||
      is.na(result.name) ||
      !nzchar(result.name)
  ) {
    log_message(
      "{.arg result.name} must be one non-empty string",
      message_type = "error"
    )
  }
  validate_scalar_flag(overwrite, "overwrite")
  input <- spatalk_input(srt, group.by, assay, layer, image, coord.cols)
  existing <- srt@tools[["SpaTalk"]]
  if (!is.null(existing$results[[result.name]]) && !isTRUE(overwrite)) {
    log_message(
      "SpaTalk result {.val {result.name}} already exists; set {.arg overwrite = TRUE}",
      message_type = "error"
    )
  }
  reference_input <- NULL
  if (identical(mode, "spot")) {
    reference_input <- spatalk_reference_input(
      reference,
      reference.group.by,
      reference.assay,
      reference.layer
    )
    if (
      length(intersect(
        rownames(input$expression),
        rownames(reference_input$expression)
      )) <
        2L
    ) {
      log_message(
        "SpaTalk spot and reference inputs must share at least two genes",
        message_type = "error"
      )
    }
  }
  dots <- list(...)
  spot_max_cell <- dots$spot_max_cell %||%
    if (identical(mode, "single_cell")) 1L else 30L
  deconvolution_spec <- NULL
  if (identical(mode, "spot")) {
    deconvolution_spec <- spatalk_deconvolution_spec(
      srt = srt,
      input = input,
      reference_input = reference_input,
      deconvolution = deconvolution,
      rctd.tool = rctd.tool,
      dots = dots
    )
    dots <- deconvolution_spec$dots
  }

  spatalk_installed <- all(vapply(
    check_r(c("NNLM", "SpaTalk"), install = FALSE, verbose = FALSE),
    isTRUE,
    logical(1)
  ))
  if (!spatalk_installed) {
    check_r(c("linxihui/NNLM", "ZJUFanLab/SpaTalk"), verbose = FALSE)
  }
  create_fun <- get_namespace_fun("SpaTalk", "createSpaTalk")
  if (is_disk_matrix(input$expression)) {
    create_fun <- spatalk_scoped_create(create_fun)
  }
  dec_fun <- get_namespace_fun("SpaTalk", "dec_celltype")
  find_fun <- get_namespace_fun("SpaTalk", "find_lr_path")
  cci_fun <- get_namespace_fun("SpaTalk", "dec_cci_all")
  cci_fun <- spatalk_scoped_cci(cci_fun, dots)
  lrpairs <- spatalk_load_data("lrpairs", species)
  pathways <- spatalk_load_data("pathways", species)

  meta <- data.frame(
    id = input$cells,
    x = as.numeric(input$coords$x),
    y = as.numeric(input$coords$y),
    stringsAsFactors = FALSE
  )
  colnames(meta)[1L] <- if (identical(mode, "single_cell")) "cell" else "spot"
  native <- spatalk_call(
    create_fun,
    list(
      st_data = disk_backend_matrix(input$expression, "SpaTalk"),
      st_meta = meta,
      species = species,
      if_st_is_sc = identical(mode, "single_cell"),
      spot_max_cell = spot_max_cell,
      celltype = if (identical(mode, "single_cell")) input$labels else NULL
    ),
    dots
  )
  if (identical(mode, "spot")) {
    if (
      is_disk_matrix(input$expression) ||
        is_disk_matrix(reference_input$expression)
    ) {
      dec_fun <- spatalk_scoped_dec(dec_fun)
    }
    native <- spatalk_call(
      dec_fun,
      list(
        object = native,
        sc_data = disk_backend_matrix(
          reference_input$expression,
          "SpaTalk reference"
        ),
        sc_celltype = reference_input$labels,
        method = deconvolution_spec$method,
        dec_result = deconvolution_spec$dec_result
      ),
      dots
    )
  }
  native <- spatalk_call(
    find_fun,
    list(object = native, lrpairs = lrpairs, pathways = pathways),
    dots
  )
  native <- spatalk_call(cci_fun, list(object = native), dots)

  lr_table <- as.data.frame(
    spatalk_component(native, "lrpair", data.frame()),
    stringsAsFactors = FALSE
  )
  tf_table <- as.data.frame(
    spatalk_component(native, "tf", data.frame()),
    stringsAsFactors = FALSE
  )
  long_table <- spatalk_long_table(lr_table)
  pathway_table <- spatalk_pathway_table(native, lr_table)
  deconv <- spatalk_component(native, "coef", matrix())
  result <- list(
    lr_table = lr_table,
    pathway_table = pathway_table,
    tf_table = tf_table,
    deconvolution = deconv,
    long_table = long_table,
    native_object = if (identical(store.object, "full")) native else NULL
  )
  result$spatial_plot <- if (identical(mode, "spot")) {
    ccc_spatial_plot_payload_from_composition(
      coordinates = input$plot_coordinates,
      composition = spatalk_plot_composition(deconv, input$cells),
      source = input$plot_source,
      analysis_level = mode
    )
  } else {
    ccc_spatial_plot_payload_from_labels(
      coordinates = input$plot_coordinates,
      labels = stats::setNames(input$labels, input$cells),
      source = input$plot_source,
      analysis_level = mode
    )
  }
  result <- spatial_tag_coordinate_contract(result)
  results <- existing$results %||% list()
  results[[result.name]] <- result
  parameters <- list(
    group.by = group.by,
    mode = mode,
    species = species,
    assay = input$assay,
    layer = layer,
    reference.assay = reference_input$assay %||% reference.assay,
    reference.layer = reference.layer,
    image = input$source$image %||% image,
    coord.cols = coord.cols,
    coordinate_space = "raw",
    deconvolution = deconvolution,
    result.name = result.name,
    deconvolution_source = deconvolution_spec$source %||% "single-cell labels",
    rctd.tool = if (identical(deconvolution, "RCTD")) rctd.tool else NULL,
    dec_result_dimensions = if (is.null(deconvolution_spec$dec_result)) {
      NULL
    } else {
      dim(deconvolution_spec$dec_result)
    },
    store.object = store.object,
    spot_max_cell = spot_max_cell,
    backend = backend,
    backend_scope = "unified CCC result aggregation",
    backend_args = dots
  )
  bundle <- list(
    method = "SpaTalk",
    results = results,
    active_result = result.name,
    long_table = long_table,
    primary_table = long_table,
    cells = input$cells,
    coordinates = input$coords,
    parameters = parameters,
    summary = list(
      result_name = result.name,
      mode = mode,
      n_interactions = nrow(long_table),
      n_pathway_edges = nrow(pathway_table),
      n_tf_rows = nrow(tf_table),
      store_object = store.object
    ),
    provenance = list(
      producer = "RunSpaTalk",
      backend_id = "spatalk",
      backend_version = spatalk_package_version(),
      repository = "ZJUFanLab/SpaTalk"
    )
  )
  bundle <- spatial_tag_coordinate_contract(bundle)
  validate_result_bundle(
    bundle,
    label = "SpaTalk",
    empty_message = "SpaTalk result bundle has no communication rows"
  )
  srt@tools[["SpaTalk"]] <- bundle
  srt <- ccc_update_unified_bundle(
    srt,
    method = "SpaTalk",
    bundle = bundle,
    backend = backend
  )
  log_message(
    "SpaTalk analysis completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}


#' @title Plot stored SpaTalk results
#'
#' @description Plot a stored SpaTalk communication result without rerunning
#' the analysis.
#'
#' @param object A `Seurat` object with SpaTalk results.
#' @param result.name Stored SpaTalk result name.
#' @param plot_type Network, ligand-receptor bubble, pathway bubble, or
#'   receptor-TF view.
#'   When the backend does not label interactions by pathway, the pathway view
#'   uses exact directed ligand-to-receptor edges in the stored pathway
#'   annotation. It shows the associated interaction scores, not an independent
#'   statistical test of pathway activity.
#' @param theme_use,theme_args Theme name or function, plus extra theme arguments.
#' Applied to every plot type, including the delegated CCC views.
#' @param ... Arguments passed to other functions.
#' @return A `ggplot` or compatible plot object.
#' @export
SpaTalkPlot <- function(
  object,
  result.name = NULL,
  plot_type = c("network", "bubble", "pathway", "tf"),
  theme_use = "theme_scop",
  theme_args = list(),
  ...
) {
  plot_type <- match.arg(plot_type)
  stored <- tool_bundle_get_result(object, "SpaTalk", result.name)
  spatial_require_coordinate_contract(stored$result, "RunSpaTalk()")
  if (!identical(plot_type, "tf")) {
    bundle <- stored$bundle
    long_table <- stored$result$long_table %||%
      spatalk_long_table(stored$result$lr_table)
    if (identical(plot_type, "pathway")) {
      pathway <- long_table$pathway_name
      known <- !is.na(pathway) & nzchar(pathway) & pathway != "Unclassified"
      if (!any(known)) {
        edges <- stored$result$pathway_table
        if (!all(c("src", "dest", "pathway") %in% names(edges))) {
          log_message(
            "The stored SpaTalk result has no pathway labels",
            message_type = "error"
          )
        }
        edges <- unique(data.frame(
          ligand = as.character(edges$src),
          receptor = as.character(edges$dest),
          pathway_name = as.character(edges$pathway)
        ))
        edges <- edges[
          stats::complete.cases(edges) & nzchar(edges$pathway_name),
          ,
          drop = FALSE
        ]
        long_table$pathway_name <- NULL
        long_table <- dplyr::inner_join(
          long_table,
          edges,
          by = c("ligand", "receptor"),
          relationship = "many-to-many"
        )
        if (!nrow(long_table)) {
          log_message(
            "The stored SpaTalk result has no pathway labels or matching directed ligand-receptor pathway edges",
            message_type = "error"
          )
        }
      } else {
        long_table <- long_table[known, , drop = FALSE]
      }
      long_table$classification <- long_table$pathway_name
      long_table$interaction_label <- stringr::str_wrap(
        long_table$pathway_name,
        width = 32
      )
    }
    bundle$active_result <- stored$result.name
    bundle$long_table <- long_table
    bundle$primary_table <- long_table
    object@tools[["SpaTalk"]] <- spatial_tag_coordinate_contract(bundle)
    plot_object <- ccc_update_unified_bundle(
      object,
      method = "SpaTalk",
      bundle = bundle,
      backend = "r"
    )
    if (identical(plot_type, "network")) {
      return(CCCNetworkPlot(
        object = plot_object,
        method = "SpaTalk",
        plot_type = "circle",
        theme_use = theme_use,
        theme_args = theme_args,
        ...
      ))
    }
    dots <- list(...)
    dots$display_by <- dots$display_by %||% "interaction"
    dots$value <- dots$value %||% "score"
    return(do.call(
      CCCHeatmap,
      c(
        list(
          object = plot_object,
          method = "SpaTalk",
          plot_type = if (identical(plot_type, "pathway")) {
            "pathway_bubble"
          } else {
            "bubble"
          },
          theme_use = theme_use,
          theme_args = theme_args
        ),
        dots
      )
    ))
  }
  tf <- stored$result$tf_table
  if (!is.data.frame(tf) || nrow(tf) == 0L) {
    log_message(
      "The stored SpaTalk result has no receptor-TF rows",
      message_type = "error"
    )
  }
  receptor <- spatalk_pick_col(tf, "receptor")
  tf_col <- spatalk_pick_col(tf, c("tf", "target_tf", "transcription_factor"))
  receiver <- spatalk_pick_col(tf, c("receiver", "celltype_receiver"))
  score <- spatalk_pick_col(tf, c("score", "n_target", "n_hop"))
  if (is.null(receptor) || is.null(tf_col)) {
    log_message(
      "SpaTalk receptor-TF rows are missing receptor or TF columns",
      message_type = "error"
    )
  }
  plot_df <- data.frame(
    receptor = as.character(tf[[receptor]]),
    tf = as.character(tf[[tf_col]]),
    receiver = if (is.null(receiver)) {
      "Receiver"
    } else {
      as.character(tf[[receiver]])
    },
    score = if (is.null(score)) {
      1
    } else {
      suppressWarnings(as.numeric(tf[[score]]))
    },
    stringsAsFactors = FALSE
  )
  plot_df$score[!is.finite(plot_df$score)] <- 1
  dots <- list(...)
  palette <- dots$cell_palette %||% dots$palette %||% "Chinese"
  groups <- ccc_group_levels(plot_df$receiver)
  colors <- ccc_cell_palcolor(
    object,
    "SpaTalk",
    palette,
    dots$cell_palcolor %||% dots$palcolor,
    groups
  )
  colors <- spatial_palette_colors(groups, palette = palette, palcolor = colors)
  receptor_levels <- sort(unique(plot_df$receptor))
  tf_levels <- sort(unique(plot_df$tf))
  plot_df$x <- match(plot_df$receptor, receptor_levels)
  plot_df$y <- match(plot_df$tf, tf_levels)
  buckets <- split(
    seq_len(nrow(plot_df)),
    interaction(plot_df$receptor, plot_df$tf, drop = TRUE)
  )
  max_points <- max(lengths(buckets))
  for (idx in buckets[lengths(buckets) > 1L]) {
    idx <- idx[order(plot_df$receiver[idx])]
    cols <- ceiling(sqrt(length(idx)))
    row <- (seq_along(idx) - 1L) %/% cols
    rows <- split(idx, row)
    for (j in seq_along(rows)) {
      points <- rows[[j]]
      if (length(points) > 1L) {
        plot_df$x[points] <- plot_df$x[points] +
          seq(-0.32, 0.32, length.out = length(points))
      }
      if (length(rows) > 1L) {
        plot_df$y[points] <- plot_df$y[points] +
          seq(-0.22, 0.22, length.out = length(rows))[[j]]
      }
    }
  }
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data[["x"]],
      y = .data[["y"]],
      size = .data[["score"]],
      color = .data[["receiver"]]
    )
  ) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(receptor_levels),
      labels = receptor_levels,
      expand = ggplot2::expansion(add = 0.3)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq_along(tf_levels),
      labels = tf_levels,
      expand = ggplot2::expansion(add = 0.26)
    ) +
    ggplot2::scale_colour_manual(values = colors) +
    ggplot2::labs(
      x = "Receptor",
      y = "Transcription factor",
      color = "Receiver",
      size = "Score"
    ) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::guides(
      color = ggplot2::guide_legend(override.aes = list(size = 3.4, alpha = 1))
    ) +
    ggplot2::theme(
      legend.justification.right = c(0, 0.5),
      panel.grid.major = ggplot2::element_line(
        colour = "grey92",
        linewidth = 0.25
      ),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  sized <- thisplot::plot_autosize(
    p,
    panel_width = max(
      65,
      length(receptor_levels) * (8 + 5 * ceiling(sqrt(max_points)))
    ),
    panel_height = max(36, length(tf_levels) * 18),
    base_size = NULL
  )
  attr(p, "size") <- attr(sized, "size")
  p
}

spatalk_reference_means <- function(sc_ndata, sc_celltype, if_doParallel) {
  cells <- match(colnames(sc_ndata), sc_celltype$cell)
  labels <- as.character(sc_celltype$celltype[cells])
  means <- deconv_group_means(sc_ndata, factor(labels, levels = unique(labels)))
  colnames(means) <- make.names(colnames(means), unique = TRUE)
  means[, order(colnames(means)), drop = FALSE]
}

spatalk_spatial_fit <- function(ref, expression, threads) {
  fit <- get_namespace_fun("NNLM", "nnlm")
  deconv_apply(expression, 2L, function(block) {
    t(
      fit(
        x = as.matrix(ref),
        y = as.matrix(block),
        method = "lee",
        loss = "mkl",
        n.threads = threads
      )$coefficients
    )
  })
}

spatalk_scoped_dec <- function(fun) {
  expected <- quote(NNLM::nnlm(
    x = as.matrix(sc_ref),
    y = as.matrix(st_ndata),
    method = "lee",
    loss = "mkl",
    n.threads = n.threads
  ))
  replace_fit <- function(expr) {
    if (identical(expr, expected)) {
      return(quote(list(
        coefficients = t(.scop_fit(sc_ref, st_ndata, n.threads))
      )))
    }
    if (!is.call(expr) || length(expr) < 2L) {
      return(expr)
    }
    for (i in 2:length(expr)) {
      if (!identical(expr[[i]], quote(expr = ))) {
        expr[i] <- list(replace_fit(expr[[i]]))
      }
    }
    expr
  }
  rewritten <- replace_fit(body(fun))
  if (identical(rewritten, body(fun))) {
    return(fun)
  }
  scope <- new.env(parent = environment(fun))
  scope$.generate_ref <- spatalk_reference_means
  scope$.scop_fit <- spatalk_spatial_fit
  scope$.st_dist <- spatalk_distances
  generate <- get0(".generate_newmeta_cell", envir = environment(fun))
  if (
    is.function(generate) &&
      ".generate_newmeta_spot" %in% all.names(body(generate))
  ) {
    scope$.generate_newmeta_cell <- function(
      newmeta,
      st_ndata,
      sc_ndata,
      sc_celltype,
      iter_num,
      n_cores,
      if_doParallel
    ) {
      if (
        if_doParallel ||
          !inherits(sc_ndata, "dgCMatrix") ||
          ncol(newmeta) != 5L ||
          !isTRUE(iter_num >= 1L)
      ) {
        return(generate(
          newmeta,
          st_ndata,
          sc_ndata,
          sc_celltype,
          iter_num,
          n_cores,
          if_doParallel
        ))
      }
      spatalk_reconstruct(newmeta, st_ndata, sc_ndata, sc_celltype, iter_num)
    }
  }
  body(fun) <- rewritten
  environment(fun) <- scope
  fun
}

spatalk_scoped_create <- function(fun) {
  if (!".percent_cell" %in% all.names(body(fun))) {
    return(fun)
  }
  scope <- new.env(parent = environment(fun))
  scope$apply <- function(X, MARGIN, FUN, ...) {
    if (
      identical(MARGIN, 2) &&
        identical(substitute(FUN), quote(.percent_cell)) &&
        inherits(X, "dgCMatrix") &&
        !anyNA(X@x)
    ) {
      return(disk_col_nnz(X))
    }
    base::apply(X, MARGIN, FUN, ...)
  }
  environment(fun) <- scope
  fun
}

spatalk_distances <- function(st_meta) {
  distances <- stats::dist(cbind(st_meta$x, st_meta$y))
  deconv_native()$deconv_distances(distances, as.character(st_meta[, 1L]))
}

spatalk_reconstruct <- function(
  newmeta,
  st_ndata,
  sc_ndata,
  sc_celltype,
  iter_num
) {
  ids <- match(sc_celltype$cell, colnames(sc_ndata))
  pools <- split(ids, sc_celltype$celltype)
  if (anyNA(ids) || !all(newmeta$celltype %in% names(pools))) {
    stop("Missing SpaTalk reference cells")
  }
  predict <- deconv_native()$deconv_prediction
  spots <- unique(newmeta$spot)
  groups <- split(seq_len(nrow(newmeta)), factor(newmeta$spot, levels = spots))
  cells <- character(nrow(newmeta))
  correlations <- numeric(nrow(newmeta))
  for (i in seq_along(spots)) {
    rows <- groups[[i]]
    target <- as.numeric(st_ndata[, spots[i]])
    candidates <- pools[as.character(newmeta$celltype[rows])]
    sizes <- lengths(candidates)
    selected <- integer(length(rows))
    best <- -Inf
    winner <- NULL
    missing_score <- FALSE
    for (k in seq_len(iter_num)) {
      for (j in seq_along(candidates)) {
        selected[j] <- candidates[[j]][sample.int(sizes[j], 1L)]
      }
      score <- stats::cor(target, predict(sc_ndata, selected))
      if (is.na(score)) {
        missing_score <- TRUE
      }
      if (!is.na(score) && score > best) {
        best <- score
        winner <- selected
      }
    }
    if (is.null(winner)) {
      stop("No finite SpaTalk reconstruction correlation")
    }
    cells[rows] <- colnames(sc_ndata)[winner]
    correlations[rows] <- if (missing_score) NA_real_ else best
  }
  newmeta$cell_id <- cells
  newmeta$cor <- correlations
  newmeta <- newmeta[unlist(groups, use.names = FALSE), , drop = FALSE]
  newmeta$cell <- paste0("C", seq_len(nrow(newmeta)))
  newmeta[, c(8L, 4L, 5L, 3:1, 7L, 6L)]
}
