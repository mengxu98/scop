spatial_run_receipt_lines <- function(x, name) {
  if (is.null(x)) {
    return(character())
  }
  if (!is.character(x)) {
    log_message(
      "{.emph {name}} must be NULL or a character vector",
      message_type = "error"
    )
  }
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    return(character())
  }
  as.character(x)
}

spatial_run_receipt_quote <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    log_message(
      "{.emph {name}} must be one non-empty character string",
      message_type = "error"
    )
  }
  deparse1(x, width.cutoff = 500L)
}

spatial_run_receipt_package_available <- function(package) {
  is.character(package) &&
    length(package) == 1L &&
    !is.na(package) &&
    nzchar(package) &&
    nzchar(system.file(package = package))
}

spatial_run_receipt_display_scale <- function(srt, image) {
  if (is.null(image)) {
    return(NULL)
  }
  tryCatch(
    {
      resolved_image <- spatial_image_resolve(
        srt = srt,
        image = image,
        image_policy = "strict"
      )$image
      if (is.null(resolved_image)) {
        return(NULL)
      }
      spatial_image <- srt[[resolved_image]]
      candidates <- c("lowres", "hires")
      usable <- vapply(
        candidates,
        function(candidate) {
          scale <- spatial_image_scale_info(
            spatial_image,
            image.scale = candidate,
            required = FALSE
          )$scale
          length(scale) == 1L && is.finite(scale) && scale > 0
        },
        logical(1)
      )
      if (!any(usable)) {
        return(NULL)
      }
      candidates[[which(usable)[[1L]]]]
    },
    error = function(e) NULL
  )
}

spatial_run_receipt <- function(
  done,
  scope = NULL,
  saved = NULL,
  plot = NULL,
  inspect = NULL,
  status = c("completed", "partial"),
  replaced = FALSE,
  verbose = TRUE,
  .envir = parent.frame()
) {
  verbose <- thisutils::get_verbose(verbose)
  if (!isTRUE(verbose)) {
    return(invisible(NULL))
  }

  status <- match.arg(status)
  if (
    !is.character(done) || length(done) != 1L || is.na(done) || !nzchar(done)
  ) {
    log_message(
      "{.emph done} must be one non-empty character string",
      message_type = "error"
    )
  }
  scope <- spatial_run_receipt_lines(scope, "scope")
  saved <- spatial_run_receipt_lines(saved, "saved")
  plot <- spatial_run_receipt_lines(plot, "plot")
  inspect <- spatial_run_receipt_lines(inspect, "inspect")
  if (length(plot) > 1L) {
    log_message(
      "{.emph plot} must contain at most one non-empty string",
      message_type = "error"
    )
  }
  if (length(inspect) > 1L) {
    log_message(
      "{.emph inspect} must contain at most one non-empty string",
      message_type = "error"
    )
  }
  if (!is.logical(replaced) || length(replaced) != 1L || is.na(replaced)) {
    log_message(
      "{.emph replaced} must be one non-missing logical value",
      message_type = "error"
    )
  }
  if (!is.environment(.envir)) {
    log_message(".envir must be an environment", message_type = "error")
  }

  message_type <- if (identical(status, "completed")) "success" else "running"
  log_message(
    done,
    message_type = message_type,
    verbose = TRUE,
    .envir = .envir
  )

  if (length(scope) > 0L) {
    log_message(
      paste(c("{.field Scope}", scope), collapse = " "),
      level = 2,
      timestamp = FALSE,
      verbose = TRUE,
      .envir = .envir
    )
  }

  if (length(saved) > 0L) {
    saved_label <- if (isTRUE(replaced)) {
      "{.field Replaced}"
    } else {
      "{.field Saved}"
    }
    log_message(
      paste(c(saved_label, saved), collapse = " "),
      level = 2,
      timestamp = FALSE,
      verbose = TRUE,
      .envir = .envir
    )
  }

  next_lines <- if (length(plot) > 0L) plot else inspect
  next_label <- if (length(plot) > 0L) {
    "{.field Plot returned object}"
  } else {
    "{.field Inspect returned object}"
  }
  if (length(next_lines) > 0L) {
    next_call <- next_lines[[1L]]
    log_message(
      paste(next_label, "{.code {next_call}}"),
      level = 2,
      timestamp = FALSE,
      verbose = TRUE,
      .envir = environment()
    )
  }

  invisible(NULL)
}
