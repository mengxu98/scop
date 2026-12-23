expect_diagnostics <- function(expr, expected) {
  observed <- character()
  on.exit(expect_equal(sort(observed), sort(expected)))
  withCallingHandlers(expr, warning = function(w) {
    observed <<- c(observed, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
}

skip_if_no_gam <- local({
  available <- NULL
  function() {
    if (
      identical(Sys.info()[["sysname"]], "Darwin") && getRversion() >= "4.6.0"
    ) {
      if (is.null(available)) {
        available <<- tryCatch(
          callr::r(function() requireNamespace("mgcv", quietly = TRUE)),
          error = function(e) FALSE
        )
      }
      skip_if_not(available, "mgcv could not load in an isolated R process")
    }
    skip_if_not_installed("mgcv")
  }
})
