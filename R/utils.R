# ============================================================
# utils.R — Package-Level Configuration
# ============================================================
# This file manages the package-level setting for n_groups.
# Instead of polluting the global environment with a variable,
# we store it inside a private environment that only our
# package can see.  Users interact with it through the
# get_n_groups() and set_n_groups() helper functions.
#
# WHY an environment?
#   R packages should not modify the global environment.
#   CRAN checks will reject packages that use assign() to
#   .GlobalEnv.  A private environment inside the package
#   namespace is the standard pattern for mutable state.
# ============================================================

# Private environment — not exported, invisible to users
.balanceSurv_env <- new.env(parent = emptyenv())
.balanceSurv_env$n_groups <- 5L  # sensible default

#' Set the Number of Groups
#'
#' Configures the package-wide default for how many groups
#' individuals are allocated into.  This value is used by
#' [calculate_balance()], [simulate_groups()], and all analysis
#' functions unless overridden by a function argument.
#'
#' @param n Integer, the number of groups (must be >= 2).
#' @return Invisibly returns the previous value.
#'
#' @examples
#' \dontrun{
#' set_n_groups(10)
#' get_n_groups()
#' }
#'
#' @keywords internal
set_n_groups <- function(n) {
  n <- as.integer(n)
  if (length(n) != 1 || is.na(n) || n < 2L) {
    stop("n_groups must be a single integer >= 2")
  }
  old <- .balanceSurv_env$n_groups
  .balanceSurv_env$n_groups <- n
  invisible(old)
}

#' Get the Number of Groups
#'
#' Returns the current package-wide default for the number
#' of groups.
#'
#' @return Integer, the current n_groups setting.
#'
#' @examples
#' \dontrun{
#' get_n_groups()
#' }
#'
#' @keywords internal
get_n_groups <- function() {
  .balanceSurv_env$n_groups
}
