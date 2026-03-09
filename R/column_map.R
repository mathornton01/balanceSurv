# ============================================================
# column_map.R -- Flexible Column Mapping
# ============================================================
# Users' datasets come in all shapes with different column
# names.  This file provides bs_colmap(), which maps generic
# "roles" (time, balance, survival, etc.) to the actual column
# names in a user's data frame.
#
# USAGE:
#   # If your data has columns "month", "site", "alive", "died":
#   cm <- bs_colmap(time = "month", group_id = "site",
#                   n_survived = "alive", n_died = "died")
#   analyze_chi_squared(my_data, col_map = cm)
#
# The defaults match the output of the internal simulation
# functions, so existing code continues to work.
# ============================================================

#' Define Column Mapping for Your Dataset
#'
#' Creates a mapping from the internal column roles that
#' balanceSurv expects to the actual column names in your
#' data frame.  Pass the result to any `analyze_*()` function.
#'
#' You only need to specify columns that your data has AND
#' that differ from the defaults.  Columns you don't map are
#' either derived automatically or skipped if not needed.
#'
#' @param time Column containing the time index (period, day,
#'   month, etc.).  Default `"timepoint"`.
#' @param group_id Column identifying the cluster or group
#'   (simulation ID, hospital, site, etc.).  Default `"sim"`.
#' @param n_start Column with the number at risk at the start
#'   of each period.  Default `"n_alive_start"`.
#' @param n_survived Column with survivors at end of period.
#'   Default `"n_survived"`.
#' @param n_died Column with deaths during the period.
#'   Default `"n_died"`.
#' @param balance Column with the balance metric.
#'   Default `"balance"`.
#' @param chi_sq Column with the chi-squared statistic.
#'   Default `"chi_sq_stat"`.
#' @param surv_prob Column with the daily/period survival
#'   probability.  Default `"daily_surv_prob"`.
#'
#' @return An object of class `"bs_colmap"`.
#'
#' @examples
#' # Default mapping (matches simulation output)
#' bs_colmap()
#'
#' # Custom mapping for hospital data
#' bs_colmap(time = "month", group_id = "hospital",
#'           n_start = "patients_start", n_survived = "patients_end",
#'           balance = "treatment_balance")
#'
#' @export
bs_colmap <- function(time       = "timepoint",
                      group_id   = "sim",
                      n_start    = "n_alive_start",
                      n_survived = "n_survived",
                      n_died     = "n_died",
                      balance    = "balance",
                      chi_sq     = "chi_sq_stat",
                      surv_prob  = "daily_surv_prob") {
  structure(
    list(time       = time,
         group_id   = group_id,
         n_start    = n_start,
         n_survived = n_survived,
         n_died     = n_died,
         balance    = balance,
         chi_sq     = chi_sq,
         surv_prob  = surv_prob),
    class = "bs_colmap"
  )
}

#' @export
print.bs_colmap <- function(x, ...) {
  cat("balanceSurv column mapping:\n")
  for (role in names(x)) {
    cat(sprintf("  %-12s -> \"%s\"\n", role, x[[role]]))
  }
  invisible(x)
}


# ---- Internal standardizer ----
# Renames user columns to canonical names so analysis code
# can always reference $timepoint, $balance, etc.

.standardize_data <- function(data, col_map = NULL, required = NULL) {
  if (is.null(col_map)) col_map <- bs_colmap()

  # Build the rename mapping: internal_name -> user_name
  mapping <- list(
    timepoint       = col_map$time,
    sim             = col_map$group_id,
    n_alive_start   = col_map$n_start,
    n_survived      = col_map$n_survived,
    n_died          = col_map$n_died,
    balance         = col_map$balance,
    chi_sq_stat     = col_map$chi_sq,
    daily_surv_prob = col_map$surv_prob
  )

  # Check which mapped columns actually exist in the data
  present <- vapply(mapping, function(col) col %in% names(data), logical(1))

  # Validate required columns
  if (!is.null(required)) {
    missing <- required[!present[required]]
    if (length(missing) > 0) {
      user_cols <- vapply(missing, function(m) mapping[[m]], character(1))
      stop("Required column(s) not found in data: ",
           paste(sprintf("'%s' (mapped from role '%s')",
                         user_cols, missing), collapse = ", "),
           "\nUse bs_colmap() to specify your column names.",
           call. = FALSE)
    }
  }

  # Rename present columns to canonical names
  df <- data
  for (internal_name in names(mapping)) {
    user_name <- mapping[[internal_name]]
    if (user_name %in% names(df) && user_name != internal_name) {
      df[[internal_name]] <- df[[user_name]]
    }
  }

  # Derive missing columns where possible
  if (!"n_died" %in% names(df) || all(is.na(df$n_died))) {
    if ("n_alive_start" %in% names(df) && "n_survived" %in% names(df)) {
      df$n_died <- df$n_alive_start - df$n_survived
    }
  }
  if (!"n_survived" %in% names(df) || all(is.na(df$n_survived))) {
    if ("n_alive_start" %in% names(df) && "n_died" %in% names(df)) {
      df$n_survived <- df$n_alive_start - df$n_died
    }
  }
  if (!"daily_surv_prob" %in% names(df) || all(is.na(df$daily_surv_prob))) {
    if ("n_survived" %in% names(df) && "n_alive_start" %in% names(df)) {
      df$daily_surv_prob <- df$n_survived / df$n_alive_start
    }
  }

  df
}
