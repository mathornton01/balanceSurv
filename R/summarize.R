# ============================================================
# summarize.R -- Comparative Summary of All Approaches
# ============================================================
# Runs all five approaches and produces a side-by-side
# comparison table and plot.
# ============================================================

#' Summarize All Analytic Approaches
#'
#' Runs all five approaches on the same dataset and returns a
#' comparative summary with a single table and multi-approach
#' significance plot.
#'
#' @details
#' The five approaches are:
#' \enumerate{
#'   \item **Chi-Squared** ([analyze_chi_squared()]): Pearson
#'     correlation between \eqn{\chi^2} imbalance and survival.
#'   \item **Beta Regression** ([analyze_beta_regression()]):
#'     Beta distribution model for survival proportions.
#'   \item **Binomial GLM** ([analyze_binomial()]): Logistic
#'     regression with binomial likelihood.
#'   \item **Time-Series** ([analyze_timeseries()]): VAR and
#'     Granger causality for temporal dependence.
#'   \item **Mixed-Effects** ([analyze_mixed_effects()]): GLMM
#'     and Cox frailty for clustered data.
#' }
#'
#' Each approach makes different assumptions and tests different
#' aspects of the balance-survival relationship.  Consistency
#' across approaches strengthens evidence; disagreement may
#' indicate a weak signal or violated assumptions.  Users should
#' consider multiple-testing corrections (e.g., Bonferroni or
#' Holm) when interpreting \eqn{p}-values across the five
#' approaches.
#'
#' See `vignette("methods", package = "balanceSurv")` for the
#' full mathematical specification of each approach.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param max_lag Integer, maximum lag for time-series analysis.
#'   Default 5.
#' @param verbose Logical, print individual approach results?
#'   Default FALSE.
#'
#' @return A `bs_summary` object (also a `bs_result`) with:
#'   \describe{
#'     \item{table}{Data frame comparing all approaches
#'       (approach, key statistic, estimate, \eqn{p}-value,
#'       significant at \eqn{\alpha = 0.05}).}
#'     \item{results}{Named list of individual `bs_result` objects.}
#'   }
#'   Use `print()` for the comparison table and `plot()` for
#'   a \eqn{-\log_{10}(p)}-value bar chart.
#'
#' @examples
#' \dontrun{
#' # Run all five approaches on the simulation data
#' data(sim_effect)
#' all_res <- summarize_all_approaches(sim_effect, verbose = FALSE)
#' all_res$table
#'
#' # Run on a real dataset
#' data(cgd_prepared)
#' all_cgd <- summarize_all_approaches(cgd_prepared, verbose = FALSE)
#' all_cgd$table
#' }
#'
#' @export
summarize_all_approaches <- function(data, col_map = NULL,
                                     max_lag = 5L, verbose = FALSE) {
  results <- list()

  # 1. Chi-squared
  results$chi_squared <- tryCatch(
    analyze_chi_squared(data, col_map, verbose = verbose),
    error = function(e) { message("Chi-squared: ", e$message); NULL }
  )

  # 2. Beta regression
  results$beta_regression <- tryCatch(
    analyze_beta_regression(data, col_map, verbose = verbose),
    error = function(e) { message("Beta regression: ", e$message); NULL }
  )

  # 3. Binomial
  results$binomial <- tryCatch(
    analyze_binomial(data, col_map, verbose = verbose),
    error = function(e) { message("Binomial: ", e$message); NULL }
  )

  # 4. Time-series
  results$timeseries <- tryCatch(
    analyze_timeseries(data, col_map, max_lag = max_lag, verbose = verbose),
    error = function(e) { message("Time-series: ", e$message); NULL }
  )

  # 5. Mixed-effects
  results$mixed_effects <- tryCatch(
    analyze_mixed_effects(data, col_map, verbose = verbose),
    error = function(e) { message("Mixed-effects: ", e$message); NULL }
  )

  # Build comparison table
  rows <- list()

  # Chi-squared: extract Pearson r
  if (!is.null(results$chi_squared)) {
    r_row <- results$chi_squared$table[
      results$chi_squared$table$statistic == "Pearson r", ]
    if (nrow(r_row) > 0) {
      rows <- c(rows, list(data.frame(
        approach  = "Chi-Squared",
        statistic = "Pearson r",
        estimate  = r_row$estimate[1],
        p_value   = r_row$p_value[1]
      )))
    }
  }

  # Beta regression: balance coefficient
  if (!is.null(results$beta_regression)) {
    b_row <- results$beta_regression$table[
      results$beta_regression$table$statistic == "Balance coefficient", ]
    if (nrow(b_row) > 0) {
      rows <- c(rows, list(data.frame(
        approach  = "Beta Regression",
        statistic = "Balance coef",
        estimate  = b_row$estimate[1],
        p_value   = b_row$p_value[1]
      )))
    }
  }

  # Binomial: risk difference
  if (!is.null(results$binomial)) {
    rd_row <- results$binomial$table[
      results$binomial$table$statistic == "Risk difference (low - high)", ]
    if (nrow(rd_row) > 0) {
      rows <- c(rows, list(data.frame(
        approach  = "Binomial/Bernoulli",
        statistic = "Risk difference",
        estimate  = rd_row$estimate[1],
        p_value   = rd_row$p_value[1]
      )))
    }
  }

  # Time-series: Granger p
  if (!is.null(results$timeseries)) {
    g_row <- results$timeseries$table[
      grepl("Granger", results$timeseries$table$statistic), ]
    if (nrow(g_row) > 0) {
      rows <- c(rows, list(data.frame(
        approach  = "Time-Series",
        statistic = "Granger causality",
        estimate  = g_row$estimate[1],
        p_value   = g_row$p_value[1]
      )))
    }
  }

  # Mixed-effects: GLMM balance coef
  if (!is.null(results$mixed_effects)) {
    m_row <- results$mixed_effects$table[
      grepl("GLMM balance coef", results$mixed_effects$table$statistic), ]
    if (nrow(m_row) > 0) {
      rows <- c(rows, list(data.frame(
        approach  = "Mixed-Effects",
        statistic = "GLMM balance coef",
        estimate  = m_row$estimate[1],
        p_value   = m_row$p_value[1]
      )))
    }
  }

  if (length(rows) > 0) {
    tbl <- do.call(rbind, rows)
    tbl$significant <- ifelse(!is.na(tbl$p_value) & tbl$p_value < 0.05,
                              "Yes", "No")
  } else {
    tbl <- data.frame(approach = character(0), statistic = character(0),
                      estimate = numeric(0), p_value = numeric(0),
                      significant = character(0))
  }

  out <- structure(
    list(approach = "Comparative Summary",
         table    = tbl,
         model    = NULL,
         plot_data = NULL,
         results  = results),
    class = c("bs_summary", "bs_result")
  )

  print(out)
  invisible(out)
}
