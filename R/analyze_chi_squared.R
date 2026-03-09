# ============================================================
# analyze_chi_squared.R -- Approach 1: Chi-Squared Analysis
# ============================================================
# The chi-squared statistic measures how far group counts
# deviate from perfectly uniform allocation:
#     X^2 = sum( (O_k - E_k)^2 / E_k )
# Higher X^2 means greater imbalance.
#
# We test whether greater imbalance predicts lower daily
# survival via Pearson correlation and linear regression.
# ============================================================

#' Chi-Squared Balance-Survival Analysis
#'
#' Tests whether the chi-squared imbalance statistic predicts
#' daily survival probability using Pearson correlation and
#' linear regression.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object mapping your column
#'   names, or NULL to use defaults.
#' @param verbose Logical, print results to console?
#'   Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame of key statistics (r, slope, R-squared, p-values).}
#'     \item{model}{List containing the [stats::cor.test()] and [stats::lm()] results.}
#'     \item{plot_data}{Data frame for plotting.  Use `plot()` on the result.}
#'   }
#'
#' @examples
#' # Using the bundled simulation data (known moderate effect)
#' data(sim_effect)
#' res <- analyze_chi_squared(sim_effect, verbose = FALSE)
#' res$table
#'
#' # Using the pre-prepared CGD clinical trial data
#' data(cgd_prepared)
#' res_cgd <- analyze_chi_squared(cgd_prepared, verbose = FALSE)
#' res_cgd$table
#'
#' @importFrom stats cor.test lm pf complete.cases
#' @export
analyze_chi_squared <- function(data, col_map = NULL, verbose = TRUE) {
  df <- .standardize_data(data, col_map,
                          required = c("chi_sq_stat", "daily_surv_prob"))
  df <- df[complete.cases(df[, c("chi_sq_stat", "daily_surv_prob")]), ]

  # Pearson correlation
  cor_res <- cor.test(df$chi_sq_stat, df$daily_surv_prob,
                      method = "pearson")

  # Linear regression
  lm_fit <- lm(daily_surv_prob ~ chi_sq_stat, data = df)
  lm_s   <- summary(lm_fit)
  fp     <- lm_s$fstatistic

  # Build results table
  tbl <- data.frame(
    statistic = c("Pearson r", "Regression intercept",
                  "Regression slope (chi-sq)", "R-squared",
                  "F-statistic"),
    estimate  = c(cor_res$estimate,
                  coef(lm_fit)[1], coef(lm_fit)[2],
                  lm_s$r.squared, fp[1]),
    p_value   = c(cor_res$p.value,
                  NA, NA, NA,
                  pf(fp[1], fp[2], fp[3], lower.tail = FALSE)),
    stringsAsFactors = FALSE
  )

  result <- .bs_result(
    approach  = "Chi-Squared Analysis",
    table     = tbl,
    model     = list(correlation = cor_res, regression = lm_fit),
    plot_data = df[, c("chi_sq_stat", "daily_surv_prob"), drop = FALSE]
  )

  if (verbose) print(result)
  invisible(result)
}
