# ============================================================
# analyze_beta.R -- Approach 2: Beta Regression
# ============================================================
# Daily survival probability is a proportion in (0, 1).
# Beta regression models it properly with a Beta distribution.
# Requires the {betareg} package (in Suggests).
# ============================================================

#' Beta Regression Analysis
#'
#' Models daily survival probability as a function of the
#' balance metric using beta regression.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame of key statistics.}
#'     \item{model}{The fitted `betareg` object.}
#'     \item{plot_data}{Data frame for plotting.}
#'   }
#'
#' @note Requires the \pkg{betareg} package.
#'
#' @examples
#' \dontrun{
#' # Requires the betareg package
#' data(cgd_prepared)
#' res <- analyze_beta_regression(cgd_prepared, verbose = FALSE)
#' res$table
#' }
#'
#' @importFrom stats complete.cases logLik coef
#' @export
analyze_beta_regression <- function(data, col_map = NULL, verbose = TRUE) {
  if (!requireNamespace("betareg", quietly = TRUE)) {
    stop("Package 'betareg' is required.\n",
         "Install it with: install.packages('betareg')",
         call. = FALSE)
  }

  df <- .standardize_data(data, col_map,
                          required = c("balance", "daily_surv_prob"))
  df <- df[complete.cases(df[, c("balance", "daily_surv_prob")]), ]

  # Boundary transformation (Smithson & Verkuilen 2006)
  n_obs     <- nrow(df)
  df$y_beta <- (df$daily_surv_prob * (n_obs - 1) + 0.5) / n_obs
  df$y_beta <- pmin(pmax(df$y_beta, 1e-6), 1 - 1e-6)

  beta_fit <- tryCatch(
    betareg::betareg(y_beta ~ balance, data = df),
    error = function(e) {
      stop("Beta regression failed to converge. ",
           "This can happen when survival probabilities are near 0 or 1. ",
           "Try a different analysis approach.\nOriginal error: ",
           e$message, call. = FALSE)
    }
  )
  beta_s   <- summary(beta_fit)
  mc       <- coef(beta_s)$mean

  tbl <- data.frame(
    statistic = c("Balance coefficient", "Std. error", "z-value",
                  "Pseudo R-squared", "Log-likelihood"),
    estimate  = c(mc["balance", "Estimate"],
                  mc["balance", "Std. Error"],
                  mc["balance", "z value"],
                  beta_s$pseudo.r.squared,
                  as.numeric(logLik(beta_fit))),
    p_value   = c(mc["balance", "Pr(>|z|)"],
                  NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )

  result <- .bs_result(
    approach  = "Beta Regression",
    table     = tbl,
    model     = beta_fit,
    plot_data = df[, c("balance", "daily_surv_prob"), drop = FALSE]
  )

  if (verbose) print(result)
  invisible(result)
}
