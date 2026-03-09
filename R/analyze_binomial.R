# ============================================================
# analyze_binomial.R -- Approach 3: Binomial / Bernoulli
# ============================================================
# Each individual's daily outcome is a Bernoulli trial.
# Aggregating gives Binomial counts.  We fit a binomial GLM
# and compute effect sizes (risk difference, OR, RR).
# ============================================================

#' Binomial / Bernoulli Analysis
#'
#' Fits a binomial GLM and computes effect-size measures
#' (risk difference, relative risk, odds ratio) using a
#' median-split comparison.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame of key statistics.}
#'     \item{model}{The fitted [stats::glm()] object.}
#'     \item{plot_data}{Data frame for plotting.}
#'   }
#'
#' @examples
#' # Using the bundled simulation data
#' data(sim_effect)
#' res <- analyze_binomial(sim_effect, verbose = FALSE)
#' res$table
#'
#' # Compare with the null simulation (no effect)
#' data(sim_null)
#' res_null <- analyze_binomial(sim_null, verbose = FALSE)
#' res_null$table
#'
#' @importFrom stats glm binomial coef confint.default median prop.test complete.cases
#' @export
analyze_binomial <- function(data, col_map = NULL, verbose = TRUE) {
  df <- .standardize_data(data, col_map,
                          required = c("balance", "n_survived", "n_died"))
  df <- df[complete.cases(df[, c("balance", "n_survived", "n_died")]), ]

  # Binomial GLM
  binom_fit <- glm(cbind(n_survived, n_died) ~ balance,
                   data = df, family = binomial(link = "logit"))

  or_bal <- exp(coef(binom_fit)["balance"])
  or_ci  <- exp(confint.default(binom_fit)["balance", ])

  # Median-split comparison
  median_bal <- median(df$balance)
  high_bal   <- df[df$balance >= median_bal, ]
  low_bal    <- df[df$balance <  median_bal, ]

  p_high <- sum(high_bal$n_survived) / sum(high_bal$n_alive_start)
  p_low  <- sum(low_bal$n_survived)  / sum(low_bal$n_alive_start)

  prop_res <- prop.test(
    x = c(sum(high_bal$n_survived), sum(low_bal$n_survived)),
    n = c(sum(high_bal$n_alive_start), sum(low_bal$n_alive_start)),
    correct = FALSE
  )

  risk_diff  <- p_low - p_high
  risk_ratio <- p_low / p_high
  odds_ratio <- (p_low / (1 - p_low)) / (p_high / (1 - p_high))

  tbl <- data.frame(
    statistic = c("GLM balance coef (log-odds)", "Odds ratio (GLM)",
                  "OR 95% CI lower", "OR 95% CI upper",
                  "P(survive | high balance)", "P(survive | low balance)",
                  "Risk difference (low - high)", "Risk ratio (low / high)",
                  "Odds ratio (low / high)"),
    estimate  = c(coef(binom_fit)["balance"], or_bal,
                  or_ci[1], or_ci[2],
                  p_high, p_low,
                  risk_diff, risk_ratio, odds_ratio),
    p_value   = c(NA, NA, NA, NA, NA, NA,
                  prop_res$p.value, NA, NA),
    stringsAsFactors = FALSE
  )

  # Ensure daily_surv_prob is present for plotting
  if (!"daily_surv_prob" %in% names(df) && "n_alive_start" %in% names(df)) {
    df$daily_surv_prob <- df$n_survived / df$n_alive_start
  }

  result <- .bs_result(
    approach  = "Binomial / Bernoulli Analysis",
    table     = tbl,
    model     = list(glm = binom_fit, prop_test = prop_res),
    plot_data = df[, c("balance", "daily_surv_prob"), drop = FALSE],
    extras    = list(p_high = p_high, p_low = p_low,
                     risk_diff = risk_diff, risk_ratio = risk_ratio,
                     odds_ratio = odds_ratio)
  )

  if (verbose) print(result)
  invisible(result)
}
