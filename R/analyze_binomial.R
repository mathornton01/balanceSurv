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
#' @details
#' At each time point, the number of survivors out of those at risk
#' is modelled as a binomial random variable (McCullagh and Nelder,
#' 1989):
#' \deqn{(N_t - D_t) \mid B_t \sim \text{Binomial}(N_t, \pi_t)}
#'
#' The survival probability is linked to the balance metric through
#' logistic regression:
#' \deqn{\text{logit}(\pi_t) = \beta_0 + \beta_1 B_t}
#'
#' The odds ratio \eqn{\exp(\hat{\beta}_1)} gives the multiplicative
#' change in survival odds per unit increase in balance.
#'
#' **Median-split effect sizes.** Observations are split at the
#' median balance value.  Three non-parametric effect sizes are
#' computed (Agresti, 2002):
#' \itemize{
#'   \item Risk difference: \eqn{\hat{p}_{\text{low}} - \hat{p}_{\text{high}}}
#'   \item Risk ratio: \eqn{\hat{p}_{\text{low}} / \hat{p}_{\text{high}}}
#'   \item Odds ratio: \eqn{[\hat{p}_{\text{low}}/(1-\hat{p}_{\text{low}})]
#'     / [\hat{p}_{\text{high}}/(1-\hat{p}_{\text{high}})]}
#' }
#' A two-sample proportion test provides a \eqn{p}-value for the
#' risk difference.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame with GLM coefficient (log-odds),
#'       odds ratio with 95\% Wald CI, survival proportions for
#'       high/low balance groups, risk difference, risk ratio,
#'       and odds ratio.}
#'     \item{model}{List with the fitted [stats::glm()] and
#'       [stats::prop.test()] objects.}
#'     \item{plot_data}{Data frame for plotting.}
#'   }
#'
#' @references
#' McCullagh, P. and Nelder, J.A. (1989). *Generalized Linear
#' Models*, 2nd ed. Chapman & Hall.
#'
#' Agresti, A. (2002). *Categorical Data Analysis*, 2nd ed. Wiley.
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
