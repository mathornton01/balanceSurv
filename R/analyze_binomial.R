# ============================================================
# analyze_binomial.R — Approach 3: Binomial / Bernoulli
# ============================================================
# WHAT THIS DOES:
#   Each individual's daily outcome is a Bernoulli trial
#   (survive = 1, die = 0) with success probability p(balance).
#   Aggregating across individuals within a
#   (simulation × timepoint) cell gives a Binomial count:
#     n_survived out of n_alive_start.
#
#   We do TWO things:
#   (a) Fit a binomial GLM (logistic regression on counts):
#         logit(p) = β₀ + β₁ · balance
#       This estimates the log-odds ratio for a unit change
#       in balance.
#
#   (b) Directly compare survival proportions in "high-balance"
#       vs "low-balance" groups (median-split), computing:
#       - Risk difference:  P(die | low) - P(die | high)
#       - Relative risk:    P(die | low) / P(die | high)
#       - Odds ratio
#       These are intuitive clinical effect-size measures.
#
# WHY THIS APPROACH?
#   The binomial GLM correctly models count data with a
#   known denominator.  The direct proportion comparison
#   provides easily interpretable effect sizes.
# ============================================================

#' Binomial / Bernoulli Analysis
#'
#' Fits a binomial GLM to estimate the effect of balance on
#' daily survival, and computes standard effect-size measures
#' (risk difference, relative risk, odds ratio) using a
#' median-split comparison.
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{glm}{A fitted [stats::glm()] object.}
#'     \item{prop_test}{Result of [stats::prop.test()].}
#'     \item{p_high}{Survival probability in high-balance group.}
#'     \item{p_low}{Survival probability in low-balance group.}
#'     \item{risk_diff}{Risk difference (low - high).}
#'     \item{risk_ratio}{Risk ratio (low / high).}
#'     \item{odds_ratio}{Odds ratio (low / high).}
#'   }
#'
#' @examples
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 5, n_individuals = 500,
#'                                n_timepoints = 30, effect_size = 0.1)
#' res <- analyze_binomial(dat)
#'
#' @importFrom stats glm binomial coef confint.default median prop.test complete.cases
#' @export
analyze_binomial <- function(sim_data, verbose = TRUE) {
  df <- sim_data[complete.cases(sim_data), ]

  # --- (a) Binomial GLM ---
  # cbind(successes, failures) ~ predictors
  # R interprets this as: "out of (successes + failures) trials,
  # 'successes' occurred".  The logit link models:
  #   log(p / (1-p)) = β₀ + β₁ · balance
  binom_fit <- glm(cbind(n_survived, n_died) ~ balance,
                   data = df, family = binomial(link = "logit"))
  binom_s <- summary(binom_fit)

  # Odds ratio: exp(β₁) tells us how the odds of survival
  # multiply for a 1-unit increase in balance.
  or_bal <- exp(coef(binom_fit)["balance"])
  or_ci  <- exp(confint.default(binom_fit)["balance", ])

  # --- (b) Direct proportion comparison ---
  # Split into "high" and "low" balance at the median.
  median_bal <- median(df$balance)
  high_bal   <- df[df$balance >= median_bal, ]
  low_bal    <- df[df$balance <  median_bal, ]

  p_high <- sum(high_bal$n_survived) / sum(high_bal$n_alive_start)
  p_low  <- sum(low_bal$n_survived)  / sum(low_bal$n_alive_start)

  # Two-proportion z-test
  prop_res <- prop.test(
    x = c(sum(high_bal$n_survived), sum(low_bal$n_survived)),
    n = c(sum(high_bal$n_alive_start), sum(low_bal$n_alive_start)),
    correct = FALSE
  )

  # Effect sizes
  risk_diff  <- p_low - p_high
  risk_ratio <- p_low / p_high
  odds_ratio <- (p_low / (1 - p_low)) / (p_high / (1 - p_high))

  if (verbose) {
    cat("\n========================================================\n")
    cat("APPROACH 3: Binomial / Bernoulli Analysis\n")
    cat("========================================================\n\n")

    cat("(a) Binomial GLM: cbind(n_survived, n_died) ~ balance\n")
    cat("    (Aggregated Bernoulli trials per simulation x timepoint)\n\n")
    print(binom_s)

    cat("\n--- Odds Ratio for Balance ---\n")
    cat("  OR          :", round(or_bal, 6), "\n")
    cat("  95% CI      : [", round(or_ci[1], 6), ",",
        round(or_ci[2], 6), "]\n\n")

    cat("(b) Direct Proportion Estimation (Median-Split)\n")
    cat("    Median balance (split):", round(median_bal, 6), "\n")
    cat("    N obs (high balance)  :", nrow(high_bal),
        "  total trials:", sum(high_bal$n_alive_start), "\n")
    cat("    N obs (low  balance)  :", nrow(low_bal),
        "  total trials:", sum(low_bal$n_alive_start), "\n\n")
    cat("    P(survive | high bal) =", round(p_high, 6), "\n")
    cat("    P(survive | low  bal) =", round(p_low, 6), "\n\n")

    cat("--- Effect Sizes ---\n")
    cat("    Risk difference (low - high):", round(risk_diff, 6), "\n")
    cat("    Risk ratio      (low / high):", round(risk_ratio, 6), "\n")
    cat("    Odds ratio      (low / high):", round(odds_ratio, 6), "\n")
    cat("    Proportion test p-value     :",
        format.pval(prop_res$p.value, digits = 4), "\n\n")

    if (risk_diff > 0) {
      cat("Interpretation: Lower balance is associated with",
          "HIGHER daily survival.\n")
    } else {
      cat("Interpretation: Higher balance is associated with",
          "HIGHER daily survival.\n")
    }
    cat("Absolute difference:", round(abs(risk_diff) * 100, 4),
        "percentage points.\n\n")
  }

  invisible(list(
    glm        = binom_fit,
    prop_test  = prop_res,
    p_high     = p_high,
    p_low      = p_low,
    risk_diff  = risk_diff,
    risk_ratio = risk_ratio,
    odds_ratio = odds_ratio
  ))
}
