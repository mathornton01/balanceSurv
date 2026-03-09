# ============================================================
# analyze_chi_squared.R — Approach 1: Chi-Squared Analysis
# ============================================================
# WHAT THIS DOES:
#   The chi-squared statistic (X²) measures how far the group
#   counts deviate from perfectly uniform allocation:
#       X² = Σ (O_k − E_k)² / E_k
#   Higher X² means greater imbalance.
#
#   We then ask: "Does greater imbalance (higher X²) predict
#   lower daily survival?"  We answer this with:
#     (a) Pearson correlation between X² and daily survival
#     (b) Linear regression: daily_surv_prob ~ chi_sq_stat
#
# WHY THIS APPROACH?
#   It's the most intuitive first step.  The chi-squared test
#   is a well-known, assumption-light measure of departure
#   from uniformity.  If balance truly affects survival, we
#   expect a negative correlation: more imbalance → lower
#   survival.
#
# LIMITATIONS:
#   - Linear regression assumes normally distributed errors
#     and can predict outside [0, 1].
#   - The Pearson correlation measures only linear association.
#   - Ignores the time-series structure of the data.
# ============================================================

#' Chi-Squared Balance-Survival Analysis
#'
#' Tests whether the chi-squared imbalance statistic predicts
#' daily survival probability using Pearson correlation and
#' linear regression.
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param verbose Logical, print results to console?  Default TRUE.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{correlation}{Output of [stats::cor.test()].}
#'     \item{regression}{A fitted [stats::lm()] object.}
#'   }
#'
#' @examples
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 5, n_individuals = 500,
#'                                n_timepoints = 30)
#' res <- analyze_chi_squared(dat)
#'
#' @importFrom stats cor.test lm pf complete.cases
#' @export
analyze_chi_squared <- function(sim_data, verbose = TRUE) {
  df <- sim_data[complete.cases(sim_data), ]

  # --- (a) Pearson correlation ---
  # cor.test() computes the correlation coefficient r, its
  # t-statistic, p-value, and 95% CI.
  cor_res <- cor.test(df$chi_sq_stat, df$daily_surv_prob,
                      method = "pearson")

  # --- (b) Linear regression ---
  # lm() fits: daily_surv_prob = β₀ + β₁ · chi_sq_stat + ε
  # β₁ tells us: for each 1-unit increase in X², how much
  # does daily survival change?
  lm_fit <- lm(daily_surv_prob ~ chi_sq_stat, data = df)
  lm_s   <- summary(lm_fit)

  if (verbose) {
    cat("\n========================================================\n")
    cat("APPROACH 1: Chi-Squared Balance-Survival Analysis\n")
    cat("========================================================\n\n")

    cat("(a) Pearson correlation: chi-sq statistic vs daily survival\n")
    cat("    r  =", round(cor_res$estimate, 6), "\n")
    cat("    t  =", round(cor_res$statistic, 4), "\n")
    cat("    p  =", format.pval(cor_res$p.value, digits = 4), "\n")
    cat("    95% CI: [", round(cor_res$conf.int[1], 6), ",",
        round(cor_res$conf.int[2], 6), "]\n\n")

    cat("(b) Linear regression: daily_surv_prob ~ chi_sq_stat\n")
    cat("    Intercept     :", round(coef(lm_fit)[1], 6), "\n")
    cat("    Slope (chi-sq):", round(coef(lm_fit)[2], 8), "\n")
    cat("    R-squared     :", round(lm_s$r.squared, 6), "\n")
    fp <- lm_s$fstatistic
    cat("    F-statistic   :", round(fp[1], 4),
        " (p =", format.pval(pf(fp[1], fp[2], fp[3],
                                 lower.tail = FALSE),
                              digits = 4), ")\n\n")

    direction <- ifelse(cor_res$estimate > 0, "positive", "negative")
    sig_text  <- ifelse(cor_res$p.value < 0.05,
                        "IS statistically significant",
                        "is NOT statistically significant")
    cat("Interpretation: The chi-sq imbalance measure shows a ",
        direction, "\n  relationship with daily survival (",
        sig_text, " at alpha = 0.05).\n\n")
  }

  invisible(list(correlation = cor_res, regression = lm_fit))
}
