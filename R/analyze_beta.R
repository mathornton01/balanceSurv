# ============================================================
# analyze_beta.R — Approach 2: Beta Regression
# ============================================================
# WHAT THIS DOES:
#   Daily survival probability is a proportion bounded in
#   (0, 1).  Ordinary linear regression can predict values
#   outside this range and assumes normally distributed
#   errors — both are inappropriate for proportions.
#
#   Beta regression models the response as a Beta distribution,
#   which is naturally bounded in (0, 1) and allows the
#   variance to change with the mean (heteroscedasticity is
#   expected with proportions).
#
#   The model:  logit(E[Y]) = β₀ + β₁ · balance
#   where Y is daily survival probability.
#
# WHY THIS APPROACH?
#   It's the statistically "correct" regression for proportion
#   data.  The beta distribution can be symmetric (like survival
#   near 0.5) or highly skewed (survival near 0 or 1).
#
# BOUNDARY HANDLING:
#   Beta regression requires y ∈ (0, 1) strictly — not 0 or 1.
#   We apply the Smithson & Verkuilen (2006) transformation:
#     y' = (y · (n - 1) + 0.5) / n
#   This "squeezes" boundary values slightly inward.
#
# REQUIRES: The {betareg} package (in Suggests).
# ============================================================

#' Beta Regression Analysis
#'
#' Models daily survival probability as a function of the
#' balance metric using beta regression, which properly
#' handles bounded proportion responses.
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{model}{A fitted `betareg` object.}
#'     \item{summary}{Summary of the model.}
#'   }
#'
#' @note Requires the \pkg{betareg} package.  Install it with
#'   `install.packages("betareg")` if not available.
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 5, n_individuals = 500,
#'                                n_timepoints = 30, effect_size = 0.1)
#' res <- analyze_beta_regression(dat)
#' }
#'
#' @importFrom stats complete.cases logLik coef
#' @export
analyze_beta_regression <- function(sim_data, verbose = TRUE) {
  # Check that betareg is available
  if (!requireNamespace("betareg", quietly = TRUE)) {
    stop("Package 'betareg' is required for this analysis.\n",
         "Install it with: install.packages('betareg')")
  }

  df <- sim_data[complete.cases(sim_data), ]

  # --- Boundary transformation ---
  # Beta regression requires y strictly in (0, 1).
  # The Smithson & Verkuilen (2006) transformation handles
  # exact 0s and 1s gracefully.
  n_obs    <- nrow(df)
  df$y_beta <- (df$daily_surv_prob * (n_obs - 1) + 0.5) / n_obs
  df$y_beta <- pmin(pmax(df$y_beta, 1e-6), 1 - 1e-6)

  # --- Fit beta regression ---
  beta_fit <- betareg::betareg(y_beta ~ balance, data = df)
  beta_s   <- summary(beta_fit)

  if (verbose) {
    cat("\n========================================================\n")
    cat("APPROACH 2: Beta Regression Analysis\n")
    cat("========================================================\n\n")
    cat("Model: daily_survival ~ balance\n")
    cat("(Response transformed per Smithson & Verkuilen, 2006)\n\n")
    print(beta_s)

    mc <- coef(beta_s)$mean
    cat("\n--- Key Results ---\n")
    cat("  Balance coefficient :", round(mc["balance", "Estimate"], 6), "\n")
    cat("  Std. error          :", round(mc["balance", "Std. Error"], 6), "\n")
    cat("  z-value             :", round(mc["balance", "z value"], 4), "\n")
    cat("  p-value             :",
        format.pval(mc["balance", "Pr(>|z|)"], digits = 4), "\n")
    cat("  Pseudo R-squared    :", round(beta_s$pseudo.r.squared, 6), "\n")
    cat("  Log-likelihood      :",
        round(as.numeric(logLik(beta_fit)), 2), "\n\n")

    direction <- ifelse(mc["balance", "Estimate"] < 0,
                        "decreases", "increases")
    cat("Interpretation: A unit increase in balance ", direction,
        " the log-odds\n  of daily survival by",
        round(abs(mc["balance", "Estimate"]), 4), ".\n\n")
  }

  invisible(list(model = beta_fit, summary = beta_s))
}
