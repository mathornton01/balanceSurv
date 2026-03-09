# ============================================================
# summarize.R -- Comparative Summary of All Approaches
# ============================================================
# Runs all five approaches and prints a side-by-side summary.
# This is the "one function to rule them all" -- useful for
# getting a quick overview of whether the balance-survival
# link is detectable, and which methods are most sensitive.
# ============================================================

#' Summarize All Analytic Approaches
#'
#' Runs all five approaches on the same dataset and prints a
#' comparative summary table.  Each approach tests whether
#' group balance predicts daily survival from a different
#' statistical perspective.
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param max_lag Integer, maximum lag for time-series analysis.
#'   Default 5.
#' @param verbose Logical, print individual approach results?
#'   Default FALSE (only the summary table is printed).
#'
#' @return Invisibly, a named list of results from each approach:
#'   \describe{
#'     \item{chi_squared}{From [analyze_chi_squared()].}
#'     \item{beta_regression}{From [analyze_beta_regression()].}
#'     \item{binomial}{From [analyze_binomial()].}
#'     \item{timeseries}{From [analyze_timeseries()].}
#'     \item{mixed_effects}{From [analyze_mixed_effects()].}
#'   }
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 10, n_individuals = 500,
#'                                n_timepoints = 30, effect_size = 0.1)
#' all_res <- summarize_all_approaches(dat)
#' }
#'
#' @export
summarize_all_approaches <- function(sim_data, max_lag = 5L,
                                     verbose = FALSE) {
  # Run all five approaches (silently unless verbose = TRUE)
  res_chi   <- analyze_chi_squared(sim_data, verbose = verbose)
  res_beta  <- tryCatch(
    analyze_beta_regression(sim_data, verbose = verbose),
    error = function(e) {
      message("Beta regression skipped: ", e$message)
      NULL
    }
  )
  res_binom <- analyze_binomial(sim_data, verbose = verbose)
  res_ts    <- tryCatch(
    analyze_timeseries(sim_data, max_lag = max_lag, verbose = verbose),
    error = function(e) {
      message("Time-series skipped: ", e$message)
      NULL
    }
  )
  res_mixed <- tryCatch(
    analyze_mixed_effects(sim_data, verbose = verbose),
    error = function(e) {
      message("Mixed-effects skipped: ", e$message)
      NULL
    }
  )

  # ---- Print comparative summary ----
  cat("\n========================================================\n")
  cat("COMPARATIVE SUMMARY - Five Approaches\n")
  cat("========================================================\n\n")

  # 1. Chi-squared
  cat("1. CHI-SQUARED APPROACH\n")
  cat("   Statistic : Pearson r (chi-sq vs daily survival)\n")
  cat("   r =", round(res_chi$correlation$estimate, 6), "\n")
  cat("   p =", format.pval(res_chi$correlation$p.value,
                             digits = 4), "\n\n")

  # 2. Beta regression
  if (!is.null(res_beta)) {
    bc <- coef(res_beta$summary)$mean
    cat("2. BETA REGRESSION APPROACH\n")
    cat("   Statistic : Beta regression coefficient for balance\n")
    cat("   beta =", round(bc["balance", "Estimate"], 6), "\n")
    cat("   p    =", format.pval(bc["balance", "Pr(>|z|)"],
                                  digits = 4), "\n\n")
  } else {
    cat("2. BETA REGRESSION APPROACH\n")
    cat("   (skipped -- betareg not available)\n\n")
  }

  # 3. Binomial
  cat("3. BINOMIAL / BERNOULLI APPROACH\n")
  cat("   Statistic : Log-odds coefficient (GLM) + risk difference\n")
  cat("   beta(logit)  =", round(coef(res_binom$glm)["balance"], 6), "\n")
  cat("   Risk diff    =", round(res_binom$risk_diff, 6), "\n")
  cat("   Prop-test p  =",
      format.pval(res_binom$prop_test$p.value, digits = 4), "\n\n")

  # 4. Time-series
  if (!is.null(res_ts)) {
    cat("4. TIME-SERIES APPROACH\n")
    cat("   Cross-correlation at lag 0 :",
        round(res_ts$mean_ccf["0"], 4), "\n")
    if (!is.null(res_ts$granger)) {
      cat("   Granger causality p-value :",
          format.pval(res_ts$granger$Granger$p.value, digits = 4), "\n")
    } else {
      cat("   Granger test: not available (install 'vars')\n")
    }
    cat("\n")
  } else {
    cat("4. TIME-SERIES APPROACH\n")
    cat("   (skipped)\n\n")
  }

  # 5. Mixed-effects
  if (!is.null(res_mixed) && !is.null(res_mixed$glmm)) {
    glmm_s <- summary(res_mixed$glmm)
    fe <- coef(glmm_s)
    cat("5. MIXED-EFFECTS APPROACH\n")
    cat("   GLMM balance coef :",
        round(fe["balance", "Estimate"], 6), "\n")
    cat("   GLMM balance p    :",
        format.pval(fe["balance", "Pr(>|z|)"], digits = 4), "\n")
    cat("   Odds ratio         :",
        round(exp(fe["balance", "Estimate"]), 4), "\n\n")
  } else {
    cat("5. MIXED-EFFECTS APPROACH\n")
    cat("   (skipped -- lme4 not available)\n\n")
  }

  cat("All five approaches assess the same underlying relationship\n")
  cat("between group balance and daily survival from complementary\n")
  cat("statistical perspectives.  Consistency across approaches\n")
  cat("strengthens evidence; disagreement suggests the signal may\n")
  cat("be weak or an artefact of a specific modelling assumption.\n\n")

  invisible(list(
    chi_squared     = res_chi,
    beta_regression = res_beta,
    binomial        = res_binom,
    timeseries      = res_ts,
    mixed_effects   = res_mixed
  ))
}
