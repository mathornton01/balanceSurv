# ============================================================
# analyze_timeseries.R -- Approach 4: Time-Series Analysis
# ============================================================
# WHAT THIS DOES:
#   The previous approaches treat each (simulation x timepoint)
#   observation as independent.  But they're NOT independent:
#   today's balance depends on yesterday's deaths, and today's
#   deaths depend on today's balance.  This is a TIME SERIES
#   with a feedback loop.
#
#   Time-series methods account for this temporal dependence.
#   We use three complementary techniques:
#
#   (a) CROSS-CORRELATION (base R):
#       Measures the correlation between balance at time t
#       and survival at time t+lag, for various lags.  If
#       balance *causes* survival changes, the cross-correlation
#       at lag = 1 (balance leads survival by 1 day) should be
#       stronger than at lag = 0 (contemporaneous).
#
#   (b) VECTOR AUTOREGRESSION (VAR) (requires {vars}):
#       A multivariate time-series model where both balance(t)
#       and survival(t) are predicted by their own past values
#       AND each other's past values.  The VAR model captures
#       the feedback loop directly.
#
#   (c) GRANGER CAUSALITY (requires {vars}):
#       A formal statistical test of whether knowing past
#       balance improves our prediction of future survival,
#       beyond what past survival alone would predict.
#       "Granger causality" is not true causality -- it's
#       predictive precedence.  But in our simulation, we KNOW
#       the true causal direction, so this test should detect
#       the effect when it exists.
#
# WHY THIS APPROACH?
#   The feedback loop is the most interesting feature of the
#   balance-survival system.  Only time-series methods can
#   properly characterise it.  This approach can also reveal
#   whether the effect has a *lag* (e.g., imbalance today
#   affects survival tomorrow, not today).
#
# REQUIRES: {vars} package (in Suggests).
# ============================================================

#' Time-Series Analysis of Balance and Survival
#'
#' Performs cross-correlation, VAR modelling, and Granger
#' causality testing on the temporal relationship between
#' group balance and daily survival.
#'
#' Because each simulation produces a separate time series,
#' results are averaged across simulations.  The cross-
#' correlation is computed per-simulation using base R; the
#' VAR and Granger tests use the \pkg{vars} package and are
#' fitted to one representative simulation (the longest or
#' first).
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param max_lag Integer, maximum lag for cross-correlation
#'   and VAR order selection.  Default 5.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{ccf_results}{A list of per-simulation cross-
#'       correlation objects.}
#'     \item{mean_ccf}{Numeric vector, average cross-correlation
#'       across simulations at each lag.}
#'     \item{var_model}{Fitted VAR model (or NULL if \pkg{vars}
#'       is unavailable).}
#'     \item{granger}{Granger causality test result (or NULL).}
#'   }
#'
#' @details
#' **Cross-correlation interpretation:**
#' A cross-correlation at lag k measures the correlation
#' between balance(t) and survival(t + k).
#' \itemize{
#'   \item Lag 0: contemporaneous association.
#'   \item Lag 1: balance today predicts survival tomorrow.
#'   \item Negative lags: survival predicts future balance
#'     (the feedback direction -- deaths change balance).
#' }
#'
#' **Granger causality interpretation:**
#' A significant p-value (< 0.05) means past balance values
#' contain information about future survival beyond what past
#' survival alone provides.  This is evidence (though not
#' proof) of a causal link.
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 10, n_individuals = 1000,
#'                                n_timepoints = 60, effect_size = 0.15)
#' res <- analyze_timeseries(dat)
#' }
#'
#' @importFrom stats complete.cases sd var as.formula ccf pnorm
#' @export
analyze_timeseries <- function(sim_data, max_lag = 5L, verbose = TRUE) {
  df <- sim_data[complete.cases(sim_data), ]
  sim_ids <- sort(unique(df$sim))

  if (verbose) {
    cat("\n========================================================\n")
    cat("APPROACH 4: Time-Series Analysis\n")
    cat("========================================================\n\n")
  }

  # ----------------------------------------------------------
  # (a) Cross-correlation (base R -- no extra packages needed)
  # ----------------------------------------------------------
  # ccf() computes the correlation between x(t) and y(t+lag).
  # We run it on each simulation's time series separately,
  # then average the cross-correlations across simulations.

  ccf_results <- list()
  ccf_matrix  <- NULL

  for (s in sim_ids) {
    s_df <- df[df$sim == s, ]
    s_df <- s_df[order(s_df$timepoint), ]

    # Need at least max_lag + 3 timepoints for meaningful ccf
    if (nrow(s_df) < max_lag + 3) next

    # ccf() returns correlations at lags -max_lag, ..., 0, ..., +max_lag
    ccf_obj <- ccf(s_df$balance, s_df$daily_surv_prob,
                   lag.max = max_lag, plot = FALSE)
    ccf_results[[as.character(s)]] <- ccf_obj

    # Extract the acf values into a matrix for averaging
    if (is.null(ccf_matrix)) {
      ccf_matrix <- matrix(NA, nrow = length(sim_ids),
                           ncol = length(ccf_obj$acf))
      ccf_lags <- as.numeric(ccf_obj$lag)
    }
    row_idx <- which(sim_ids == s)
    ccf_matrix[row_idx, ] <- as.numeric(ccf_obj$acf)
  }

  # Average cross-correlations across simulations
  mean_ccf <- colMeans(ccf_matrix, na.rm = TRUE)
  names(mean_ccf) <- ccf_lags

  if (verbose) {
    cat("(a) Cross-Correlation: balance(t) vs survival(t + lag)\n")
    cat("    Averaged across", length(ccf_results), "simulations\n\n")
    cat("    Lag  | Mean CCF\n")
    cat("    -----|----------\n")
    for (i in seq_along(ccf_lags)) {
      cat(sprintf("    %4.0f | %+.4f\n", ccf_lags[i], mean_ccf[i]))
    }
    cat("\n")

    # Identify the strongest lag
    abs_ccf <- abs(mean_ccf)
    best_idx <- which.max(abs_ccf)
    cat("    Strongest correlation at lag", ccf_lags[best_idx],
        ":", round(mean_ccf[best_idx], 4), "\n\n")
  }

  # ----------------------------------------------------------
  # (b) VAR model and (c) Granger causality (requires {vars})
  # ----------------------------------------------------------
  var_model <- NULL
  granger   <- NULL

  has_vars <- requireNamespace("vars", quietly = TRUE)

  if (!has_vars) {
    if (verbose) {
      cat("(b) VAR model and (c) Granger causality:\n")
      cat("    Skipped -- install the 'vars' package for these.\n")
      cat("    install.packages('vars')\n\n")
    }
  } else {
    # Use the first simulation as a representative time series
    s1_df <- df[df$sim == sim_ids[1], ]
    s1_df <- s1_df[order(s1_df$timepoint), ]

    # Check variance -- VAR needs non-constant series
    if (sd(s1_df$balance) < 1e-10 || sd(s1_df$daily_surv_prob) < 1e-10) {
      if (verbose) {
        cat("(b) & (c): Skipped -- one or both series have\n")
        cat("    near-zero variance (likely effect_size = 0).\n\n")
      }
    } else {
      # Build the bivariate time-series matrix
      ts_mat <- cbind(balance  = s1_df$balance,
                      survival = s1_df$daily_surv_prob)

      # --- (b) Fit VAR model ---
      # VARselect picks the optimal lag order using information
      # criteria (AIC, BIC).  We then fit the VAR at that order.
      var_select <- vars::VARselect(ts_mat, lag.max = max_lag,
                                    type = "const")
      best_order <- var_select$selection["AIC(n)"]
      best_order <- max(1L, min(best_order, max_lag))

      var_model <- vars::VAR(ts_mat, p = best_order, type = "const")

      if (verbose) {
        cat("(b) Vector Autoregression (VAR)\n")
        cat("    Optimal lag order (AIC):", best_order, "\n")
        cat("    Using simulation", sim_ids[1],
            "as representative series\n\n")

        # Show the survival equation coefficients
        surv_eq <- summary(var_model)$varresult$survival
        cat("    Survival equation coefficients:\n")
        coef_mat <- surv_eq$coefficients
        for (rn in rownames(coef_mat)) {
          cat(sprintf("      %-20s  est = %+.6f  p = %s\n",
                      rn, coef_mat[rn, "Estimate"],
                      format.pval(coef_mat[rn, "Pr(>|t|)"],
                                  digits = 4)))
        }
        cat("    R-squared:", round(surv_eq$r.squared, 4), "\n\n")
      }

      # --- (c) Granger causality ---
      # "Does balance Granger-cause survival?"
      # The null hypothesis is: past balance values do NOT
      # improve prediction of survival beyond past survival
      # values alone.
      granger <- vars::causality(var_model, cause = "balance")

      if (verbose) {
        cat("(c) Granger Causality Test\n")
        cat("    H0: balance does NOT Granger-cause survival\n")
        gc <- granger$Granger
        cat("    F-statistic:", round(gc$statistic, 4), "\n")
        cat("    p-value    :",
            format.pval(gc$p.value, digits = 4), "\n")
        if (gc$p.value < 0.05) {
          cat("    --> REJECT H0: balance Granger-causes survival",
              "(at alpha = 0.05)\n\n")
        } else {
          cat("    --> FAIL TO REJECT H0: insufficient evidence",
              "that balance Granger-causes survival\n\n")
        }
      }
    }
  }

  if (verbose) {
    cat("--- Time-Series Summary ---\n")
    cat("The cross-correlation and Granger test examine whether\n")
    cat("balance has PREDICTIVE PRECEDENCE over survival.  In our\n")
    cat("simulation, the causal mechanism is: balance -> survival\n")
    cat("probability -> deaths -> balance (feedback loop).  The\n")
    cat("VAR model captures both directions simultaneously.\n\n")
  }

  invisible(list(
    ccf_results = ccf_results,
    mean_ccf    = mean_ccf,
    var_model   = var_model,
    granger     = granger
  ))
}
