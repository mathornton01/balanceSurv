# ============================================================
# analyze_mixed.R -- Approach 5: Mixed-Effects Survival Models
# ============================================================
# WHAT THIS DOES:
#   The previous approaches work at the (simulation x timepoint)
#   level -- they use AGGREGATED survival proportions.  But the
#   data has a hierarchical (multilevel) structure:
#     - Individuals are nested within simulations.
#     - Timepoints are repeated measures within simulations.
#
#   Mixed-effects models account for this nesting by including
#   RANDOM EFFECTS -- simulation-specific intercepts that absorb
#   the between-simulation variability.  This gives us:
#     (a) More accurate standard errors (no pseudo-replication).
#     (b) The ability to generalise beyond these specific sims.
#
#   We implement TWO mixed-effects approaches:
#
#   (a) MIXED-EFFECTS LOGISTIC REGRESSION (requires {lme4}):
#       A GLMM (generalized linear mixed model) that treats
#       each (simulation x timepoint) observation as a binomial
#       trial with a random intercept for simulation:
#         logit(p_st) = beta0 + beta1*balance_st + u_s
#       where u_s ~ N(0, sigma^2_u) is the random effect for
#       simulation s.
#
#   (b) MIXED-EFFECTS COX MODEL (requires {coxme} + {survival}):
#       A Cox proportional hazards model with a time-varying
#       covariate (balance) and a random effect for simulation.
#       This is the gold standard for survival analysis with
#       clustered data.
#
# WHY THIS APPROACH?
#   In a real-world study, you'd have patients nested within
#   hospitals, or animals nested within litters.  These
#   clusters share unmeasured characteristics (hospital quality,
#   genetics) that create correlations within clusters.
#   Mixed-effects models are the standard tool for this.
#
# REQUIRES: {lme4} and/or {coxme} + {survival} (in Suggests).
# ============================================================

#' Mixed-Effects Survival Analysis
#'
#' Fits mixed-effects models that account for the hierarchical
#' structure of multiple simulations (or, in real data, clusters
#' like hospitals or study sites).
#'
#' @param sim_data A data frame from [collect_simulation_data()].
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{glmm}{Fitted GLMM from lme4 (or NULL).}
#'     \item{coxme}{Fitted coxme model (or NULL).}
#'   }
#'
#' @details
#' **GLMM interpretation:**
#' The fixed-effect coefficient for balance (beta1) has the same
#' interpretation as in a standard logistic regression: it's
#' the change in log-odds of survival for a one-unit increase
#' in balance, AFTER accounting for simulation-to-simulation
#' variability.  The random-effect variance (sigma^2) tells you how
#' much simulations differ from each other on average.
#'
#' **Mixed-effects Cox interpretation:**
#' The hazard ratio for balance tells you how the instantaneous
#' risk of death changes per unit change in balance.  A hazard
#' ratio < 1 means higher balance is protective (reduces risk).
#'
#' @note
#' Requires \pkg{lme4} for the GLMM and \pkg{coxme} +
#' \pkg{survival} for the Cox model.  If either is missing,
#' that analysis is skipped with a message.
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 10, n_individuals = 500,
#'                                n_timepoints = 30, effect_size = 0.1)
#' res <- analyze_mixed_effects(dat)
#' }
#'
#' @importFrom stats complete.cases as.formula coef confint.default var quantile sd binomial vcov pnorm
#' @export
analyze_mixed_effects <- function(sim_data, verbose = TRUE) {
  df <- sim_data[complete.cases(sim_data), ]

  # Ensure 'sim' is a factor (for random effects)
  df$sim_f <- factor(df$sim)

  if (verbose) {
    cat("\n========================================================\n")
    cat("APPROACH 5: Mixed-Effects Survival Analysis\n")
    cat("========================================================\n\n")
    cat("Data structure:", length(unique(df$sim)), "simulations x",
        max(df$timepoint), "timepoints\n\n")
  }

  glmm_fit  <- NULL
  coxme_fit <- NULL

  # ----------------------------------------------------------
  # (a) Mixed-Effects Logistic Regression (GLMM via lme4)
  # ----------------------------------------------------------
  has_lme4 <- requireNamespace("lme4", quietly = TRUE)

  if (!has_lme4) {
    if (verbose) {
      cat("(a) GLMM: Skipped -- install 'lme4'.\n")
      cat("    install.packages('lme4')\n\n")
    }
  } else {
    if (verbose) {
      cat("(a) Mixed-Effects Logistic Regression (GLMM)\n")
      cat("    Model: cbind(n_survived, n_died) ~ balance + (1|sim)\n")
      cat("    This says: survival depends on balance (fixed effect)\n")
      cat("    with a random intercept for each simulation.\n\n")
    }

    # The (1 | sim_f) term adds a random intercept for each
    # simulation.  This accounts for the fact that some
    # simulations may have inherently higher or lower survival
    # due to random initial conditions.
    glmm_fit <- lme4::glmer(
      cbind(n_survived, n_died) ~ balance + (1 | sim_f),
      data    = df,
      family  = binomial(link = "logit"),
      control = lme4::glmerControl(optimizer = "bobyqa")
    )

    glmm_s <- summary(glmm_fit)

    if (verbose) {
      cat("    Fixed Effects:\n")
      fe <- coef(glmm_s)
      for (rn in rownames(fe)) {
        cat(sprintf("      %-15s  est = %+.6f  SE = %.6f  z = %+.3f  p = %s\n",
                    rn, fe[rn, "Estimate"], fe[rn, "Std. Error"],
                    fe[rn, "z value"],
                    format.pval(fe[rn, "Pr(>|z|)"], digits = 4)))
      }

      # Random effects
      vc <- as.data.frame(lme4::VarCorr(glmm_fit))
      cat("\n    Random Effects:\n")
      cat("      Simulation variance (sigma^2):",
          round(vc$vcov[1], 6), "\n")
      cat("      Simulation SD                :",
          round(vc$sdcor[1], 6), "\n\n")

      # Odds ratio for balance
      or <- exp(fe["balance", "Estimate"])
      or_ci <- exp(fe["balance", "Estimate"] +
                   c(-1, 1) * 1.96 * fe["balance", "Std. Error"])
      cat("    Odds ratio for balance:", round(or, 4), "\n")
      cat("    95% CI: [", round(or_ci[1], 4), ",",
          round(or_ci[2], 4), "]\n\n")

      if (fe["balance", "Pr(>|z|)"] < 0.05) {
        direction <- ifelse(fe["balance", "Estimate"] > 0,
                            "increases", "decreases")
        cat("    --> Balance significantly", direction,
            "survival odds (p < 0.05).\n\n")
      } else {
        cat("    --> Balance effect is NOT significant (p >= 0.05).\n\n")
      }
    }
  }

  # ----------------------------------------------------------
  # (b) Mixed-Effects Cox Proportional Hazards (coxme)
  # ----------------------------------------------------------
  has_coxme    <- requireNamespace("coxme", quietly = TRUE)
  has_survival <- requireNamespace("survival", quietly = TRUE)

  if (!has_coxme || !has_survival) {
    if (verbose) {
      cat("(b) Mixed-Effects Cox: Skipped -- install 'coxme' and 'survival'.\n")
      cat("    install.packages(c('coxme', 'survival'))\n\n")
    }
  } else {
    if (verbose) {
      cat("(b) Mixed-Effects Cox Proportional Hazards\n")
      cat("    Model: Surv(timepoint, event) ~ balance + (1|sim)\n")
      cat("    This models the *hazard of death* as a function of\n")
      cat("    time-varying balance with a random intercept per sim.\n\n")
    }

    # Build a survival-format dataset:
    # Each row = one simulation-timepoint, with an "event" indicator
    # (did deaths occur?) and the number at risk.
    # For Cox models, we need (start_time, stop_time, event).
    df$event <- as.integer(df$n_died > 0)

    # We use the daily death rate as the event measure in a
    # Poisson-like approach, but for a proper Cox model we
    # convert to individual-level or use the aggregated approach.
    # Here we fit on the aggregated (simulation x timepoint) data.

    tryCatch({
      # Note: coxme uses the (1 | group) syntax for random effects,
      # similar to lme4.
      coxme_fit <- coxme::coxme(
        survival::Surv(timepoint, event) ~ balance + (1 | sim_f),
        data = df
      )

      if (verbose) {
        cat("    Fixed Effects:\n")
        cf <- coxme_fit$coefficients
        se <- sqrt(diag(as.matrix(coxme::VarCorr(coxme_fit)$sim_f)))

        # For coxme, standard errors come from the variance matrix
        vcov_mat <- vcov(coxme_fit)
        se_coef  <- sqrt(diag(vcov_mat))

        for (nm in names(cf)) {
          z_val <- cf[nm] / se_coef[nm]
          p_val <- 2 * (1 - pnorm(abs(z_val)))
          cat(sprintf("      %-15s  coef = %+.6f  SE = %.6f  z = %+.3f  p = %s\n",
                      nm, cf[nm], se_coef[nm], z_val,
                      format.pval(p_val, digits = 4)))
        }

        # Hazard ratio
        hr <- exp(cf["balance"])
        hr_ci <- exp(cf["balance"] + c(-1, 1) * 1.96 * se_coef["balance"])
        cat("\n    Hazard ratio for balance:", round(hr, 4), "\n")
        cat("    95% CI: [", round(hr_ci[1], 4), ",",
            round(hr_ci[2], 4), "]\n\n")

        if (hr < 1) {
          cat("    --> HR < 1: higher balance REDUCES hazard (protective).\n\n")
        } else {
          cat("    --> HR > 1: higher balance INCREASES hazard.\n\n")
        }
      }
    }, error = function(e) {
      if (verbose) {
        cat("    Cox model failed:", conditionMessage(e), "\n")
        cat("    This can happen with small or degenerate datasets.\n\n")
      }
    })
  }

  if (verbose) {
    cat("--- Mixed-Effects Summary ---\n")
    cat("Mixed-effects models properly account for the clustered\n")
    cat("structure of the data (observations within simulations).\n")
    cat("The random intercept absorbs between-simulation variability,\n")
    cat("giving more accurate inference on the balance effect.\n")
    cat("In real datasets, the 'simulation' grouping would be\n")
    cat("replaced by hospital, study site, or cohort.\n\n")
  }

  invisible(list(glmm = glmm_fit, coxme = coxme_fit))
}
