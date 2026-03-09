# ============================================================
# interpret.R -- Interpret Results from All Approaches
# ============================================================
# Takes the output of summarize_all_approaches() and produces
# a structured, human-readable interpretation assessing:
#   - Data descriptives and observed balance range
#   - Overall evidence strength
#   - Direction and consistency of effects
#   - Proper odds ratio interpretation in context
#   - Multiple-testing adjusted significance
#   - Approach-specific findings
#   - Formal statistical conclusion
# ============================================================

#' Interpret Results from All Approaches
#'
#' Produces a structured statistical interpretation of the output
#' from [summarize_all_approaches()].  Reports data descriptives,
#' the observed range of balance, properly contextualised odds
#' ratios (per observed IQR of balance), effect sizes, Holm-
#' Bonferroni adjusted p-values, and a formal conclusion paragraph.
#'
#' @details
#' The function evaluates the balance-survival evidence on
#' five dimensions:
#'
#' \enumerate{
#'   \item **Data scope.** Number of observations, clusters,
#'     time periods, and the observed range and interquartile
#'     range (IQR) of the balance metric.
#'   \item **Significance.** How many approaches yield
#'     \eqn{p < \alpha}?  How many survive Holm-Bonferroni
#'     correction (Holm, 1979)?
#'   \item **Direction.** Do all significant approaches agree
#'     on whether higher balance helps or hurts survival?
#'   \item **Effect size.** The binomial GLM odds ratio is
#'     reported both per unit change in balance and rescaled to
#'     the observed IQR (a more realistic change).  The
#'     median-split risk difference and survival probabilities
#'     for high- versus low-balance groups are reported.
#'   \item **Consistency.** Agreement across approaches that
#'     make different assumptions strengthens the evidence.
#' }
#'
#' The overall conclusion is one of: \code{"strong"},
#' \code{"moderate"}, \code{"weak"}, or \code{"none"}.
#'
#' @param x A `bs_summary` object returned by
#'   [summarize_all_approaches()].
#' @param alpha Numeric, significance level.  Default 0.05.
#'
#' @return A `bs_interpretation` object (a list) with:
#'   \describe{
#'     \item{overall}{Character, overall evidence assessment.}
#'     \item{direction}{Character, direction of effect.}
#'     \item{data_summary}{List of data descriptives (n_obs,
#'       n_clusters, n_timepoints, balance_range, balance_mean,
#'       balance_sd, balance_iqr, surv_range).}
#'     \item{n_approaches}{Integer, total approaches attempted.}
#'     \item{n_significant}{Integer, significant at alpha.}
#'     \item{n_holm_significant}{Integer, significant after Holm.}
#'     \item{adjusted_table}{Data frame with Holm-adjusted
#'       p-values and direction.}
#'     \item{effect_size}{List with detailed effect size
#'       information from the binomial and other approaches.}
#'     \item{findings}{Character vector of per-approach
#'       interpretation sentences.}
#'     \item{caveats}{Character vector of caveats.}
#'     \item{conclusion}{Character, formal conclusion paragraph.}
#'   }
#'   Use `print()` to display a formatted report.
#'
#' @references
#' Holm, S. (1979). A simple sequentially rejective multiple test
#' procedure. *Scandinavian Journal of Statistics*, 6(2), 65--70.
#'
#' @examples
#' \dontrun{
#' data(sim_effect)
#' all_res <- summarize_all_approaches(sim_effect, verbose = FALSE)
#' interp <- bs_interpret(all_res)
#' print(interp)
#' }
#'
#' @importFrom stats p.adjust quantile sd IQR
#' @export
bs_interpret <- function(x, alpha = 0.05) {
  if (!inherits(x, "bs_summary")) {
    stop("bs_interpret() requires a bs_summary object from ",
         "summarize_all_approaches().", call. = FALSE)
  }

  tbl     <- x$table
  results <- x$results

  if (is.null(tbl) || nrow(tbl) == 0) {
    return(.empty_interpretation())
  }

  # ----------------------------------------------------------
  # 0. Extract data descriptives from individual results
  # ----------------------------------------------------------
  data_summary <- .extract_data_summary(results)

  # ----------------------------------------------------------
  # 1. Build the adjusted table
  # ----------------------------------------------------------
  has_p <- !is.na(tbl$p_value)
  adj_p <- rep(NA_real_, nrow(tbl))
  if (sum(has_p) > 0) {
    adj_p[has_p] <- p.adjust(tbl$p_value[has_p], method = "holm")
  }

  tbl$p_adjusted <- adj_p
  tbl$holm_sig   <- ifelse(!is.na(adj_p) & adj_p < alpha, "Yes", "No")

  # ----------------------------------------------------------
  # 2. Determine direction for each approach
  # ----------------------------------------------------------
  tbl$direction <- vapply(seq_len(nrow(tbl)), function(i) {
    est <- tbl$estimate[i]
    app <- tbl$approach[i]
    if (is.na(est)) return("indeterminate")
    if (app == "Chi-Squared") {
      if (est < 0) return("balance helps survival")
      if (est > 0) return("balance hurts survival")
      return("indeterminate")
    }
    if (app == "Time-Series") {
      return(.ts_direction(results$timeseries))
    }
    if (app == "Binomial/Bernoulli") {
      if (est < 0) return("balance helps survival")
      if (est > 0) return("balance hurts survival")
      return("indeterminate")
    }
    if (est > 0) return("balance helps survival")
    if (est < 0) return("balance hurts survival")
    "indeterminate"
  }, character(1))

  # ----------------------------------------------------------
  # 3. Count significant results
  # ----------------------------------------------------------
  n_approaches <- nrow(tbl)
  n_sig        <- sum(tbl$significant == "Yes", na.rm = TRUE)
  n_holm       <- sum(tbl$holm_sig == "Yes", na.rm = TRUE)

  # ----------------------------------------------------------
  # 4. Assess direction consistency
  # ----------------------------------------------------------
  sig_dirs <- tbl$direction[tbl$significant == "Yes" &
                            tbl$direction != "indeterminate"]
  if (length(sig_dirs) == 0) {
    overall_direction <- "indeterminate"
  } else if (all(sig_dirs == sig_dirs[1])) {
    overall_direction <- sig_dirs[1]
  } else {
    overall_direction <- "mixed"
  }

  # ----------------------------------------------------------
  # 5. Detailed effect sizes from all approaches
  # ----------------------------------------------------------
  effect_size <- .extract_effect_sizes(results, data_summary)

  # ----------------------------------------------------------
  # 6. Per-approach findings
  # ----------------------------------------------------------
  findings <- .build_findings(tbl, results, data_summary, alpha)

  # ----------------------------------------------------------
  # 7. Caveats
  # ----------------------------------------------------------
  caveats <- .build_caveats(tbl, results, n_approaches, data_summary)

  # ----------------------------------------------------------
  # 8. Overall evidence classification
  # ----------------------------------------------------------
  overall <- .classify_evidence(n_sig, n_holm, n_approaches,
                                overall_direction)

  # ----------------------------------------------------------
  # 9. Conclusion paragraph
  # ----------------------------------------------------------
  conclusion <- .build_conclusion(overall, overall_direction, n_sig,
                                  n_holm, n_approaches, effect_size,
                                  data_summary, alpha)

  out <- structure(
    list(
      overall            = overall,
      direction          = overall_direction,
      data_summary       = data_summary,
      n_approaches       = n_approaches,
      n_significant      = n_sig,
      n_holm_significant = n_holm,
      adjusted_table     = tbl,
      effect_size        = effect_size,
      findings           = findings,
      caveats            = caveats,
      conclusion         = conclusion
    ),
    class = "bs_interpretation"
  )
  out
}


# ---- Print method ----

#' @export
print.bs_interpretation <- function(x, ...) {
  cat("\n")
  cat("================================================================\n")
  cat("  balanceSurv: Statistical Interpretation\n")
  cat("================================================================\n\n")

  # Data summary
  ds <- x$data_summary
  cat("--- Data Summary ---\n\n")
  cat("  Observations:     ", ds$n_obs, "\n")
  cat("  Clusters:         ", ds$n_clusters, "\n")
  cat("  Time periods:     ", ds$n_timepoints, "\n")
  cat("  Balance range:    [", sprintf("%.4f", ds$balance_range[1]),
      ", ", sprintf("%.4f", ds$balance_range[2]), "]\n", sep = "")
  cat("  Balance mean (SD):", sprintf("%.4f (%.4f)", ds$balance_mean,
                                      ds$balance_sd), "\n")
  cat("  Balance IQR:      ", sprintf("%.4f", ds$balance_iqr), "\n")
  cat("  Survival range:   [", sprintf("%.4f", ds$surv_range[1]),
      ", ", sprintf("%.4f", ds$surv_range[2]), "]\n\n", sep = "")

  # Overall verdict
  label <- switch(x$overall,
    strong   = "STRONG evidence",
    moderate = "MODERATE evidence",
    weak     = "WEAK evidence",
    none     = "NO evidence"
  )
  cat("--- Overall Assessment ---\n\n")
  cat("  Evidence level:    ", label, "\n")
  cat("  Direction:         ", x$direction, "\n")
  cat("  Approaches tested: ", x$n_approaches, "\n")
  cat("  Significant (raw): ", x$n_significant, "/", x$n_approaches, "\n")
  cat("  Significant (Holm):", x$n_holm_significant, "/", x$n_approaches,
      "\n\n")

  # Adjusted table
  cat("--- Approach-Level Results ---\n\n")
  disp <- x$adjusted_table
  disp$estimate <- round(disp$estimate, 6)
  disp$p_value <- vapply(disp$p_value, function(p) {
    if (is.na(p)) return("   NA")
    format.pval(p, digits = 3)
  }, character(1))
  disp$p_adjusted <- vapply(disp$p_adjusted, function(p) {
    if (is.na(p)) return("   NA")
    format.pval(p, digits = 3)
  }, character(1))
  print(disp[, c("approach", "estimate", "p_value", "p_adjusted",
                  "holm_sig", "direction")],
        row.names = FALSE, right = FALSE)
  cat("\n")

  # Effect sizes
  es <- x$effect_size
  cat("--- Effect Size Interpretation ---\n\n")

  if (!is.null(es$binomial)) {
    bi <- es$binomial
    cat("  Binomial GLM:\n")
    cat("    Log-odds coefficient: ", sprintf("%.4f", bi$glm_coef), "\n")
    cat("    OR per unit balance:  ", sprintf("%.4f", bi$or_per_unit), "\n")
    if (!is.na(bi$or_ci_lower)) {
      cat("    OR 95% CI:            [", sprintf("%.4f", bi$or_ci_lower),
          ", ", sprintf("%.4f", bi$or_ci_upper), "]\n", sep = "")
    }
    if (!is.na(bi$or_per_iqr)) {
      cat("    OR per IQR (", sprintf("%.3f", ds$balance_iqr),
          "):  ", sprintf("%.4f", bi$or_per_iqr), "\n", sep = "")
    }
    cat("    Interpretation:       ", bi$or_sentence, "\n\n")

    cat("  Median-Split Comparison:\n")
    cat("    P(survive | high balance): ", sprintf("%.6f", bi$p_high), "\n")
    cat("    P(survive | low balance):  ", sprintf("%.6f", bi$p_low), "\n")
    cat("    Risk difference (low-high):", sprintf("%.6f", bi$risk_diff), "\n")
    cat("    Risk ratio (low/high):     ", sprintf("%.6f", bi$risk_ratio), "\n")
    cat("    Odds ratio (low/high):     ", sprintf("%.4f", bi$or_median_split),
        "\n\n")
  }

  if (!is.null(es$chi_squared)) {
    cs <- es$chi_squared
    cat("  Chi-Squared (Linear Regression):\n")
    cat("    Pearson r:  ", sprintf("%.4f", cs$pearson_r), "\n")
    cat("    R-squared:  ", sprintf("%.4f", cs$r_squared), "\n")
    cat("    Interpretation: ", cs$r_sq_sentence, "\n\n")
  }

  if (!is.null(es$beta_reg)) {
    br <- es$beta_reg
    cat("  Beta Regression:\n")
    cat("    Balance coef (logit): ", sprintf("%.4f", br$coef), "\n")
    cat("    Pseudo R-squared:     ", sprintf("%.4f", br$pseudo_r_sq), "\n")
    cat("    Interpretation:       ", br$sentence, "\n\n")
  }

  if (!is.null(es$mixed)) {
    me <- es$mixed
    cat("  Mixed-Effects (GLMM):\n")
    cat("    Balance coef (log-odds): ", sprintf("%.4f", me$glmm_coef), "\n")
    cat("    OR per unit balance:     ", sprintf("%.4f", me$glmm_or), "\n")
    if (!is.na(me$glmm_or_ci_lower)) {
      cat("    OR 95% CI:               [", sprintf("%.4f", me$glmm_or_ci_lower),
          ", ", sprintf("%.4f", me$glmm_or_ci_upper), "]\n", sep = "")
    }
    cat("    Random intercept var:    ", sprintf("%.6f", me$rand_var), "\n")
    cat("    Interpretation:          ", me$sentence, "\n\n")
  }

  if (!is.null(es$cox)) {
    cx <- es$cox
    cat("  Mixed-Effects (Cox):\n")
    cat("    Hazard ratio:  ", sprintf("%.4f", cx$hr), "\n")
    if (!is.na(cx$hr_ci_lower)) {
      cat("    HR 95% CI:     [", sprintf("%.4f", cx$hr_ci_lower),
          ", ", sprintf("%.4f", cx$hr_ci_upper), "]\n", sep = "")
    }
    cat("    Interpretation: ", cx$sentence, "\n\n")
  }

  cat("  Effect magnitude: ", es$magnitude, "\n\n")

  # Per-approach findings
  cat("--- Per-Approach Findings ---\n\n")
  for (f in x$findings) {
    cat(.wrap_text(f, width = 62, indent = "  "), "\n\n")
  }

  # Caveats
  if (length(x$caveats) > 0) {
    cat("--- Caveats ---\n\n")
    for (cv in x$caveats) {
      cat(.wrap_text(cv, width = 62, indent = "  ! "), "\n\n")
    }
  }

  # Conclusion
  cat("--- Conclusion ---\n\n")
  cat(.wrap_text(x$conclusion, width = 64, indent = "  "), "\n\n")

  invisible(x)
}


# ============================================================
# Internal helpers
# ============================================================

.empty_interpretation <- function() {
  structure(
    list(
      overall            = "none",
      direction          = "indeterminate",
      data_summary       = list(n_obs = 0L, n_clusters = 0L,
                                n_timepoints = 0L,
                                balance_range = c(NA, NA),
                                balance_mean = NA, balance_sd = NA,
                                balance_iqr = NA,
                                surv_range = c(NA, NA)),
      n_approaches       = 0L,
      n_significant      = 0L,
      n_holm_significant = 0L,
      adjusted_table     = data.frame(),
      effect_size        = list(magnitude = "unavailable"),
      findings           = "No approaches produced results.",
      caveats            = character(0),
      conclusion         = "No analytic results were available for interpretation."
    ),
    class = "bs_interpretation"
  )
}


.extract_data_summary <- function(results) {
  # Try to get plot_data from any approach that ran
  pd <- NULL
  for (nm in c("chi_squared", "beta_regression", "binomial",
               "mixed_effects", "timeseries")) {
    r <- results[[nm]]
    if (!is.null(r) && !is.null(r$plot_data)) {
      pd <- r$plot_data
      break
    }
  }

  # Also get the standardized data from binomial/mixed for cluster info
  full_data <- NULL
  for (nm in c("binomial", "mixed_effects", "chi_squared",
               "beta_regression")) {
    r <- results[[nm]]
    if (!is.null(r) && !is.null(r$model)) {
      # Try to get data from the model
      if (is.list(r$model) && "glm" %in% names(r$model)) {
        full_data <- r$model$glm$data
      } else if (inherits(r$model, "lm")) {
        full_data <- r$model$data
      } else if (is.list(r$model) && "regression" %in% names(r$model)) {
        full_data <- r$model$regression$model
      }
      if (!is.null(full_data)) break
    }
  }

  # Balance vector
  bal <- NULL
  surv <- NULL
  if (!is.null(pd)) {
    if ("balance" %in% names(pd)) bal <- pd$balance
    if ("daily_surv_prob" %in% names(pd)) surv <- pd$daily_surv_prob
    if (is.null(surv) && "chi_sq_stat" %in% names(pd)) {
      surv <- pd$daily_surv_prob
    }
  }

  # Try to get balance from full_data if pd didn't have it
  if (is.null(bal) && !is.null(full_data) && "balance" %in% names(full_data)) {
    bal <- full_data$balance
  }

  # Cluster and timepoint info from full_data
  n_clusters <- NA_integer_
  n_timepoints <- NA_integer_
  if (!is.null(full_data)) {
    if ("sim" %in% names(full_data)) {
      n_clusters <- length(unique(full_data$sim))
    } else if ("sim_f" %in% names(full_data)) {
      n_clusters <- length(unique(full_data$sim_f))
    }
    if ("timepoint" %in% names(full_data))
      n_timepoints <- max(full_data$timepoint, na.rm = TRUE)
  }

  n_obs <- if (!is.null(pd)) nrow(pd) else 0L

  bal_clean <- bal[!is.na(bal)]
  surv_clean <- if (!is.null(surv)) surv[!is.na(surv)] else numeric(0)

  list(
    n_obs         = n_obs,
    n_clusters    = if (is.na(n_clusters)) 1L else n_clusters,
    n_timepoints  = if (is.na(n_timepoints)) n_obs else n_timepoints,
    balance_range = if (length(bal_clean) > 0)
                      range(bal_clean) else c(NA_real_, NA_real_),
    balance_mean  = if (length(bal_clean) > 0)
                      mean(bal_clean) else NA_real_,
    balance_sd    = if (length(bal_clean) > 1)
                      sd(bal_clean) else NA_real_,
    balance_iqr   = if (length(bal_clean) > 1)
                      IQR(bal_clean) else NA_real_,
    surv_range    = if (length(surv_clean) > 0)
                      range(surv_clean) else c(NA_real_, NA_real_)
  )
}


.extract_effect_sizes <- function(results, data_summary) {
  es <- list(magnitude = "unavailable")
  iqr <- data_summary$balance_iqr

  # ---- Binomial ----
  if (!is.null(results$binomial)) {
    bt <- results$binomial$table
    .g <- function(stat) {
      r <- bt[bt$statistic == stat, "estimate"]
      if (length(r) > 0) r[1] else NA_real_
    }
    glm_coef     <- .g("GLM balance coef (log-odds)")
    or_per_unit  <- .g("Odds ratio (GLM)")
    or_ci_lower  <- .g("OR 95% CI lower")
    or_ci_upper  <- .g("OR 95% CI upper")
    p_high       <- .g("P(survive | high balance)")
    p_low        <- .g("P(survive | low balance)")
    risk_diff    <- .g("Risk difference (low - high)")
    risk_ratio   <- .g("Risk ratio (low / high)")
    or_ms        <- .g("Odds ratio (low / high)")

    # OR per IQR
    or_per_iqr <- NA_real_
    if (!is.na(glm_coef) && !is.na(iqr) && iqr > 0) {
      or_per_iqr <- exp(glm_coef * iqr)
    }

    # Build interpretation sentence
    or_sentence <- .interpret_or(or_per_unit, or_per_iqr, or_ci_lower,
                                 or_ci_upper, iqr, data_summary)

    es$binomial <- list(
      glm_coef      = glm_coef,
      or_per_unit   = or_per_unit,
      or_ci_lower   = or_ci_lower,
      or_ci_upper   = or_ci_upper,
      or_per_iqr    = or_per_iqr,
      or_sentence   = or_sentence,
      p_high        = p_high,
      p_low         = p_low,
      risk_diff     = risk_diff,
      risk_ratio    = risk_ratio,
      or_median_split = or_ms
    )
  }

  # ---- Chi-squared ----
  if (!is.null(results$chi_squared)) {
    ct <- results$chi_squared$table
    .gc <- function(stat) {
      r <- ct[ct$statistic == stat, "estimate"]
      if (length(r) > 0) r[1] else NA_real_
    }
    pearson_r <- .gc("Pearson r")
    r_sq      <- .gc("R-squared")

    r_sq_sentence <- "unavailable"
    if (!is.na(r_sq)) {
      pct <- round(r_sq * 100, 1)
      r_sq_sentence <- paste0(
        "Imbalance (chi-squared) explains ", pct,
        "% of the variance in daily survival probability.")
    }

    es$chi_squared <- list(
      pearson_r    = pearson_r,
      r_squared    = r_sq,
      r_sq_sentence = r_sq_sentence
    )
  }

  # ---- Beta regression ----
  if (!is.null(results$beta_regression)) {
    brt <- results$beta_regression$table
    .gb <- function(stat) {
      r <- brt[brt$statistic == stat, "estimate"]
      if (length(r) > 0) r[1] else NA_real_
    }
    br_coef   <- .gb("Balance coefficient")
    br_psr    <- .gb("Pseudo R-squared")

    br_sentence <- "unavailable"
    if (!is.na(br_coef)) {
      dir_word <- if (br_coef > 0) "increases" else "decreases"
      br_sentence <- paste0(
        "A one-unit increase in balance ", dir_word,
        " the log-odds of survival by ", sprintf("%.4f", abs(br_coef)),
        " (on the logit-linked beta regression scale). ",
        "The model explains ", sprintf("%.1f", br_psr * 100),
        "% of the deviance (pseudo R-squared).")
    }

    es$beta_reg <- list(
      coef        = br_coef,
      pseudo_r_sq = br_psr,
      sentence    = br_sentence
    )
  }

  # ---- Mixed-effects GLMM ----
  if (!is.null(results$mixed_effects)) {
    mt <- results$mixed_effects$table
    .gm <- function(stat) {
      r <- mt[mt$statistic == stat, "estimate"]
      if (length(r) > 0) r[1] else NA_real_
    }
    glmm_coef     <- .gm("GLMM balance coef (log-odds)")
    glmm_or       <- .gm("GLMM odds ratio")
    glmm_ci_lower <- .gm("GLMM OR 95% CI lower")
    glmm_ci_upper <- .gm("GLMM OR 95% CI upper")
    rand_var      <- .gm("Random intercept variance")

    me_sentence <- "unavailable"
    if (!is.na(glmm_or)) {
      dir_word <- if (glmm_coef > 0) "increases" else "decreases"
      pct <- round(abs(glmm_or - 1) * 100, 1)
      me_sentence <- paste0(
        "After accounting for between-cluster variability, ",
        "a one-unit increase in balance ", dir_word,
        " the odds of survival by a factor of ",
        sprintf("%.4f", glmm_or),
        " (", pct, "% ",
        if (glmm_or > 1) "increase" else "decrease",
        ").")
    }

    es$mixed <- list(
      glmm_coef       = glmm_coef,
      glmm_or         = glmm_or,
      glmm_or_ci_lower = glmm_ci_lower,
      glmm_or_ci_upper = glmm_ci_upper,
      rand_var         = rand_var,
      sentence         = me_sentence
    )

    # Cox HR
    cox_coef <- .gm("Cox balance coef")
    cox_hr   <- .gm("Cox hazard ratio")
    cox_ci_l <- .gm("Cox HR 95% CI lower")
    cox_ci_u <- .gm("Cox HR 95% CI upper")

    if (!is.na(cox_hr)) {
      hr_dir <- if (cox_hr < 1) "decreases" else "increases"
      pct <- round(abs(cox_hr - 1) * 100, 1)
      cx_sentence <- paste0(
        "A one-unit increase in balance ", hr_dir,
        " the hazard by a factor of ", sprintf("%.4f", cox_hr),
        " (", pct, "% ",
        if (cox_hr < 1) "reduction" else "increase",
        " in the instantaneous event rate).")
      es$cox <- list(
        hr          = cox_hr,
        hr_ci_lower = cox_ci_l,
        hr_ci_upper = cox_ci_u,
        sentence    = cx_sentence
      )
    }
  }

  # ---- Overall magnitude classification ----
  es$magnitude <- .classify_effect_detailed(es, data_summary)

  es
}


.interpret_or <- function(or, or_iqr, ci_lo, ci_hi, iqr, data_summary) {
  if (is.na(or)) return("Odds ratio not available.")

  bal_range <- data_summary$balance_range

  # Pct change per unit
  pct_unit <- round(abs(or - 1) * 100, 1)
  dir_word <- if (or > 1) "increase" else "decrease"

  parts <- paste0(
    "For each one-unit increase in balance (the full [0, 1] scale), ",
    "the odds of survival ",
    if (or > 1) "multiply" else "are divided",
    " by ", sprintf("%.2f", or))

  # Add CI
  if (!is.na(ci_lo)) {
    parts <- paste0(parts,
      " (95% CI: ", sprintf("%.2f", ci_lo), " to ",
      sprintf("%.2f", ci_hi), ")")
  }
  parts <- paste0(parts, ".")

  # Per-IQR interpretation
  if (!is.na(or_iqr) && !is.na(iqr) && iqr > 0) {
    iqr_pct <- round(abs(or_iqr - 1) * 100, 1)
    iqr_dir <- if (or_iqr > 1) "increase" else "decrease"
    parts <- paste0(parts,
      " Over the observed interquartile range of balance (",
      sprintf("%.3f", iqr), " units",
      if (!any(is.na(bal_range)))
        paste0(", within the observed range [",
               sprintf("%.3f", bal_range[1]), ", ",
               sprintf("%.3f", bal_range[2]), "]")
      else "",
      "), the odds of survival ",
      iqr_dir, " by ", iqr_pct, "%",
      " (OR = ", sprintf("%.4f", or_iqr), ").")
  }

  parts
}


.classify_effect_detailed <- function(es, data_summary) {
  # Use multiple sources to classify
  scores <- numeric(0)

  # Risk difference
  if (!is.null(es$binomial) && !is.na(es$binomial$risk_diff)) {
    abs_rd <- abs(es$binomial$risk_diff)
    if (abs_rd < 0.001)      scores <- c(scores, 0)
    else if (abs_rd < 0.005) scores <- c(scores, 1)
    else if (abs_rd < 0.02)  scores <- c(scores, 2)
    else                     scores <- c(scores, 3)
  }

  # OR per IQR (more meaningful than per unit)
  if (!is.null(es$binomial) && !is.na(es$binomial$or_per_iqr)) {
    log_or <- abs(log(es$binomial$or_per_iqr))
    if (log_or < 0.02)      scores <- c(scores, 0)
    else if (log_or < 0.10) scores <- c(scores, 1)
    else if (log_or < 0.40) scores <- c(scores, 2)
    else                    scores <- c(scores, 3)
  }

  # R-squared from chi-squared
  if (!is.null(es$chi_squared) && !is.na(es$chi_squared$r_squared)) {
    r2 <- es$chi_squared$r_squared
    if (r2 < 0.01)      scores <- c(scores, 0)
    else if (r2 < 0.06) scores <- c(scores, 1)
    else if (r2 < 0.14) scores <- c(scores, 2)
    else                 scores <- c(scores, 3)
  }

  if (length(scores) == 0) return("unavailable")

  avg <- mean(scores)
  if (avg < 0.5) return("negligible")
  if (avg < 1.5) return("small")
  if (avg < 2.5) return("moderate")
  "large"
}


.ts_direction <- function(ts_result) {
  if (is.null(ts_result)) return("indeterminate")
  extras <- ts_result[["extras"]]
  if (is.null(extras) || is.null(extras$mean_ccf) ||
      is.null(extras$ccf_lags)) {
    return("indeterminate")
  }
  lag0_idx <- which(extras$ccf_lags == 0)
  if (length(lag0_idx) == 0) return("indeterminate")
  ccf0 <- extras$mean_ccf[lag0_idx]
  if (is.na(ccf0)) return("indeterminate")
  if (ccf0 > 0) return("balance helps survival")
  if (ccf0 < 0) return("balance hurts survival")
  "indeterminate"
}


.classify_evidence <- function(n_sig, n_holm, n_total, direction) {
  if (n_total == 0) return("none")
  frac_sig  <- n_sig / n_total
  frac_holm <- n_holm / n_total

  if (frac_holm >= 0.6 && direction != "mixed") return("strong")
  if (frac_sig >= 0.6 && direction != "mixed")  return("moderate")
  if (n_sig >= 1 && direction != "mixed")        return("weak")
  "none"
}


.build_findings <- function(tbl, results, data_summary, alpha) {
  findings <- character(0)
  iqr <- data_summary$balance_iqr
  bal_range <- data_summary$balance_range

  for (i in seq_len(nrow(tbl))) {
    app  <- tbl$approach[i]
    est  <- tbl$estimate[i]
    pval <- tbl$p_value[i]
    padj <- tbl$p_adjusted[i]
    sig  <- tbl$significant[i] == "Yes"
    hsig <- tbl$holm_sig[i] == "Yes"

    sig_label <- if (hsig) "significant (Holm-adjusted)" else
                 if (sig)  "significant (unadjusted only)" else
                           "not significant"

    if (app == "Chi-Squared") {
      r_str <- sprintf("r = %.4f", est)
      r_sq <- NA_real_
      if (!is.null(results$chi_squared)) {
        r_sq_row <- results$chi_squared$table[
          results$chi_squared$table$statistic == "R-squared", ]
        if (nrow(r_sq_row) > 0) r_sq <- r_sq_row$estimate[1]
      }
      r_sq_str <- if (!is.na(r_sq)) sprintf(", R-squared = %.4f", r_sq) else ""

      if (sig) {
        findings <- c(findings, paste0(
          "Chi-Squared (", sig_label, "): There is a linear association ",
          "between chi-squared imbalance and daily survival (", r_str,
          r_sq_str, ", p = ", format.pval(pval, digits = 3),
          "). Higher imbalance is ",
          if (est < 0) "associated with lower" else "associated with higher",
          " survival probability."))
      } else {
        findings <- c(findings, paste0(
          "Chi-Squared (", sig_label, "): No linear association ",
          "between imbalance and survival detected (", r_str,
          r_sq_str, ", p = ", format.pval(pval, digits = 3), ")."))
      }

    } else if (app == "Beta Regression") {
      psr <- NA_real_
      if (!is.null(results$beta_regression)) {
        psr_row <- results$beta_regression$table[
          results$beta_regression$table$statistic == "Pseudo R-squared", ]
        if (nrow(psr_row) > 0) psr <- psr_row$estimate[1]
      }
      psr_str <- if (!is.na(psr)) sprintf(", pseudo R-sq = %.4f", psr) else ""

      if (sig) {
        findings <- c(findings, paste0(
          "Beta Regression (", sig_label, "): ",
          "Balance coefficient = ", sprintf("%.4f", est),
          " on the logit scale (p = ", format.pval(pval, digits = 3),
          psr_str, "). ",
          if (est > 0) "Higher balance predicts higher survival."
          else "Higher balance predicts lower survival."))
      } else {
        findings <- c(findings, paste0(
          "Beta Regression (", sig_label, "): ",
          "Balance coefficient = ", sprintf("%.4f", est),
          " (p = ", format.pval(pval, digits = 3), psr_str, ")."))
      }

    } else if (app == "Binomial/Bernoulli") {
      bi <- NULL
      if (!is.null(results$binomial)) {
        bt <- results$binomial$table
        .g <- function(stat) {
          r <- bt[bt$statistic == stat, "estimate"]
          if (length(r) > 0) r[1] else NA_real_
        }
        or_glm <- .g("Odds ratio (GLM)")
        p_hi <- .g("P(survive | high balance)")
        p_lo <- .g("P(survive | low balance)")
      } else {
        or_glm <- NA; p_hi <- NA; p_lo <- NA
      }

      surv_str <- ""
      if (!is.na(p_hi) && !is.na(p_lo)) {
        surv_str <- paste0(
          " Survival probability in high-balance periods: ",
          sprintf("%.4f", p_hi),
          "; low-balance periods: ", sprintf("%.4f", p_lo), ".")
      }

      or_str <- ""
      if (!is.na(or_glm)) {
        or_str <- paste0(" GLM odds ratio per unit balance: ",
                         sprintf("%.2f", or_glm), ".")
      }

      if (sig) {
        findings <- c(findings, paste0(
          "Binomial (", sig_label, "): ",
          "Risk difference = ", sprintf("%.6f", est),
          " (p = ", format.pval(pval, digits = 3), ").",
          surv_str, or_str))
      } else {
        findings <- c(findings, paste0(
          "Binomial (", sig_label, "): ",
          "Risk difference = ", sprintf("%.6f", est),
          " (p = ", format.pval(pval, digits = 3), ").",
          surv_str, or_str))
      }

    } else if (app == "Time-Series") {
      if (sig) {
        findings <- c(findings, paste0(
          "Time-Series (", sig_label, "): ",
          "Granger causality test is significant (p = ",
          format.pval(pval, digits = 3),
          "). Past balance values improve prediction of future survival ",
          "beyond past survival alone."))
      } else if (!is.na(pval)) {
        findings <- c(findings, paste0(
          "Time-Series (", sig_label, "): ",
          "Granger causality p = ", format.pval(pval, digits = 3),
          ". No evidence that past balance predicts future survival."))
      } else {
        findings <- c(findings,
          "Time-Series: Granger causality test was not available.")
      }

    } else if (app == "Mixed-Effects") {
      or_val <- NA_real_
      if (!is.null(results$mixed_effects)) {
        or_row <- results$mixed_effects$table[
          results$mixed_effects$table$statistic == "GLMM odds ratio", ]
        if (nrow(or_row) > 0) or_val <- or_row$estimate[1]
      }

      or_str <- if (!is.na(or_val))
        paste0(", OR = ", sprintf("%.4f", or_val)) else ""

      if (sig) {
        findings <- c(findings, paste0(
          "Mixed-Effects (", sig_label, "): ",
          "GLMM balance coef = ", sprintf("%.4f", est),
          or_str, " (p = ", format.pval(pval, digits = 3),
          "). After adjusting for between-cluster variability, ",
          if (est > 0)
            "higher balance is associated with higher survival odds."
          else
            "higher balance is associated with lower survival odds."))
      } else {
        findings <- c(findings, paste0(
          "Mixed-Effects (", sig_label, "): ",
          "GLMM balance coef = ", sprintf("%.4f", est),
          or_str, " (p = ", format.pval(pval, digits = 3),
          ")."))
      }
    }
  }

  if (length(findings) == 0) {
    findings <- "No approaches produced interpretable results."
  }
  findings
}


.build_caveats <- function(tbl, results, n_total, data_summary) {
  caveats <- character(0)

  # Failed approaches
  failed <- c()
  if (is.null(results$chi_squared))    failed <- c(failed, "Chi-Squared")
  if (is.null(results$beta_regression)) failed <- c(failed, "Beta Regression")
  if (is.null(results$binomial))       failed <- c(failed, "Binomial")
  if (is.null(results$timeseries))     failed <- c(failed, "Time-Series")
  if (is.null(results$mixed_effects))  failed <- c(failed, "Mixed-Effects")
  if (length(failed) > 0) {
    caveats <- c(caveats, paste0(
      length(failed), " approach(es) did not run: ",
      paste(failed, collapse = ", "),
      ". Install the required packages or check data compatibility."))
  }

  # Sample size
  if (data_summary$n_obs < 30) {
    caveats <- c(caveats, paste0(
      "Small sample size (n = ", data_summary$n_obs,
      "). Results may be unstable. Larger datasets are ",
      "recommended for reliable inference."))
  }

  # Narrow balance range
  if (!is.na(data_summary$balance_iqr) && data_summary$balance_iqr < 0.05) {
    caveats <- c(caveats, paste0(
      "The observed balance IQR is very narrow (",
      sprintf("%.4f", data_summary$balance_iqr),
      "). Limited variation in balance reduces statistical power ",
      "and makes per-unit odds ratios difficult to interpret."))
  }

  # OR CI crosses 1
  if (!is.null(results$binomial)) {
    bt <- results$binomial$table
    ci_lo <- bt[bt$statistic == "OR 95% CI lower", "estimate"]
    ci_hi <- bt[bt$statistic == "OR 95% CI upper", "estimate"]
    if (length(ci_lo) > 0 && length(ci_hi) > 0 &&
        !is.na(ci_lo[1]) && !is.na(ci_hi[1])) {
      if (ci_lo[1] < 1 && ci_hi[1] > 1) {
        caveats <- c(caveats, paste0(
          "The 95% confidence interval for the binomial GLM odds ratio ",
          "crosses 1.0 (", sprintf("%.2f", ci_lo[1]), " to ",
          sprintf("%.2f", ci_hi[1]),
          "), indicating the data are compatible with no effect."))
      }
    }
  }

  # Multiple testing
  n_tested <- sum(!is.na(tbl$p_value))
  if (n_tested > 1) {
    caveats <- c(caveats, paste0(
      n_tested, " hypothesis tests were conducted. ",
      "Holm-Bonferroni adjusted p-values are provided ",
      "to control the family-wise error rate."))
  }

  # Ecological inference
  caveats <- c(caveats,
    paste0("These are group-level ecological analyses. ",
           "A significant association does not establish an ",
           "individual-level causal mechanism (Robinson, 1950)."))

  # Confounding
  caveats <- c(caveats,
    paste0("Balance may correlate with other group-level ",
           "characteristics (size, resources, case mix). ",
           "Confounding cannot be ruled out from ",
           "observational data alone."))

  caveats
}


.build_conclusion <- function(overall, direction, n_sig, n_holm,
                              n_total, effect_size, data_summary, alpha) {
  if (n_total == 0) {
    return("No analytic results were available for interpretation.")
  }

  ds <- data_summary

  # Data scope sentence
  scope <- paste0(
    "Across ", ds$n_obs, " observation(s)",
    if (!is.na(ds$n_clusters) && ds$n_clusters > 1)
      paste0(" from ", ds$n_clusters, " clusters") else "",
    ", balance ranged from ",
    sprintf("%.3f", ds$balance_range[1]), " to ",
    sprintf("%.3f", ds$balance_range[2]),
    " (mean = ", sprintf("%.3f", ds$balance_mean),
    ", IQR = ", sprintf("%.3f", ds$balance_iqr), "). ")

  # Evidence sentence
  evidence <- switch(overall,
    strong = paste0(
      n_holm, " of ", n_total, " analytic approaches yielded ",
      "significant results after Holm-Bonferroni correction for ",
      "multiple testing, providing strong evidence of a ",
      "balance-survival association"),
    moderate = paste0(
      n_sig, " of ", n_total, " approaches were significant at ",
      "alpha = ", alpha, ", providing moderate evidence of a ",
      "balance-survival association"),
    weak = paste0(
      "Only ", n_sig, " of ", n_total, " approaches reached ",
      "significance at alpha = ", alpha,
      ", providing weak evidence of a balance-survival association"),
    none = paste0(
      "None of the ", n_total,
      " approaches reached significance at alpha = ", alpha,
      ", providing no statistical evidence of a ",
      "balance-survival association")
  )

  # Direction sentence
  dir_sent <- switch(direction,
    "balance helps survival" =
      ". All significant approaches agree: higher balance (more even distribution across groups) is associated with better survival outcomes",
    "balance hurts survival" =
      ". All significant approaches agree: higher balance is associated with worse survival outcomes",
    "mixed" =
      ". However, the approaches disagree on the direction of the effect, weakening the overall conclusion",
    ""
  )

  # Effect size sentence with proper OR interpretation
  es_sent <- ""
  if (!is.null(effect_size$binomial) && overall != "none") {
    bi <- effect_size$binomial
    or_iqr <- bi$or_per_iqr
    iqr <- ds$balance_iqr

    if (!is.na(bi$p_high) && !is.na(bi$p_low)) {
      es_sent <- paste0(
        ". Groups with above-median balance had a period survival ",
        "probability of ", sprintf("%.4f", bi$p_high),
        " versus ", sprintf("%.4f", bi$p_low),
        " for below-median groups (risk difference = ",
        sprintf("%.5f", bi$risk_diff), ")")
    }

    if (!is.na(bi$or_per_unit)) {
      es_sent <- paste0(es_sent,
        ". The binomial GLM estimated an odds ratio of ",
        sprintf("%.2f", bi$or_per_unit),
        " per unit increase in balance")
      if (!is.na(bi$or_ci_lower)) {
        es_sent <- paste0(es_sent,
          " (95% CI: ", sprintf("%.2f", bi$or_ci_lower),
          " to ", sprintf("%.2f", bi$or_ci_upper), ")")
      }
    }

    if (!is.na(or_iqr) && !is.na(iqr) && iqr > 0) {
      iqr_pct <- round(abs(or_iqr - 1) * 100, 1)
      iqr_dir <- if (or_iqr > 1) "increase" else "decrease"
      es_sent <- paste0(es_sent,
        "; rescaled to the observed IQR of balance (",
        sprintf("%.3f", iqr),
        "), this corresponds to a ", iqr_pct, "% ",
        iqr_dir, " in the odds of survival (OR = ",
        sprintf("%.4f", or_iqr), ")")
    }
  }

  # Magnitude sentence
  mag_sent <- ""
  if (effect_size$magnitude != "unavailable") {
    mag_sent <- paste0(
      ". Overall effect magnitude is classified as ",
      effect_size$magnitude)
  }

  paste0(scope, evidence, dir_sent, es_sent, mag_sent, ".")
}


.wrap_text <- function(text, width = 64, indent = "  ") {
  words  <- strsplit(text, " ")[[1]]
  lines  <- character(0)
  current <- indent
  for (w in words) {
    test <- paste0(current, if (nchar(current) > nchar(indent)) " " else "", w)
    if (nchar(test) > width && nchar(current) > nchar(indent)) {
      lines   <- c(lines, current)
      current <- paste0(indent, w)
    } else {
      current <- test
    }
  }
  if (nchar(current) > 0) lines <- c(lines, current)
  paste(lines, collapse = "\n")
}
