# ============================================================
# interpret.R -- Interpret Results from All Approaches
# ============================================================
# Takes the output of summarize_all_approaches() and produces
# a structured, human-readable interpretation assessing:
#   - Overall evidence strength
#   - Direction and consistency of effects
#   - Effect size magnitude
#   - Multiple-testing adjusted significance
#   - Approach-specific findings
#   - Caveats and limitations
# ============================================================

#' Interpret Results from All Approaches
#'
#' Produces a structured interpretation of the output from
#' [summarize_all_approaches()].  Assesses overall evidence
#' strength, effect direction, consistency across methods,
#' and applies a Holm-Bonferroni correction for multiple
#' testing.
#'
#' @details
#' The function evaluates the balance-survival evidence on
#' four dimensions:
#'
#' \enumerate{
#'   \item **Significance.** How many approaches yield
#'     \eqn{p < 0.05}?  How many survive Holm-Bonferroni
#'     correction (Holm, 1979)?
#'   \item **Direction.** Do all significant approaches agree
#'     on whether higher balance helps or hurts survival?
#'     For chi-squared correlation, a negative Pearson \eqn{r}
#'     means imbalance hurts (equivalently, balance helps).
#'     For the other approaches, a positive balance coefficient
#'     means balance helps survival.
#'   \item **Effect size.** For the binomial approach, the risk
#'     difference and odds ratio are classified using standard
#'     epidemiological thresholds.
#'   \item **Consistency.** Agreement across approaches that
#'     make different assumptions (independence vs temporal
#'     dependence vs clustering) strengthens the evidence.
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
#'     \item{overall}{Character, overall evidence assessment
#'       ("strong", "moderate", "weak", or "none").}
#'     \item{direction}{Character, direction of the effect
#'       ("balance helps survival", "balance hurts survival",
#'       "mixed", or "indeterminate").}
#'     \item{n_approaches}{Integer, total approaches attempted.}
#'     \item{n_significant}{Integer, significant at \eqn{\alpha}.}
#'     \item{n_holm_significant}{Integer, significant after
#'       Holm-Bonferroni correction.}
#'     \item{adjusted_table}{Data frame extending the summary
#'       table with Holm-adjusted \eqn{p}-values and direction.}
#'     \item{effect_size}{List with risk difference, odds ratio,
#'       and magnitude classification from the binomial approach
#'       (if available).}
#'     \item{findings}{Character vector of per-approach
#'       interpretation sentences.}
#'     \item{caveats}{Character vector of methodological caveats.}
#'     \item{conclusion}{Character, a single-paragraph plain-English
#'       summary of the overall evidence.}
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
#' @importFrom stats p.adjust
#' @export
bs_interpret <- function(x, alpha = 0.05) {
  if (!inherits(x, "bs_summary")) {
    stop("bs_interpret() requires a bs_summary object from ",
         "summarize_all_approaches().", call. = FALSE)
  }

  tbl     <- x$table
  results <- x$results

  # ----------------------------------------------------------
  # 1. Build the adjusted table
  # ----------------------------------------------------------
  if (is.null(tbl) || nrow(tbl) == 0) {
    return(.empty_interpretation())
  }

  # Only rows with valid p-values participate in testing
  has_p <- !is.na(tbl$p_value)
  adj_p <- rep(NA_real_, nrow(tbl))
  if (sum(has_p) > 0) {
    adj_p[has_p] <- p.adjust(tbl$p_value[has_p], method = "holm")
  }

  tbl$p_adjusted    <- adj_p
  tbl$holm_sig      <- ifelse(!is.na(adj_p) & adj_p < alpha, "Yes", "No")

  # ----------------------------------------------------------
  # 2. Determine direction for each approach
  # ----------------------------------------------------------
  # Chi-squared: negative r = imbalance hurts = balance helps
  # Beta/Binomial/Mixed: positive coef = balance helps
  # Timeseries: Granger doesn't have a sign; use CCF at lag 0
  tbl$direction <- vapply(seq_len(nrow(tbl)), function(i) {
    est <- tbl$estimate[i]
    app <- tbl$approach[i]
    if (is.na(est)) return("indeterminate")
    if (app == "Chi-Squared") {
      # Pearson r: negative = imbalance predicts lower survival
      if (est < 0) return("balance helps survival")
      if (est > 0) return("balance hurts survival")
      return("indeterminate")
    }
    if (app == "Time-Series") {
      # Granger: estimate is NA (it's a p-value test)
      # Try to get direction from CCF
      return(.ts_direction(results$timeseries))
    }
    if (app == "Binomial/Bernoulli") {
      # Risk difference (low - high): negative = low balance worse
      if (est < 0) return("balance helps survival")
      if (est > 0) return("balance hurts survival")
      return("indeterminate")
    }
    # Beta, Mixed: positive coef = balance helps
    if (est > 0) return("balance helps survival")
    if (est < 0) return("balance hurts survival")
    return("indeterminate")
  }, character(1))

  # ----------------------------------------------------------
  # 3. Count significant results
  # ----------------------------------------------------------
  n_approaches     <- nrow(tbl)
  n_sig            <- sum(tbl$significant == "Yes", na.rm = TRUE)
  n_holm           <- sum(tbl$holm_sig == "Yes", na.rm = TRUE)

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
  # 5. Effect size from binomial approach
  # ----------------------------------------------------------
  effect_size <- list(
    risk_difference = NA_real_,
    odds_ratio      = NA_real_,
    magnitude       = "unavailable"
  )
  if (!is.null(results$binomial)) {
    bt <- results$binomial$table
    rd_row <- bt[bt$statistic == "Risk difference (low - high)", ]
    or_row <- bt[bt$statistic == "Odds ratio (low / high)", ]
    if (nrow(rd_row) > 0) {
      effect_size$risk_difference <- rd_row$estimate[1]
    }
    if (nrow(or_row) > 0) {
      effect_size$odds_ratio <- or_row$estimate[1]
    }
    effect_size$magnitude <- .classify_effect(
      effect_size$risk_difference, effect_size$odds_ratio
    )
  }

  # ----------------------------------------------------------
  # 6. Per-approach findings
  # ----------------------------------------------------------
  findings <- .build_findings(tbl, results, alpha)

  # ----------------------------------------------------------
  # 7. Caveats
  # ----------------------------------------------------------
  caveats <- .build_caveats(tbl, results, n_approaches)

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
                                  alpha)

  out <- structure(
    list(
      overall            = overall,
      direction          = overall_direction,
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
  cat("  balanceSurv: Interpretation of Results\n")
  cat("================================================================\n\n")

  # Overall verdict
  label <- switch(x$overall,
    strong   = "STRONG evidence",
    moderate = "MODERATE evidence",
    weak     = "WEAK evidence",
    none     = "NO evidence"
  )
  cat("Overall assessment: ", label, "\n")
  cat("Direction:          ", x$direction, "\n")
  cat("Approaches tested:  ", x$n_approaches, "\n")
  cat("Significant (raw):  ", x$n_significant, " / ", x$n_approaches, "\n",
      sep = "")
  cat("Significant (Holm): ", x$n_holm_significant, " / ", x$n_approaches,
      "\n\n", sep = "")

  # Adjusted table
  cat("--- Approach-Level Results (Holm-adjusted) ---\n\n")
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

  # Effect size
  if (x$effect_size$magnitude != "unavailable") {
    cat("--- Effect Size (Binomial Approach) ---\n\n")
    cat("  Risk difference: ", round(x$effect_size$risk_difference, 6), "\n")
    cat("  Odds ratio:      ", round(x$effect_size$odds_ratio, 6), "\n")
    cat("  Magnitude:        ", x$effect_size$magnitude, "\n\n")
  }

  # Per-approach findings
  cat("--- Per-Approach Findings ---\n\n")
  for (f in x$findings) {
    cat("  * ", f, "\n", sep = "")
  }
  cat("\n")

  # Caveats
  if (length(x$caveats) > 0) {
    cat("--- Caveats ---\n\n")
    for (c in x$caveats) {
      cat("  ! ", c, "\n", sep = "")
    }
    cat("\n")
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
      n_approaches       = 0L,
      n_significant      = 0L,
      n_holm_significant = 0L,
      adjusted_table     = data.frame(),
      effect_size        = list(risk_difference = NA, odds_ratio = NA,
                                magnitude = "unavailable"),
      findings           = "No approaches produced results.",
      caveats            = character(0),
      conclusion         = "No analytic results were available for interpretation."
    ),
    class = "bs_interpretation"
  )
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


.classify_effect <- function(rd, or) {
  # Use absolute risk difference as primary
  abs_rd <- abs(rd)
  if (is.na(abs_rd) && is.na(or)) return("unavailable")

  if (!is.na(abs_rd)) {
    if (abs_rd < 0.001)  return("negligible")
    if (abs_rd < 0.005)  return("small")
    if (abs_rd < 0.02)   return("moderate")
    return("large")
  }

  # Fallback to OR
  if (!is.na(or)) {
    log_or <- abs(log(or))
    if (log_or < 0.1)  return("negligible")
    if (log_or < 0.5)  return("small")
    if (log_or < 1.0)  return("moderate")
    return("large")
  }

  "unavailable"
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


.build_findings <- function(tbl, results, alpha) {
  findings <- character(0)

  for (i in seq_len(nrow(tbl))) {
    app  <- tbl$approach[i]
    est  <- tbl$estimate[i]
    pval <- tbl$p_value[i]
    sig  <- tbl$significant[i] == "Yes"
    dir  <- tbl$direction[i]

    if (app == "Chi-Squared") {
      r_str <- sprintf("r = %.4f", est)
      if (sig) {
        findings <- c(findings, paste0(
          "Chi-Squared: Significant linear association (", r_str,
          ", p = ", format.pval(pval, digits = 3),
          "). Higher imbalance is ",
          if (est < 0) "associated with lower" else "associated with higher",
          " survival."))
      } else {
        findings <- c(findings, paste0(
          "Chi-Squared: No significant linear association (", r_str,
          ", p = ", format.pval(pval, digits = 3), ")."))
      }

    } else if (app == "Beta Regression") {
      if (sig) {
        findings <- c(findings, paste0(
          "Beta Regression: Balance coefficient is significant (",
          sprintf("%.4f", est), ", p = ", format.pval(pval, digits = 3),
          "). ",
          if (est > 0) "Higher balance predicts higher survival."
          else "Higher balance predicts lower survival."))
      } else {
        findings <- c(findings, paste0(
          "Beta Regression: Balance coefficient is not significant (",
          sprintf("%.4f", est), ", p = ", format.pval(pval, digits = 3),
          ")."))
      }

    } else if (app == "Binomial/Bernoulli") {
      rd <- est
      if (sig) {
        findings <- c(findings, paste0(
          "Binomial: Significant risk difference (",
          sprintf("%.5f", rd), ", p = ", format.pval(pval, digits = 3),
          "). ",
          if (rd < 0)
            "Low-balance periods have lower survival than high-balance periods."
          else
            "Low-balance periods have higher survival than high-balance periods."
        ))
      } else {
        findings <- c(findings, paste0(
          "Binomial: Risk difference not significant (",
          sprintf("%.5f", rd), ", p = ", format.pval(pval, digits = 3),
          ")."))
      }

    } else if (app == "Time-Series") {
      if (sig) {
        findings <- c(findings, paste0(
          "Time-Series: Granger causality is significant (p = ",
          format.pval(pval, digits = 3),
          "). Past balance values help predict future survival."))
      } else if (!is.na(pval)) {
        findings <- c(findings, paste0(
          "Time-Series: Granger causality is not significant (p = ",
          format.pval(pval, digits = 3),
          "). No evidence of temporal predictive power."))
      } else {
        findings <- c(findings,
          "Time-Series: Granger causality test not available.")
      }

    } else if (app == "Mixed-Effects") {
      if (sig) {
        or_val <- .get_glmm_or(results$mixed_effects)
        or_str <- if (!is.na(or_val)) sprintf(", OR = %.4f", or_val) else ""
        findings <- c(findings, paste0(
          "Mixed-Effects: GLMM balance coefficient is significant (",
          sprintf("%.4f", est), or_str, ", p = ",
          format.pval(pval, digits = 3),
          "). ",
          if (est > 0)
            "Higher balance increases survival odds after adjusting for clustering."
          else
            "Higher balance decreases survival odds after adjusting for clustering."
        ))
      } else {
        findings <- c(findings, paste0(
          "Mixed-Effects: GLMM balance coefficient is not significant (",
          sprintf("%.4f", est), ", p = ", format.pval(pval, digits = 3),
          ")."))
      }
    }
  }

  if (length(findings) == 0) {
    findings <- "No approaches produced interpretable results."
  }
  findings
}


.get_glmm_or <- function(me_result) {
  if (is.null(me_result)) return(NA_real_)
  or_row <- me_result$table[me_result$table$statistic == "GLMM odds ratio", ]
  if (nrow(or_row) > 0) return(or_row$estimate[1])
  NA_real_
}


.build_caveats <- function(tbl, results, n_total) {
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

  # Multiple testing
  n_tested <- sum(!is.na(tbl$p_value))
  if (n_tested > 1) {
    caveats <- c(caveats, paste0(
      n_tested, " p-values were computed. Holm-Bonferroni ",
      "adjusted p-values are provided to control the ",
      "family-wise error rate."))
  }

  # Ecological inference
  caveats <- c(caveats,
    paste0("These analyses operate at the group level. A significant ",
           "association does not establish an individual-level causal ",
           "mechanism (Robinson, 1950)."))

  # Confounding
  caveats <- c(caveats,
    paste0("Balance may correlate with other group-level ",
           "characteristics (size, resources, case mix) that ",
           "drive survival. Confounding cannot be ruled out from ",
           "observational data alone."))

  caveats
}


.build_conclusion <- function(overall, direction, n_sig, n_holm,
                              n_total, effect_size, alpha) {
  if (n_total == 0) {
    return("No analytic results were available for interpretation.")
  }

  # Opening sentence
  opener <- switch(overall,
    strong = paste0(
      "There is strong evidence of a balance-survival relationship. ",
      n_holm, " of ", n_total, " approaches are significant after ",
      "Holm-Bonferroni correction"),
    moderate = paste0(
      "There is moderate evidence of a balance-survival relationship. ",
      n_sig, " of ", n_total, " approaches are significant at alpha = ",
      alpha),
    weak = paste0(
      "There is weak evidence of a balance-survival relationship. ",
      "Only ", n_sig, " of ", n_total, " approaches reached significance"),
    none = paste0(
      "There is no evidence of a balance-survival relationship. ",
      "None of the ", n_total, " approaches reached significance")
  )

  # Direction sentence
  dir_sent <- switch(direction,
    "balance helps survival" =
      ", and all point in the same direction: higher balance is associated with better survival.",
    "balance hurts survival" =
      ", and all point in the same direction: higher balance is associated with worse survival.",
    "mixed" =
      ", but the approaches disagree on the direction of the effect, weakening the overall conclusion.",
    # indeterminate
      "."
  )

  # Effect size sentence
  es_sent <- ""
  if (effect_size$magnitude != "unavailable" && overall != "none") {
    es_sent <- paste0(
      " The binomial analysis estimates a ", effect_size$magnitude,
      " effect size (risk difference = ",
      sprintf("%.5f", effect_size$risk_difference),
      ", odds ratio = ",
      sprintf("%.4f", effect_size$odds_ratio), ")."
    )
  }

  paste0(opener, dir_sent, es_sent)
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
