# ============================================================
# bs_result.R -- S3 Class for Analysis Results
# ============================================================
# Every analyze_*() function returns a "bs_result" object
# with a consistent structure.  This gives users:
#   - $table: a data frame of key statistics
#   - $model: the fitted model object(s)
#   - $plot_data: data shaped for plotting
#   - print() / plot() / summary() methods
# ============================================================

#' @importFrom grDevices rgb
#' @importFrom graphics abline barplot
#' @importFrom stats lm reorder
#' @keywords internal
NULL

# Suppress R CMD check NOTEs for ggplot2 .data pronoun
utils::globalVariables(".data")

# Constructor (internal)
.bs_result <- function(approach, table, model = NULL,
                       plot_data = NULL, extras = list()) {
  structure(
    c(list(approach  = approach,
           table     = table,
           model     = model,
           plot_data = plot_data),
      extras),
    class = c(paste0("bs_", gsub("[^a-z]", "_", tolower(approach))),
              "bs_result")
  )
}

#' @export
print.bs_result <- function(x, ...) {
  cat("\n========================================================\n")
  cat("balanceSurv:", x$approach, "\n")
  cat("========================================================\n\n")

  if (!is.null(x$table) && nrow(x$table) > 0) {
    # Print the table neatly
    tbl <- x$table
    # Format p-values nicely
    if ("p_value" %in% names(tbl)) {
      tbl$p_value <- vapply(tbl$p_value, function(p) {
        if (is.na(p)) return("NA")
        format.pval(p, digits = 4)
      }, character(1))
    }
    # Format numeric columns
    for (cn in names(tbl)) {
      if (is.numeric(tbl[[cn]])) {
        tbl[[cn]] <- round(tbl[[cn]], 6)
      }
    }
    print(tbl, row.names = FALSE, right = FALSE)
  }
  cat("\n")
  invisible(x)
}

#' @export
summary.bs_result <- function(object, ...) {
  print(object, ...)
}

#' @export
plot.bs_result <- function(x, ...) {
  if (is.null(x$plot_data)) {
    message("No plot data available for this result.")
    return(invisible(NULL))
  }

  use_ggplot <- requireNamespace("ggplot2", quietly = TRUE)

  if (use_ggplot) {
    .plot_ggplot(x, ...)
  } else {
    .plot_base(x, ...)
  }
}

# ---- ggplot2 plotting ----
.plot_ggplot <- function(x, ...) {
  ggplot2 <- asNamespace("ggplot2")
  pd <- x$plot_data

  approach_class <- class(x)[1]

  if (approach_class == "bs_chi_squared_analysis") {
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$chi_sq_stat,
                                           y = .data$daily_surv_prob)) +
      ggplot2::geom_point(alpha = 0.15, size = 0.8, color = "steelblue") +
      ggplot2::geom_smooth(method = "lm", color = "red", se = TRUE) +
      ggplot2::labs(title = "Chi-Squared Imbalance vs Daily Survival",
                    x = "Chi-squared Statistic (Imbalance)",
                    y = "Daily Survival Probability") +
      ggplot2::theme_minimal()
    print(p)
    return(invisible(p))

  } else if (approach_class == "bs_beta_regression") {
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$balance,
                                           y = .data$daily_surv_prob)) +
      ggplot2::geom_point(alpha = 0.15, size = 0.8, color = "darkgreen") +
      ggplot2::geom_smooth(method = "lm", color = "red", se = TRUE) +
      ggplot2::labs(title = "Beta Regression: Balance vs Daily Survival",
                    x = "Balance Metric",
                    y = "Daily Survival Probability") +
      ggplot2::theme_minimal()
    print(p)
    return(invisible(p))

  } else if (approach_class == "bs_binomial___bernoulli_analysis") {
    # Forest-plot style: effect sizes with CIs
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$balance,
                                           y = .data$daily_surv_prob)) +
      ggplot2::geom_point(alpha = 0.15, size = 0.8, color = "darkorange") +
      ggplot2::geom_smooth(method = "glm",
                           method.args = list(family = "quasibinomial"),
                           color = "red", se = TRUE) +
      ggplot2::labs(title = "Binomial: Balance vs Survival Proportion",
                    x = "Balance Metric",
                    y = "Survival Proportion") +
      ggplot2::theme_minimal()
    print(p)
    return(invisible(p))

  } else if (approach_class == "bs_time_series_analysis") {
    # Cross-correlation bar plot
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$lag, y = .data$ccf)) +
      ggplot2::geom_col(fill = "steelblue", width = 0.6) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.5) +
      ggplot2::labs(title = "Cross-Correlation: Balance vs Survival",
                    x = "Lag", y = "Mean Cross-Correlation") +
      ggplot2::theme_minimal()
    # Add significance bands if we have them
    if ("sig_upper" %in% names(pd)) {
      p <- p +
        ggplot2::geom_hline(yintercept = pd$sig_upper[1],
                            linetype = "dashed", color = "red", alpha = 0.5) +
        ggplot2::geom_hline(yintercept = pd$sig_lower[1],
                            linetype = "dashed", color = "red", alpha = 0.5)
    }
    print(p)
    return(invisible(p))

  } else if (approach_class == "bs_mixed_effects_analysis") {
    if ("balance" %in% names(pd)) {
      p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$balance,
                                             y = .data$daily_surv_prob)) +
        ggplot2::geom_point(alpha = 0.15, size = 0.8, color = "purple") +
        ggplot2::geom_smooth(method = "glm",
                             method.args = list(family = "quasibinomial"),
                             color = "red", se = TRUE) +
        ggplot2::labs(title = "Mixed-Effects: Balance vs Survival",
                      x = "Balance Metric",
                      y = "Daily Survival Probability") +
        ggplot2::theme_minimal()
      print(p)
      return(invisible(p))
    }
  }

  message("No ggplot2 plot defined for this approach.")
  invisible(NULL)
}

# ---- Base R fallback plotting ----
.plot_base <- function(x, ...) {
  pd <- x$plot_data
  approach_class <- class(x)[1]

  if (approach_class == "bs_chi_squared_analysis") {
    plot(pd$chi_sq_stat, pd$daily_surv_prob,
         pch = 16, col = rgb(0.27, 0.51, 0.71, 0.15), cex = 0.6,
         xlab = "Chi-squared Statistic", ylab = "Daily Survival Prob",
         main = "Chi-Squared Imbalance vs Survival")
    fit <- lm(daily_surv_prob ~ chi_sq_stat, data = pd)
    abline(fit, col = "red", lwd = 2)

  } else if (approach_class == "bs_beta_regression") {
    plot(pd$balance, pd$daily_surv_prob,
         pch = 16, col = rgb(0, 0.39, 0, 0.15), cex = 0.6,
         xlab = "Balance Metric", ylab = "Daily Survival Prob",
         main = "Beta Regression: Balance vs Survival")
    fit <- lm(daily_surv_prob ~ balance, data = pd)
    abline(fit, col = "red", lwd = 2)

  } else if (approach_class == "bs_binomial___bernoulli_analysis") {
    plot(pd$balance, pd$daily_surv_prob,
         pch = 16, col = rgb(1, 0.55, 0, 0.15), cex = 0.6,
         xlab = "Balance Metric", ylab = "Survival Proportion",
         main = "Binomial: Balance vs Survival")
    fit <- lm(daily_surv_prob ~ balance, data = pd)
    abline(fit, col = "red", lwd = 2)

  } else if (approach_class == "bs_time_series_analysis") {
    barplot(pd$ccf, names.arg = pd$lag,
            col = "steelblue", border = NA,
            xlab = "Lag", ylab = "Mean CCF",
            main = "Cross-Correlation: Balance vs Survival")
    abline(h = 0, lwd = 1)
    if ("sig_upper" %in% names(pd)) {
      abline(h = pd$sig_upper[1], lty = 2, col = "red")
      abline(h = pd$sig_lower[1], lty = 2, col = "red")
    }

  } else if (approach_class == "bs_mixed_effects_analysis") {
    if ("balance" %in% names(pd)) {
      plot(pd$balance, pd$daily_surv_prob,
           pch = 16, col = rgb(0.5, 0, 0.5, 0.15), cex = 0.6,
           xlab = "Balance Metric", ylab = "Daily Survival Prob",
           main = "Mixed-Effects: Balance vs Survival")
      fit <- lm(daily_surv_prob ~ balance, data = pd)
      abline(fit, col = "red", lwd = 2)
    }
  } else {
    message("No base plot defined for this approach.")
  }

  invisible(NULL)
}


# ---- Summary result class (for summarize_all_approaches) ----

#' @export
print.bs_summary <- function(x, ...) {
  cat("\n========================================================\n")
  cat("balanceSurv: Comparative Summary -- Five Approaches\n")
  cat("========================================================\n\n")

  if (!is.null(x$table) && nrow(x$table) > 0) {
    tbl <- x$table
    if ("p_value" %in% names(tbl)) {
      tbl$p_value <- vapply(tbl$p_value, function(p) {
        if (is.na(p)) return("NA")
        format.pval(p, digits = 4)
      }, character(1))
    }
    if ("estimate" %in% names(tbl)) {
      tbl$estimate <- round(tbl$estimate, 6)
    }
    print(tbl, row.names = FALSE, right = FALSE)
  }

  cat("\nConsistency across approaches strengthens evidence;\n")
  cat("disagreement suggests the signal may be weak or\n")
  cat("an artefact of a specific modelling assumption.\n\n")
  invisible(x)
}

#' @export
plot.bs_summary <- function(x, ...) {
  if (is.null(x$table) || nrow(x$table) == 0) {
    message("No summary data to plot.")
    return(invisible(NULL))
  }

  tbl <- x$table
  tbl <- tbl[!is.na(tbl$p_value), ]
  if (nrow(tbl) == 0) return(invisible(NULL))

  use_ggplot <- requireNamespace("ggplot2", quietly = TRUE)

  if (use_ggplot) {
    tbl$significant <- ifelse(tbl$p_value < 0.05, "Yes", "No")
    tbl$neg_log_p <- -log10(pmax(tbl$p_value, 1e-300))

    p <- ggplot2::ggplot(tbl, ggplot2::aes(
        x = reorder(.data$approach, .data$neg_log_p),
        y = .data$neg_log_p,
        fill = .data$significant)) +
      ggplot2::geom_col(width = 0.6) +
      ggplot2::geom_hline(yintercept = -log10(0.05),
                          linetype = "dashed", color = "red") +
      ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = c("No" = "gray70", "Yes" = "steelblue")) +
      ggplot2::labs(title = "Significance Across Approaches",
                    x = NULL, y = "-log10(p-value)",
                    fill = "p < 0.05") +
      ggplot2::theme_minimal()
    print(p)
    return(invisible(p))
  } else {
    # Base R fallback
    tbl$neg_log_p <- -log10(pmax(tbl$p_value, 1e-300))
    bp <- barplot(tbl$neg_log_p, names.arg = tbl$approach,
                  horiz = TRUE, las = 1, col = "steelblue",
                  xlab = "-log10(p-value)",
                  main = "Significance Across Approaches")
    abline(v = -log10(0.05), lty = 2, col = "red")
    invisible(NULL)
  }
}
