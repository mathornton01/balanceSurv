# ============================================================
# analyze_timeseries.R -- Approach 4: Time-Series Analysis
# ============================================================
# Accounts for temporal dependence via:
#   (a) Cross-correlation (base R)
#   (b) Vector Autoregression / VAR (requires {vars})
#   (c) Granger causality (requires {vars})
# ============================================================

#' Time-Series Analysis of Balance and Survival
#'
#' Performs cross-correlation, VAR modelling, and Granger
#' causality testing on the temporal relationship between
#' group balance and daily survival.
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param max_lag Integer, maximum lag for cross-correlation
#'   and VAR order selection.  Default 5.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame of key statistics.}
#'     \item{model}{List with VAR model and Granger test (if available).}
#'     \item{plot_data}{Cross-correlation data for bar plot.}
#'   }
#'
#' @details
#' **Cross-correlation:** Measures correlation between balance(t)
#' and survival(t + lag).  Lag 0 = contemporaneous; positive lags
#' mean balance leads survival.
#'
#' **Granger causality:** Tests whether past balance improves
#' prediction of future survival beyond past survival alone.
#' Requires the \pkg{vars} package.
#'
#' @examples
#' \dontrun{
#' dat <- bs_prepare(cgd, id_col = "id", group_col = "center",
#'                   time_col = "tstop", event_col = "status")
#' res <- analyze_timeseries(dat)
#' res$table
#' plot(res)
#' }
#'
#' @importFrom stats complete.cases sd ccf pnorm
#' @export
analyze_timeseries <- function(data, col_map = NULL, max_lag = 5L,
                               verbose = TRUE) {
  df <- .standardize_data(data, col_map,
                          required = c("balance", "daily_surv_prob",
                                       "timepoint", "sim"))
  df <- df[complete.cases(df[, c("balance", "daily_surv_prob")]), ]
  sim_ids <- sort(unique(df$sim))

  # ----------------------------------------------------------
  # (a) Cross-correlation
  # ----------------------------------------------------------
  ccf_matrix <- NULL
  ccf_lags   <- NULL
  n_valid    <- 0L

  for (s in sim_ids) {
    s_df <- df[df$sim == s, ]
    s_df <- s_df[order(s_df$timepoint), ]
    if (nrow(s_df) < max_lag + 3) next

    ccf_obj <- ccf(s_df$balance, s_df$daily_surv_prob,
                   lag.max = max_lag, plot = FALSE)
    n_valid <- n_valid + 1L

    if (is.null(ccf_matrix)) {
      ccf_lags   <- as.numeric(ccf_obj$lag)
      ccf_matrix <- matrix(NA, nrow = length(sim_ids),
                           ncol = length(ccf_obj$acf))
    }
    row_idx <- which(sim_ids == s)
    ccf_matrix[row_idx, ] <- as.numeric(ccf_obj$acf)
  }

  mean_ccf <- if (!is.null(ccf_matrix)) {
    colMeans(ccf_matrix, na.rm = TRUE)
  } else {
    numeric(0)
  }

  # Approximate significance band (1.96 / sqrt(n))
  # Use average series length
  avg_n   <- mean(vapply(sim_ids, function(s) sum(df$sim == s), integer(1)))
  sig_lim <- 1.96 / sqrt(avg_n)

  # Build plot data
  plot_df <- if (length(mean_ccf) > 0) {
    data.frame(lag = ccf_lags, ccf = mean_ccf,
               sig_upper = sig_lim, sig_lower = -sig_lim)
  } else {
    data.frame(lag = numeric(0), ccf = numeric(0),
               sig_upper = numeric(0), sig_lower = numeric(0))
  }

  # ----------------------------------------------------------
  # (b) VAR and (c) Granger causality
  # ----------------------------------------------------------
  var_model    <- NULL
  granger      <- NULL
  granger_p    <- NA_real_
  var_order    <- NA_integer_
  var_r_sq     <- NA_real_

  has_vars <- requireNamespace("vars", quietly = TRUE)

  if (has_vars && length(sim_ids) > 0) {
    s1_df <- df[df$sim == sim_ids[1], ]
    s1_df <- s1_df[order(s1_df$timepoint), ]

    if (sd(s1_df$balance) > 1e-10 && sd(s1_df$daily_surv_prob) > 1e-10) {
      ts_mat <- cbind(balance  = s1_df$balance,
                      survival = s1_df$daily_surv_prob)

      var_select <- vars::VARselect(ts_mat, lag.max = max_lag, type = "const")
      best_order <- max(1L, min(var_select$selection["AIC(n)"], max_lag))

      var_model <- vars::VAR(ts_mat, p = best_order, type = "const")
      var_order <- best_order
      var_r_sq  <- summary(var_model)$varresult$survival$r.squared

      tryCatch({
        granger   <- vars::causality(var_model, cause = "balance")
        granger_p <- granger$Granger$p.value
      }, error = function(e) NULL)
    }
  }

  # Build results table
  tbl_rows <- list()
  if (length(mean_ccf) > 0) {
    lag0_idx <- which(ccf_lags == 0)
    best_idx <- which.max(abs(mean_ccf))
    tbl_rows <- c(tbl_rows, list(
      data.frame(statistic = "CCF at lag 0",
                 estimate = mean_ccf[lag0_idx], p_value = NA),
      data.frame(statistic = paste0("Strongest CCF (lag ", ccf_lags[best_idx], ")"),
                 estimate = mean_ccf[best_idx], p_value = NA)
    ))
  }
  if (!is.na(var_order)) {
    tbl_rows <- c(tbl_rows, list(
      data.frame(statistic = "VAR optimal order (AIC)",
                 estimate = var_order, p_value = NA),
      data.frame(statistic = "VAR survival eq. R-squared",
                 estimate = var_r_sq, p_value = NA)
    ))
  }
  if (!is.na(granger_p)) {
    tbl_rows <- c(tbl_rows, list(
      data.frame(statistic = "Granger causality (balance -> survival)",
                 estimate = NA, p_value = granger_p)
    ))
  }
  if (length(tbl_rows) == 0) {
    tbl <- data.frame(statistic = "No results", estimate = NA, p_value = NA,
                      stringsAsFactors = FALSE)
  } else {
    tbl <- do.call(rbind, tbl_rows)
  }
  tbl$stringsAsFactors <- NULL

  result <- .bs_result(
    approach  = "Time-Series Analysis",
    table     = tbl,
    model     = list(var_model = var_model, granger = granger),
    plot_data = plot_df,
    extras    = list(mean_ccf = mean_ccf, ccf_lags = ccf_lags)
  )

  if (verbose) print(result)
  invisible(result)
}
