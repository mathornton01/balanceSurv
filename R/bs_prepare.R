# ============================================================
# bs_prepare.R -- Prepare Individual-Level Data for Analysis
# ============================================================
# Many real-world datasets have one row per individual (or per
# individual-event), not one row per (group x timepoint).
# This function aggregates individual-level data into the
# summary format that the analyze_*() functions expect.
#
# Example: the CGD dataset from the survival package has one
# row per patient-infection.  bs_prepare() turns it into a
# data frame with one row per (hospital x time_interval),
# recording balance, survival counts, and chi-squared stats.
# ============================================================

#' Prepare Individual-Level Data for Analysis
#'
#' Aggregates individual-level data (one row per person or
#' per event) into the summary format that `analyze_*()`
#' functions expect: one row per (cluster x time period) with
#' balance, survival counts, and imbalance statistics.
#'
#' @param data A data frame with individual-level records.
#' @param id_col Character, column name for person/subject ID.
#' @param group_col Character, column name for group membership
#'   (the trait whose balance we measure).
#' @param time_col Character, column name for time of event
#'   or last observation.
#' @param event_col Character, column name for the event
#'   indicator (1 = event occurred, 0 = censored).
#' @param cluster_col Character or NULL, column for the
#'   clustering variable (hospital, site, simulation).
#'   If NULL, all data is treated as one cluster.
#' @param n_groups Integer or NULL, number of groups.  If NULL,
#'   inferred from the data.
#' @param time_breaks Numeric vector of break points for
#'   discretising time, or a single integer for the number of
#'   equal-width bins.  If NULL, 20 equal-width bins are used.
#'
#' @return A data frame in the standard balanceSurv format
#'   with columns: `sim`, `timepoint`, `n_alive_start`,
#'   `n_survived`, `n_died`, `balance`, `chi_sq_stat`,
#'   `chi_sq_p`, `daily_surv_prob`.
#'
#' @examples
#' # Prepare the bundled hospital infection dataset
#' data(hospital_infections)
#' prepared <- bs_prepare(hospital_infections,
#'   id_col    = "patient_id",
#'   group_col = "hospital",
#'   time_col  = "follow_up_months",
#'   event_col = "infection")
#' head(prepared)
#'
#' # Prepare the raw CGD clinical trial data
#' data(cgd_raw)
#' cgd_prep <- bs_prepare(cgd_raw,
#'   id_col    = "patient_id",
#'   group_col = "center",
#'   time_col  = "time_days",
#'   event_col = "infection",
#'   n_groups  = 13)
#' head(cgd_prep)
#'
#' @importFrom stats setNames
#' @export
bs_prepare <- function(data,
                       id_col,
                       group_col,
                       time_col,
                       event_col,
                       cluster_col = NULL,
                       n_groups    = NULL,
                       time_breaks = NULL) {

  # Validate columns exist
  needed <- c(id_col, group_col, time_col, event_col)
  if (!is.null(cluster_col)) needed <- c(needed, cluster_col)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in data: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # Extract and standardize
  ids    <- data[[id_col]]
  groups <- as.character(data[[group_col]])
  times  <- as.numeric(data[[time_col]])
  events <- as.integer(data[[event_col]])

  if (is.null(cluster_col)) {
    clusters <- rep(1L, nrow(data))
  } else {
    clusters <- as.character(data[[cluster_col]])
  }

  # Determine group levels
  group_levels <- sort(unique(groups))
  if (is.null(n_groups)) n_groups <- length(group_levels)

  # Map groups to short labels for internal use
  if (n_groups <= 26) {
    mapped_levels <- LETTERS[seq_len(n_groups)]
  } else {
    mapped_levels <- paste0("G", seq_len(n_groups))
  }
  group_map <- setNames(mapped_levels, group_levels)
  groups_mapped <- group_map[groups]

  # Set package internal n_groups
  old_n <- get_n_groups()
  set_n_groups(n_groups)
  on.exit(set_n_groups(old_n))

  # Discretise time
  if (is.null(time_breaks)) {
    time_breaks <- seq(min(times, na.rm = TRUE),
                       max(times, na.rm = TRUE) + 1,
                       length.out = 21)
  } else if (length(time_breaks) == 1) {
    time_breaks <- seq(min(times, na.rm = TRUE),
                       max(times, na.rm = TRUE) + 1,
                       length.out = time_breaks + 1)
  }
  n_tp <- length(time_breaks) - 1

  # Process each cluster
  cluster_ids <- sort(unique(clusters))
  all_rows <- vector("list", length(cluster_ids) * n_tp)
  row_idx <- 0L

  for (cl in cluster_ids) {
    cl_mask <- clusters == cl

    for (i in seq_len(n_tp)) {
      t_start <- time_breaks[i]
      t_end   <- time_breaks[i + 1]

      # At risk: entered before t_end AND event/censor time >= t_start
      at_risk_mask <- cl_mask & times >= t_start

      n_start <- sum(at_risk_mask)
      if (n_start == 0) {
        row_idx <- row_idx + 1L
        all_rows[[row_idx]] <- data.frame(
          sim = cl, timepoint = i,
          n_alive_start = 0L, n_survived = 0L, n_died = 0L,
          balance = NA_real_, chi_sq_stat = NA_real_,
          chi_sq_p = NA_real_, daily_surv_prob = NA_real_,
          stringsAsFactors = FALSE)
        next
      }

      # Events in this interval
      event_mask <- at_risk_mask & events == 1 &
                    times >= t_start & times < t_end
      n_events   <- sum(event_mask)
      n_survived <- n_start - n_events

      # Balance among those at risk
      at_risk_groups <- groups_mapped[at_risk_mask]
      balance_df <- data.frame(
        id    = seq_len(n_start),
        group = at_risk_groups,
        stringsAsFactors = FALSE
      )

      bal    <- calculate_balance(balance_df, n_grp = n_groups,
                                  group_levels = mapped_levels)
      chi_sq <- calculate_chi_squared(balance_df, n_grp = n_groups,
                                      group_levels = mapped_levels)

      row_idx <- row_idx + 1L
      all_rows[[row_idx]] <- data.frame(
        sim             = cl,
        timepoint       = i,
        n_alive_start   = n_start,
        n_survived      = n_survived,
        n_died          = n_events,
        balance         = bal,
        chi_sq_stat     = chi_sq$statistic,
        chi_sq_p        = chi_sq$p.value,
        daily_surv_prob = n_survived / n_start,
        stringsAsFactors = FALSE)
    }
  }

  result <- do.call(rbind, all_rows[seq_len(row_idx)])
  result
}
