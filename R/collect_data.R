# ============================================================
# collect_data.R — Multi-Simulation Data Collection
# ============================================================
# Runs many independent simulations and collapses results into
# a tidy "long" data frame with one row per
# (simulation × timepoint).  This is the dataset that all
# the analyze_*() functions expect as input.
#
# WHY MULTIPLE SIMULATIONS?
#   A single simulation run is subject to random variation.
#   By running many simulations (e.g., 30), we get a
#   distribution of outcomes that lets us estimate the
#   *average* relationship between balance and survival,
#   along with its variability.
# ============================================================

#' Collect Data from Multiple Simulations
#'
#' Runs `n_sims` independent simulations and returns a long
#' data frame recording, for each (simulation, timepoint):
#' counts of alive/dead, balance, chi-squared statistic, and
#' daily and cumulative survival probabilities.
#'
#' @param n_sims Integer, number of independent simulation
#'   runs.  Default 30.
#' @param n_individuals Integer, population size per run.
#'   Default 10000.
#' @param n_grp Integer, number of groups.  Defaults to
#'   [get_n_groups()].
#' @param n_timepoints Integer, timepoints per run.
#'   Default 90.
#' @param effect_size Numeric, balance-survival link strength.
#'   Default 0.
#' @param base_survival Numeric, baseline daily survival.
#'   Default 0.99.
#' @param entry_rate Numeric, entry rate for new individuals.
#'   Default 0 (no entry).
#' @param verbose Logical, print progress messages?
#'   Default TRUE.
#'
#' @return A data frame with columns:
#'   \describe{
#'     \item{sim}{Simulation number (1 to n_sims).}
#'     \item{timepoint}{Timepoint within the simulation.}
#'     \item{n_alive_start}{Individuals alive at start of day.}
#'     \item{n_survived}{Individuals alive at end of day.}
#'     \item{n_died}{Deaths during this timepoint.}
#'     \item{n_entered}{New entrants (if entry_rate > 0).}
#'     \item{balance}{Custom balance metric \[0, 1\].}
#'     \item{chi_sq_stat}{Chi-squared statistic.}
#'     \item{chi_sq_p}{Chi-squared p-value.}
#'     \item{daily_surv_prob}{Proportion surviving this day.}
#'     \item{cumul_surv_rate}{Proportion of *original* cohort
#'       still alive.}
#'   }
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' dat <- collect_simulation_data(n_sims = 5, n_individuals = 500,
#'                                n_timepoints = 30, effect_size = 0.1)
#' head(dat)
#' }
#'
#' @keywords internal
collect_simulation_data <- function(n_sims        = 30L,
                                    n_individuals  = 10000L,
                                    n_grp          = NULL,
                                    n_timepoints   = 90L,
                                    effect_size    = 0,
                                    base_survival  = 0.99,
                                    entry_rate     = 0,
                                    verbose        = TRUE) {
  if (is.null(n_grp)) n_grp <- get_n_groups()

  all_results <- vector("list", n_sims)

  if (verbose) {
    message("Running ", n_sims, " simulations (n = ", n_individuals,
            ", groups = ", n_grp, ", timepoints = ", n_timepoints,
            ", effect = ", effect_size, ") ...")
  }

  for (s in seq_len(n_sims)) {
    if (verbose && s %% 10 == 0) {
      message("  Completed simulation ", s, " of ", n_sims)
    }

    sim_data <- simulate_survival(n_individuals, n_grp, n_timepoints,
                                  effect_size, base_survival, entry_rate)

    # The "original cohort" = those present at time 1
    n_original <- sum(sim_data$entry_time == 1L)

    tp_rows <- lapply(seq_len(n_timepoints), function(i) {
      col_name <- paste0("survived_", i)

      # Who is alive at the START of this timepoint?
      if (i == 1L) {
        alive_start <- sim_data[sim_data$entry_time <= 1L, ]
      } else {
        prev_col <- paste0("survived_", i - 1L)
        alive_start <- sim_data[
          !is.na(sim_data[[prev_col]]) & sim_data[[prev_col]] == TRUE &
          sim_data$entry_time <= i, , drop = FALSE
        ]
      }

      n_start <- nrow(alive_start)

      # Edge case: everyone dead
      if (n_start == 0L) {
        return(data.frame(
          sim = s, timepoint = i, n_alive_start = 0L,
          n_survived = 0L, n_died = 0L, n_entered = 0L,
          balance = NA_real_, chi_sq_stat = NA_real_,
          chi_sq_p = NA_real_, daily_surv_prob = NA_real_,
          cumul_surv_rate = 0
        ))
      }

      # Count survivors at end of this timepoint
      n_survived <- sum(sim_data[[col_name]] == TRUE, na.rm = TRUE)
      n_died     <- n_start - n_survived

      # New entrants this timepoint
      n_entered <- sum(sim_data$entry_time == i + 1L)

      # Balance among those alive at start
      bal    <- calculate_balance(alive_start, n_grp)
      chi_sq <- calculate_chi_squared(alive_start, n_grp)

      data.frame(
        sim             = s,
        timepoint       = i,
        n_alive_start   = n_start,
        n_survived      = n_survived,
        n_died          = n_died,
        n_entered       = n_entered,
        balance         = bal,
        chi_sq_stat     = chi_sq$statistic,
        chi_sq_p        = chi_sq$p.value,
        daily_surv_prob = n_survived / n_start,
        cumul_surv_rate = n_survived / n_original
      )
    })

    all_results[[s]] <- do.call(rbind, tp_rows)
  }

  result <- do.call(rbind, all_results)
  if (verbose) {
    message("Data collection complete: ", nrow(result), " observations.")
  }
  return(result)
}
