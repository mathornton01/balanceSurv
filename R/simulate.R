# ============================================================
# simulate.R — Simulation Engine
# ============================================================
# This file contains the core simulation functions that:
#   1. Randomly allocate individuals into groups.
#   2. Simulate daily survival as Bernoulli trials whose
#      probability depends on current group balance.
#   3. (Optionally) Allow new individuals to ENTER groups
#      over time, not just leave via death.
#
# THE FEEDBACK LOOP (why this is interesting):
#   Deaths change the group composition → which changes the
#   balance → which changes future survival probabilities.
#   This creates a dynamic feedback loop that makes the
#   relationship between balance and survival non-trivial
#   to detect statistically.
# ============================================================

#' Simulate Initial Group Allocation
#'
#' Randomly assigns `n_individuals` to groups with uniform
#' probability.  Groups are labelled with capital letters
#' (A, B, C, ...).
#'
#' @param n_individuals Integer, total number of individuals.
#' @param n_grp Integer, number of groups.  Defaults to
#'   [get_n_groups()].
#'
#' @return A data frame with columns `id` (integer) and
#'   `group` (character: "A", "B", etc.).
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' df <- simulate_groups(1000)
#' table(df$group)
#' }
#'
#' @keywords internal
simulate_groups <- function(n_individuals, n_grp = NULL) {
  if (is.null(n_grp)) n_grp <- get_n_groups()

  data.frame(
    id    = seq_len(n_individuals),
    group = sample(LETTERS[1:n_grp], n_individuals, replace = TRUE),
    stringsAsFactors = FALSE
  )
}


#' Simulate Survival Over Multiple Timepoints
#'
#' Runs a discrete-time survival simulation.  At each timepoint,
#' every living individual faces a Bernoulli trial:
#' \deqn{P(\text{survive}) = 1 - \text{effect\_size} \times B_t}
#' where \eqn{B_t} is the current balance of the group composition.
#'
#' When `effect_size = 0`, balance has no effect on survival (the
#' null hypothesis is true).  Larger values of `effect_size`
#' create a stronger link between balance and daily mortality.
#'
#' **Entry/exit dynamics:** If `entry_rate > 0`, new individuals
#' join the population at each timepoint.  The number entering
#' follows a Poisson distribution with mean
#' `entry_rate * n_individuals`.  New entrants are randomly
#' assigned to groups.  This models real-world scenarios
#' (hospital admissions, new hires, immigration) where group
#' composition changes from BOTH arrivals and departures.
#'
#' @param n_individuals Integer, starting population size.
#' @param n_grp Integer, number of groups.  Defaults to
#'   [get_n_groups()].
#' @param n_timepoints Integer, number of discrete time steps.
#' @param effect_size Numeric in \[0, 1\], strength of the
#'   balance-survival link.  0 = no effect (null), larger =
#'   stronger.  Default 0.
#' @param base_survival Numeric in (0, 1), baseline daily
#'   survival probability when balance = 0.  Default 0.99.
#' @param entry_rate Numeric >= 0, expected proportion of new
#'   entrants per timepoint (relative to initial population).
#'   0 = no entry (deaths only).  Default 0.
#'
#' @return A data frame with columns:
#'   \describe{
#'     \item{id}{Individual identifier.}
#'     \item{group}{Group assignment (letter).}
#'     \item{survived_1, ..., survived_T}{Logical: did this
#'       individual survive through timepoint t?  `FALSE` once
#'       dead (absorbing state).}
#'     \item{entry_time}{Integer: timepoint when this individual
#'       entered (1 for original members).}
#'   }
#'
#' @details
#' The survival model works as follows:
#' \enumerate{
#'   \item At the start of each timepoint, compute the balance
#'     of currently living individuals.
#'   \item Each living individual independently survives with
#'     probability `base_survival + effect_size * (balance - 0.5)`,
#'     clamped to \[0.01, 1\] to avoid degenerate probabilities.
#'   \item Dead individuals remain dead (absorbing state).
#'   \item If `entry_rate > 0`, new individuals arrive and are
#'     assigned to random groups.
#' }
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' sim <- simulate_survival(500, n_timepoints = 30, effect_size = 0.1)
#' # Check how many survived to the last day
#' sum(sim$survived_30)
#' }
#'
#' @importFrom stats runif rpois
#' @keywords internal
simulate_survival <- function(n_individuals,
                              n_grp         = NULL,
                              n_timepoints  = 90L,
                              effect_size   = 0,
                              base_survival = 0.99,
                              entry_rate    = 0) {
  if (is.null(n_grp)) n_grp <- get_n_groups()

  # Start with the initial cohort
  individuals <- simulate_groups(n_individuals, n_grp)
  individuals$entry_time <- 1L

  # We'll track the next available ID for new entrants

  next_id <- n_individuals + 1L

  for (t in seq_len(n_timepoints)) {
    col_name <- paste0("survived_", t)

    if (t == 1L) {
      # Everyone is alive at the start of day 1
      alive_idx <- seq_len(nrow(individuals))
    } else {
      prev_col  <- paste0("survived_", t - 1L)
      alive_idx <- which(individuals[[prev_col]] == TRUE &
                         individuals$entry_time <= t)
    }

    # Compute balance among currently living individuals
    alive_df <- individuals[alive_idx, , drop = FALSE]
    bal <- calculate_balance(alive_df, n_grp)

    # Survival probability for this timepoint:
    #   base_survival + effect_size * (balance - 0.5)
    # The (balance - 0.5) centring means:
    #   - When balance = 0.5, survival = base_survival
    #   - Higher balance → higher survival (if effect_size > 0)
    #   - Lower balance → lower survival
    surv_prob <- base_survival + effect_size * (bal - 0.5)
    surv_prob <- pmin(pmax(surv_prob, 0.01), 1)  # clamp

    # Bernoulli trial for each living individual
    survived <- rep(FALSE, nrow(individuals))
    survived[alive_idx] <- runif(length(alive_idx)) < surv_prob

    # Individuals who entered after this timepoint are NA
    # (they don't exist yet)
    survived[individuals$entry_time > t] <- NA

    individuals[[col_name]] <- survived

    # --- New entrants (entry/exit dynamics) ---
    if (entry_rate > 0) {
      n_new <- rpois(1, entry_rate * n_individuals)
      if (n_new > 0) {
        new_df <- data.frame(
          id         = seq(next_id, length.out = n_new),
          group      = sample(LETTERS[1:n_grp], n_new, replace = TRUE),
          entry_time = as.integer(t + 1L),
          stringsAsFactors = FALSE
        )
        next_id <- next_id + n_new

        # Fill in prior survival columns with NA
        # (they weren't present yet)
        for (prev_t in seq_len(t)) {
          new_df[[paste0("survived_", prev_t)]] <- NA
        }

        individuals <- rbind(individuals, new_df)
      }
    }
  }

  return(individuals)
}


#' Run a Complete Simulation
#'
#' Convenience wrapper that calls [simulate_survival()] with
#' the specified parameters.  Equivalent to calling
#' `simulate_survival()` directly but provides a memorable
#' name and mirrors the original `sim.r` API.
#'
#' @inheritParams simulate_survival
#'
#' @return A data frame (see [simulate_survival()]).
#'
#' @examples
#' \dontrun{
#' set_n_groups(5)
#' result <- run_simulation(1000, n_timepoints = 30)
#' }
#'
#' @keywords internal
run_simulation <- function(n_individuals,
                           n_grp         = NULL,
                           n_timepoints  = 90L,
                           effect_size   = 0,
                           base_survival = 0.99,
                           entry_rate    = 0) {
  simulate_survival(n_individuals, n_grp, n_timepoints,
                    effect_size, base_survival, entry_rate)
}
