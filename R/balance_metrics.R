# ============================================================
# balance_metrics.R — Balance and Chi-Squared Metrics
# ============================================================
# These functions measure how evenly individuals are spread
# across groups.  "Perfect balance" means every group has the
# same count; "perfect imbalance" means everyone is in one
# group.
#
# TWO METRICS are provided:
#
#   1. calculate_balance()  — a custom metric bounded in [0, 1]:
#        balance = 1 - sum(|observed - expected|) / (2 * total)
#      where expected = total / n_groups.
#      This metric equals 1 when counts are perfectly uniform
#      and approaches 0 as imbalance grows.
#
#   2. calculate_chi_squared()  — the classical chi-squared
#      goodness-of-fit statistic:
#        X² = Σ (O_k - E_k)² / E_k
#      Higher X² means greater departure from uniformity.
#      Unlike our custom metric, X² is unbounded above, and
#      its magnitude depends on sample size.
# ============================================================

#' Calculate Group Balance
#'
#' Computes a custom balance metric in \[0, 1\] that measures
#' how uniformly individuals are distributed across groups.
#'
#' The formula is:
#' \deqn{B = 1 - \frac{\sum_{k=1}^{K} |O_k - E_k|}{2N}}
#' where \eqn{O_k} is the observed count in group \eqn{k},
#' \eqn{E_k = N/K} is the expected count under uniformity,
#' and \eqn{N} is the total number of individuals.
#'
#' @param individuals A data frame with at least a `group` column.
#'   Each row represents one individual.
#' @param n_grp Number of groups.  If `NULL` (the default), uses
#'   the package-level value from [get_n_groups()].
#'
#' @return A single numeric value in \[0, 1\].
#'   1 = perfectly balanced, 0 = maximally imbalanced.
#'
#' @examples
#' \dontrun{
#' df <- data.frame(id = 1:100,
#'                  group = sample(LETTERS[1:5], 100, replace = TRUE))
#' set_n_groups(5)
#' calculate_balance(df)
#' }
#'
#' @keywords internal
calculate_balance <- function(individuals, n_grp = NULL, group_levels = NULL) {
  if (is.null(n_grp)) n_grp <- get_n_groups()

  # Determine the group levels to use
  if (is.null(group_levels)) {
    if (n_grp <= 26) {
      group_levels <- LETTERS[1:n_grp]
    } else {
      group_levels <- sort(unique(individuals$group))
    }
  }

  # Count how many individuals are in each group.
  group_counts <- as.numeric(table(factor(individuals$group,
                                          levels = group_levels)))

  total <- sum(group_counts)
  if (total == 0) return(NA_real_)

  expected <- total / n_grp

  # The numerator sums the absolute deviations from uniform.
  # Dividing by 2*total normalises it to [0, 1].
  balance <- 1 - sum(abs(group_counts - expected)) / (2 * total)
  return(balance)
}


#' Calculate Chi-Squared Imbalance Statistic
#'
#' Computes the chi-squared goodness-of-fit statistic testing
#' whether the group counts are uniformly distributed.
#'
#' @param individuals A data frame with at least a `group` column.
#' @param n_grp Number of groups.  Defaults to [get_n_groups()].
#'
#' @return A named list with components:
#'   \describe{
#'     \item{statistic}{The chi-squared test statistic.}
#'     \item{p.value}{The p-value from the chi-squared test.}
#'   }
#'
#' @examples
#' \dontrun{
#' df <- data.frame(id = 1:100,
#'                  group = sample(LETTERS[1:5], 100, replace = TRUE))
#' set_n_groups(5)
#' calculate_chi_squared(df)
#' }
#'
#' @importFrom stats chisq.test
#' @keywords internal
calculate_chi_squared <- function(individuals, n_grp = NULL, group_levels = NULL) {
  if (is.null(n_grp)) n_grp <- get_n_groups()

  # Determine the group levels to use
  if (is.null(group_levels)) {
    if (n_grp <= 26) {
      group_levels <- LETTERS[1:n_grp]
    } else {
      group_levels <- sort(unique(individuals$group))
    }
  }

  obs <- as.numeric(table(factor(individuals$group,
                                 levels = group_levels)))

  # Edge case: all counts are zero (empty group in this interval)
  if (sum(obs) == 0) {
    return(list(statistic = NA_real_, p.value = NA_real_))
  }

  # suppressWarnings: chisq.test warns when expected counts
  # are small (< 5), which can happen late in a simulation
  # when many individuals have died.
  chi_res <- suppressWarnings(
    chisq.test(obs, p = rep(1 / n_grp, n_grp))
  )

  list(statistic = as.numeric(chi_res$statistic),
       p.value   = chi_res$p.value)
}
