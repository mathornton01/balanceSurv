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

#' Calculate Group Balance (Normalised Absolute Deviation)
#'
#' Computes a balance metric in \[0, 1\] that measures how uniformly
#' individuals are distributed across groups.  Higher values indicate
#' more even distribution.
#'
#' The formula is:
#' \deqn{B = 1 - \frac{\sum_{k=1}^{K} |O_k - E_k|}{2N}}
#' where \eqn{O_k} is the observed count in group \eqn{k},
#' \eqn{E_k = N/K} is the expected count under uniformity,
#' and \eqn{N} is the total number of individuals.
#'
#' The denominator \eqn{2N} is the maximum possible value of
#' \eqn{\sum |O_k - E_k|} (when all individuals occupy one group),
#' so the metric is always normalised to \[0, 1\].  This is
#' equivalent to the complement of the index of qualitative variation
#' (Wilcox, 1973) and is related to the \eqn{L^1} norm departure
#' from the uniform distribution.
#'
#' @param individuals A data frame with at least a `group` column.
#'   Each row represents one individual.
#' @param n_grp Number of groups.  If `NULL` (the default), uses
#'   the package-level value from [get_n_groups()].
#' @param group_levels Character vector of valid group labels, or
#'   NULL to infer from the data.
#'
#' @return A single numeric value in \[0, 1\].
#'   1 = perfectly balanced, 0 = maximally imbalanced.
#'
#' @references
#' Wilcox, A.R. (1973). Indices of qualitative variation and
#' political measurement. *Western Political Quarterly*, 26(2),
#' 325--343.
#'
#' Pielou, E.C. (1966). The measurement of diversity in different
#' types of biological collections. *Journal of Theoretical Biology*,
#' 13, 131--144.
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
#' Computes the Pearson chi-squared goodness-of-fit statistic
#' (Pearson, 1900) testing whether group counts follow a uniform
#' distribution:
#' \deqn{\chi^2 = \sum_{k=1}^{K} \frac{(O_k - E_k)^2}{E_k}}
#'
#' Under the null hypothesis of uniform allocation,
#' \eqn{\chi^2 \sim \chi^2_{K-1}}.  Higher values indicate
#' greater departure from balance.  Unlike the normalised balance
#' metric (see [calculate_balance()]), the chi-squared statistic
#' is unbounded above and depends on sample size.
#'
#' @param individuals A data frame with at least a `group` column.
#' @param n_grp Number of groups.  Defaults to [get_n_groups()].
#' @param group_levels Character vector of valid group labels, or
#'   NULL to infer from the data.
#'
#' @return A named list with components:
#'   \describe{
#'     \item{statistic}{The chi-squared test statistic.}
#'     \item{p.value}{The p-value from the chi-squared test
#'       with \eqn{K - 1} degrees of freedom.}
#'   }
#'
#' @references
#' Pearson, K. (1900). On the criterion that a given system of
#' deviations from the probable in the case of a correlated system
#' of variables is such that it can be reasonably supposed to have
#' arisen from random sampling. *Philosophical Magazine*, 50(302),
#' 157--175.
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
