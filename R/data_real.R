# ============================================================
# data_real.R -- Documentation for Real Biomedical Datasets
# ============================================================

# ---- CGD ----

#' Chronic Granulomatous Disease Trial (Raw)
#'
#' Real data from the CGD clinical trial (Fleming & Harrington, 1991).
#' 128 patients across 13 hospital centres, randomised to
#' gamma interferon (rIFN-g) or placebo.  Outcome: serious
#' infection.  Randomisation was NOT stratified by centre,
#' creating natural treatment imbalance across sites.
#'
#' @format A data frame with 128 rows and 8 columns:
#' \describe{
#'   \item{patient_id}{Integer, unique patient identifier.}
#'   \item{center}{Character, hospital centre name.}
#'   \item{treatment}{Character, "rIFN-g" or "placebo".}
#'   \item{age}{Numeric, age in years.}
#'   \item{sex}{Character, "M" or "F".}
#'   \item{inherit}{Character, inheritance pattern (autosomal
#'     recessive or X-linked).}
#'   \item{time_days}{Integer, follow-up time in days.}
#'   \item{infection}{Integer, 1 = serious infection, 0 = none.}
#' }
#'
#' @source Fleming, T.R. and Harrington, D.P. (1991)
#'   *Counting Processes and Survival Analysis*, Wiley.
#'   Original data from the `survival` package (`cgd`).
#'
#' @examples
#' data(cgd_raw)
#' table(cgd_raw$center, cgd_raw$treatment)
"cgd_raw"


#' Chronic Granulomatous Disease Trial (Prepared)
#'
#' The [cgd_raw] dataset pre-processed by [bs_prepare()]
#' with 30-day time intervals.  Ready for immediate analysis.
#'
#' @format A data frame with one row per (centre x time
#'   period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [cgd_raw].
#'
#' @examples
#' data(cgd_prepared)
#' res <- analyze_chi_squared(cgd_prepared, verbose = FALSE)
#' res$table
"cgd_prepared"


# ---- COLON ----

#' Colon Cancer Chemotherapy Trial (Raw)
#'
#' Real data from Moertel et al. (1990).  929 Stage B/C colon
#' cancer patients randomised to Observation, Levamisole, or
#' Levamisole + 5-FU.  Disease extent is the grouping variable;
#' balance of treatment arms across extent categories may
#' predict survival.
#'
#' @format A data frame with columns:
#' \describe{
#'   \item{patient_id}{Integer, unique patient identifier.}
#'   \item{treatment}{Character, treatment arm ("Obs", "Lev",
#'     "Lev+5FU").}
#'   \item{extent}{Character, local spread ("Submucosa",
#'     "Muscle", "Serosa", "Contiguous").}
#'   \item{age}{Integer, age in years.}
#'   \item{sex}{Character, "M" or "F".}
#'   \item{nodes}{Integer, number of positive lymph nodes.}
#'   \item{time_days}{Integer, survival time in days.}
#'   \item{died}{Integer, 1 = died, 0 = censored.}
#' }
#'
#' @source Moertel, C.G. et al. (1990) Levamisole and
#'   fluorouracil for adjuvant therapy of resected colon
#'   carcinoma. *New England J Medicine* 322:352-358.
#'   Original data from the `survival` package (`colon`).
#'
#' @examples
#' data(colon_raw)
#' table(colon_raw$extent, colon_raw$treatment)
"colon_raw"


#' Colon Cancer Chemotherapy Trial (Prepared)
#'
#' The [colon_raw] dataset pre-processed by [bs_prepare()]
#' with 6-month time intervals.
#'
#' @format A data frame with one row per (extent category x
#'   time period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [colon_raw].
#'
#' @examples
#' data(colon_prepared)
#' res <- analyze_chi_squared(colon_prepared, verbose = FALSE)
#' res$table
"colon_prepared"
