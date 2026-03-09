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
#' @format A data frame with one row per (cluster x time
#'   period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [cgd_raw].
#'
#' @examples
#' data(cgd_prepared)
#' res <- analyze_chi_squared(cgd_prepared, verbose = FALSE)
#' res$table
"cgd_prepared"


# ---- RATS ----

#' Rat Tumor Study (Raw)
#'
#' Real data from Mantel, Bohidar & Ciminera (1977).
#' 300 rats from 100 litters, assigned to drug or control.
#' Outcome: time to tumor onset.  The litter is the natural
#' clustering unit, and treatment balance within litters varies.
#'
#' @format A data frame with 300 rows and 6 columns:
#' \describe{
#'   \item{rat_id}{Integer, unique rat identifier.}
#'   \item{litter}{Character, litter ID (L01--L100).}
#'   \item{treatment}{Character, "Drug" or "Control".}
#'   \item{time_weeks}{Integer, time to tumor or censoring (weeks).}
#'   \item{tumor}{Integer, 1 = tumor developed, 0 = censored.}
#'   \item{sex}{Character, "F" or "M".}
#' }
#'
#' @source Mantel, N., Bohidar, N.R. and Ciminera, J.L. (1977)
#'   Mantel-Haenszel analyses of litter-matched time to response
#'   data. *Cancer Research* 37:3863-3868.
#'   Original data from the `survival` package (`rats`).
#'
#' @examples
#' data(rats_raw)
#' table(rats_raw$treatment)
"rats_raw"


#' Rat Tumor Study (Prepared)
#'
#' The [rats_raw] dataset pre-processed by [bs_prepare()]
#' with 10-week time intervals.  Ready for immediate analysis.
#'
#' @format A data frame with one row per (cluster x time
#'   period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [rats_raw].
#'
#' @examples
#' data(rats_prepared)
#' res <- analyze_binomial(rats_prepared, verbose = FALSE)
#' res$table
"rats_prepared"


# ---- LUNG ----

#' NCCTG Lung Cancer Data (Raw)
#'
#' Real data from Loprinzi et al. (1994).  Advanced lung cancer
#' patients from multiple institutions in the North Central
#' Cancer Treatment Group.  Balance question: does the
#' distribution of ECOG performance status across institutions
#' predict survival?
#'
#' @format A data frame with columns:
#' \describe{
#'   \item{patient_id}{Integer, unique patient identifier.}
#'   \item{institution}{Character, institution code.}
#'   \item{age}{Integer, age in years.}
#'   \item{sex}{Character, "M" or "F".}
#'   \item{ecog_score}{Integer, ECOG performance status (0--3).}
#'   \item{time_days}{Integer, survival time in days.}
#'   \item{died}{Integer, 1 = died, 0 = censored.}
#' }
#'
#' @source Loprinzi, C.L. et al. (1994) Prospective evaluation
#'   of prognostic variables from patient-completed
#'   questionnaires. *J Clinical Oncology* 12:601-607.
#'   Original data from the `survival` package (`lung`).
#'
#' @examples
#' data(lung_raw)
#' table(lung_raw$institution)
"lung_raw"


#' NCCTG Lung Cancer Data (Prepared)
#'
#' The [lung_raw] dataset pre-processed by [bs_prepare()]
#' with 60-day time intervals.
#'
#' @format A data frame with one row per (institution x time
#'   period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [lung_raw].
#'
#' @examples
#' data(lung_prepared)
#' res <- analyze_chi_squared(lung_prepared, verbose = FALSE)
#' res$table
"lung_prepared"


# ---- PBC ----

#' Mayo Clinic PBC Trial (Raw)
#'
#' Real data from Dickson et al. (1989).  312 primary biliary
#' cholangitis patients randomised to D-penicillamine or
#' placebo.  Age group is the clustering variable; edema status
#' is the trait whose balance we measure.
#'
#' @format A data frame with columns:
#' \describe{
#'   \item{patient_id}{Integer, unique identifier.}
#'   \item{age_group}{Character, age cohort ("26-40", "41-50",
#'     "51-60", "61-80").}
#'   \item{treatment}{Character, "D-penicillamine" or "Placebo".}
#'   \item{sex}{Character, "M" or "F".}
#'   \item{edema}{Character, edema status ("None",
#'     "Untreated/Resolved", "Persistent").}
#'   \item{bilirubin}{Numeric, serum bilirubin (mg/dL).}
#'   \item{albumin}{Numeric, serum albumin (g/dL).}
#'   \item{time_days}{Integer, follow-up time in days.}
#'   \item{died}{Integer, 1 = died, 0 = censored/transplanted.}
#' }
#'
#' @source Dickson, E.R. et al. (1989) Prognosis in primary
#'   biliary cirrhosis: Model for decision making.
#'   *Hepatology* 10:1-7.
#'   Original data from the `survival` package (`pbc`).
#'
#' @examples
#' data(pbc_raw)
#' table(pbc_raw$age_group, pbc_raw$edema)
"pbc_raw"


#' Mayo Clinic PBC Trial (Prepared)
#'
#' The [pbc_raw] dataset pre-processed by [bs_prepare()]
#' with 1-year time intervals.
#'
#' @format A data frame with one row per (age group x time
#'   period).  See [bs_prepare()] for column descriptions.
#'
#' @source See [pbc_raw].
#'
#' @examples
#' data(pbc_prepared)
#' res <- analyze_binomial(pbc_prepared, verbose = FALSE)
#' res$table
"pbc_prepared"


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
