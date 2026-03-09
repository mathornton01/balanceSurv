# ============================================================
# data.R -- Dataset Documentation
# ============================================================

#' Hospital-Acquired Infection Surveillance Data
#'
#' Simulated data modelling hospital-acquired infection
#' surveillance across 8 hospitals with 500 patients.
#' Treatment protocol (A or B) is distributed unevenly across
#' hospitals.  The research question: does protocol imbalance
#' predict infection rates?
#'
#' @format A data frame with 500 rows and 6 columns:
#' \describe{
#'   \item{patient_id}{Integer, unique patient identifier.}
#'   \item{hospital}{Character, hospital code (H01--H08).}
#'   \item{protocol}{Character, antibiotic protocol ("A" or "B").}
#'   \item{age}{Integer, patient age in years.}
#'   \item{follow_up_months}{Integer, months of follow-up (1--12).}
#'   \item{infection}{Integer, 1 = infection occurred, 0 = no infection.}
#' }
#'
#' @details
#' Hospitals differ in how balanced their protocol adoption is.
#' Hospital H01 uses protocol A 80\% of the time, while H08
#' uses it only 20\%.  A moderate effect links imbalance to
#' higher infection rates.
#'
#' **To use with balanceSurv:**
#' \preformatted{
#' prepared <- bs_prepare(hospital_infections,
#'   id_col = "patient_id", group_col = "hospital",
#'   time_col = "follow_up_months", event_col = "infection")
#' }
#'
#' @source Simulated for illustration.  See `data-raw/make_datasets.R`.
#' @examples
#' data(hospital_infections)
#' table(hospital_infections$hospital, hospital_infections$protocol)
"hospital_infections"


#' Multi-Site Clinical Trial Data
#'
#' Simulated clinical trial with 800 patients across 15 sites,
#' randomised 1:1 to Drug vs Placebo but NOT stratified by
#' site.  Some sites ended up with imbalanced arms.
#'
#' @format A data frame with 800 rows and 7 columns:
#' \describe{
#'   \item{subject_id}{Integer, unique subject identifier.}
#'   \item{site}{Character, trial site (Site_01--Site_15).}
#'   \item{treatment_arm}{Character, "Drug" or "Placebo".}
#'   \item{age}{Integer, patient age.}
#'   \item{sex}{Character, "M" or "F".}
#'   \item{time_months}{Integer, observed follow-up time (months).}
#'   \item{event}{Integer, 1 = event occurred, 0 = censored.}
#' }
#'
#' @details
#' Drug patients have a lower hazard rate (0.03) than placebo
#' (0.05).  The question: does the balance of drug-vs-placebo
#' across sites predict site-level event rates?
#'
#' **To use with balanceSurv:**
#' \preformatted{
#' prepared <- bs_prepare(clinical_trial,
#'   id_col = "subject_id", group_col = "site",
#'   time_col = "time_months", event_col = "event")
#' }
#'
#' @source Simulated for illustration.
#' @examples
#' data(clinical_trial)
#' table(clinical_trial$site, clinical_trial$treatment_arm)
"clinical_trial"


#' Military Unit Readiness Data
#'
#' Simulated data for 2000 personnel across 20 military units.
#' Each person has a Military Occupational Specialty (MOS).
#' Units with more balanced MOS distributions are hypothesised
#' to have better personnel retention (operational readiness).
#'
#' @format A data frame with 2000 rows and 6 columns:
#' \describe{
#'   \item{person_id}{Integer, unique identifier.}
#'   \item{unit}{Character, unit designation (Unit_01--Unit_20).}
#'   \item{mos}{Character, MOS category (MOS_A through MOS_F).}
#'   \item{rank_grade}{Character, enlisted grade (E1--E9).}
#'   \item{weeks_active}{Integer, weeks of active service (1--52).}
#'   \item{went_non_available}{Integer, 1 = went non-available, 0 = remained.}
#' }
#'
#' @details
#' Units have varying MOS balance.  A moderate effect links
#' MOS imbalance to higher personnel loss rates.
#'
#' **To use with balanceSurv:**
#' \preformatted{
#' prepared <- bs_prepare(military_units,
#'   id_col = "person_id", group_col = "unit",
#'   time_col = "weeks_active", event_col = "went_non_available",
#'   n_groups = 20)
#' }
#'
#' @source Simulated for illustration.
#' @examples
#' data(military_units)
#' table(military_units$unit)[1:5]
"military_units"


#' School Student Retention Data
#'
#' Simulated retention data for 1500 students across 12
#' schools.  Students are enrolled in one of four academic
#' tracks (STEM, Humanities, Business, Arts).  Schools with
#' more balanced track enrollment are hypothesised to have
#' better retention.
#'
#' @format A data frame with 1500 rows and 6 columns:
#' \describe{
#'   \item{student_id}{Integer, unique student identifier.}
#'   \item{school}{Character, school name (School_A--School_L).}
#'   \item{track}{Character, academic track.}
#'   \item{gpa}{Numeric, grade point average.}
#'   \item{semesters}{Integer, semesters completed (1--4).}
#'   \item{dropped_out}{Integer, 1 = dropped out before completing
#'     all 4 semesters, 0 = completed.}
#' }
#'
#' @details
#' Schools with skewed track distributions (e.g., 80\% STEM,
#' 5\% Arts) have higher dropout rates.  This is a moderate
#' effect designed to be detectable with the balanceSurv
#' methods.
#'
#' **To use with balanceSurv:**
#' \preformatted{
#' prepared <- bs_prepare(school_retention,
#'   id_col = "student_id", group_col = "school",
#'   time_col = "semesters", event_col = "dropped_out",
#'   n_groups = 12)
#' }
#'
#' @source Simulated for illustration.
#' @examples
#' data(school_retention)
#' table(school_retention$school, school_retention$track)[1:4, ]
"school_retention"


#' Pre-Generated Simulation Data (Null: No Effect)
#'
#' Output of `collect_simulation_data()` with `effect_size = 0`.
#' Twenty simulations, 2000 individuals, 5 groups, 60 timepoints.
#' Balance has NO effect on survival in this dataset -- it serves
#' as a negative control.
#'
#' @format A data frame with 1200 rows and 11 columns (see
#'   [collect_simulation_data()] for column descriptions).
#'
#' @details
#' Use this to verify that the analysis functions correctly
#' return non-significant results when there is no underlying
#' effect.  Compare with [sim_effect].
#'
#' @source Generated with `set.seed(42); collect_simulation_data(n_sims = 20, n_individuals = 2000, n_timepoints = 60, effect_size = 0)`.
#' @examples
#' data(sim_null)
#' res <- analyze_chi_squared(sim_null, verbose = FALSE)
#' res$table
"sim_null"


#' Pre-Generated Simulation Data (With Effect)
#'
#' Output of `collect_simulation_data()` with `effect_size = 0.15`.
#' Twenty simulations, 2000 individuals, 5 groups, 60 timepoints.
#' Balance has a MODERATE effect on survival.
#'
#' @format A data frame with 1200 rows and 11 columns (see
#'   [collect_simulation_data()] for column descriptions).
#'
#' @details
#' Use this to see how the analysis functions detect a real
#' balance-survival link.  Compare with [sim_null] (no effect).
#'
#' @source Generated with `set.seed(42); collect_simulation_data(n_sims = 20, n_individuals = 2000, n_timepoints = 60, effect_size = 0.15)`.
#' @examples
#' data(sim_effect)
#' res <- analyze_chi_squared(sim_effect, verbose = FALSE)
#' res$table
"sim_effect"
