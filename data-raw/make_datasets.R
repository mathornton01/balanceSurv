# ============================================================
# make_datasets.R -- Generate example datasets for balanceSurv
# ============================================================
# Run this script to regenerate the .rda files in data/.
# From the package root:
#   source("data-raw/make_datasets.R")
# ============================================================

# We need the internal functions
devtools::load_all(".")

set.seed(2024)

# ============================================================
# 1. hospital_infections
# ============================================================
# Simulated data modelled after hospital-acquired infection
# surveillance.  8 hospitals, 500 patients, tracked over 12
# months.  Treatment (antibiotic protocol) is distributed
# unevenly across hospitals.  The question: does imbalance
# in protocol adoption across hospitals predict infection
# rates?

n_patients <- 500
n_hospitals <- 8
hospitals <- paste0("H", sprintf("%02d", 1:n_hospitals))

# Assign patients to hospitals (uneven sizes)
hosp_probs <- c(0.20, 0.15, 0.15, 0.12, 0.10, 0.10, 0.10, 0.08)
patient_hospital <- sample(hospitals, n_patients, replace = TRUE,
                           prob = hosp_probs)

# Assign treatment protocol (A or B) -- deliberately imbalanced
# Some hospitals lean heavily toward protocol A
hosp_pA <- setNames(c(0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2),
                    hospitals)
patient_protocol <- vapply(patient_hospital, function(h) {
  sample(c("A", "B"), 1, prob = c(hosp_pA[h], 1 - hosp_pA[h]))
}, character(1))

# Generate follow-up time and infection events
# Higher imbalance in a hospital -> slightly higher infection rate
base_rate <- 0.15
patient_data <- data.frame(
  patient_id = seq_len(n_patients),
  hospital   = patient_hospital,
  protocol   = patient_protocol,
  age        = round(rnorm(n_patients, 62, 15)),
  stringsAsFactors = FALSE
)

# Per-hospital imbalance affects infection probability
hosp_balance <- tapply(patient_data$protocol, patient_data$hospital,
                       function(x) {
                         pa <- mean(x == "A")
                         1 - abs(pa - 0.5) * 2  # 1 = balanced, 0 = all one protocol
                       })

patient_data$follow_up_months <- pmin(
  round(rexp(n_patients, rate = 0.08)) + 1, 12)

# Infection probability depends on hospital's balance
patient_data$infection <- vapply(seq_len(n_patients), function(i) {
  h <- patient_data$hospital[i]
  bal <- hosp_balance[h]
  # Lower balance -> higher infection risk
  p_infect <- base_rate + 0.10 * (1 - bal)
  as.integer(runif(1) < p_infect)
}, integer(1))

hospital_infections <- patient_data
usethis::use_data(hospital_infections, overwrite = TRUE)


# ============================================================
# 2. clinical_trial
# ============================================================
# Multi-site clinical trial for a new drug.  15 sites, 800
# patients, followed for up to 24 months.  The "trait" is
# the treatment arm (drug vs placebo), and balance refers to
# how evenly treatment arms are represented at each site.

n_patients <- 800
n_sites <- 15
sites <- paste0("Site_", sprintf("%02d", 1:n_sites))

# Unequal site sizes
site_sizes <- rmultinom(1, n_patients, prob = rep(1, n_sites))[, 1]
patient_site <- rep(sites, times = site_sizes)

# Randomisation was 1:1 overall but not stratified by site,
# so some sites ended up imbalanced
patient_arm <- sample(c("Drug", "Placebo"), n_patients, replace = TRUE)

# Time-to-event: drug patients have lower hazard
hazard_drug    <- 0.03
hazard_placebo <- 0.05

event_time <- vapply(seq_len(n_patients), function(i) {
  h <- if (patient_arm[i] == "Drug") hazard_drug else hazard_placebo
  min(round(rexp(1, rate = h)), 24)
}, numeric(1))

# Censoring: some patients drop out
censor_time <- pmin(round(rexp(n_patients, rate = 0.02)), 24)
observed_time <- pmin(event_time, censor_time)
event_occurred <- as.integer(event_time <= censor_time)

clinical_trial <- data.frame(
  subject_id    = seq_len(n_patients),
  site          = patient_site,
  treatment_arm = patient_arm,
  age           = round(rnorm(n_patients, 55, 12)),
  sex           = sample(c("M", "F"), n_patients, replace = TRUE),
  time_months   = observed_time,
  event         = event_occurred,
  stringsAsFactors = FALSE
)

usethis::use_data(clinical_trial, overwrite = TRUE)


# ============================================================
# 3. military_units
# ============================================================
# Simulated military unit readiness data.  20 units tracked
# weekly over 52 weeks.  Personnel have different MOS
# (Military Occupational Specialty) categories, and unit
# "survival" is operational readiness (not going non-mission-
# capable).  The trait balance is how evenly MOS categories
# are distributed within each unit.

n_personnel <- 2000
n_units <- 20
n_mos <- 6  # MOS categories
units <- paste0("Unit_", sprintf("%02d", 1:n_units))

# Assign personnel to units
unit_sizes <- rmultinom(1, n_personnel, prob = rep(1, n_units))[, 1]
person_unit <- rep(units, times = unit_sizes)

# MOS assignment - some units have better MOS balance than others
mos_categories <- paste0("MOS_", LETTERS[1:n_mos])
person_mos <- character(n_personnel)
idx <- 1
for (u in seq_along(units)) {
  n_u <- unit_sizes[u]
  # Skew factor: some units get unbalanced MOS distribution
  skew <- runif(n_mos)^(1 + u/5)  # later units more skewed
  probs <- skew / sum(skew)
  person_mos[idx:(idx + n_u - 1)] <- sample(mos_categories, n_u,
                                             replace = TRUE, prob = probs)
  idx <- idx + n_u
}

# Weekly readiness: each week, some personnel become non-available
# Units with balanced MOS mix are more resilient
weeks_active <- vapply(seq_len(n_personnel), function(i) {
  u_idx <- match(person_unit[i], units)
  # Compute unit's MOS balance
  u_mask <- person_unit == units[u_idx]
  u_mos <- person_mos[u_mask]
  mos_counts <- table(factor(u_mos, levels = mos_categories))
  bal <- 1 - sum(abs(mos_counts - sum(mos_counts)/n_mos)) /
    (2 * sum(mos_counts))
  # Higher balance -> personnel stay active longer
  rate <- 0.02 - 0.008 * bal
  min(round(rexp(1, rate = max(rate, 0.005))), 52)
}, numeric(1))

non_available <- as.integer(weeks_active < 52)

military_units <- data.frame(
  person_id   = seq_len(n_personnel),
  unit        = person_unit,
  mos         = person_mos,
  rank_grade  = sample(paste0("E", 1:9), n_personnel, replace = TRUE,
                       prob = c(0.05, 0.10, 0.20, 0.20, 0.15,
                                0.12, 0.08, 0.06, 0.04)),
  weeks_active = weeks_active,
  went_non_available = non_available,
  stringsAsFactors = FALSE
)

usethis::use_data(military_units, overwrite = TRUE)


# ============================================================
# 4. school_retention
# ============================================================
# Student retention across 12 schools over 4 semesters.
# The "trait" is academic track (STEM, Humanities, Business,
# Arts).  Schools with more balanced track enrollment may
# have better retention (students don't feel isolated in
# their major).

n_students <- 1500
n_schools <- 12
tracks <- c("STEM", "Humanities", "Business", "Arts")
schools <- paste0("School_", LETTERS[1:n_schools])

school_sizes <- rmultinom(1, n_students, prob = rep(1, n_schools))[, 1]
student_school <- rep(schools, times = school_sizes)

# Track assignment varies by school
student_track <- character(n_students)
idx <- 1
for (s in seq_along(schools)) {
  n_s <- school_sizes[s]
  # Each school has different track proportions
  probs <- runif(4)^(1 + s/4)
  probs <- probs / sum(probs)
  student_track[idx:(idx + n_s - 1)] <- sample(tracks, n_s,
                                                replace = TRUE, prob = probs)
  idx <- idx + n_s
}

# Retention: semesters completed (1-4)
# Schools with balanced tracks have better retention
semesters_completed <- vapply(seq_len(n_students), function(i) {
  s_idx <- match(student_school[i], schools)
  s_mask <- student_school == schools[s_idx]
  s_tracks <- student_track[s_mask]
  tr_counts <- table(factor(s_tracks, levels = tracks))
  bal <- 1 - sum(abs(tr_counts - sum(tr_counts)/4)) / (2 * sum(tr_counts))
  # Higher balance -> more semesters
  p_continue <- 0.70 + 0.20 * bal  # per-semester retention prob
  sem <- 1L
  for (t in 2:4) {
    if (runif(1) < p_continue) sem <- sem + 1L else break
  }
  sem
}, integer(1))

dropped_out <- as.integer(semesters_completed < 4)

school_retention <- data.frame(
  student_id = seq_len(n_students),
  school     = student_school,
  track      = student_track,
  gpa        = round(rnorm(n_students, 3.0, 0.5), 2),
  semesters  = semesters_completed,
  dropped_out = dropped_out,
  stringsAsFactors = FALSE
)

usethis::use_data(school_retention, overwrite = TRUE)


# ============================================================
# 5. sim_null — Pre-generated simulation with NO effect
# ============================================================
set_n_groups(5)
set.seed(42)
sim_null <- collect_simulation_data(
  n_sims = 20, n_individuals = 2000,
  n_timepoints = 60, effect_size = 0,
  base_survival = 0.99, verbose = FALSE
)
usethis::use_data(sim_null, overwrite = TRUE)


# ============================================================
# 6. sim_effect — Pre-generated simulation WITH effect
# ============================================================
set_n_groups(5)
set.seed(42)
sim_effect <- collect_simulation_data(
  n_sims = 20, n_individuals = 2000,
  n_timepoints = 60, effect_size = 0.15,
  base_survival = 0.99, verbose = FALSE
)
usethis::use_data(sim_effect, overwrite = TRUE)

cat("All datasets created successfully.\n")
