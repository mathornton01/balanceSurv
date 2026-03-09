# ============================================================
# make_real_datasets.R -- Prepare real biomedical datasets
# ============================================================
# These are REAL datasets from published clinical studies,
# sourced from the survival package (ships with R).
# We include both the raw data and a pre-prepared version
# so users can see the full pipeline.
#
# Run from the package root:
#   source("data-raw/make_real_datasets.R")
# ============================================================

library(survival)
devtools::load_all(".")

# ============================================================
# 1. cgd_raw / cgd_prepared
# ============================================================
# Chronic Granulomatous Disease (CGD) clinical trial.
# Fleming & Harrington (1991), "Counting Processes and
# Survival Analysis", Wiley.
#
# 128 patients across 13 hospital centres, randomised to
# gamma interferon (rIFN-g) or placebo.  Outcome: serious
# infection.  The balance question: does the evenness of
# treatment allocation across centres predict infection rates?
#
# This is the gold-standard example for balanceSurv because
# the randomisation was NOT stratified by centre, creating
# natural imbalance.

data(cgd)

# Keep one row per patient (first event or censoring)
cgd_dedup <- cgd[!duplicated(cgd$id), ]

cgd_raw <- data.frame(
  patient_id  = cgd_dedup$id,
  center      = as.character(cgd_dedup$center),
  treatment   = as.character(cgd_dedup$treat),
  age         = cgd_dedup$age,
  sex         = ifelse(cgd_dedup$sex == "male", "M", "F"),
  inherit     = as.character(cgd_dedup$inherit),
  time_days   = cgd_dedup$tstop,
  infection   = cgd_dedup$status,
  stringsAsFactors = FALSE
)

usethis::use_data(cgd_raw, overwrite = TRUE)

# Pre-prepared version
set_n_groups(13)
cgd_prepared <- bs_prepare(
  data        = cgd_raw,
  id_col      = "patient_id",
  group_col   = "center",
  time_col    = "time_days",
  event_col   = "infection",
  n_groups    = 13,
  time_breaks = seq(0, max(cgd_raw$time_days) + 30, by = 30)
)
usethis::use_data(cgd_prepared, overwrite = TRUE)


# ============================================================
# 2. rats_raw / rats_prepared
# ============================================================
# Rat tumor study from Mantel, Bohidar & Ciminera (1977).
# "Mantel-Haenszel analyses of litter-matched time to response
# data", Cancer Research 37:3863-3868.
#
# 150 rats from 50 litters (3 per litter).  Each litter has
# rats assigned to treatment (drug) or control.  Outcome:
# time to tumor onset.  Balance question: do litters with
# more even treatment splits have different tumor onset rates?
#
# This is a classic clustered survival dataset where the
# "litter" is the natural clustering unit.

data(rats)

rats_raw <- data.frame(
  rat_id     = seq_len(nrow(rats)),
  litter     = paste0("L", sprintf("%02d", rats$litter)),
  treatment  = ifelse(rats$rx == 1, "Drug", "Control"),
  time_weeks = rats$time,
  tumor      = rats$status,
  sex        = ifelse(rats$sex == "f", "F", "M"),
  stringsAsFactors = FALSE
)

usethis::use_data(rats_raw, overwrite = TRUE)

n_litters <- length(unique(rats_raw$litter))
set_n_groups(n_litters)
rats_prepared <- bs_prepare(
  data        = rats_raw,
  id_col      = "rat_id",
  group_col   = "litter",
  time_col    = "time_weeks",
  event_col   = "tumor",
  n_groups    = n_litters,
  time_breaks = seq(0, max(rats_raw$time_weeks) + 10, by = 10)
)
usethis::use_data(rats_prepared, overwrite = TRUE)


# ============================================================
# 3. lung_raw / lung_prepared
# ============================================================
# NCCTG Lung Cancer Data.  Loprinzi et al. (1994), "Prospective
# evaluation of prognostic variables from patient-completed
# questionnaires", J Clinical Oncology 12:601-607.
#
# 228 advanced lung cancer patients from multiple institutions.
# Outcome: survival time.  Balance question: does the
# distribution of patient performance status (ECOG score)
# across institutions predict survival rates?

data(lung)

lung_clean <- lung[!is.na(lung$inst) & !is.na(lung$ph.ecog), ]

lung_raw <- data.frame(
  patient_id  = seq_len(nrow(lung_clean)),
  institution = paste0("Inst_", sprintf("%02d", lung_clean$inst)),
  age         = lung_clean$age,
  sex         = ifelse(lung_clean$sex == 1, "M", "F"),
  ecog_score  = lung_clean$ph.ecog,
  time_days   = lung_clean$time,
  died        = as.integer(lung_clean$status == 2),
  stringsAsFactors = FALSE
)

usethis::use_data(lung_raw, overwrite = TRUE)

n_inst <- length(unique(lung_raw$institution))
set_n_groups(n_inst)
lung_prepared <- bs_prepare(
  data        = lung_raw,
  id_col      = "patient_id",
  group_col   = "institution",
  time_col    = "time_days",
  event_col   = "died",
  n_groups    = n_inst,
  time_breaks = seq(0, max(lung_raw$time_days) + 60, by = 60)
)
usethis::use_data(lung_prepared, overwrite = TRUE)


# ============================================================
# 4. pbc_raw / pbc_prepared
# ============================================================
# Mayo Clinic Primary Biliary Cholangitis (PBC) data.
# Dickson et al. (1989), "Prognosis in primary biliary
# cirrhosis: Model for decision making", Hepatology 10:1-7.
#
# 312 PBC patients in a randomised trial of D-penicillamine
# vs placebo at the Mayo Clinic.  We use "edema status" as
# the trait whose balance we measure across age groups.
# Balance question: does the distribution of edema severity
# across age cohorts predict survival?

data(pbc)

# Keep only the 312 randomised patients
pbc_rand <- pbc[!is.na(pbc$trt), ]

# Create age groups as clusters
pbc_rand$age_group <- cut(pbc_rand$age,
                          breaks = c(25, 40, 50, 60, 80),
                          labels = c("26-40", "41-50", "51-60", "61-80"))

pbc_raw <- data.frame(
  patient_id  = pbc_rand$id,
  age_group   = as.character(pbc_rand$age_group),
  treatment   = ifelse(pbc_rand$trt == 1, "D-penicillamine", "Placebo"),
  sex         = ifelse(pbc_rand$sex == "f", "F", "M"),
  edema       = ifelse(pbc_rand$edema == 0, "None",
                       ifelse(pbc_rand$edema == 0.5, "Untreated/Resolved",
                              "Persistent")),
  bilirubin   = pbc_rand$bili,
  albumin     = pbc_rand$albumin,
  time_days   = pbc_rand$time,
  died        = as.integer(pbc_rand$status == 2),
  stringsAsFactors = FALSE
)
pbc_raw <- pbc_raw[!is.na(pbc_raw$age_group), ]

usethis::use_data(pbc_raw, overwrite = TRUE)

n_age_grp <- length(unique(pbc_raw$age_group))
set_n_groups(n_age_grp)
pbc_prepared <- bs_prepare(
  data        = pbc_raw,
  id_col      = "patient_id",
  group_col   = "age_group",
  time_col    = "time_days",
  event_col   = "died",
  n_groups    = n_age_grp,
  time_breaks = seq(0, max(pbc_raw$time_days) + 365, by = 365)
)
usethis::use_data(pbc_prepared, overwrite = TRUE)


# ============================================================
# 5. colon_raw / colon_prepared
# ============================================================
# Chemotherapy for Stage B/C Colon Cancer.
# Moertel et al. (1990), "Levamisole and fluorouracil for
# adjuvant therapy of resected colon carcinoma",
# New England J Medicine 322:352-358.
#
# 929 patients randomised to Observation, Levamisole, or
# Levamisole + 5-FU.  We use "extent of local spread" as
# the grouping trait.  Balance question: does the evenness
# of treatment arms across disease extent categories predict
# survival?

data(colon)

# Keep only death-endpoint rows (not recurrence)
colon_death <- colon[colon$etype == 2, ]

colon_raw <- data.frame(
  patient_id  = colon_death$id,
  treatment   = as.character(colon_death$rx),
  extent      = factor(colon_death$extent,
                       levels = 1:4,
                       labels = c("Submucosa", "Muscle", "Serosa",
                                  "Contiguous")),
  age         = colon_death$age,
  sex         = ifelse(colon_death$sex == 1, "M", "F"),
  nodes       = colon_death$nodes,
  time_days   = colon_death$time,
  died        = colon_death$status,
  stringsAsFactors = FALSE
)
colon_raw$extent <- as.character(colon_raw$extent)

usethis::use_data(colon_raw, overwrite = TRUE)

n_ext <- length(unique(colon_raw$extent))
set_n_groups(n_ext)
colon_prepared <- bs_prepare(
  data        = colon_raw,
  id_col      = "patient_id",
  group_col   = "extent",
  time_col    = "time_days",
  event_col   = "died",
  n_groups    = n_ext,
  time_breaks = seq(0, max(colon_raw$time_days) + 180, by = 180)
)
usethis::use_data(colon_prepared, overwrite = TRUE)


cat("\nAll real datasets created successfully.\n")
cat("Raw datasets:     cgd_raw, rats_raw, lung_raw, pbc_raw, colon_raw\n")
cat("Prepared datasets: cgd_prepared, rats_prepared, lung_prepared,",
    "pbc_prepared, colon_prepared\n")
