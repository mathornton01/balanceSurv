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
# 2. colon_raw / colon_prepared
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
cat("Raw datasets:      cgd_raw, colon_raw\n")
cat("Prepared datasets: cgd_prepared, colon_prepared\n")
