# Tests for the public API: bs_colmap, bs_prepare, analyze_*

test_that("bs_colmap creates correct structure", {
  cm <- bs_colmap()
  expect_s3_class(cm, "bs_colmap")
  expect_equal(cm$time, "timepoint")
  expect_equal(cm$group_id, "sim")
})

test_that("bs_colmap accepts custom names", {
  cm <- bs_colmap(time = "month", group_id = "hospital")
  expect_equal(cm$time, "month")
  expect_equal(cm$group_id, "hospital")
})

test_that("analyze_chi_squared returns bs_result with table", {
  # Create synthetic data in the default format
  balanceSurv:::set_n_groups(3)
  set.seed(1)
  dat <- balanceSurv:::collect_simulation_data(
    n_sims = 3, n_individuals = 200,
    n_timepoints = 10, verbose = FALSE)

  res <- analyze_chi_squared(dat, verbose = FALSE)
  expect_s3_class(res, "bs_result")
  expect_true(is.data.frame(res$table))
  expect_true(nrow(res$table) > 0)
  expect_true("statistic" %in% names(res$table))
  expect_true("estimate" %in% names(res$table))
  expect_true("p_value" %in% names(res$table))
})

test_that("analyze_binomial returns bs_result with table", {
  balanceSurv:::set_n_groups(3)
  set.seed(2)
  dat <- balanceSurv:::collect_simulation_data(
    n_sims = 3, n_individuals = 200,
    n_timepoints = 10, verbose = FALSE)

  res <- analyze_binomial(dat, verbose = FALSE)
  expect_s3_class(res, "bs_result")
  expect_true(is.data.frame(res$table))
  expect_true(!is.null(res$risk_diff))
})

test_that("analyze functions work with custom col_map", {
  # Build data with non-default column names
  balanceSurv:::set_n_groups(3)
  set.seed(3)
  dat <- balanceSurv:::collect_simulation_data(
    n_sims = 3, n_individuals = 200,
    n_timepoints = 10, verbose = FALSE)

  # Rename columns
  names(dat)[names(dat) == "timepoint"] <- "day"
  names(dat)[names(dat) == "sim"] <- "run_id"
  names(dat)[names(dat) == "chi_sq_stat"] <- "imbalance"

  cm <- bs_colmap(time = "day", group_id = "run_id", chi_sq = "imbalance")
  res <- analyze_chi_squared(dat, col_map = cm, verbose = FALSE)
  expect_s3_class(res, "bs_result")
  expect_true(nrow(res$table) > 0)
})

test_that("plot.bs_result does not error", {
  balanceSurv:::set_n_groups(3)
  set.seed(4)
  dat <- balanceSurv:::collect_simulation_data(
    n_sims = 3, n_individuals = 200,
    n_timepoints = 10, verbose = FALSE)

  res <- analyze_chi_squared(dat, verbose = FALSE)
  # Should not throw an error (produces base R plot if ggplot2 absent)
  expect_no_error(plot(res))
})
