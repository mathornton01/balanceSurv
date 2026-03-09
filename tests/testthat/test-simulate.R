# Tests for simulate.R (internal functions)

test_that("simulate_groups creates correct number of individuals", {
  balanceSurv:::set_n_groups(5)
  df <- balanceSurv:::simulate_groups(200)
  expect_equal(nrow(df), 200)
  expect_true(all(df$group %in% LETTERS[1:5]))
})

test_that("simulate_survival produces correct output structure", {
  balanceSurv:::set_n_groups(3)
  sim <- balanceSurv:::simulate_survival(100, n_timepoints = 10,
                                         effect_size = 0)
  expect_true("id" %in% names(sim))
  expect_true("group" %in% names(sim))
  expect_true("entry_time" %in% names(sim))
  expect_true("survived_1" %in% names(sim))
  expect_true("survived_10" %in% names(sim))
})

test_that("entry_rate produces new individuals", {
  balanceSurv:::set_n_groups(3)
  set.seed(42)
  sim <- balanceSurv:::simulate_survival(100, n_timepoints = 20,
                                         entry_rate = 0.05, effect_size = 0)
  expect_true(any(sim$entry_time > 1))
  expect_true(nrow(sim) > 100)
})
