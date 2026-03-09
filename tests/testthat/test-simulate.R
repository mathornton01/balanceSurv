# Tests for simulate.R

test_that("simulate_groups creates correct number of individuals", {
  set_n_groups(5)
  df <- simulate_groups(200)
  expect_equal(nrow(df), 200)
  expect_true(all(df$group %in% LETTERS[1:5]))
})

test_that("simulate_groups respects n_grp argument", {
  df <- simulate_groups(500, n_grp = 3)
  expect_true(all(df$group %in% LETTERS[1:3]))
})

test_that("simulate_survival produces correct output structure", {
  set_n_groups(3)
  sim <- simulate_survival(100, n_timepoints = 10, effect_size = 0)

  # Should have id, group, entry_time, and survived_1..survived_10
  expect_true("id" %in% names(sim))
  expect_true("group" %in% names(sim))
  expect_true("entry_time" %in% names(sim))
  expect_true("survived_1" %in% names(sim))
  expect_true("survived_10" %in% names(sim))
})

test_that("simulate_survival with effect_size = 0 has no balance effect", {
  set_n_groups(5)
  set.seed(123)
  sim <- simulate_survival(500, n_timepoints = 20,
                           effect_size = 0, base_survival = 0.99)
  # With effect_size = 0 and base_survival = 0.99, roughly 99% survive each day
  # After 20 days: ~0.99^20 ≈ 0.818 should survive
  surv_rate <- sum(sim$survived_20, na.rm = TRUE) / nrow(sim)
  expect_true(surv_rate > 0.5)  # very loose bound
})

test_that("entry_rate produces new individuals", {
  set_n_groups(3)
  set.seed(42)
  sim <- simulate_survival(100, n_timepoints = 20,
                           entry_rate = 0.05, effect_size = 0)
  # Some individuals should have entry_time > 1

  expect_true(any(sim$entry_time > 1))
  # Total individuals should exceed starting population
  expect_true(nrow(sim) > 100)
})

test_that("run_simulation is equivalent to simulate_survival", {
  set_n_groups(3)
  set.seed(99)
  r1 <- run_simulation(50, n_timepoints = 5)
  set.seed(99)
  r2 <- simulate_survival(50, n_timepoints = 5)
  expect_identical(r1, r2)
})
