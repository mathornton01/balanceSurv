# Tests for balance_metrics.R (internal functions)

test_that("calculate_balance returns 1 for perfectly balanced groups", {
  df <- data.frame(id = 1:50, group = rep(LETTERS[1:5], each = 10))
  balanceSurv:::set_n_groups(5)
  expect_equal(balanceSurv:::calculate_balance(df), 1)
})

test_that("calculate_balance returns low value for highly imbalanced groups", {
  df <- data.frame(
    id    = 1:100,
    group = c(rep("A", 96), rep("B", 1), rep("C", 1),
              rep("D", 1), rep("E", 1))
  )
  balanceSurv:::set_n_groups(5)
  bal <- balanceSurv:::calculate_balance(df)
  expect_true(bal < 0.5)
})

test_that("calculate_balance respects n_grp argument", {
  df <- data.frame(id = 1:30, group = rep(LETTERS[1:3], each = 10))
  expect_equal(balanceSurv:::calculate_balance(df, n_grp = 3), 1)
  expect_true(balanceSurv:::calculate_balance(df, n_grp = 5) < 1)
})

test_that("calculate_balance returns NA for empty data", {
  df <- data.frame(id = integer(0), group = character(0))
  balanceSurv:::set_n_groups(5)
  expect_true(is.na(balanceSurv:::calculate_balance(df)))
})

test_that("calculate_chi_squared returns expected structure", {
  df <- data.frame(
    id    = 1:100,
    group = sample(LETTERS[1:5], 100, replace = TRUE)
  )
  balanceSurv:::set_n_groups(5)
  result <- balanceSurv:::calculate_chi_squared(df)
  expect_true(is.list(result))
  expect_true("statistic" %in% names(result))
  expect_true("p.value" %in% names(result))
  expect_true(result$statistic >= 0)
})
