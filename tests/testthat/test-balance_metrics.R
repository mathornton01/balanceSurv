# Tests for balance_metrics.R

test_that("calculate_balance returns 1 for perfectly balanced groups", {
  # 5 groups, 10 each = perfectly balanced
  df <- data.frame(
    id    = 1:50,
    group = rep(LETTERS[1:5], each = 10)
  )
  set_n_groups(5)
  expect_equal(calculate_balance(df), 1)
})

test_that("calculate_balance returns low value for highly imbalanced groups", {
  # Almost everyone in group A
  df <- data.frame(
    id    = 1:100,
    group = c(rep("A", 96), rep("B", 1), rep("C", 1),
              rep("D", 1), rep("E", 1))
  )
  set_n_groups(5)
  bal <- calculate_balance(df)
  expect_true(bal < 0.5)
})

test_that("calculate_balance respects n_grp argument", {
  df <- data.frame(id = 1:30, group = rep(LETTERS[1:3], each = 10))
  # With n_grp = 3, this is perfectly balanced
  expect_equal(calculate_balance(df, n_grp = 3), 1)
  # With n_grp = 5, groups D and E have 0 → imbalanced
  expect_true(calculate_balance(df, n_grp = 5) < 1)
})

test_that("calculate_balance returns NA for empty data", {
  df <- data.frame(id = integer(0), group = character(0))
  set_n_groups(5)
  expect_true(is.na(calculate_balance(df)))
})

test_that("calculate_chi_squared returns expected structure", {
  df <- data.frame(
    id    = 1:100,
    group = sample(LETTERS[1:5], 100, replace = TRUE)
  )
  set_n_groups(5)
  result <- calculate_chi_squared(df)
  expect_true(is.list(result))
  expect_true("statistic" %in% names(result))
  expect_true("p.value" %in% names(result))
  expect_true(result$statistic >= 0)
})
