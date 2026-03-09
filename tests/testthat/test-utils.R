# Tests for utils.R (n_groups management)

test_that("get/set_n_groups works correctly", {
  old <- set_n_groups(7)
  expect_equal(get_n_groups(), 7L)

  set_n_groups(3)
  expect_equal(get_n_groups(), 3L)

  # Restore
  set_n_groups(old)
})

test_that("set_n_groups rejects invalid values", {
  expect_error(set_n_groups(1))    # < 2
  expect_error(set_n_groups(0))
  expect_error(set_n_groups(-5))
  expect_error(set_n_groups(NA))
  expect_error(set_n_groups(c(3, 4)))  # length > 1
})

test_that("set_n_groups returns old value invisibly", {
  set_n_groups(5)
  old <- set_n_groups(10)
  expect_equal(old, 5L)
  set_n_groups(5)  # restore
})
