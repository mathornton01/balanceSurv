# Tests for utils.R (internal n_groups management)

test_that("get/set_n_groups works correctly", {
  old <- balanceSurv:::set_n_groups(7)
  expect_equal(balanceSurv:::get_n_groups(), 7L)

  balanceSurv:::set_n_groups(3)
  expect_equal(balanceSurv:::get_n_groups(), 3L)

  # Restore
  balanceSurv:::set_n_groups(old)
})

test_that("set_n_groups rejects invalid values", {
  expect_error(balanceSurv:::set_n_groups(1))
  expect_error(balanceSurv:::set_n_groups(0))
  expect_error(balanceSurv:::set_n_groups(-5))
  expect_error(balanceSurv:::set_n_groups(NA))
  expect_error(balanceSurv:::set_n_groups(c(3, 4)))
})

test_that("set_n_groups returns old value invisibly", {
  balanceSurv:::set_n_groups(5)
  old <- balanceSurv:::set_n_groups(10)
  expect_equal(old, 5L)
  balanceSurv:::set_n_groups(5)
})
