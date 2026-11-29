test_that("stepSeverity", {
  expect_identical(stepSeverity(c(0.37, 0.92), NA), c(0.37, 0.92))
  expect_equal(stepSeverity(c(0.37, 0.92, 0.024), 0.05), c(0.35, 0.90, 0))
  expect_equal(stepSeverity(c(0.37, 0.98), 0.1), c(0.4, 1))
})
test_that("stepSeverity keeps NA severities NA", {
  expect_identical(stepSeverity(c(NA_real_, 0.37), NA), c(NA_real_, 0.37))
  expect_equal(stepSeverity(c(NA_real_, 0.37), 0.05), c(NA_real_, 0.35))
})
test_that("stepSeverity rejects an invalid step", {
  expect_error(stepSeverity(0.3, 0), "severityStep")
  expect_error(stepSeverity(0.3, -0.05), "severityStep")
  expect_error(stepSeverity(0.3, 1.5), "severityStep")
  expect_error(stepSeverity(0.3, c(0.1, 0.2)), "severityStep")
  expect_error(stepSeverity(0.3, "a"), "severityStep")
  expect_error(stepSeverity(0.3, NaN), "severityStep")
  expect_error(stepSeverity(0.3, list(NA)), "severityStep")
  expect_error(stepSeverity(0.3, matrix(NA)), "severityStep")
})
test_that("any bare atomic NA step means no stepping", {
  expect_identical(stepSeverity(c(0.37, 0.92), NA_integer_), c(0.37, 0.92))
  expect_identical(stepSeverity(c(0.37, 0.92), NA_character_), c(0.37, 0.92))
})
test_that("stepSeverity clamps to [0, 1]", {
  expect_equal(stepSeverity(1, 0.6), 1)
  expect_equal(stepSeverity(0, 0.6), 0)
})
test_that("combineSeverity", {
  expect_equal(combineSeverity(c(0.3, 0.3)), 0.51)
  expect_equal(combineSeverity(numeric(0)), 0)
})
