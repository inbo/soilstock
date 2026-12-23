check <- function(top, bottom) {
  validate_profile_depths(data.frame(depth_top = top, depth_bottom = bottom))
}

test_that("valid profiles pass", {
  res <- check(c(0, 10, 30), c(10, 30, 60))
  expect_true(res$valid)
  expect_equal(nrow(res$issues), 0)
})

test_that("depth errors are detected", {
  expect_true(check(c(0, 10, 25), c(10, 30, 60))$checks[["overlap"]])
  expect_true(check(c(0, 30, 10), c(10, 60, 30))$checks[["unsorted_input"]])
  expect_true(check(c(0, 10), c(10, 10))$checks[["zero_thickness"]])
  expect_true(check(c(0, 30), c(10, 20))$checks[["backwards_depth"]])
  expect_false(check(c(0, 10, 25), c(10, 30, 60))$valid)
})

test_that("gaps are informative only", {
  res <- check(c(0, 20), c(10, 40))
  expect_true(res$checks[["gap"]])
  expect_true(res$valid)
})
