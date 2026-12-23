test_that("draws are reproducible and positive", {
  set.seed(1)
  x <- sample_distr(distr_normal(mean = 25, sd = 3), n = 1000)
  set.seed(1)
  y <- sample_distr(distr_normal(mean = 25, sd = 3), n = 1000)
  expect_identical(x, y)
  expect_length(x, 1000)
  expect_true(all(x > 0))
  expect_equal(mean(x), 25, tolerance = 0.05)
})

test_that("a zero standard deviation gives a constant", {
  expect_identical(sample_distr(distr_normal(25, 0), n = 3), rep(25, 3))
  expect_identical(sample_distr(distr_gamma(25, 0), n = 3), rep(25, 3))
  expect_error(sample_distr(distr_normal(-1, 0), n = 3))
})

test_that("bounded distributions stay within their bounds", {
  set.seed(2)
  x <- sample_distr(distr_split_pert(min_val = 1100, mode_val = 1300,
                                     max_val = 1350), n = 1000)
  expect_true(all(x >= 1100 & x <= 1350))

  x <- sample_distr(distr_beta(mean = 0.8, sd = 0.1), n = 1000)
  expect_true(all(x > 0 & x < 1))
})

test_that("split distributions have their mode at the median", {
  expect_equal(q_split_t(0.5, mode = 10, sd_left = 2, sd_right = 5), 10)
  expect_equal(q_split_pert(0.5, min = 1, mode = 5, max = 9), 5)

  p <- seq(0.01, 0.99, by = 0.01)
  expect_false(is.unsorted(q_split_pert(p, min = 1, mode = 5, max = 20)))
  expect_false(is.unsorted(q_split_t(p, mode = 10, sd_left = 2,
                                     sd_right = 5)))
})

test_that("constructors validate their input", {
  expect_error(distr_normal(mean = 25, sd = -1))
  expect_error(distr_triangle(min_val = 10, mode_val = 5, max_val = 20))
  expect_error(distr_beta(mean = 1.2, sd = 0.1))
})
