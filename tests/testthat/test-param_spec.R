test_that("element, label and prefix follow the column name", {
  spec <- param_spec("concentration", value_col = "toc")
  expect_s3_class(spec, "param_spec")
  expect_identical(spec$element, "C")
  expect_identical(spec$prefix, "oc")
  expect_identical(spec$min_col, "toc_min")
  expect_identical(spec$max_col, "toc_max")
})

test_that("invalid input is rejected", {
  expect_error(param_spec("not_a_type"))
  expect_error(param_spec("bulk_density", distribution = "not_a_distr"))
  expect_error(param_spec("coarse_fragment_vol", layer_cor = 2))
})

test_that("a variable without range must be fixed", {
  spec <- param_spec("bulk_density", min_col = NULL, max_col = NULL)
  expect_identical(spec$distribution, "fixed")
  expect_error(param_spec("bulk_density", min_col = NULL, max_col = NULL,
                          distribution = "normal"))
})
