test_that("every output column is described", {
  conc <- param_spec("concentration", value_col = "toc")
  s <- toy_stocks(toy_profile())
  s <- s[, !vapply(s, is.list, logical(1))]

  cat_ <- create_attribute_catalogue(s,
                                     conc = conc,
                                     coarse_fragment_vol = 0,
                                     dictionary =
                                       data.frame(column_name = "profile_id",
                                                  unit = "-",
                                                  description = "Profile."))

  expect_setequal(cat_$column_name, names(s))
  expect_false(anyNA(cat_$description))
})

test_that("undescribed columns are an error in strict mode", {
  s <- toy_stocks(toy_profile())
  s <- s[, !vapply(s, is.list, logical(1))]
  s$unknown_column <- 1
  expect_error(create_attribute_catalogue(s,
                                          conc = param_spec("concentration",
                                                            value_col = "toc"),
                                          coarse_fragment_vol = 0,
                                          strict = TRUE))
})
