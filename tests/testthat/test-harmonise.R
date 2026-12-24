layers <- data.frame(depth_top = c(0, 10, 30),
                     depth_bottom = c(10, 30, 60),
                     c_organic_total = c(40, 15, 5),
                     bulk_density = c(1000, 1300, 1500),
                     coarse_fragment_vol = c(5, 10, 30))

test_that("values are weighted by fine earth mass", {
  w <- c(10, 20) * c(1000, 1300) * (1 - c(0.05, 0.10))
  expected <- sum(c(40, 15) * w) / sum(w)

  res <- suppressMessages(
    harmonise_layer_to_depths(
      layers,
      value_col = "c_organic_total",
      target_top = 0,
      target_bottom = 30
    )
  )
  expect_equal(res, expected)
})

test_that("partial overlap and min/max aggregation work", {
  res_max <- suppressMessages(
    harmonise_layer_to_depths(
      layers,
      value_col = "c_organic_total",
      target_top = 20,
      target_bottom = 60,
      aggregation_type = "numeric_max"
    )
  )
  expect_equal(res_max, 15)

  res_vol <- suppressMessages(
    harmonise_layer_to_depths(
      layers,
      value_col = "c_organic_total",
      target_top = 20,
      target_bottom = 60,
      weight_by = "vol"
    )
  )
  expect_equal(res_vol, (15 * 10 + 5 * 30) / 40)
})
