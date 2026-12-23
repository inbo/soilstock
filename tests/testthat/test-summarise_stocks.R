test_that("element stocks are summarised per plot", {
  d <- rbind(toy_profile(), toy_profile(conc = 20, profile_id = "B"),
             toy_profile(conc = 30, profile_id = "C", plot_id = "P2"))
  s <- toy_stocks(d, plot_id_col = "plot_id",
                  uncertainty_method = "monte_carlo", n_iter_mc = 200,
                  seed = 1)
  p <- suppressWarnings(summarise_stocks(s, by = "plot_id"))

  # Regression: prefixed columns were skipped
  expect_true(all(c("oc_stock", "oc_stock_min", "oc_stock_max") %in%
                    names(p)))
  expect_false(any(grepl("n_iter|rmse|method", names(p))))

  expect_equal(p$n_profiles, c(2, 1))
  expect_equal(p$oc_stock[p$plot_id == "P1"], 150)
  # A single profile keeps its own values
  expect_equal(p$oc_stock_min[p$plot_id == "P2"],
               s$oc_stock_min[s$profile_id == "C"])
  expect_true(p$oc_stock_min[1] < 150 && p$oc_stock_max[1] > 150)
})
