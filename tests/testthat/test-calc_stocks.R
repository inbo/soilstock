test_that("stocks of a uniform profile match a hand calculation", {
  s <- toy_stocks(toy_profile())
  expect_equal(s$oc_stock, 100)
  expect_equal(s$oc_stock_topsoil, 30)
  expect_equal(s$mass_fine_earth, 10000) # 1000 kg m-3 x 1 m = 10000 Mg ha-1
  expect_equal(s$oc_conc, 10)
})

test_that("coarse fragments reduce the stock", {
  s <- toy_stocks(toy_profile(cf = 20), coarse_fragment_vol = "cf")
  expect_equal(s$oc_stock, 80)
})

test_that("the stock depth is orthogonal to the slope", {
  # 100 cm orthogonal at 60 degrees = 200 cm vertical
  d <- rbind(toy_profile(),
             transform(toy_profile()[3, ], depth_top = 100,
                       depth_bottom = 200))
  d$slope <- 60
  s <- toy_stocks(d, slope_col = "slope", depth_stock = 200)
  expect_equal(s$oc_stock, 200)
})

test_that("values below the LOQ are set to half the LOQ", {
  d <- toy_profile(conc = 0.1)
  s <- toy_stocks(d, conc = param_spec("concentration", value_col = "toc",
                                       loq = 1))
  expect_equal(s$oc_stock, 5)
})

test_that("forest floor stocks come from the areal mass", {
  ff <- data.frame(plot_id = "P1", profile_id = "A", depth_top = -5,
                   depth_bottom = 0, toc = 400, toc_min = 360, toc_max = 440,
                   bd = NA, bd_min = NA, bd_max = NA, cf = NA)
  d <- rbind(ff, toy_profile())
  d$am <- c(2, NA, NA, NA)
  s <- toy_stocks(d, areal_mass = param_spec("areal_mass", value_col = "am",
                                             min_col = NULL, max_col = NULL),
                  depth_compartments = "default_forest")
  # 400 g kg-1 x 2 kg m-2 = 0.8 kg m-2 = 8 Mg ha-1
  expect_equal(s$oc_stock_forest_floor, 8)
  expect_equal(s$oc_stock_below_ground, 100)
})

test_that("Monte Carlo is reproducible and brackets the central estimate", {
  d <- rbind(toy_profile(), toy_profile(conc = 20, profile_id = "B"))
  s1 <- toy_stocks(d, uncertainty_method = "monte_carlo", n_iter_mc = 200,
                   seed = 1)
  s2 <- toy_stocks(d, uncertainty_method = "monte_carlo", n_iter_mc = 200,
                   seed = 1)
  expect_identical(s1, s2)
  expect_true(all(s1$oc_stock_min < s1$oc_stock))
  expect_true(all(s1$oc_stock_max > s1$oc_stock))
})

test_that("a missing range aborts or is treated as fixed", {
  d <- toy_profile()
  d$bd_min <- NA
  d$bd_max <- NA
  expect_error(toy_stocks(d, uncertainty_method = "monte_carlo",
                          n_iter_mc = 50, seed = 1,
                          bulk_density = param_spec("bulk_density",
                                                    value_col = "bd")))
  s <- toy_stocks(d, uncertainty_method = "monte_carlo", n_iter_mc = 50,
                  seed = 1, on_missing_range = "fixed",
                  bulk_density = param_spec("bulk_density",
                                            value_col = "bd"))
  expect_false(is.na(s$oc_stock_min))
})

test_that("chunked and unchunked results are identical", {
  d <- rbind(toy_profile(),
             toy_profile(conc = 20, profile_id = "B", plot_id = "P2"))
  s <- toy_stocks(d, uncertainty_method = "monte_carlo", n_iter_mc = 100,
                  seed = 100)
  sc <- suppressMessages(calc_stocks_chunked(d,
                                             chunk_col = "plot_id",
                                             n_chunks = 2,
                                             out_dir = withr::local_tempdir(),
                                             seed = 100,
                                             stock_method = "step",
                                             uncertainty_method = "monte_carlo",
                                             n_iter_mc = 100,
                                             conc =
                                               param_spec("concentration",
                                                          value_col = "toc"),
                                             bulk_density = "bd",
                                             areal_mass = NULL,
                                             coarse_fragment_vol = 0,
                                             depth_stock = 100,
                                             slope_col = 0))
  expect_equal(sc$oc_stock_min, s$oc_stock_min)
  expect_equal(sc$oc_stock_max, s$oc_stock_max)
})

test_that("invalid depths are reported", {
  d <- toy_profile()
  d$depth_top[3] <- 50 # overlaps the layer above
  expect_error(toy_stocks(d))
})
