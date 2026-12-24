cols <- c("density", "density_min", "density_max")

test_that("borrow_plot fills the gap from the sibling profile", {
  out <- suppressMessages(gapfill_subsoil(toy_density(),
                                          depth_threshold = 40,
                                          method = "borrow_plot",
                                          value_cols = cols,
                                          gap_threshold = 0,
                                          plot_id_col = "plot_id"))

  a <- out[out$profile_id == "A", ]
  expect_equal(max(a$depth_bottom), 100)
  new <- a[!is.na(a$gapfill_flag), ]
  expect_equal(new$depth_top, 60)
  expect_equal(new$density, 0.5)
  expect_match(new$gapfill_flag, "'density'")
  # B is complete
  expect_true(all(is.na(out$gapfill_flag[out$profile_id == "B"])))
})

test_that("fixed_value uses the ICP Forests quantiles", {
  out <- suppressMessages(gapfill_subsoil(toy_density(),
                                          depth_threshold = 80,
                                          method = "fixed_value",
                                          value_cols = cols,
                                          gap_threshold = 0,
                                          element = "C"))

  new <- out[!is.na(out$gapfill_flag), ]
  q <- icp_subsoil_quantiles()$c
  expect_equal(new$depth_top, 80)
  expect_equal(unname(unlist(new[1, cols])),
               unname(q[c("median", "q05", "q95")]))
})

test_that("the gap ends at the stock depth of the profile", {
  # Regression: the stock depth was read from the plot_id column
  d <- toy_density()
  d$depth_stock <- 80
  out <- suppressMessages(gapfill_subsoil(d,
                                          depth_threshold = 40,
                                          method = "borrow_plot",
                                          value_cols = cols,
                                          gap_threshold = 0,
                                          plot_id_col = "plot_id"))
  expect_equal(max(out$depth_bottom[out$profile_id == "A"]), 80)
})

test_that("thin gaps are left to the depth functions", {
  out <- suppressMessages(gapfill_subsoil(toy_density(),
                                          depth_threshold = 40,
                                          method = "borrow_plot",
                                          value_cols = cols,
                                          gap_threshold = 0.7,
                                          plot_id_col = "plot_id"))
  # Gap of 40 cm below 60 cm of data: 0.67 < 0.7
  expect_true(all(is.na(out$gapfill_flag)))
})

test_that("forest floor layers without depths stay on top", {
  d <- rbind(data.frame(plot_id = "P1",
                        profile_id = "A",
                        depth_top = NA,
                        depth_bottom = NA,
                        density = NA,
                        density_min = NA,
                        density_max = NA,
                        slope = 0,
                        depth_stock = 100),
             toy_density())
  out <- suppressMessages(gapfill_subsoil(d,
                                          depth_threshold = 40,
                                          method = "borrow_plot",
                                          value_cols = cols,
                                          gap_threshold = 0,
                                          plot_id_col = "plot_id"))
  a <- out[out$profile_id == "A", ]
  expect_true(is.na(a$depth_top[1]))
  expect_false(is.unsorted(a$depth_top[-1]))
})

test_that("locf never carries forest floor values into the mineral soil", {
  d <- data.frame(profile_id = "p", depth_top = c(-5, 0, 10, 50),
                  depth_bottom = c(0, 10, 50, 100), dens = c(9, NA, NA, NA),
                  slope = 0, depth_stock = 100)
  out <- suppressMessages(gapfill_subsoil(d,
                                          depth_threshold = 40,
                                          method = "locf",
                                          value_cols = "dens",
                                          gap_threshold = 0))
  expect_false(any(out$dens[out$depth_top >= 0] %in% 9))
})

test_that("extensive columns are divided when a layer is split", {
  d <- data.frame(profile_id = "p", depth_top = c(0, 20),
                  depth_bottom = c(20, 80), v = c(1, NA),
                  areal_mass = c(NA, 60), slope = 0, depth_stock = 80)
  out <- suppressMessages(gapfill_subsoil(d,
                                          depth_threshold = 40,
                                          method = "fixed_value",
                                          value_cols = "v",
                                          fixed_values = list(v = 0.5),
                                          gap_threshold = 0,
                                          extensive_cols = "areal_mass"))

  expect_equal(sum(out$areal_mass, na.rm = TRUE), 60)
  expect_equal(out$areal_mass[out$depth_top == 20], 20)
  expect_equal(out$areal_mass[out$depth_top == 40], 40)
})

test_that("the threshold is orthogonal to the slope", {
  d <- toy_density()
  d$slope <- 60 # cos = 0.5, so 40 cm orthogonal = 80 cm vertical
  d$depth_stock <- 200
  out <- suppressMessages(gapfill_subsoil(d,
                                          depth_threshold = 40,
                                          method = "fixed_value",
                                          value_cols = cols,
                                          gap_threshold = 0,
                                          element = "C"))
  expect_equal(min(out$depth_top[!is.na(out$gapfill_flag)]), 80)
})

test_that("missing columns are reported", {
  expect_error(gapfill_subsoil(toy_density(), depth_threshold = 40,
                               method = "borrow_plot",
                               value_cols = "not_a_column",
                               plot_id_col = "plot_id"))
  expect_error(gapfill_subsoil(toy_density(), depth_threshold = 40,
                               method = "borrow_plot", value_cols = cols))
})
