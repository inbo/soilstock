esm_data <- function() {
  data.frame(profile_id = c("A", "A", "B", "B"),
             group = "trial_1",
             depth_top = c(0, 10, 0, 10),
             depth_bottom = c(10, 30, 10, 30),
             toc = c(12, 9, 11, 10),
             bd = c(1380, 1460, 1250, 1390))
}

compartments <- data.frame(name = "", incl_forest_floor = FALSE,
                           depth_top = 0, depth_bottom = 30)

test_that("all profiles reach the same mass at their ESM depth", {
  pass1 <- toy_stocks(esm_data(), plot_id_col = "group",
                      depth_compartments = compartments)
  targets <- esm_target_mass(pass1, group_col = "group")

  expect_equal(unique(targets$target_mass), min(pass1$mass_fine_earth))

  depths <- esm_stock_depth(pass1, targets)
  expect_equal(depths$esm_depth_vert[which.min(pass1$mass_fine_earth)], 30)

  pass2 <- toy_stocks(merge(esm_data(), depths, by = "profile_id"),
                      plot_id_col = "group", depth_cap_col = "esm_depth_vert",
                      depth_compartments = compartments)
  expect_equal(pass2$mass_fine_earth, rep(min(pass1$mass_fine_earth), 2),
               tolerance = 1e-6)
})
