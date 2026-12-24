test_that("units are normalised and parsed", {
  expect_identical(normalise_unit("kg/m2"), "kg m-2")
  expect_identical(normalise_unit("g/cm3"), "g cm-3")
  expect_identical(normalise_unit("Mg/ha"), "Mg ha-1")
  expect_identical(parse_unit("Mg ha-1", "numerator"), "Mg")
  expect_identical(parse_unit("Mg ha-1", "denominator"), "ha")
  expect_identical(parse_unit("kg m-2", "denominator"), "m2")
})

test_that("conversion factors are correct", {
  conc <- param_spec("concentration", value_col = "c_organic_total")

  # g kg-1 x kg m-3 = g m-3 -> Mg ha-1 cm-1
  ucf <- build_unit_convert_factor(conc = conc)
  expect_equal(ucf$density_per_cm, 1e-4)
  # kg m-3 -> Mg ha-1 cm-1
  expect_equal(ucf$bulk_density_per_cm, 0.1)

  # 2 % x 1.2 g cm-3 = 2.4 Mg ha-1 cm-1
  ucf <- build_unit_convert_factor(conc = param_spec("concentration",
                                                     value_col = "toc",
                                                     unit = "%"),
                                   bulk_density = param_spec("bulk_density",
                                                             unit = "g cm-3"))
  expect_equal(2 * 1.2 * ucf$density_per_cm, 2.4)

  # Other stock units, also with an area in m2
  expect_equal(build_unit_convert_factor(conc = conc,
                                         stock_unit = "kg ha-1")$density_per_cm,
               0.1)
  expect_equal(build_unit_convert_factor(conc = conc,
                                         stock_unit = "kg/m2")$density_per_cm,
               1e-5)
})

test_that("charge concentrations are converted with molar mass and valence", {
  # 1 cmol(+) Ca kg-1 = 0.5 * 0.01 mol * 40.078 g mol-1
  expect_equal(calc_conc_to_mass_factor("cmol_charge", cation = "Ca2+"),
               0.20039, tolerance = 1e-6)
  expect_error(calc_conc_to_mass_factor("cmol_charge"))
})

test_that("labels follow the element", {
  labs <- stock_labels(param_spec("concentration",
                                  value_col = "c_organic_total"),
                       stock_unit = "Mg ha-1")
  expect_identical(labs$prefix, "oc")
  expect_identical(labs$stock_unit, "Mg C ha-1")
})

test_that("unknown units are rejected", {
  expect_error(build_unit_convert_factor(conc = param_spec("concentration",
                                                           value_col = "toc"),
                                         stock_unit = "furlong ha-1"))
})
