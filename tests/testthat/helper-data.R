# Small profiles with stocks that can be calculated by hand.
#
# 10 g kg-1 x 1000 kg m-3 = 10 kg m-3 = 0.1 Mg ha-1 cm-1,
# so 100 Mg ha-1 for 0-100 cm without coarse fragments.

toy_profile <- function(conc = 10, bd = 1000, cf = 0, profile_id = "A",
                        plot_id = "P1") {
  data.frame(
             plot_id = plot_id,
             profile_id = profile_id,
             depth_top = c(0, 30, 60),
             depth_bottom = c(30, 60, 100),
             toc = conc,
             toc_min = conc * 0.9,
             toc_max = conc * 1.1,
             bd = bd,
             bd_min = bd * 0.9,
             bd_max = bd * 1.1,
             cf = cf)
}

# calc_stocks() with step profiles and the settings of toy_profile()
toy_stocks <- function(data, ...) {
  args <- list(...)
  defaults <- list(stock_method = "step",
                   conc = param_spec("concentration", value_col = "toc"),
                   bulk_density = "bd",
                   areal_mass = NULL,
                   coarse_fragment_vol = 0,
                   depth_stock = 100,
                   slope_col = 0)
  args <- c(list(data = data), args,
            defaults[setdiff(names(defaults), names(args))])
  suppressMessages(do.call(calc_stocks, args))
}

# Two profiles of one plot, with element densities (Mg ha-1 cm-1)
toy_density <- function() {
  data.frame(
             plot_id = "P1",
             profile_id = c("A", "A", "B", "B"),
             depth_top = c(0, 30, 0, 30),
             depth_bottom = c(30, 60, 30, 100),
             density = c(1.2, 0.6, 1.1, 0.5),
             density_min = c(1.0, 0.5, 0.9, 0.4),
             density_max = c(1.4, 0.7, 1.3, 0.6),
             slope = 0,
             depth_stock = 100)
}
