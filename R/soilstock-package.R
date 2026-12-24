#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom magrittr %>%
#' @importFrom rlang .data :=
## usethis namespace: end
NULL

# Column names used in non-standard evaluation (dplyr, ggplot2), so that
# R CMD check does not report "no visible binding for global variable".
utils::globalVariables(c(
  ".",
  "bulk_density_filled",
  "column_name",
  "cum_thickness",
  "density_max",
  "density_min",
  "depth",
  "depth_bottom",
  "depth_top",
  "flag",
  "iter",
  "name"
))
