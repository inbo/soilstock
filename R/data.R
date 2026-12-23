#' Example forest soil profiles
#'
#' Layer data of 19 soil profiles at 11 forest plots (13 plot x survey
#' combinations), with forest floor layers (negative or missing depths),
#' mineral layers and peat layers, used in the examples and the vignette.
#'
#' The dataset contains deliberate edge cases:
#' \itemize{
#'   \item `k_2026`: no uncertainty range for bulk density (an error with
#'     `on_missing_range = "abort"` in [calc_stocks()]), and very low
#'     organic carbon concentrations below 20 cm (below the limit of
#'     quantification).
#'   \item `j_2026`: missing coarse fragments for layers with all other data
#'     (a warning in [calc_stocks()]).
#' }
#'
#' @format A tibble with 117 rows and 24 columns:
#' \describe{
#'   \item{profile_id}{Unique profile identifier (plot x profile x survey
#'     year).}
#'   \item{plot_survey_id}{Plot x survey year identifier.}
#'   \item{plot_id}{Plot identifier.}
#'   \item{code_layer}{Layer or horizon code (e.g. `OL`, `OF`, `M01`, `H05`).}
#'   \item{layer_number}{Layer number within the profile, top to bottom.}
#'   \item{layer_type}{`"forest_floor"`, `"mineral"` or `"peat"`.}
#'   \item{depth_top, depth_bottom}{Upper and lower layer depth (cm,
#'     vertical); negative or `NA` for forest floor layers.}
#'   \item{layer_thickness}{Layer thickness (cm).}
#'   \item{bulk_density, bulk_density_min, bulk_density_max}{Bulk density of
#'     the fine earth and its uncertainty range (kg m-3).}
#'   \item{organic_layer_weight, organic_layer_weight_min,
#'     organic_layer_weight_max}{Areal mass of the forest floor and peat
#'     layers and its uncertainty range (kg m-2; per surface area on the
#'     slope, i.e. not yet corrected for slope).}
#'   \item{coarse_fragment_vol, coarse_fragment_vol_min,
#'     coarse_fragment_vol_max}{Coarse fragment content and its uncertainty
#'     range (vol%).}
#'   \item{c_organic_total, c_organic_total_min, c_organic_total_max}{Total
#'     organic carbon concentration in the fine earth and its uncertainty
#'     range (g kg-1).}
#'   \item{c_organic_total_loq}{Limit of quantification of
#'     `c_organic_total` (g kg-1).}
#'   \item{eff_soil_depth}{Effective soil depth, i.e. depth to bedrock (cm);
#'     `NA` or >= 100 if no bedrock was encountered.}
#'   \item{slope}{Slope (degrees).}
#' }
#' @source Constructed example data (INBO).
#' @family data preparation
"soil_example"
