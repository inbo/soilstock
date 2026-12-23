#' Helper function to reorganise the final stock table
#' @noRd
#'
reorg_vars <- function(vars, existing_names) {
  unlist(
    lapply(vars, function(v) {
      cands <- c(
        v,
        paste0(v, "_min"),
        paste0(v, "_max"),
        paste0(v, "_draws")
      )

      cands[cands %in% existing_names]
    }),
    use.names = FALSE
  )
}


#' Calculate soil element stocks for one profile, with optional Monte Carlo
#'
#' Per-profile engine behind `calc_stocks()`. Always computes a central point
#' estimate from the measured central values (via `integrate_stock_profile()`);
#' if `uncertainty_method = "monte_carlo"`, additionally propagates the input
#' uncertainty by re-running the same pipeline `n_iter_mc` times on sampled
#' values and summarising each output variable as a 95 % uncertainty interval
#' (`_min`/`_max`).
#'
#' @details
#' **Decisions taken once per profile** (based on the central values and reused
#' for the central point estimate as well as for every Monte Carlo draw, so
#' that all draws are directly comparable):
#' \describe{
#'   \item{Usable below-ground layers}{Layers with non-missing `conc` and
#'     `bulk_density`, or a gap-filled `density_fine_earth`, and a top
#'     depth above the (maximum possible) bedrock depth.}
#'   \item{`stock_bg_possible`}{A below-ground stock is only derived if
#'     there are below-ground layers, all depth limits of the usable layers
#'     are known, the uppermost usable layer starts at 0 cm, and there are
#'     at least two usable layers, or one usable layer reaching at least
#'     70 % of the stock depth. Otherwise below-ground stocks are either
#'     `0` (if the bedrock depth is 0 cm) or `NA`.}
#'   \item{`stock_ff_possible`}{A forest floor stock is only derived if
#'     there are forest floor layers and all their `conc` and `areal_mass`
#'     values are known (there is no gap-filling for the forest floor).
#'     Otherwise forest floor stocks are either `0` (in case of no forest floor
#'     layers) or `NA`.}
#'   \item{Mass-preserving spline versus step profile}{With
#'     `stock_method = "mpspline"`, a spline is only used if judged
#'     reliable. A step profile is used instead if there is only one
#'     usable layer, the upper layer is at least 30 cm thick, the upper
#'     layer is at least 20 cm thick and there are only two usable layers,
#'     the upper layer makes up at least 70 % of the sampled depth
#'     range, or the relative root mean square error of the mass-preserving
#'     spline fit is too high (i.e. no longer mass-preserving).}
#' }
#'
#' **Bedrock depth.** The point estimate uses the observed
#' `depth_stock$value_col`. For Monte Carlo, bedrock depth is drawn once
#' per iteration from `bedrock_spec` (truncated to the original min/max
#' range in `depth_stock$min_col`/`max_col`), multiplied by `depth_scale`,
#' and used as the lower integration limit in that iteration.
#' Plots without below-ground compartment (bedrock depth 0) get below-ground
#' stocks of 0 instead of `NA`.
#'
#' **Output columns.** For each compartment in `depth_compartments_vert`, the
#' stock is named `stock` (for `"total"`) or `stock_<name>`. For
#' below-ground-only compartments (i.e. depth compartments with
#' `incl_forest_floor = FALSE`), the additional variables `mass_fine_earth`,
#' `vol_fine_earth`, `conc` and `density_fine_earth` get the suffix `_<name>`,
#' except for the compartment called `"below_ground"` (no suffix) and
#' compartments starting with `"below_ground_"` (which drop that prefix, e.g.
#' `conc_topsoil`).
#'
#' **Uncertainty intervals.** `_min`/`_max` are the 2.5th / 97.5th
#' percentiles across Monte Carlo draws. They are set to `NA` whenever the
#' corresponding central value is `NA` (e.g. `conc` for a compartment
#' lying below bedrock), so the interval always accompanies a defined
#' central estimate. A warning is raised if a point estimate falls outside
#' its own Monte Carlo interval, which can happen when a measured value sits
#' at the boundary of its uncertainty distribution (e.g. coarse fragment
#' content of 0 %).
#'
#' @param profile_data Data frame: one row per layer, sorted top to bottom,
#'   for a single profile. Must contain the columns named in the
#'   `param_spec` arguments below and, for gap-filled layers,
#'   `density_fine_earth` and `gapfill_flag`.
#' @param stock_method `"mpspline"` (mass-preserving spline where reliable,
#'   else step profile) or `"step"` (always a step profile).
#' @param uncertainty_method `"none"` (point estimate only) or
#'   `"monte_carlo"`.
#' @param n_iter_mc Number of Monte Carlo iterations (default 2000).
#'   Ignored if `uncertainty_method = "none"`.
#' @param profile_seed Optional random seed for reproducibility. When supplied,
#'   the seed is scoped locally via [withr::local_seed()] so the global
#'   `.Random.seed` is restored on exit. When called via `calc_stocks()`, a
#'   deterministic per-profile seed is supplied.
#' @param keep_draws Logical; if `TRUE`, the Monte Carlo draws per variable
#'   are returned by the function. This can be useful for further analyses,
#'   e.g. summarising over profiles using `summarise_stocks()`, but will
#'   increase the output size. Default: `FALSE`. Ignored if
#'   `uncertainty_method = "none"`. Each draw vector takes
#'    n_iter_mc * 8 bytes (16 kB for 2000 draws) per profile and variable.
#' @param rmse_rel_max Maximum relative Root Mean Square Error (RMSE divided
#'   by the mean fine-earth density) of the fitted mass-preserving spline for
#'   it to be accepted; above this, the step profile is used instead.
#'   Default `0.081` (this value is the 95th percentile of a 200-profile dataset
#'   of European forest soils). Only required if `stock_method = "mpspline"`.
#' @param profile_id_col Name of column identifying each unique profile
#'   (e.g. plot x spatial repetition within plot x survey year). Expected to
#'   contain a unique value within `profile_data`.
#' @param plot_id_col Optional name of column identifying the plot a profile
#'   belongs to (several profiles may share a `plot_id`). Expected to contain
#'   a unique value within `profile_data`. `NULL` if not applicable.
#' @param depth_top_col Name of column with upper layer limits (in cm;
#'   vertical). Default: "depth_top".
#' @param depth_bottom_col Name of column with lower layer limits (in cm;
#'   vertical). Default: "depth_bottom".
#' @param layer_id_col Name of column with unique and numeric incrementally
#'   higher layer identifiers - matching `names(layer_specs)`
#'   (default: "layer_id").
#' @param is_below_ground Logical vector indicating which layers are
#'   below-ground. This is because forest floor layers are processed in a
#'   different way, using layer stocks rather than per-cm element densities.
#'   Default: `profile_data[[depth_bottom_col]] > 0`. Another possibility would
#'   be to filter on the availability of areal_mass data or on the code of the
#'   master horizon or layer starting with "O" (e.g. "OFH"). However, note:
#'   below-ground layers can have areal_mass data (e.g. peat layers), and
#'   areal_mass will be given priority over bulk_density for below-ground
#'   layers if both are available, unless `areal_mass` does not have
#'   uncertainty bounds and `bulk_density` does, as defined following
#'   `classify_layer_type()`, in line with `build_layer_specs()`.
#' @param depth_cap_col Optional name of a column with an additional upper limit
#'   for the integration depth (cm, vertical, not rounded), per profile.
#'   The stock is integrated down to the smaller of this depth and the bedrock
#'   depth (`depth_stock`). `NA` means no cap. Used for equivalent soil mass
#'   (ESM): pass the `esm_depth_vert` column from `esm_stock_depth()`. In
#'   contrast with `depth_stock`, the cap does not change which layers are used
#'   to fit the spline, so the fitted per-cm profile is identical to the run
#'   that produced the ESM depth.
#' @param conc `param_spec("concentration", ...)` object for the element being
#'   stocked (e.g. organic carbon, total nitrogen...). No default `value_col`
#'   exists for this `param_type`.
#' @param bulk_density,areal_mass,coarse_fragment_vol,depth_stock
#'   `param_spec()` Objects of the matching `param_type`, describing the
#'   corresponding structural input variable. For `depth_stock`,
#'   `value_col` is the (vertical, bedrock-capped, expected to be in cm) depth
#'   down to which the stock is calculated, e.g. `depth_stock`. Defaults to
#'   `param_spec("bulk_density")` etc (conventional column names).
#' @param layer_specs Named list of lists of `distr_spec` objects, one per
#'   layer x variable (see `build_layer_specs()`). Required for
#'   `uncertainty_method = "monte_carlo"`; may be `NULL` otherwise.
#' @param bedrock_spec Either an object of `distr_spec` for bedrock depth, on
#'   the scale that `depth_scale` converts; a numeric vector of
#'   posterior draws, in which case it is sampled directly. Required for
#'   `uncertainty_method = "monte_carlo"`; may be `NULL` otherwise.
#' @param slope_corr_factor Factor to transform orthogonal depths to their
#'   plumb-vertical counterparts, e.g. for the target depth compartments.
#'   Determined as: `slope_corr_factor = 1 / cos(slope_deg * pi / 180)`
#'   with `slope_deg` being the slope angle in degrees for the given plot.
#' @param depth_scale Factor to transform bedrock depth draws from
#'   `bedrock_spec` (on the 0-1 beta scale) to cm (vertical). Determined
#'   as `depth_scale = slope_corr_factor * target_depth`, with target depth
#'   the lowest target depth (orthogonal) for stock calculations (as specified
#'   in `depth_compartments$depth_bottom`).
#' @param unit_convert_factor Optional named list with unit conversion factors
#'   derived from the param_spec objects and `stock_unit` if NULL. Should
#'   contain the following elements (all are required; see also
#'   `build_unit_convert_factor()`):
#'   - "density_per_cm": factor to convert an element density (e.g.
#'     concentration in g kg-1 and bulk density in kg m-3) to a per-centimeter
#'     stock in the desired output stock unit (e.g. Mg ha-1 per centimeter
#'     depth). Example: 1e-4 for a conversion from an element concentration
#'     in g kg-1 and bulk density in kg m-3 to a per-centimeter stock in
#'     Mg ha-1 cm-1.
#'   - "stock_layer": factor to convert an element stock per layer (e.g.
#'     concentration in g kg-1 and areal mass in kg m-2) to a per-layer stock
#'     in the desired output stock unit (e.g. Mg ha-1 per layer). Example:
#'     1e-2 for a conversion from an element concentration in g kg-1 and areal
#'     mass in kg m-2 to a per-layer stock in Mg ha-1.
#'   - "coarse_fragment_vol": factor to convert a coarse fragment volumetric
#'     fraction (e.g. in vol%) to a volumetric fraction in the 0-1 range.
#'     Example: 1e-2 for a conversion from vol% to a fraction.
#'   - "bulk_density_per_cm": factor to convert a bulk density (e.g.
#'     in kg m-3) to a per-centimeter stock of the bulk fine earth in the
#'     desired output stock unit (e.g. Mg ha-1 per centimeter). Example: 1e-1
#'     for a conversion from bulk density in kg m-3 to a per-centimeter
#'     stock of the fine earth in Mg ha-1 cm-1.
#'   - "areal_mass_output": factor to convert an areal mass (e.g. in kg m-2)
#'     to the desired output stock unit (e.g. Mg ha-1).
#'   - "conc_to_g_per_kg": factor to convert an element concentration (e.g.
#'     in %) to g per kg of fine earth.
#'   - "g_per_m3_to_stock_unit_per_cm": factor to convert an (element) density
#'     (in g m-3) to the output stock unit per cm depth (e.g. Mg ha-1 cm-1).
#'   - "output_area_to_m2": factor to convert the output stock unit's area
#'     (e.g. ha) to m2.
#' @param stock_unit Output unit for the stock (without element and with `-1`
#'   notation), e.g. `"Mg ha-1"`.
#' @param depth_compartments_vert Dataframe defining the depth compartments
#'   for which stocks are supposed to be calculated, with columns `name`,
#'   `incl_forest_floor`, `depth_top` and `depth_bottom` (in cm, vertically).
#'   Option `"default_forest"` includes the vertically transformed counterpart
#'   of the following default set of depth compartments (depths here reported in
#'   orthogonal cm): the total (until 100 cm, incl. forest floor), forest floor,
#'   topsoil (until 30 cm, incl. forest floor), below-ground (0-100 cm),
#'   below-ground topsoil (0-30 cm), below-ground subsoil (30-100 cm),
#'   and 0-10 cm, 10-30 cm, 30-60 cm, 60-100 cm). Option `"default"` includes
#'   the same compartments, excluding those with a forest floor. Option
#'   `incl_forest_floor = TRUE` adds the forest floor stock to the below-ground
#'   compartment's stock and returns only `stock` (and `conc` and
#'   `mass_forest_floor` if the compartment contains only the forest floor);
#'   option `FALSE` returns the below-ground stock plus additional variables
#'   (`mass_fine_earth`, `vol_fine_earth`, `conc`, `density_fine_earth`).
#'   Depth compartments with `incl_forest_floor = FALSE` need non-`NA` depths.
#'   See `integrate_stock_profile()` and `calc_compartment()`.
#' @param output_labels Named list of labels (e.g. units) for depth-profile
#'   graphs - required when `graph = TRUE`. Must minimally contain the elements
#'   `'element'`, `'density_unit_md'` and `'stock_unit_md'`.
#' @param graph Logical; if `TRUE`, save a diagnostic depth-profile graph
#'   to `graph_dir` (see `graph_profile()`).
#' @param graph_dir Directory to save the plot to when `graph = TRUE`.
#'
#' @return A one-row tibble with the following columns (in order): the profile
#'   identifier (named after `profile_id_col`; plus `plot_id_col` if not
#'   `NULL`); stocks per compartment; `topsoil_frac_below_ground` and
#'   `forest_floor_to_topsoil_ratio` (if the relevant compartments are
#'   present); the list-columns `profile_below_ground`,
#'    `profile_fine_earth_below_ground` and `profile_forest_floor`
#'    (fitted per-cm profiles); `mass_fine_earth`, `vol_fine_earth`,
#'   `conc` and `density_fine_earth` per below-ground-only
#'   compartment; `rmse_rel_stock` and `method_stock` (`"mpspline"` or `"step"`
#'   for the central point estimate). With Monte Carlo, `_min`/`_max` companions
#'   of all of the above (including the profile list-columns) and a column
#'   `n_iter_mc_stock` are added.
#'
#' @seealso `calc_stocks()` for the dataset-level wrapper;
#'   `integrate_stock_profile()` for the per-draw calculations.
#' @importFrom 	dplyr arrange bind_cols case_when coalesce desc mutate rename
#'    rename_with select
#' @importFrom ggplot2 ggsave
#' @importFrom stats na.omit qlnorm qnorm quantile
#' @importFrom tibble as_tibble tibble
#' @importFrom tidyselect any_of everything matches starts_with
#' @importFrom withr local_seed
#' @noRd
#'
# nolint start: cyclocomp_linter.
calc_stock_profile <- function(
  profile_data,

  # Pipeline settings
  stock_method = c("mpspline", "step"),
  uncertainty_method = c("none", "monte_carlo"),
  n_iter_mc = 2000,
  profile_seed = NULL,
  keep_draws = FALSE,
  rmse_rel_max = .081,

  # Structural metadata without uncertainty
  profile_id_col = "profile_id",
  plot_id_col = NULL,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  layer_id_col = "layer_id",
  is_below_ground = profile_data[[depth_bottom_col]] > 0,
  depth_cap_col = NULL,

  # Structural metadata with uncertainty
  conc = param_spec("concentration", value_col = "c_organic_total"),
  bulk_density = param_spec("bulk_density"),
  areal_mass = param_spec("areal_mass"),
  coarse_fragment_vol = param_spec("coarse_fragment_vol"),
  depth_stock = param_spec("depth_stock"),
  layer_specs = NULL,
  bedrock_spec = NULL,
  slope_corr_factor = 1,
  depth_scale,

  # Output
  unit_convert_factor = NULL,
  stock_unit = NULL,
  depth_compartments_vert = "default",
  output_labels = NULL,
  graph = FALSE,
  graph_dir = NULL
) {
  # Validate input ----

  stock_method <- rlang::arg_match(stock_method)
  uncertainty_method <- rlang::arg_match(uncertainty_method)

  if (
    !is.null(layer_specs) &&
      (!inherits(layer_specs, "list") ||
         !all(sapply(layer_specs, function(x) inherits(x, "list"))))
  ) {
    rlang::abort(paste0(
      "`layer_specs` must be a named list of lists ",
      "(one per layer)."
    ))
  }

  if (
    uncertainty_method == "monte_carlo" &&
      is.null(layer_specs)
  ) {
    rlang::abort(paste0(
      "`layer_specs` must be provided for ",
      "uncertainty_method = 'monte_carlo'."
    ))
  }

  if (
    !is.null(bedrock_spec) &&
      !inherits(bedrock_spec, "distr_spec") &&
      !is.numeric(bedrock_spec)
  ) {
    rlang::abort(paste0(
      "`bedrock_spec` must be a distr_spec object or a ",
      "numeric vector of posterior draws."
    ))
  }

  if (stock_method == "mpspline") {
    rlang::check_number_decimal(rmse_rel_max)
  }

  rlang::check_number_decimal(slope_corr_factor)
  rlang::check_number_decimal(depth_scale)

  rlang::check_number_whole(n_iter_mc)

  if (
    !is.logical(is_below_ground) ||
      length(is_below_ground) != nrow(profile_data)
  ) {
    rlang::abort(paste0(
      "`is_below_ground` must be a logical vector of ",
      "length nrow(profile_data)."
    ))
  }

  if (any(is.na(is_below_ground))) {
    rlang::abort(paste0("`is_below_ground` must not contain any NA values."))
  }

  if (
    any(
      names(layer_specs) %in% as.character(profile_data[[layer_id_col]]) ==
        FALSE
    )
  ) {
    rlang::abort(paste0(
      "All values in `names(layer_specs)` must be ",
      "present in `profile_data[[layer_id_col]]`."
    ))
  }

  if (is.null(unit_convert_factor)) {
    rlang::check_string(stock_unit)
  }

  if (
    !is.null(unit_convert_factor) &&
      (!inherits(unit_convert_factor, "list") ||
        !all(sapply(unit_convert_factor, is.numeric)) ||
        !setequal(
          names(unit_convert_factor),
          c(
            "density_per_cm",
            "stock_layer",
            "coarse_fragment_vol",
            "bulk_density_per_cm",
            "areal_mass_output",
            "conc_to_g_per_kg",
            "g_per_m3_to_stock_unit_per_cm",
            "output_area_to_m2"
          )
        ))
  ) {
    rlang::abort(paste0(
      "`unit_convert_factor` must be a named list of ",
      "numeric values, with names 'density_per_cm', ",
      "'stock_layer', 'coarse_fragment_vol', ",
      "'bulk_density_per_cm', 'areal_mass_output', ",
      "'conc_to_g_per_kg', 'g_per_m3_to_stock_unit_per_cm', ",
      "and 'output_area_to_m2'."
    ))
  }

  if (graph) {
    if (!is.character(graph_dir) || length(graph_dir) != 1) {
      rlang::abort(paste0(
        "`graph_dir` must be a character string ",
        "specifying the directory to save the plot to."
      ))
    }

    if (
      is.null(output_labels) ||
        !inherits(output_labels, "list") ||
        !all(
          c("element", "density_unit_md", "stock_unit_md") %in%
            names(output_labels)
        )
    ) {
      rlang::abort(paste0(
        "`output_labels` must be a list with at least ",
        "the items 'element', 'density_unit_md' and ",
        "'stock_unit_md'."
      ))
    }
  }

  # Set seed ----

  # Set seed for reproducibility if provided (scoped strictly to this
  # function call). Fixed RNG kind, so results do not depend on the future
  # plan (furrr workers use L'Ecuyer-CMRG). The Monte Carlo draws below use
  # their own stream per input and layer (sample_distr_stream()).

  if (!is.null(profile_seed)) {
    withr::local_seed(
      profile_seed,
      .rng_kind = "Mersenne-Twister",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
  }

  # Extract profile_id and plot_id for the current plot

  profile_id <- unique_value(profile_data, profile_id_col, mode = "character")
  plot_id <- if (is.null(plot_id_col)) {
    NA_character_
  } else {
    unique_value(profile_data, plot_id_col, mode = "character")
  }

  # Process forest floor layers separately from mineral layers

  below_ground <- profile_data[is_below_ground, ]
  forest_floor <- profile_data[!is_below_ground, ]

  # Classify the layer types to determine how each layer should be processed
  # (e.g. using areal mass or bulk density)

  layer_type <-
    classify_layer_type(
      profile_data = profile_data,
      conc = conc,
      bulk_density = bulk_density,
      areal_mass = areal_mass,
      coarse_fragment_vol = coarse_fragment_vol,
      is_below_ground = is_below_ground,
      uncertainty_method = uncertainty_method,
      require_coarse_fragments = TRUE
    )

  layer_type_bg <- layer_type[is_below_ground]
  layer_type_ff <- layer_type[!is_below_ground]

  # Check units ----

  if (is.null(unit_convert_factor)) {
    # Calculate unit_convert_factors

    unit_convert_factor <- build_unit_convert_factor(
      conc = conc,
      bulk_density = bulk_density,
      areal_mass = areal_mass,
      coarse_fragment_vol = coarse_fragment_vol,
      stock_unit = stock_unit
    )
  }

  # Output depth compartments ----

  # Define depth compartments

  if (
    identical(depth_compartments_vert, "default") ||
      identical(depth_compartments_vert, "default_forest")
  ) {
    # Orthogonal!

    depth_compartments <-
      resolve_depth_compartments(
        depth_compartments_vert,
        has_forest_floor = any(!is_below_ground)
      )

    # Convert to vertical instead of orthogonal units

    depth_compartments_vert <- depth_compartments %>%
      mutate(
        depth_top = depth_top * slope_corr_factor,
        depth_bottom = depth_bottom * slope_corr_factor,
        name = ifelse(name == "", "total", name)
      )
  } else {
    # Validate input

    if (!is.data.frame(depth_compartments_vert)) {
      rlang::abort(paste0(
        "`depth_compartments_vert` must be a data frame ",
        "with columns: name, incl_forest_floor, ",
        "depth_top, depth_bottom."
      ))
    }

    if (
      !all(
        c("name", "incl_forest_floor", "depth_top", "depth_bottom") %in%
          names(depth_compartments_vert)
      )
    ) {
      rlang::abort(paste0(
        "`depth_compartments_vert` must contain columns: ",
        "name, incl_forest_floor, depth_top, depth_bottom."
      ))
    }

    # Input dataframes are assumed to be plumb-vertical
  }

  # Stock depth limits (for below-ground layers) ----

  depth_bedrock_point <- unique_value(profile_data, depth_stock$value_col)

  if (length(depth_bedrock_point) == 0 || is.na(depth_bedrock_point)) {
    rlang::abort(paste0(
      "No bedrock depth found for profile '",
      profile_id,
      "'. Check that the column specified in ",
      "`depth_stock$value_col` is present and non-missing."
    ))
  }

  if (length(depth_bedrock_point) > 1) {
    rlang::abort(paste0(
      "Multiple bedrock depths found for profile '",
      profile_id,
      "'. Check that the column specified in ",
      "`depth_stock$value_col` contains a unique value ",
      "per profile."
    ))
  }

  depth_cap_point <- if (is.null(depth_cap_col)) {
    Inf
  } else {
    v <- unique_value(profile_data, depth_cap_col)
    if (length(v) == 0) Inf else v
  }

  if (uncertainty_method == "monte_carlo") {
    if (is.numeric(bedrock_spec)) {
      # Sample from a posterior vector
      bedrock_draws_raw <- sample(bedrock_spec, n_iter_mc, replace = TRUE)
    } else if (identical(bedrock_spec$type, "fixed")) {
      bedrock_draws_raw <- sample_distr(
        spec = bedrock_spec,
        n = n_iter_mc
      )
    } else {
      # Sample from distr_spec
      bedrock_draws_raw <- sample_distr_stream(
        spec = bedrock_spec,
        n = n_iter_mc,
        base_seed = profile_seed,
        stream = list("depth_stock"),
        # Truncate with the original 95 % credible interval
        # to avoid extreme values in the tails of the distribution
        distr_min = unique_value(profile_data, depth_stock$min_col) /
          depth_scale,
        distr_max = ifelse(
          bedrock_spec$type == "beta",
          pmin(
            1,
            unique_value(profile_data, depth_stock$max_col) /
              depth_scale
          ),
          unique_value(profile_data, depth_stock$max_col) / depth_scale
        )
      )
    }

    # Back-transform to vertical cm
    bedrock_draws <- bedrock_draws_raw * depth_scale

    # Note: because of the rounding, boundary-avoiding transformation (Beta
    # distribution) done for plots in which no bedrock was encountered (i.e.
    # orthogonal depth of 1 m, transformed to 0.995 m) does not need to be
    # post-corrected for.

    # Maximum possible bedrock depth for this plot
    # Should be similar to max(bedrock_draws)

    depth_bedrock_max <- max(
      depth_bedrock_point,
      unique_value(profile_data, depth_stock$max_col)
    )

    # Make sure none of the draws is > depth_bedrock_max

    if (any(bedrock_draws > depth_bedrock_max)) {
      rlang::warn(paste0(
        "Some Monte Carlo draws for bedrock depth are ",
        "greater than the maximum bedrock depth ",
        "for this plot. They will be truncated to the ",
        "maximum possible bedrock depth."
      ))
      bedrock_draws <- pmin(bedrock_draws, depth_bedrock_max)
    }

    # Note: depth_bedrock_max is used for the initial spline fit, after which
    # depth_bedrock_point is used to cap the spline (for the final integration
    # of the stock). This implies that it matters for the central estimate
    # whether or not bedrock depth uncertainty is taken into account. This
    # is especially the case when which_non_na_max is affected, e.g. when
    # a gap-filled subsoil layer can or cannot be included for the spline
    # based on the maximum possible bedrock depth. In that case, the spline
    # fit may be different, and the final stock may be different, even if the
    # other data, including the final integration depth (depth_bedrock_point)
    # is the same.

    # Note: for plots without below-ground compartment (depth_bedrock is 0),
    # the value of depth_bedrock_max does not matter. However, it is important
    # that bedrock_draws and depth_bedrock_point are either 0 or 1.
    # In that case, below-ground stocks will be assigned a value of 0 instead
    # of NA (in integrate_stock_profile()).

    if (round(depth_bedrock_point) == 0) {
      if (any(bedrock_draws > 1)) {
        rlang::warn(paste0(
          "Some Monte Carlo draws for bedrock depth are ",
          "greater than 1, while the point estimate is 0. ",
          "This may lead to below-ground stocks being ",
          "calculated as NA instead of 0."
        ))
      }

      bedrock_draws <- pmin(bedrock_draws, 1)
    }
  } else {
    # No Monte Carlo

    bedrock_draws <- NULL

    depth_bedrock_max <- max(
      depth_bedrock_point,
      unique_value(profile_data, depth_stock$max_col)
    )
  }

  # Row indices of usable 'below_ground' layers ----
  # i.e. with non-missing values for underlying variables, and (partly)
  # above bedrock depth.

  which_non_na <-
    which(
      !is.na(layer_type_bg) &
        # Layers must be (partly) above bedrock depth
        below_ground[[depth_top_col]] < depth_bedrock_point
    )

  # Analogous to 'which_non_na', but until the deepest possible bedrock depth

  which_non_na_max <-
    which(
      !is.na(layer_type_bg) &
        # Layers must be (partly) above the maximum possible bedrock depth
        below_ground[[depth_top_col]] < depth_bedrock_max
    )

  # Note: in case of uncertainty_method = "none", it is fine to use
  # which_non_na_max based on depth_bedrock_max, which will be equal to
  # depth_bedrock_point in case no uncertainty range is provided in
  # depth_stock. Else, if an uncertainty range is provided under "none",
  # it is still better to use the upper bound of bedrock depth if provided,
  # since otherwise, the central stock estimates would differ under
  # "Monte Carlo" versus "none" if the selected layers for spline fitting
  # differ.

  # Note: for the forest floor, all layers are supposed to be non-missing
  # (else, `stock_ff_possible` will be FALSE and the function returns NA stocks,
  # as there is no gap-filling for the forest floor)

  # Is it possible to derive a stock? ----
  # (i.e. sufficient observations?)

  # (For Monte Carlo: Use the same `stock_bg_possible` and `stock_ff_possible`
  # across all iterations)

  # Below-ground

  # Determine the possibility based on which_non_na_max, which considers
  # the maximum possible bedrock depth, rather than which_non_na

  stock_bg_possible <- all(
    # Any below-ground layers
    any(is_below_ground),
    # Depth limits should be known
    # Note: in the scenario of no below-ground layers, the code below
    # will return TRUE, but the code above will return FALSE, so the overall
    # stock_bg_possible will be FALSE
    all(!is.na(below_ground[[depth_top_col]][which_non_na_max])),
    all(!is.na(below_ground[[depth_bottom_col]][which_non_na_max])),
    # Upper topsoil layer should start at 0 cm
    length(which_non_na_max) > 0 &&
      min(below_ground[[depth_top_col]][which_non_na_max]) == 0,
    # At least two layers with known values, or one layer that is deep enough
    length(which_non_na_max) >= 2 ||
      (length(which_non_na_max) == 1 &&
         max(below_ground[[depth_bottom_col]][which_non_na_max]) >=
           0.7 *
             unique(below_ground[[depth_stock$value_col]][which_non_na_max]))
  )

  # Note: there is a higher chance for stock_bg_possible to be TRUE if
  # uncertainty_method is "monte_carlo" than if it is "none", because the
  # maximum possible bedrock depth is used for the check, rather than the point
  # estimate bedrock depth. This is intentional, as it allows for a more
  # comprehensive assessment of the potential stock, for which per-cm depth
  # profiles (via soil_spline() or soil_step()) are fitted until
  # depth_bedrock_max, and the final stock is then integrated until the point
  # estimate bedrock depth. Under uncertainty_method "none", depth profiles
  # are fitted until depth_bedrock only.

  # Forest floor

  stock_ff_possible <- nrow(forest_floor) > 0 && !anyNA(layer_type_ff)

  # Should a mass-preserving spline be used? ----

  # For stock_method == "mpspline", fitting mass-preserving splines
  # (soil_spline()) is only used if considered sufficiently reliable for
  # the given plot. Else, step profiles (soil_step()) are used instead.

  # (For Monte Carlo: Use the same `should_use_spline` across all iterations)

  should_use_spline <- FALSE

  if (any(is_below_ground) && stock_bg_possible) {
    thickness <-
      pmin(
        below_ground[[depth_bottom_col]][which_non_na],
        depth_bedrock_point
      ) -
      below_ground[[depth_top_col]][which_non_na]

    # Check if a mass-preserving spline fit is sufficiently reliable

    should_use_spline <- stock_method == "mpspline" &&
      !(
        # In the following cases, the spline method is considered unreliabe
        # (based on the depth structure) and the step profile method is used
        # instead:
        # - If there is only one layer with observations
        length(which_non_na) == 1 ||
          # - If the upper layer is more than 30 cm thick
          thickness[1] >= 30 ||
          # - If the upper layer is more than 20 cm thick and there are only two
          #   layers with observations
          (thickness[1] >= 20 && length(which_non_na) == 2) ||
          # - If the upper layer occupies >= 70 % of the depth range of the
          #   original data
          (thickness[1] >= 0.7 * sum(thickness))
      )

    # Refine should_use_spline further based on the mpspline fit

    # 'rmse_rel' shows the normalised discrepancy between the spline and the
    # original data. Inherent to the mass-preserving spline method is
    # "overshoot"/"undershoot", e.g. splines going negative or above
    # physically possible values, which usually appears when adjacent layers
    # have very different means. If 'rmse_rel' exceeds a threshold of
    # rmse_rel_max, switch to the step profile method.

    if (should_use_spline) {
      # Get rmse_rel

      point_dens_fe <- vapply(
        which_non_na_max,
        function(j) {
          if (layer_type_bg[j] == "use_gapfilled") {
            below_ground$density_fine_earth[j]
          } else if (layer_type_bg[j] == "use_areal_mass") {
            # Organic (e.g. peat)
            below_ground[[conc$value_col]][j] *
              below_ground[[areal_mass$value_col]][j] *
              unit_convert_factor[["stock_layer"]] /
              # Thickness
              (pmin(below_ground[[depth_bottom_col]][j], depth_bedrock_point) -
                 pmin(below_ground[[depth_top_col]][j], depth_bedrock_point))
          } else {
            # Mineral
            below_ground[[conc$value_col]][j] *
              below_ground[[bulk_density$value_col]][j] *
              unit_convert_factor[["density_per_cm"]]
          }
        },
        numeric(1)
      )

      rmse_rel_testfit <- soil_spline(
        prof_input = data.frame(
          depth_top = below_ground[[depth_top_col]][which_non_na_max],
          depth_bottom = below_ground[[depth_bottom_col]][which_non_na_max],
          value = point_dens_fe
        ),
        max_depth = depth_bedrock_point,
        loq = NULL,
        profile_id = profile_id
      )$rmse_rel

      should_use_spline <- should_use_spline &&
        # The relative RMSE of the spline fit should not exceed rmse_rel_max
        # (default: 0.081)
        rmse_rel_testfit < rmse_rel_max
    } # End of get rmse_rel
  } # End of should_use_spline definition

  # LOQ profile (below-ground fine earth element density) ----

  density_fe_loq <- NULL

  if (any(is_below_ground) && stock_bg_possible && !is.null(conc$loq)) {
    value_loq_conc <- if (is.numeric(conc$loq)) {
      conc$loq
    } else if (is.character(conc$loq)) {
      # If the LOQ is specified as a column name, use that column
      if (!conc$loq %in% names(below_ground)) {
        rlang::abort(paste0(
          "LOQ column '",
          conc$loq,
          "' not found in `profile_data`."
        ))
      }

      if (length(unique_value(below_ground, conc$loq)) == 1) {
        unique_value(below_ground, conc$loq)
      } else {
        below_ground[[conc$loq]]
      }
    }

    # If there are any non-NA LOQ values

    if (any(!is.na(value_loq_conc))) {
      # `value_loq` is either a single numeric value or a vector of the
      # same length as below_ground

      thickness <- pmin(below_ground[[depth_bottom_col]], depth_bedrock_point) -
        pmin(below_ground[[depth_top_col]], depth_bedrock_point)

      # nolint start: indentation_linter.
      value_loq <- case_when(
        # Organic (e.g. peat): areal mass is leading
        layer_type_bg == "use_areal_mass" ~
          value_loq_conc *
            below_ground[[areal_mass$value_col]] *
          unit_convert_factor[["stock_layer"]] /
          thickness,

        # Mineral: bulk density is leading, also if an areal mass is available
        layer_type_bg == "use_bulk_density" ~
          value_loq_conc *
            below_ground[[bulk_density$value_col]] *
          unit_convert_factor[["density_per_cm"]],

        # Gap-filled layers (the density is given directly, there is no
        # concentration to apply an LOQ to) and unusable layers (NA): no LOQ
        TRUE ~ NA_real_
      )
      # nolint end

      # `value_loq`is a vector of the same length as below_ground

      # E.g. if all usable layers are gap-filled, there is no LOQ to apply
      if (
        any(
          !is.na(rep_len(value_loq, nrow(below_ground))[
            which_non_na_max
          ])
        )
      ) {
        density_fe_loq <- soil_step(
          prof_input = data.frame(
            depth_top = below_ground[[depth_top_col]],
            depth_bottom = pmin(
              below_ground[[depth_bottom_col]],
              depth_bedrock_max
            ),
            value_loq = value_loq
          )[which_non_na_max, ],
          max_depth = ceiling(depth_bedrock_max),
          depth_top_col = "depth_top",
          depth_bottom_col = "depth_bottom",
          value_col = "value_loq"
        )$profile
      }
    } # If no non-NA LOQ values, density_fe_loq remains NULL, which is fine
  } # End of LOQ profile definition

  # Central point estimate ----

  # Always computed for the measured (estimated) values (i.e. ignoring any
  # uncertainty range)

  point_dens_fe <- NULL
  point_cf <- NULL
  point_bd <- NULL
  point_ff_stock_layer <- NULL
  point_am <- NULL
  point_depth_top_ff <- NULL

  # Below-ground

  if (any(is_below_ground) && stock_bg_possible) {
    point_dens_fe <- vapply(
      which_non_na_max,
      function(j) {
        if (layer_type_bg[j] == "use_gapfilled") {
          below_ground$density_fine_earth[j]
        } else if (layer_type_bg[j] == "use_areal_mass") {
          # Organic (e.g. peat)
          below_ground[[conc$value_col]][j] *
            below_ground[[areal_mass$value_col]][j] *
            unit_convert_factor[["stock_layer"]] /
            # Thickness
            (pmin(below_ground[[depth_bottom_col]][j], depth_bedrock_point) -
               pmin(below_ground[[depth_top_col]][j], depth_bedrock_point))

          # If !is.na(areal_mass), bedrock depth can by definition not be
          # above the depth_top of the layer
        } else {
          # Mineral
          below_ground[[conc$value_col]][j] *
            below_ground[[bulk_density$value_col]][j] *
            unit_convert_factor[["density_per_cm"]]
        }
      },
      numeric(1)
    )

    # Rounding is implemented for vol% coarse fragments,
    # especially for cases with a central estimate of 0 vol% coarse
    # fragments, for which the distribution of the uncertainty range
    # (0 - 1 vol%) often excludes the edge value 0 vol%.
    # With rounding, such edge values can also fall within the sampled
    # uncertainty distribution and this level of accuracy
    # is justifiable for coarse fragments, which are often measured with a
    # precision of 1 vol% only.

    cf_digits <- ifelse(
      unit_convert_factor[["coarse_fragment_vol"]] == 1e-2,
      0,
      2
    )

    point_cf <-
      round(
        below_ground[[coarse_fragment_vol$value_col]][which_non_na_max],
        cf_digits
      )

    # For layers with missing coarse fragment data, set the coarse fragment
    # fraction to 0 if the layer has a non-missing areal mass value
    # (e.g. peat)

    has_am_layer <-
      !is.na(below_ground[[areal_mass$value_col]][which_non_na_max])

    point_cf[is.na(point_cf) & has_am_layer] <- 0

    am_to_bd_unit_factor <- lookup_unit_factor(
      unit = normalise_unit(areal_mass$unit),
      type = "areal mass"
    ) /
      lookup_unit_factor(
        unit = normalise_unit(bulk_density$unit),
        type = "bulk density"
      )

    point_bd <- ifelse(
      layer_type_bg[which_non_na_max] == "use_areal_mass",

      below_ground[[areal_mass$value_col]][which_non_na_max] *
        am_to_bd_unit_factor /
        (1e-2 *
          (pmin(
            below_ground[[depth_bottom_col]][which_non_na_max],
            depth_bedrock_point
          ) -
            pmin(
              below_ground[[depth_top_col]][which_non_na_max],
              depth_bedrock_point
            ))),

      below_ground[[bulk_density$value_col]][which_non_na_max]
    )
  }

  # Forest floor

  if (any(!is_below_ground) && stock_ff_possible) {
    point_ff_stock_layer <- forest_floor[[conc$value_col]] *
      forest_floor[[areal_mass$value_col]] *
      unit_convert_factor[["stock_layer"]]

    # In output stock unit
    point_am <- forest_floor[[areal_mass$value_col]] *
      unit_convert_factor[["areal_mass_output"]]

    # Gap-fill forest floor depths (actually, this is only needed for
    # visualisation purposes)

    if (any(is.na(forest_floor[[depth_top_col]]))) {
      # Representative bulk density (kg m-3) for forest floor layers
      # (excluding OL) based on ICP Forests Level I

      bd_ff <-
        data.frame(
          mean = 116.7922,
          lower = 55.0000,
          upper = 190.0000
        ) /
        lookup_unit_factor(
          unit = normalise_unit(bulk_density$unit),
          type = "bulk density"
        )

      am_col <- areal_mass$value_col
      bd_col <- bulk_density$value_col
      thickness_unit_factor <- lookup_unit_factor(
        unit = normalise_unit(areal_mass$unit),
        type = "areal mass"
      ) /
        lookup_unit_factor(
          unit = normalise_unit(bulk_density$unit),
          type = "bulk density"
        )

      forest_floor <- forest_floor %>%
        mutate(
          bulk_density_filled = coalesce(
            .data[[bd_col]],
            bd_ff$mean
          ),
          thickness = pmax(
            round(
              1e2 * # m to cm
                .data[[am_col]] /
                bulk_density_filled *
                thickness_unit_factor,
              1
            ),
            0.1
          )
        ) %>%
        arrange(desc(.data[[layer_id_col]])) %>% # Deepest layer first
        mutate(
          cum_thickness = cumsum(thickness),
          # 0 for the deepest layer
          !!depth_bottom_col := -(cum_thickness - thickness),
          !!depth_top_col := -cum_thickness
        ) %>%
        arrange(.data[[layer_id_col]]) %>% # deepest layer first
        select(-cum_thickness, -bulk_density_filled, -thickness)
    } # End of gap-fill forest floor depths

    point_depth_top_ff <- forest_floor[[depth_top_col]]
  } # End of forest floor (central estimate)

  point_result <- integrate_stock_profile(
    depth_compartments_vert = depth_compartments_vert,
    depth_top = below_ground[[depth_top_col]][which_non_na_max],
    depth_bottom = below_ground[[depth_bottom_col]][which_non_na_max],
    density_fine_earth_layer = point_dens_fe,
    coarse_frag = point_cf,
    bulk_den = point_bd,
    max_depth = ceiling(depth_bedrock_point),
    should_use_spline = should_use_spline,
    density_loq_profile = density_fe_loq,
    stock_layer_forest_floor = point_ff_stock_layer,
    areal_mass_forest_floor = point_am,
    depth_top_forest_floor = point_depth_top_ff,
    unit_convert_factor = unit_convert_factor,
    stock_bg_possible = stock_bg_possible,
    stock_ff_possible = stock_ff_possible,
    has_forest_floor = any(!is_below_ground),
    depth_cap = min(depth_bedrock_point, depth_cap_point),
    depth_cap_esm = depth_cap_point,
    profile_id = profile_id
  )

  point_values <- list()

  comp_names <- depth_compartments_vert$name

  for (nm in comp_names) {
    comp <- point_result$compartments[[nm]]

    for (var in names(comp)) {
      colname <- case_when(
        nm == "total" ~ var,
        var == "stock" ~ paste0(var, "_", nm),
        nm == "below_ground" ~ var,
        grepl("below_ground", nm) ~ paste0(
          var,
          "_",
          sub("^below_ground_", "", nm)
        ),
        nm == "forest_floor" & var == "mass_fine_earth" ~ "mass_forest_floor",
        TRUE ~ paste0(var, "_", nm)
      )

      point_values[[colname]] <- comp[[var]]
    }
  } # End of loop over depth compartments

  # Monte Carlo (if required) ----

  mc_summary <- NULL
  profile_bg_list <- NULL
  profile_ff_list <- NULL

  if (uncertainty_method == "monte_carlo") {
    ### Layer building: draw values (Monte Carlo) for parameters per layer ----

    # Below-ground layers

    # Store as matrices: n_iter_mc rows x length(which_non_na_max) cols
    cf_mat <- matrix(
      NA_real_,
      nrow = n_iter_mc,
      ncol = length(which_non_na_max)
    )

    dens_fe_mat <- matrix(
      NA_real_,
      nrow = n_iter_mc,
      ncol = length(which_non_na_max)
    )

    bd_mat <- matrix(
      NA_real_,
      nrow = n_iter_mc,
      ncol = length(which_non_na_max)
    )

    if (any(is_below_ground) && stock_bg_possible) {
      cf_digits <- ifelse(
        unit_convert_factor[["coarse_fragment_vol"]] == 1e-2,
        0,
        2
      )

      if (any(layer_type_bg[which_non_na_max] == "use_areal_mass")) {
        # Use the central estimate for bedrock depth to cap thicknesses that
        # will be used to calculate the element density based on areal mass

        thickness_vec <-
          pmin(
            below_ground[[depth_bottom_col]][which_non_na_max],
            depth_bedrock_point
          ) -
          pmin(
            below_ground[[depth_top_col]][which_non_na_max],
            depth_bedrock_point
          )

        am_to_bd_unit_factor <- lookup_unit_factor(
          unit = normalise_unit(areal_mass$unit),
          type = "areal mass"
        ) /
          lookup_unit_factor(
            unit = normalise_unit(bulk_density$unit),
            type = "bulk density"
          )
      }

      # Prepare for copula sampling (with correlation)

      # same layers with the same order as jj
      depth_mid_bg <-
        (pmin(
          below_ground[[depth_bottom_col]][which_non_na_max],
          depth_bedrock_max
        ) +
        pmin(
          below_ground[[depth_top_col]][which_non_na_max],
          depth_bedrock_max
        )) /
        2

      make_u <- function(spec, name, zone, depth_mid) {
        if (spec$layer_cor <= 0 || length(depth_mid) < 2) {
          return(NULL)
        }

        draw_layer_uniforms(
          n_iter = n_iter_mc,
          depth_mid = depth_mid,
          rho = spec$layer_cor,
          range = spec$layer_cor_range,
          base_seed = profile_seed,
          stream = list("copula", name, zone)
        )
      }

      u_cf <- make_u(
        coarse_fragment_vol,
        "coarse_fragment_vol",
        "below_ground",
        depth_mid_bg
      )
      u_conc <- make_u(conc, "conc", "below_ground", depth_mid_bg)
      u_bd <- make_u(bulk_density, "bulk_density", "below_ground", depth_mid_bg)
      u_am <- make_u(areal_mass, "areal_mass", "below_ground", depth_mid_bg)

      # Monte Carlo iterations

      for (jj in seq_along(which_non_na_max)) {
        j <- which_non_na_max[jj]
        lname <- as.character(below_ground[[layer_id_col]][j])

        # layer_specs only contains list items for non-NA rows.
        # Previously, it was tested whether all layer_specs names are in
        # the dataset, but not the other way around.
        # In theory, it should be fine, since which_non_na_max also only
        # contains rows with non-NA values, but just in case.

        if (!lname %in% names(layer_specs)) {
          rlang::abort(paste0(
            "Layer '",
            lname,
            "' not found in `layer_specs`."
          ))
        }

        s <- layer_specs[[lname]]

        # Coarse fragments: from the spec if present (mandatory for mineral and
        # gap-filled layers), else 0 vol% (layers with an areal mass)

        if ("coarse_fragment_vol" %in% names(s)) {
          # Rounding is implemented for vol% coarse fragments,
          # especially for cases with a central estimate of 0 vol% coarse
          # fragments, for which the distribution of the uncertainty range
          # (0 - 1 vol%) often excludes the edge value 0 vol%.
          # With rounding, such edge values can also fall within the sampled
          # uncertainty distribution and this level of accuracy
          # is justifiable for coarse fragments, which are often measured with a
          # precision of 1 vol% only.

          cf_mat[, jj] <- round(
            draw_input(
              spec = s$coarse_fragment_vol,
              n = n_iter_mc,
              base_seed = profile_seed,
              stream = list("coarse_fragment_vol", "below_ground", lname),
              u = if (!is.null(u_cf)) u_cf[, jj],
              distr_max = 1 / unit_convert_factor[["coarse_fragment_vol"]]
            ),
            digits = cf_digits
          )
        } else {
          cf_mat[, jj] <- sample_distr(
            spec = distr_fixed(value = 0),
            n = n_iter_mc
          )
        }

        # If below-ground is organic (e.g. peat):
        # based on areal mass

        if ("areal_mass" %in% names(s)) {
          conc_vec <- draw_input(
            spec = s$conc,
            n = n_iter_mc,
            base_seed = profile_seed,
            stream = list("conc", "below_ground", lname),
            u = if (!is.null(u_conc)) u_conc[, jj],
            distr_max = 1000 / unit_convert_factor[["conc_to_g_per_kg"]]
          )

          # bulk_density * factor_bd * 1e-2 * thickness equals
          # areal_mass times factor_am

          bd_mat[, jj] <-
            draw_input(
              spec = s$areal_mass,
              n = n_iter_mc,
              base_seed = profile_seed,
              stream = list("areal_mass", "below_ground", lname),
              u = if (!is.null(u_am)) u_am[, jj]
            ) *
            am_to_bd_unit_factor /
            (1e-2 * thickness_vec[jj])

          dens_fe_mat[, jj] <-
            conc_vec * bd_mat[, jj] * unit_convert_factor[["density_per_cm"]]
        } else {
          # If below-ground is mineral:
          # based on density fine earth or bulk density

          if ("density_fine_earth" %in% names(s)) {
            distr_min_jj <- ifelse(
              s$density_fine_earth$type == "lognormal_logscale",
              # lognormal on logscale with meanlog and sdlog
              qlnorm(
                0.05,
                meanlog = s$density_fine_earth$meanlog,
                sdlog = s$density_fine_earth$sdlog
              ),
              # lognormal with mean and sd
              pmax(
                qnorm(
                  0.025,
                  mean = s$density_fine_earth$mean,
                  sd = s$density_fine_earth$sd
                ),
                0
              )
            )

            distr_max_jj <- ifelse(
              s$density_fine_earth$type == "lognormal_logscale",
              # lognormal on logscale with meanlog and sdlog
              qlnorm(
                0.95,
                meanlog = s$density_fine_earth$meanlog,
                sdlog = s$density_fine_earth$sdlog
              ),
              # lognormal with mean and sd
              qnorm(
                0.975,
                mean = s$density_fine_earth$mean,
                sd = s$density_fine_earth$sd
              )
            )

            # For gapfilled layers: directly sample density_fine_earth
            # (no need to take correlation into account as this is not
            #  a measured quantity per layer)

            dens_fe_mat[, jj] <- sample_distr_stream(
              spec = s$density_fine_earth,
              n = n_iter_mc,
              base_seed = profile_seed,
              stream = list("density_fine_earth", "below_ground", lname),
              # Truncate beyond the 5-95% interval as in the original data
              distr_min = distr_min_jj,
              distr_max = distr_max_jj
            )
          } else {
            conc_vec <- draw_input(
              spec = s$conc,
              n = n_iter_mc,
              base_seed = profile_seed,
              stream = list("conc", "below_ground", lname),
              u = if (!is.null(u_conc)) u_conc[, jj],
              distr_max = 1000 / unit_convert_factor[["conc_to_g_per_kg"]]
            )

            bd_mat[, jj] <- draw_input(
              spec = s$bulk_density,
              n = n_iter_mc,
              base_seed = profile_seed,
              stream = list("bulk_density", "below_ground", lname),
              u = if (!is.null(u_bd)) u_bd[, jj],
              distr_max = 2650 /
                lookup_unit_factor(
                  unit = normalise_unit(bulk_density$unit),
                  type = "bulk density"
                )
            )

            dens_fe_mat[, jj] <-
              conc_vec * bd_mat[, jj] * unit_convert_factor[["density_per_cm"]]
          }
        } # End of 'if below-ground is mineral'
      } # End of Monte Carlo iterations over below-ground layers
    } # End of 'if any below-ground' and 'if stock_bg_possible'

    ## Forest floor

    # Store as matrices: n_iter_mc rows x nrow(forest_floor) cols
    ff_stock_layer_mat <- matrix(
      NA_real_,
      nrow = n_iter_mc,
      ncol = nrow(forest_floor)
    )

    ff_am_mat <- matrix(NA_real_, nrow = n_iter_mc, ncol = nrow(forest_floor))

    if (any(!is_below_ground) && stock_ff_possible) {
      # Prepare for copula sampling (with correlation)

      # same layers with the same order as jj
      depth_mid_ff <-
        (forest_floor[[depth_bottom_col]] + forest_floor[[depth_top_col]]) / 2

      make_u <- function(spec, name, zone, depth_mid) {
        if (spec$layer_cor <= 0 || length(depth_mid) < 2) {
          return(NULL)
        }

        draw_layer_uniforms(
          n_iter = n_iter_mc,
          depth_mid = depth_mid,
          rho = spec$layer_cor,
          range = spec$layer_cor_range,
          base_seed = profile_seed,
          stream = list("copula", name, zone)
        )
      }

      u_conc_ff <- make_u(conc, "conc", "forest_floor", depth_mid_ff)
      u_am_ff <- make_u(areal_mass, "areal_mass", "forest_floor", depth_mid_ff)

      for (j in seq_len(nrow(forest_floor))) {
        lname <- as.character(forest_floor[[layer_id_col]][j])
        s <- layer_specs[[lname]]

        conc_vec <-
          draw_input(
            spec = s$conc,
            n = n_iter_mc,
            base_seed = profile_seed,
            stream = list("conc", "forest_floor", lname),
            u = if (!is.null(u_conc_ff)) u_conc_ff[, j],
            distr_max = 1000 / unit_convert_factor[["conc_to_g_per_kg"]]
          )

        ff_am_mat[, j] <- draw_input(
          spec = s$areal_mass,
          n = n_iter_mc,
          base_seed = profile_seed,
          stream = list("areal_mass", "forest_floor", lname),
          u = if (!is.null(u_am_ff)) u_am_ff[, j]
        ) *
          unit_convert_factor[["areal_mass_output"]]

        ff_stock_layer_mat[, j] <-
          conc_vec *
          ff_am_mat[, j] /
          unit_convert_factor[["areal_mass_output"]] *
          unit_convert_factor[["stock_layer"]]
      }
    } # End of 'if any forest floor' and 'if stock_ff_possible'

    # Spline + integrate per iteration ----

    rmse_rel_i_vec <- numeric(n_iter_mc)

    if (
      "below_ground" %in% comp_names && "below_ground_topsoil" %in% comp_names
    ) {
      topsoil_frac_bg_i_vec <- numeric(n_iter_mc)
    }

    if (
      "forest_floor" %in% comp_names && "below_ground_topsoil" %in% comp_names
    ) {
      ff_to_topsoil_ratio_i_vec <- numeric(n_iter_mc)
    }

    profile_bg_list <- vector("list", n_iter_mc)
    profile_ff_list <- vector("list", n_iter_mc)

    mc_values <- list()

    for (nm in comp_names) {
      incl_forest_floor_nm <-
        depth_compartments_vert$incl_forest_floor[
          which(depth_compartments_vert$name == nm)
        ]

      incl_below_ground_nm <- !(
        # depth_top and depth_bottom either both 0, NULL or NA
        ((is.na(depth_compartments_vert$depth_top[
          which(depth_compartments_vert$name == nm)
        ]) &&
          is.na(depth_compartments_vert$depth_bottom[
            which(depth_compartments_vert$name == nm)
          ])) ||

          (is.null(depth_compartments_vert$depth_top[
            which(depth_compartments_vert$name == nm)
          ]) &&
            is.null(depth_compartments_vert$depth_bottom[
              which(depth_compartments_vert$name == nm)
            ])) ||

          (identical(
            depth_compartments_vert$depth_top[
              which(depth_compartments_vert$name == nm)
            ],
            0
          ) &&
            identical(
              depth_compartments_vert$depth_bottom[
                which(depth_compartments_vert$name == nm)
              ],
              0
            )))
      )

      if (incl_forest_floor_nm && !incl_below_ground_nm) {
        mc_values[[nm]] <- list(
          stock = numeric(n_iter_mc),
          mass_fine_earth = numeric(n_iter_mc),
          conc = numeric(n_iter_mc)
        )
      } else if (incl_forest_floor_nm && incl_below_ground_nm) {
        mc_values[[nm]] <- list(
          stock = numeric(n_iter_mc)
        )
      } else {
        mc_values[[nm]] <- list(
          stock = numeric(n_iter_mc),
          mass_fine_earth = numeric(n_iter_mc),
          vol_fine_earth = numeric(n_iter_mc),
          conc = numeric(n_iter_mc),
          density_fine_earth = numeric(n_iter_mc)
        )
      }
    } # End of loop over depth compartments

    for (i in seq_len(n_iter_mc)) {
      draw_result <- integrate_stock_profile(
        depth_compartments_vert = depth_compartments_vert,
        depth_top = below_ground[[depth_top_col]][which_non_na_max],
        depth_bottom = below_ground[[depth_bottom_col]][which_non_na_max],
        # Already correct dimensions (which_non_na_max):
        density_fine_earth_layer = if (stock_bg_possible) {
          dens_fe_mat[i, ]
        } else {
          NULL
        },
        coarse_frag = if (stock_bg_possible) cf_mat[i, ] else NULL,
        bulk_den = if (stock_bg_possible) bd_mat[i, ] else NULL,
        max_depth = ceiling(bedrock_draws[i]),
        should_use_spline = should_use_spline,
        density_loq_profile = density_fe_loq,
        stock_layer_forest_floor = if (stock_ff_possible) {
          ff_stock_layer_mat[i, ]
        } else {
          NULL
        },
        areal_mass_forest_floor = if (stock_ff_possible) {
          ff_am_mat[i, ]
        } else {
          NULL
        },
        depth_top_forest_floor = point_depth_top_ff,
        unit_convert_factor = unit_convert_factor,
        stock_bg_possible = stock_bg_possible,
        stock_ff_possible = stock_ff_possible,
        has_forest_floor = any(!is_below_ground),
        depth_cap = min(bedrock_draws[i], depth_cap_point),
        depth_cap_esm = depth_cap_point,
        profile_id = profile_id
      )

      # Store result per iteration

      for (nm in comp_names) {
        comp <- draw_result$compartments[[nm]]

        for (var in names(comp)) {
          mc_values[[nm]][[var]][i] <- comp[[var]]
        }
      } # End of loop over depth compartments

      rmse_rel_i_vec[i] <- draw_result$rmse_rel

      if (
        "below_ground" %in% comp_names && "below_ground_topsoil" %in% comp_names
      ) {
        topsoil_frac_bg_i_vec[i] <-
          draw_result$topsoil_frac_below_ground
      }

      if (
        "forest_floor" %in% comp_names && "below_ground_topsoil" %in% comp_names
      ) {
        ff_to_topsoil_ratio_i_vec[i] <-
          draw_result$forest_floor_to_topsoil_ratio
      }

      profile_bg_list[[i]] <- if (!is.null(draw_result$profile_below_ground)) {
        c(
          draw_result$profile_below_ground,
          rep(
            0,
            ceiling(depth_bedrock_max) -
              length(draw_result$profile_below_ground)
          )
        )
      } else {
        NA_real_
      }

      profile_ff_list[[i]] <- if (!is.null(draw_result$profile_forest_floor)) {
        draw_result$profile_forest_floor
      } else {
        NA_real_
      }
    } # End of loop Monte Carlo iterations

    mc_summary <- list()

    for (nm in comp_names) {
      for (var in names(mc_values[[nm]])) {
        vec <- mc_values[[nm]][[var]]

        out_name <- case_when(
          nm == "total" ~ var,
          var == "stock" ~ paste0(var, "_", nm),
          nm == "below_ground" ~ var,
          grepl("below_ground", nm) ~ paste0(
            var,
            "_",
            sub("^below_ground_", "", nm)
          ),
          nm == "forest_floor" & var == "mass_fine_earth" ~ "mass_forest_floor",
          TRUE ~ paste0(var, "_", nm)
        )

        # Only report _min and _max values if the central value is non-NA
        # (Else, for cases where only a small fraction of the values is non-NA,
        # for example 'conc' for a layer for which most of the MC draws
        # assume no fine earth to be present, this will still yield a
        # conditional distribution: 'if fine earth reaches this compartment,
        # the concentration ranges from x_min to x_max'). This is probably
        # only justifiable if the central value is non-NA (i.e. at most only
        # a small fraction of the draws is NA)
        mc_summary[[paste0(out_name, "_min")]] <-
          if (is.na(point_values[[out_name]])) {
            NA_real_
          } else {
            as.numeric(quantile(vec, 0.025, na.rm = TRUE))
          }

        mc_summary[[paste0(out_name, "_max")]] <-
          if (is.na(point_values[[out_name]])) {
            NA_real_
          } else {
            as.numeric(quantile(vec, 0.975, na.rm = TRUE))
          }

        if (keep_draws) {
          mc_summary[[paste0(out_name, "_draws")]] <- list(vec)
        }
      }
    } # End of loop over depth compartments

    mc_summary <- as_tibble(mc_summary) %>%
      mutate(
        profile_below_ground_min = list(as.numeric(apply(
          do.call(rbind, profile_bg_list),
          2,
          quantile,
          0.025,
          na.rm = TRUE
        ))),
        profile_below_ground_max = list(as.numeric(apply(
          do.call(rbind, profile_bg_list),
          2,
          quantile,
          0.975,
          na.rm = TRUE
        ))),
        n_iter_mc_stock = n_iter_mc
      )

    if (any(depth_compartments_vert$incl_forest_floor)) {
      mc_summary <- mc_summary %>%
        mutate(
          profile_forest_floor_min = list(as.numeric(apply(
            do.call(rbind, profile_ff_list),
            2,
            quantile,
            0.025,
            na.rm = TRUE
          ))),
          profile_forest_floor_max = list(as.numeric(apply(
            do.call(rbind, profile_ff_list),
            2,
            quantile,
            0.975,
            na.rm = TRUE
          )))
        )
    }

    if (
      "below_ground" %in% comp_names && "below_ground_topsoil" %in% comp_names
    ) {
      mc_summary <- mc_summary %>%
        mutate(
          topsoil_frac_below_ground_min = as.numeric(quantile(
            topsoil_frac_bg_i_vec,
            0.025,
            na.rm = TRUE
          )),
          topsoil_frac_below_ground_max = as.numeric(quantile(
            topsoil_frac_bg_i_vec,
            0.975,
            na.rm = TRUE
          ))
        )

      if (keep_draws) {
        mc_summary <- mc_summary %>%
          mutate(topsoil_frac_below_ground_draws = list(topsoil_frac_bg_i_vec))
      }
    }

    if (
      "forest_floor" %in% comp_names && "below_ground_topsoil" %in% comp_names
    ) {
      mc_summary <- mc_summary %>%
        mutate(
          forest_floor_to_topsoil_ratio_min = as.numeric(quantile(
            ff_to_topsoil_ratio_i_vec,
            0.025,
            na.rm = TRUE
          )),
          forest_floor_to_topsoil_ratio_max = as.numeric(quantile(
            ff_to_topsoil_ratio_i_vec,
            0.975,
            na.rm = TRUE
          ))
        )

      if (keep_draws) {
        mc_summary <- mc_summary %>%
          mutate(
            forest_floor_to_topsoil_ratio_draws = list(
              ff_to_topsoil_ratio_i_vec
            )
          )
      }
    }
  } # End of 'if Monte Carlo'

  # Prepare output ----
  # Combine point estimate + (optional) Monte Carlo summary into one row

  stock_summary <- tibble(
    profile_id = profile_id,
    plot_id = plot_id
  ) %>%
    bind_cols(as_tibble(point_values)) %>%
    mutate(
      profile_below_ground = list(
        if (!is.null(point_result$profile_below_ground)) {
          c(
            point_result$profile_below_ground,
            rep(
              0,
              ceiling(depth_bedrock_max) -
                length(point_result$profile_below_ground)
            )
          )
        } else {
          NA_real_
        }
      ),
      profile_fine_earth_below_ground = list(
        if (!is.null(point_result$profile_fine_earth_below_ground)) {
          c(
            point_result$profile_fine_earth_below_ground,
            rep(
              0,
              ceiling(depth_bedrock_max) -
                length(point_result$profile_fine_earth_below_ground)
            )
          )
        } else {
          NA_real_
        }
      ),
      rmse_rel_stock = point_result$rmse_rel,
      method_stock = point_result$method
    )

  if (is.finite(depth_cap_point)) {
    stock_summary <- stock_summary %>%
      mutate(depth_cap = depth_cap_point)
  }

  if (any(depth_compartments_vert$incl_forest_floor)) {
    stock_summary <- stock_summary %>%
      mutate(
        profile_forest_floor = list(
          if (!is.null(point_result$profile_forest_floor)) {
            point_result$profile_forest_floor
          } else {
            NA_real_
          }
        )
      )
  }

  if (
    "below_ground" %in% comp_names && "below_ground_topsoil" %in% comp_names
  ) {
    stock_summary <- stock_summary %>%
      mutate(
        topsoil_frac_below_ground = point_result$topsoil_frac_below_ground
      )
  }

  if (
    "forest_floor" %in% comp_names && "below_ground_topsoil" %in% comp_names
  ) {
    stock_summary <- stock_summary %>%
      mutate(
        forest_floor_to_topsoil_ratio =
          point_result$forest_floor_to_topsoil_ratio
      )
  }

  if (!is.null(mc_summary)) {
    stock_summary <- bind_cols(stock_summary, mc_summary)
  }

  # Reorganise column names for output in the right order
  # (Could also be created directly from the depth compartment table)

  stock_vars <- grep("^stock", names(stock_summary), value = TRUE)

  stock_vars <- stock_vars[!grepl("_(min|max|draws)$", stock_vars)]

  mass_vars <- grep("^mass", names(stock_summary), value = TRUE)

  mass_vars <- mass_vars[!grepl("_(min|max|draws)$", mass_vars)]

  vol_vars <- grep("^vol_fine_earth", names(stock_summary), value = TRUE)

  vol_vars <- vol_vars[!grepl("_(min|max|draws)$", vol_vars)]

  conc_vars <- grep("^conc", names(stock_summary), value = TRUE)

  conc_vars <- conc_vars[!grepl("_(min|max|draws)$", conc_vars)]

  density_vars <- grep(
    "^density_fine_earth",
    names(stock_summary),
    value = TRUE
  )

  density_vars <- density_vars[!grepl("_(min|max|draws)$", density_vars)]

  wanted_order <- c(
    # IDs
    "profile_id",
    "plot_id",

    # Stocks
    reorg_vars(stock_vars, names(stock_summary)),

    # Ratios
    reorg_vars(
      c("topsoil_frac_below_ground", "forest_floor_to_topsoil_ratio"),
      names(stock_summary)
    ),

    # Profiles
    reorg_vars(
      c(
        "profile_below_ground",
        "profile_fine_earth_below_ground",
        "profile_forest_floor"
      ),
      names(stock_summary)
    ),

    # Fine earth mass
    reorg_vars(mass_vars, names(stock_summary)),

    # Fine earth volume
    reorg_vars(vol_vars, names(stock_summary)),

    # Concentration
    reorg_vars(conc_vars, names(stock_summary)),

    # Density in fine earth
    reorg_vars(density_vars, names(stock_summary))
  )

  if (!is.null(mc_summary)) {
    # Validate if "_min" and "_max" columns from mc_summary are respectively
    # <= or >= than the corresponding point estimate columns in stock_summary
    # (except for profiles)

    # Note: it is not impossible that the point estimate is outside the
    # Monte Carlo range at some point. In that case, the _min and _max
    # values could be set to the point estimate.

    for (var in c(stock_vars, mass_vars, vol_vars, conc_vars, density_vars)) {
      min_col <- paste0(var, "_min")
      max_col <- paste0(var, "_max")

      if (!is.null(mc_summary[[min_col]]) && !is.null(mc_summary[[max_col]])) {
        if (
          any(stock_summary[[var]] < stock_summary[[min_col]], na.rm = TRUE)
        ) {
          rlang::warn(c(
            paste0(
              "Point estimate of '",
              var,
              "' is less than the Monte Carlo minimum."
            ),
            paste0("Profile ID: ", profile_id),
            paste0("Point estimate :", stock_summary[[var]]),
            paste0("Monte Carlo minimum: ", stock_summary[[min_col]])
          ))

          # Optional: Set the Monte Carlo minimum to the point estimate
          # if it is lower
          # Better not to do this for now
        }

        if (
          any(stock_summary[[var]] > stock_summary[[max_col]], na.rm = TRUE)
        ) {
          rlang::warn(c(
            paste0(
              "Point estimate of '",
              var,
              "' is greater than the Monte Carlo maximum."
            ),
            paste0("Profile ID: ", profile_id),
            paste0("Point estimate :", stock_summary[[var]]),
            paste0("Monte Carlo maximum: ", stock_summary[[max_col]])
          ))

          # Optional: Set the Monte Carlo maximum to the point estimate
          # if it is higher
          # Better not to do this for now
        }
      }
    }
  } # End of 'if Monte Carlo' (to validate min/max values)

  stock_summary <- stock_summary %>%
    select(
      any_of(wanted_order),
      everything()
    ) %>%
    # Rename profile_id column to match the input column names
    rename(!!profile_id_col := profile_id) %>%
    # Remove plot_id column if NULL, else rename plot_id column to match
    # the input column names
    {
      if (is.null(plot_id_col)) {
        select(., -plot_id)
      } else {
        rename(., !!plot_id_col := plot_id)
      }
    }

  # Graphs (if requested) ----

  if (
    graph == TRUE &&
      # any !is.na and > 0 in stock_summary
      any(
        stock_summary %>%
          select(starts_with("stock")) %>%
          select(-matches("_(min|max|draws)$")) %>%
          unlist() >
          0,
        na.rm = TRUE
      )
  ) {
    density_plaus_max <-
      if (
        output_labels$density_unit_md == "Mg C ha<sup>-1</sup> cm<sup>-1</sup>"
      ) {
        8
      } else if (
        output_labels$density_unit_md == "Mg N ha<sup>-1</sup> cm<sup>-1</sup>"
      ) {
        0.4
      } else {
        NA_real_
      }

    p <- graph_profile(
      profile_id = profile_id,
      short_var_name = output_labels$element,
      unit = output_labels$density_unit_md,
      stock_unit = output_labels$stock_unit_md,
      depth_top = below_ground[[depth_top_col]][which_non_na_max],
      depth_bottom = below_ground[[depth_bottom_col]][which_non_na_max],
      density_fine_earth = point_dens_fe,
      gapfill_flag = below_ground$gapfill_flag[which_non_na_max],
      max_depth = ceiling(depth_bedrock_max),
      stock_layer_forest_floor = point_ff_stock_layer,
      depth_top_forest_floor = forest_floor[[depth_top_col]],
      depth_bottom_forest_floor = forest_floor[[depth_bottom_col]],
      stock_summary = stock_summary,
      profile_bg_list = profile_bg_list,
      profile_ff_list = profile_ff_list,
      density_plaus_max = density_plaus_max,
      mc_n_show = 100
    )

    ggsave(
      filename = paste0(gsub("/", "_", profile_id), ".png"),
      path = graph_dir,
      plot = p,
      dpi = 500,
      height = 3.2,
      width = 4.5
    )
  } # End of 'if graph == TRUE'

  out <- stock_summary %>%
    # Add output prefix to the output column names, if requested
    {
      if (!is.null(conc$prefix)) {
        rename_with(
          .,
          .fn = ~ paste0(conc$prefix, "_", .x),
          .cols = starts_with(c(
            "stock",
            "conc",
            "density",
            "topsoil_frac_below_ground",
            "forest_floor_to_topsoil_ratio"
          ))
        )
      } else {
        .
      }
    }

  return(out)
} # End of `calc_stock_profile()` function
# nolint end
