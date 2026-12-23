#' Calculate element stocks for every profile in a dataset
#'
#' Dataset-level wrapper around `calc_stock_profile()`: splits `data` by
#' profile, resolves unit-conversion factors once for the whole dataset,
#' assigns a deterministic per-profile Monte Carlo seed (reproducible
#' regardless of processing order), calls `calc_stock_profile()` once per
#' profile, and combines the results into a single tibble. Apart from stocks
#' per depth compartment (with uncertainty ranges if requested), the output
#' also contains stocks of fine earth, volumetric fractions of fine earth,
#' plot-level element concentrations and plot-level element densities in
#' the volume occupied by fine earth, ratios of topsoil to below-ground stocks
#' and forest floor to topsoil stocks (if the relevant compartments are
#' present), and depth-fitting diagnostics (`rmse_rel_stock` and `method_stock`)
#' for the central estimate.
#'
#' @param data Data frame with one row per soil layer, across all profiles.
#'   Must contain at least the columns named in `profile_id_col`,
#'   `depth_top_col`, `depth_bottom_col`, `slope_col`, and in the
#'   `value_col` (and if supplied: `min_col` and `max_col`) of every
#'   `param_spec` supplied below.
#' @param stock_method `"mpspline"` (mass-preserving spline, falling back to
#'   `"step"` per-profile when the spline fit is judged unreliable) or
#'   `"step"` (always use a step profile; see `integrate_stock_profile()`).
#' @param uncertainty_method `"none"` (central point estimate only) or
#'   `"monte_carlo"` (central point estimate plus a Monte Carlo-propagated 95 %
#'   uncertainty interval for every output variable).
#' @param n_iter_mc Number of Monte Carlo draws per profile. Ignored if
#'   `uncertainty_method = "none"`.
#' @param seed Master seed. If supplied, a deterministic seed is derived
#'   per profile so results are exactly reproducible regardless of profile
#'   processing order (including under parallel execution), without altering
#'   the global `.Random.seed`. `NULL` for a non-reproducible run.
#' @param on_missing_range What to do if a spec object expects an uncertainty
#'   range, but it is missing for the provided data. `"abort"` (default) aborts
#'   with an error; `"fixed"` uses a fixed distribution at the central value.
#'   Not used if the spec declares no range by design
#'   (`min_col = NULL, max_col = NULL`).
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
#' @param profile_id_col Name of column identifying each unique profile across
#'   `data` (e.g. plot x spatial repetition within plot x survey year). In case
#'   only one profile (during one survey) was surveyed per plot_id,
#'   use the plot_id. Default: "profile_id".
#' @param plot_id_col Optional name of column identifying the plot a profile
#'   belongs to (several profiles may share a `plot_id`). `NULL` if not
#'   applicable.
#' @param depth_top_col,depth_bottom_col Columns with each layer's depth
#'   boundaries (plumb-vertical, in cm). Forest floor layers have negative
#'   depths; `depth_bottom_col <= 0` is used to define a layer as forest
#'   floor rather than below-ground.
#' @param slope_col Column with the plot's slope, or a single number (the slope
#'   for all profiles, e.g. `0` for flat sites) (in decimal degrees or percent,
#'   as specified by `slope_unit`), used to convert the orthogonal stock-depth
#'   target ranges (`depth_compartments`) to plumb-vertical counterparts
#'   and to convert depth_stock (bedrock depths) temporarily to orthogonal
#'   depths to allow for Beta distribution sampling of the bedrock depth
#'   uncertainty if `uncertainty_method = "monte_carlo"`.
#' @param slope_unit Unit of the slope column: `"degrees"` (default) or
#'   `"percent"` (rise over run times 100; 100 % = 45 degrees).
#' @param depth_cap_col Optional name of a column with an additional upper limit
#'   for the integration depth (cm, vertical, not rounded), per profile.
#'   The stock is integrated down to the smaller of this depth and the bedrock
#'   depth (`depth_stock`). `NA` means no cap. Used for equivalent soil mass
#'   (ESM): pass the `esm_depth_vert` column from `esm_stock_depth()`. In
#'   contrast with `depth_stock`, the cap does not change which layers are used
#'   to fit the spline, so the fitted per-cm profile is identical to the run
#'   that produced the ESM depth.
#' @param conc Object of `param_spec("concentration", ...)` for the element
#'   for which the stock is calculated. Column name `value_col` must be
#'   supplied in `param_spec("concentration", ...)` (no default for this).
#' @param bulk_density,areal_mass `param_spec()` objects of the matching
#'   `param_type`, describing the corresponding structural input variable.
#'   Defaults to `param_spec("bulk_density")` etc (conventional column names).
#' @param coarse_fragment_vol A `param_spec()` object, a column name, a number
#'   (the same vol% for all profiles, e.g. `0` for soils without stones), or
#'   `NULL` (not reported; layers then need an areal mass).
#' @param depth_stock A `param_spec()` object, a column name, or a number:
#'   the depth (cm, vertical) of the lower stock limit, e.g. the depth to
#'   bedrock. Use a number if no bedrock is encountered anywhere. Choose a
#'   safe value: with a 100 cm (orthogonal) target and a slope, 100 / cos(slope)
#'   is needed, e.g. `200` is enough up to a 60-degree slope. A warning is given
#'   if the value is too small for the steepest slope in `data`.
#' @param stock_unit Output unit for the stock (without element and with `-1`
#'   notation), e.g. `"Mg ha-1"`. Parsed into mass and area components via
#'   `parse_unit()`.
#' @param depth_compartments Dataframe defining the depth compartments for
#'   which stocks are supposed to be calculated, with columns `name`,
#'   `incl_forest_floor`, `depth_top` and `depth_bottom` (in cm, orthogonally).
#'   Option `"default_forest"` includes the following default set of depth
#'   compartments: total (until 100 cm, incl. forest floor), forest floor,
#'   topsoil (until 30 cm, incl. forest floor), below-ground (0-100 cm),
#'   below-ground topsoil (0-30 cm), below-ground subsoil (30-100 cm), and
#'   0-10 cm, 10-30 cm, 30-60 cm, 60-100 cm) - with all depths orthogonal.
#'   Option `"default"` includes the same compartments, excluding those
#'   with a forest floor, so any forest floor layers will not be included in the
#'   default compartments. Option `incl_forest_floor = TRUE` adds the forest
#'   floor stock to the below-ground compartment's stock and returns only
#'   `stock` (and `conc` and `mass_forest_floor` if the compartment contains
#'   only the forest floor); option `FALSE` returns the below-ground stock plus
#'   additional variables (`mass_fine_earth`, `vol_fine_earth`, `conc`,
#'   `density_fine_earth`). Depth compartments with `incl_forest_floor = FALSE`
#'   need non-`NA` depths. See `integrate_stock_profile()` and
#'   `calc_compartment()`.
#' @param graph Logical; if `TRUE`, saves a diagnostic depth-profile plot
#'   (observed layers, fitted spline, Monte Carlo fan) per profile to
#'   `graph_dir`. See `graph_profile()`.
#' @param graph_dir Directory to save plots to when `graph = TRUE`.
#'   Required if `graph = TRUE`; ignored otherwise. Plots are saved in a
#'   subfolder `splines_per_profile/` of `graph_dir`.
#'
#' @return A tibble with one row per profile (`profile_id_col`, and
#'   `plot_id_col` if supplied), containing per depth compartment: the stock
#'   (`stock` for the total, `stock_<name>` otherwise); for below-ground-only
#'   compartments also `mass_fine_earth`, `vol_fine_earth`, `conc` and
#'   `density_fine_earth`; `topsoil_frac_below_ground` and
#'   `forest_floor_to_topsoil_ratio` where the relevant compartments are
#'   present; the list-columns `profile_below_ground`,
#'   `profile_fine_earth_below_ground` and `profile_forest_floor` (fitted
#'   per-cm profiles); and `rmse_rel_stock` and `method_stock`. The element
#'   columns (`stock*`, `conc*`, `density*` and the two ratios) get the
#'   prefix of `conc` (e.g. `oc_stock_below_ground`). With
#'   `uncertainty_method = "monte_carlo"`, every variable gets `_min`/`_max`
#'   (2.5th and 97.5th percentile of the draws), plus `n_iter_mc_stock`, and
#'   `_draws` list-columns if `keep_draws = TRUE`. With `depth_cap_col`, a
#'   column `depth_cap` is added. See [create_attribute_catalogue()] for a
#'   description of every column.
#'
#' @section Parallel processing:
#' Profiles are processed with `furrr::future_map()`: sequentially by
#' default, in parallel (to speed up the analyses) if a parallel plan is set
#' before the call:
#' ```r
#' future::plan(future::multisession, workers = future::availableCores() - 1)
#' result <- calc_stocks(...)
#' future::plan(future::sequential)
#' ```
#' Results are identical for any number of workers (given `seed`). Parallel
#' processing mainly pays off with `uncertainty_method = "monte_carlo"` and
#' many profiles; for point estimates, the startup time of the workers can
#' exceed the gain.
#'
#' @family stock calculation
#' @importFrom dplyr bind_rows filter mutate rename_with row_number
#'   starts_with
#' @importFrom furrr future_map furrr_options
#' @importFrom stats na.omit
#' @importFrom utils packageDescription
#' @export
#' @examples
#' layers <- data.frame(
#'   profile_id = c("A", "A", "A", "B", "B"),
#'   depth_top = c(0, 10, 30, 0, 10),
#'   depth_bottom = c(10, 30, 60, 10, 40),
#'   toc = c(25, 12, 5, 30, 10),             # g kg-1
#'   toc_min = c(22, 10, 4, 27, 8),
#'   toc_max = c(28, 14, 6, 33, 12),
#'   bd = c(1100, 1300, 1450, 1000, 1350),   # kg m-3
#'   bd_min = c(1000, 1200, 1350, 900, 1250),
#'   bd_max = c(1200, 1400, 1550, 1100, 1450))
#'
#' # Central estimate only, for a flat, stone-free soil without forest floor
#' stocks <- calc_stocks(layers,
#'                       conc = param_spec("concentration", value_col = "toc"),
#'                       bulk_density = "bd",
#'                       areal_mass = NULL,
#'                       coarse_fragment_vol = 0,
#'                       depth_stock = 100,
#'                       slope_col = 0)
#' stocks[, c("profile_id", "oc_stock", "oc_stock_topsoil")]
#'
#' \donttest{
#' # With Monte Carlo uncertainty
#' stocks_mc <- calc_stocks(layers,
#'                          uncertainty_method = "monte_carlo",
#'                          n_iter_mc = 500,
#'                          seed = 1,
#'                          conc = param_spec("concentration",
#'                                            value_col = "toc"),
#'                          bulk_density = "bd",
#'                          areal_mass = NULL,
#'                          coarse_fragment_vol = 0,
#'                          depth_stock = 100,
#'                          slope_col = 0)
#' stocks_mc[, c("profile_id", "oc_stock", "oc_stock_min", "oc_stock_max")]
#' }
#'
# nolint start: cyclocomp_linter.
calc_stocks <- function(
  data,

  # Pipeline settings
  stock_method = c("mpspline", "step"),
  uncertainty_method = c("none", "monte_carlo"),
  n_iter_mc = 2000,
  seed = NULL,
  on_missing_range = c("abort", "fixed"),
  keep_draws = FALSE,
  rmse_rel_max = .081,

  # Structural metadata without uncertainty
  profile_id_col = "profile_id",
  plot_id_col = NULL,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  slope_col = "slope",
  slope_unit = c("degrees", "percent"),
  depth_cap_col = NULL,

  # Structural metadata with uncertainty
  conc = param_spec("concentration", value_col = "c_organic_total"),
  bulk_density = param_spec("bulk_density"),
  areal_mass = param_spec("areal_mass"),
  coarse_fragment_vol = param_spec("coarse_fragment_vol"),
  depth_stock = param_spec("depth_stock"),

  # Output
  stock_unit = "Mg ha-1",
  depth_compartments = "default",
  graph = FALSE,
  graph_dir = NULL
) {
  # Dataset-shape validation (should happen here, not in calc_stock_profile())

  stock_method <- rlang::arg_match(stock_method)
  uncertainty_method <- rlang::arg_match(uncertainty_method)
  on_missing_range <- rlang::arg_match(on_missing_range)
  slope_unit <- rlang::arg_match(slope_unit)

  if (!is.data.frame(data)) {
    rlang::abort("`data` must be a data frame.")
  }
  if (nrow(data) == 0) {
    rlang::abort("`data` has zero rows.")
  }

  rlang::check_string(profile_id_col)
  rlang::check_string(stock_unit)

  resolved <- resolve_input_specs(
    data = data,
    uncertainty_method = uncertainty_method,
    depth_bottom_col = depth_bottom_col,
    slope_col = slope_col,
    conc = conc,
    bulk_density = bulk_density,
    areal_mass = areal_mass,
    coarse_fragment_vol = coarse_fragment_vol,
    depth_stock = depth_stock
  )

  data <- resolved$data
  slope_col <- resolved$slope_col
  conc <- resolved$specs$conc
  bulk_density <- resolved$specs$bulk_density
  areal_mass <- resolved$specs$areal_mass
  coarse_fragment_vol <- resolved$specs$coarse_fragment_vol
  depth_stock <- resolved$specs$depth_stock

  check_input_columns(
    data,
    profile_id_col,
    depth_top_col,
    depth_bottom_col,
    slope_col,
    conc,
    bulk_density,
    areal_mass,
    coarse_fragment_vol,
    depth_stock
  )

  warn_missing_coarse_fragments(
    data,
    conc = conc,
    bulk_density = bulk_density,
    areal_mass = areal_mass,
    coarse_fragment_vol = coarse_fragment_vol,
    profile_id_col = profile_id_col,
    depth_bottom_col = depth_bottom_col
  )

  data <- complete_columns(
    data,
    conc,
    bulk_density,
    areal_mass,
    coarse_fragment_vol,
    depth_stock
  )

  if (depth_stock$unit != "cm") {
    rlang::abort("`depth_stock` must be in cm (vertical).")
  }

  if (!is.null(depth_cap_col)) {
    rlang::check_string(depth_cap_col)
    if (!depth_cap_col %in% names(data)) {
      rlang::abort(paste0(
        "Column '",
        depth_cap_col,
        "' not found in `data`.",
        suggest_column(depth_cap_col, names(data))
      ))
    }
    if (
      !is.numeric(data[[depth_cap_col]]) ||
        any(data[[depth_cap_col]] <= 0, na.rm = TRUE)
    ) {
      rlang::abort("`depth_cap_col` must be numeric and > 0 (cm, vertical).")
    }
  }

  # Output depth compartments ----

  has_forest_floor <- any(data[[depth_bottom_col]] <= 0, na.rm = TRUE)

  if (
    identical(depth_compartments, "default") ||
      identical(depth_compartments, "default_forest")
  ) {
    # Orthogonal!

    depth_compartments <- resolve_depth_compartments(
      depth_compartments,
      has_forest_floor
    )
  } else {
    # Validate input

    if (!is.data.frame(depth_compartments)) {
      rlang::abort(paste0(
        "`depth_compartments` must be a data frame ",
        "with columns: name, incl_forest_floor, ",
        "depth_top, depth_bottom."
      ))
    }

    if (
      !all(
        c("name", "incl_forest_floor", "depth_top", "depth_bottom") %in%
          names(depth_compartments)
      )
    ) {
      rlang::abort(paste0(
        "`depth_compartments` must contain columns: ",
        "name, incl_forest_floor, depth_top, depth_bottom."
      ))
    }

    # Input dataframes are also assumed to be orthogonal

    # Rename compartments named "" to avoid code issues
    # (Later on, "total" will be removed from their output variable names)
    depth_compartments <- depth_compartments %>%
      mutate(name = ifelse(name == "", "total", name))
  }

  target_depth <- max(depth_compartments$depth_bottom, na.rm = TRUE)

  check_constant_depth_stock(
    depth_stock,
    depth_compartments,
    max_slope_deg = suppressWarnings(
      max(slope_to_degrees(data[[slope_col]], slope_unit), na.rm = TRUE)
    )
  )

  profile_ids <- unique(na.omit(data[[profile_id_col]]))

  # Create seed table ----
  # (for reproducibility; based on one deterministic "master seed",
  # regardless of processing order).
  # withr::with_seed() avoids altering the user's global RNG state.

  seed_table <- data.frame(
    profile_id = profile_ids,
    seed = if (!is.null(seed)) {
      vapply(
        profile_ids,
        function(pid) stream_seed(seed, as.character(pid)),
        integer(1),
        USE.NAMES = FALSE
      )
    } else {
      NA_integer_
    }
  )

  # Calculate unit convert factors ----

  unit_convert_factor <- build_unit_convert_factor(
    conc = conc,
    bulk_density = bulk_density,
    areal_mass = areal_mass,
    coarse_fragment_vol = coarse_fragment_vol,
    stock_unit = stock_unit
  )

  # Prepare folder and labels for graphs (if requested)

  output_labels <- NULL

  if (graph == TRUE) {
    if (is.null(graph_dir)) {
      rlang::abort("`graph_dir` must be specified if `graph = TRUE`.")
    }

    if (!grepl("/$", graph_dir)) {
      graph_dir <- paste0(graph_dir, "/")
    }

    if (!grepl("splines_per_profile/$", graph_dir)) {
      graph_dir <- paste0(graph_dir, "splines_per_profile/")
    }

    if (!dir.exists(graph_dir)) {
      dir.create(graph_dir, recursive = TRUE)
    }

    output_labels <- stock_labels(conc = conc, stock_unit = stock_unit)
  }

  # Split data once into a named list of per-profile data frames ----

  profiles_list <-
    split(data, data[[profile_id_col]])[as.character(profile_ids)] %>%
    purrr::map(~ mutate(.x, layer_id = row_number()))

  # Pre-validate the depth layer structure of all profiles ----

  validation_errors <- purrr::imap(
    profiles_list,
    function(profile_data, pid) {
      # Assumption: depth_bottom_col is NA only for forest floor layers,
      # as areal_mass is sufficient there

      is_below_ground <- !is.na(profile_data[[depth_bottom_col]]) &
        profile_data[[depth_bottom_col]] > 0

      depth_res <- validate_profile_depths(
        profile_data = profile_data,
        depth_top_col = depth_top_col,
        depth_bottom_col = depth_bottom_col,
        layer_id_col = "layer_id",
        is_below_ground = is_below_ground
      )

      if (!depth_res$valid) {
        err_rows <- depth_res$issues[depth_res$issues$severity == "error", ]

        paste0(
          "Profile `",
          pid,
          "` [",
          err_rows$check,
          "] (layer ",
          err_rows$layer_id,
          "): ",
          err_rows$detail
        )
      }
    }
  ) %>%
    purrr::list_c()

  if (length(validation_errors) > 0) {
    max_show <- 20L
    shown <- utils::head(validation_errors, max_show)
    extra <- length(validation_errors) - length(shown)

    msg <- c(
      paste0(
        "Found ",
        length(validation_errors),
        " depth validation error(s) across profiles:"
      ),
      rlang::set_names(shown, "x")
    )
    if (extra > 0) {
      msg <- c(msg, "i" = paste0("... and ", extra, " more error(s)."))
    }

    rlang::abort(msg)
  }

  # Apply calc_stock_profile() to each profile_id in the dataset ----

  results <- furrr::future_imap(
    profiles_list,
    .progress = TRUE,
    function(profile_data, pid) {
      # Assumption: depth_bottom_col is NA only for forest floor layers,
      # as areal_mass is sufficient there
      is_below_ground <- !is.na(profile_data[[depth_bottom_col]]) &
        profile_data[[depth_bottom_col]] > 0

      profile_seed <- seed_table$seed[seed_table$profile_id == pid]
      if (is.na(profile_seed)) {
        profile_seed <- NULL
      }

      profile_slope <- slope_to_degrees(
        unique_value(profile_data, slope_col),
        slope_unit
      )

      if (length(profile_slope) != 1 || is.na(profile_slope)) {
        rlang::abort(paste0(
          "Profile '",
          pid,
          "': slope must be a single non-missing value."
        ))
      }

      if (profile_slope < 0 || profile_slope > 90) {
        rlang::abort(
          paste0(
            "Profile '",
            pid,
            "': slope must be between 0 and 90 degrees (or 0-100 %)."
          )
        )
      }

      # Orthogonal to vertical depths
      slope_corr_factor <- 1 / cos(profile_slope * pi / 180)

      # vertical cm at beta fraction 1
      depth_scale <- slope_corr_factor *
        target_depth /
        .995 # Apply the correction factor 1/.995 in order
      # to avoid the 1 boundary in the Beta distribution

      layer_specs <- NULL
      bedrock_spec <- NULL

      if (uncertainty_method == "monte_carlo") {
        layer_specs <-
          build_layer_specs(
            profile_data = profile_data,
            conc = conc,
            bulk_density = bulk_density,
            areal_mass = areal_mass,
            coarse_fragment_vol = coarse_fragment_vol,
            layer_id_col = "layer_id",
            depth_bottom_col = depth_bottom_col,
            is_below_ground = is_below_ground,
            on_missing_range = on_missing_range,
            profile_id = pid
          )

        bedrock_spec <-
          build_bedrock_spec(
            profile_data = profile_data,
            depth_stock = depth_stock,
            depth_scale = depth_scale,
            on_missing_range = on_missing_range,
            profile_id = pid
          )
      } # End of 'if uncertainty_method == "monte_carlo"'

      # Convert to vertical instead of orthogonal units

      depth_compartments_vert <- depth_compartments %>%
        mutate(
          depth_top = depth_top * slope_corr_factor,
          depth_bottom = depth_bottom * slope_corr_factor,
          name = ifelse(name == "", "total", name)
        )

      withCallingHandlers(
        tryCatch(
          calc_stock_profile(
            profile_data = profile_data,

            # Pipeline settings
            stock_method = stock_method,
            uncertainty_method = uncertainty_method,
            n_iter_mc = n_iter_mc,
            profile_seed = profile_seed,
            keep_draws = keep_draws,
            rmse_rel_max = rmse_rel_max,

            # Structural metadata without uncertainty
            profile_id_col = profile_id_col,
            plot_id_col = plot_id_col,
            depth_top_col = depth_top_col,
            depth_bottom_col = depth_bottom_col,
            layer_id_col = "layer_id",
            is_below_ground = is_below_ground,
            depth_cap_col = depth_cap_col,

            # Structural metadata with uncertainty
            conc = conc,
            bulk_density = bulk_density,
            areal_mass = areal_mass,
            coarse_fragment_vol = coarse_fragment_vol,
            depth_stock = depth_stock,
            layer_specs = layer_specs,
            bedrock_spec = bedrock_spec,
            slope_corr_factor = slope_corr_factor,
            depth_scale = depth_scale,

            # Output
            unit_convert_factor = unit_convert_factor,
            depth_compartments_vert = depth_compartments_vert,
            output_labels = output_labels,
            graph = graph,
            graph_dir = graph_dir
          ),
          error = function(e) {
            rlang::abort(
              message = paste0("Profile '", pid, "': ", conditionMessage(e)),
              parent = e
            )
          }
        ),
        warning = function(w) {
          rlang::warn(paste0("Profile '", pid, "': ", conditionMessage(w)))
          rlang::cnd_muffle(w)
        }
      )
    },
    .options = furrr::furrr_options(
      # Those seeds are for furrr's internal random number generation for
      # parallel computations, not for the Monte Carlo draws
      seed = TRUE,
      packages = if (
        isNamespaceLoaded("soilstock") &&
          is.null(packageDescription("soilstock")$Built)
      ) {
        character(0)
      } else {
        "soilstock"
      }
    )
  )

  out <- bind_rows(results)

  # Add output prefix to the output column names, if requested and
  # if it is not already present in the output of calc_stock_profile()

  if (
    !is.null(conc$prefix) &&
      !any(grepl(paste0("^", conc$prefix, "_"), names(out)))
  ) {
    out <- rename_with(
      out,
      .fn = ~ paste0(conc$prefix, "_", .x),
      .cols = starts_with(c(
        "stock",
        "conc",
        "density",
        "topsoil_frac_below_ground",
        "forest_floor_to_topsoil_ratio"
      ))
    )
  }

  return(out)
} # End of `calc_stocks()` function
# nolint end
