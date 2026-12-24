#' Fit a step profile (with linear gap interpolation and linear extrapolation)
#' to soil profile data
#'
#' Each layer's measured value is held constant across its own depth range.
#' Gaps between layers are filled by linear interpolation between the
#' adjacent layers' values; subsequently, depths beyond the deepest observation
#' are extrapolated linearly using a natural spline applied to the stepped
#' 1-cm profile (from which the bottom part is the constant measured value of
#' the bottom layer, implying that the downward extrapolation can be considered
#' last-observation-carried-forward).
#'
#' @param prof_input Data frame for one below-ground profile with one row
#'   per layer, containing at least the columns named by `depth_top_col`,
#'   `depth_bottom_col` and `value_col`. Rows with `NA` in `value_col` are
#'   dropped. Assumed to be sorted top to bottom, with no overlapping layers,
#'   and the measured value already gap-filled and truncated if needed (e.g.
#'   corrected for below-LOQ data).
#' @param max_depth Maximum depth (cm) to which the profile should be
#'   extrapolated. The output profile is a numeric vector of this length,
#'   i.e. assumed to cover per-cm depth from 0 cm to `max_depth`.
#' @param depth_top_col,depth_bottom_col Names of the columns in
#'   `prof_input` with each layer's upper/lower depth (cm).
#' @param value_col Name of the column in `prof_input` with the measured
#'   value (e.g. concentration, bulk density).
#'
#' @return A list with elements:
#'   \describe{
#'     \item{profile}{Numeric vector of length `max_depth`: the fitted
#'       per-cm step profile, truncated at a minimum of 0.}
#'     \item{rmse_rel}{`NA_real_` (a step profile reproduces each layer's value
#'       exactly by construction, so a relative root mean square error of the
#'       fit is not meaningful here).}
#'     \item{method}{`"step"`.}
#'   }
#' @importFrom stats approx spline
#' @noRd
#'
soil_step <- function(
  prof_input,
  max_depth,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  value_col = "value"
) {
  # Below-LOQ input data will be corrected to
  # 0.5 * LOQ in integrate_stock_profile()

  # To make sure: remove any NA records
  prof_input <- prof_input[!is.na(prof_input[[value_col]]), ]

  # Check if there are any layers left after removing NA values
  if (nrow(prof_input) == 0) {
    rlang::abort(paste0(
      "No valid layers left in `prof_input` after ",
      "removing NA values in the value column."
    ))
  }

  depth_top <- prof_input[[depth_top_col]]
  depth_bottom <- prof_input[[depth_bottom_col]]
  value <- prof_input[[value_col]]

  # The profile should start at 0 cm
  # (stock_bg_possible already enforces it, but just to make sure)

  if (min(depth_top, na.rm = TRUE) != 0) {
    rlang::abort(paste0(
      "The minimum top depth in `prof_input` is not 0. ",
      "Please make sure that the profile starts at the soil ",
      "surface (0 cm)."
    ))
  }

  # Data range depths (until bottom of observations)

  depths <- seq(min(depth_top) + 1, max(depth_bottom), by = 1)

  est_1cm <- rep(NA_real_, length(depths))

  # Step profile within horizons
  for (i in seq_along(value)) {
    est_1cm[
      depths > depth_top[i] &
        depths <= depth_bottom[i]
    ] <- value[i]
  }

  # Detect and interpolate gaps

  # Layer index right above gap
  gap_layers <- which(
    depth_top[-1] > depth_bottom[-length(depth_bottom)]
  )

  for (i in gap_layers) {
    gap_depths <- depths[
      depths > depth_bottom[i] &
        # "<=" instead of "<" because the earlier code assigns the value for
        # a given layer (e.g. 10 - 20 cm) to the depth range (11 - 20 cm),
        # i.e. the top of the layer is excluded from the assignment, and we
        # therefore need to include it here for the interpolation
        depths <= depth_top[i + 1]
    ]

    est_1cm[match(gap_depths, depths)] <-
      approx(
        x = c(
          depth_bottom[i],
          # + 1 because of the reason explained above,
          # i.e. the top of the layer is excluded from the assignment
          # (otherwise, the value of the layer below would be assigned
          # to [thickness + 1] depths)
          depth_top[i + 1] + 1
        ),
        y = c(value[i], value[i + 1]),
        xout = gap_depths
      )$y
  }

  # Extrapolation here is basically LOCF (lowest non-NA value)

  profile <- spline(
    x = est_1cm,
    y = NULL,
    method = "natural",
    xout = seq_len(max_depth)
  )$y

  # Truncate by 0 (just in case)

  profile <- pmax(profile, 0)

  list(
    profile = profile,
    rmse_rel = NA_real_,
    method = "step"
  )
} # End of 'soil_step()'


#' Fit a mass-preserving spline (with extrapolation) to soil profile data
#'
#' @param prof_input Dataframe with one row per layer, containing at least
#'   three columns: upper depth (in cm) lower depth (in cm), and measured value.
#'   Optionally, a column with the limit of quantification (LOQ) for the
#'   variable of interest can be provided. The dataframe should be sorted by
#'   depth (top to bottom) and should not contain any overlapping layers.
#' @param max_depth Maximum depth (in cm) to which the profile should be
#'   extrapolated. The output profile will be a numeric vector of length
#'   max_depth.
#' @param depth_top_col Name of the column in prof_input with the upper depth
#'   of each layer (in cm)
#' @param depth_bottom_col Name of the column in prof_input with the lower depth
#'   of each layer (in cm)
#' @param value_col Name of the column in prof_input with the measured value
#'   (e.g. concentration, bulk density, etc)
#' @param loq Optional limit of quantification (LOQ) for the variable of
#'   interest. If character, it is assumed to represent the name of a column
#'   in prof_input. If a single numeric value, it is assumed to be a single
#'   value for all layers. If a numeric vector, it is assumed to represent
#'   a profile per cm depth, i.e. the output of soil_step(). Half of the LOQ
#'   is used as the minimum bound to truncate the final spline. If NULL,
#'   output splines will be truncated at 0, i.e. negative values will be set to
#'   0.
#' @param min_value Lower truncation value (passed to
#'   `mpspline2::mpspline_one()`) used when `loq` is not a single numeric
#'   value. Ignored if `loq` is a single numeric (in which case `0.5 * loq`
#'   is used instead). Default: `0`. Note: truncation in
#'   `mpspline2::mpspline_one()` is applied after fitting the spline.
#' @param max_value Upper truncation value (passed to
#'   `mpspline2::mpspline_one()`). Default: `1000`. Note: truncation in
#'   `mpspline2::mpspline_one()` is applied after fitting the spline.
#' @param lam Smoothing parameter for the mass-preserving spline. Default:
#'   `0.1`. More flexible (i.e. following observations more closely) if lower;
#'   less responsive to observations (with a risk of being less mass-preserving,
#'   with a higher RMSE) if higher.
#' @param profile_id Optional profile identifier (character) to be passed to
#'  `mpspline2::mpspline_one()` (useful for debugging). If NULL, a value
#'  "NA" is used.
#' @return A list with the following elements:
#'   \describe{
#'   \item{profile}{Numeric vector of length max_depth with the fitted profile
#'   (splined profile with extrapolation).}
#'   \item{rmse_rel}{Relative root mean square error (normalised by the mean of
#'   the mpspline output) of the fitted profile using mpspline_one.}
#'   \item{method}{The method used to fit the profile ("mpspline").}
#'   }
#' @importFrom mpspline2 mpspline_one
#' @importFrom stats na.omit spline
#' @noRd
#'
# nolint start: cyclocomp_linter.
soil_spline <- function(
  prof_input,
  max_depth,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  value_col = "value",
  loq = NULL,
  min_value = 0,
  max_value = 1000,
  lam = 0.1,
  profile_id = NULL
) {
  # To make sure: remove any NA records
  prof_input <- prof_input[!is.na(prof_input[[value_col]]), ]

  # Define vlow based on loq (if a single numeric)

  if (!is.null(loq) && is.numeric(loq) && length(loq) == 1) {
    vlow <- 0.5 * loq # TODO: randomise this between 0 and loq?
  } else if (!is.null(min_value) && !is.na(min_value)) {
    vlow <- min_value
  } else {
    vlow <- -Inf # Default vlow in mpspline_one is 0, this allows negative
    # values if ever needed
  }

  vhigh <- if (!is.null(max_value) && !is.na(max_value)) max_value else Inf

  # Fit mass-preserving spline
  # (until the bottom of the observations)

  id <- if (!is.null(profile_id)) {
    profile_id
  } else {
    "NA"
  }

  fit <- mpspline2::mpspline_one(
    site = data.frame(
      id = id,
      prof_input[c(
        depth_top_col,
        depth_bottom_col,
        value_col
      )]
    ),
    var_name = value_col,
    lam = lam,
    vlow = vlow,
    vhigh = vhigh
  )

  # Calculate relative RMSE from mass-preserving spline fit

  rmse_rel <- as.numeric(fit$est_err[1]) / mean(fit$est_1cm, na.rm = TRUE)

  # Extrapolate to max_depth using natural spline

  if (length(na.omit(fit$est_1cm)) < max_depth) {
    profile <- spline(
      x = fit$est_1cm,
      y = NULL,
      method = "natural",
      xout = seq_len(max_depth)
    )$y
  } else {
    profile <- fit$est_1cm[seq_len(max_depth)]
  }

  # Apply LOQ truncation after spline fitting
  # (if LOQ is a vector or column)

  if (
    !is.null(loq) &&
      is.character(loq)
  ) {
    # Case 1: loq refers to column name in prof_input

    if (!loq %in% names(prof_input)) {
      rlang::abort(paste0(
        "`loq` does not match ",
        "any column name in `prof_input`."
      ))
    }

    loq_profile <- soil_step(
      prof_input = prof_input,
      max_depth = max_depth,
      depth_top_col = depth_top_col,
      depth_bottom_col = depth_bottom_col,
      value_col = loq
    )$profile

    profile <- ifelse(
      profile < loq_profile,
      0.5 * loq_profile,
      profile
    )
  } else if (!is.null(loq) && is.numeric(loq) && length(loq) > 1) {
    # Case 2: loq is a numeric vector covering the depth profile

    if (length(loq) < max_depth) {
      rlang::abort(paste0(
        "`loq` must be a single numeric value or a numeric ",
        "vector of length equal to or higher than ",
        "`max_depth`."
      ))
    }

    profile <- ifelse(
      profile < loq[seq_len(max_depth)],
      0.5 * loq[seq_len(max_depth)],
      profile
    )
  }

  # Just in case (so that the extrapolated tail also respects vlow / vhigh)
  profile <- pmax(pmin(profile, vhigh), vlow)

  list(
    profile = profile,
    rmse_rel = rmse_rel,
    method = "mpspline"
  )
} # End of 'soil_spline()'
# nolint end

#' Integrate one depth compartment's stock and companion variables from an
#' already-fitted per-cm profile
#'
#' Sums an already-fitted per-cm profile (from `soil_step()` or `soil_spline()`,
#' via `integrate_stock_profile()`) over one depth compartment, capping the
#' requested depth range against the profile's actual achieved depth (e.g.
#' a shallow bedrock), so a compartment extending past the achieved
#' depth returns a stock of `0` for the unreached portion, rather than erroring
#' or silently returning `NA`.
#'
#' There are two mutually exclusive modes, controlled by `incl_forest_floor`:
#' \describe{
#'   \item{`incl_forest_floor = TRUE`}{Returns only `stock` (the
#'     below-ground integral, if any depth range is given, plus
#'     `stock_forest_floor`). The companion variables (`mass_fine_earth`,
#'     `vol_fine_earth`, `conc`, `density_fine_earth`) are not computed, to
#'     avoid redundancy with the matching below-ground-only compartment.}
#'   \item{`incl_forest_floor = FALSE`}{Returns `stock` for the below-ground
#'     range alone, plus the other companion variables (`mass_fine_earth`,
#'     `vol_fine_earth`, `conc` and `density_fine_earth`), each derived from
#'     the corresponding profile integrated over the same (capped) depth
#'     range.}
#' }
#'
#' @param profile Numeric vector: the fitted per-cm total-soil element
#'   density profile (from `integrate_stock_profile()`), or `0`/`NULL` for
#'   a profile that is known-zero versus not computable, respectively.
#' @param profile_fine_earth,profile_fine_earth_vol Numeric vectors: the
#'   fitted per-cm fine-earth mass and fine-earth volume-fraction profiles.
#'   Expected `0`/`NULL` when `profile` is, respectively.
#' @param stock_forest_floor Single numeric: the (already-integrated)
#'   forest floor stock, needed when `incl_forest_floor = TRUE`.
#' @param mass_forest_floor Single numeric: the (already-integrated) forest
#'   floor fine-earth mass, needed when the compartment consists only of the
#'   forest floor.
#' @param incl_forest_floor Logical; see Description.
#' @param below_ground_depth_top,below_ground_depth_bottom Single numerics:
#'   the compartment's nominal (plumb-vertical, i.e. slope-corrected) target
#'   depth range (in cm) to integrate between. May exceed the profile's achieved
#'   depth (see Description). `NA`/`NULL`/`0` (top/bottom) is treated as
#'   "no below-ground range requested" - only valid when
#'   `incl_forest_floor = TRUE`.
#' @param unit_convert_factor Named list of unit-conversion factors (see
#'   `calc_stocks()`). Required (and only used) when
#'   `incl_forest_floor = FALSE` or when no below-ground range is requested
#'   for the `conc`/ `vol_fine_earth` / `density_fine_earth` calculations.
#' @param depth_cap Single number: the real-valued (not rounded) depth in cm
#'   (vertical) below which there is no soil to integrate: bedrock depth, a
#'   draw of it, or an equivalent-soil-mass depth, whichever is smaller. The
#'   per-cm profile always has whole cm, so without this the last cm would be
#'   counted in full. Default `Inf` (no cap besides the profile length).
#' @param depth_cap_esm Single number: the real-valued (not rounded) equivalent-
#'   soil-mass depth in cm. Default `Inf` (no cap besides the profile length).
#'
#' @return A list. When `incl_forest_floor = TRUE`: a single element
#'   `stock`. When `incl_forest_floor = FALSE`: elements `stock`,
#'   `mass_fine_earth`, `vol_fine_earth`, `conc`, `density_fine_earth`.
#' @noRd
# nolint start: cyclocomp_linter.
calc_compartment <- function(
  profile = NULL,
  profile_fine_earth = NULL,
  profile_fine_earth_vol = NULL,
  stock_forest_floor = 0,
  mass_forest_floor = 0,
  incl_forest_floor = FALSE,
  below_ground_depth_top = NULL,
  below_ground_depth_bottom = NULL,
  unit_convert_factor = NULL,
  depth_cap = Inf,
  depth_cap_esm = Inf
) {
  # In case incl_forest_floor is TRUE and incl_below_ground FALSE,
  # only "stock", "mass" and "conc" are returned. It does not make sense
  # to return the element density in the forest floor, as differences
  # can reflect uncertainties in the measurement of the forest floor thickness,
  # while the primary focus in the field is to quantify the forest floor mass.

  # In case incl_forest_floor is TRUE and incl_below_ground also TRUE,
  # only return "stock" (incl. forest floor). It does not make sense to
  # include other variables like "conc", as it would mix two different
  # materials and therefore mostly reflect the relative thicknesses of the
  # two compartments.

  # Should below-ground be included?

  incl_below_ground <- !(
    # depth_top and depth_bottom either both NULL, NA or 0
    # (NULL first: is.na(NULL) has length 0)
    ((is.null(below_ground_depth_top) &&
        is.null(below_ground_depth_bottom)) ||
       (isTRUE(is.na(below_ground_depth_top)) &&
          isTRUE(is.na(below_ground_depth_bottom))) ||
       (identical(below_ground_depth_top, 0) &&
          identical(below_ground_depth_bottom, 0)))
  )

  # Make sure either below_ground or forest_floor is requested

  if (!incl_below_ground && !incl_forest_floor) {
    rlang::abort(paste0(
      "Either a below-ground range must be provided ",
      "or `incl_forest_floor` must be TRUE."
    ))
  }

  # Make sure there is a gap between the below-ground target depths

  if (
    incl_below_ground &&
      below_ground_depth_bottom <= below_ground_depth_top
  ) {
    rlang::abort(paste0(
      "`below_ground_depth_bottom` must be greater than ",
      "`below_ground_depth_top`."
    ))
  }

  ## Case: forest floor-only / below-ground 0 ----

  if (
    identical(profile, 0) ||
      # for "_forest_floor": only forest floor stock, mass and conc wanted
      !incl_below_ground
  ) {
    if (
      incl_below_ground &&
        (!identical(profile_fine_earth, 0) ||
           !identical(profile_fine_earth_vol, 0))
    ) {
      rlang::abort(paste0(
        "If `profile` is 0, then `profile_fine_earth` and ",
        "`profile_fine_earth_vol` are also expected ",
        "to be 0."
      ))
    }

    if (incl_forest_floor && !incl_below_ground) {
      if (is.null(unit_convert_factor)) {
        rlang::abort(paste0(
          "`unit_convert_factor` must be provided if ",
          "the below-ground compartment is not meant ",
          " to be included in the calculation."
        ))
      }

      # Only return "stock", "mass" and "conc"

      conc_forest_floor <-
        (stock_forest_floor / unit_convert_factor[["stock_layer"]]) /
        (mass_forest_floor / unit_convert_factor[["areal_mass_output"]])

      return(list(
        stock = stock_forest_floor,
        mass_fine_earth = mass_forest_floor,
        conc = conc_forest_floor
      ))
    } else if (incl_forest_floor && incl_below_ground) {
      # Only return "stock"

      return(list(
        stock = stock_forest_floor
      ))
    } else {
      # Case: incl_forest_floor is FALSE

      return(list(
        stock = 0,
        mass_fine_earth = 0,
        vol_fine_earth = 0,
        conc = NA_real_,
        density_fine_earth = NA_real_
      ))
    }
  } # End of 'case: below-ground 0'

  ## Case: below-ground NA ----

  if (identical(profile, NULL)) {
    if (
      !identical(profile_fine_earth, NULL) ||
        !identical(profile_fine_earth_vol, NULL)
    ) {
      rlang::abort(paste0(
        "If `profile` is NULL, then `profile_fine_earth` ",
        "and `profile_fine_earth_vol` are also expected ",
        "to be NULL."
      ))
    }

    # incl_forest_floor && !incl_below_ground is handled above
    # so won't occur here

    if (incl_forest_floor) {
      # Only return "stock"

      return(list(
        stock = NA_real_
      ))
    } else {
      return(list(
        stock = NA_real_,
        mass_fine_earth = NA_real_,
        vol_fine_earth = NA_real_,
        conc = NA_real_,
        density_fine_earth = NA_real_
      ))
    }
  } # End of 'case: below-ground NA'

  ## Below-ground ----

  # From now on, we deal with compartments that include below-ground soil
  # and for which the below-ground profile is not 0 or NULL.

  # Achieved depth (bedrock depth) is implicit in profile length
  # (soil_step()/soil_spline() always return a vector of exactly max_depth cm)
  # Note: max_depth (and thus achieved_depth) are ceiling(depth_bedrock_point)
  # or ceiling(depth_bedrock_point), i.e. slightly higher than the actual
  # bedrock depth if not integer. This will be corrected for using depth_cap
  # and cm_weights below.

  achieved_depth <- length(profile)

  depth_top_capped <- pmin(below_ground_depth_top, achieved_depth, depth_cap)
  depth_bottom_capped <- pmin(
    below_ground_depth_bottom,
    achieved_depth,
    depth_cap
  )

  zone_bottom <- pmin(below_ground_depth_bottom, depth_cap_esm)
  zone_thickness <- zone_bottom - below_ground_depth_top

  if (depth_bottom_capped == depth_top_capped) {
    # This compartment sits entirely at/below the achieved (bedrock) depth,
    # so there is genuinely no soil there. This is a real, known 0 (not a
    # missing-data NA) since we are certain bedrock occupies that range.

    return(list(
      stock = 0,
      mass_fine_earth = 0,
      vol_fine_earth = 0,
      conc = NA_real_,
      density_fine_earth = NA_real_
    ))
  }

  cm_weights <- function(n_cm, depth_top, depth_bottom) {
    lower <- seq_len(n_cm) - 1
    upper <- seq_len(n_cm)

    pmax(pmin(upper, depth_bottom) - pmax(lower, depth_top), 0)
  }

  w <- cm_weights(length(profile), depth_top_capped, depth_bottom_capped)

  # Integrate stock

  stock <- sum(profile * w)

  if (incl_forest_floor) {
    stock <- stock + stock_forest_floor

    # Only return "stock" (incl. forest floor) and not the other variables

    return(list(
      stock = stock
    ))

    # incl_forest_floor && !incl_below_ground is handled above
    # so won't occur here
  }

  # Calculate other below-ground-only variables

  # Make sure all necessary input data are available

  if (is.null(unit_convert_factor)) {
    rlang::abort(paste0(
      "`unit_convert_factor` must be provided if ",
      "`incl_forest_floor` is FALSE."
    ))
  }

  # Stock of fine earth (below-ground)
  # Same unit as stocks, unless specified otherwise in
  # the unit convert factor in `unit_convert_factor[["bulk_density_per_cm"]]`

  mass_fine_earth <- sum(profile_fine_earth * w)

  # Volume fraction of fine earth (below-ground) (0-1)

  fine_earth_thickness <- sum(profile_fine_earth_vol * w)

  vol_fine_earth <- if (zone_thickness > 0) {
    pmin(
      fine_earth_thickness /
        # Target depth range
        (zone_thickness * unit_convert_factor[["coarse_fragment_vol"]]),
      # Cap at a maximum of 1 or 100 vol%
      1 / unit_convert_factor[["coarse_fragment_vol"]]
    )
  } else {
    # compartment lies entirely below the ESM depth: not reached
    NA_real_
  }

  # Plot-representative element concentration in fine earth
  # This is a plot-representative measure for the soil element (e.g. SOC)
  # that represents effects on element concentration, while ignoring effects
  # on bulk density as well as voids filled by coarse fragments (and the
  # uncertainty therein)

  # Unit: original unit of element concentration
  # e.g. for SOC in g C kg-1, the unit of conc is g C kg-1

  # In order to convert mass_fine_earth to the original bulk density
  # unit, a factor of 1 / (x * unit_convert_factor[["bulk_density_per_cm"]])
  # must be used (x is the maximum depth, because of the integration of
  # "per-cm" values over x cm).

  # Divide by x * unit_convert_factor[["bulk_density_per_cm"]]

  # In order to convert stock_below_ground to the original element
  # concentration unit:

  # Divide by x * unit_convert_factor[["density_per_cm"]]

  # Factors "x" cancel out in the ratio.

  # First make sure that the denominator is > 0

  if (mass_fine_earth == 0) {
    rlang::warn(paste0(
      "Denominator `mass_fine_earth` is 0. ",
      "This should not happen."
    ))

    conc_plot <- NA_real_
  } else {
    conc_plot <-
      (stock / unit_convert_factor[["density_per_cm"]]) /
      (mass_fine_earth / unit_convert_factor[["bulk_density_per_cm"]])
  }

  # Plot-representative element density in fine earth
  # This is a plot-representative measure for the soil element (e.g. SOC)
  # that combines effects on element concentration and bulk density,
  # while ignoring voids filled by coarse fragments (and the uncertainty
  # therein)

  # Unit: 1e-3 * mass unit of the stock unit
  # e.g. for SOC in Mg C ha-1, the unit of density_fine_earth is
  # "1e-3 * Mg [ha-1]" (= kg m-3)
  # e.g. 48 Mg C ha-1 in 109 cm depth (total soil) with a vol% fine earth of
  # 43 vol% corresponds to 48 Mg C per 4687 m3 of fine earth (1e4 m2 * 1.09 m
  # * 0.43), i.e. 10.24 kg C m-3 of fine earth
  # For a stock_unit in "kg ha-1" (e.g. kg P ha-1), the unit of
  # density_fine_earth is "1e-3 * kg [ha-1]" (= g m-3)

  # First make sure that the denominator is > 0

  if (fine_earth_thickness == 0) {
    rlang::warn(paste0(
      "Denominator `fine_earth_thickness` is 0. ",
      "This should not happen."
    ))

    density_fine_earth <- NA_real_
  } else {
    density_fine_earth <-
      stock *
      1e3 /
      (unit_convert_factor[["output_area_to_m2"]] * fine_earth_thickness * 1e-2)
  }

  list(
    stock = stock,
    mass_fine_earth = mass_fine_earth,
    vol_fine_earth = vol_fine_earth,
    conc = conc_plot,
    density_fine_earth = density_fine_earth
  )
} # End of 'calc_compartment()'
# nolint end

#' Fit depth profiles and integrate stocks for one profile, for every
#' requested depth compartment
#'
#' This function is the shared computational core used identically by the
#' central point-estimate path and by every individual Monte Carlo iteration
#' in `calc_stock_profile()`: fits per-cm profiles (hereafter also called
#' "spline" regardless of the fitting method) of fine-earth element density,
#' fine-earth bulk density, and coarse fragment content (via `soil_spline()` or
#' `soil_step()`, depending on `should_use_spline`); combines them into a
#' total-soil element density spline (by multiplying the fine-earth element
#' density spline with (1 - coarse fragment content spline), and fine-earth
#' mass and volume profiles; and integrates each over every depth compartment
#' requested in `depth_compartments_vert` via `calc_compartment()`.
#' Also derives `topsoil_frac_below_ground` and
#' `forest_floor_to_topsoil_ratio` when the relevant compartments are present.
#'
#' @param depth_compartments_vert Data frame of depth compartments to
#'   integrate, with columns `name`, `incl_forest_floor`, `depth_top`,
#'   `depth_bottom` (already converted to plumb-vertical cm for this
#'   profile's slope - see `calc_stock_profile()`). Passed through to
#'   `calc_compartment()` once per row (i.e. once per depth compartment).
#' @param depth_top,depth_bottom Numeric vectors, below-ground layer depths
#'   (vertical, cm) for the layers being fitted.
#' @param density_fine_earth_layer Numeric vector, one value per
#'   below-ground layer: fine-earth element density (already unit-converted,
#'   pre-coarse-fragment-correction). For gap-filled layers, this is the
#'   directly gap-filled value; otherwise `conc * bulk_density`.
#' @param coarse_frag Numeric vector, one value per below-ground layer, in
#'   its native unit (e.g. vol%) - converted internally via
#'   `unit_convert_factor[["coarse_fragment_vol"]]`.
#' @param bulk_den Numeric vector, one value per below-ground layer: bulk
#'   density (native unit; may contain `NA` for layers where only
#'   `density_fine_earth_layer` was gap-filled; therefore, bulk density may be
#'   excluded from `soil_spline()` even if `should_use_spline` is TRUE, via
#'   the `>= 2` non-`NA` guard, see function body; `NA` layers are dropped by
#'   `soil_step()`).
#' @param max_depth Single numeric: the lower integration depth (cm) (i.e.
#'   the achieved bedrock depth; point estimate or one Monte Carlo draw).
#' @param should_use_spline Logical indicating whether mass-preserving splines
#'   should be fitted (TRUE) or rather step profiles (FALSE), decided once per
#'   profile (not per Monte Carlo draw) by `calc_stock_profile()` - see that
#'   function for the decision rule.
#' @param density_loq_profile Optional numeric vector (per-cm LOQ profile
#'   for `density_fine_earth_layer`, below-ground only), passed through to
#'   `soil_spline()`.
#' @param stock_layer_forest_floor Numeric vector, one value per forest
#'   floor layer: that layer's already-computed stock (`conc * areal_mass`,
#'   unit-converted). `NULL` if no or unknown forest floor.
#' @param areal_mass_forest_floor Numeric vector, one value per forest floor
#'   layer: that layer's areal mass (in the output stock unit). `NULL` if no
#'   or unknown forest floor.
#' @param depth_top_forest_floor Numeric vector of forest floor layers'
#'   upper depths (negative cm), used to build the cumulative-stock-based
#'   per-cm forest floor profile for visualisation. `NULL` or all-`NA` skips
#'   this (the forest floor stock is still computed; but the per-cm
#'   profile is omitted).
#' @param unit_convert_factor Named list of unit-conversion factors (see
#'   `calc_stocks()`); keys used here include `"bulk_density_per_cm"` and
#'   `"coarse_fragment_vol"`. Passed through to `calc_compartment()`.
#' @param stock_bg_possible,stock_ff_possible Logical, decided once per
#'   profile by `calc_stock_profile()`: whether there is sufficient
#'   below-ground / forest floor data to derive a stock at all (as opposed
#'   to returning `NA`). See `calc_stock_profile()` for the criteria.
#' @param has_forest_floor Logical indicating whether the profile has a
#'   forest floor.
#' @param depth_cap Single number: the real-valued (not rounded) depth in cm
#'   (vertical) below which there is no soil to integrate: bedrock depth, a
#'   draw of it, or an equivalent-soil-mass depth, whichever is smaller. The
#'   per-cm profile always has whole cm, so without this the last cm would be
#'   counted in full. Default `Inf` (no cap besides the profile length).
#' @param depth_cap_esm Single number: the real-valued (not rounded) equivalent-
#'   soil-mass depth in cm. Default `Inf` (no cap besides the profile length).
#' @param profile_id Optional profile identifier (character) to be passed to
#'  `soil_spline()` and `mpspline2::mpspline_one()` (useful for debugging).
#'  If NULL, a value "NA" is used.
#'
#' @return A named list: one element per compartment named in
#'   `depth_compartments_vert$name` (each itself a list, see
#'   `calc_compartment()`'s return value), plus `profile_below_ground`
#'   (the fitted per-cm total-soil density profile, or `NULL`),
#'   `profile_forest_floor` (the fitted per-cm forest floor profile, or
#'   `NULL`), `rmse_rel`, `method` (`"mpspline"` or `"step"`), and, where
#'   applicable, `topsoil_frac_below_ground` and
#'   `forest_floor_to_topsoil_ratio`.
#'
#' @importFrom stats approx
#' @noRd
# nolint start: cyclocomp_linter.
integrate_stock_profile <- function(
  depth_compartments_vert,
  depth_top = NULL,
  depth_bottom = NULL,
  density_fine_earth_layer = NULL,
  coarse_frag = NULL,
  bulk_den = NULL,
  max_depth = NULL,
  should_use_spline = FALSE,
  density_loq_profile = NULL,
  stock_layer_forest_floor = NULL,
  areal_mass_forest_floor = NULL,
  depth_top_forest_floor = NULL,
  unit_convert_factor = NULL,
  stock_bg_possible = FALSE,
  stock_ff_possible = FALSE,
  has_forest_floor = FALSE,
  depth_cap = Inf,
  depth_cap_esm = Inf,
  profile_id = NULL
) {
  # Below-ground ----

  if (length(density_fine_earth_layer) > 0 && stock_bg_possible) {
    ## Fit depth profiles per cm (e.g. splines) ----

    # Note: length() simultaneously excludes both NULL and numeric(0)

    prof_dens <- data.frame(
      depth_top = depth_top,
      depth_bottom = depth_bottom,
      value = density_fine_earth_layer
    )

    prof_cf <- data.frame(
      depth_top = depth_top,
      depth_bottom = depth_bottom,
      value = coarse_frag
    )

    # In order to calculate the stock of fine earth
    prof_bd <- data.frame(
      depth_top = depth_top,
      depth_bottom = depth_bottom,
      value = bulk_den *
        unit_convert_factor[["bulk_density_per_cm"]]
    )

    if (should_use_spline) {
      fit_dens <-
        soil_spline(
          prof_input = prof_dens,
          max_depth = max_depth,
          loq = density_loq_profile,
          profile_id = profile_id,
          max_value = 1000 *
            2650 *
            unit_convert_factor[["g_per_m3_to_stock_unit_per_cm"]]
        )

      fit_cf <- soil_spline(
        prof_input = prof_cf,
        max_depth = max_depth,
        loq = NULL,
        # Cap at 0.98: at least a little fine earth must
        # remain. Only depth_bedrock controls the absence
        # of fine earth
        max_value = 0.98 /
          unit_convert_factor[["coarse_fragment_vol"]],
        profile_id = profile_id
      )
    } else {
      fit_dens <- soil_step(prof_input = prof_dens, max_depth = max_depth)

      # Same rule as in soil_spline(): values below the LOQ become 0.5 * LOQ
      if (!is.null(density_loq_profile)) {
        loq_cm <- density_loq_profile[seq_along(fit_dens$profile)]

        fit_dens$profile <- ifelse(
          !is.na(loq_cm) & fit_dens$profile < loq_cm,
          0.5 * loq_cm,
          fit_dens$profile
        )
      }

      fit_cf <- soil_step(prof_input = prof_cf, max_depth = max_depth)
    }

    # Bulk density:
    # be more strict for the use of soil_spline because there may be NAs for
    # layers for which only the density of the element was gap-filled in the
    # subsoil.
    # (soil_step() drops those)

    if (should_use_spline && length(which(!is.na(prof_bd$value))) >= 2) {
      fit_bd <- soil_spline(
        prof_input = prof_bd,
        max_depth = max_depth,
        # This is also the minimum of the bulk density
        # pedotransfer functions:
        min_value = 1 *
          1e3 *
          unit_convert_factor[["g_per_m3_to_stock_unit_per_cm"]],
        max_value = 2650 *
          1e3 *
          unit_convert_factor[["g_per_m3_to_stock_unit_per_cm"]],
        profile_id = profile_id
      )
    } else {
      fit_bd <- soil_step(prof_input = prof_bd, max_depth = max_depth)
    }

    ## Final below-ground vectors ----

    # For the below-ground element stock
    profile <- fit_dens$profile *
      (1 - fit_cf$profile * unit_convert_factor[["coarse_fragment_vol"]])

    # For the below-ground fine earth stock
    profile_fine_earth <- fit_bd$profile *
      (1 - fit_cf$profile * unit_convert_factor[["coarse_fragment_vol"]])
    # This is a useful variable to derive, for example, the plot-representative
    # element concentration from the element stock
    # This is also valuable for the "equivalent soil mass" approach
    # (at present not implemented)

    # For the vol% fine earth
    profile_fine_earth_vol <-
      (1 - fit_cf$profile * unit_convert_factor[["coarse_fragment_vol"]])

    ## Other vars for output ----

    rmse_rel <- fit_dens$rmse_rel
    method <- fit_dens$method
  } else if (
    (length(density_fine_earth_layer) > 0 && !stock_bg_possible) ||
      (length(density_fine_earth_layer) == 0 && max_depth > 1)
  ) {
    # If any below-ground layers but not enough information to derive a stock,
    # or if no below-ground layers but the depth_stock is > 1,
    # return NA for below-ground stocks

    profile <- NULL
    profile_fine_earth <- NULL
    profile_fine_earth_vol <- NULL

    rmse_rel <- NA_real_
    method <- NA_character_
  } else {
    # If no below-ground layers,
    # return 0 for below-ground stocks

    profile <- 0
    profile_fine_earth <- 0
    profile_fine_earth_vol <- 0

    rmse_rel <- NA_real_
    method <- NA_character_
  }

  # Forest floor ----

  if (
    has_forest_floor &&
      stock_ff_possible &&
      length(stock_layer_forest_floor) > 0
  ) {
    stock_forest_floor <- sum(stock_layer_forest_floor)
    mass_forest_floor <- sum(areal_mass_forest_floor) # In output stock unit

    if (
      length(depth_top_forest_floor) > 0 &&
        all(!is.na(depth_top_forest_floor))
    ) {
      # Cumulative forest floor stock as a function of cumulative forest floor
      # depth from the 0-cm line upwards (for visualisation purposes)

      cumsum_curve <- approx(
        x = c(0, rev(abs(depth_top_forest_floor))),
        y = c(0, cumsum(rev(stock_layer_forest_floor))),
        xout = seq(0, ceiling(max(abs(depth_top_forest_floor)))),
        method = "linear",
        rule = 2
      )$y

      # Derive the per-cm profile from the cumulative curve (derivative)

      profile_forest_floor <- diff(cumsum_curve)
    } else {
      profile_forest_floor <- NULL
    }
  } else if (has_forest_floor && !stock_ff_possible) {
    # If any forest floor layers but not enough information to derive a stock,
    # return NA for forest floor stocks

    stock_forest_floor <- NA_real_
    mass_forest_floor <- NA_real_
    profile_forest_floor <- NULL
  } else {
    # If no forest floor layers,
    # return 0 for forest floor stocks

    stock_forest_floor <- 0
    mass_forest_floor <- 0
    profile_forest_floor <- NULL
  } # End of forest floor

  # Integrate stocks for the specified compartments ----

  compartment_results <- list()

  for (i in seq_len(nrow(depth_compartments_vert))) {
    comp <- depth_compartments_vert[i, ]

    compartment_results[[comp$name]] <- calc_compartment(
      profile = profile,
      profile_fine_earth = profile_fine_earth,
      profile_fine_earth_vol = profile_fine_earth_vol,
      stock_forest_floor = stock_forest_floor,
      mass_forest_floor = mass_forest_floor,
      incl_forest_floor = comp$incl_forest_floor,
      below_ground_depth_top = comp$depth_top,
      below_ground_depth_bottom = comp$depth_bottom,
      unit_convert_factor = unit_convert_factor,
      depth_cap = depth_cap,
      depth_cap_esm = depth_cap_esm
    )
  } # End of loop depth compartments

  out <- list(
    compartments = compartment_results,
    profile_below_ground = if (identical(profile, 0)) NULL else profile,
    profile_fine_earth_below_ground = if (identical(profile_fine_earth, 0)) {
      NULL
    } else {
      profile_fine_earth
    },
    profile_forest_floor = profile_forest_floor,
    rmse_rel = rmse_rel,
    method = method
  )

  if (
    all(
      c("below_ground", "below_ground_topsoil") %in%
        names(out$compartments)
    )
  ) {
    val_bg <- out$compartments$below_ground$stock
    val_bg_top <- out$compartments$below_ground_topsoil$stock

    out$topsoil_frac_below_ground <-
      if (!is.na(val_bg) && val_bg > 0) {
        val_bg_top / val_bg
      } else {
        NA_real_
      }
  }

  if (
    all(
      c("forest_floor", "below_ground_topsoil") %in%
        names(out$compartments)
    )
  ) {
    val_ff_stock <- out$compartments$forest_floor$stock
    val_bg_top <- out$compartments$below_ground_topsoil$stock

    out$forest_floor_to_topsoil_ratio <-
      if (
        !is.na(val_ff_stock) &&
        !is.na(val_bg_top) &&
        val_bg_top > 0
      ) {
        val_ff_stock / val_bg_top
      } else {
        NA_real_
      }
  }

  return(out)
} # End of 'integrate_stock_profile()'
# nolint end
