#' Find the depth interval(s) within `[target_top, target_bottom]` not covered
#' by any existing `[depth_top, depth_bottom]` layer
#'
#' @param depth_top,depth_bottom Numeric vectors of existing layer depth
#'   boundaries (same length). Rows with `NA` in either are ignored.
#' @param target_top,target_bottom Single numeric values - the target depth
#'   range to check for coverage.
#' @param add_rel_gap_thickness Logical indicating whether the relative
#'   thickness of the gap relative to the thickness of any overlying non-NA
#'   layers needs to be attached to the output.
#' @return A list of numeric `c(gap_top, gap_bottom, rel_gap_thickness)` or
#'   `c(gap_top, gap_bottom)` combinations (possibly empty).
#' @noRd
#'
find_missing_depth_range <- function(
  depth_top,
  depth_bottom,
  target_top,
  target_bottom,
  add_rel_gap_thickness = TRUE
) {
  # Target depth range partly covered by depth layer with observations?
  keep <- !is.na(depth_top) &
    !is.na(depth_bottom) &
    depth_bottom > target_top &
    depth_top < target_bottom

  # Top and bottom of the observation depth ranges falling
  # within the target depth range
  top <- pmax(depth_top[keep], target_top)
  bottom <- pmin(depth_bottom[keep], target_bottom)

  # Below-ground thicknesses
  if (add_rel_gap_thickness) {
    thicknesses <- pmax(0, depth_bottom) - pmax(0, depth_top)
  }

  # If target depth range falls completely outside observations
  if (length(top) == 0) {
    if (add_rel_gap_thickness) {
      return(list(c(
        target_top,
        target_bottom,
        # Relative thickness of gap relative to
        # overlying (non-NA) observations
        (target_bottom - target_top) /
          sum(
            thicknesses[depth_bottom <= target_top],
            # For example for NA forest floor depths
            na.rm = TRUE
          )
      )))
    } else {
      return(list(c(target_top, target_bottom)))
    }
  }

  ord <- order(top)
  top <- top[ord]
  bottom <- bottom[ord]

  gaps <- list()
  cursor <- target_top

  for (i in seq_along(top)) {
    if (top[i] > cursor) {
      if (add_rel_gap_thickness) {
        gaps[[length(gaps) + 1]] <- c(
          cursor,
          top[i],
          # Relative thickness of gap relative to
          # overlying (non-NA) observations
          (top[i] - cursor) /
            sum(thicknesses[depth_bottom <= cursor], na.rm = TRUE)
        )
      } else {
        gaps[[length(gaps) + 1]] <- c(cursor, top[i])
      }
    }

    cursor <- max(cursor, bottom[i])
  } # End of 'for i in top'

  if (cursor < target_bottom) {
    if (add_rel_gap_thickness) {
      gaps[[length(gaps) + 1]] <- c(
        cursor,
        target_bottom,
        # Relative thickness of gap relative to
        # overlying (non-NA) observations
        (target_bottom - cursor) /
          sum(thicknesses[depth_bottom <= cursor], na.rm = TRUE)
      )
    } else {
      gaps[[length(gaps) + 1]] <- c(cursor, target_bottom)
    }
  }

  gaps
} # End of 'find_missing_depth_range()'


#' Harmonise a layer-based variable onto a single target depth range.
#'
#' Computes one weighted value for `value` across all source layers that
#' overlap `[target_top, target_bottom]`, weighting each layer by its
#' depth-overlap with the target range and (optionally) a physical weight
#' (fine earth mass or fine earth volume).
#'
#' @param depth_top,depth_bottom numeric vectors of source-layer depth
#'   boundaries (same length as `value`).
#' @param value numeric or character vector to harmonise; NAs will be excluded.
#' @param target_top,target_bottom single numeric values: the depth range
#'   to harmonise onto.
#' @param aggregation_type "numeric" (weighted mean), "numeric_min" (minimum),
#'   "numeric_max" (maximum) or "categorical" (category with the highest
#'   total weight).
#' @param weight_by "fine_earth_mass", "fine_earth_vol", or "vol".
#' @param bulk_density numeric vector, bulk density of the fine earth
#'   (mass fine earth / volume fine earth) per source layer. Required when
#'   `weight_by = "fine_earth_mass"`.
#' @param coarse_frag numeric vector representing volumetric coarse fragment
#'   fraction (0-1; not percentage!) per source layer. Missing values are
#'   treated as 0. Vectors with any value > 1 are assumed to be accidental
#'   percentages and divided by 100.
#' @param coarse_frag_col_unit unit of coarse fragments - one of "vol%" or
#'   "fraction".
#' @param digits optional integer; round numeric results to this many
#'   digits. Default NULL (no rounding).
#' @return A single harmonised value (numeric, or character for
#'   `aggregation_type = "categorical"`); `NA` if the overlapping layers all
#'   have a missing `value`.
#' @family data preparation
#' @importFrom stats weighted.mean
#' @noRd
#'
# nolint start: cyclocomp_linter.
harmonise_to_depth_range <- function(
  depth_top,
  depth_bottom,
  value,
  target_top,
  target_bottom,
  aggregation_type = c("numeric", "numeric_min", "numeric_max", "categorical"),
  weight_by = c("fine_earth_mass", "fine_earth_vol", "vol"),
  bulk_density = NULL,
  coarse_frag = NULL,
  coarse_frag_col_unit = c("vol%", "fraction"),
  digits = NULL
) {
  aggregation_type <- rlang::arg_match(aggregation_type)
  weight_by <- rlang::arg_match(weight_by)
  coarse_frag_col_unit <- rlang::arg_match(coarse_frag_col_unit)

  n <- length(depth_top)

  if (length(depth_bottom) != n || length(value) != n) {
    rlang::abort(paste0(
      "`depth_top`, `depth_bottom`, and `value` ",
      "must all have the same length."
    ))
  }

  rlang::check_number_decimal(target_top)
  rlang::check_number_decimal(target_bottom)

  if (target_bottom <= target_top) {
    rlang::abort("`target_bottom` must be greater than `target_top`.")
  }

  if (weight_by == "fine_earth_mass" && is.null(bulk_density)) {
    rlang::abort(paste0(
      "`bulk_density` is required when ",
      "`weight_by = 'fine_earth_mass'`."
    ))
  }

  if (weight_by %in% c("fine_earth_mass", "fine_earth_vol")) {
    if (is.null(coarse_frag)) {
      rlang::inform(paste0(
        "`coarse_frag` is required when ",
        "`weight_by = 'fine_earth_mass'` or ",
        "`weight_by = 'fine_earth_vol'`. ",
        "Assumed to have no coarse fragments (default)."
      ))

      coarse_frag <- rep(0, n)
    }

    coarse_frag[is.na(coarse_frag)] <- 0

    # Convert to fraction if needed
    if (
      coarse_frag_col_unit == "vol%" ||
        any(coarse_frag > 1)
    ) {
      # accidental %
      coarse_frag <- coarse_frag * 1E-2
    }
  }

  # Overlap of each source layer with the target range (vectorised)
  overlap <-
    pmax(0, pmin(depth_bottom, target_bottom) - pmax(depth_top, target_top))

  if (!any(overlap > 0)) {
    rlang::abort(paste0(
      "No source layer overlaps the target depth range [",
      target_top,
      ", ",
      target_bottom,
      "]."
    ))
  }

  keep <- overlap > 0 & !is.na(value)
  if (!any(keep)) {
    return(NA)
  } # Layers overlap, but all have missing `value`

  # aggregation_type: numeric_min and numeric_max
  # Return the min or max value of the overlapping layers, ignoring weights

  if (aggregation_type == "numeric_min") {
    return(min(value[keep], na.rm = TRUE))
  } else if (aggregation_type == "numeric_max") {
    return(max(value[keep], na.rm = TRUE))
  }

  # Weights ---

  weight <- switch(
    weight_by,
    "vol" = overlap,
    "fine_earth_vol" = overlap * (1 - coarse_frag),
    "fine_earth_mass" = {
      bd_total <- bulk_density * (1 - coarse_frag)
      if (all(is.na(bd_total))) {
        # If no bulk density anywhere -> use fine earth volume
        bd_total <- 1 - coarse_frag
      } else if (any(is.na(bd_total))) {
        # If any (but not all) value is missing: gap-fill with available mean
        bd_total[is.na(bd_total)] <- mean(bd_total, na.rm = TRUE)
      }
      overlap * bd_total
    }
  )

  value <- value[keep]
  weight <- weight[keep]

  if (aggregation_type == "numeric") {
    # Numeric: weighted mean

    result <- stats::weighted.mean(value, weight)
    if (!is.null(digits)) result <- round(result, digits)
  } else {
    # Categorical: take most abundant category

    agg_weight <- tapply(weight, value, sum)
    result <- names(agg_weight)[which.max(agg_weight)]
  }

  result
} # End of 'harmonise_to_depth_range()'
# nolint end

#' Resolve the default weighting basis for a soil variable column.
#'
#' Maps known soil property column names (stripping any trailing \code{_min} or
#' \code{_max} range suffix) to their physically appropriate weighting basis
#' (\code{"fine_earth_mass"}, \code{"fine_earth_vol"}, or \code{"vol"}).
#' Unrecognised column names default to \code{"fine_earth_mass"} with
#' \code{recognised = FALSE}.
#'
#' @param value_col character string naming the soil property column (with or
#'   without a trailing \code{"_min"} / \code{"_max"} suffix).
#'
#' @return a list:
#'   - weight_by: character string, one of \code{"fine_earth_mass"},
#'     \code{"fine_earth_vol"}, or \code{"vol"}
#'   - recognised: logical, TRUE if \code{value_col} (after stripping any
#'     \code{_min}/\code{_max} suffix) matched a known variable, FALSE if the
#'     fallback default was used
#' @noRd
#'
resolve_weight_by <- function(value_col) {
  lookup <- c(
    c_organic_total = "fine_earth_mass",
    n_total = "fine_earth_mass",
    bulk_density = "fine_earth_vol",
    bulk_density_total_soil = "vol",
    coarse_fragment_vol_frac = "vol",
    coarse_fragment_vol = "vol",
    density = "vol",
    density_fine_earth = "fine_earth_vol",
    ph_h2o = "vol",
    ph_cacl2 = "vol"
  )

  # Range columns follow their central column
  key <- sub("_(min|max)$", "", value_col)

  if (key %in% names(lookup)) {
    list(weight_by = unname(lookup[[key]]), recognised = TRUE)
  } else {
    list(weight_by = "fine_earth_mass", recognised = FALSE)
  }
}


#' Data-frame wrapper for harmonise_to_depth_range().
#'
#' Data-frame wrapper for `harmonise_to_depth_range()`. Resolves a default
#' weighting scheme for `value_col` if not explicitly supplied, and extracts
#' the vectors to pass to the core function.
#'
#' @param data data frame with source layer information.
#' @param value_col name of the column in `data` to harmonise.
#' @param target_top,target_bottom single numeric values: the depth range
#'   to harmonise onto.
#' @param aggregation_type "numeric" (weighted mean), "numeric_min" (minimum),
#'   "numeric_max" (maximum) or "categorical" (category with the highest
#'   total weight).
#' @param weight_by one of "fine_earth_mass", "fine_earth_vol", "vol", or
#'   "default_for_parameter" (default) to auto-resolve based on `value_col`
#'   (defaults implemented for 'c_organic_total', 'n_total', 'bulk_density',
#'    'bulk_density_total_soil', 'coarse_fragment_vol_frac',
#'    'coarse_fragment_vol', 'density', 'density_fine_earth', 'ph_h2o',
#'    'ph_cacl2'; set to "fine_earth_mass" for any other `value_col`)
#' @param depth_top_col,depth_bottom_col,bulk_density_col,coarse_frag_col
#'   column-name overrides. Defaults match the naming convention used
#'   throughout the package (depth_top, depth_bottom, bulk_density,
#'   coarse_fragment_vol).
#' @param coarse_frag_col_unit unit of coarse fragments - one of "vol%" or
#'   "fraction".
#' @param digits optional integer; round numeric results to this many
#'   digits. Default NULL (no rounding).
#' @param verbose logical; if TRUE, messages are printed about the weighting
#'   scheme used.
#' @return A single harmonised value.
#' @family data preparation
#' @export
#' @examples
#' layers <- data.frame(
#'   depth_top = c(0, 10, 30),
#'   depth_bottom = c(10, 30, 60),
#'   c_organic_total = c(40, 15, 5),
#'   bulk_density = c(1000, 1300, 1500),
#'   coarse_fragment_vol = c(5, 10, 30))
#'
#' # Fine earth mass-weighted mean concentration for 0-30 cm
#' harmonise_layer_to_depths(layers,
#'                           value_col = "c_organic_total",
#'                           target_top = 0,
#'                           target_bottom = 30)
#'
#' # Maximum within 20-60 cm
#' harmonise_layer_to_depths(layers,
#'                           value_col = "c_organic_total",
#'                           target_top = 20,
#'                           target_bottom = 60,
#'                           aggregation_type = "numeric_max")
#'
harmonise_layer_to_depths <- function(
  data,
  value_col,
  target_top,
  target_bottom,
  aggregation_type = c("numeric", "numeric_min", "numeric_max", "categorical"),
  weight_by = c(
    "default_for_parameter",
    "fine_earth_mass",
    "fine_earth_vol",
    "vol"
  ),
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  bulk_density_col = "bulk_density",
  coarse_frag_col = "coarse_fragment_vol",
  coarse_frag_col_unit = c("vol%", "fraction"),
  digits = NULL,
  verbose = TRUE
) {
  aggregation_type <- rlang::arg_match(aggregation_type)
  weight_by <- rlang::arg_match(weight_by)
  coarse_frag_col_unit <- rlang::arg_match(coarse_frag_col_unit)

  if (!is.data.frame(data)) {
    rlang::abort("`data` must be a data frame (or tibble).")
  }

  rlang::check_string(value_col)
  rlang::check_string(depth_top_col)
  rlang::check_string(depth_bottom_col)

  if (weight_by == "default_for_parameter") {
    res <- resolve_weight_by(value_col)
    weight_by <- res$weight_by

    if (verbose) {
      rlang::inform(paste0(
        if (!res$recognised) "`value_col` not recognised.\n",
        "Values will be weighted by: ",
        weight_by,
        if (!res$recognised) " (default for element concentrations)"
      ))
    }
  }

  required_cols <- c(value_col, depth_top_col, depth_bottom_col)

  if (weight_by == "fine_earth_mass") {
    required_cols <- c(required_cols, bulk_density_col)
  }

  missing_cols <- setdiff(required_cols, names(data))

  if (length(missing_cols) > 0) {
    rlang::abort(c(
      "Column(s) not found in `data`:",
      "x" = paste(missing_cols, collapse = ", ")
    ))
  }

  bulk_density <-
    if (bulk_density_col %in% names(data)) data[[bulk_density_col]] else NULL

  coarse_frag <-
    if (coarse_frag_col %in% names(data)) data[[coarse_frag_col]] else NULL

  harmonise_to_depth_range(
    depth_top = data[[depth_top_col]],
    depth_bottom = data[[depth_bottom_col]],
    value = data[[value_col]],
    target_top = target_top,
    target_bottom = target_bottom,
    aggregation_type = aggregation_type,
    weight_by = weight_by,
    bulk_density = bulk_density,
    coarse_frag = coarse_frag,
    coarse_frag_col_unit = coarse_frag_col_unit,
    digits = digits
  )
} # End of 'harmonise_layer_to_depths()'


#' Default subsoil element densities based on ICP Forests
#'
#' Default values for subsoil element densities (in fine earth), derived from
#' the systematic Level I soil data from ICP Forests (for layers falling
#' entirely below 70 cm). They represent the element density in fine earth
#' in the subsoil, i.e. concentration x bulk density, e.g. in Mg ha-1 cm-1.
#' Used as the default `fixed_values` of [`gapfill_subsoil()`].
#'
#' @details
#' Valid for European forest soils only. Replace with your own table for other
#' regions or land uses.
#'
#' @param unit Target unit of the element density in fine earth, i.e. unit
#'   in input `data` in `gapfill_subsoil()`, e.g. "Mg ha-1 cm-1" (default).
#'
#' @return A list with two named numeric vectors: `c` (total organic carbon)
#'   and `n` (total nitrogen), each with the median (`median`), 5th
#'   percentile (`q05`) and 95th percentile (`q95`). [gapfill_subsoil()]
#'   matches `element` case-insensitively and maps the three values, by
#'   position, onto the central, lower and upper `value_cols`.
#' @family data preparation
#' @export
#' @examples
#' icp_subsoil_quantiles()
#' icp_subsoil_quantiles(unit = "kg/ha/cm")$c
#'
icp_subsoil_quantiles <- function(unit = "Mg ha-1 cm-1") {
  unit_factor <- 1
  unit_normalised <- normalise_unit(unit)

  if (unit_normalised != "Mg ha-1 cm-1") {
    geometry <- function(unit) {
      p <- parse_density_unit(unit)

      # Converts g m-3 (density) to a chosen output unit
      # ((mass_unit) / (area_unit) / (depth_unit)

      calc_geometry_factor(
        depth_unit = p$depth_unit,
        area_unit = p$area_unit,
        mass_unit = p$mass_unit
      )
    }

    # "to" / "from" (currently reported in Mg ha-1 cm-1)
    unit_factor <- geometry(unit_normalised) / geometry("Mg ha-1 cm-1")
  }

  list(
    c = c(
      # total organic carbon
      median = 0.38130,
      q05 = 0.0792,
      q95 = 2.6694
    ) *
      unit_factor,
    n = c(
      # total nitrogen
      median = 0.027940,
      q05 = 0.006620,
      q95 = 0.147264
    ) *
      unit_factor
  )
}


#' Gap-fill subsoil values below a given orthogonal depth threshold.
#'
#' Fills the part of each profile that lies below `depth_threshold` and
#' above the stock depth ceiling with values borrowed from sibling profiles
#' (`"borrow_plot"`), a user-supplied constant (`"fixed_value"`), or the last
#' observed value carried down (`"locf"`) - based on below-ground layers.
#' Filled rows are optionally flagged in `gapfill_flag`.
#'
#' @details
#' Depths in `data` are plumb-vertical. If needed following
#' `threshold_dimension`, `depth_threshold` is converted per profile with
#' `cos(slope)`. Empty layers that overlap the gap are gap-filled, and
#' new layers covering the rest of the gap are added.
#'
#' @section Scope of the default quantiles:
#' The default `fixed_values` contains ICP Forests (Level I) subsoil
#' quantiles. They describe European forest soils; do not use them for other
#' land uses or regions without supplying your own table.
#'
#' @param data Data frame with (at least) plot_id, profile_id, depth_top,
#'   depth_bottom, slope, depth_stock, and the columns named in value_cols.
#' @param depth_threshold Numeric representing the depth (cm) below which the
#'   gap-filling assumption is valid, e.g. 40 or 80 cm.
#' @param threshold_dimension "orthogonal" (for sloping terrains, the physical
#'   processes - e.g. organic matter incorporation - determining the
#'   gap-filling assumption, develop predominantly perpendicularly to the
#'   land surface, and the supplied threshold should therefore be interpreted
#'   in an orthogonal way) or "vertical" (for sloping terrains, the physical
#'   processes - e.g. leaching - determining the gap-filling assumption,
#'   are gravity-driven and therefore the supplied threshold should be
#'   interpreted in a plumb-vertical way). Note that, in reality, processes
#'   determining element densities in the subsoil are probably hybrid.
#' @param method "borrow_plot" (fill based on sibling profiles/surveys
#'   at the same plot, under the assumption that subsoil below x cm is constant
#'   per plot) or "fixed_value" (fill with a supplied universal constant,
#'   under the assumption that mineral soils consistently contain little
#'   of the element to gap-fill deep down in the soil), or "locf" (lowest
#'   observation carried forward, i.e. downward). Under "borrow_plot",
#'   `depth_threshold` is recommended to be minimally 40 cm; under
#'   "fixed_value", `depth_threshold` is recommended to be minimally 80 cm.
#' @param value_cols Character vector of column names to fill (e.g. density,
#'   density_min, density_max). This is assumed to represent one primary
#'   variable (e.g. density), along with its lower and upper bound.
#' @param gap_threshold Relative thickness of the gap, as compared to the
#'   thickness of any overlying non-NA layers, for which gap-filling needs
#'   to be applied. Rationale: too thin gaps do not need to be addressed
#'   as they can be assessed more meaningfully via mass-preserving splines.
#'   Default: 0.15. This, for example, implies: below 0-50 cm observations,
#'   any gap must be at least 0.15 * 50 cm thick for it to be gap-filled.
#'   Set to 0 to fill all gaps.
#' @param fixed_values Either a named list matching `value_cols` containing
#'   single numeric values to be used for gap-filling below a certain depth
#'   threshold, or a lookup list with default values for subsoil element
#'   densities per element, such as the default [`icp_subsoil_quantiles()`],
#'   which is based on subsoil data from ICP Forests. Required if
#'   `method` = "fixed_value". If it represents an element density in fine
#'   earth, it should be in the unit specified in `density_unit`.
#' @param density_unit Unit of the element density in fine earth, e.g.
#'   "Mg ha-1 cm-1" (default).
#' @param element Character; name of the element to gap-fill, in order to
#'   obtain default `fixed_values` for the subsoil; required if
#'   `method` = "fixed_value". Currently implemented for "C" and "N" only.
#'   Fixed values are taken from the distribution of subsoil element density
#'   in fine earth in the ICP Forests Level I dataset (median, 5th percentile,
#'   95th percentile).
#' @param depth_top_col,depth_bottom_col Columns with each layer's depth
#'   boundaries (plumb-vertical, in cm). Forest floor layers have negative
#'   depths; `depth_bottom_col <= 0` is used to define a layer as forest
#'   floor rather than below-ground.
#' @param profile_id_col Name of column with unique identifiers
#'   per profile (e.g. spatial repetition, sampling points etc - also
#'   representing different surveys!) within each survey plot. Example:
#'   concatenate "plot_id" with sampling point ID as well as survey year.
#'   In case only one profile (during one survey) was surveyed per plot_id,
#'   use the plot_id. In that case, `method` "borrow_plot" is not possible.
#'   Default: "profile_id".
#' @param plot_id_col Name of column with unique identifiers (across dataset)
#'   per survey plot. In case `profile_id_col` suffices as identifier, this can
#'   be NULL. In that case, `method` "borrow_plot" is not possible.
#'   Default: NULL.
#' @param slope_col Column with the plot's slope, or a single number (the slope
#'   for all profiles, e.g. `0` for flat sites) (in decimal degrees or percent,
#'   as specified by `slope_unit`), used to convert the orthogonal stock-depth
#'   target ranges (`depth_compartments`) to plumb-vertical counterparts
#'   and to convert depth_stock (bedrock depths) temporarily to orthogonal
#'   depths to allow for Beta distribution sampling of the bedrock depth
#'   uncertainty if `uncertainty_method = "monte_carlo"`.
#' @param slope_unit Unit of the slope column: `"degrees"` (default) or
#'   `"percent"` (rise over run times 100; 100 % = 45 degrees).
#' @param depth_stock_col Name of column with depth (in cm; vertical;
#'   bedrock-capped) down to which stocks needs to be calculated.
#'   Equals the orthogonal target stock depth (e.g. 100 cm), divided by
#'   cosine(slope), or the depth (vertical) at which bedrock occurs,
#'   if shallower. Default: "depth_stock".
#' @param add_flag Logical; if TRUE, a `gapfill_flag` column is added to the
#'   output, or a gapfill message is added to any existing `gapfill_flag`
#'   column, indicating which rows were gap-filled (with the rule used) and
#'   which were original (NA). TRUE (default) is recommended, but FALSE can
#'   be useful for secondary variables for gap-filling.
#' @param extensive_cols Optional character vector of columns holding
#'   per-layer totals rather than per-volume values, e.g. the areal mass of
#'   organic (peat) layers (and its `_min`/`_max`) or a layer thickness. When
#'   an empty layer is split at the top of a gap, these columns are rescaled
#'   in proportion to the thickness of each part, so that the total is not
#'   counted twice. Default `NULL` (no rescaling).
#'
#' @return `data` with gap-filled rows, sorted by plot, profile and depth,
#'   and (if `add_flag = TRUE`) a `gapfill_flag` column. An empty layer (all
#'   `value_cols` `NA`) that overlaps a gap is trimmed to its part above the
#'   gap (or removed if it starts within the gap); its part within the gap
#'   becomes a filled copy, so that its other data are not lost. Parts below
#'   the gap are dropped. New rows only keep the required columns; all other
#'   columns are `NA`.
#'
#' @family data preparation
#' @seealso [harmonise_layer_to_depths()], [icp_subsoil_quantiles()]
#' @importFrom dplyr across arrange bind_rows case_when coalesce filter if_all
#'   if_any mutate slice slice_head slice_tail all_of
#' @importFrom purrr compact
#' @importFrom stats na.omit setNames
#' @export
#'
#' @examples
#' layers <- data.frame(
#'   plot_id = "p1",
#'   profile_id = c("p1_a", "p1_a", "p1_b", "p1_b"),
#'   depth_top = c(0, 30, 0, 30),
#'   depth_bottom = c(30, 60, 30, 100),
#'   density = c(1.2, 0.6, 1.1, 0.5),       # Mg C ha-1 cm-1
#'   density_min = c(1.0, 0.5, 0.9, 0.4),
#'   density_max = c(1.4, 0.7, 1.3, 0.6),
#'   slope = 0,
#'   depth_stock = 100)
#'
#' # Borrow values from the sibling profile below 40 cm
#' gapfill_subsoil(layers,
#'                 depth_threshold = 40,
#'                 method = "borrow_plot",
#'                 value_cols = c("density", "density_min", "density_max"),
#'                 gap_threshold = 0,
#'                 plot_id_col = "plot_id")
#'
#' # Fixed universal value below 80 cm (ICP Forests Level I quantiles for C)
#' gapfill_subsoil(layers,
#'                 depth_threshold = 80,
#'                 method = "fixed_value",
#'                 value_cols = c("density", "density_min", "density_max"),
#'                 gap_threshold = 0,
#'                 element = "C")
#'
# nolint start: cyclocomp_linter.
gapfill_subsoil <- function(
  data,
  depth_threshold,
  threshold_dimension = c("orthogonal", "vertical"),
  method = c("borrow_plot", "fixed_value", "locf"),
  value_cols = NULL,
  gap_threshold = 0.15,
  fixed_values = icp_subsoil_quantiles(unit = density_unit),
  density_unit = "Mg ha-1 cm-1",
  element = NULL,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  profile_id_col = "profile_id",
  plot_id_col = NULL,
  slope_col = "slope",
  slope_unit = c("degrees", "percent"),
  depth_stock_col = "depth_stock",
  add_flag = TRUE,
  extensive_cols = NULL
) {
  # Input arguments validation

  slope_unit <- rlang::arg_match(slope_unit)

  rlang::check_required(depth_threshold)
  rlang::check_number_decimal(depth_threshold) # Checks whether decimal number
  rlang::check_number_decimal(gap_threshold)

  threshold_dimension <- rlang::arg_match(threshold_dimension)
  method <- rlang::arg_match(method)

  rlang::check_string(depth_top_col)
  rlang::check_string(depth_bottom_col)
  rlang::check_string(profile_id_col)
  rlang::check_string(slope_col)
  rlang::check_string(depth_stock_col)
  if (!is.null(plot_id_col)) {
    rlang::check_string(plot_id_col)
  }

  if (
    is.null(value_cols) ||
      !is.character(value_cols) ||
      length(value_cols) == 0
  ) {
    rlang::abort(paste0(
      "`value_cols` must be a non-empty character vector ",
      "of column names."
    ))
  }

  if (!is.data.frame(data)) {
    rlang::abort("`data` must be a data frame (or tibble).")
  }
  if (nrow(data) == 0) {
    rlang::warn("`data` has zero rows.")
  }

  required_cols <- c(
    value_cols,
    depth_top_col,
    depth_bottom_col,
    profile_id_col,
    slope_col,
    depth_stock_col
  )

  if (!is.null(plot_id_col)) {
    required_cols <- c(required_cols, plot_id_col)
  }

  missing_cols <- setdiff(required_cols, names(data))

  if (length(missing_cols) > 0) {
    rlang::abort(c(
      "Column(s) not found in `data`:",
      "x" = paste(missing_cols, collapse = ", ")
    ))
  }

  numeric_cols <- c(
    value_cols,
    depth_top_col,
    depth_bottom_col,
    slope_col,
    depth_stock_col
  )

  is_numeric_col <- vapply(data[numeric_cols], is.numeric, logical(1))

  if (!all(is_numeric_col)) {
    rlang::abort(c(
      "The following columns must be numeric:",
      "x" = paste(numeric_cols[!is_numeric_col], collapse = ", ")
    ))
  }

  if (!is.null(extensive_cols)) {
    if (!is.character(extensive_cols)) {
      rlang::abort("`extensive_cols` must be a character vector or NULL.")
    }

    missing_ext <- setdiff(extensive_cols, names(data))

    if (length(missing_ext) > 0) {
      rlang::abort(c(
        "Column(s) in `extensive_cols` not found in `data`:",
        "x" = paste(missing_ext, collapse = ", ")
      ))
    }

    if (length(intersect(extensive_cols, required_cols)) > 0) {
      rlang::abort(paste0(
        "`extensive_cols` cannot contain `value_cols`, ",
        "depth, identifier, slope or stock depth columns."
      ))
    }
  }

  if (
    method == "borrow_plot" &&
      is.null(plot_id_col)
  ) {
    rlang::abort(paste0(
      "`method = 'borrow_plot'` requires ",
      "`plot_id_col` to be supplied."
    ))
  }

  if (method == "fixed_value") {
    if (is.null(fixed_values)) {
      rlang::abort(paste0(
        "`method = 'fixed_value'` requires `fixed_values` ",
        "to be supplied."
      ))
    }

    if (!is.list(fixed_values)) {
      rlang::abort("`fixed_values` must be a named list.")
    }

    # Check if `fixed_values` is a nested lookup table (e.g.
    # icp_subsoil_quantiles())
    # rather than a flat list matching `value_cols`.
    is_lookup <- !all(value_cols %in% names(fixed_values)) &&
      all(vapply(
        fixed_values,
        function(x) is.numeric(x) && length(x) > 1,
        logical(1)
      ))

    if (is_lookup) {
      if (is.null(element)) {
        rlang::abort(paste0(
          "`element` must be supplied when `fixed_values` is a lookup table ",
          "(such as `icp_subsoil_quantiles()`)."
        ))
      }

      idx <- match(tolower(element), tolower(names(fixed_values)))

      if (is.na(idx)) {
        rlang::abort(c(
          "x" = paste0(
            "`element` '",
            element,
            "' not found in `fixed_values`."
          ),
          "i" = paste0(
            "Available elements: ",
            paste(names(fixed_values), collapse = ", "),
            "."
          )
        ))
      }

      extracted <- fixed_values[[idx]]

      if (length(extracted) != length(value_cols)) {
        rlang::abort(paste0(
          "`fixed_values[['",
          element,
          "']]` has length ",
          length(extracted),
          ", but `value_cols` has length ",
          length(value_cols),
          "."
        ))
      }

      # Convert named numeric vector to a named list matching `value_cols`
      fixed_values <- as.list(extracted)
      names(fixed_values) <- value_cols
    } # End of 'if lookup table'

    # Validate the resolved `fixed_values` list (applies to both direct
    # lists and extracted lookup values)

    missing_values <- setdiff(value_cols, names(fixed_values))

    if (length(missing_values) > 0) {
      rlang::abort(c(
        "`fixed_values` is missing value(s) for:",
        "x" = paste(missing_values, collapse = ", ")
      ))
    }

    is_scalar_numeric <- vapply(
      fixed_values[value_cols],
      function(v) is.numeric(v) && length(v) == 1 && !is.na(v),
      logical(1)
    )

    if (!all(is_scalar_numeric)) {
      rlang::abort(c(
        paste0(
          "`fixed_values` entries must each be a single, ",
          "non-missing numeric value. Problem with:"
        ),
        "x" = paste(value_cols[!is_scalar_numeric], collapse = ", ")
      ))
    }
  } # End of 'if fixed_value'

  flag_label <- case_when(
    method == "borrow_plot" ~ paste0(
      "Variable(s) '",
      paste(value_cols, collapse = "', '"),
      "' gap-filled with ",
      "rule: constant value per plot below ",
      depth_threshold,
      " cm"
    ),
    method == "fixed_value" ~ paste0(
      "Variable(s) '",
      paste(value_cols, collapse = "', '"),
      "' gap-filled with ",
      "rule: fixed universal value below ",
      depth_threshold,
      " cm"
    ),
    method == "locf" ~ paste0(
      "Variable(s) '",
      paste(value_cols, collapse = "', '"),
      "' gap-filled with ",
      "rule: lowest observation carried forward below ",
      depth_threshold,
      " cm"
    )
  )

  # Calculations

  profiles <- unique(data[[profile_id_col]])

  extra_rows <- vector("list", length(profiles))
  rows_to_update <- list() # row index (as character) for exact matches
  rows_to_remove <- integer(0) # row indices in data to drop
  # (superseded empty layers)
  rows_to_trim <- list() # row index (as character) -> new depth_bottom

  for (i in seq_along(profiles)) {
    prof_id_i <- profiles[i]

    prof_rows <- which(data[[profile_id_col]] == prof_id_i)

    prof_data <- data[prof_rows, ]

    # Ignore the profile if no top layer (upper depth 0 cm)
    if (!any(prof_data[[depth_top_col]] == 0, na.rm = TRUE)) {
      next
    }

    slope_i <- slope_to_degrees(unique_value(prof_data, slope_col), slope_unit)

    depth_stock_i <- unique_value(prof_data, depth_stock_col) # already vertical

    if (!is.null(plot_id_col)) {
      plot_id_i <- unique(na.omit(prof_data[[plot_id_col]]))
    }

    if (length(slope_i) != 1) {
      rlang::abort(
        paste0(
          "Profile '",
          prof_id_i,
          "' has a non-unique or NA-only `",
          slope_col,
          "`."
        )
      )
    }

    if (length(depth_stock_i) != 1) {
      rlang::abort(
        paste0(
          "Profile '",
          prof_id_i,
          "' has a non-unique or NA-only `",
          depth_stock_col,
          "`."
        )
      )
    }

    if (!is.null(plot_id_col) && length(plot_id_i) > 1) {
      rlang::abort(
        paste0(
          "Profile '",
          prof_id_i,
          "' has a non-unique `",
          plot_id_col,
          "`."
        )
      )
    }

    # Convert threshold to vertical if orthogonal (to match the vertical depths
    # in the data)
    target_top_v <- case_when(
      threshold_dimension == "orthogonal" ~
        round(depth_threshold / cos(slope_i * pi / 180)),
      threshold_dimension == "vertical" ~ depth_threshold
    )

    # Lower bound is depth_stock (already vertical)
    target_bottom_v <- depth_stock_i

    # Skip if this profile's stock depth does not reach the depth threshold
    if (target_bottom_v <= target_top_v) {
      next
    }

    # Filter for rows with actual (non-NA) data present in the value_cols
    # (which are assumed to represent one primary variable,
    # so "_min" and "_max" follow the filter for the main variable)
    covered_data <- prof_data %>%
      filter(
        !is.na(.data[[depth_top_col]]),
        .data[[depth_top_col]] >= 0,
        if_any(all_of(value_cols), ~ !is.na(.x))
      )

    if (nrow(covered_data) == 0) {
      next
    }

    # Find any depth range within the target depth range for which
    # observations are missing
    gaps <- find_missing_depth_range(
      depth_top = covered_data[[depth_top_col]],
      depth_bottom = covered_data[[depth_bottom_col]],
      target_top = target_top_v,
      target_bottom = target_bottom_v,
      add_rel_gap_thickness = TRUE
    )

    # Skip profile if no data gaps in target depth range
    if (length(gaps) == 0) {
      next
    }

    # Drop gaps that are too small
    if (gap_threshold > 0) {
      gaps <- gaps[vapply(gaps, function(x) x[3] >= gap_threshold, logical(1))]
    }

    # Skip profile if all gaps were too thin
    if (length(gaps) == 0) {
      next
    }

    profile_extra <- vector("list", length(gaps))

    for (g in seq_along(gaps)) {
      gap_top <- gaps[[g]][1]
      gap_bottom <- gaps[[g]][2]

      if (method == "borrow_plot") {
        # Assumption under "borrow_plot":
        # below this threshold, this plot's subsoil value does not vary
        # meaningfully with depth, so any value measured anywhere down there
        # is a reasonable stand-in for the whole zone.
        # Therefore, it is not relevant to adjust the depth limits to those
        # of the donor observations

        # Minimum and maximum represent the minimum of the variable's lower
        # bounds and the maximum of the variable's upper bounds, respectively,
        # within the donor data.

        donor_data <- data %>%
          filter(
            .data[[plot_id_col]] == plot_id_i &
              .data[[profile_id_col]] != prof_id_i &
              .data[[depth_bottom_col]] > gap_top &
              .data[[depth_top_col]] < gap_bottom &
              if_any(all_of(value_cols), ~ !is.na(.x))
          )

        # Skip if no sibling profile data for this gap
        if (nrow(donor_data) == 0) {
          next
        }

        filled_values <- setNames(
          lapply(value_cols, function(pname) {
            aggregation_type <- case_when(
              grepl("_min$", pname) ~ "numeric_min",
              grepl("_max$", pname) ~ "numeric_max",
              TRUE ~ "numeric"
            )

            harmonise_layer_to_depths(
              data = donor_data,
              value_col = pname,
              target_top = gap_top,
              target_bottom = gap_bottom,
              weight_by = "fine_earth_vol",
              aggregation_type = aggregation_type,
              verbose = FALSE
            )
          }),
          value_cols
        )
      } else if (method == "fixed_value") {
        filled_values <- fixed_values
      } else if (method == "locf") {
        source_row <- covered_data %>%
          filter(.data[[depth_bottom_col]] <= gap_top) %>%
          arrange(.data[[depth_bottom_col]]) %>%
          slice_tail(n = 1)

        # There should at least be some layer above, since we previously dropped
        # profiles without any top layer (with depth_top 0)

        filled_values <- lapply(
          value_cols,
          function(col) source_row[[col]]
        )

        names(filled_values) <- value_cols
      }

      # For records for which the value was originally NA:
      # determine whether it is better to overwrite the existing record
      # (same depth range) or rather to attach a new record and
      # possibly remove the original NA record (if old and new depth range
      # are only partially or not overlapping)

      # Find existing "empty" below-ground rows for this profile that
      # overlap this gap (same criteria as `covered_data` filter)

      empty_overlap <- data %>%
        slice(prof_rows) %>%
        mutate(.row_idx = prof_rows) %>%
        filter(
          .data[[depth_top_col]] >= 0,
          if_all(all_of(value_cols), is.na),
          .data[[depth_bottom_col]] > gap_top,
          .data[[depth_top_col]] < gap_bottom
        )

      empty_overlap_idx <- empty_overlap$.row_idx

      is_exact_match <- nrow(empty_overlap) == 1 &&
        empty_overlap[[depth_top_col]] == gap_top &&
        empty_overlap[[depth_bottom_col]] == gap_bottom

      if (is_exact_match) {
        # Case A - exact depth match:
        # Update value_cols + leave every other column untouched

        rows_to_update[[as.character(empty_overlap_idx)]] <- filled_values
      } else {
        # Case B - no exact match (no empty layer here, or a partial/multi-layer
        # overlap).

        # Every empty layer that overlaps the gap keeps its own data: the part
        # of it within the gap is a copy of the layer with `value_cols` filled
        # in. If the layer starts above the gap, the original is trimmed to the
        # part above the gap; otherwise it is replaced by its copy. Parts of an
        # empty layer below the gap are dropped: the gap ends where the next
        # layer with data starts, or at the stock depth.
        # Parts of the gap that no layer covers become new rows.

        new_pieces <- list()

        if (nrow(empty_overlap) > 0) {
          for (r in seq_len(nrow(empty_overlap))) {
            layer_r <- empty_overlap[r, ]
            key <- as.character(layer_r$.row_idx)
            layer_r$.row_idx <- NULL

            piece <- layer_r
            piece[[depth_top_col]] <- max(layer_r[[depth_top_col]], gap_top)
            piece[[depth_bottom_col]] <- min(
              layer_r[[depth_bottom_col]],
              gap_bottom
            )

            for (vc in value_cols) {
              piece[[vc]] <- filled_values[[vc]]
            }

            # Per-layer totals (e.g. areal mass) follow the thickness of the
            # part
            scale_r <- (piece[[depth_bottom_col]] - piece[[depth_top_col]]) /
              (layer_r[[depth_bottom_col]] - layer_r[[depth_top_col]])

            for (ec in extensive_cols) {
              piece[[ec]] <- piece[[ec]] * scale_r
            }

            if (add_flag) {
              old_flag <- if ("gapfill_flag" %in% names(piece)) {
                piece$gapfill_flag
              } else {
                NA_character_
              }
              piece$gapfill_flag <- if (is.na(old_flag) || old_flag == "") {
                flag_label
              } else {
                paste(old_flag, flag_label, sep = ". ")
              }
            }

            new_pieces[[length(new_pieces) + 1]] <- piece

            if (layer_r[[depth_top_col]] < gap_top) {
              rows_to_trim[[key]] <- min(rows_to_trim[[key]], gap_top)
            } else {
              rows_to_remove <- c(rows_to_remove, as.integer(key))
            }
          }
        } # End of 'if nrow(empty_overlap) > 0'

        # Parts of the gap that are not covered by any existing layer

        piece_tops <- vapply(
          new_pieces,
          function(p) p[[depth_top_col]],
          numeric(1)
        )
        piece_bottoms <- vapply(
          new_pieces,
          function(p) p[[depth_bottom_col]],
          numeric(1)
        )

        # Intervals within the gap that are not covered yet by existing layers
        holes <- find_missing_depth_range(
          depth_top = piece_tops,
          depth_bottom = piece_bottoms,
          target_top = gap_top,
          target_bottom = gap_bottom,
          add_rel_gap_thickness = FALSE
        )

        for (hole in holes) {
          new_row <- prof_data %>%
            slice_head(n = 1) %>%
            # Replace all non-required cols by NA
            mutate(across(!all_of(required_cols), ~NA))

          new_row[[depth_top_col]] <- hole[1]
          new_row[[depth_bottom_col]] <- hole[2]

          for (vc in value_cols) {
            new_row[[vc]] <- filled_values[[vc]]
          }

          if (add_flag) {
            new_row$gapfill_flag <- flag_label
          }

          new_pieces[[length(new_pieces) + 1]] <- new_row
        }

        profile_extra[[g]] <- if (length(new_pieces) > 0) {
          bind_rows(new_pieces)
        } else {
          NULL
        }
      }
    } # End of 'for g in gaps'

    res <- profile_extra %>%
      compact() %>%
      bind_rows()

    if (is.null(res)) {
      # To avoid the position in the list to be removed
      extra_rows[i] <- list(NULL)
    } else {
      extra_rows[[i]] <- res
    }
  } # End of 'for i in profiles'

  extra_rows <- extra_rows %>%
    compact() %>%
    bind_rows()

  if (add_flag && !"gapfill_flag" %in% names(data)) {
    data$gapfill_flag <- NA_character_
  }

  if (
    (is.null(extra_rows) || nrow(extra_rows) == 0) &&
      length(rows_to_update) == 0 &&
      length(rows_to_trim) == 0 &&
      length(rows_to_remove) == 0
  ) {
    return(data)
  }

  # Apply updates (Case A)

  for (idx_chr in names(rows_to_update)) {
    idx <- as.integer(idx_chr)
    fv <- rows_to_update[[idx_chr]]

    for (vc in value_cols) {
      data[[vc]][idx] <- fv[[vc]]
    }

    if (add_flag) {
      if (is.na(data$gapfill_flag[idx])) {
        data$gapfill_flag[idx] <- flag_label
      } else if (!identical(data$gapfill_flag[idx], flag_label)) {
        # Attach the new flag to the existing one, separated by a point.

        data$gapfill_flag[idx] <- paste(
          data$gapfill_flag[idx],
          flag_label,
          sep = ". "
        )
      }
    }
  }

  # Trim empty layers to the part above the gap

  for (idx_chr in names(rows_to_trim)) {
    idx <- as.integer(idx_chr)
    new_bottom <- rows_to_trim[[idx_chr]]

    # Per-layer totals (e.g. areal mass) follow the thickness of the part
    scale_r <- (new_bottom - data[[depth_top_col]][idx]) /
      (data[[depth_bottom_col]][idx] - data[[depth_top_col]][idx])

    for (ec in extensive_cols) {
      data[[ec]][idx] <- data[[ec]][idx] * scale_r
    }

    data[[depth_bottom_col]][idx] <- new_bottom
  }

  # Drop superseded empty rows + bind the new synthetic rows (Case B)

  if (length(rows_to_remove) > 0) {
    data <- data[-unique(rows_to_remove), ]
  }

  # Output

  if (!is.null(plot_id_col)) {
    bind_rows(data, extra_rows) %>%
      # Layers without depth_top (forest floor) stay on top, in their
      # original order (arrange() is stable)
      arrange(
        .data[[plot_id_col]],
        .data[[profile_id_col]],
        coalesce(.data[[depth_top_col]], -Inf)
      )
  } else {
    bind_rows(data, extra_rows) %>%
      arrange(.data[[profile_id_col]], coalesce(.data[[depth_top_col]], -Inf))
  }
} # End of 'gapfill_subsoil()'
# nolint end

#' Gap-fill method of `density_fine_earth`, read from `gapfill_flag`
#'
#' `gapfill_subsoil()` writes one sentence per call into `gapfill_flag`,
#' naming the variables it filled. Only the sentence about the density of
#' fine earth matters for the stock calculation (a flag for, e.g., gap-filled
#' coarse fragments does not change how a layer is used).
#'
#' @param flag Character vector (`gapfill_flag` column).
#' @param density_col Name of the density column in the flag.
#' @return Character vector of the same length: `"borrow_plot"`,
#'   `"fixed_value"`, `"locf"`, `"unknown"` (density gap-filled, rule not
#'   recognised) or `NA` (density not gap-filled).
#' @noRd
#'
density_gapfill_method <- function(flag, density_col = "density_fine_earth") {
  vapply(
    as.character(flag),
    function(f) {
      if (is.na(f) || f == "") {
        return(NA_character_)
      }

      sentences <- strsplit(f, "\\. (?=Variable\\(s\\))", perl = TRUE)[[1]]
      sentence <- sentences[grepl(
        paste0("'", density_col, "'"),
        sentences,
        fixed = TRUE
      )]

      if (length(sentence) == 0) {
        return(NA_character_)
      }

      sentence <- sentence[1]

      if (grepl("constant value per plot", sentence, fixed = TRUE)) {
        "borrow_plot"
      } else if (grepl("fixed universal value", sentence, fixed = TRUE)) {
        "fixed_value"
      } else if (grepl("lowest observation carried", sentence, fixed = TRUE)) {
        "locf"
      } else {
        "unknown"
      }
    },
    character(1),
    USE.NAMES = FALSE
  )
} # End of 'density_gapfill_method()'
