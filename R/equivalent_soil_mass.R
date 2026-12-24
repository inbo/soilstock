#' Depth (cm, vertical) at which a cumulative fine earth mass is reached
#'
#' `profile_fine_earth[k]` is the mass in the k-th cm, i.e. between depth k - 1
#' and k. Within a cm, the mass is assumed uniform (linear interpolation).
#'
#' @return Depth in cm; `0` for a target of 0; `NA` if the profile never
#'   reaches the target (e.g. bedrock).
#' @noRd
#'
depth_at_cum_mass <- function(profile_fine_earth, target_mass) {
  if (is.null(profile_fine_earth) || is.na(target_mass)) {
    return(NA_real_)
  }

  if (target_mass <= 0) {
    return(0)
  }

  cum <- cumsum(profile_fine_earth)

  # tolerance for floating point (the target is a mass of the same profile)
  if (target_mass > cum[length(cum)] * (1 + 1e-9)) {
    return(NA_real_)
  }

  i <- which(cum >= target_mass * (1 - 1e-12))[1]
  below <- if (i == 1) 0 else cum[i - 1]

  (i - 1) + min(1, (target_mass - below) / profile_fine_earth[i])
} # End of 'depth_at_cum_mass()'


#' Reference (minimum) fine earth mass per group
#'
#' For each group of profiles that are to be compared, the reference mass is the
#' smallest cumulative fine earth mass within the target depth (the
#' `mass_fine_earth` of the compartment that defines the target depth).
#'
#' @section Slope:
#' Masses are per horizontal hectare, down to a target depth measured
#' orthogonally to the slope (or to bedrock if shallower). This is the basis for
#' all stocks calculated in this package. Profiles are therefore compared at
#' equal fine earth mass per horizontal hectare, and no slope correction is
#' needed here. The vertical depth at which the reference mass is reached
#' follows from the per-cm profile (vertical), as it should.
#'
#' For deep soils (no bedrock encountered), the same soil has `1 / cos(slope)`
#' more mass per horizontal hectare on a steeper slope. In a group of plots
#' with different slopes, flatter plots thus tend to set the reference, and
#' steeper plots are compared down to a shallower orthogonal depth (by a factor
#' `cos(slope)`). This doesn't play a role for groups with similar slopes.
#'
#' @param stocks Output of `calc_stocks()` with the group column joined
#'   from your data.
#' @param group_col Column identifying the profiles that are compared.
#' @param profile_id_col Column with the profile ID.
#' @param mass_col Fine earth mass within the target depth (default
#'   `"mass_fine_earth"`: the `below_ground` compartment, or the total
#'   compartment for soils without forest floor).
#' @param min_rel_mass Warn for groups where the reference mass is below this
#'   fraction of the group median: ESM then compares most profiles at a much
#'   shallower depth than their target.
#' @param on_zero_mass What to do with a group containing a profile with zero
#'   fine earth mass in the target depth (e.g. rock, water): `"na"` (default):
#'   reference mass `NA` for the whole group, with a warning (ESM is not
#'   meaningful); `"exclude"`: ignore the zero profile when taking the minimum
#'   (it keeps `NA`).
#' @return Tibble: profile ID, group, `mass`, `target_mass` (the reference mass
#'   of the group), `rel_mass` (reference / own mass).
#' @family equivalent soil mass
#' @importFrom dplyr filter group_by left_join mutate summarise
#' @importFrom stats median
#' @importFrom tibble tibble
#' @export
#' @examples
#' layers <- data.frame(
#'   profile_id = c("A", "A", "B", "B"),
#'   group = "trial_1",
#'   depth_top = c(0, 10, 0, 10),
#'   depth_bottom = c(10, 30, 10, 30),
#'   toc = c(12, 9, 11, 10),
#'   bd = c(1380, 1460, 1250, 1390))
#'
#' compartments <- data.frame(name = "", incl_forest_floor = FALSE,
#'                            depth_top = 0, depth_bottom = 30)
#'
#' pass1 <- calc_stocks(layers,
#'                      conc = param_spec("concentration", value_col = "toc"),
#'                      bulk_density = "bd",
#'                      areal_mass = NULL,
#'                      coarse_fragment_vol = 0,
#'                      depth_stock = 100,
#'                      slope_col = 0,
#'                      plot_id_col = "group",
#'                      depth_compartments = compartments)
#'
#' esm_target_mass(pass1, group_col = "group")
#'
esm_target_mass <- function(
  stocks,
  group_col,
  profile_id_col = "profile_id",
  mass_col = "mass_fine_earth",
  min_rel_mass = 0.5,
  on_zero_mass = c("na", "exclude")
) {
  on_zero_mass <- rlang::arg_match(on_zero_mass)
  rlang::check_number_decimal(min_rel_mass, min = 0, max = 1)

  needed <- c(profile_id_col, group_col, mass_col)
  absent <- setdiff(needed, names(stocks))
  if (length(absent) > 0) {
    rlang::abort(paste0(
      "Column(s) not found in `stocks`: ",
      paste(absent, collapse = ", "),
      "."
    ))
  }

  x <- tibble(
    id = stocks[[profile_id_col]],
    group = stocks[[group_col]],
    mass = stocks[[mass_col]]
  )

  if (anyNA(x$group)) {
    rlang::warn(paste0(
      sum(is.na(x$group)),
      " profile(s) without a group: ",
      "no reference mass (NA)."
    ))
  }

  min_or_na <- function(v) if (length(v) == 0) NA_real_ else min(v)

  ref <- x %>%
    filter(!is.na(.data$group)) %>%
    group_by(.data$group) %>%
    summarise(
      n_valid = sum(!is.na(.data$mass)),
      any_zero = any(.data$mass <= 0, na.rm = TRUE),
      median_mass = median(.data$mass, na.rm = TRUE),
      ref_mass = if (on_zero_mass == "exclude") {
        min_or_na(.data$mass[!is.na(.data$mass) & .data$mass > 0])
      } else if (any(.data$mass <= 0, na.rm = TRUE)) {
        NA_real_
      } else {
        min_or_na(.data$mass[!is.na(.data$mass)])
      },
      .groups = "drop"
    )

  # Warnings per group

  if (any(ref$any_zero)) {
    rlang::warn(c(
      paste0(
        "Group(s) with a profile of zero fine earth mass in the target ",
        "depth: ",
        paste(ref$group[ref$any_zero], collapse = ", "),
        "."
      ),
      "i" = if (on_zero_mass == "na") {
        "ESM is not meaningful there: reference mass set to NA."
      } else {
        "Zero-mass profiles were ignored when taking the minimum."
      }
    ))
  }

  few <- ref$n_valid < 2

  if (any(few)) {
    rlang::warn(paste0(
      "Group(s) with fewer than 2 usable profiles (nothing ",
      "to compare): ",
      paste(ref$group[few], collapse = ", "),
      "."
    ))
  }

  low <- !is.na(ref$ref_mass) & ref$ref_mass < (min_rel_mass * ref$median_mass)

  if (any(low)) {
    rlang::warn(c(
      paste0(
        "Reference mass below ",
        min_rel_mass * 100,
        " % of the group ",
        "median in group(s): ",
        paste(ref$group[low], collapse = ", "),
        "."
      ),
      "i" = paste0(
        "ESM then compares most profiles at a much shallower depth ",
        "than the target; a shallow or stony profile may cause ",
        "this."
      )
    ))
  }

  out <- x %>%
    left_join(ref[c("group", "ref_mass")], by = "group") %>%
    mutate(
      target_mass = .data$ref_mass,
      rel_mass = .data$target_mass / .data$mass
    )

  out <- out[c("id", "group", "mass", "target_mass", "rel_mass")]
  names(out)[names(out) == "id"] <- profile_id_col
  names(out)[names(out) == "group"] <- group_col

  out
} # End of 'esm_target_mass()'


#' Stock depth per profile where the reference mass is reached
#'
#' Derives, for each profile, the vertical depth (cm, not rounded) at which the
#' cumulative fine earth mass of the central estimate equals the reference
#' mass of its group (see `esm_target_mass()`). The central per-cm curve in
#' `stocks` is used, whichever `uncertainty_method` produced it.
#'
#' Pass the result to `calc_stocks()` as `depth_cap_col` (not as
#' `depth_stock`) so that the spline fit stays identical.
#'
#' @section Monte Carlo:
#' The depth is fixed. In a Monte Carlo draw, bulk density and coarse fragments
#' differ from the central estimate, so the mass above this depth differs from
#' the reference mass and the draw's stock is not an equal-mass stock: its
#' interval contains bulk density uncertainty that ESM is meant to remove. The
#' `conc` columns (stock divided by fine earth mass of the same compartment)
#' are standardised per unit of fine earth, but over the draw's own depth, so
#' only approximately for the reference mass. `conc` times the reference mass is
#' a practical approximation of the equal-mass stock per draw. Columns with
#' uncertainty ranges of `mass_fine_earth` give an idea of the variation
#' in the reference mass.
#'
#' @param stocks Pass-1 output of `calc_stocks()` with the per-cm curve column.
#' @param targets Output of `esm_target_mass()`.
#' @param profile_id_col Column with the profile ID, in `stocks` and
#'   `targets`.
#' @param curve_col List-column in `stocks` with the per-cm fine earth mass
#'   of the central estimate (default `"profile_fine_earth_below_ground"`).
#' @return Tibble: profile ID, `esm_target_mass`, `esm_depth_vert` (cm,
#'    vertical, not rounded). `NA` if the target is `NA` or not reached.
#' @family equivalent soil mass
#' @importFrom tibble tibble
#' @export
#' @examples
#' # Continuing the example of esm_target_mass():
#' layers <- data.frame(
#'   profile_id = c("A", "A", "B", "B"),
#'   group = "trial_1",
#'   depth_top = c(0, 10, 0, 10),
#'   depth_bottom = c(10, 30, 10, 30),
#'   toc = c(12, 9, 11, 10),
#'   bd = c(1380, 1460, 1250, 1390))
#' compartments <- data.frame(name = "", incl_forest_floor = FALSE,
#'                            depth_top = 0, depth_bottom = 30)
#' pass1 <- calc_stocks(layers,
#'                      conc = param_spec("concentration", value_col = "toc"),
#'                      bulk_density = "bd", areal_mass = NULL,
#'                      coarse_fragment_vol = 0, depth_stock = 100,
#'                      slope_col = 0, plot_id_col = "group",
#'                      depth_compartments = compartments)
#'
#' depths <- esm_stock_depth(pass1, esm_target_mass(pass1, group_col = "group"))
#' depths
#'
#' # Second pass: the stocks at equivalent soil mass
#' layers <- merge(layers, depths, by = "profile_id")
#' calc_stocks(layers,
#'             conc = param_spec("concentration", value_col = "toc"),
#'             bulk_density = "bd", areal_mass = NULL,
#'             coarse_fragment_vol = 0, depth_stock = 100,
#'             slope_col = 0, plot_id_col = "group",
#'             depth_cap_col = "esm_depth_vert",
#'             depth_compartments = compartments)[, c("profile_id",
#'                                                    "mass_fine_earth",
#'                                                    "oc_stock")]
#'
#'
esm_stock_depth <- function(
  stocks,
  targets,
  profile_id_col = "profile_id",
  curve_col = "profile_fine_earth_below_ground"
) {
  idx <- match(targets[[profile_id_col]], stocks[[profile_id_col]])

  depth <- vapply(
    seq_along(idx),
    function(k) {
      depth_at_cum_mass(stocks[[curve_col]][[idx[k]]], targets$target_mass[k])
    },
    numeric(1)
  )

  out <- tibble(
    id = targets[[profile_id_col]],
    esm_target_mass = targets$target_mass,
    esm_depth_vert = depth
  )

  names(out)[names(out) == "id"] <- profile_id_col

  if (any(is.na(out$esm_depth_vert) & !is.na(out$esm_target_mass))) {
    rlang::warn("The reference mass was not reached for some profiles (NA).")
  }

  out
} # End of 'esm_stock_depth()'
