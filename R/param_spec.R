#' Specify a stock-calculation input variable and its metadata
#'
#' Bundles everything `calc_stocks()` needs to know about one input variable
#' (its column name, unit, uncertainty bounds, the distribution used to
#' propagate that uncertainty) into a single object, with reasonable defaults
#' per `param_type`, so most calls only need to override what differs from
#' the default.
#'
#' Any argument left as `"default_for_parameter"` is resolved from
#' `param_type`; explicit values always override the default.
#'
#' @param param_type Type of measured quantity. One of `"concentration"`,
#'   `"bulk_density"`, `"areal_mass"`, `"coarse_fragment_vol"`,
#'   `"density_fine_earth"`, `"depth_stock"`. Determines defaults for the
#'   other arguments.
#' @param value_col Column name with the variable's central value.
#'   Has no default for `param_type = "concentration"` (must be supplied
#'   explicitly, since it differs per element); defaults to the variable's
#'   own name for every other `param_type` (e.g. `"bulk_density"`).
#' @param unit Unit (string) for `value_col`. Harmonises user-supplied
#'   values: lower-case (except `"Mg"`), and `/kg`, `/m3`, `/m2` notation
#'   for denominators converted to `kg-1`, `m-3`, `m-2` notation. Default
#'   per `param_type`: `"g kg-1"` (concentration), `"kg m-3"` (bulk_density),
#'   `"kg m-2"` (areal_mass), `"vol%"` (coarse_fragment_vol), `"Mg ha-1 cm-1"`
#'   (density_fine_earth), `"cm"` (depth_stock).
#' @param min_col,max_col Column names holding the lower/upper bounds of
#'   the uncertainty range. Default to `paste0(value_col, "_min"/"_max")`.
#'   Set to `NULL` if no uncertainty range is available (e.g. for a fixed
#'   value). In that case, `distribution` must be `"fixed"` or
#'   `"default_for_parameter"`.
#' @param distribution Distribution family used to propagate uncertainty in
#'   this variable during Monte Carlo sampling. One of `"normal"`,
#'   `"gamma"`, `"lognormal"`, `"lognormal_logscale"`, `"beta"`,
#'   `"triangle"`, `"pert"`, `"split_pert"`, `"split_t"`, `"fixed"`. Default per
#'   `param_type`:
#'   \describe{
#'     \item{concentration}{`"normal"`}
#'     \item{areal_mass, bulk_density}{`"gamma"`}
#'     \item{coarse_fragment_vol}{`"split_t"`}
#'     \item{density_fine_earth}{`"lognormal"`}
#'     \item{depth_stock}{`"beta"`}
#'   }
#' @param divisor Divisor (numeric) used to derive a standard deviation from
#'   `min_col`/`max_col`: for symmetric distributions via `sd_from_range()`,
#'   for `"split_t"` separately for each side (SD below = (central - min) /
#'   divisor, SD above = (max - central) / divisor). Not relevant for
#'   `"pert"`, `"split_pert"`, `"triangle"`, `"fixed"`. Use `1` if min/max
#'   represent +- 1 SD; `qnorm(0.975)` (i.e. `1.96`) if they represent a 95 %
#'   CI (+- 1.96 SD); `qnorm(0.95)` (i.e. `1.64`) if they represent a 90 % CI
#'   (+- 1.64 SD). Default per `param_type`: `qnorm(0.975)` (concentration,
#'   areal_mass, depth_stock), `qnorm(0.95)` (density_fine_earth), or `1`
#'   (bulk_density, coarse_fragment_vol).
#' @param sd_method Method to derive the standard deviation from an
#'   uncertainty range (relevant for asymmetric ranges; see
#'   `sd_from_range()`). Not relevant for `"pert"`, `"split_pert"`,
#'   `"triangle"`, `"split_t"` (which keeps both sides), `"fixed"`.
#'   One of: `"conservative"`, `"representative"` or
#'   `"default_for_parameter"`, which entails default `"conservative"` for
#'   `coarse_fragment_vol`, and `"representative"` for every other
#'   `param_type`. Use `"conservative"` when the distribution is in theory
#'   symmetrical (e.g. normal), while uncertainty bounds could be capped by
#'   physical limits (e.g. a concentration cannot be negative) leading to an
#'   asymmetric range.
#' @param nu,lambda,lower,upper Settings for `distribution = "split_t"` (see
#'   `distr_split_t()`); ignored for other distributions.
#'   \describe{
#'     \item{`nu`}{Degrees of freedom of the t-distribution on each side:
#'       `> 2` (heavier tails for smaller values), or `Inf` (two-piece
#'       normal; default).}
#'     \item{`lambda`}{Multiplier of both standard deviations, i.e. a
#'       calibration factor (default `1`).}
#'     \item{`lower`, `upper`}{Physically possible range, either a number or
#'       the name of a column holding a bound per row (e.g. a cap of 95 that
#'       is raised for observed values above it) - in the unit of `value_col`;
#'       draws are truncated to it. Default `0` and `100` for
#'       `coarse_fragment_vol`, and `0` and `Inf` for every other
#'       `param_type`.}
#'   }
#' @param loq Optional limit of quantification, in the same unit as
#'   `value_col`, or name of the column containing the limit of quantification
#'   in the same unit as `value_col`. Only meaningful for
#'   `param_type = "concentration"`.
#' @param molar_mass,valence Optional molar mass (g mol-1) and ionic
#'   valence, for a concentration reported as charge (e.g. `unit =
#'   "cmol+ kg-1"`).
#' @param element Optional name of the element (e.g. `"C"`, `"N"`, `"P"`). Used
#'   for labelling and column descriptions. Used for
#'   `param_type = "concentration"` only, for which a default is derived based
#'   on `value_col` if NULL.
#' @param label Optional label for the variable, e.g. `"Organic carbon"`. Used
#'   for labelling and column descriptions. Used for
#'   `param_type = "concentration"` only, for which a default is derived
#'   based on `value_col` if NULL.
#' @param prefix Optional prefix for the variable, e.g. `"oc"`. Used for the
#'   element-related output column names ("stock", "conc", "density",
#'   "topsoil_frac_below_ground", "forest_floor_to_topsoil_ratio"), describing
#'   the element to be stocked. Used for `param_type = "concentration"` only,
#'   for which a default is derived based on `value_col` if NULL.
#' @param layer_cor Correlation between the layers of a profile for the
#'   Monte Carlo draws of this variable, on the scale of a Gaussian copula
#'   (close to the Pearson correlation for roughly symmetric distributions).
#'   `0` (default) draws layers independently. Use this if the min/max range
#'   contains a component shared between layers, e.g. the deviation of the
#'   sampling point from the plot mean (about 0.6 for coarse fragments in
#'   forest soils, in your data). Do not use it for the part of the range that
#'   is independent laboratory error per sample: that part is independent.
#'   Ignoring a shared component underestimates the uncertainty of the
#'   profile total.
#' @param layer_cor_range Optional distance (cm) over which the correlation
#'   between two layers decays: `layer_cor * exp(-distance / layer_cor_range)`
#'   (distance between layer midpoints), as neighbours are more correlated
#'   than distant layers. `NULL` (default): the same correlation between
#'   all layers.
#'
#' @return An object of class `param_spec`: a list with elements
#'   `param_type`, `value_col`, `unit`, `min_col`, `max_col`, `distribution`,
#'   `divisor`, `sd_method`; `layer_cor` and `layer_cor_range` (all types but
#'   `depth_stock`); `loq`, `molar_mass`, `valence`, `element`, `label`,
#'   `prefix` (`param_type = "concentration"` only); `nu`, `lambda`, `lower`,
#'   `upper` (`distribution = "split_t"` only). The attribute
#'   `range_cols_default` is `TRUE` if `min_col` and `max_col` were not
#'   supplied (a missing default column is then not an error for
#'   [calc_stocks()]; the variable is treated as exactly known).
#' @family uncertainty
#' @importFrom purrr map_lgl
#' @importFrom stats qnorm
#' @importFrom tibble tribble
#' @export
#' @examples
#' # Organic carbon: element, label and prefix are derived from the column
#' # name; min/max columns represent a 95 % confidence interval
#' param_spec("concentration",
#'            value_col = "c_organic_total",
#'            divisor = qnorm(0.975),
#'            loq = "c_organic_total_loq")
#'
#' # Bulk density in g cm-3, without uncertainty range
#' param_spec("bulk_density",
#'            value_col = "bd",
#'            unit = "g cm-3",
#'            min_col = NULL,
#'            max_col = NULL)
#'
#' # Coarse fragments, correlated between the layers of a profile
#' param_spec("coarse_fragment_vol", layer_cor = 0.6)
#'
# nolint start: cyclocomp_linter.
param_spec <- function(
  param_type = c(
    "concentration",
    "bulk_density",
    "areal_mass",
    "coarse_fragment_vol",
    "density_fine_earth",
    "depth_stock"
  ),
  value_col = "default_for_parameter",
  unit = "default_for_parameter",
  min_col = "default_for_parameter",
  max_col = "default_for_parameter",
  distribution = c(
    "default_for_parameter",
    "normal",
    "gamma",
    "lognormal",
    "lognormal_logscale",
    "beta",
    "triangle",
    "pert",
    "split_pert",
    "split_t",
    "fixed"
  ),
  divisor = "default_for_parameter",
  sd_method = c("default_for_parameter", "conservative", "representative"),
  nu = Inf,
  lambda = 1,
  lower = "default_for_parameter",
  upper = "default_for_parameter",
  loq = NULL,
  molar_mass = NULL,
  valence = NULL,
  element = NULL,
  label = NULL,
  prefix = NULL,
  layer_cor = 0,
  layer_cor_range = NULL
) {
  # Validate input arguments

  param_type <- rlang::arg_match(param_type)
  rlang::check_string(value_col)
  rlang::check_string(unit)
  if (!is.null(min_col)) {
    rlang::check_string(min_col)
  }
  if (!is.null(max_col)) {
    rlang::check_string(max_col)
  }
  distribution <- rlang::arg_match(distribution)

  if (!is.null(divisor) && !identical(divisor, "default_for_parameter")) {
    rlang::check_number_decimal(divisor)
  }

  if (!is.null(sd_method)) {
    sd_method <- rlang::arg_match(sd_method)
  }
  if (!is.null(molar_mass)) {
    rlang::check_number_decimal(molar_mass)
  }
  if (!is.null(valence)) {
    rlang::check_number_decimal(valence)
  }
  # LOQ can either by NULL, numeric or a string (column name)
  if (!is.null(element)) {
    rlang::check_string(element)
  }
  if (!is.null(label)) {
    rlang::check_string(label)
  }
  if (!is.null(prefix)) {
    rlang::check_string(prefix)
  }
  rlang::check_number_decimal(layer_cor, min = 0, max = 0.99)
  if (!is.null(layer_cor_range)) {
    rlang::check_number_decimal(layer_cor_range, min = 0)
  }

  # Defaults per param_type

  # value_col

  if (identical(value_col, "default_for_parameter")) {
    default_value_col <- switch(
      param_type,
      concentration = rlang::abort(paste0(
        "`value_col` must be supplied explicitly for `param_type = ",
        "'concentration'` (there is no default)."
      )),
      bulk_density = "bulk_density",
      areal_mass = "areal_mass",
      coarse_fragment_vol = "coarse_fragment_vol",
      density_fine_earth = "density_fine_earth",
      depth_stock = "depth_stock"
    )

    value_col <- default_value_col
  }

  # unit

  if (identical(unit, "default_for_parameter")) {
    default_unit <- switch(
      param_type,
      concentration = "g kg-1",
      bulk_density = "kg m-3",
      areal_mass = "kg m-2",
      coarse_fragment_vol = "vol%",
      density_fine_earth = "Mg ha-1 cm-1",
      depth_stock = "cm"
    )

    unit <- default_unit
  } else {
    # Convert to lower case (except "Mg")

    unit <- normalise_unit(unit)
  }

  range_cols_default <- identical(min_col, "default_for_parameter") &&
    identical(max_col, "default_for_parameter")

  # min_col and max_col

  if (is.null(min_col) != is.null(max_col)) {
    rlang::abort("`min_col` and `max_col` must both be NULL or both be set.")
  }

  if (is.null(min_col) && is.null(max_col)) {
    # No uncertainty range: the variable is treated as exactly known
    if (!distribution %in% c("default_for_parameter", "fixed")) {
      rlang::abort(paste0(
        "Distribution '",
        distribution,
        "' needs an ",
        "uncertainty range, while `min_col` and `max_col` ",
        "are NULL."
      ))
    }
    distribution <- "fixed"
  }

  if (identical(min_col, "default_for_parameter")) {
    min_col <- paste0(value_col, "_min")
  }

  if (identical(max_col, "default_for_parameter")) {
    max_col <- paste0(value_col, "_max")
  }

  # distribution

  if (identical(distribution, "default_for_parameter")) {
    default_distribution <- switch(
      param_type,
      concentration = "normal",
      bulk_density = "gamma",
      areal_mass = "gamma",
      coarse_fragment_vol = "split_t",
      density_fine_earth = "lognormal",
      depth_stock = "beta"
    )

    distribution <- default_distribution
  }

  # divisor
  # (Note: this is not relevant for pert, triangle, fixed)

  if (identical(divisor, "default_for_parameter")) {
    default_divisor <- switch(
      param_type,
      concentration = qnorm(0.975), # 1.96
      bulk_density = 1,
      areal_mass = qnorm(0.975), # 1.96
      coarse_fragment_vol = 1,
      density_fine_earth = qnorm(0.95), # 1.645
      depth_stock = qnorm(0.975)
    ) # 1.96

    divisor <- default_divisor
  }

  # sd_method
  # (Note: this is not relevant for pert, triangle, fixed)

  if (identical(sd_method, "default_for_parameter")) {
    default_sd_method <- switch(
      param_type,
      concentration = "representative",
      bulk_density = "representative",
      areal_mass = "representative",
      coarse_fragment_vol = "conservative",
      density_fine_earth = "representative",
      depth_stock = "representative"
    )

    sd_method <- default_sd_method
  }

  # lower and upper (split_t only)

  if (identical(lower, "default_for_parameter")) {
    lower <- 0
  }

  if (identical(upper, "default_for_parameter")) {
    upper <- if (param_type == "coarse_fragment_vol") 100 else Inf
  }

  if (distribution == "split_t") {
    rlang::check_number_decimal(nu, allow_infinite = TRUE)
    rlang::check_number_decimal(lambda, allow_infinite = FALSE)

    # lower and upper: a number, or the name of a column with per-row bounds
    for (bound in list(lower, upper)) {
      if (!is.character(bound)) {
        rlang::check_number_decimal(bound, allow_infinite = TRUE)
      } else {
        rlang::check_string(bound)
      }
    }

    if (nu <= 2) {
      rlang::abort(paste0(
        "`nu` must exceed 2 (finite SD) or be Inf for ",
        "distribution = 'split_t', not ",
        nu,
        "."
      ))
    }

    if (lambda <= 0) {
      rlang::abort(paste0(
        "`lambda` must be positive for ",
        "distribution = 'split_t', not ",
        lambda,
        "."
      ))
    }

    if (is.numeric(lower) && is.numeric(upper) && lower >= upper) {
      rlang::abort(paste0(
        "`lower` must be less than `upper` for ",
        "distribution = 'split_t'."
      ))
    }

    if (
      param_type == "coarse_fragment_vol" &&
        ((is.numeric(lower) && lower < 0) ||
           (is.numeric(upper) && upper > 100))
    ) {
      rlang::abort(paste0(
        "`lower` and `upper` must lie within [0, 100] ",
        "vol% for coarse fragments."
      ))
    }
  } # End of split_t validation

  # if element, label or prefix are not supplied, try to resolve them from
  # the parameter_table

  if (
    param_type == "concentration" &&
      (is.null(element) || is.null(label) || is.null(prefix))
  ) {
    element_table <- tribble(
      ~aliases, ~prefix, ~element, ~label,

      list(c("organic_carbon_total", "organic_c", "org_c", "c_org",
             "oc", "toc", "c_organic_total")), "oc", "C", "Organic carbon",
      list(c("n_tot", "total_n", "nitrogen_total", "total_nitrogen", "n_total",
             "nitrogen")), "n", "N", "Nitrogen",
      list(c("carbonate", "caco3", "inorganic_c", "inorg_c",
             "c_inorg", "tic")), "ic", "IC", "Carbonates",
      list(c("extrac_p", "extractable_p", "phosphor", "p_extrac")
      ), "extrac_p", "P", "Extractable phosphorus",
      list(c("extrac_s", "extractable_s", "sulfur", "sulphur",
             "s_extrac")), "extrac_s", "S", "Extractable sulfur",

      list(c("extrac_al", "extractable_al", "al_extr")
      ), "extrac_al", "Al", "Extractable aluminium",
      list(c("extrac_fe", "extractable_fe", "fe_extr")
      ), "extrac_fe", "Fe", "Extractable iron",
      list(c("extrac_ca", "extractable_ca", "ca_extr")
      ), "extrac_ca", "Ca", "Extractable calcium",
      list(c("extrac_k", "extractable_k", "k_extr")
      ), "extrac_k", "K", "Extractable potassium",
      list(c("extrac_na", "extractable_na", "na_extr")
      ), "extrac_na", "Na", "Extractable sodium",
      list(c("extrac_mg", "extractable_mg", "mg_extr")
      ), "extrac_mg", "Mg", "Extractable magnesium",
      list(c("extrac_mn", "extractable_mn", "mn_extr")
      ), "extrac_mn", "Mn", "Extractable manganese",

      list(c("extrac_cr", "extractable_cr", "cr_extr")
      ), "extrac_cr", "Cr", "Extractable chromium",
      list(c("extrac_cu", "extractable_cu", "cu_extr")
      ), "extrac_cu", "Cu", "Extractable copper",
      list(c("extrac_cd", "extractable_cd", "cd_extr")
      ), "extrac_cd", "Cd", "Extractable cadmium",
      list(c("extrac_hg", "extractable_hg", "hg_extr")
      ), "extrac_hg", "Hg", "Extractable mercury",
      list(c("extrac_ni", "extractable_ni", "ni_extr")
      ), "extrac_ni", "Ni", "Extractable nickel",
      list(c("extrac_pb", "extractable_pb", "pb_extr")
      ), "extrac_pb", "Pb", "Extractable lead",
      list(c("extrac_zn", "extractable_zn", "zn_extr")
      ), "extrac_zn", "Zn", "Extractable zinc",

      list(c("exch_al", "exchangeable_al", "al_exch")
      ), "exch_al", "Al", "Exchangeable aluminium",
      list(c("exch_fe", "exchangeable_fe", "fe_exch")
      ), "exch_fe", "Fe", "Exchangeable iron",
      list(c("exch_ca", "exchangeable_ca", "ca_exch")
      ), "exch_ca", "Ca", "Exchangeable calcium",
      list(c("exch_k", "exchangeable_k", "k_exch")
      ), "exch_k", "K", "Exchangeable potassium",
      list(c("exch_na", "exchangeable_na", "na_exch")
      ), "exch_na", "Na", "Exchangeable sodium",
      list(c("exch_mg", "exchangeable_mg", "mg_exch")
      ), "exch_mg", "Mg", "Exchangeable magnesium",
      list(c("exch_mn", "exchangeable_mn", "mn_exch")
      ), "exch_mn", "Mn", "Exchangeable manganese",
      list(c("free_h", "free_hydrogen", "h_free")
      ), "free_h", "H", "Free H+",

      list(c("tot_al", "total_al", "al_total")
      ), "tot_al", "Al", "Total aluminium",
      list(c("tot_fe", "total_fe", "fe_total")
      ), "tot_fe", "Fe", "Total iron",
      list(c("tot_ca", "total_ca", "ca_total")
      ), "tot_ca", "Ca", "Total calcium",
      list(c("tot_k", "total_k", "k_total")
      ), "tot_k", "K", "Total potassium",
      list(c("tot_na", "total_na", "na_total")
      ), "tot_na", "Na", "Total sodium",
      list(c("tot_mg", "total_mg", "mg_total")
      ), "tot_mg", "Mg", "Total magnesium",
      list(c("tot_mn", "total_mn", "mn_total")
      ), "tot_mn", "Mn", "Total manganese",

      list(c("rea_al", "reactive_al", "al_reactive")
      ), "rea_al", "Al", "Reactive aluminium",
      list(c("rea_fe", "reactive_fe", "fe_reactive")
      ), "rea_fe", "Fe", "Reactive iron"
    )

    matches <- which(
      map_lgl(
        element_table$aliases,
        ~ tolower(value_col) %in% .x[[1]]
      )
    )

    if (length(matches) == 0) {
      rlang::abort(paste0(
        "No parameter match found for `value_col = '",
        value_col,
        "'. Please add values for input ",
        "arguments `element`, `label` and `prefix` ",
        "manually."
      ))
    }

    if (length(matches) > 1) {
      rlang::abort(paste0(
        "Multiple parameter matches found for ",
        "`value_col = '",
        value_col,
        "'. Please add values for input ",
        "arguments `element`, `label` and `prefix` ",
        "manually."
      ))
    }

    element <- if (is.null(element)) {
      as.character(element_table[matches[1], "element"])
    } else {
      element
    }

    label <- if (is.null(label)) {
      as.character(element_table[matches[1], "label"])
    } else {
      label
    }

    prefix <- if (is.null(prefix)) {
      as.character(element_table[matches[1], "prefix"])
    } else {
      prefix
    }
  } # End of 'if param_type == "concentration" & is.null()'

  # Output

  out <- list(
    param_type = param_type,
    value_col = value_col,
    unit = unit,
    min_col = min_col,
    max_col = max_col,
    distribution = distribution,
    divisor = divisor,
    sd_method = sd_method
  )

  if (param_type != "depth_stock") {
    out <- c(
      out,
      list(
        layer_cor = layer_cor,
        layer_cor_range = layer_cor_range
      )
    )
  }

  if (param_type == "concentration") {
    out <- c(
      out,
      list(
        loq = loq,
        molar_mass = molar_mass,
        valence = valence,
        element = element,
        label = label,
        prefix = prefix
      )
    )
  }

  if (distribution == "split_t") {
    out <- c(
      out,
      list(
        nu = nu,
        lambda = lambda,
        lower = lower,
        upper = upper
      )
    )
  }

  structure(out, class = "param_spec", range_cols_default = range_cols_default)
} # End of 'param_spec()'
# nolint end

#' Convert a column name to a param_spec
#'
#' Lets users write `calc_stocks(data, conc = "toc", bulk_density = "BD")`
#' instead of `param_spec("bulk_density", value_col = "BD")`. A string only
#' sets the column name; every other setting is the default of the
#' `param_type`. Works for any `uncertainty_method`: the `_min`/`_max`
#' columns are only used (and needed) for `"monte_carlo"`.
#'
#' A `param_spec` is returned as is (after checking its type). `NULL` means
#' the variable is not available in the dataset (e.g. `areal_mass = NULL` for
#' a dataset without forest floor): a default spec is returned, marked
#' `absent`, and its column is treated as all `NA`. Not allowed for
#' concentration and stock depth.
#'
#' @param x A `param_spec`, a column name, or `NULL`.
#' @param param_type The expected `param_type`.
#' @param arg Argument name for error messages.
#' @return A `param_spec`.
#' @noRd
# nolint start: cyclocomp_linter.
as_param_spec <- function(x, param_type, arg = param_type) {
  constant_column <- function(param_type) paste0(".const_", param_type)

  required <- param_type %in% c("concentration", "depth_stock")
  constant_ok <- param_type %in% c("coarse_fragment_vol", "depth_stock")

  if (inherits(x, "param_spec")) {
    if (x$param_type != param_type) {
      rlang::abort(paste0(
        "`",
        arg,
        "` must be a param_spec of type '",
        param_type,
        "', not '",
        x$param_type,
        "'."
      ))
    }

    return(x)
  }

  if (is.null(x)) {
    if (required) {
      rlang::abort(paste0("`", arg, "` is required and cannot be NULL."))
    }

    spec <- param_spec(param_type)
    attr(spec, "absent") <- TRUE

    return(spec)
  }

  # A number: the same value for all profiles, exactly known

  if (is.numeric(x) && length(x) == 1 && !is.na(x)) {
    if (!constant_ok) {
      rlang::abort(paste0(
        "`",
        arg,
        "` cannot be a number; use a column ",
        "name or param_spec()."
      ))
    }

    if (param_type == "coarse_fragment_vol" && (x < 0 || x > 100)) {
      rlang::abort(paste0(
        "A constant `",
        arg,
        "` must lie between 0 and ",
        "100 vol%."
      ))
    }

    if (param_type == "depth_stock" && x <= 0) {
      rlang::abort(paste0("A constant `", arg, "` must be > 0 (cm, vertical)."))
    }

    spec <- param_spec(
      param_type,
      value_col = constant_column(param_type),
      min_col = NULL,
      max_col = NULL
    )
    attr(spec, "constant") <- as.numeric(x)

    return(spec)
  }

  if (is.character(x) && length(x) == 1 && !is.na(x)) {
    return(param_spec(param_type, value_col = x))
  }

  rlang::abort(paste0(
    "`",
    arg,
    "` must be a param_spec(), a column name (string)",
    if (constant_ok) ", a number (the same value for all profiles)" else "",
    if (!required) ", or NULL (not available)" else "",
    "."
  ))
} # End of 'as_param_spec()'
# nolint end
