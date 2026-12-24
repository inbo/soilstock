#' Correlation matrix between layers (copula)
#'
#' `rho` is the correlation between two layers. With `range = NULL` it is the
#' same for all pairs (constant correlation). With `range` (cm) it decays with
#' the distance between layer midpoints: `rho * exp(-distance / range)`;
#' R = (1 - rho) I + rho K with K an exponential correlation matrix, which is
#' always positive definite for 0 <= rho < 1.
#' @noRd
#'
layer_cor_matrix <- function(depth_mid, rho, range = NULL) {
  rlang::check_number_decimal(rho, min = 0, max = 0.99)

  n <- length(depth_mid)

  if (is.null(range)) {
    k <- matrix(1, n, n)
  } else {
    rlang::check_number_decimal(range, min = 0)
    k <- exp(-abs(outer(depth_mid, depth_mid, "-")) / range)
  }

  r <- (1 - rho) * diag(n) + rho * k
  r
}


#' Correlated uniforms: n_iter rows x one column per layer
#'
#' Own seed stream per variable (`stream`), so adding correlation to one
#' variable does not change the draws of another.
#' @importFrom stats pnorm rnorm
#' @importFrom withr with_seed
#' @noRd
#'
draw_layer_uniforms <- function(
  n_iter,
  depth_mid,
  rho,
  range = NULL,
  base_seed = NULL,
  stream = list("copula")
) {
  n_layers <- length(depth_mid)
  chol_r <- chol(layer_cor_matrix(depth_mid, rho, range))

  draw <- function() {
    z <- matrix(rnorm(n_iter * n_layers), nrow = n_iter, ncol = n_layers)
    pnorm(z %*% chol_r)
  }

  if (is.null(base_seed)) {
    return(draw())
  }

  withr::with_seed(
    stream_seed(base_seed, stream),
    draw(),
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
} # End of 'draw_layer_uniforms()'


#' Draw one variable for one layer, independent (u = NULL) or from the copula
#' @noRd
#'
draw_input <- function(
  spec,
  n,
  base_seed,
  stream,
  u = NULL,
  distr_min = 0,
  distr_max = NULL
) {
  if (is.null(u)) {
    return(sample_distr_stream(
      spec,
      n = n,
      base_seed = base_seed,
      stream = stream,
      distr_min = distr_min,
      distr_max = distr_max
    ))
  }

  sample_distr_u(spec, u = u, distr_min = distr_min, distr_max = distr_max)
} # End of 'draw_input()'


#' Deterministic seed for one random stream
#'
#' Derived from a base seed and identifiers (e.g. input name, compartment
#' and layer_id), so that the draws of one input do not depend on how many
#' random numbers other inputs used, nor on the order of profiles.
#'
#' @param base_seed Integer seed of the profile (NULL: no seed).
#' @param ... Identifiers of the stream.
#' @return Integer seed (< 2^28).
#' @importFrom rlang hash
#' @noRd
stream_seed <- function(base_seed, ...) {
  key <- rlang::hash(list(base_seed, ...))
  strtoi(substr(key, 1, 7), base = 16L)
}


#' Sample from a distr_spec in its own random stream
#'
#' As sample_distr(), but inside withr::with_seed() with a stream-specific
#' seed and a fixed RNG kind, so results are identical whatever the future
#' plan (sequential or parallel). Without base_seed, falls back to
#' sample_distr() on the current RNG state.
#'
#' @param base_seed Integer seed of the profile (NULL: no seed).
#' @param stream List of identifiers, e.g. list("coarse_fragment_vol",
#'   "below_ground", layer_id).
#' @inheritParams sample_distr
#' @importFrom withr with_seed
#' @noRd
#'
sample_distr_stream <- function(
  spec,
  n,
  base_seed,
  stream,
  distr_min = 0,
  distr_max = NULL
) {
  if (is.null(base_seed)) {
    return(sample_distr(
      spec,
      n = n,
      distr_min = distr_min,
      distr_max = distr_max
    ))
  }

  withr::with_seed(
    stream_seed(base_seed, stream),
    sample_distr(spec, n = n, distr_min = distr_min, distr_max = distr_max),
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
}


#' Derive a distr_spec from a param_spec and the values of one variable
#'
#' Reads the values and constructs the matching `distr_spec` via the
#' corresponding `distr_*()` constructor.
#' The values are either read from a single data row, or entered directly.
#' Use exactly one of the two routes:
#' \describe{
#'   \item{`row`}{The central value and the min/max bounds are read from the
#'     columns named in `spec$value_col`, `spec$min_col` and `spec$max_col`.}
#'   \item{`val`, with `sd_val` or `val_min` and `val_max`}{The values are
#'     entered directly.}
#' }
#'
#' @details Values needed per distribution (the same for both routes; from
#'   `row`, the standard deviation is always derived from the range):
#' \describe{
#'   \item{normal, gamma, lognormal, lognormal_logscale, beta}{`val`, and
#'     either `sd_val`, or both `val_min` and `val_max` (not both). If a
#'     range is given, the standard deviation is derived via
#'     `sd_from_range()`, using `spec$divisor` and `spec$sd_method`. A
#'     directly entered `sd_val` is used as is (`divisor` and `sd_method` do
#'     not apply).}
#'   \item{triangle, pert, split_pert}{`val` (the mode), `val_min` and
#'     `val_max`, with `val_min <= val <= val_max`. `sd_val` is not used.}
#'   \item{split_t}{`val` (the median and mode), `val_min` and `val_max`,
#'     with `val_min <= val <= val_max`. The standard deviation on each side
#'     is the distance to `val_min` or `val_max`, divided by `spec$divisor`.
#'     `spec$nu`, `spec$lambda`, `spec$lower` and `spec$upper` are passed to
#'     `distr_split_t()`. `sd_val` is not used.}
#'   \item{fixed}{`val` only.}
#' }
#'
#' For `"lognormal_logscale"`, `val` (and `val_min`, `val_max`) are on the
#' natural scale, whereas a directly entered `sd_val` is the standard
#' deviation on the **log** scale (`sdlog`). `val_min` and `val_max` are then
#' log-transformed before the standard deviation is derived.
#'
#' @param spec A `param_spec` object. Provides the distribution, and, if the
#'   values are read from `row`, the column names.
#' @param row A single-row data frame (one layer), containing the columns
#'   named in `spec$value_col`, `spec$min_col`, `spec$max_col`. Cannot be
#'   combined with `val`, `val_min`, `val_max` or `sd_val`.
#' @param val Central value (the mode for `"triangle"`, `"pert"`,
#'   `"split_pert"` and `"split_t"`; also the median for the latter two).
#' @param val_min,val_max Lower/upper bound of the uncertainty range.
#' @param sd_val Standard deviation (on the log scale for
#'   `"lognormal_logscale"`).
#' @param on_missing_range What to do if the spec expects an uncertainty range,
#'   but it is missing for the provided data. `"abort"` (default) aborts
#'   with an error; `"fixed"` uses a fixed distribution at the central value.
#'   Not used if the spec declares no range by design
#'   (`min_col = NULL, max_col = NULL`).
#' @param profile_id Optional profile ID for debugging purposes.
#'
#' @return A `distr_spec` object.
#' @noRd
# nolint start: cyclocomp_linter.
distr_from_spec <- function(
  spec,
  row = NULL,
  val = NULL,
  val_min = NULL,
  val_max = NULL,
  sd_val = NULL,
  on_missing_range = c("abort", "fixed"),
  profile_id = NULL
) {
  on_missing_range <- rlang::arg_match(on_missing_range)

  if (!inherits(spec, "param_spec")) {
    rlang::abort("`spec` must be a param_spec object.")
  }

  direct_input <- !is.null(val) &&
    ((!is.null(val_min) &&
        !is.null(val_max)) ||
       !is.null(sd_val) ||
       spec$distribution == "fixed")

  # In case val is provided for a non-fixed distribution, but neither sd_val
  # nor val_min/val_max are provided
  if (!is.null(val) && !direct_input) {
    rlang::abort(paste0(
      "Supply either `val` with `sd_val` or ",
      "`val_min` and `val_max`, or supply `row`."
    ))
  }

  # In case row is provided, but val is also provided
  if (!is.null(row) && direct_input) {
    rlang::abort(paste0(
      "Supply either `row`, or `val` with `sd_val` or ",
      "`val_min` and `val_max`, not both."
    ))
  }

  # In case neither row nor val is provided
  if (is.null(row) && is.null(val)) {
    rlang::abort(paste0(
      "Supply either `row`, or `val` with `sd_val` or ",
      "`val_min` and `val_max`."
    ))
  }

  # Read the values from the row (if provided) ---

  if (!is.null(row)) {
    if (!is.data.frame(row) || nrow(row) != 1) {
      rlang::abort("`row` must be a data frame with exactly one row.")
    }

    if (!spec$value_col %in% names(row)) {
      rlang::abort(paste0(
        "Column '",
        spec$value_col,
        "' for '",
        spec$param_type,
        "' not found in `row`."
      ))
    }

    val <- row[[spec$value_col]]

    if (is.null(val) || is.na(val)) {
      rlang::abort(paste0(
        "Central value for '",
        spec$param_type,
        "' is missing in column '",
        spec$value_col,
        "'."
      ))
    }

    if (spec$distribution != "fixed") {
      range_present <- !is.null(spec$min_col) &&
        !is.null(spec$max_col) &&
        all(c(spec$min_col, spec$max_col) %in% names(row)) &&
        !is.na(row[[spec$min_col]]) &&
        !is.na(row[[spec$max_col]])

      if (!range_present) {
        if (on_missing_range == "fixed") {
          fixed_spec <- distr_fixed(val)
          return(fixed_spec)
        }

        rlang::abort(c(
          paste0(
            "Profile: ",
            profile_id,
            ": ",
            "No uncertainty range for '",
            spec$param_type,
            "' (i.e. columns '",
            spec$min_col,
            "' and '",
            spec$max_col,
            "' are NA), while distribution '",
            spec$distribution,
            "' needs one."
          ),
          "i" = paste0(
            "Use `min_col = NULL, max_col = NULL` in ",
            "`param_spec()` for a variable without uncertainty ",
            "by design,"
          ),
          "i" = paste0(
            "or in case it concerns a subset (e.g. one profile) of ",
            "the dataset, set '",
            spec$min_col,
            "' and '",
            spec$max_col,
            "' to the same value as '",
            spec$value_col,
            "' in the input data,"
          ),
          "i" = paste0(
            "or set `on_missing_range = \"fixed\"` to treat a ",
            "missing range as an exactly known value."
          )
        ))
      }

      val_min <- row[[spec$min_col]]
      val_max <- row[[spec$max_col]]
    }
  } # End of 'if row'

  # Validate the values if provided ---

  if (direct_input) {
    if (
      spec$distribution %in%
        c("normal", "gamma", "lognormal", "lognormal_logscale", "beta")
    ) {
      if (is.null(sd_val) && (is.null(val_min) || is.null(val_max))) {
        rlang::abort(paste0(
          "For distribution '",
          spec$distribution,
          "', supply either `sd_val`, or both `val_min` and ",
          "`val_max`."
        ))
      }
    } else if (
      spec$distribution %in% c("triangle", "pert", "split_pert", "split_t")
    ) {
      if (is.null(val_min) || is.null(val_max)) {
        rlang::abort(paste0(
          "For distribution '",
          spec$distribution,
          "', supply both `val_min` and `val_max`."
        ))
      }
    }

    # No additional validation needed for 'fixed'
  } # End of 'if direct_input'

  # Handle the special case of uncertainty bounds being equal to
  # the central value

  has_zero_range <- !is.null(val_min) &&
    !is.null(val_max) &&
    !anyNA(c(val, val_min, val_max)) &&
    val_min == val_max &&
    val == val_min

  has_zero_sd <- !is.null(sd_val) &&
    !anyNA(c(val, sd_val)) &&
    sd_val == 0

  if ((has_zero_range || has_zero_sd) && spec$distribution != "fixed") {
    return(distr_fixed(val))
  }

  # Derive SD from range (if not entered directly) ---

  if (
    !spec$distribution %in%
      c("triangle", "pert", "split_pert", "split_t", "fixed") &&
      is.null(sd_val)
  ) {
    is_logscale <- spec$distribution == "lognormal_logscale"

    sd_val <- sd_from_range(
      val = if (is_logscale) log(val) else val,
      val_min = if (is_logscale) log(val_min) else val_min,
      val_max = if (is_logscale) log(val_max) else val_max,
      divisor = spec$divisor,
      sd_method = spec$sd_method
    )
  }

  # A bound is a number, or a column name read from `row`
  resolve_bound <- function(bound, row, name) {
    if (!is.character(bound)) {
      return(bound)
    }

    if (is.null(row) || !bound %in% names(row) || is.na(row[[bound]])) {
      rlang::abort(paste0(
        "`",
        name,
        "` refers to column '",
        bound,
        "', which is missing or NA in `row`."
      ))
    }

    row[[bound]]
  }

  switch(
    spec$distribution,
    normal = distr_normal(val, sd_val),
    gamma = distr_gamma(val, sd_val),
    lognormal = distr_lognormal(val, sd_val),
    lognormal_logscale = distr_lognormal_logscale(log(val), sd_val),
    beta = distr_beta(val, sd_val),
    triangle = distr_triangle(val_min, val, val_max),
    pert = distr_pert(val_min, val, val_max),
    split_pert = distr_split_pert(val_min, val, val_max),
    split_t = distr_split_t(
      min_val = val - (val - val_min) / spec$divisor,
      mode_val = val,
      max_val = val + (val_max - val) / spec$divisor,
      nu = spec$nu,
      lambda = spec$lambda,
      lower = resolve_bound(spec$lower, row, "lower"),
      upper = resolve_bound(spec$upper, row, "upper")
    ),
    fixed = distr_fixed(val),
    rlang::abort(paste0("Unknown distribution: ", spec$distribution))
  )
} # End of 'distr_from_spec()'
# nolint end

#' Build Monte Carlo distribution specifications for every layer in one profile
#'
#' Produces the `layer_specs` list that `calc_stock_profile()` (and
#' `calc_stocks()`) uses to draw Monte Carlo samples: one named entry per
#' usable layer (named by `layer_id_col`), each containing the
#' `distr_spec`(s) relevant to the variables of that layer - `conc` +
#' `areal_mass` for forest floor layers; `conc` + `bulk_density` +
#' `coarse_fragment_vol` for normal below-ground layers; or
#' `density_fine_earth` + `coarse_fragment_vol` for below-ground layers
#' gap-filled via `gapfill_subsoil()` (dispatched via that layer's
#' `gapfill_flag` text). Layers with insufficient data are silently omitted
#' from the returned list.
#'
#' @details Gap-filled layers are only handled for the `"borrow_plot"` and
#'   `"fixed_value"` gapfill methods at present; a layer flagged with any
#'   other gapfill method raises an error. For `"borrow_plot"` layers, the
#'   uncertainty range currently comes directly from the donor layers' own
#'   reported min/max (not from a proper Monte Carlo propagation through the
#'   donor's source variables), which can overstate uncertainty (see the
#'   `rlang::warn()` raised for these layers)
#'
#' @param profile_data Data frame for a single profile with one row per layer.
#' @param conc Object from `param_spec("concentration", ...)` for the element
#'   being stocked. Has no default for `value_col` (as it depends on the
#'   element).
#' @param bulk_density,areal_mass,coarse_fragment_vol Objects from
#'   `param_spec()` of the matching `param_type`, describing the corresponding
#'   structural input variable.
#' @param layer_id_col Column with a unique identifier per layer, used to
#'   name the returned list. Values must be unique within `profile_data`.
#' @param depth_bottom_col Column with each layer's lower depth boundary
#'   (cm); used to derive the default for `is_below_ground`.
#' @param is_below_ground Logical vector (length `nrow(profile_data)`)
#'   indicating which rows are below-ground layers rather than forest
#'   floor. Default `profile_data[[depth_bottom_col]] > 0`.
#' @param on_missing_range What to do if the spec expects an uncertainty range,
#'   but it is missing for the provided data. `"abort"` (default) aborts
#'   with an error; `"fixed"` uses a fixed distribution at the central value.
#'   Not used if the spec declares no range by design
#'   (`min_col = NULL, max_col = NULL`).
#' @param profile_id Optional profile ID passed to distr_from_spec for
#'   debugging purposes.
#'
#' @return A named list of lists, one entry per usable layer x variable, each
#'   with the `distr_spec` object(s) relevant to that layer x variable (see
#'   Description).
#' @importFrom stats qnorm
#' @noRd
# nolint start: cyclocomp_linter.
build_layer_specs <- function(
  profile_data,
  conc = param_spec("concentration", value_col = "c_organic_total"),
  bulk_density = param_spec("bulk_density"),
  areal_mass = param_spec("areal_mass"),
  coarse_fragment_vol = param_spec("coarse_fragment_vol"),
  layer_id_col = "layer_id",
  depth_bottom_col = "depth_bottom",
  is_below_ground = profile_data[[depth_bottom_col]] > 0,
  on_missing_range = c("abort", "fixed"),
  profile_id = NULL
) {
  # Validate input

  on_missing_range <- rlang::arg_match(on_missing_range)

  if (!inherits(conc, "param_spec") || conc$param_type != "concentration") {
    rlang::abort("`conc` must be a param_spec object of type 'concentration'.")
  }

  if (
    !inherits(bulk_density, "param_spec") ||
      bulk_density$param_type != "bulk_density"
  ) {
    rlang::abort(paste0(
      "`bulk_density` must be a param_spec object ",
      "of type 'bulk_density'."
    ))
  }

  if (
    !inherits(areal_mass, "param_spec") ||
      areal_mass$param_type != "areal_mass"
  ) {
    rlang::abort(paste0(
      "`areal_mass` must be a param_spec object ",
      "of type 'areal_mass'."
    ))
  }

  if (
    !inherits(coarse_fragment_vol, "param_spec") ||
      coarse_fragment_vol$param_type != "coarse_fragment_vol"
  ) {
    rlang::abort(paste0(
      "`coarse_fragment_vol` must be a param_spec object ",
      "of type 'coarse_fragment_vol'."
    ))
  }

  if (
    length(is_below_ground) != nrow(profile_data) ||
      !is.logical(is_below_ground)
  ) {
    rlang::abort(paste0(
      "`is_below_ground` must be a logical vector of length ",
      "equal to the number of rows in `profile_data`."
    ))
  }

  if (length(unique(profile_data[[layer_id_col]])) != nrow(profile_data)) {
    rlang::abort(paste0(
      "`layer_id_col` must contain unique (and ",
      "incrementally higher) values for each layer",
      " in `profile_data`."
    ))
  }

  if (
    !is.numeric(profile_data[[layer_id_col]]) ||
      anyNA(profile_data[[layer_id_col]]) ||
      is.unsorted(profile_data[[layer_id_col]], strictly = TRUE)
  ) {
    rlang::abort(paste0(
      "`",
      layer_id_col,
      "` must contain non-missing, unique, and ",
      "strictly increasing numeric values for each layer in `profile_data`."
    ))
  }

  # Check which data are available for each layer

  layer_type <- classify_layer_type(
    profile_data = profile_data,
    conc = conc,
    bulk_density = bulk_density,
    areal_mass = areal_mass,
    coarse_fragment_vol = coarse_fragment_vol,
    is_below_ground = is_below_ground,
    # Needed to check the availability of
    # areal mass uncertainty ranges, which
    # is anyway required whenever
    # build_layer_specs() is used.
    uncertainty_method = "monte_carlo",
    require_coarse_fragments = TRUE
  )

  which_non_na <- which(!is.na(layer_type))

  # Build list with layer specifications

  specs <- vector("list", length(which_non_na))
  names(specs) <- as.character(profile_data[[layer_id_col]][which_non_na])

  for (jj in seq_along(which_non_na)) {
    j <- which_non_na[jj]
    l <- profile_data[j, ]

    if ((layer_type[j] == "forest_floor")) {
      # Forest floor
      specs[[jj]] <- list(
        conc = distr_from_spec(
          spec = conc,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        ),
        areal_mass = distr_from_spec(
          spec = areal_mass,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        )
      )
    } else if ((layer_type[j] == "use_gapfilled")) {
      # Below-ground gap-filled

      gapfill_method_j <- density_gapfill_method(l[["gapfill_flag"]])

      if (gapfill_method_j == "unknown") {
        rlang::abort(paste0(
          "Unrecognised gapfill_flag: '",
          l[["gapfill_flag"]],
          "'"
        ))
      }

      if (gapfill_method_j == "borrow_plot") {
        # Products of positive random variables tend towards lognormality
        # (multiplicative analogue of the central limit theorem)

        # There is still a problem:
        # at the moment, the minimum and maximum of the gap-filled values
        # are determined based on the minima and maxima in the donor data
        # which were not calculated using the Monte Carlo approach of this
        # script, but just by combining the min/max of the source variables
        # (e.g. c_organic_total and bulk_density) of the donor layers
        # (while a low c_organic_total is unlikely to co-occur with a
        # low bulk_density, for example).
        # TODO: solve this! (at the moment, the script is elaborated
        # as such since I don't really need this for the moment...)

        # Note: a warning for this is generated in calc_stocks().

        specs[[jj]] <- list(
          density_fine_earth = distr_lognormal(
            mean = l[["density_fine_earth"]],
            sd = sd_from_range(
              val = l[["density_fine_earth"]],
              val_min = l[["density_fine_earth_min"]],
              val_max = l[["density_fine_earth_max"]],
              divisor = qnorm(0.975),
              sd_method = "representative"
            )
          )
        )
      } else if (gapfill_method_j == "fixed_value") {
        specs[[jj]] <- list(
          density_fine_earth = distr_lognormal_logscale(
            meanlog = log(l[["density_fine_earth"]]),
            sdlog = sd_from_range(
              val = log(l[["density_fine_earth"]]),
              val_min = log(l[["density_fine_earth_min"]]),
              val_max = log(l[["density_fine_earth_max"]]),
              divisor = qnorm(0.95),
              sd_method = "representative"
            )
          )
        )
      } else {
        # TODO
        rlang::abort(paste0(
          "`build_layer_specs()` is not yet elaborated ",
          "for the gapfill method of layer ",
          l[[layer_id_col]],
          ", i.e. '",
          l[["gapfill_flag"]],
          "'."
        ))
      }

      # Coarse fragments are taken into account if available

      if (
        !is.null(coarse_fragment_vol$value_col) &&
          coarse_fragment_vol$value_col %in% names(profile_data) &&
          !is.na(l[[coarse_fragment_vol$value_col]])
      ) {
        specs[[jj]]$coarse_fragment_vol <-
          distr_from_spec(
            spec = coarse_fragment_vol,
            row = l,
            on_missing_range = on_missing_range,
            profile_id = profile_id
          )
      }

      # If organic (e.g. peat)
    } else if (layer_type[j] == "use_areal_mass") {
      # If areal_mass is available for below-ground layers and has
      # non-NA uncertainty bounds, priority is given to areal_mass
      # over bulk_density, as the former is usually determined in situ
      # and bulk_density derived from areal_mass.
      # The "non-NA uncertainty bounds" condition is because peat layers
      # have areal_mass assessed at one sampling point, i.e. no
      # uncertainty range can be determined, while uncertainty ranges
      # for the derived bulk_density can then be estimated by means of
      # pedotransfer functions.

      specs[[jj]] <- list(
        conc = distr_from_spec(
          spec = conc,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        ),
        areal_mass = distr_from_spec(
          spec = areal_mass,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        )
      )

      # Coarse fragments are taken into account if available, but are
      # not mandatory

      if (
        !is.null(coarse_fragment_vol$value_col) &&
          coarse_fragment_vol$value_col %in% names(profile_data) &&
          !is.na(l[[coarse_fragment_vol$value_col]])
      ) {
        specs[[jj]]$coarse_fragment_vol <-
          distr_from_spec(
            spec = coarse_fragment_vol,
            row = l,
            on_missing_range = on_missing_range,
            profile_id = profile_id
          )
      }
    } else {
      # Mineral (use_bulk_density)

      specs[[jj]] <- list(
        conc = distr_from_spec(
          spec = conc,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        ),
        bulk_density = distr_from_spec(
          spec = bulk_density,
          row = l,
          on_missing_range = on_missing_range,
          profile_id = profile_id
        )
      )

      # Coarse fragments are taken into account if available, but are
      # not mandatory for records with an areal mass

      if (
        !is.null(coarse_fragment_vol$value_col) &&
          coarse_fragment_vol$value_col %in% names(profile_data) &&
          !is.na(l[[coarse_fragment_vol$value_col]])
      ) {
        specs[[jj]]$coarse_fragment_vol <-
          distr_from_spec(
            spec = coarse_fragment_vol,
            row = l,
            on_missing_range = on_missing_range,
            profile_id = profile_id
          )
      }
    }
  } # End of loop over plot layers

  specs
} # End of 'build_layer_specs()'
# nolint end

#' Build the distribution for bedrock (stock) depth of one profile
#'
#' @param profile_data Data frame for one profile.
#' @param depth_stock `param_spec("depth_stock", ...)` object describing the
#' stock depth variable.
#' @param depth_scale Vertical cm that corresponds with a beta value of 1.
#' @param on_missing_range What to do if the spec expects an uncertainty range,
#'   but it is missing for the provided data. `"abort"` (default) aborts
#'   with an error; `"fixed"` uses a fixed distribution at the central value.
#'   Not used if the spec declares no range by design
#'   (`min_col = NULL, max_col = NULL`).
#' @param profile_id Optional profile ID passed to distr_from_spec for
#'   debugging purposes.
#'
#' @return A `distr_spec`.
#' @noRd
# nolint start: cyclocomp_linter.
build_bedrock_spec <- function(
  profile_data,
  depth_stock,
  depth_scale,
  on_missing_range = c("abort", "fixed"),
  profile_id = NULL
) {
  on_missing_range <- rlang::arg_match(on_missing_range)

  point <- unique_value(profile_data, depth_stock$value_col)
  lower <- unique_value(profile_data, depth_stock$min_col)
  upper <- unique_value(profile_data, depth_stock$max_col)

  if (length(point) != 1 || length(lower) > 1 || length(upper) > 1) {
    rlang::abort(paste0(
      "The stock depth (and its bounds) must have exactly one distinct ",
      "non-missing value per profile ('",
      depth_stock$value_col,
      "')."
    ))
  }

  by_design <- identical(depth_stock$distribution, "fixed")
  range_missing <- length(lower) == 0 || length(upper) == 0

  # If no uncertainty range

  if (by_design || range_missing) {
    if (range_missing && !by_design && on_missing_range == "abort") {
      rlang::abort(c(
        paste0(
          "No uncertainty range for the stock depth (columns '",
          depth_stock$min_col,
          "' and '",
          depth_stock$max_col,
          "')."
        ),
        "i" = paste0(
          "Use `param_spec(\"depth_stock\", min_col = NULL, ",
          "max_col = NULL)` if there is no uncertainty range by ",
          "design,"
        ),
        "i" = paste0(
          "or `on_missing_range = \"fixed\"` to treat a missing ",
          "range as an exactly known depth."
        )
      ))
    }

    spec <- distr_fixed(value = point / depth_scale)

    return(spec)
  }

  bedrock_mean <- point / depth_scale

  # Boundary-avoiding transformation. The upper boundary is avoided by the
  # depth_scale factor, unless the stock depth exceeds the target depth (the
  # stock is then integrated until the target depth anyway)
  bedrock_mean <- min(max(bedrock_mean, 0.005), 0.995)

  bedrock_sd <- sd_from_range(
    val = bedrock_mean,
    val_min = lower / depth_scale,
    # Note: it is possible that val_max is slightly > 1. At this point,
    # for the calculation of a standard deviation, this is not a problem
    # and it's more correct not to cap.
    val_max = upper / depth_scale,
    divisor = depth_stock$divisor,
    sd_method = depth_stock$sd_method
  )

  distr_from_spec(
    depth_stock,
    val = bedrock_mean,
    sd_val = bedrock_sd,
    on_missing_range = on_missing_range,
    profile_id = profile_id
  )
} # End of 'build_bedrock_spec()'
# nolint end
