#' Summarise profile-level stocks per plot
#'
#' One central estimate and one 95 % interval per variable and plot:
#' \itemize{
#'   \item `n_profiles == 1`: the profile's own interval (measurement
#'     uncertainty only: spatial variation within the plot is unknown, so the
#'     interval is not comparable to plots with several profiles).
#'   \item `n_profiles > 1`: the mean of the profile estimates, with an
#'     interval combining the propagated measurement uncertainty of the mean
#'     and the between-profile standard error (Welch-Satterthwaite t
#'     interval).
#' }
#'
#' @details Without measurement uncertainty (`uncertainty_method = "none"`), the
#'   interval for `n_profiles > 1` reflects between-profile variation only
#'   (t-interval with `n - 1` degrees of freedom), while `n_profiles == 1`
#'   gives `NA` since spatial variation is unknown.
#'
#'   When measurement uncertainty is present (`n_profiles > 1`), `se_between`
#'   is computed from the profile point estimates and therefore already absorbs
#'   random measurement noise alongside true spatial variation. Combining
#'   `se_between` and `se_meas` in quadrature (`sqrt(se_meas^2 + se_between^2)`)
#'   partially double-counts within-profile measurement variance, yielding
#'   deliberately conservative (slightly wider) intervals - particularly when
#'   `n_profiles` is small.
#'
#' @param stocks Output of `calc_stocks()`.
#' @param by Name of the column identifying the plot (e.g.
#'   `"plot_id"`) or plot x survey at which level the function should summarise.
#' @param level Level of the output interval. The profile-level `_min`/`_max`
#'   are assumed to be 95 % intervals.
#' @param vars Optional character vector of the columns to summarise.
#'   `NULL` (default): every numeric element variable (`stock`, `conc`,
#'   `density_fine_earth`, the two ratios; with or without the element prefix,
#'   e.g. `oc_stock`), and `mass_*` and `vol_*`.
#' @return A tibble with one row per plot: `by`, `n_profiles`, and for each
#'   variable `v`: `v`, `v_min`, `v_max`. `n_profiles` counts all profiles;
#'   a variable with `NA` for some profiles uses fewer.
#' @family summary and output
#' @importFrom stats qnorm qt sd
#' @importFrom tibble as_tibble
#' @importFrom dplyr bind_rows
#' @export
#' @examples
#' layers <- data.frame(
#'   plot_id = "P1",
#'   profile_id = c("A", "A", "B", "B", "C", "C"),
#'   depth_top = c(0, 10, 0, 10, 0, 10),
#'   depth_bottom = c(10, 40, 10, 40, 10, 40),
#'   toc = c(25, 12, 30, 10, 27, 11),
#'   bd = c(1100, 1300, 1000, 1350, 1050, 1320))
#'
#' # Profile-level uncertainty is needed for the plot-level interval
#' layers[c("toc_min", "toc_max")] <- layers$toc * c(0.9, 1.1)[col(
#'   matrix(0, nrow(layers), 2))]
#'
#' stocks <- calc_stocks(layers,
#'                       uncertainty_method = "monte_carlo",
#'                       n_iter_mc = 200,
#'                       seed = 1,
#'                       conc = param_spec("concentration", value_col = "toc"),
#'                       bulk_density = "bd",
#'                       areal_mass = NULL,
#'                       coarse_fragment_vol = 0,
#'                       depth_stock = 100,
#'                       slope_col = 0,
#'                       plot_id_col = "plot_id")
#'
#' summarise_stocks(stocks, by = "plot_id")[, c("plot_id", "n_profiles",
#'                                               "oc_stock", "oc_stock_min",
#'                                               "oc_stock_max")]
#'
# nolint start: cyclocomp_linter.
summarise_stocks <- function(
  stocks,
  by = "plot_id",
  level = 0.95,
  vars = NULL
) {
  if (!is.data.frame(stocks)) {
    rlang::abort("`stocks` must be a data frame (or tibble).")
  }

  rlang::check_string(by)
  rlang::check_number_decimal(level, min = 0, max = 1)

  if (!by %in% names(stocks)) {
    rlang::abort(paste0("Column '", by, "' not found in `stocks`."))
  }

  # Derive variables to summarise

  if (is.null(vars)) {
    # Element variables may carry the prefix of `conc` (e.g. "oc_stock")
    pattern <- paste0(
      "^([a-z0-9]+_)*(stock|conc|density_fine_earth|",
      "topsoil_frac_below_ground|forest_floor_to_topsoil_ratio)(_|$)|",
      "^(mass|vol)_"
    )

    diagnostics <- c(
      "rmse_rel_stock",
      "rmse_stock",
      "method_stock",
      "n_iter_mc_stock",
      "depth_cap"
    )

    candidates <- grep(pattern, names(stocks), value = TRUE)

    vars_simple <- candidates[
      !grepl("_(min|max|draws)$", candidates) &
        !candidates %in% c(diagnostics, by)
    ]

    vars_simple <-
      vars_simple[vapply(stocks[vars_simple], is.numeric, logical(1))]
  } else {
    if (!is.character(vars) || length(vars) == 0) {
      rlang::abort("`vars` must be a non-empty character vector or `NULL`.")
    }

    missing_user_vars <- setdiff(vars, names(stocks))

    if (length(missing_user_vars) > 0) {
      rlang::abort(c(
        "Column(s) in `vars` not found in `stocks`:",
        "x" = paste(missing_user_vars, collapse = ", ")
      ))
    }

    vars_simple <- vars
  }

  # Draws are used per variable where present (`<var>_draws`), else the
  # `_min`/`_max` range

  vars <- vars_simple

  if (length(vars) == 0) {
    rlang::abort("No numeric stock variables found in `stocks`.")
  }

  incomplete <- character(0)

  alpha <- 1 - level
  z_profile <- qnorm(0.975) # profile-level intervals are 95 % intervals

  groups <- split(seq_len(nrow(stocks)), stocks[[by]], drop = TRUE)

  res_list <- lapply(groups, function(idx) {
    out <- list(stocks[[by]][idx[1]], length(idx))
    names(out) <- c(by, "n_profiles")
    group_incomplete <- character(0)

    for (v in vars) {
      min_col <- paste0(v, "_min")
      max_col <- paste0(v, "_max")
      draws_col <- paste0(v, "_draws")

      x <- stocks[[v]][idx]
      ok <- !is.na(x)
      n <- sum(ok)

      m <- NA_real_
      low <- NA_real_
      high <- NA_real_

      if (n == 1) {
        m <- x[ok]

        if (!all(c(min_col, max_col) %in% names(stocks))) {
          rlang::warn(paste0(
            "Variable '",
            v,
            "' has only one profile ",
            "but no uncertainty range (",
            min_col,
            "/",
            max_col,
            ") was found in `stocks`."
          ))

          low <- NA_real_
          high <- NA_real_
        } else {
          low <- as.numeric(unique(na.omit(stocks[[min_col]][idx][ok])))
          high <- as.numeric(unique(na.omit(stocks[[max_col]][idx][ok])))

          if (length(low) == 0) {
            low <- NA_real_
          }
          if (length(high) == 0) high <- NA_real_
        }
      } else if (n > 1) {
        m <- mean(x[ok])

        # (Spatial) deviation between profiles

        se_between <- sd(x[ok]) / sqrt(n)

        # Standard error of the mean due to measurement uncertainty

        se_meas <- NA_real_

        mat <- NULL

        if (draws_col %in% names(stocks)) {
          mat <- do.call(rbind, stocks[[draws_col]][idx][ok])
        }

        if (!is.null(mat) && !anyNA(mat)) {
          # Average the profiles' draws per iteration
          se_meas <- sd(colMeans(mat))
        } else if (
          all(c(min_col, max_col) %in% names(stocks)) &&
            !anyNA(stocks[[min_col]][idx][ok]) &&
            !anyNA(stocks[[max_col]][idx][ok])
        ) {
          # Approximation: SD per profile from its 95 % interval
          sd_i <- sd_from_range(
            val = x[ok],
            val_min = stocks[[min_col]][idx][ok],
            val_max = stocks[[max_col]][idx][ok],
            divisor = z_profile,
            sd_method = "representative"
          )

          se_meas <- sqrt(sum(sd_i^2)) / n
        }

        # Fallback: no (complete) measurement uncertainty available
        if (is.na(se_meas)) {
          # Some information was supplied, but not for all profiles:
          # the interval then understates the uncertainty
          has_info <- draws_col %in%
            names(stocks) ||
            all(c(min_col, max_col) %in% names(stocks))

          if (has_info) {
            group_incomplete <-
              c(group_incomplete, paste0(stocks[[by]][idx[1]], ": ", v))
          }

          # In case uncertainty_method was "none"
          se_meas <- 0
        }

        se_comb <- sqrt(se_meas^2 + se_between^2)

        # Welch-Satterthwaite: the measurement part has infinite df

        df_eff <- if (se_between == 0) {
          Inf
        } else {
          # (large when measurement uncertainty dominates;
          #  n - 1 when it is zero,
          #  e.g. all inputs without uncertainty: then the interval is
          #  honestly wide for n = 2)
          se_comb^4 * (n - 1) / se_between^4
        }

        t_out <- qt(1 - alpha / 2, df = df_eff)

        low <- m - t_out * se_comb
        high <- m + t_out * se_comb
      } # End of 'if n > 0'

      # All variables are non-negative; a fraction cannot exceed 1
      low <- pmax(0, low)

      if (grepl("topsoil_frac_below_ground", v)) {
        high <- pmin(1, high)
      }

      out[[v]] <- m
      out[[min_col]] <- low
      out[[max_col]] <- high
    } # End of 'for v in vars'

    list(row = as_tibble(out), incomplete = group_incomplete)
  })

  incomplete <- unlist(lapply(res_list, `[[`, "incomplete"), use.names = FALSE)

  if (length(incomplete) > 0) {
    rlang::warn(c(
      paste0(
        "Measurement uncertainty missing for some profiles. ",
        "The interval of these plots reflects between-profile variation ",
        "only:"
      ),
      "x" = paste(incomplete, collapse = ", ")
    ))
  }

  bind_rows(lapply(res_list, `[[`, "row"))
} # End of `summarise_stocks()` function
# nolint end
