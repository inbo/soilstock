#' Beta distribution shape parameters from mean and standard deviation
#'
#' Converts a mean/standard deviation parameterisation to the (alpha, beta)
#' shape parameters of a Beta(alpha, beta) distribution via the method of
#' moments, with boundary-avoiding clamping (so the result stays numerically
#' well-behaved near mu = 0, mu = 1, or an infeasible sigma).
#'
#' @param mu Mean (0-1). Clamped to `[0.001, 0.999]` to avoid boundary issues.
#' @param sigma Standard deviation (0-1). Capped at just below the maximum
#'   standard deviation feasible for the given `mu` (`sqrt(mu * (1 - mu))`),
#'   since no Beta distribution can exceed that variance.
#' @return A list with elements `alpha` and `beta`.
#' @noRd
#'
beta_params <- function(mu, sigma) {
  # Clamp mu to avoid boundary issues
  mu <- pmax(pmin(mu, 0.999), 0.001)

  # Check feasibility: sigma^2 < mu * (1 - mu)
  sigma <- pmin(sigma, sqrt(mu * (1 - mu)) * 0.99)

  alpha <- mu * (mu * (1 - mu) / sigma^2 - 1)
  beta <- (1 - mu) * (mu * (1 - mu) / sigma^2 - 1)

  list(alpha = pmax(alpha, 0.01), beta = pmax(beta, 0.01))
} # End of 'beta_params()'


#' Gamma distribution parameters from mean and standard deviation (on natural
#' scale)
#'
#' Converts a mean/standard deviation parameterisation to the (shape, rate)
#' parameters of a Gamma(shape, rate) distribution via the method of
#' moments. Right-skewed and bounded at zero, which is more flexible and
#' appropriate for soil data than lognormal.
#'
#' @param mu Mean on the natural scale.
#' @param sigma Standard deviation on the natural scale.
#' @return A list with elements `shape` and `rate`.
#' @noRd
#'
gamma_params <- function(mu, sigma) {
  # Method of moments
  # mu is shape / rate
  # sigma^2 is shape / rate^2
  # (shape is alpha; rate is beta)

  shape <- (mu / sigma)^2
  rate <- mu / sigma^2

  list(shape = shape, rate = rate)
}


#' Lognormal parameters from mean and standard deviation (on natural scale)
#'
#' Solves for the log-scale (meanlog, sdlog) parameters of a lognormal
#' distribution that reproduce a given natural-scale mean and standard
#' deviation.
#'
#' @param mu Mean on the natural scale.
#' @param sigma Standard deviation on the natural scale. Floored at 1e-6
#'   to avoid division by zero.
#' @return A list with elements `meanlog` and `sdlog`.
#' @noRd
#'
lnorm_params <- function(mu, sigma) {
  # Y follows N(meanlog, sdlog^2), so X = exp(Y) is lognormal.
  # mu is exp(meanlog + sdlog^2 / 2)
  # sigma^2 is (exp(sdlog^2) - 1) * exp(2 * meanlog + sdlog^2)
  # Note also: meanlog is log(median) and
  # sdlog is (log(q95) - log(q05)) / (qnorm(0.95) - qnorm(0.05))

  # Solve for sdlog and meanlog
  sigma <- pmax(sigma, 1e-6)
  sdlog <- sqrt(log(1 + (sigma / mu)^2))
  meanlog <- log(mu) - sdlog^2 / 2

  list(meanlog = meanlog, sdlog = sdlog)

  # Note also:
  # meanlog equals log(median)
  # sdlog equals (log(q95) - log(q05)) / (qnorm(0.95) - qnorm(0.05))
}


#' Derive a standard deviation from a value and its uncertainty range
#'
#' @param val,val_min,val_max Central value and its lower/upper uncertainty
#'   bound (same scale).
#' @param divisor Divisor (numeric) applied to the half-ranges to derive a
#'   standard deviation, e.g. `1` if `val_min`/`val_max` already represent
#'   mean +/- 1 standard deviation, `qnorm(0.975)` (i.e. `1.96`) if they
#'   represent a 95 % confidence interval, or `qnorm(0.95)` (i.e. `1.64`) if
#'   they represent a 90 % confidence interval.
#' @param sd_method Method to derive the standard deviation from an asymmetric
#'   uncertainty range. Either `"conservative"`: the larger of the two
#'   half-ranges, `max(val - val_min, val_max - val) / divisor` (more
#'   conservative for an asymmetric interval); or `"representative"`: the
#'   mean half-range, `(val_max - val_min) / (2 * divisor)` (less conservative
#'   for an asymmetric interval).
#' @return Numeric standard deviation (same length as `val`).
#' @noRd
#'
sd_from_range <- function(
  val,
  val_min,
  val_max,
  divisor = 1,
  sd_method = c("conservative", "representative")
) {
  sd_method <- rlang::arg_match(sd_method)

  switch(
    sd_method,
    # Use the larger half range (more conservative)
    conservative = pmax(
      (val - val_min) / divisor,
      (val_max - val) / divisor,
      na.rm = TRUE
    ),
    # Use the full range divided by two (i.e. mean half range)
    representative = (val_max - val_min) / (2 * divisor)
  )
}


# Each uncertain input is described by a distributional spec: a list with
# fields:
#   type   : one of "normal", "lognormal", "beta", "pert", "fixed"
#   ...    : distribution-specific parameters

#' Specify a normal distribution
#' @param mean Central value
#' @param sd Standard deviation
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_normal(mean = 25, sd = 3)
#' sample_distr(distr_normal(25, 3), n = 5)
#'
distr_normal <- function(mean, sd) {
  rlang::check_number_decimal(mean)
  rlang::check_number_decimal(sd, min = 0)

  structure(list(type = "normal", mean = mean, sd = sd), class = "distr_spec")
}


#' Specify a gamma distribution (parameters on natural scale)
#' @param mean Mean on natural scale
#' @param sd Standard deviation on natural scale
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_gamma(mean = 1300, sd = 100)
#'
distr_gamma <- function(mean, sd) {
  rlang::check_number_decimal(mean)
  if (mean <= 0) {
    rlang::abort(paste0(
      "`mean` must be a number larger than 0, ",
      "not the number ",
      mean,
      "."
    ))
  }
  rlang::check_number_decimal(sd, min = 0)

  structure(list(type = "gamma", mean = mean, sd = sd), class = "distr_spec")
}


#' Specify a lognormal distribution (parameters on natural scale)
#' @param mean Mean on natural scale
#' @param sd Standard deviation on natural scale
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_lognormal(mean = 0.4, sd = 0.2)
#'
distr_lognormal <- function(mean, sd) {
  rlang::check_number_decimal(mean)
  if (mean <= 0) {
    rlang::abort(paste0(
      "`mean` must be a number larger than 0, ",
      "not the number ",
      mean,
      "."
    ))
  }
  rlang::check_number_decimal(sd, min = 0)

  structure(
    list(type = "lognormal", mean = mean, sd = sd),
    class = "distr_spec"
  )
}


#' Specify a lognormal distribution via log-scale parameters
#'
#' Assumption: log(Y) is normally distributed.
#'
#' @param meanlog Mean on log scale (= `log(median)` for lognormal)
#' @param sdlog Standard deviation on log scale
#' @return An object of class `distr_spec`.
#' @details Preferred constructor when fitting from quantiles, e.g.:
#'   `sdlog <- (log(q95) - log(q05)) / (qnorm(0.95) - qnorm(0.05))`;
#'   `meanlog <- log(median)`.
#' @family uncertainty
#' @export
#' @examples
#' # From quantiles (e.g. icp_subsoil_quantiles()$c)
#' q <- icp_subsoil_quantiles()$c
#' distr_lognormal_logscale(
#'   meanlog = log(q[["median"]]),
#'   sdlog = (log(q[["q95"]]) - log(q[["q05"]])) /
#'     (qnorm(0.95) - qnorm(0.05)))
#'
distr_lognormal_logscale <- function(meanlog, sdlog) {
  rlang::check_number_decimal(meanlog)
  rlang::check_number_decimal(sdlog)
  if (sdlog <= 0) {
    rlang::abort(paste0(
      "`sdlog` must be a number larger than 0, ",
      "not the number ",
      sdlog,
      "."
    ))
  }

  structure(
    list(type = "lognormal_logscale", meanlog = meanlog, sdlog = sdlog),
    class = "distr_spec"
  )
}


#' Specify a beta distribution via mean and standard deviation
#' @param mean Mean (0-1)
#' @param sd Standard deviation (0-1)
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_beta(mean = 0.8, sd = 0.1)
#'
distr_beta <- function(mean, sd) {
  rlang::check_number_decimal(sd, min = 0)
  rlang::check_number_decimal(mean)
  if (mean <= 0 || mean >= 1) {
    rlang::abort(paste0(
      "`mean` must be a number larger than 0 and smaller ",
      "than 1, not the number ",
      mean,
      "."
    ))
  }

  structure(list(type = "beta", mean = mean, sd = sd), class = "distr_spec")
}


#' Specify a triangular distribution (for asymmetric bounded uncertainty)
#' @param min_val Minimum plausible value
#' @param mode_val Most likely value (central estimate)
#' @param max_val Maximum plausible value
#' @return An object of class `distr_spec`.
#' @seealso Sampled via `mc2d::rtriang()`, see `sample_distr()`.
#' @family uncertainty
#' @export
#' @examples
#' distr_triangle(min_val = 0, mode_val = 5, max_val = 20)
#'
distr_triangle <- function(min_val, mode_val, max_val) {
  rlang::check_number_decimal(mode_val)
  rlang::check_number_decimal(min_val, max = as.double(mode_val))
  rlang::check_number_decimal(max_val, min = as.double(mode_val))

  structure(
    list(type = "triangle", min = min_val, mode = mode_val, max = max_val),
    class = "distr_spec"
  )
}


#' Specify a PERT distribution (for asymmetric bounded uncertainty)
#' @param min_val Minimum plausible value
#' @param mode_val Most likely value (central estimate)
#' @param max_val Maximum plausible value
#' @return An object of class `distr_spec`.
#' @seealso Sampled via `mc2d::rpert()`, see `sample_distr()`.
#' @family uncertainty
#' @export
#' @examples
#' distr_pert(min_val = 0, mode_val = 5, max_val = 20)
#'
distr_pert <- function(min_val, mode_val, max_val) {
  rlang::check_number_decimal(mode_val)
  rlang::check_number_decimal(min_val, max = as.double(mode_val))
  rlang::check_number_decimal(max_val, min = as.double(mode_val))

  structure(
    list(type = "pert", min = min_val, mode = mode_val, max = max_val),
    class = "distr_spec"
  )
}


#' Specify a split-PERT distribution (for asymmetric bounded uncertainty)
#'
#' Like `distr_pert()`, but with exactly half the draws falling between
#' `min_val` and `mode_val` and half between `mode_val` and `max_val`
#' (each half concentrated toward the mode via a Beta(4,1)/Beta(1,4) shape).
#' Unlike PERT, this forces the *median* (not just the mode) toward the
#' centre of the distribution - useful when you do not expect the biggest flag
#' of an asymmetric uncertainty range to contain most of the draws (which is
#' the case with PERT). See `sample_distr()` for the sampling implementation.
#'
#' @param min_val Minimum plausible value
#' @param mode_val Most likely value (central estimate)
#' @param max_val Maximum plausible value
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_split_pert(min_val = 1100, mode_val = 1300,
#'                  max_val = 1350)
#' sample_distr(distr_split_pert(1100, 1300, 1350), n = 5)
#'
distr_split_pert <- function(min_val, mode_val, max_val) {
  tolerance <- 1e-10

  rlang::check_number_decimal(mode_val)
  rlang::check_number_decimal(min_val, max = as.double(mode_val) + tolerance)
  rlang::check_number_decimal(max_val, min = as.double(mode_val) - tolerance)

  structure(
    list(type = "split_pert", min = min_val, mode = mode_val, max = max_val),
    class = "distr_spec"
  )
}


#' Specify a two-piece Student-t distribution (asymmetric uncertainty range)
#'
#' For ranges defined as a central value minus and plus one standard
#' deviation, with possibly different SDs below and above (e.g.
#' `min_val = mode_val - sigma_left`, `max_val = mode_val + sigma_right`).
#' Half the draws fall below `mode_val` and half above, so the median equals
#' `mode_val`. Each half is a half-t with SD `lambda * (mode_val - min_val)`
#' (left) or `lambda * (max_val - mode_val)` (right), truncated to
#' `[lower, upper]`.
#'
#' Unlike `distr_split_pert()`, `min_val` and `max_val` are not limits:
#' draws beyond them are possible, and their frequency is set by `nu`
#' (heavier tails for smaller `nu`). `nu = Inf` gives a two-piece normal, for
#' which `min_val` and `max_val` are the 15.9th and 84.1st percentiles (where
#' `lower` and `upper` do not bind).
#'
#' If `mode_val == lower`, the left half is a point mass at `lower`, so half
#' the draws equal `lower`.
#'
#' @param min_val Central value minus one SD (left).
#' @param mode_val Central value (median and mode of the distribution).
#' @param max_val Central value plus one SD (right).
#' @param nu Degrees of freedom of the t-distribution; `> 2` (finite SD) or
#'   `Inf` (normal). Default `Inf`.
#' @param lambda Multiplier of both SDs (calibration factor). Default `1`.
#' @param lower,upper Physically possible range; draws are truncated to it.
#'   Default `0` and `100`.
#' @return An object of class `distr_spec`.
#' @seealso [distr_split_pert()], [sample_distr()]
#' @family uncertainty
#' @export
#' @examples
#' distr_split_t(min_val = 5, mode_val = 10, max_val = 25)
#' sample_distr(distr_split_t(5, 10, 25), n = 5)
#'
distr_split_t <- function(
  min_val,
  mode_val,
  max_val,
  nu = Inf,
  lambda = 1,
  lower = 0,
  upper = 100
) {
  tolerance <- 1e-10

  rlang::check_number_decimal(lower)
  rlang::check_number_decimal(upper, min = as.double(lower))
  rlang::check_number_decimal(
    mode_val,
    min = as.double(lower) - tolerance,
    max = as.double(upper) + tolerance
  )
  rlang::check_number_decimal(min_val, max = as.double(mode_val) + tolerance)
  rlang::check_number_decimal(max_val, min = as.double(mode_val) - tolerance)
  rlang::check_number_decimal(lambda, min = 0)
  rlang::check_number_decimal(nu, allow_infinite = TRUE)

  if (nu <= 2) {
    rlang::abort(paste0("`nu` must exceed 2 (finite SD), not ", nu, "."))
  }

  structure(
    list(
      type = "split_t",
      min = min_val,
      mode = mode_val,
      max = max_val,
      nu = nu,
      lambda = lambda,
      lower = lower,
      upper = upper
    ),
    class = "distr_spec"
  )
}


#' Specify a fixed value (no uncertainty)
#' @param value The fixed value every draw returns.
#' @return An object of class `distr_spec`.
#' @family uncertainty
#' @export
#' @examples
#' distr_fixed(100)
#'
distr_fixed <- function(value) {
  structure(list(type = "fixed", value = value), class = "distr_spec")
}


#' Draw values from a distribution with optional truncation (rejection sampling)
#' @param draw_fun Function to draw values from the distribution (should
#'   accept a single argument `n`, the number of draws requested).
#' @param n Number of draws.
#' @param min Optional lower bound for truncation via rejection sampling.
#' @param max Optional upper bound for truncation via rejection sampling.
#' @param max_iter Maximum number of rejection rounds.
#' @return Numeric vector of length `n`.
#' @noRd
#'
sample_truncated <- function(
  draw_fun,
  n,
  min = NULL,
  max = NULL,
  max_iter = 1000
) {
  if (!is.null(min)) {
    rlang::check_number_decimal(min)
  }
  if (!is.null(max)) {
    rlang::check_number_decimal(max)
  }

  if (!is.null(min) && !is.null(max) && min >= max) {
    rlang::abort(paste0(
      "Truncation bound `min` (",
      min,
      ") must be smaller than `max` (",
      max,
      ")."
    ))
  }

  output <- numeric(0)
  iter <- 0

  while (length(output) < n) {
    iter <- iter + 1

    if (iter > max_iter) {
      rlang::abort(paste0(
        "Could not draw ",
        n,
        " values within the truncation bounds after ",
        max_iter,
        " attempts. The bounds may lie (almost) outside the ",
        "distribution."
      ))
    }

    x <- draw_fun(n - length(output))

    if (!is.null(min)) {
      x <- x[x > min]
    }

    if (!is.null(max)) {
      x <- x[x < max]
    }

    output <- c(output, x)
  }

  output[seq_len(n)]
} # End of 'sample_truncated()'


#' Sample draws from a distribution specification
#'
#' Dispatches on `spec$type` to the appropriate sampler. Normal, gamma,
#' lognormal (both parameterisations) and beta draws are truncated to
#' (`distr_min`, `distr_max`) by rejection sampling. Triangle and PERT draws
#' come from `mc2d::rtriang()` / `mc2d::rpert()` and split-PERT draws are
#' bounded by construction (`spec$min`, `spec$max`); split-t draws are
#' truncated to `spec$lower` and `spec$upper`. None of these use
#' `distr_min`/`distr_max`. `"fixed"` returns `spec$value` repeated `n`
#' times.
#'
#' @param spec A `distr_spec` object (see [distr_normal()] and the other
#'   `distr_*()` constructors).
#' @param n Number of draws.
#' @param distr_min Lower truncation bound (exclusive). Default `0`, i.e.
#'   strictly positive draws. `NULL` for no bound.
#' @param distr_max Upper truncation bound (exclusive), or `NULL` (default).
#' @return Numeric vector of length `n`.
#' @family uncertainty
#' @importFrom stats rnorm rgamma rlnorm rbeta runif
#' @importFrom mc2d rtriang rpert
#' @export
#' @examples
#' set.seed(1)
#' sample_distr(distr_normal(mean = 25, sd = 3), n = 5)
#' sample_distr(distr_split_t(min_val = 5, mode_val = 10, max_val = 25),
#'              n = 5)
#'
#' # Draws per type are easy to inspect visually:
#' hist(sample_distr(distr_split_pert(1100, 1300, 1350), n = 1000))
#'
# nolint start: cyclocomp_linter.
sample_distr <- function(spec, n = 1, distr_min = 0, distr_max = NULL) {
  if (!inherits(spec, "distr_spec")) {
    rlang::abort(paste0(
      "`spec` must be a distr_spec object, ",
      "not an object of class '",
      class(spec),
      "'."
    ))
  }

  # Short-circuit degenerate (zero-SD) specs before parameter conversion
  # or rejection sampling

  if (
    spec$type %in%
      c("normal", "gamma", "lognormal", "beta") &&
      isTRUE(spec$sd == 0)
  ) {
    val <- spec$mean

    if (
      (!is.null(distr_min) && val <= distr_min) ||
        (!is.null(distr_max) && val >= distr_max)
    ) {
      rlang::abort(paste0(
        "Degenerate `",
        spec$type,
        "` specification has `mean = ",
        val,
        "` (`sd = 0`), which lies outside the truncation bounds (",
        if (is.null(distr_min)) "-Inf" else distr_min,
        ", ",
        if (is.null(distr_max)) "Inf" else distr_max,
        ")."
      ))
    }

    # Parameter conversion would divide by zero
    return(rep(val, n))
  }

  if (spec$type == "lognormal_logscale" && isTRUE(spec$sdlog == 0)) {
    val <- exp(spec$meanlog)

    if (
      (!is.null(distr_min) && val <= distr_min) ||
        (!is.null(distr_max) && val >= distr_max)
    ) {
      rlang::abort(paste0(
        "Degenerate `lognormal_logscale` specification has `exp(meanlog) = ",
        val,
        "` (`sdlog = 0`), which lies outside the truncation bounds (",
        if (is.null(distr_min)) "-Inf" else distr_min,
        ", ",
        if (is.null(distr_max)) "Inf" else distr_max,
        ")."
      ))
    }

    return(rep(val, n))
  }

  switch(
    spec$type,
    normal = {
      sample_truncated(
        draw_fun = function(m) {
          rnorm(m, mean = spec$mean, sd = spec$sd)
        },
        n = n,
        min = distr_min,
        max = distr_max
      )
    },
    gamma = {
      p <- gamma_params(spec$mean, spec$sd)
      sample_truncated(
        draw_fun = function(m) {
          rgamma(m, shape = p$shape, rate = p$rate)
        },
        n = n,
        min = distr_min,
        max = distr_max
      )
    },
    lognormal = {
      p <- lnorm_params(spec$mean, spec$sd)
      sample_truncated(
        draw_fun = function(m) {
          rlnorm(m, meanlog = p$meanlog, sdlog = p$sdlog)
        },
        n = n,
        min = distr_min,
        max = distr_max
      )
    },
    lognormal_logscale = {
      sample_truncated(
        draw_fun = function(m) {
          rlnorm(m, meanlog = spec$meanlog, sdlog = spec$sdlog)
        },
        n = n,
        min = distr_min,
        max = distr_max
      )
    },
    beta = {
      p <- beta_params(spec$mean, spec$sd)
      sample_truncated(
        draw_fun = function(m) {
          rbeta(m, shape1 = p$alpha, shape2 = p$beta)
        },
        n = n,
        min = distr_min,
        max = distr_max
      )
    },
    triangle = {
      mc2d::rtriang(n = n, min = spec$min, mode = spec$mode, max = spec$max)
    },
    pert = {
      mc2d::rpert(n = n, min = spec$min, mode = spec$mode, max = spec$max)
    },
    split_pert = {
      # 50:50 split around the mode; each half is Beta-shaped
      # and concentrated toward the mode.
      # This way, the distribution is more concentrated around the mode
      # than a standard PERT.

      n_left <- floor(n / 2)
      n_right <- n - n_left

      # Left side: min -> mode, concentrated toward mode
      left <- if (spec$min == spec$mode) {
        rep(spec$mode, n_left)
      } else {
        spec$min +
          (spec$mode - spec$min) *
            rbeta(n_left, shape1 = 4, shape2 = 1)
      }

      # Right side: mode -> max, concentrated toward mode
      right <- if (spec$mode == spec$max) {
        rep(spec$mode, n_right)
      } else {
        spec$mode +
          (spec$max - spec$mode) *
            rbeta(n_right, shape1 = 1, shape2 = 4)
      }

      # Randomly mix the two halves
      sample(c(left, right))
    },
    split_t = {
      # 50:50 two-piece Student-t around the mode; min and max are the
      # mode -+ one SD (times lambda), not limits. Inverse-CDF sampling,
      # so each half has exactly 50 % of the mass in expectation and the
      # median equals the mode.

      q_split_t(
        u = runif(n),
        mode = spec$mode,
        sd_left = spec$mode - spec$min,
        sd_right = spec$max - spec$mode,
        nu = spec$nu,
        lambda = spec$lambda,
        lower = spec$lower,
        upper = spec$upper
      )
    },
    fixed = {
      rep(spec$value, n)
    },
    stop("Unknown distribution type: ", spec$type)
  )
} # End of 'sample_distr()'
# nolint end

#' Quantile function of a 50:50 two-piece Student-t
#'
#' Maps uniform probabilities `u` to values. `u < 0.5` maps to the left half,
#' `u >= 0.5` to the right half; each half is truncated to the feasible
#' range, so `u = 0` gives `lower` and `u = 1` gives `upper`.
#' Written as a quantile function so that correlated uniforms (e.g. a
#' Gaussian copula across layers of one profile) can be used later.
#'
#' @param u Numeric vector of probabilities in `[0, 1]`.
#' @param mode,sd_left,sd_right,nu,lambda,lower,upper See [distr_split_t()];
#'   `sd_left = mode - min`, `sd_right = max - mode`.
#' @return Numeric vector of the same length as `u`.
#' @importFrom stats pt qt
#' @noRd
#'
q_split_t <- function(
  u,
  mode,
  sd_left,
  sd_right,
  nu = Inf,
  lambda = 1,
  lower = 0,
  upper = 100
) {
  # t scale that gives an SD of lambda * sd (nu > 2)
  to_scale <- if (is.finite(nu)) sqrt((nu - 2) / nu) else 1
  s_left <- lambda * sd_left * to_scale
  s_right <- lambda * sd_right * to_scale

  x <- rep(mode, length(u))
  is_left <- u < 0.5

  # Left half: half-t below the mode, truncated at lower
  if (s_left > 0 && mode > lower) {
    p_left <- 2 * pt((mode - lower) / s_left, df = nu) - 1
    x[is_left] <-
      mode - s_left * qt(0.5 + p_left * (0.5 - u[is_left]), df = nu)
  }

  # Right half: half-t above the mode, truncated at upper
  if (s_right > 0 && upper > mode) {
    p_right <- 2 * pt((upper - mode) / s_right, df = nu) - 1
    x[!is_left] <-
      mode + s_right * qt(0.5 + p_right * (u[!is_left] - 0.5), df = nu)
  }

  pmin(pmax(x, lower), upper)
} # End of 'q_split_t()'


#' Quantile function of a distr_spec (untruncated)
#' @importFrom stats qbeta qgamma qlnorm qnorm
#' @importFrom mc2d qpert qtriang
#' @noRd
#'
q_distr <- function(spec, p) {
  switch(
    spec$type,
    normal = qnorm(p, mean = spec$mean, sd = spec$sd),
    gamma = {
      pr <- gamma_params(spec$mean, spec$sd)
      qgamma(p, shape = pr$shape, rate = pr$rate)
    },
    lognormal = {
      pr <- lnorm_params(spec$mean, spec$sd)
      qlnorm(p, meanlog = pr$meanlog, sdlog = pr$sdlog)
    },
    lognormal_logscale = qlnorm(p, meanlog = spec$meanlog, sdlog = spec$sdlog),
    beta = {
      pr <- beta_params(spec$mean, spec$sd)
      qbeta(p, shape1 = pr$alpha, shape2 = pr$beta)
    },
    triangle = mc2d::qtriang(
      p,
      min = spec$min,
      mode = spec$mode,
      max = spec$max
    ),
    pert = mc2d::qpert(p, min = spec$min, mode = spec$mode, max = spec$max),
    split_pert = q_split_pert(p, spec$min, spec$mode, spec$max),
    split_t = q_split_t(
      u = p,
      mode = spec$mode,
      sd_left = spec$mode - spec$min,
      sd_right = spec$max - spec$mode,
      nu = spec$nu,
      lambda = spec$lambda,
      lower = spec$lower,
      upper = spec$upper
    ),
    fixed = rep(spec$value, length(p)),
    rlang::abort(paste0("Unknown distribution type: ", spec$type))
  )
} # End of 'q_distr()'


#' Quantile function of the 50:50 split PERT used in sample_distr()
#'
#' Left half: min + (mode - min) * Beta(shape, 1); right half:
#' mode + (max - mode) * Beta(1, shape). Beta(shape, 1) has CDF t^shape and
#' Beta(1, shape) has CDF 1 - (1 - t)^shape, so the inverses are closed forms.
#' `min == mode` or `mode == max` need no special case.
#'
#' @param shape Shape of both halves (default 4, as in `sample_distr()`).
#' @noRd
#'
q_split_pert <- function(p, min, mode, max, shape = 4) {
  ifelse(
    p < 0.5,
    min + (mode - min) * (2 * p)^(1 / shape),
    mode + (max - mode) * (1 - (2 - 2 * p)^(1 / shape))
  )
}


#' CDF of the types that sample_distr() truncates (needed to truncate by
#' rescaling U). Triangle, PERT, split types and fixed ignore distr_min/max in
#' sample_distr() as well, so they are not needed here.
#' @importFrom stats pbeta pgamma plnorm pnorm
#' @noRd
#'
p_distr <- function(spec, x) {
  switch(
    spec$type,
    normal = pnorm(x, mean = spec$mean, sd = spec$sd),
    gamma = {
      pr <- gamma_params(spec$mean, spec$sd)
      pgamma(x, shape = pr$shape, rate = pr$rate)
    },
    lognormal = {
      pr <- lnorm_params(spec$mean, spec$sd)
      plnorm(x, meanlog = pr$meanlog, sdlog = pr$sdlog)
    },
    lognormal_logscale = plnorm(x, meanlog = spec$meanlog, sdlog = spec$sdlog),
    beta = {
      pr <- beta_params(spec$mean, spec$sd)
      pbeta(x, shape1 = pr$alpha, shape2 = pr$beta)
    },
    rlang::abort(paste0("No CDF needed for type '", spec$type, "'."))
  )
} # End of 'p_distr()'


#' Inverse-CDF counterpart of sample_distr() for given uniforms
#'
#' Truncation to (`distr_min`, `distr_max`) is exact: U is rescaled to the
#' probability interval of the truncation limits, which gives the same
#' distribution as rejection sampling.
#'
#' @param u Numeric vector of uniforms in (0, 1) (one per iteration).
#' @noRd
#'
sample_distr_u <- function(spec, u, distr_min = 0, distr_max = NULL) {
  if (!inherits(spec, "distr_spec")) {
    rlang::abort("`spec` must be a distr_spec object.")
  }

  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)

  truncatable <- c("normal", "gamma", "lognormal", "lognormal_logscale", "beta")

  if (spec$type %in% truncatable) {
    p_lo <- if (is.null(distr_min)) 0 else p_distr(spec, distr_min)
    p_hi <- if (is.null(distr_max)) 1 else p_distr(spec, distr_max)

    if (!(p_hi > p_lo)) {
      rlang::abort(paste0(
        "Truncation limits leave no probability mass for ",
        "distribution '",
        spec$type,
        "'."
      ))
    }

    u <- p_lo + u * (p_hi - p_lo)
  }

  q_distr(spec, u)
} # End of 'sample_distr_u()'
