#' Validate the depth-layer structure of a single soil profile.
#'
#' Performs structural and consistency checks on the depth boundaries of soil
#' profile layers (both forest floor and below-ground mineral layers).
#' Specifically, it checks for:
#' \itemize{
#'   \item \code{missing_depth} (error): Missing (\code{NA}) \code{depth_top}
#'     or \code{depth_bottom} in below-ground layers.
#'   \item \code{zero_thickness} (error): Layers where \code{depth_top} equals
#'     \code{depth_bottom}.
#'   \item \code{backwards_depth} (error): Layers where \code{depth_top} is
#'     greater than \code{depth_bottom}.
#'   \item \code{overlap} (error): Adjacent valid layers whose depth intervals
#'     overlap.
#'   \item \code{gap} (info): Discontinuities (gaps) between adjacent valid
#'     layers.
#'   \item \code{unsorted_input} (error): Layers not ordered by increasing
#'     \code{depth_top}, or forest-floor layers with missing depths placed
#'     below (or with depths overlapping/exceeding) valid layers.
#' }
#'
#' @param profile_data A data frame containing one profile's layer records.
#' @param depth_top_col,depth_bottom_col Column names for layer depth
#'   boundaries. Defaults "depth_top", "depth_bottom".
#' @param layer_id_col Optional column identifying each layer/horizon -
#'   used for readable issue reports. If NULL, row numbers are used.
#' @param is_below_ground A non-NA logical vector of length nrow(profile_data)
#'   indicating which layers are below-ground (TRUE) and which are forest floor
#'   (FALSE). Defaults to layers where !is.na(depth_bottom) and
#'   depth_bottom > 0.
#'
#' @return A named list with three elements:
#' \describe{
#'   \item{\code{valid}}{Logical scalar; \code{TRUE} if no issues with
#'     \code{severity == "error"} were detected (informational \code{"gap"}
#'     issues do not invalidate a profile).}
#'   \item{\code{issues}}{A data frame with one row per detected issue (0 rows
#'     if none) and columns \code{check}, \code{severity}, \code{layer_id},
#'     \code{depth_top}, \code{depth_bottom}, and \code{detail}.}
#'   \item{\code{checks}}{A named logical vector (\code{missing_depth},
#'     \code{zero_thickness}, \code{backwards_depth}, \code{overlap},
#'     \code{gap}, \code{unsorted_input}) indicating whether at least one issue
#'     was found in each category.}
#' }
#' @noRd
# nolint start: cyclocomp_linter.
validate_profile_depths <- function(
  profile_data,
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  layer_id_col = NULL,
  is_below_ground = NULL
) {
  # Argument validation ---

  if (!is.data.frame(profile_data)) {
    rlang::abort("`profile_data` must be a data frame (or tibble).")
  }

  if (nrow(profile_data) == 0) {
    rlang::abort("`profile_data` has zero rows.")
  }

  rlang::check_string(depth_top_col)
  rlang::check_string(depth_bottom_col)

  if (!is.null(layer_id_col)) {
    rlang::check_string(layer_id_col)
  }

  required_cols <- c(depth_top_col, depth_bottom_col,
                     layer_id_col) # No problem if NULL
  missing_cols <- setdiff(required_cols, names(profile_data))

  if (length(missing_cols) > 0) {
    rlang::abort(c(
      "Column(s) not found in `profile_data`:",
      "x" = paste(missing_cols, collapse = ", ")
    ))
  }

  if (
    !is.numeric(profile_data[[depth_top_col]]) ||
      !is.numeric(profile_data[[depth_bottom_col]])
  ) {
    rlang::abort(paste0(
      "`",
      depth_top_col,
      "` and `",
      depth_bottom_col,
      "` must be numeric."
    ))
  }

  if (
    !is.null(is_below_ground) &&
      (!is.logical(is_below_ground) ||
         length(is_below_ground) != nrow(profile_data))
  ) {
    rlang::abort(paste0(
      "`is_below_ground` must be a logical vector of ",
      "length nrow(profile_data)."
    ))
  }

  if (
    !is.null(is_below_ground) &&
      any(is.na(is_below_ground))
  ) {
    rlang::abort(paste0("`is_below_ground` must not contain any NA values."))
  }

  if (is.null(is_below_ground)) {
    is_below_ground <-
      !is.na(profile_data[[depth_bottom_col]]) &
      profile_data[[depth_bottom_col]] > 0
  }

  depth_top <- profile_data[[depth_top_col]]
  depth_bottom <- profile_data[[depth_bottom_col]]

  layer_id <- if (!is.null(layer_id_col)) {
    as.character(profile_data[[layer_id_col]])
  } else {
    paste0("row_", seq_len(nrow(profile_data)))
  }

  add_issue <- function(check, severity, idx, detail) {
    if (length(idx) == 0) {
      return(NULL)
    }

    data.frame(
      check = check,
      severity = severity,
      layer_id = layer_id[idx],
      depth_top = depth_top[idx],
      depth_bottom = depth_bottom[idx],
      detail = detail,
      stringsAsFactors = FALSE
    )
  }

  issues <- list()

  # Missing depths ---

  # Forest floor layers can be NA

  idx <- which(is_below_ground & (is.na(depth_top) | is.na(depth_bottom)))

  issues$missing_depth <- add_issue(
    "missing_depth",
    "error",
    idx,
    "depth_top or depth_bottom is NA"
  )

  has_depths <- !is.na(depth_top) & !is.na(depth_bottom)

  # Zero-thickness layers ---

  idx <- which(has_depths & depth_top == depth_bottom)

  issues$zero_thickness <- add_issue(
    "zero_thickness",
    "error",
    idx,
    "depth_top equals depth_bottom"
  )

  # Backwards depths (top > bottom) ---

  idx <- which(has_depths & depth_top > depth_bottom)

  issues$backwards_depth <- add_issue(
    "backwards_depth",
    "error",
    idx,
    "depth_top is greater than depth_bottom"
  )

  # Overlap or unsorted ---

  # Only among "clean" layers: real depths, non-zero-thickness, not backwards
  clean <- has_depths & depth_top < depth_bottom
  ff_has_no_depths <-
    !is_below_ground & (is.na(depth_top) | is.na(depth_bottom))

  overlap_issues <- NULL
  gap_issues <- NULL
  unsorted_issue <- NULL
  unsorted_ff_issue <- NULL

  # Any NA depth layers should be forest floor layers and be located
  # on top of the profile

  if (sum(clean) >= 1 && any(ff_has_no_depths)) {
    top_clean_orig <- depth_top[clean]

    unsorted_ff_issue_needed <-
      # Any non-NA depths (in a layer where only one bound is NA)
      # should be < the clean layers
      any(
        depth_top[ff_has_no_depths] >= min(top_clean_orig),
        depth_bottom[ff_has_no_depths] > min(top_clean_orig),
        na.rm = TRUE
      ) ||
      # Any ff_has_no_depth should be located above the clean layers
      max(which(ff_has_no_depths)) > min(which(clean))
  }

  if (sum(clean) > 1) {
    top_clean_orig <- depth_top[clean]

    unsorted_issue_needed <- !identical(
      order(top_clean_orig),
      seq_len(sum(clean))
    )

    ord <- order(top_clean_orig)
    top_clean <- top_clean_orig[ord]
    bottom_clean <- depth_bottom[clean][ord]
    id_clean <- layer_id[clean][ord]

    for (i in seq_len(length(top_clean) - 1)) {
      if (top_clean[i + 1] < bottom_clean[i]) {
        overlap_issues <- rbind(
          overlap_issues,
          data.frame(
            check = "overlap",
            severity = "error",
            layer_id = paste(id_clean[i], id_clean[i + 1], sep = " & "),
            depth_top = top_clean[i + 1],
            depth_bottom = bottom_clean[i],
            detail = paste0(
              "Layers '",
              id_clean[i],
              "' and '",
              id_clean[i + 1],
              "' overlap."
            ),
            stringsAsFactors = FALSE
          )
        )
      } else if (top_clean[i + 1] > bottom_clean[i]) {
        gap_issues <- rbind(
          gap_issues,
          data.frame(
            check = "gap",
            severity = "info",
            layer_id = paste(id_clean[i], id_clean[i + 1], sep = " & "),
            depth_top = bottom_clean[i],
            depth_bottom = top_clean[i + 1],
            detail = paste0(
              "Gap between '",
              id_clean[i],
              "' and '",
              id_clean[i + 1],
              "' (not a problem for 'calc_stocks()')."
            ),
            stringsAsFactors = FALSE
          )
        )
      }
    }

    if (unsorted_issue_needed) {
      unsorted_issue <- data.frame(
        check = "unsorted_input",
        severity = "error",
        layer_id = NA_character_,
        depth_top = NA_real_,
        depth_bottom = NA_real_,
        detail = "Input rows were not already sorted by depth_top.",
        stringsAsFactors = FALSE
      )
    }

    if (any(ff_has_no_depths) && unsorted_ff_issue_needed) {
      unsorted_ff_issue <- data.frame(
        check = "unsorted_input",
        severity = "error",
        layer_id = NA_character_,
        depth_top = NA_real_,
        depth_bottom = NA_real_,
        detail = paste0(
          "Forest floor layers with any missing depths were not ",
          "located above the below-ground layers or were not ",
          "sorted by any non-missing depth_top or depth_bottom."
        ),
        stringsAsFactors = FALSE
      )
    }
  } # End of "if (sum(clean) > 1)"

  issues$overlap <- overlap_issues
  issues$gap <- gap_issues
  issues$unsorted_input <- unsorted_issue
  issues$unsorted_ff_input <- unsorted_ff_issue

  issues_df <- issues %>%
    compact() %>%
    bind_rows()

  if (nrow(issues_df) == 0) {
    issues_df <- data.frame(
      check = character(0),
      severity = character(0),
      layer_id = character(0),
      depth_top = numeric(0),
      depth_bottom = numeric(0),
      detail = character(0)
    )
  }

  rownames(issues_df) <- NULL

  check_names <- c(
    "missing_depth",
    "zero_thickness",
    "backwards_depth",
    "overlap",
    "gap",
    "unsorted_input"
  )

  checks <- stats::setNames(check_names %in% issues_df$check, check_names)

  list(
    valid = !any(issues_df$severity == "error"),
    issues = issues_df,
    checks = checks
  )
} # End of 'validate_profile_depths()'
# nolint end

#' Unique non-missing values of a column, or numeric(0) if the column is
#' NULL or absent
#'
#' @param data Data frame.
#' @param col Column name, or `NULL`.
#' @param mode "numeric" (default) or "character". If "numeric", the output
#'  is coerced to numeric (e.g. for depth columns); if "character
#'  the output is coerced to character (e.g. for profile ID columns); if NULL
#'  the output is not coerced.
#' @return A numeric vector.
#' @importFrom stats na.omit
#' @noRd
#'
unique_value <- function(data, col, mode = c("numeric", "character")) {
  if (!is.null(mode)) {
    mode <- rlang::arg_match(mode)
  }

  if (is.null(col) || !col %in% names(data)) {
    return(numeric(0))
  }

  if (!is.null(mode)) {
    if (mode == "numeric") {
      return(as.numeric(unique(na.omit(data[[col]]))))
    } else if (mode == "character") {
      return(as.character(unique(na.omit(data[[col]]))))
    }
  }

  unique(na.omit(data[[col]]))
} # End of 'unique_value()'


#' Suggest the closest available column name
#'
#' @param col A (misspelled) column name.
#' @param available Available column names.
#' @param exclude Column names to ignore (e.g. the required columns that
#'  have already been checked).
#' @return A string like " Did you mean 'x'?", or "".
#' @importFrom utils adist
#' @noRd
#'
suggest_column <- function(col, available, exclude = character(0)) {
  candidates <- setdiff(available, exclude)
  if (length(candidates) == 0) {
    return("")
  }

  d <- adist(col, candidates)[1, ]
  best <- which.min(d)

  if (d[best] <= max(2, nchar(col) %/% 4)) {
    paste0(" Did you mean '", candidates[best], "'?")
  } else {
    ""
  }
} # End of 'suggest_column()'


#' Check whether the required columns exist
#'
#' To run at the start of `calc_stocks()`, before `complete_columns()` (which
#' adds the optional columns as `NA`; without this check, a misspelled column
#' name would silently end up as an all-`NA` column).
#'
#' Required: profile id, depths, slope, concentration, stock depth.
#' Required unless declared absent with `NULL` (see `as_param_spec()`):
#' bulk density and coarse fragments (if there are below-ground layers), and
#' areal mass (if there are forest floor layers, i.e. `depth_bottom <= 0`).
#' The `_min`/`_max` columns are optional (see `complete_columns()`).
#'
#' @param data Data frame (all profiles).
#' @param profile_id_col,depth_top_col,depth_bottom_col,slope_col Column names.
#' @param conc,bulk_density,areal_mass,coarse_fragment_vol,depth_stock
#'   `param_spec` objects (after `as_param_spec()`).
#' @return `invisible(TRUE)`; aborts if columns are missing.
#' @importFrom stats setNames
#' @noRd
#'
check_input_columns <- function(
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
) {
  absent <- function(spec) isTRUE(attr(spec, "absent"))
  available <- names(data)

  report <- function(cols) {
    cols <- unique(cols[!cols %in% available])

    if (length(cols) == 0) {
      return(invisible(NULL))
    }

    msgs <- vapply(
      cols,
      function(col) {
        paste0("'", col, "'", suggest_column(col, available))
      },
      character(1)
    )

    rlang::abort(c(
      "Column(s) not found in `data`:",
      stats::setNames(unname(msgs), rep("x", length(msgs)))
    ))
  }

  report(c(
    profile_id_col,
    depth_top_col,
    depth_bottom_col,
    slope_col,
    conc$value_col,
    depth_stock$value_col
  ))

  has_forest_floor <- any(data[[depth_bottom_col]] <= 0, na.rm = TRUE)
  has_below_ground <- any(data[[depth_bottom_col]] > 0, na.rm = TRUE)

  if (has_forest_floor) {
    if (absent(areal_mass)) {
      rlang::abort(paste0(
        "The data contain forest floor layers ",
        "(`",
        depth_bottom_col,
        "` <= 0), but `areal_mass` ",
        "is NULL."
      ))
    }

    report(areal_mass$value_col)
  }

  if (has_below_ground) {
    if (!absent(bulk_density)) {
      report(bulk_density$value_col)
    }
    if (!absent(coarse_fragment_vol)) {
      report(coarse_fragment_vol$value_col)
    }

    if (
      absent(bulk_density) &&
        absent(areal_mass) &&
        !"density_fine_earth" %in% available
    ) {
      rlang::abort(paste0(
        "No density information for the below-ground ",
        "layers: `bulk_density` and `areal_mass` are NULL ",
        "and there is no 'density_fine_earth' column."
      ))
    }
  }

  invisible(TRUE)
} # End of 'check_input_columns()'


#' Add absent optional columns to the dataset as NA
#'
#' Adds the columns that may legitimately be absent: the `min_col`/`max_col`
#' of every `param_spec` (a dataset without uncertainty ranges), the
#' `areal_mass` value column (a dataset without forest floor or organic
#' layers), the `bulk_density` value column (a dataset without mineral layers),
#' and the gap-fill columns (a dataset without gap-filling). A column
#' that does not exist then behaves like a column with only `NA`,
#' which the downstream code can handle with one rule.
#' Required value columns (concentration, coarse fragments,
#' stock depth) are not added; their presence is validated elsewhere.
#'
#' @param data Data frame (all profiles).
#' @param conc,bulk_density,areal_mass,coarse_fragment_vol,depth_stock
#'   `param_spec` objects.
#' @return `data` with the absent optional columns added.
#' @noRd
#'
complete_columns <- function(
  data,
  conc,
  bulk_density,
  areal_mass,
  coarse_fragment_vol,
  depth_stock
) {
  specs <- list(
    conc,
    bulk_density,
    areal_mass,
    coarse_fragment_vol,
    depth_stock
  )

  optional <- character(0)
  for (spec in specs) {
    if (isTRUE(attr(spec, "absent"))) {
      data[[spec$value_col]] <- NA_real_
    }

    # NULL (no uncertainty range by design) drops out of c()
    optional <- c(optional, spec$min_col, spec$max_col)
  }

  optional <- c(
    optional,
    "density_fine_earth",
    "density_fine_earth_min",
    "density_fine_earth_max"
  )

  for (col in setdiff(unique(optional), names(data))) {
    data[[col]] <- NA_real_
  }

  if (!"gapfill_flag" %in% names(data)) {
    data[["gapfill_flag"]] <- NA_character_
  }

  data
} # End of 'complete_columns()'


#' Does each row have a complete uncertainty range for a variable?
#'
#' @param data Data frame.
#' @param spec A `param_spec` object.
#' @return Logical vector (length `nrow(data)`); all `FALSE` if the spec has
#'   no uncertainty columns (`min_col`/`max_col` `NULL`).
#' @noRd
#'
has_range <- function(data, spec) {
  if (is.null(spec$min_col) || is.null(spec$max_col)) {
    return(rep(FALSE, nrow(data)))
  }

  !is.na(data[[spec$min_col]]) & !is.na(data[[spec$max_col]])
}


#' Classify layers by the variables that describe them (NA if not usable)
#'
#' One rule, used by `build_layer_specs()` and by the point estimate in
#' `calc_stock_profile()`. The class determines which variables describe the
#' layer, and a layer is only classified if it has all of them:
#' \describe{
#'   \item{forest_floor}{Not below-ground: concentration and areal mass
#'     required.}
#'   \item{use_gapfilled}{Below-ground, with a `gapfill_flag`: density of
#'     fine earth and coarse fragments required.}
#'   \item{use_areal_mass}{Below-ground, with an areal mass that has an
#'     uncertainty range (e.g. peat): concentration and areal mass required.
#'     Under `uncertainty_method = "none"` any areal mass qualifies;
#'     under `"monte_carlo"` the areal mass must have an uncertainty range,
#'     or neither areal mass nor bulk density has one (the areal mass is then
#'     preferred, as it is determined in situ).}
#'   \item{use_bulk_density}{All other below-ground layers: concentration,
#'     bulk density and coarse fragments required. This includes layers with
#'     an areal mass without range, whose bulk density is derived from it.}
#'   \item{`NA`}{The layer lacks (one of) the inputs of its class and is not
#'     used in the stock calculation.}
#' }
#'
#' Coarse fragments are mandatory, except for layers with an areal mass
#' (also if classified as `use_bulk_density`): they are used if reported and
#' assumed to be 0 vol% otherwise.
#'
#' The result is independent of the layer depths: combine it with the depth
#' conditions (above bedrock) at the call site.
#'
#' @param profile_data Data frame for one profile (or for all profiles; after
#'   `complete_columns()`).
#' @param conc,bulk_density,areal_mass,coarse_fragment_vol `param_spec`
#'   objects of the respective types.
#' @param is_below_ground Logical vector (length `nrow(profile_data)`), without
#'   `NA`.
#' @param uncertainty_method `"none"` (central point estimate only) or
#'   `"monte_carlo"` (central point estimate plus a Monte Carlo-propagated 95 %
#'   uncertainty interval for every output variable).
#' @param require_coarse_fragments If `FALSE`, coarse fragments are not
#'   required (only for verifying the presence of coarse fragment data).
#' @return Character vector (length `nrow(profile_data)`): one of
#'   `"forest_floor"`, `"use_gapfilled"`, `"use_areal_mass"`,
#'   `"use_bulk_density"`, or `NA`.
#' @importFrom dplyr case_when
#' @noRd
#'
classify_layer_type <- function(
  profile_data,
  conc,
  bulk_density,
  areal_mass,
  coarse_fragment_vol,
  is_below_ground,
  uncertainty_method = c("none", "monte_carlo"),
  require_coarse_fragments = TRUE
) {
  uncertainty_method <- rlang::arg_match(uncertainty_method)

  n <- nrow(profile_data)

  if (
    !is.logical(is_below_ground) ||
      length(is_below_ground) != n ||
      anyNA(is_below_ground)
  ) {
    rlang::abort(paste0(
      "`is_below_ground` must be a logical vector without ",
      "NA, of length equal to the number of rows."
    ))
  }

  has <- function(col) {
    if (col %in% names(profile_data)) {
      !is.na(profile_data[[col]])
    } else {
      rep(FALSE, n)
    }
  }

  # nolint start: object_usage_linter.

  has_conc <- has(conc$value_col)
  has_bd <- has(bulk_density$value_col)
  has_am <- has(areal_mass$value_col)
  has_dens_fe <- has("density_fine_earth")

  has_cf <- if (require_coarse_fragments) {
    has(coarse_fragment_vol$value_col)
  } else {
    rep(TRUE, n)
  }

  # Areal mass WITH a complete uncertainty range
  has_am_range <- if (any(has_am)) {
    has_am & has_range(profile_data, areal_mass)
  } else {
    rep(FALSE, n)
  }

  # Bulk density WITH a complete uncertainty range
  has_bd_range <- if (any(has_bd)) {
    has_bd & has_range(profile_data, bulk_density)
  } else {
    rep(FALSE, n)
  }

  # Under uncertainty method "none": only the central areal mass estimate
  # needs to be available
  # Under uncertainty method "monte_carlo": the areal mass must have a
  # complete uncertainty range (min/max), or it should not and bulk density
  # should neither in that case

  # Note: the disadvantage of this approach is that the central estimate
  # thus depends on the uncertainty method. A layer with an areal mass but
  # no range, and a bulk density with a range, uses the areal mass under
  # "none" but the bulk density under Monte Carlo.
  # In practice, however, it should not matter too much as one is often
  # a converted version of the other (with areal_mass the value that was
  # originally determined)

  use_am <- if (uncertainty_method == "none") {
    has_am
  } else {
    has_am & (has_am_range | !has_bd_range)
  }

  is_gapfilled <- if ("gapfill_flag" %in% names(profile_data)) {
    !is.na(density_gapfill_method(profile_data[["gapfill_flag"]]))
  } else {
    rep(FALSE, n)
  }

  # Class
  type <- case_when(
    !is_below_ground ~ "forest_floor",
    is_gapfilled ~ "use_gapfilled",
    use_am ~ "use_areal_mass",
    TRUE ~ "use_bulk_density"
  )

  # Required inputs per class
  usable <- case_when(
    type == "forest_floor" ~ has_conc & has_am,
    type == "use_gapfilled" ~ has_dens_fe & has_cf,
    type == "use_areal_mass" ~ has_conc & has_am,
    type == "use_bulk_density" ~ has_conc & has_bd & (has_cf | has_am)
  )

  # nolint end

  type[!usable] <- NA_character_

  type
} # End of 'classify_layer_type()'


#' Warn about layers excluded because coarse fragments are missing
#'
#' @param data Layer data (after `complete_columns()`).
#' @param profile_id_col,depth_bottom_col Column names.
#' @inheritParams classify_layer_type
#' @return `NULL`, invisibly.
#' @importFrom utils head
#' @noRd
warn_missing_coarse_fragments <- function(
  data,
  conc,
  bulk_density,
  areal_mass,
  coarse_fragment_vol,
  profile_id_col,
  depth_bottom_col
) {
  is_bg <- !is.na(data[[depth_bottom_col]]) & data[[depth_bottom_col]] > 0

  type_with <- classify_layer_type(
    data,
    conc,
    bulk_density,
    areal_mass,
    coarse_fragment_vol,
    is_bg,
    require_coarse_fragments = TRUE
  )

  type_without <- classify_layer_type(
    data,
    conc,
    bulk_density,
    areal_mass,
    coarse_fragment_vol,
    is_bg,
    require_coarse_fragments = FALSE
  )

  dropped <- is_bg & is.na(type_with) & !is.na(type_without)

  if (!any(dropped)) {
    return(invisible(NULL))
  }

  ids <- unique(data[[profile_id_col]][dropped])

  rlang::warn(c(
    paste0(
      sum(dropped),
      " below-ground layer(s) in ",
      length(ids),
      " profile(s) have all inputs for a stock except coarse fragments ",
      "('",
      coarse_fragment_vol$value_col,
      "') and are excluded from the ",
      "calculation."
    ),
    "i" = paste0(
      "Gap-fill coarse fragments during data preparation if ",
      "appropriate. Profile(s): ",
      paste(utils::head(ids, 10), collapse = ", "),
      if (length(ids) > 10) ", ..." else ""
    )
  ))

  invisible(NULL)
} # End of 'warn_missing_coarse_fragments()'


#' Slope input: a column name, or a number (e.g. `slope_col = 0` for flat sites)
#'
#' @return list(data, slope_col): `data` gets a constant column if needed.
#' @noRd
#'
resolve_slope_input <- function(slope_col, data) {
  if (is.numeric(slope_col) && length(slope_col) == 1 && !is.na(slope_col)) {
    if (slope_col < 0) {
      rlang::abort("A constant `slope_col` must be >= 0.")
    }

    data[[".const_slope"]] <- as.numeric(slope_col)

    return(list(data = data, slope_col = ".const_slope"))
  }

  if (!rlang::is_string(slope_col)) {
    rlang::abort("`slope_col` must be a column name (string) or a number.")
  }

  list(data = data, slope_col = slope_col)
} # End of 'resolve_slope_input()'


#' Convert slope to degrees if it is in percent
#' @noRd
#'
slope_to_degrees <- function(x, slope_unit = c("degrees", "percent")) {
  slope_unit <- rlang::arg_match(slope_unit)

  if (slope_unit == "percent") atan(x / 100) * 180 / pi else x
} # End of 'slope_to_degrees()'


#' If the DEFAULT min/max columns of a spec do not exist, make it "fixed"
#'
#' Only for `uncertainty_method = "monte_carlo"` (otherwise ranges are not
#' used) and only if the user did not name the range columns. If only one of
#' the two columns exists, nothing changes: `check_input_columns()` reports it.
#'
#' @return The spec; attribute `fixed_reason = "no_range_columns"` if switched.
#' @noRd
# nolint start: cyclocomp_linter.
resolve_range_columns <- function(spec, data, uncertainty_method) {
  if (
    uncertainty_method != "monte_carlo" ||
      isTRUE(attr(spec, "absent")) ||
      is.null(spec$min_col) ||
      is.null(spec$max_col) ||
      !isTRUE(attr(spec, "range_cols_default"))
  ) {
    return(spec)
  }

  range_cols <- c(spec$min_col, spec$max_col)

  if (any(range_cols %in% names(data))) {
    return(spec)
  }

  spec["min_col"] <- list(NULL)
  spec["max_col"] <- list(NULL)
  spec$distribution <- "fixed"
  attr(spec, "fixed_reason") <- "no_range_columns"
  attr(spec, "range_cols_tried") <- range_cols

  spec
} # End of 'resolve_range_columns()'
# nolint end

#' Monte Carlo with only fixed inputs would return zero-width intervals
#' @noRd
#'
check_not_all_fixed <- function(specs, uncertainty_method) {
  is_fixed_spec <- function(spec) {
    isTRUE(attr(spec, "absent")) || identical(spec$distribution, "fixed")
  }

  if (uncertainty_method != "monte_carlo") {
    return(invisible(NULL))
  }

  if (all(vapply(specs, is_fixed_spec, logical(1)))) {
    rlang::abort(c(
      paste0(
        "`uncertainty_method = \"monte_carlo\"`, but every input is ",
        "fixed (no uncertainty range found or supplied)."
      ),
      "i" = paste0(
        "Use `uncertainty_method = \"none\"`, or supply min/max ",
        "columns (see `param_spec()`)."
      ),
      "i" = paste0(
        "Check the column names of the `_min` / `_max` ",
        "columns if you expected a range."
      )
    ))
  }

  invisible(NULL)
} # End of 'check_not_all_fixed()'


#' Message listing the variables that were switched to "fixed"
#' @importFrom stats setNames
#' @noRd
#'
inform_fixed_inputs <- function(specs, data) {
  switched <- Filter(
    function(s) {
      identical(attr(s, "fixed_reason"), "no_range_columns")
    },
    specs
  )

  if (length(switched) == 0) {
    return(invisible(NULL))
  }

  lines <- vapply(
    switched,
    function(s) {
      tried <- attr(s, "range_cols_tried")

      central <- s$value_col

      hint <- paste0(
        vapply(
          tried,
          suggest_column,
          character(1),
          available = names(data),
          exclude = central
        ),
        collapse = ""
      )

      paste0(
        "`",
        s$param_type,
        "`: no columns '",
        tried[1],
        "' and '",
        tried[2],
        "'; treated as exactly known.",
        hint
      )
    },
    character(1)
  )

  rlang::inform(c(
    "No uncertainty range columns found for:",
    stats::setNames(unname(lines), rep("*", length(lines))),
    "i" = paste0(
      "Name the range columns in `param_spec()` if ",
      "they exist under other names."
    )
  ))

  invisible(NULL)
} # End of 'inform_fixed_inputs()'


#' Constant inputs (numbers) become a constant column in `data`
#' @noRd
#'
add_constant_columns <- function(data, specs) {
  for (spec in specs) {
    val <- attr(spec, "constant")
    if (!is.null(val)) data[[spec$value_col]] <- val
  }

  data
}


#' A constant `depth_stock` must not truncate the target depth
#'
#' The target depth is orthogonal (e.g. 100 cm); the stock depth is vertical.
#' On a slope the vertical depth needed is `target / cos(slope)`.
#'
#' @noRd
#'
check_constant_depth_stock <- function(
  depth_stock,
  depth_compartments,
  max_slope_deg
) {
  const <- attr(depth_stock, "constant")

  if (is.null(const) || !is.finite(max_slope_deg)) {
    return(invisible(NULL))
  }

  target_ort <- max(depth_compartments$depth_bottom, na.rm = TRUE)
  needed <- target_ort / cos(max_slope_deg * pi / 180)

  if (const < needed) {
    rlang::warn(c(
      paste0(
        "`depth_stock = ",
        const,
        "` cm (vertical) is smaller than the ",
        "vertical depth needed for the deepest compartment (",
        target_ort,
        " cm orthogonal = ",
        round(needed, 1),
        " cm vertical at the steepest slope, ",
        round(max_slope_deg, 1),
        " degrees). Stocks are capped at ",
        const,
        " cm."
      ),
      "i" = paste0(
        "Use a safe value, e.g. `depth_stock = 200` (enough up to ",
        "a 60-degree slope for a 100 cm target) if you didn't ",
        "encounter bedrock."
      )
    ))
  }

  invisible(NULL)
} # End of 'check_constant_depth_stock()'


#' Optional `areal_mass`: not needed (and no column required) without forest
#' floor
#'
#' The default column 'areal_mass' may be absent if there are no forest floor
#' layers. A column you named yourself that does not exist is still an error.
#'
#' @noRd
#'
resolve_areal_mass_default <- function(areal_mass, data, has_forest_floor) {
  if (
    isTRUE(attr(areal_mass, "absent")) ||
      areal_mass$value_col %in% names(data) ||
      has_forest_floor
  ) {
    return(areal_mass)
  }

  if (identical(areal_mass$value_col, "areal_mass")) {
    return(as_param_spec(NULL, "areal_mass"))
  }

  rlang::abort(c(
    "Column(s) not found in `data`:",
    x = paste0(
      "'",
      areal_mass$value_col,
      "'",
      suggest_column(areal_mass$value_col, names(data))
    )
  ))
}


#' All input resolution in one place
#'
#' @return list(data, specs, slope_col)
#' @noRd
#'
resolve_input_specs <- function(
  data,
  uncertainty_method,
  depth_bottom_col,
  slope_col,
  conc,
  bulk_density,
  areal_mass,
  coarse_fragment_vol,
  depth_stock
) {
  slope <- resolve_slope_input(slope_col, data)
  data <- slope$data

  specs <- list(
    conc = as_param_spec(conc, "concentration", "conc"),
    bulk_density = as_param_spec(bulk_density, "bulk_density", "bulk_density"),
    areal_mass = as_param_spec(areal_mass, "areal_mass", "areal_mass"),
    coarse_fragment_vol = as_param_spec(
      coarse_fragment_vol,
      "coarse_fragment_vol",
      "coarse_fragment_vol"
    ),
    depth_stock = as_param_spec(depth_stock, "depth_stock", "depth_stock")
  )

  has_forest_floor <- depth_bottom_col %in%
    names(data) &&
    any(data[[depth_bottom_col]] <= 0, na.rm = TRUE)

  specs$areal_mass <- resolve_areal_mass_default(
    specs$areal_mass,
    data,
    has_forest_floor
  )

  data <- add_constant_columns(data, specs)

  specs[] <- lapply(
    specs,
    resolve_range_columns,
    data = data,
    uncertainty_method = uncertainty_method
  )

  inform_fixed_inputs(specs, data)
  check_not_all_fixed(specs, uncertainty_method)

  list(data = data, specs = specs, slope_col = slope$slope_col)
} # End of 'resolve_input_specs()'
