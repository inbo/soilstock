#' Describe the columns of the calc_stocks() output
#'
#' @param data The dataset to describe (e.g. the output of `calc_stocks()`
#'   after the columns to publish were selected).
#' @param conc `param_spec("concentration", ...)`, with `element`, `label` and
#'   `prefix` for informative descriptions (see `stock_labels()`).
#' @param stock_unit Output unit of the stocks, e.g. `"Mg ha-1"`. The mass
#'   unit of `density_fine_earth` is one step below that of the stock (e.g.
#'   kg m-3 for a stock in Mg or t per area unit).
#' @param depth_compartments Dataframe defining the depth compartments for
#'   which stocks are supposed to be calculated, with `"default"` or
#'   `"default_forest"` as shortcuts for the default depth compartments.
#' @param coarse_fragment_vol `param_spec("coarse_fragment_vol", ...)`; its
#'   unit is the unit of `vol_fine_earth`.
#' @return A data frame with `column_name`, `unit`, `description`, for every
#'   column that `calc_stocks()` can return (point estimates and `_min`/`_max`).
#' @family summary and output
#' @importFrom stringr str_to_sentence
#' @noRd
# nolint start: cyclocomp_linter.
describe_stock_columns <- function(
  data,
  conc,
  stock_unit = "Mg ha-1",
  depth_compartments = "default",
  coarse_fragment_vol = param_spec("coarse_fragment_vol")
) {
  lab <- stock_labels(conc, stock_unit)

  comps <- if (identical(depth_compartments, "default")) {
    resolve_depth_compartments(depth_compartments, FALSE)
  } else if (identical(depth_compartments, "default_forest")) {
    resolve_depth_compartments(depth_compartments, TRUE)
  } else {
    # Assuming this has been validated before
    depth_compartments
  }

  comps$name[comps$name == ""] <- "total"

  prefix <- if (nzchar(lab$prefix)) paste0(lab$prefix, "_") else ""

  parsed_stock <- parse_unit(stock_unit)
  mass_unit <- parsed_stock$numerator
  area_unit <- parsed_stock$denominator

  fine_earth_mass_unit <- paste0(mass_unit, " fine earth ", area_unit, "-1")
  forest_floor_mass_unit <- paste0(mass_unit, " dry mass ", area_unit, "-1")
  fine_earth_vol_unit <- if (
    is.numeric(coarse_fragment_vol) ||
      coarse_fragment_vol$unit %in% c("vol%", "%")
  ) {
    "vol%"
  } else {
    "m3 m-3"
  }

  density_unit <-
    # Because of the conversion factor used in `calc_compartment()`,
    # the mass unit is always "one step below" (1e-3 *) the mass unit
    # of the stock. E.g. if the stock is in Mg, the density is in kg per m3.
    paste0(
      c(Mg = "kg", t = "kg", kg = "g", g = "mg")[[mass_unit]],
      if (nzchar(lab$element)) paste0(" ", lab$element),
      " m-3 fine earth"
    )

  na_note <- paste0(
    "NA implies that this %s could not be estimated due to ",
    "insufficient observations."
  )

  # Column name of a variable in a compartment (naming scheme above)
  col_name <- function(var, nm) {
    if (var == "stock") {
      if (nm == "total") "stock" else paste0("stock_", nm)
    } else if (nm == "total") {
      var
    } else if (nm == "below_ground") {
      var
    } else if (grepl("^below_ground_", nm)) {
      paste0(var, "_", sub("^below_ground_", "", nm))
    } else {
      paste0(var, "_", nm)
    }
  }

  # "0" for the surface, else "x / cos(slope)"
  vert <- function(x) if (x == 0) "0" else paste0(x, " / cos(slope)")

  rows <- list()

  # Appends one catalogue row; assign the result back to `rows`
  add <- function(rows, name, unit, description) {
    c(
      rows,
      list(data.frame(
        column_name = name,
        unit = unit,
        description = description,
        stringsAsFactors = FALSE
      ))
    )
  }

  esm <- "depth_cap" %in% names(data)

  # Appended to the descriptions that refer to a depth
  esm_note <- if (esm) {
    paste0(
      "Where shallower, the integration depth is the equivalent soil ",
      "mass (ESM) depth of the profile ('depth_cap', cm, vertical), ",
      "i.e. the depth at which the cumulative fine earth mass equals the ",
      "reference mass of its group. "
    )
  } else {
    ""
  }

  for (i in seq_len(nrow(comps))) {
    nm <- comps$name[i]
    top <- comps$depth_top[i]
    bottom <- comps$depth_bottom[i]
    incl_ff <- comps$incl_forest_floor[i]
    zone <- paste0(top, " - ", bottom, " cm (orthogonally)")

    stock_col <- paste0(prefix, col_name("stock", nm))

    # Stock

    stock_desc <- if (incl_ff && is.na(top)) {
      paste0(
        "Forest floor ",
        tolower(lab$label),
        " stock, obtained by summing up the ",
        "stocks of all forest floor layers. ",
        sprintf(na_note, "stock"),
        " Surface areas are horizontally projected."
      )
    } else if (incl_ff) {
      paste0(
        str_to_sentence(lab$label),
        " stock of the forest soil (forest floor and ",
        "below-ground, until ",
        bottom,
        " cm orthogonally or until ",
        "bedrock",
        if (esm) " or the ESM depth" else "",
        " if shallower), ",
        "obtained by summing up the forest ",
        "floor stock and the below-ground stock between ",
        top,
        " and ",
        bottom,
        " cm orthogonally. ",
        esm_note,
        sprintf(na_note, "stock"),
        " Surface areas are horizontally projected."
      )
    } else {
      paste0(
        "Below-ground soil ",
        tolower(lab$label),
        " stock between ",
        top,
        " cm and ",
        bottom,
        " cm orthogonally, obtained through depth ",
        "integration (i.e. summing up) of ",
        tolower(lab$label),
        " densities ",
        "(per-cm profiles in ",
        lab$density_unit,
        " depth, as returned ",
        "from mass-preserving splines or step profiles) from ",
        vert(top),
        " cm to ",
        vert(bottom),
        " cm or the stock depth (bedrock) if ",
        "shallower. ",
        esm_note,
        sprintf(na_note, "stock"),
        " Surface areas are horizontally projected."
      )
    }

    rows <- add(rows, stock_col, lab$stock_unit, stock_desc)

    # Forest floor compartment: mass and concentration of the forest floor

    if (incl_ff && is.na(top)) {
      ff_mass_col <- col_name("mass", nm)

      rows <- add(
        rows,
        ff_mass_col,
        forest_floor_mass_unit,
        paste0(
          "Dry mass of the forest floor, obtained by summing up the ",
          "areal masses of all forest floor layers. ",
          sprintf(na_note, "mass"),
          " Surface areas are horizontally projected."
        )
      )

      rows <- add(
        rows,
        paste0(prefix, col_name("conc", nm)),
        lab$conc_unit,
        paste0(
          "Representative ",
          tolower(lab$label),
          " concentration of the forest ",
          "floor, obtained by dividing the forest floor stock ('",
          stock_col,
          "') by the forest floor mass ('",
          ff_mass_col,
          "'). ",
          sprintf(na_note, "concentration")
        )
      )
    }

    if (incl_ff) {
      next
    }

    # Variables of the below-ground-only compartments

    mass_col <- col_name("mass_fine_earth", nm)

    rows <- add(
      rows,
      mass_col,
      fine_earth_mass_unit,
      paste0(
        "Below-ground stock of fine earth (i.e. excluding coarse ",
        "fragments) within the ",
        zone,
        " target zone. ",
        if (esm) {
          paste0(
            "With ESM, this is the reference fine earth ",
            "mass of the group (central estimate); in the ",
            "Monte Carlo interval it varies because bulk ",
            "density and coarse fragments vary between ",
            "iterations while the depth is ",
            "fixed. "
          )
        } else {
          ""
        },
        sprintf(na_note, "stock"),
        " Surface areas are horizontally projected."
      )
    )

    rows <- add(
      rows,
      col_name("vol_fine_earth", nm),
      fine_earth_vol_unit,
      paste0(
        "Volume fraction of fine earth (i.e. excluding volume of ",
        "coarse fragments and bedrock) within the ",
        zone,
        " target zone",
        if (esm) {
          paste0(" or within the zone down to the ESM depth ", "if shallower")
        } else {
          ""
        },
        ". ",
        sprintf(na_note, "volumetric fraction")
      )
    )

    rows <- add(
      rows,
      paste0(prefix, col_name("conc", nm)),
      lab$conc_unit,
      paste0(
        "Representative ",
        tolower(lab$label),
        " concentration in fine earth ",
        "in the ",
        top,
        " - ",
        bottom,
        " cm (orthogonally) zone, ",
        "obtained by dividing the stock ('",
        stock_col,
        "') by the ",
        "fine earth stock ('",
        mass_col,
        "'). Reflects concentration ",
        "only, i.e. not directly affected by bulk density or coarse ",
        "fragments. ",
        esm_note,
        sprintf(na_note, "concentration")
      )
    )

    rows <- add(
      rows,
      paste0(prefix, col_name("density_fine_earth", nm)),
      density_unit,
      paste0(
        "Representative ",
        tolower(lab$label),
        " density in fine earth (i.e. ",
        "stone-free soil) in the ",
        top,
        " - ",
        bottom,
        " cm (orthogonally) zone",
        if (esm) {
          paste0(" or within the zone down to the ESM depth ", "if shallower")
        } else {
          ""
        },
        ", obtained by dividing the stock ('",
        stock_col,
        "') by the corresponding fine earth volume. ",
        "Combines concentration and bulk density effects, i.e. not ",
        "directly affected by coarse fragments. ",
        sprintf(na_note, "density")
      )
    )
  }

  # Ratios

  if (all(c("below_ground", "below_ground_topsoil") %in% comps$name)) {
    rows <- add(
      rows,
      paste0(prefix, "topsoil_frac_below_ground"),
      "m/m",
      paste0(
        "Fraction of the below-ground soil ",
        tolower(lab$label),
        " stock ('",
        prefix,
        "stock_below_ground') located in the topsoil ('",
        prefix,
        "stock_below_ground_topsoil'). ",
        sprintf(na_note, "fraction")
      )
    )
  }

  if (all(c("forest_floor", "below_ground_topsoil") %in% comps$name)) {
    rows <- add(
      rows,
      paste0(prefix, "forest_floor_to_topsoil_ratio"),
      "m/m",
      paste0(
        "Ratio of forest floor ",
        tolower(lab$label),
        " stock ('",
        prefix,
        "stock_forest_floor') to below-ground topsoil ",
        tolower(lab$label),
        " stock ('",
        prefix,
        "stock_below_ground_topsoil'). ",
        sprintf(na_note, "ratio")
      )
    )
  }

  dict <- bind_rows(rows)

  # Uncertainty bounds

  bounds <- bind_rows(
    transform(
      dict,
      description = paste0(
        "Lower bound of the 95 % uncertainty interval of '",
        column_name,
        "', reflecting Monte Carlo-propagated ",
        "uncertainty in the input data."
      ),
      column_name = paste0(column_name, "_min")
    ),
    transform(
      dict,
      description = paste0(
        "Upper bound of the 95 % uncertainty interval of '",
        column_name,
        "', reflecting Monte Carlo-propagated ",
        "uncertainty in the input data."
      ),
      column_name = paste0(column_name, "_max")
    )
  )

  # Order: each variable followed by its bounds
  dict$order <- seq_len(nrow(dict))
  bounds$order <- match(
    sub("_(min|max)$", "", bounds$column_name),
    dict$column_name
  ) +
    c(0.1, 0.2)[
      1 + grepl("_max$", bounds$column_name)
    ]

  out <- bind_rows(dict, bounds)
  out <- out[order(out$order), c("column_name", "unit", "description")]
  rownames(out) <- NULL

  # Diagnostics

  extra <- data.frame(
    column_name = c(
      "rmse_rel_stock",
      "rmse_stock",
      "method_stock",
      "n_iter_mc_stock",
      "n_profiles"
    ),
    unit = c("-", "-", "-", "-", "-"),
    description = c(
      paste0(
        "Normalised root mean squared error from fitting the ",
        "mass-preserving spline (measure of spline accuracy) for the ",
        "central estimate."
      ),
      paste0(
        "Root mean squared error from fitting the mass-preserving ",
        "spline (measure of spline accuracy) for the central estimate."
      ),
      paste0(
        "Method used for depth-profile fitting: either 'mpspline' ",
        "(mass-preserving spline) or 'step' (constant value within the ",
        "original layer depth range and interpolation in between, used ",
        "when the depth distribution of the observations does not ",
        "allow for a meaningful spline fit). NA implies that depth ",
        "profiles could not be fitted due to insufficient observations."
      ),
      paste0(
        "Number of Monte Carlo iterations used to determine the ",
        "uncertainty bounds."
      ),
      paste0(
        "Number of profiles summarised per plot (see ",
        "summarise_stocks())."
      )
    ),
    stringsAsFactors = FALSE
  )

  if (esm) {
    extra <- bind_rows(
      extra,
      data.frame(
        column_name = "depth_cap",
        unit = "cm",
        description = paste0(
          "Vertical depth (cm, not ",
          "rounded) at which the ",
          "integration was capped for ",
          "equivalent soil mass. NA if no ",
          "cap was applied to the ",
          "profile."
        ),
        stringsAsFactors = FALSE
      )
    )
  }

  bind_rows(out, extra)
} # End of 'describe_stock_columns()'
# nolint end

#' Create an attribute catalogue for a stock dataset
#'
#' Combines the generated descriptions of the stock columns
#' (`describe_stock_columns()`) with a user dictionary for other columns, and
#' keeps the columns of `data`, in their order.
#'
#' @param data The dataset to describe (e.g. the output of `calc_stocks()`
#'   after the columns to publish were selected).
#' @param conc `param_spec("concentration", ...)`, with `element`, `label` and
#'   `prefix` for informative descriptions (see `stock_labels()`).
#' @param stock_unit Output unit of the stocks, e.g. `"Mg ha-1"`. The mass
#'   unit of `density_fine_earth` is one step below that of the stock (e.g.
#'   kg m-3 for a stock in Mg or t per area unit).
#' @param depth_compartments `"default"` or a data frame as in
#'   `default_depth_compartments()`.
#' @param coarse_fragment_vol `param_spec("coarse_fragment_vol", ...)`; its
#'   unit is the unit of `vol_fine_earth`.
#' @param dictionary Optional data frame with `column_name`, `unit`,
#'   `description` for other columns (identifiers, site data, ...). Takes
#'   precedence over the generated descriptions.
#' @param path Optional path of a csv file to write (separator `;`).
#' @param strict If `TRUE`, abort when a column has no description; otherwise
#'   warn and leave it out of the catalogue.
#' @return The catalogue (data frame) invisibly.
#' @family summary and output
#' @importFrom dplyr bind_rows
#' @importFrom stats setNames
#' @importFrom utils write.table
#' @export
#' @examples
#' layers <- data.frame(
#'   profile_id = c("A", "A", "B", "B"),
#'   depth_top = c(0, 10, 0, 10),
#'   depth_bottom = c(10, 40, 10, 40),
#'   toc = c(25, 12, 30, 10),
#'   bd = c(1100, 1300, 1000, 1350))
#' toc <- param_spec("concentration", value_col = "toc")
#'
#' stocks <- calc_stocks(layers, conc = toc, bulk_density = "bd",
#'                       areal_mass = NULL, coarse_fragment_vol = 0,
#'                       depth_stock = 100, slope_col = 0)
#'
#' # Without the list-columns, as you would publish it
#' to_publish <- stocks[, !vapply(stocks, is.list, logical(1))]
#'
#' catalogue <- create_attribute_catalogue(
#'   to_publish,
#'   conc = toc,
#'   depth_compartments = "default",
#'   coarse_fragment_vol = 0,
#'   dictionary = data.frame(column_name = "profile_id",
#'                           unit = "-",
#'                           description = "Unique profile identifier."))
#' head(catalogue)
#'
create_attribute_catalogue <- function(
  data,
  conc,
  stock_unit = "Mg ha-1",
  depth_compartments = "default",
  coarse_fragment_vol = param_spec("coarse_fragment_vol"),
  dictionary = NULL,
  path = NULL,
  strict = TRUE
) {
  if (!is.data.frame(data)) {
    rlang::abort("`data` must be a data frame (or tibble).")
  }

  if (
    !is.null(dictionary) &&
      !all(c("column_name", "unit", "description") %in% names(dictionary))
  ) {
    rlang::abort(paste0(
      "`dictionary` must have the columns 'column_name', ",
      "'unit' and 'description'."
    ))
  }

  if (!is.null(path) && !grepl("\\.csv$", path)) {
    rlang::abort("`path` must end with '.csv'.")
  }

  generated <- describe_stock_columns(
    data,
    conc,
    stock_unit,
    depth_compartments,
    coarse_fragment_vol
  )

  dict <- bind_rows(
    if (!is.null(dictionary)) {
      dictionary[c("column_name", "unit", "description")]
    },
    generated
  )

  dict <- dict[!duplicated(dict$column_name), ]

  missing <- setdiff(names(data), dict$column_name)

  if (length(missing) > 0) {
    msg <- c(
      "No description for column(s) of `data`:",
      setNames(sort(missing), rep("x", length(missing))),
      "i" = "Add them to `dictionary`."
    )

    if (strict) rlang::abort(msg) else rlang::warn(msg)
  }

  catalogue <- dict[match(names(data), dict$column_name), ]
  catalogue <- catalogue[!is.na(catalogue$column_name), ]
  rownames(catalogue) <- NULL

  if (!is.null(path)) {
    write.table(
      catalogue,
      file = path,
      row.names = FALSE,
      na = "",
      sep = ";",
      dec = "."
    )

    rlang::inform(paste0("\nAttribute catalogue saved to ", path, "\n"))
  }

  invisible(catalogue)
} # End of 'create_attribute_catalogue()'
