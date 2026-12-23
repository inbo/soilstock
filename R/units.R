#' Strip a negative exponent from a denominator unit token
#'
#' Rewrites a single negative-exponent denominator token into its positive-power
#' unit string, omitting exponent `1` (e.g. `"ha-1"` -> `"ha"`,
#' `"m-2"` -> `"m2"`).
#'
#' @param token A single character token ending in a negative integer exponent
#'   (e.g. `"ha-1"`, `"m-2"`).
#' @return A character string giving the unit without the minus sign (and with
#'   exponent `1` omitted).
#' @noRd
#'
strip_exponent <- function(token) {
  base <- sub("-[0-9]+$", "", token)
  exponent <- as.integer(sub("^.*-", "", token))
  if (exponent == 1L) base else paste0(base, exponent)
}


#' Parse numerator and denominator unit tokens from a unit string
#'
#' Normalises and splits a unit string (with one denominator unit) into its
#' numerator and denominator components.
#'
#' @param unit_string A unit string, e.g. `"g kg-1"`, `"Mg ha-1"` or `"t*m^-2"`.
#' @param type `"both"` (default, returns a named list), `"numerator"`, or
#'   `"denominator"`.
#' @return If `type = "both"`, a named list
#'   `list(numerator = ..., denominator = ...)`. Otherwise, a single character
#'   string.
#' @noRd
#'
parse_unit <- function(
  unit_string,
  type = c("both", "numerator", "denominator")
) {
  type <- rlang::arg_match(type)

  tokens <- strsplit(normalise_unit(unit_string), " ", fixed = TRUE)[[1]]

  # Denominator = first token with a negative integer exponent ("ha-1", "m-2")
  idx <- which(grepl("-[0-9]+$", tokens))

  if (length(idx) != 1L || idx == 1L) {
    rlang::abort(paste0(
      "Could not parse '",
      unit_string,
      "': expected numerator token(s) followed by a single denominator ",
      "token with a negative exponent (e.g. 'Mg ha-1' or 'kg/m2')."
    ))
  }

  num <- paste(tokens[seq_len(idx - 1L)], collapse = " ")

  den <- strip_exponent(tokens[idx])

  switch(
    type,
    both = list(numerator = num, denominator = den),
    numerator = num,
    denominator = den
  )
} # End of 'parse_unit()'


#' Parse mass, area, and depth units from a density unit string
#'
#' Normalises a density unit string via `normalise_unit()` and extracts its
#' mass, surface area, and depth components. Supports both explicit area-depth
#' density notation (e.g. `"Mg ha-1 cm-1"`, `"kg m-2 cm-1"`, `"Mg/ha/cm"`)
#' and volumetric notation (`"g m-3"`, `"kg m-3"`, which resolves to
#' `area_unit = "m2"` and `depth_unit = "m"`).
#'
#' @param unit A single character string giving a density unit.
#' @return A named list with three character scalars:
#'   \describe{
#'     \item{mass_unit}{The mass unit (e.g. `"Mg"`, `"kg"`, `"g"`).}
#'     \item{area_unit}{The surface area unit (e.g. `"ha"`, `"m2"`).}
#'     \item{depth_unit}{The depth unit (e.g. `"cm"`, `"m"`).}
#'   }
#' @noRd
#'
parse_density_unit <- function(unit) {
  tokens <- strsplit(normalise_unit(unit), " ", fixed = TRUE)[[1]]

  # "<mass> <area>-n <depth>-1", e.g. "Mg ha-1 cm-1", "kg m-2 cm-1"
  if (length(tokens) == 3L && all(grepl("-[0-9]+$", tokens[2:3]))) {
    return(list(
      mass_unit = tokens[1],
      area_unit = strip_exponent(tokens[2]),
      depth_unit = strip_exponent(tokens[3])
    ))
  }

  # Volumetric: "g m-3", "kg m-3" -> per m2 and per m depth
  if (length(tokens) == 2L && tokens[2] == "m-3") {
    return(list(mass_unit = tokens[1], area_unit = "m2", depth_unit = "m"))
  }

  rlang::abort(paste0(
    "Could not parse density unit '",
    unit,
    "': expected ",
    "'<mass> <area>-1 <depth>-1' (e.g. 'Mg ha-1 cm-1') or ",
    "'<mass> m-3'."
  ))
} # End of 'parse_density_unit()'


#' Normalise a unit string to canonical space-separated exponent form
#'
#' Lower-cases a unit string (preserving `"Mg"`, megagram, distinct from
#' `"mg"`, milligram), strips caret characters (`^`), converts `*` and `.`
#' multiplication separators to single spaces, and rewrites slash notation
#' (`"/"`) into negative-exponent notation (`"-n"`), e.g. `"g/cm3"` ->
#' `"g cm-3"`, `"mg/kg"` -> `"mg kg-1"`, and `"Mg/ha/cm"` ->
#' `"Mg ha-1 cm-1"`. Idempotent.
#'
#' @param unit A single character string giving the unit expression (ASCII
#'   only).
#' @return A normalised character string in canonical `"<num> <den>-<n>"`
#'   form.
#' @noRd
#'
normalise_unit <- function(unit) {
  rlang::check_string(unit)

  # Preserve "Mg" (megagram), lowercase everything else
  x <- gsub("Mg", "__PLACEHOLDER__", trimws(unit), fixed = TRUE)
  x <- tolower(x)
  x <- gsub("__placeholder__", "Mg", x, fixed = TRUE)

  # Strip carets and normalise multiplication separators (*, .)
  x <- gsub("^", "", x, fixed = TRUE)
  x <- gsub("[*.]", " ", x)
  x <- gsub("\\s+", " ", trimws(x))

  # Convert "/" notation to "-n" notation (supports single and chained slashes)

  if (grepl("/", x, fixed = TRUE)) {
    parts <- trimws(strsplit(x, "/", fixed = TRUE)[[1]])

    if (any(parts == "") || any(grepl(" ", parts[-1], fixed = TRUE))) {
      rlang::abort(paste0(
        "Could not parse '",
        unit,
        "': each '/' must be followed by a ",
        "single denominator term (e.g. 'kg/m2' or 'Mg/ha/cm')."
      ))
    }

    dens <- vapply(
      parts[-1],
      function(d) {
        if (grepl("[0-9]+$", d)) {
          sub("([0-9]+)$", "-\\1", d) # "m2" becomes "m-2"
        } else {
          paste0(d, "-1") # "ha" becomes "ha-1"
        }
      },
      character(1)
    )

    x <- paste(c(parts[1], dens), collapse = " ")
  }

  x
} # End of 'normalise_unit()'


#' Look up the conversion factor to canonical units
#'
#' Returns the multiplier required to convert an input value in `unit` to the
#' canonical unit for `type`:
#' \itemize{
#'   \item `"bulk density"`: to `kg m-3`
#'   \item `"areal mass"`: to `kg m-2`
#'   \item `"coarse fragment fraction"`: to a fraction (0-1)
#'   \item `"area"`: to `m2`
#'   \item `"depth"`: to `m`
#'   \item `"mass"`: to `g`
#' }
#'
#' @param unit A normalised unit string (as returned by `normalise_unit()`).
#' @param type Variable type: one of `"bulk density"`, `"areal mass"`,
#'   `"coarse fragment fraction"`, `"area"`, `"depth"`, or `"mass"`.
#' @return A single numeric factor.
#' @noRd
#'
lookup_unit_factor <- function(
  unit,
  type = c(
    "bulk density",
    "areal mass",
    "coarse fragment fraction",
    "area",
    "depth",
    "mass"
  )
) {
  type <- rlang::arg_match(type)

  # Input-normalisation tables (unit string as normalised by normalise_unit())

  # Multiplier to convert a bulk density to kg m-3
  bulk_density_to_kg_m3_lookup <- c(
    "kg m-3" = 1,
    "g m-3" = 1e-3,
    "g cm-3" = 1e3,
    "Mg m-3" = 1e3,
    "t m-3" = 1e3,
    "kg dm-3" = 1e3
  )

  # Multiplier to convert an areal mass to kg m-2
  areal_mass_to_kg_m2_lookup <- c(
    "kg m-2" = 1,
    "g m-2" = 1e-3,
    "g cm-2" = 1e1,
    "kg ha-1" = 1e-4,
    "Mg ha-1" = 1e-1,
    "t ha-1" = 1e-1
  )

  # Multiplier to convert a coarse fragment volume to a fraction (0-1)
  cf_to_fraction_lookup <- c(
    "vol%" = 1e-2,
    "%" = 1e-2,
    "vol_fraction" = 1,
    "m3 m-3" = 1,
    "cm3 cm-3" = 1
  )

  # Multiplier to convert an area to m2
  area_to_m2_lookup <- c(
    "m2" = 1,
    "ha" = 1e4, # 1e4 m2 per ha
    "km2" = 1e6,
    "cm2" = 1e-4
  )

  # Multiplier to convert a depth / length to m
  depth_to_m_lookup <- c(
    "mm" = 1e-3,
    "cm" = 1e-2, # 1e-2 m per cm
    "dm" = 1e-1,
    "m" = 1
  )

  # Multiplier to convert a mass to g
  mass_to_g_lookup <- c(
    "g" = 1,
    "kg" = 1e3, # 1e3 g per kg
    "Mg" = 1e6,
    "t" = 1e6
  )

  table <- switch(
    type,
    "bulk density" = bulk_density_to_kg_m3_lookup,
    "areal mass" = areal_mass_to_kg_m2_lookup,
    "coarse fragment fraction" = cf_to_fraction_lookup,
    "area" = area_to_m2_lookup,
    "depth" = depth_to_m_lookup,
    "mass" = mass_to_g_lookup
  )

  if (rlang::is_string(unit)) {
    unit <- normalise_unit(unit)
  }

  if (
    !is.character(unit) ||
      length(unit) != 1 ||
      is.na(unit) ||
      !unit %in% names(table)
  ) {
    rlang::abort(c(
      paste0("Unsupported unit for ", type, ": '", unit, "'."),
      "i" = paste0(
        "Supported units: '",
        paste(names(table), collapse = "', '"),
        "'."
      )
    ))
  }

  unname(table[[unit]])
} # End of 'lookup_unit_factor()'


#' Resolve a concentration unit to a mass unit and a per-kg factor
#'
#' `calc_unit_convert_factor()` expects a concentration of `<mass unit> kg-1`.
#' This function splits any other supported concentration unit into the mass
#' unit (the numerator, handled by `calc_conc_to_mass_factor()`) and a factor
#' to convert the denominator (or special notation) to "per kg":
#' \describe{
#'   \item{`"<mass> kg-1"`}{factor 1 (e.g. `"g kg-1"`, `"mg kg-1"`).}
#'   \item{`"<mass> g-1"`}{factor 1e3 (e.g. `"mg g-1"` = 1e3 mg kg-1).}
#'   \item{`"%"`}{mass unit `"g"`, factor 10 (1 % = 1 g per 100 g =
#'     10 g kg-1; equivalent to `"cg g-1"`).}
#'   \item{`"ppm"`}{mass unit `"mg"`, factor 1 (1 ppm = 1 mg kg-1).}
#' }
#'
#' @param unit A normalised concentration unit string.
#' @return A list with elements `mass_unit` (character) and `per_kg_factor`
#'   (numeric).
#' @noRd
#'
resolve_conc_unit <- function(unit) {
  if (identical(unit, "%")) {
    return(list(mass_unit = "g", per_kg_factor = 10))
  }

  if (identical(unit, "ppm")) {
    return(list(mass_unit = "mg", per_kg_factor = 1))
  }

  if (identical(unit, "cmol+ kg-1")) {
    return(list(mass_unit = "cmol_charge", per_kg_factor = 1))
  }

  parsed_unit <- parse_unit(unit)
  numerator <- parsed_unit$numerator
  denominator <- parsed_unit$denominator

  per_kg_factor <- switch(
    denominator,
    kg = 1,
    g = 1e3,
    rlang::abort(c(
      paste0("Unsupported concentration unit: '", unit, "'."),
      "i" = paste0(
        "Supported denominators: 'kg' and 'g' (e.g. 'g kg-1', ",
        "'mg g-1'), or the notations '%' and 'ppm'."
      )
    ))
  )

  list(mass_unit = numerator, per_kg_factor = per_kg_factor)
} # End of 'resolve_conc_unit()'


#' Convert a concentration's mass numerator unit to canonical grams
#'
#' Converts whatever the concentration's numerator actually measures
#' (e.g. a mass, or a charge equivalent for cmol+ units) into canonical grams.
#
#' @param conc_mass_unit Unit of numerator of element concentration (relative
#'   to kilograms of fine earth) - one of "g", "mg", "microgram", "kg", or
#'   "cmol_charge". Use "cmol_charge" for e.g. cmol(+) Ca kg-1 - either
#'   "cation" or "molar_mass" and "valence" are required here.
#' @param cation Name (with charge) of cation for which "cmol_charge" was
#'   reported as the conc_mass_unit. Either "H+", "K+", "Ca2+", "Mg2+",
#'   "Na+", "Al3+", "Fe2+", "Fe3+", "Mn2+" or "Mn4+". For other cations,
#'   "molar_mass" and "valence" are required.
#' @param molar_mass Molar mass of the element in g mol-1. Required only for
#'   conc_mass_unit = "cmol_charge" if cation is not provided.
#' @param valence Charge of the cation/anion (e.g. 2 for Ca2+, 1 for K+).
#'   Required only for conc_mass_unit = "cmol_charge" if cation is not provided.
#' @return Multiplier to convert 1 unit of conc_mass_unit to grams
#' @noRd
#'
calc_conc_to_mass_factor <- function(
  conc_mass_unit = c("g", "mg", "microgram", "\u00b5g", "kg", "cmol_charge"),
  cation = NULL,
  molar_mass = NULL,
  valence = NULL
) {
  conc_mass_unit <- rlang::arg_match(conc_mass_unit)

  if (identical(conc_mass_unit, "cmol_charge")) {
    if (
      is.null(cation) &&
        (is.null(molar_mass) || is.null(valence))
    ) {
      rlang::abort(c(
        "`conc_mass_unit = 'cmol_charge'` requires either:",
        "*" = "a known `cation` (e.g. 'Ca2+')",
        "*" = paste0(
          "or both a known `molar_mass` (g mol-1) ",
          "and `valence` (e.g. 2 for Ca2+)."
        )
      ))
    }

    cation_lookup <- data.frame(
      cation = c(
        "H+",
        "K+",
        "Ca2+",
        "Mg2+",
        "Na+",
        "Al3+",
        "Fe2+",
        "Fe3+",
        "Mn2+",
        "Mn4+"
      ),
      valence = c(1, 1, 2, 2, 1, 3, 2, 3, 2, 4),
      molar_mass = c(
        1.008,
        39.098,
        40.078,
        24.305,
        22.990,
        26.982,
        55.845,
        55.845,
        54.938,
        54.938
      )
    )

    if (
      !is.null(cation) &&
        !cation %in% cation_lookup$cation
    ) {
      rlang::abort(c(
        "x" = paste0("Unknown `cation`: '", cation, "'."),
        paste0(
          "Please provide `molar_mass` (g mol-1) ",
          "and `valence` (e.g. 2 for Ca2+)"
        ),
        paste0(
          "or use any of: '",
          paste(sort(cation_lookup$cation), collapse = "', '"),
          "'."
        )
      ))
    }

    if (!is.null(cation)) {
      valence <- cation_lookup$valence[which(cation_lookup$cation == cation)]
      molar_mass <-
        cation_lookup$molar_mass[which(cation_lookup$cation == cation)]
    }

    # 1 cmol(+)
    # equals (1/valence) cmol element
    # equals (1/valence) * 1e-2 mol element

    # mass (g) equals mol * molar_mass

    # e.g.: 1 cmol(+) Ca equals 0.5 cmol Ca2+
    #                    equals 0.5 * 1e-2 mol Ca2+
    #                    equals 0.5 * 1e-2 * 40.078 g Ca2+

    return((1 / valence) * 1e-2 * molar_mass)
  } # End of "if cmol_charge"

  mass_lookup <- c(
    g = 1,
    mg = 1e-3,
    microgram = 1e-6,
    "\u00b5g" = 1e-6,
    kg = 1e3
  )

  unname(mass_lookup[conc_mass_unit])
} # End of 'calc_conc_to_mass_factor()'


#' Convert g m-3 (density) or g m-2 (areal mass per depth layer) to a chosen
#' output unit ((mass_unit) / (area_unit) / (depth_unit) or
#' (mass_unit) / (area_unit) per depth layer)
#'
#' This is a purely dimensional conversion of a density (g m-3) or areal mass
#' (g m-2 per depth layer) to a desired output unit (mass area-1 depth-1),
#' for example Mg ha-1 cm-1 depth, or Mg ha-1 per depth layer.
#' Depth ranges are explicit (e.g. "cm-1") or implicit (e.g., per depth layer,
#' or a stock for the upper 100 cm). In the latter case, it is assumed that the
#' implicit depth range of input and output are the same (e.g. per depth layer).
#' If so, use NULL as `depth_unit`. If the input is a density (g m-3),
#' then supply a `depth_unit`.
#'
#' @param depth_unit Desired unit of the output depth range - one of "cm",
#'   "mm", "dm", "m" or NULL. Supply a depth_unit (e.g. "cm", "m") when
#'   converting a density (mass / volume). Leave as NULL when the input is an
#'   areal mass (mass / area, e.g. forest floor dry weight in kg m-2).
#' @param area_unit Desired unit of the output surface area - one of "ha", "m2".
#' @param mass_unit Desired unit of the output mass (e.g. mass of
#'   element, fine earth...) - one of "g", "kg", "Mg" (Mg = tonne), "t".
#' @return Multiplier to convert 1 g m-3 to the requested output unit
#' @noRd
#'
calc_geometry_factor <- function(
  depth_unit = c("cm", "mm", "dm", "m"),
  area_unit = c("ha", "m2"),
  mass_unit = c("Mg", "t", "kg", "g")
) {
  if (!is.null(depth_unit)) {
    depth_unit <- rlang::arg_match(depth_unit)
  }

  area_unit <- rlang::arg_match(area_unit)
  mass_unit <- rlang::arg_match(mass_unit)

  factor <- lookup_unit_factor(area_unit, "area") /
    lookup_unit_factor(mass_unit, "mass")

  if (!is.null(depth_unit)) {
    # In order to report as a density
    factor <- factor * lookup_unit_factor(depth_unit, "depth")
  }

  factor
} # End of 'calc_geometry_factor()'


#' Determine density unit conversion factor
#'
#' @inheritParams calc_conc_to_mass_factor
#' @inheritParams calc_geometry_factor
#' @return Multiplier to go from (`conc_mass_unit` per kg fine earth)
#'   x (bulk density in kg m-3; or areal mass in kg m-2 per depth layer) to
#'   (`mass_unit` per `area_unit` per `depth_unit` or per depth layer)
#' @noRd
#'
calc_unit_convert_factor <- function(
  conc_mass_unit = c("g", "mg", "microgram", "\u00b5g", "kg", "cmol_charge"),
  mass_unit = c("Mg", "t", "kg", "g"),
  area_unit = "ha",
  depth_unit = "cm",
  cation = NULL,
  molar_mass = NULL,
  valence = NULL
) {
  calc_conc_to_mass_factor(
    conc_mass_unit = conc_mass_unit,
    cation = cation,
    molar_mass = molar_mass,
    valence = valence
  ) *
    calc_geometry_factor(
      depth_unit = depth_unit,
      area_unit = area_unit,
      mass_unit = mass_unit
    )
}


#' Build the unit conversion factors for a stock calculation
#'
#' Derives the list of unit conversion factors used throughout
#' `calc_stock_profile()` from the units declared in the `param_spec()`
#' objects and the desired output stock unit. All factors include the
#' conversion of non-canonical input units (e.g. a concentration in %, or a
#' bulk density in g cm-3), so downstream code can keep multiplying
#' concentration, bulk density and areal mass directly.
#'
#' @param conc `param_spec("concentration", ...)` for the element. Its
#'   `unit` (e.g. `"g kg-1"`, `"mg kg-1"`, `"%"`, `"ppm"`, `"mg g-1"`,
#'   `"cmol_charge kg-1"`), `molar_mass` and `valence` are used.
#' @param bulk_density `param_spec("bulk_density", ...)`. Supported units:
#'   `"kg m-3"`, `"g m-3"`, `"g cm-3"`, `"Mg m-3"`, `"t m-3"`, `"kg dm-3"`.
#' @param areal_mass `param_spec("areal_mass", ...)`. Supported units:
#'   `"kg m-2"`, `"g m-2"`, `"g cm-2"`, `"kg ha-1"`, `"Mg ha-1"`,
#'   `"t ha-1"`.
#' @param coarse_fragment_vol `param_spec("coarse_fragment_vol", ...)`.
#'   Supported units: `"vol%"`, `"%"`, `"vol_fraction"`, `"m3 m-3"`,
#'   `"cm3 cm-3"`.
#' @param stock_unit Output unit of the stocks, written as
#'   `"<mass unit> <area unit>-1"`, e.g. `"Mg ha-1"`. Mass units
#'   `"Mg"`, `"t"`, `"kg"`, `"g"`; area units `"ha"`, `"m2"` (see
#'   `calc_geometry_factor()`). The notation `"Mg/ha"` is also accepted.
#'
#' @return A named list of numeric factors:
#'   \describe{
#'     \item{density_per_cm}{Element concentration x bulk density ->
#'       element density in `stock_unit` per cm depth (e.g. 1e-4 for
#'       g kg-1 x kg m-3 -> Mg ha-1 cm-1).}
#'     \item{stock_layer}{Element concentration x areal mass -> element
#'       stock per layer in `stock_unit` (e.g. 1e-2 for g kg-1 x kg m-2 ->
#'       Mg ha-1).}
#'     \item{coarse_fragment_vol}{Coarse fragment volume -> fraction (0-1)
#'       (e.g. 1e-2 for vol%).}
#'     \item{bulk_density_per_cm}{Bulk density -> mass of fine earth in the
#'       output mass unit per output area unit per cm depth (e.g. 1e-1 for
#'       kg m-3 -> Mg ha-1 cm-1).}
#'     \item{areal_mass_output}{Areal mass -> areal mass in the output
#'       mass unit per output area unit (e.g. 1e1 for kg m-2 -> Mg ha-1).}
#'     \item{conc_to_g_per_kg}{Element concentration -> g per kg fine earth
#'     (e.g. 1e3 for mg kg-1, 10 for %, 0.20039 for cmol_charge Ca2+ kg-1).}
#'     \item{g_per_m3_to_stock_unit_per_cm}{(Element) density in g m-3 ->
#'      (element) density in `stock_unit` per cm depth (e.g. 1e-4 for g m-3 ->
#'      Mg ha-1 cm-1).}
#'     \item{output_area_to_m2}{Output area unit -> m2 (e.g. 1e4 for ha
#'       -> m2).}
#'   }
#'
#' @family units
#' @export
#' @examples
#' # Defaults: g kg-1, kg m-3, kg m-2, vol% -> Mg ha-1
#' build_unit_convert_factor(
#'   conc = param_spec("concentration", value_col = "c_organic_total"))
#'
#' # Concentration in % and bulk density in g cm-3
#' # (e.g. 2 % x 1.2 g cm-3 = 2.4 Mg ha-1 cm-1, so density_per_cm = 1)
#' build_unit_convert_factor(
#'   conc = param_spec("concentration", value_col = "toc", unit = "%"),
#'   bulk_density = param_spec("bulk_density", unit = "g cm-3"))
#'
build_unit_convert_factor <- function(
  conc,
  bulk_density = param_spec("bulk_density"),
  areal_mass = param_spec("areal_mass"),
  coarse_fragment_vol = param_spec("coarse_fragment_vol"),
  stock_unit = "Mg ha-1"
) {
  # Validate input

  param_specs <- list(
    conc = conc,
    bulk_density = bulk_density,
    areal_mass = areal_mass,
    coarse_fragment_vol = coarse_fragment_vol
  )

  expected_types <- c(
    conc = "concentration",
    bulk_density = "bulk_density",
    areal_mass = "areal_mass",
    coarse_fragment_vol = "coarse_fragment_vol"
  )

  for (nm in names(param_specs)) {
    if (
      !inherits(param_specs[[nm]], "param_spec") ||
        param_specs[[nm]]$param_type != expected_types[[nm]]
    ) {
      rlang::abort(paste0(
        "`",
        nm,
        "` must be a param_spec object of type '",
        expected_types[[nm]],
        "'."
      ))
    }
  }

  rlang::check_string(stock_unit)

  # Units

  parsed_stock <- parse_unit(stock_unit)
  output_mass_unit <- parsed_stock$numerator
  output_area_unit <- parsed_stock$denominator

  conc_unit <- resolve_conc_unit(normalise_unit(conc$unit))

  bulk_density_to_kg_m3 <- lookup_unit_factor(
    unit = normalise_unit(bulk_density$unit),
    type = "bulk density"
  )

  areal_mass_to_kg_m2 <- lookup_unit_factor(
    unit = normalise_unit(areal_mass$unit),
    type = "areal mass"
  )

  coarse_fragment_to_fraction <- lookup_unit_factor(
    unit = normalise_unit(coarse_fragment_vol$unit),
    type = "coarse fragment fraction"
  )

  area_to_m2 <- lookup_unit_factor(
    unit = output_area_unit,
    type = "area"
  )

  # Factors

  list(
    density_per_cm = calc_unit_convert_factor(
      conc_mass_unit = conc_unit$mass_unit,
      mass_unit = output_mass_unit,
      area_unit = output_area_unit,
      depth_unit = "cm",
      molar_mass = conc$molar_mass,
      valence = conc$valence
    ) *
      conc_unit$per_kg_factor *
      bulk_density_to_kg_m3,

    stock_layer = calc_unit_convert_factor(
      conc_mass_unit = conc_unit$mass_unit,
      mass_unit = output_mass_unit,
      area_unit = output_area_unit,
      depth_unit = NULL,
      molar_mass = conc$molar_mass,
      valence = conc$valence
    ) *
      conc_unit$per_kg_factor *
      areal_mass_to_kg_m2,

    coarse_fragment_vol = coarse_fragment_to_fraction,

    # calc_geometry_factor() assumes a value in g m-3. A bulk density in
    # kg m-3 must therefore be multiplied by 1e3 (1 kg m-3 = 1e3 g m-3),
    # after conversion of the input unit to kg m-3.
    # e.g. 1 kg m-3 = 0.1 Mg ha-1 cm-1.
    bulk_density_per_cm = 1e3 *
      calc_geometry_factor(
        depth_unit = "cm",
        area_unit = output_area_unit,
        mass_unit = output_mass_unit
      ) *
      bulk_density_to_kg_m3,

    # Convert areal_mass to the output stock unit
    # calc_geometry_factor() assumes a value in g m-2. An areal mass in
    # kg m-2 must therefore be multiplied by 1e3 (1 kg m-2 = 1e3 g m-2),
    # after conversion of the input unit to kg m-2.
    # e.g. 1 kg m-2 = 10 Mg ha-1.
    areal_mass_output = 1e3 *
      calc_geometry_factor(
        depth_unit = NULL,
        area_unit = output_area_unit,
        mass_unit = output_mass_unit
      ) *
      areal_mass_to_kg_m2,

    # Convert concentration to g per kg fine earth, which is for example
    # useful to set maximum possible bounds for Monte Carlo sampling of
    # concentrations (equivalent with 1000 g kg-1)
    conc_to_g_per_kg = conc_unit$per_kg_factor *
      calc_conc_to_mass_factor(
        conc_mass_unit = conc_unit$mass_unit,
        molar_mass = conc$molar_mass,
        valence = conc$valence
      ),

    # Values in g m-3 to stock unit per cm depth (e.g. Mg ha-1 cm-1)
    g_per_m3_to_stock_unit_per_cm = calc_geometry_factor(
      depth_unit = "cm",
      area_unit = output_area_unit,
      mass_unit = output_mass_unit
    ),

    # Values in g m-2 to stock unit (e.g. Mg ha-1)
    output_area_to_m2 = area_to_m2
  )
} # End of 'build_unit_convert_factor()'


#' Convert exponents in a unit string to markdown superscripts
#'
#' @param unit A unit string, e.g. `"Mg C ha-1 cm-1"`.
#' @return `"Mg C ha<sup>-1</sup> cm<sup>-1</sup>"`.
#' @noRd
#'
unit_to_markdown <- function(unit) {
  gsub("-([0-9]+)", "<sup>-\\1</sup>", unit)
}


#' Labels and units for stocks of the element in `conc`
#'
#' @param conc `param_spec("concentration", ...)`.
#' @param stock_unit Output unit of the stocks, e.g. `"Mg ha-1"`.
#' @return A list: `prefix` (column prefix, e.g. `"oc"`), `label` (e.g.
#'   `"Organic carbon"`), `element` (e.g. `"C"`), `stock_unit` (e.g.
#'   `"Mg C ha-1"`), `density_unit` (`"Mg C ha-1 cm-1"`), `conc_unit`
#'   (`"g C kg-1"`), and the markdown versions `stock_unit_md`,
#'   `density_unit_md`, `conc_unit_md`.
#' @family units
#' @export
#' @examples
#' labs <- stock_labels(
#'   conc = param_spec("concentration", value_col = "c_organic_total"),
#'   stock_unit = "Mg ha-1")
#' labs$stock_unit
#' labs$density_unit_md
#'
stock_labels <- function(conc, stock_unit = "Mg ha-1") {
  parsed_stock <- parse_unit(stock_unit)
  mass <- parsed_stock$numerator
  area <- parsed_stock$denominator

  element <- if (is.null(conc$element)) "" else conc$element
  el <- if (nzchar(element)) paste0(" ", element) else ""

  conc_unit <- if (conc$unit %in% c("%", "ppm")) {
    conc$unit
  } else {
    parsed_conc <- parse_unit(conc$unit)
    paste0(parsed_conc$numerator, el, " ", parsed_conc$denominator, "-1")
  }

  stock <- paste0(mass, el, " ", area, "-1")
  density <- paste0(stock, " cm-1")

  list(
    prefix = if (is.null(conc$prefix)) "" else conc$prefix,
    label = if (is.null(conc$label)) conc$value_col else conc$label,
    element = element,
    stock_unit = stock,
    density_unit = density,
    conc_unit = conc_unit,
    stock_unit_md = unit_to_markdown(stock),
    density_unit_md = unit_to_markdown(density),
    conc_unit_md = unit_to_markdown(conc_unit)
  )
} # End of 'stock_labels()'
