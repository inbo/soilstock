#' Default depth compartments
#'
#' Default depth compartments for [calc_stocks()]
#' (`depth_compartments = "default_forest"` or `"default"`) and for the
#' attribute catalogue. Depths are in cm, orthogonal to the slope. Use the
#' output as a template for your own compartments.
#'
#' @param forest_floor Logical: `TRUE` (default) for the forest set,
#'   including compartments with the forest floor; `FALSE` for soils without
#'   a forest floor.
#' @return A tibble with columns `name`, `incl_forest_floor`, `depth_top`
#'   and `depth_bottom`. The compartment named `""` is the total; its output
#'   columns get no suffix.
#' @family stock calculation
#' @importFrom tibble tribble
#' @export
#' @examples
#' default_depth_compartments()
#' default_depth_compartments(forest_floor = FALSE)
#'
default_depth_compartments <- function(forest_floor = TRUE) {
  rlang::check_bool(forest_floor)

  if (forest_floor) {
    return(tibble::tribble(
      ~name,                   ~incl_forest_floor, ~depth_top, ~depth_bottom,
      "",                      TRUE,               0,          100,
      "forest_floor",          TRUE,               NA_real_,   NA_real_,
      "topsoil",               TRUE,               0,          30,
      "below_ground",          FALSE,              0,          100,
      "below_ground_topsoil",  FALSE,              0,          30,
      "below_ground_subsoil",  FALSE,              30,         100,
      "0_10",                  FALSE,              0,          10,
      "10_30",                 FALSE,              10,         30,
      "30_60",                 FALSE,              30,         60,
      "60_100",                FALSE,              60,         100
    ))
  }

  tibble::tribble(
    ~name,       ~incl_forest_floor, ~depth_top, ~depth_bottom,
    "",          FALSE,              0,          100,
    "topsoil",   FALSE,              0,          30,
    "subsoil",   FALSE,              30,         100,
    "0_10",      FALSE,              0,          10,
    "10_30",     FALSE,              10,         30,
    "30_60",     FALSE,              30,         60,
    "60_100",    FALSE,              60,         100
  )
} # End of 'default_depth_compartments()'


#' Depth compartments argument of `calc_stocks()`
#' @noRd
#'
resolve_depth_compartments <- function(depth_compartments, has_forest_floor) {
  if (identical(depth_compartments, "default_forest")) {
    if (!has_forest_floor) {
      rlang::inform(c(
        "No forest floor layers in `data`, but the forest default is used.",
        "i" = paste0(
          "Use `depth_compartments = \"default\"` ",
          "for compartments without forest floor."
        )
      ))
    }

    return(default_depth_compartments(forest_floor = TRUE))
  }

  if (identical(depth_compartments, "default")) {
    if (has_forest_floor) {
      rlang::inform(c(
        paste0(
          "`depth_compartments = \"default\"`, but ",
          "`data` contains forest floor layers (depth_bottom <= 0)."
        ),
        "i" = paste0(
          "Currently, no forest floor compartments will be ",
          "included. ",
          "Use `depth_compartments = \"default_forest\"` ",
          "to include forest floor compartments."
        )
      ))
    }

    return(default_depth_compartments(forest_floor = FALSE))
  }

  depth_compartments
}
