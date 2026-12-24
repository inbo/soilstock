#' Read one element of a list-column, or NULL if the column does not exist
#'
#' @param data Data frame.
#' @param col Name of a list-column.
#' @param i Row index.
#' @return A numeric vector or `NULL`.
#' @noRd
#'
list_value <- function(data, col, i) {
  if (!col %in% names(data)) {
    return(NULL)
  }

  data[[col]][[i]]
}


#' Build the long per-cm data of one profile curve
#'
#' @param central,lower,upper Numeric vectors (one value per cm), or `NULL`.
#'   `lower`/`upper` are ignored if their length differs from `central`.
#' @param sign `1` for below-ground (depth 1, 2, ... cm), `-1` for forest
#'   floor (depth -1, -2, ... cm).
#' @return A tibble with `depth`, `density`, `density_min`, `density_max`,
#'   or `NULL` if there is nothing to draw.
#' @importFrom tibble tibble
#' @noRd
#'
make_curve <- function(central, lower, upper, sign) {
  if (is.null(central) || length(central) == 0 || all(is.na(central))) {
    return(NULL)
  }

  n <- length(central)

  tibble(
    depth = sign * seq_len(n),
    density = central,
    density_min = if (length(lower) == n) lower else NA_real_,
    density_max = if (length(upper) == n) upper else NA_real_
  )
}


#' Theme for single graphs
#'
#' A `theme_bw()`-based theme with markdown rendering (`ggtext`) of axis
#' titles, axis text, titles and legends, no minor grid, and a fixed aspect
#' ratio.
#'
#' @param base_size Base font size.
#' @param aspect_ratio Aspect ratio of the panel (height / width).
#' @param lineheight Line height of titles and legends (markdown text with
#'   `<br>` line breaks).
#' @return A ggplot2 theme.
#' @importFrom ggplot2 element_blank element_line margin theme theme_bw unit
#' @importFrom ggtext element_markdown
#' @noRd
#'
theme_single <- function(base_size = 10, aspect_ratio = 0.9, lineheight = 1.3) {
  theme_bw(base_size = base_size) +
    theme(
      axis.text.x = element_markdown(
        size = base_size,
        margin = margin(t = 6)
      ),
      axis.text.y = element_markdown(
        size = base_size,
        margin = margin(r = 4)
      ),
      axis.title.x = element_markdown(
        size = base_size,
        lineheight = lineheight,
        hjust = 1,
        margin = margin(t = 5)
      ),
      axis.title.y = element_markdown(
        size = base_size,
        lineheight = lineheight,
        vjust = 1,
        hjust = 0,
        angle = 0,
        margin = margin(r = 8)
      ),
      axis.ticks = element_line(linewidth = 0.2),
      plot.title = element_markdown(
        size = base_size,
        lineheight = lineheight,
        margin = margin(b = 10)
      ),
      plot.subtitle = element_markdown(
        size = base_size,
        lineheight = lineheight,
        margin = margin(b = 10)
      ),
      panel.grid.minor = element_blank(),
      legend.title = element_markdown(
        size = base_size,
        lineheight = lineheight
      ),
      legend.key.height = unit(0.6, "cm"),
      legend.text = element_markdown(size = base_size, lineheight = lineheight),
      legend.justification = "top",
      plot.margin = margin(
        t = 0.5,
        r = 0.5,
        b = 0.5,
        l = 0.5,
        unit = "cm"
      ),
      aspect.ratio = aspect_ratio
    )
}


#' Per-cm curves of one profile (forest floor and below-ground)
#'
#' @param stocks Data frame with the list-columns of the `calc_stocks()`
#'   output (`profile_below_ground`, `profile_forest_floor`, and their
#'   `_min`/`_max` with Monte Carlo).
#' @param i Row to use.
#' @return A tibble with `depth`, `density`, `density_min`, `density_max`
#'   (bounds `NA` without Monte Carlo), sorted by depth, or `NULL` if there is
#'   nothing to draw.
#' @importFrom dplyr arrange bind_rows case_when filter mutate
#' @noRd
#'
profile_curves <- function(stocks, i = 1) {
  bg <- make_curve(
    list_value(stocks, "profile_below_ground", i),
    list_value(stocks, "profile_below_ground_min", i),
    list_value(stocks, "profile_below_ground_max", i),
    sign = 1
  )

  ff <- make_curve(
    list_value(stocks, "profile_forest_floor", i),
    list_value(stocks, "profile_forest_floor_min", i),
    list_value(stocks, "profile_forest_floor_max", i),
    sign = -1
  )

  curve <- bind_rows(ff, bg)

  if (nrow(curve) == 0) {
    return(NULL)
  }

  curve <- curve %>%
    arrange(.data$depth) %>%
    filter(!is.na(.data$density))

  if (nrow(curve) == 0) {
    return(NULL)
  }

  if (nrow(curve) == 1) {
    if (!unique(curve$depth) %in% c(-1, 1)) {
      rlang::abort(paste0(
        "Profile curve has only one depth, which is ",
        "expected to be -1 or 1, but is ",
        unique(curve$depth),
        ", ",
        "which is not possible."
      ))
    }

    curve <- bind_rows(
      curve,
      curve %>%
        mutate(depth = 0)
    ) %>%
      arrange(depth)
  } else {
    # Case: nrow(curve) bigger than 1

    curve <- curve %>%
      mutate(
        depth = case_when(
          depth == min(depth) & depth > 0 ~ 0,
          depth == max(depth) & depth < 0 ~ 0,
          TRUE ~ depth
        )
      )
  }

  curve
}


#' Draw the profile graph from composed data
#'
#' Rectangles: observed (or gap-filled) element density in the fine-earth
#' fraction per layer. Coloured line: central estimate of the fitted per-cm
#' profile of the element density in total soil, with a band for the
#' min/max across the Monte Carlo profiles at every cm, and optionally a
#' sample of the Monte Carlo profiles themselves. The difference between
#' rectangles and curve reflects the coarse fragments.
#'
#' @param obs_profile Data frame with one row per layer: `depth_top`,
#'   `depth_bottom`, `density` (fine earth) and `flag` (factor with levels
#'   `"Observed"` and `"Gap-filled<br>(universal value)"`).
#' @param profile_id Profile identifier for the title (`"__"` starts a new
#'   line).
#' @param short_var_name Short name of the variable for the axis label and
#'   the legend, e.g. `"OC"`.
#' @param unit Unit of the density in markdown, e.g.
#'   `"Mg C ha<sup>-1</sup> cm<sup>-1</sup>"`.
#' @param max_depth Maximum depth (cm) for the axis breaks.
#' @param subtitle Optional subtitle (markdown).
#' @param spline_profile Optional data frame from `profile_curves()`.
#' @param mc_profiles_long Optional data frame with the Monte Carlo profiles
#'   (`iter`, `depth`, `density`).
#' @param density_plaus_max Maximum plausible density: the density axis
#'   extends to the maximum of the data, but at least to this value and at
#'   most to twice this value. `NA` (default): the axis follows the data.
#' @return A ggplot object.
#' @importFrom dplyr case_when
#' @importFrom ggplot2 aes coord_flip element_blank geom_line geom_rect
#'    geom_ribbon ggplot labs margin scale_colour_manual scale_fill_manual
#'    scale_x_reverse theme
#' @importFrom ggtext element_markdown
#' @importFrom stats na.omit
#' @importFrom stringr str_replace_all str_wrap
#' @noRd
# nolint start: cyclocomp_linter.
graph_profile_simple <- function(
  obs_profile,
  profile_id = NULL,
  short_var_name,
  unit = NULL,
  max_depth = 1e2,
  subtitle = NULL,
  spline_profile = NULL,
  mc_profiles_long = NULL,
  density_plaus_max = NA
) {
  # Rectangles for observation (fine-earth element density)

  p <- ggplot() +
    geom_rect(
      data = obs_profile,
      aes(
        ymin = 0,
        ymax = .data$density,
        xmin = .data$depth_bottom,
        xmax = .data$depth_top,
        fill = .data$flag
      ),
      colour = NA
    ) +
    scale_fill_manual(
      name = "Density in<br>**fine-earth** fraction",
      values = c(
        "Observed" = "#acbfbd", # "#BEBEBE"
        "Gap-filled<br>(universal value)" = "#D8E0E0", #"#D3D3D3"
        "Gap-filled<br>(constant per plot)" = "#c2d0cf" #"#D3D3D3"
      ),
      drop = TRUE
    )

  # Add an uncertainty band (min / max) across the MC splines at every cm
  # (if provided)

  if (!is.null(spline_profile)) {
    if (
      "density_min" %in%
        names(spline_profile) &&
        any(!is.na(spline_profile$density_min)) &&
        "density_max" %in% names(spline_profile) &&
        any(!is.na(spline_profile$density_max))
    ) {
      p <- p +
        geom_ribbon(
          data = spline_profile,
          aes(x = .data$depth,
              ymin = .data$density_min,
              ymax = .data$density_max),
          colour = NA,
          fill = "darkorange",
          alpha = 0.3
        )
    }
  }

  # Add Monte Carlo profiles (if provided)

  if (!is.null(mc_profiles_long)) {
    p <- p +
      geom_line(
        data = mc_profiles_long,
        aes(y = .data$density,
            x = .data$depth,
            group = .data$iter,
            colour = "Monte Carlo"),
        alpha = 0.2,
        linewidth = 0.1
      )
  } # End of 'if (!is.null(mc_profiles_long))'

  # Add spline for central estimate

  if (!is.null(spline_profile)) {
    p <- p +
      geom_line(
        data = spline_profile,
        aes(y = .data$density,
            x = .data$depth,
            colour = "Central estimate"),
        linewidth = 0.3
      )
  } # End of 'if (!is.null(spline_profile))'

  if (!is.null(profile_id)) {
    profile_title <- profile_id %>%
      str_replace_all("__", "__\n") %>%
      stringr::str_wrap(width = 35) %>%
      stringr::str_replace_all("\n", "<br>")

    p <- p +
      labs(title = paste0("**", profile_title, "**"))
  }

  if (!is.null(subtitle)) {
    p <- p + labs(subtitle = subtitle)
  }

  x_label <- paste0(
    "**",
    ifelse(short_var_name == "C", "OC", short_var_name),
    " density**",
    if (!is.null(unit)) paste0("<br>(", unit, ")")
  )

  # Density axis maximum

  x_max <- NA_real_

  if (!is.null(density_plaus_max) && !is.na(density_plaus_max)) {
    if (!is.numeric(density_plaus_max) || length(density_plaus_max) != 1) {
      rlang::abort("`density_plaus_max` must be a single numeric value.")
    }

    x_max <- max(obs_profile$density, na.rm = TRUE)

    if (!is.null(spline_profile)) {
      x_max <- max(x_max, spline_profile$density, na.rm = TRUE)
    }

    if (!is.null(mc_profiles_long)) {
      x_max <- max(x_max, mc_profiles_long$density, na.rm = TRUE)
    }

    # Constrain
    x_max <- min(
      max(x_max, density_plaus_max),
      # Allow it to become bigger than the maximum plausible value
      # (even though this is implausible)
      2 * density_plaus_max
    )
  }

  y_breaks <- unique(na.omit(c(
    # Forest floor break
    ifelse(
      abs(min(obs_profile$depth_top)) >= 5,
      round(min(obs_profile$depth_top)),
      NA
    ),
    # Below-ground breaks
    seq(
      0,
      max(max(obs_profile$depth_bottom), max_depth),
      by = case_when(
        max_depth <= 20 ~ 5,
        max_depth <= 50 ~ 10,
        TRUE ~ 20
      )
    )
  )))

  p +
    scale_colour_manual(
      name = "Density in<br>**total** soil",
      values = c(
        "Monte Carlo" = "black",
        "Central estimate" = "darkorange"
      )
    ) +
    labs(
      y = x_label,
      x = "Depth<br>(cm)",
    ) +
    coord_flip(
      ylim = c(0, x_max),
      expand = FALSE
    ) +
    scale_x_reverse(breaks = y_breaks, expand = c(0, 0)) +
    theme_single(base_size = 8) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_markdown(
        margin = margin(b = 5)
      )
    )
} # End of 'graph_profile_simple()'
# nolint end

#' Graph the depth profile of one profile
#'
#' Composes the data for `graph_profile_simple()` from the inputs of the
#' stock calculation and the result of `calc_stock_profile()`.
#'
#' @param profile_id Profile identifier for the title.
#' @param short_var_name Short name of the variable, e.g. `"OC"` (see
#'   `stock_labels()$element`).
#' @param unit Unit of the density in markdown (see
#'   `stock_labels()$density_unit_md`).
#' @param stock_unit Unit of the stock in markdown, for the subtitle (see
#'   `stock_labels()$stock_unit_md`). `NULL`: derived from `unit` by cutting
#'   off everything from " cm".
#' @param depth_top,depth_bottom Layer depths (cm) of the below-ground layers.
#' @param density_fine_earth Element density in fine earth of those layers
#'   (output unit per cm).
#' @param gapfill_flag Gap-fill flag of those layers; layers with
#'   "universal" in the flag are drawn as gap-filled with a universal value,
#'   all others as observed. `NULL`: all observed.
#' @param max_depth Maximum depth (cm) for the axis breaks.
#' @param stock_layer_forest_floor Stock per forest floor layer.
#' @param depth_top_forest_floor,depth_bottom_forest_floor Depths (cm,
#'   negative) of the forest floor layers.
#' @param stock_summary One-row data frame: the output of `calc_stocks()` /
#'   `calc_stock_profile()` for this profile. Supplies the fitted profiles
#'   (list-columns) and the stock for the subtitle.
#' @param profile_bg_list,profile_ff_list Lists with the below-ground and
#'   forest floor profile (per cm) of every Monte Carlo iteration.
#' @param density_plaus_max Maximum plausible density to cut the x axis (see
#'   `graph_profile_simple()`).
#' @param mc_n_show Number of Monte Carlo profiles to show (evenly spaced
#'   iterations).
#' @return A ggplot object.
#' @importFrom dplyr arrange bind_rows case_when mutate
#' @importFrom tibble tibble
#' @noRd
#'
# nolint start: cyclocomp_linter.
graph_profile <- function(
  profile_id = NULL,
  short_var_name,
  unit = NULL,
  stock_unit = NULL,
  depth_top = NULL,
  depth_bottom = NULL,
  density_fine_earth = NULL,
  gapfill_flag = NULL,
  max_depth = 1e2,
  stock_layer_forest_floor = NULL,
  depth_top_forest_floor = NULL,
  depth_bottom_forest_floor = NULL,
  stock_summary = NULL,
  profile_bg_list = NULL,
  profile_ff_list = NULL,
  density_plaus_max = NA,
  mc_n_show = 100
) {
  # Compose profiles observations

  if (is.null(density_fine_earth) && is.null(stock_layer_forest_floor)) {
    rlang::abort("No profile data provided for plotting.")
  }

  bg <- tibble()
  ff <- tibble()

  if (!is.null(density_fine_earth)) {
    if (is.null(depth_top) || is.null(depth_bottom)) {
      rlang::abort(paste0(
        "Depth top and bottom must be provided for ",
        "below-ground profile."
      ))
    }

    bg <- tibble(
      depth_top = depth_top,
      depth_bottom = depth_bottom,
      density = density_fine_earth,
      flag = if (is.null(gapfill_flag)) NA_character_ else gapfill_flag
    )
  }

  if (!is.null(stock_layer_forest_floor)) {
    if (is.null(depth_top_forest_floor) || is.null(depth_bottom_forest_floor)) {
      rlang::abort(paste0(
        "Depth top and bottom must be provided for ",
        "forest floor profile."
      ))
    }

    ff <- tibble(
      depth_top = depth_top_forest_floor,
      depth_bottom = depth_bottom_forest_floor,
      density = stock_layer_forest_floor /
        abs(depth_bottom_forest_floor - depth_top_forest_floor),
      flag = NA_character_
    )
  }

  obs_profile <- bind_rows(bg, ff) %>%
    mutate(
      flag = density_gapfill_method(.data$flag),
      flag = case_when(
        flag == "fixed_value" ~ "Gap-filled<br>(universal value)",
        flag == "borrow_plot" ~ "Gap-filled<br>(constant per plot)",
        TRUE ~ "Observed"
      ),
      flag = factor(
        flag,
        levels = c(
          "Observed",
          "Gap-filled<br>(universal value)",
          "Gap-filled<br>(constant per plot)"
        )
      )
    ) %>%
    arrange(depth_bottom)

  # Fitted (central) profile, with the Monte Carlo band

  spline_profile <- if (!is.null(stock_summary)) {
    profile_curves(stock_summary, 1)
  }

  # Compose Monte Carlo profiles

  mc_profiles_long <- NULL

  if (!is.null(profile_bg_list) || !is.null(profile_ff_list)) {
    n_iter_mc <- max(length(profile_bg_list), length(profile_ff_list))

    mc_n_show <- min(mc_n_show, n_iter_mc)

    idx <- unique(round(seq(1, n_iter_mc, length.out = mc_n_show)))

    mc_profiles_long <- bind_rows(lapply(idx, function(i) {
      bg <- make_curve(profile_bg_list[[i]], NULL, NULL, sign = 1)
      ff <- make_curve(profile_ff_list[[i]], NULL, NULL, sign = -1)

      curve <- bind_rows(ff, bg) %>%
        mutate(iter = i)

      if (nrow(curve) == 0) {
        return(NULL)
      }

      if (nrow(curve) == 1) {
        if (!unique(curve$depth) %in% c(-1, 1)) {
          rlang::abort(paste0(
            "Monte Carlo profile curve has only one ",
            "depth, which is expected to be -1 or 1, but is ",
            unique(curve$depth),
            ", which is not possible."
          ))
        }

        bind_rows(
          curve,
          curve %>%
            mutate(depth = 0)
        ) %>%
          arrange(depth)
      } else {
        # Case: nrow(curve) bigger than 1

        curve %>%
          mutate(
            depth = case_when(
              depth == min(depth) & depth > 0 ~ 0,
              depth == max(depth) & depth < 0 ~ 0,
              TRUE ~ depth
            )
          )
      }
    }))

    if (nrow(mc_profiles_long) == 0) mc_profiles_long <- NULL
  }

  # Subtitle with the stock

  subtitle <- NULL

  if (!is.null(stock_summary) && "stock" %in% names(stock_summary)) {
    unit_stock <- if (!is.null(stock_unit)) {
      stock_unit
    } else if (!is.null(unit)) {
      sub("\\s*cm.*$", "", unit)
    } else {
      ""
    }

    stock_text <- paste0(round(stock_summary$stock[1], 1))

    if (all(c("stock_min", "stock_max") %in% names(stock_summary))) {
      stock_text <- paste0(
        stock_text,
        " [",
        round(stock_summary$stock_min[1], 1),
        "-",
        round(stock_summary$stock_max[1], 1),
        "]"
      )
    }

    subtitle <- paste0(
      ifelse(short_var_name == "C", "OC", short_var_name),
      " stock: *",
      stock_text,
      " ",
      unit_stock,
      "*"
    )
  }

  graph_profile_simple(
    obs_profile = obs_profile,
    profile_id = profile_id,
    short_var_name = short_var_name,
    unit = unit,
    max_depth = max_depth,
    subtitle = subtitle,
    spline_profile = spline_profile,
    mc_profiles_long = mc_profiles_long,
    density_plaus_max = density_plaus_max
  )
} # End of 'graph_profile()'
# nolint end

#' Graph element density profiles per plot
#'
#' @param stocks Output of `calc_stocks()` (one row per profile).
#' @param by Column identifying the plot (one graph per value).
#' @param profile_id_col Column identifying the profile.
#' @param plot_ids Optional character vector: only graph these plots.
#' @param density_label Axis label, e.g. `"OC density"`.
#' @param unit Unit for the axis label in markdown, e.g.
#'   `"Mg C ha<sup>-1</sup> cm<sup>-1</sup>"` (see `stock_labels()`).
#' @param max_density Upper limit of the density axis. `NULL`: from the data.
#' @param layout `"overlay"` (all profiles in one panel; automatically
#'   `"facet"` for more than 7 profiles) or `"facet"` (one panel per
#'   profile).
#' @param colour_per_profile Logical: if `TRUE`, each profile is coloured
#'   differently (with a legend in case of `"overlay"`); if `FALSE`, all
#'   profiles have the same colour, i.e. no identification per profile under
#'   `"overlay"`.
#' @param dir Optional directory: if supplied, each graph is saved as a png
#'   (named after the plot id).
#' @param width,height,dpi Size (inches) and resolution of the saved graphs.
#'
#' @return A named list of ggplot objects (one per plot), invisibly if `dir`
#'   is supplied.
#' @family visualisation
#' @importFrom dplyr arrange bind_rows case_when filter mutate vars
#' @importFrom ggplot2 aes coord_flip element_blank facet_wrap geom_line
#'   geom_ribbon ggplot ggsave guides labs scale_colour_manual
#'   scale_fill_manual scale_x_reverse theme
#' @importFrom stats setNames
#' @export
#' @examples
#' layers <- data.frame(
#'   plot_id = "P1",
#'   profile_id = c("P1_A", "P1_A", "P1_B", "P1_B"),
#'   depth_top = c(0, 10, 0, 10),
#'   depth_bottom = c(10, 40, 10, 40),
#'   toc = c(25, 12, 30, 10),
#'   bd = c(1100, 1300, 1000, 1350))
#' toc <- param_spec("concentration", value_col = "toc")
#'
#' stocks <- calc_stocks(layers, conc = toc, bulk_density = "bd",
#'                       areal_mass = NULL, coarse_fragment_vol = 0,
#'                       depth_stock = 100, slope_col = 0,
#'                       plot_id_col = "plot_id")
#'
#' labs <- stock_labels(toc)
#' graph_profiles_per_plot(stocks,
#'                         by = "plot_id",
#'                         density_label = paste(labs$label, "density"),
#'                         unit = labs$density_unit_md,
#'                         colour_per_profile = TRUE)
#'
# nolint start: cyclocomp_linter.
graph_profiles_per_plot <- function(
  stocks,
  by = "plot_id",
  profile_id_col = "profile_id",
  plot_ids = NULL,
  density_label = "Element density",
  unit = NULL,
  max_density = NULL,
  layout = c("overlay", "facet"),
  colour_per_profile = FALSE,
  dir = NULL,
  width = 4.5,
  height = 3,
  dpi = 500
) {
  layout <- rlang::arg_match(layout)

  if (!is.data.frame(stocks)) {
    rlang::abort("`stocks` must be a data frame (or tibble).")
  }

  rlang::check_string(by)
  rlang::check_string(profile_id_col)

  missing_cols <- setdiff(c(by, profile_id_col), names(stocks))

  if (length(missing_cols) > 0) {
    rlang::abort(c(
      "Column(s) not found in `stocks`:",
      "x" = paste(missing_cols, collapse = ", ")
    ))
  }

  if (
    !any(
      c("profile_below_ground", "profile_forest_floor") %in%
        names(stocks)
    )
  ) {
    rlang::abort(paste0(
      "`stocks` has no `profile_below_ground` or ",
      "`profile_forest_floor` column."
    ))
  }

  if (!is.null(max_density)) {
    rlang::check_number_decimal(max_density, min = 0)
  }

  if (!is.null(dir) && !dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }

  # jcolours Pal7 palette
  palette <- c(
    "#E48F1BFF",
    "#1D3554FF",
    "#7F8E39FF",
    "#42858CFF",
    "#570D32FF",
    "#E5C616FF",
    "#D33B44FF",
    "#DFE07CFF"
  )

  ids <- unique(stocks[[by]])
  ids <- ids[!is.na(ids)]

  if (!is.null(plot_ids)) {
    ids <- ids[as.character(ids) %in% plot_ids]
  }

  plots <- list()

  for (id in ids) {
    id_chr <- as.character(id)
    rows <- which(stocks[[by]] == id)

    curves <- bind_rows(lapply(rows, function(i) {
      bg <- make_curve(
        list_value(stocks, "profile_below_ground", i),
        list_value(stocks, "profile_below_ground_min", i),
        list_value(stocks, "profile_below_ground_max", i),
        sign = 1
      )

      ff <- make_curve(
        list_value(stocks, "profile_forest_floor", i),
        list_value(stocks, "profile_forest_floor_min", i),
        list_value(stocks, "profile_forest_floor_max", i),
        sign = -1
      )

      curve <- bind_rows(ff, bg)

      if (nrow(curve) == 0) {
        return(NULL)
      }

      # Start the below-ground curve at the soil surface

      curve <- curve %>%
        filter(!is.na(.data$density)) %>%
        mutate(
          depth = case_when(
            depth == min(depth) & depth > 0 ~ 0,
            depth == max(depth) & depth < 0 ~ 0,
            TRUE ~ depth
          )
        ) %>%
        arrange(depth) %>%
        mutate(
          profile = as.character(stocks[[profile_id_col]][i])
        )

      curve
    }))

    if (nrow(curves) == 0) {
      rlang::inform(paste0("No depth profiles to graph for '", id_chr, "'."))
      next
    }

    # Profile labels without the plot id as prefix
    label <- ifelse(
      startsWith(curves$profile, id_chr),
      sub("^[_ -]+", "", substring(curves$profile, nchar(id_chr) + 1)),
      curves$profile
    )
    label[label == ""] <- curves$profile[label == ""]
    curves$profile_label <- factor(label, levels = unique(label))

    n_profiles <- nlevels(curves$profile_label)
    use_facets <- layout == "facet" || n_profiles > 7

    colours <- setNames(
      rep_len(palette, n_profiles),
      levels(curves$profile_label)
    )

    p <- ggplot(curves, aes(x = .data$depth))

    if (any(!is.na(curves$density_min) & !is.na(curves$density_max))) {
      if (colour_per_profile) {
        p <- p +
          geom_ribbon(
            aes(
              ymin = .data$density_min,
              ymax = .data$density_max,
              fill = .data$profile_label,
              group = .data$profile_label
            ),
            alpha = 0.25,
            colour = NA
          )
      } else {
        p <- p +
          geom_ribbon(
            aes(
              ymin = .data$density_min,
              ymax = .data$density_max,
              group = .data$profile_label
            ),
            fill = palette[1],
            alpha = 0.25,
            colour = NA
          )
      }
    } # End of 'if any density_min & density_max'

    if (colour_per_profile) {
      p <- p +
        geom_line(
          aes(
            y = .data$density,
            colour = .data$profile_label,
            group = .data$profile_label
          ),
          linewidth = 0.3
        ) +
        scale_colour_manual(values = colours) +
        scale_fill_manual(values = colours)
    } else {
      p <- p +
        geom_line(
          aes(
            y = .data$density,
            group = .data$profile_label
          ),
          colour = palette[1],
          linewidth = 0.3
        )
    }

    # Density axis limit

    x_max <- if (!is.null(max_density)) {
      max_density
    } else {
      1.05 * max(curves$density, curves$density_max, na.rm = TRUE)
    }

    if (!is.finite(x_max) || x_max <= 0) {
      x_max <- 1
    }

    y_label <- paste0(
      "**",
      density_label,
      "**",
      if (!is.null(unit)) paste0("<br>(", unit, ")")
    )

    p <- p +
      labs(
        title = paste0("**", id_chr, "**"),
        y = y_label,
        x = "Depth<br>(cm)",
        colour = NULL,
        fill = NULL
      ) +
      coord_flip(ylim = c(0, x_max), expand = FALSE) +
      scale_x_reverse(expand = c(0, 0)) +
      theme_single(base_size = 9) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )

    if (use_facets) {
      p <- p +
        facet_wrap(vars(.data$profile_label)) +
        guides(colour = "none", fill = "none")
    }

    plots[[id_chr]] <- p

    if (!is.null(dir)) {
      ggsave(
        filename = paste0(gsub("[/\\\\]", "_", id_chr), ".png"),
        path = dir,
        plot = p,
        dpi = dpi,
        height = height,
        width = if (use_facets) width * min(n_profiles, 3) / 1.5 else width
      )
    }
  }

  if (is.null(dir)) plots else invisible(plots)
} # End of 'graph_profiles_per_plot()'
# nolint end
