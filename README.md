
<!-- README.md is generated from README.Rmd. Please edit that file -->

<!-- badges: start -->

![Language: en-GB](https://img.shields.io/badge/language-en--GB-c04384)
[![GPL-3](https://img.shields.io/badge/License-GPL_3-brightgreen)](https://raw.githubusercontent.com/inbo/citeme/refs/heads/main/inst/licenses/gplv3.md)
![version: 0.0.0](https://img.shields.io/badge/version-0.0.0-c04384)
[![Project Status: Concept - Minimal or no implementation has been done
yet, or the repository is only intended to be a limited example, demo,
or
proof-of-concept.](https://www.repostatus.org/badges/latest/concept.svg)](https://www.repostatus.org/#concept)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![Release](https://img.shields.io/github/release/inbo/soilstock.svg)](https://github.com/inbo/soilstock/releases)
![GitHub Workflow
Status](https://github.com/inbo/soilstock/actions/workflows/check_on_main.yml/badge.svg)
![GitHub repo
size](https://img.shields.io/github/repo-size/inbo/soilstock) ![GitHub
code size in
bytes](https://img.shields.io/github/languages/code-size/inbo/soilstock.svg)
![r-universe
name](https://inbo.r-universe.dev/badges/:name?color=c04384)
![r-universe package](https://inbo.r-universe.dev/badges/soilstock)
[![Codecov test
coverage](https://codecov.io/gh/inbo/soilstock/branch/main/graph/badge.svg)](https://app.codecov.io/gh/inbo/soilstock?branch=main)
<!-- badges: end -->

# soilstock: Calculate soil element stocks with depth-resolved uncertainty

[Deroo, Heleen![ORCID
logo](https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png)](https://orcid.org/0000-0003-4487-0262)[^1]
[^2][^3] [De Vos, Bruno![ORCID
logo](https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png)](https://orcid.org/0000-0001-9523-3453)[^4][^5]
[Research Institute for Nature and Forest
(INBO)](mailto:info%40inbo.be)[^6] [^7] [^8]

**keywords**: soil organic carbon; soil element stocks; forest soil;
uncertainty; Monte Carlo; mass-preserving spline; equivalent soil mass

<!-- description: start -->

Calculates stocks of soil organic carbon and other elements
(e.g. nitrogen, phosphorus, sulphur, exchangeable cations, heavy metals)
in soil profiles for any depth range, with their depth-resolved
uncertainty. Handles forest floor and mineral soil layers, coarse
fragments, sloping terrain, detection limits, gap filling of incomplete
subsoil data and equivalent soil mass, and propagates uncertainty with
Monte Carlo simulation. <!-- description: end -->

## Installation

You can install the development version from
[GitHub](https://github.com/) with:

``` r
# install.packages("remotes")
remotes::install_git("https://github.com/inbo/soilstock")
```

> This package is under development. The core functions work and are
> tested, but a full user guide, extra validation checks and other
> features are still to come (see
> [Issues](https://github.com/inbo/soilstock/issues)).

## What it does

- Calculates element stocks per soil profile for any depth range (e.g.
  0-30 cm, 0-100 cm, forest floor, topsoil, subsoil) in the unit you
  choose, together with the element concentration and element density in
  the fine earth fraction for each depth range.
- Accounts for slope: target depths are defined perpendicular to the
  soil surface and converted to vertical depths.
- Handles organic layers (forest floor, peat) through their areal mass,
  and mineral layers through bulk density and coarse fragments.
- Integrates over depth with mass-preserving splines, or with a step
  profile (i.e. with measured values kept constant across the layer’s
  depth range) where a spline is not appropriate.
- Optionally calculates stocks on an equivalent soil mass (ESM) basis,
  to compare profiles or surveys with different bulk densities on the
  same fine earth mass rather than the same depth.
- Helps with data preparation: fills subsoil gaps with explicit,
  documented rules (`gapfill_subsoil()`).
- Propagates the uncertainty of all inputs, including bedrock depth,
  through all layers with Monte Carlo simulation, and returns a central
  estimate with a 95 % uncertainty interval.
- Summarises profiles per plot (`summarise_stocks()`) and plots depth
  profiles with their uncertainty (`graph_profiles_per_plot()`).
- Documents its own output: `create_attribute_catalogue()` describes
  every output column, with its unit.

## Example

Each input variable is described with `param_spec()`: the column with
the value, its unit, the columns with the lower and upper bound of its
uncertainty interval, and the distribution that interval represents.

``` r
library(soilstock)

# Two profiles on one plot; one row per layer
profiles <- data.frame(
  plot_id = "plot_1",
  profile_id = rep(c("p1", "p2"), each = 3),
  depth_top = c(0, 10, 30, 0, 15, 40), # cm
  depth_bottom = c(10, 30, 60, 15, 40, 80),
  toc = c(32, 14, 6, 28, 12, 5), # g kg-1
  toc_min = c(29, 12, 5, 25, 10, 4),
  toc_max = c(35, 16, 7, 31, 14, 6),
  bulk_density = c(1050, 1300, 1450, 1100, 1350, 1500), # kg m-3
  bulk_density_min = c(950, 1200, 1350, 1000, 1250, 1400),
  bulk_density_max = c(1150, 1400, 1550, 1200, 1450, 1600),
  coarse_fragment_vol = c(5, 10, 20, 0, 5, 15), # vol%
  coarse_fragment_vol_min = c(0, 5, 10, 0, 0, 10),
  coarse_fragment_vol_max = c(10, 15, 30, 5, 10, 20),
  slope = rep(c(5, 12), each = 3), # degrees
  depth_stock = 80) # cm, vertical

stocks <- calc_stocks(
  data = profiles,

  # Method settings
  stock_method = "mpspline",
  uncertainty_method = "monte_carlo",
  n_iter_mc = 1000,
  seed = 100,
  on_missing_range = "abort",
  keep_draws = FALSE,
  rmse_rel_max = 0.081,

  # Column names (no uncertainty)
  profile_id_col = "profile_id",
  plot_id_col = "plot_id",
  depth_top_col = "depth_top",
  depth_bottom_col = "depth_bottom",
  slope_col = "slope",
  slope_unit = "degrees",
  depth_cap_col = NULL,

  # Input variables and their uncertainty
  conc = param_spec("concentration", 
                    value_col = "toc", 
                    unit = "g kg-1",
                    distribution = "normal"),
  bulk_density = param_spec("bulk_density",
                            distribution = "normal"),
  areal_mass = NULL, # Mineral below-ground layers only
  coarse_fragment_vol = param_spec("coarse_fragment_vol",
                                   distribution = "normal"),
  depth_stock = param_spec("depth_stock",
                           min_col = NULL,
                           max_col = NULL),

  # Output
  stock_unit = "Mg ha-1",
  depth_compartments = "default", # Not "default_forest" because no forest floor
  graph = FALSE,
  graph_dir = NULL)


stocks[, c("profile_id", "oc_stock", "oc_stock_min", "oc_stock_max")]
#> # A tibble: 2 × 4
#>   profile_id oc_stock oc_stock_min oc_stock_max
#>   <chr>         <dbl>        <dbl>        <dbl>
#> 1 p1             98.7         82.4         113.
#> 2 p2            112.          94.4         126.

summarise_stocks(stocks, by = "plot_id")[
  , c("plot_id", "n_profiles", "oc_stock", "oc_stock_min", "oc_stock_max")]
#> # A tibble: 1 × 5
#>   plot_id n_profiles oc_stock oc_stock_min oc_stock_max
#>   <chr>        <int>    <dbl>        <dbl>        <dbl>
#> 1 plot_1           2     105.         76.7         134.
```

The vignette (`vignette("soilstock")`) runs the full workflow on the
example dataset `soil_example`: forest floor layers, gap filling,
detection limits, plots, equivalent soil mass and large datasets (in
chunks).

## Workflow

1.  **Prepare** the data: one row per layer, forest floor layers with
    negative depths, consistent units, and the stock depth per profile
    (the target depth converted to vertical, capped at the bedrock).
2.  **Fill gaps** where needed with `gapfill_subsoil()`.
3.  **Specify** each input and its uncertainty with `param_spec()`.
4.  **Calculate** stocks with `calc_stocks()`, or with
    `calc_stocks_chunked()` for large datasets.
5.  **Optionally, use equivalent soil mass**: `esm_target_mass()` sets a
    reference fine earth mass per group based on the first
    `calc_stocks()` run, `esm_stock_depth()` finds the depth at which
    each profile reaches it, and a second `calc_stocks()` run with
    `depth_cap_col = "esm_depth_vert"` gives the ESM stocks (see the ESM
    section of the vignette).
6.  **Summarise** per plot with `summarise_stocks()`.
7.  **Inspect** the depth profiles with `graph_profiles_per_plot()` (or
    set `graph = TRUE` in `calc_stocks()`) and describe the output
    columns with `create_attribute_catalogue()`.

`calc_stocks()` checks the columns and layer depths before it starts,
and stops with an informative error when something is wrong.

## Input requirements and assumptions

- 0 cm is the top of the mineral soil or peat. Organic layers that are
  not peat (e.g. forest floor, typically \< 40 cm thick following the
  WRB definition of Histosols) have **negative** depths.
- Layer depths and stock (bedrock) depth are plumb-vertical. Target
  depth ranges (e.g. 0-100 cm) are perpendicular to the soil surface;
  the package converts them to vertical depths using the slope.
- Stocks and other outputs are per unit of horizontal area (horizontally
  projected, seen “from the sky”), for target depth ranges measured  
  perpendicular to the soil surface (e.g. 0-100 cm).
- Input data already account for the slope: areal masses are per unit of
  horizontal area, and each profile’s stock depth is the target depth
  converted to vertical, or the vertical bedrock depth if shallower.
- Filters (e.g. removing seasonally variable OL layers) are applied by
  the user before the calculation.
- Coarse fragments are required for mineral layers. For below-ground
  layers with an areal mass (e.g. peat) they are used when reported and
  set to 0 vol% otherwise. For forest floor layers they are ignored.
- Layer depths and slope have no uncertainty.
- Monte Carlo draws are independent between variables within a layer
  (although concentration and bulk density can be negatively correlated)
  and between the forest floor and the below-ground compartment. Between
  layers of a profile they are independent unless layer_cor is set in
  `param_spec()`.

## Output

`calc_stocks()` returns one row per profile with, for each variable, the
central estimate and the bounds of the 95 % uncertainty interval
(suffixes `_min` and `_max`). Stocks are named `<element>_stock` (total)
and `<element>_stock_<compartment>`, e.g. `oc_stock_topsoil`. With ESM,
the column `depth_cap` gives the vertical depth (cm) at which the
integration was capped for each profile. `create_attribute_catalogue()`
lists every column with its unit and description.

## Large datasets

`calc_stocks()` runs profiles in parallel through
[future](https://future.futureverse.org/). Set a plan before the call,
e.g. `future::plan(future::multisession, workers = 4)`. Parallel workers
load the **installed** version of the package, so reinstall it after
every change before a parallel run. `calc_stocks_chunked()` calculates
stocks in chunks and saves intermediate results to disk.

## Documentation

A documentation website is in preparation, with a step-by-step guide
from data preparation to results, an article on specifying uncertainty,
the methodology and worked examples.

## Contributing

Questions, bugs and ideas are welcome as an
[issue](https://github.com/inbo/soilstock/issues). Planned features and
known limitations are tracked there.

## Use of AI

The R code of this package was developed in collaboration with Claude,
an AI assistant from Anthropic. Claude drafted and reviewed functions,
checks and documentation based on the methodology and requirements set
by the authors. The authors reviewed, adapted and tested the code and
are responsible for the package.

[^1]: author

[^2]: contact person

[^3]: Research Institute for Nature and Forest (INBO)

[^4]: author

[^5]: Research Institute for Nature and Forest (INBO)

[^6]: copyright holder

[^7]: funder

[^8]: publisher
