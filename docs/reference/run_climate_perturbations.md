# Perturb a weather ensemble and export its comparison figures

Applies each named scenario to every baseline realization. The
seasonal-cycle, annual-series and return-level comparisons are saved by
default under `out_dir/plots/`. They show precipitation and temperature
in separate panels, with a line and the range across all realizations as
a band for the baseline and each scenario. See
[`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md)
for what the lines show.

## Usage

``` r
run_climate_perturbations(
  baseline,
  grid,
  date,
  scenarios,
  out_dir = NULL,
  realization = NULL,
  save_plots = TRUE,
  plot_dpi = 300,
  plot_style = NULL,
  template_path = NULL,
  plot_caption = FALSE
)
```

## Arguments

- baseline:

  List of baseline realizations, such as `sim_data` returned by
  [`prepare_evaluation_data()`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md).
  Each realization is a list of grid-cell data frames.

- grid:

  Grid metadata shared by all realizations. See
  [`apply_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/apply_climate_perturbations.md).

- date:

  Common daily Date vector.

- scenarios:

  Named list of scenario specifications. Each specification is a named
  list of arguments for
  [`apply_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/apply_climate_perturbations.md),
  including `precip_mean_factor` and `temp_delta`.

- out_dir:

  Run output directory. Required when `save_plots = TRUE` or
  `template_path` is supplied.

- realization:

  Optional index of the realization drawn as a line. By default, the
  median realization, as defined in
  [`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md).

- save_plots:

  Logical. If TRUE (default), write the comparison PNGs.

- plot_dpi:

  Raster resolution in DPI (default 300).

- plot_style:

  Optional partial theme and color settings. See
  [`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

- template_path:

  Optional path of a NetCDF file with the grid of the weather data,
  usually the file the observations were read from. When supplied, each
  perturbed realization is written to a NetCDF file as soon as it is
  finished instead of being kept in memory. See Details.

- plot_caption:

  Logical. If TRUE, also draw each caption below its saved figure. The
  captions are always written to `figure_captions.md` beside the
  figures; see
  [`figure_captions()`](https://deltares-research.github.io/weathergenr/reference/figure_captions.md).

## Value

A list with `data` (named perturbed ensembles) and `plots` (the
comparison figures). With `template_path`, `files` replaces `data`: a
list named by scenario with the file path of each realization.

## Details

By default all perturbed series are returned, which needs a lot of
memory for large grids: about 120 MB for each realization and scenario
with 169 grid cells and 45 years. Supply `template_path` to write them
to files instead. Memory use then hardly grows with the number of
realizations and scenarios.

The files are `out_dir/data/<scenario>_rlz_<realization>.nc`, where
characters of the scenario name other than letters, digits, dots,
hyphens and underscores become hyphens. Existing files with these names
are overwritten. Each file holds all numeric variables of the perturbed
grid cells in single precision, on a 365-day calendar, and can be read
with
[`read_netcdf()`](https://deltares-research.github.io/weathergenr/reference/read_netcdf.md).
[`write_netcdf()`](https://deltares-research.github.io/weathergenr/reference/write_netcdf.md)
describes the requirements for the template. `grid` needs its columns
`xind` and `yind`, as returned by
[`read_netcdf()`](https://deltares-research.github.io/weathergenr/reference/read_netcdf.md).

## See also

[`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md),
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)

## Examples

``` r
# \donttest{
nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
obs <- read_netcdf(nc_file, var = c("precip", "temp", "temp_min", "temp_max"),
                   keep_leap_day = FALSE)

# The observed record stands in for an ensemble; use `sim_data` of
# prepare_evaluation_data() to perturb generated weather
out <- run_climate_perturbations(
  baseline = list(obs$data[1:2]), grid = obs$grid[1:2, ], date = obs$date,
  scenarios = list(
    "Warm and dry" = list(precip_mean_factor = rep(0.85, 12), temp_delta = rep(2, 12)),
    "Hot and wet" = list(precip_mean_factor = rep(1.15, 12), temp_delta = rep(4, 12))
  ),
  save_plots = FALSE
)
names(out$data)
#> [1] "Warm and dry" "Hot and wet" 
export_weather_plot(out$plots$perturbation_seasonal_cycle, tempfile(fileext = ".png"))
# }
```
