# Run weathergenr end-to-end (generate and evaluate)

Top-level convenience wrapper that runs:
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
[`prepare_evaluation_data()`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)

All execution and evaluation settings are taken from `config`. Optional
logging writes console output to a timestamped file in `out_dir` while
continuing to display output on the console.

## Usage

``` r
run_weather_generator(
  obs_data,
  obs_grid,
  obs_dates,
  out_dir,
  config,
  eval_max_grids = 25L,
  log_messages = FALSE
)
```

## Arguments

- obs_data:

  Observed data (e.g. `ncdata$data`).

- obs_grid:

  Observed grid metadata (e.g. `ncdata$grid`).

- obs_dates:

  Observed dates (e.g. `ncdata$date`).

- out_dir:

  Character. Output directory.

- config:

  List of settings. Only `vars` and `n_realizations` are required. See
  the Settings section.

- eval_max_grids:

  Integer. Maximum number of grid cells to evaluate. With more cells, a
  random sample of this size is used.

- log_messages:

  Logical. If TRUE, save console output to `log_YYYYMMDD_HHMMSS.txt` in
  `out_dir`.

## Value

A list with components:

- `gen_output`: output of
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)

- `evaluation`: output of
  [`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)

- `log_path`: path to the log file (or NULL if `log_messages=FALSE`)

The function also saves `ensemble_check.csv` and `fit_summary.csv`, the
tables described in
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md),
in `out_dir`, next to the files of
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md).
The files are laid out for reading, with rounded numbers. Both give the
observed value with its 95 percent confidence interval (`ci_95`).
`ensemble_check.csv` adds the range and median of the realizations and
the bias, which is the median minus the observed value, in the given
`unit`. `fit_summary.csv` adds the number of realizations outside the
interval (`outside_ci`) and the difference of each realization from the
observed value in the given `unit`. The returned tables have the full
numbers and more columns.

## Settings

The entries of `config` have the names of the arguments of
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
and
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md),
where each is described. An entry that is absent or `NULL` takes the
default of that function, so a config needs to name only what it
changes.

- Generation and evaluation: `vars`, `n_realizations`,
  `year_start_month`, `obs_period`, `wet_q`, `extreme_q`, `seed` and
  `verbose`.

- Generation only: `n_years`, `start_year`, `warm_var`, `n_components`,
  `warm_signif`, `warm_pool_size`, `warm_filter_bounds`, `relax_order`,
  `dry_spell_factor`, `wet_spell_factor`, `parallel` and `n_cores`. The
  evaluation always runs on one core.

- Evaluation only: `variable_labels`, `wet_threshold`, `heat_var`,
  `cold_var`, `hot_q` and `cold_q`. Generation always uses `wet_q` for
  its wet days. `list(wet_threshold = NULL)` evaluates with the `wet_q`
  quantile; without the entry the evaluation uses its default of 1
  mm/day.

- Figures: `save_plots`, `return_plots`, `plot_dpi`, `plot_device`,
  `plot_style` and `plot_caption`. Set `save_plots` to `TRUE` or
  `FALSE`: without the entry only the figures of the annual model are
  saved. The evaluation figures are always in `evaluation`;
  `return_plots = TRUE` adds those of the annual model as
  `gen_output$plots`.

`relax_priority`, the former name of `relax_order`, still works with a
warning. `annual_knn_n` is ignored, with a warning.

## See also

[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md),
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md),
[`prepare_evaluation_data()`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
for the daily values of the realizations, and
[`run_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/run_climate_perturbations.md)
for climate change scenarios.

## Examples

``` r
# \donttest{
nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
obs <- read_netcdf(nc_file)

# A small candidate pool and few cells keep the example quick
config <- list(
  vars = c("precip", "temp"),
  n_realizations = 3,
  n_years = 20,
  warm_pool_size = 500,
  seed = 123,
  save_plots = FALSE
)
result <- run_weather_generator(
  obs_data = obs$data, obs_grid = obs$grid, obs_dates = obs$date,
  out_dir = tempdir(), config = config, eval_max_grids = 2
)

# The observed date behind each simulated day
head(result$gen_output$resampled)
#> # A tibble: 6 × 3
#>   rlz_1      rlz_2      rlz_3     
#>   <date>     <date>     <date>    
#> 1 2018-01-01 2012-01-01 2013-01-01
#> 2 2018-01-06 2012-01-02 2006-01-03
#> 3 2018-01-05 2012-01-02 2006-01-04
#> 4 2018-01-03 2012-01-03 2006-01-03
#> 5 2018-01-04 2012-01-07 2004-01-08
#> 6 2018-01-07 2002-01-07 2004-01-08
# Observed statistics beside the range of the realizations
check <- attr(result$evaluation, "ensemble_check")
check[1:3, c("label", "observed", "min", "median", "max")]
#>                                     label     observed         min      median
#> 1              Annual precipitation, mean 2708.4649996 2624.665500 2681.255999
#> 2                Annual precipitation, SD  221.4121526  207.135692  209.096506
#> 3 Annual precipitation, lag-1 correlation    0.2123765    0.126314    0.161256
#>            max
#> 1 2727.7017493
#> 2  266.0240312
#> 3    0.2046133
# Save one of the figures
export_weather_plot(result$evaluation$monthly_cycle, tempfile(fileext = ".png"))
# }
```
