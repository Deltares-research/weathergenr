# Generate Synthetic Gridded Daily Weather Series

Generates stochastic gridded daily weather by coupling an annual-scale
low-frequency generator with daily-scale resampling and persistence
logic. The workflow combines:

- principal components of annual `warm_var` over the grid cells, and
  Wavelet Autoregressive Modeling (WARM) of each leading component to
  simulate low-frequency variability,

- annual K-nearest-neighbor (KNN) matching to select historical analogue
  years,

- a three-state (dry, wet, extreme) daily Markov chain to control spell
  persistence,

- daily KNN resampling of precipitation and temperature anomalies.

The simulation-year definition is inferred from `year_start_month`:

- `year_start_month == 1`: calendar-year simulation,

- `year_start_month != 1`: water-year simulation starting in
  `year_start_month`.

## Usage

``` r
generate_weather(
  obs_data = NULL,
  obs_grid = NULL,
  obs_dates = NULL,
  vars = NULL,
  n_years = NULL,
  start_year = 2020,
  year_start_month = 1,
  n_realizations = 5,
  warm_var = "precip",
  warm_signif = 0.9,
  warm_pool_size = 5000,
  warm_filter_bounds = list(),
  relax_order = c("wavelet", "sd", "tail_low", "tail_high", "mean"),
  relax_priority = NULL,
  annual_knn_n = NULL,
  wet_q = 0.2,
  extreme_q = 0.8,
  dry_spell_factor = rep(1, 12),
  wet_spell_factor = rep(1, 12),
  out_dir = tempdir(),
  seed = NULL,
  parallel = FALSE,
  n_cores = NULL,
  verbose = FALSE,
  save_plots = TRUE,
  plot_dpi = 300,
  plot_device = NULL,
  plot_style = NULL,
  return_plots = FALSE,
  obs_period = NULL,
  plot_caption = FALSE,
  n_components = 3
)
```

## Arguments

- obs_data:

  Named list of data.frames (one per grid cell) with observed daily
  weather. Each data.frame must have one row per day corresponding to
  `obs_dates`, and columns for all `vars`.

- obs_grid:

  Data.frame describing grid cells. Must contain columns `xind`, `yind`,
  `x`, `y`. If `id` is missing, it is created as a sequential index.

- obs_dates:

  Vector of class `Date` corresponding to rows of each `obs_data[[i]]`.
  May include Feb 29; Feb 29 is removed internally along with the
  corresponding rows in `obs_data`.

- vars:

  Character vector of daily variables to simulate (e.g.,
  `c("precip","temp")`).

- n_years:

  Integer number of years to simulate. If `NULL`, defaults to the number
  of complete historical simulation-years available after enforcing the
  365-day calendar and restricting to the longest contiguous block of
  complete years.

- start_year:

  Integer first simulation year (calendar year if
  `year_start_month == 1`, otherwise first water year label).

- year_start_month:

  Integer in `1:12`. First month of the simulation year. Use `1` for
  calendar years; use `10` for Oct–Sep water years, etc.

- n_realizations:

  Integer number of realizations to generate.

- warm_var:

  Character name of the annual driver variable used in WARM. Must be
  present in `vars`.

- warm_signif:

  Numeric in (0,1). Significance level for the wavelet spectrum tests,
  against a red-noise background.

  It does **not** select which wavelet components are simulated: every
  MODWT MRA component is modelled, significant or not. See the WARM
  section of *Details*. Its two live effects are:

  - the threshold above which an observed spectral peak counts as
    significant in
    [`filter_warm_pool`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md),
    and therefore must be reproduced by a candidate trace to pass the
    `wavelet` criterion;

  - raising the MODWT level count when the continuous wavelet transform
    finds a significant period. On records of 20-40 years this test
    rarely fires, so in practice the level count is set by series length
    alone.

- warm_pool_size:

  Integer number of candidate annual traces to generate before filtering
  down to `n_realizations`.

- warm_filter_bounds:

  Named list of filtering thresholds and relaxation controls forwarded
  to
  [`filter_warm_pool`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md)
  as `filter_bounds`. Any entry overrides internal defaults. Uses
  snake_case keys (e.g. `tail_low_p`).

- relax_order:

  Character vector giving the order in which WARM filtering criteria are
  relaxed, forwarded to
  [`filter_warm_pool`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md)
  under the same name. Must contain each of
  `c("mean","sd","tail_low","tail_high","wavelet")` exactly once.
  Filters are relaxed iteratively by loosening the currently most
  restrictive criterion (lowest pass rate), subject to this ordering.

- relax_priority:

  Deprecated. The former name of `relax_order`. Supplying it still works
  but warns; supplying both is an error. Renamed in 2.0.0 so this
  argument and the
  [`filter_warm_pool`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md)
  argument it is forwarded to share one name.

- annual_knn_n:

  Deprecated and ignored, with a warning when supplied. The annual KNN
  step now gives each of the nearest observed years its exact weight
  instead of drawing years at random; see
  [`resample_weather_dates`](https://deltares-research.github.io/weathergenr/reference/resample_weather_dates.md).

- wet_q:

  Numeric in (0,1). Wet-day threshold quantile used in the daily Markov
  chain classification.

- extreme_q:

  Numeric in (0,1). Extreme-day threshold quantile used in the daily
  Markov chain classification. Must be greater than `wet_q`.

- dry_spell_factor:

  Numeric length-12 vector. Per-month multiplier on the **mean dry spell
  length**: 1.5 makes dry spells half again as long, 2 doubles them. 1
  (the default) leaves the month untouched.

- wet_spell_factor:

  Numeric length-12 vector. The same, for mean wet spell length, where a
  wet spell is an unbroken run of wet or extreme days.

  Note these are not independent of wet-day frequency: in a Markov
  chain, time spent dry and time spent wet must trade off, so
  lengthening dry spells alone lowers the wet-day fraction (on the
  packaged example, a `dry_spell_factor` of 2 lowers it by about 14
  percent), and with it mean precipitation. That is a property of the
  chain rather than an artefact, and nothing later in the generator
  corrects it. Adjust both factors together to lengthen spells while
  holding the wet-day fraction roughly fixed.

  Both factors act on the spells of the area average, as classified by
  `wet_q`. Spells in single grid cells change by less, and by less again
  on larger domains.

- out_dir:

  Character directory for diagnostics and CSV outputs. The directory is
  created if it does not exist.

- seed:

  Optional integer seed for reproducibility. Used to initialize RNG
  streams for annual (WARM) and daily resampling components.

- parallel:

  Logical; if `TRUE`, run the daily disaggregation across realizations
  in parallel using a PSOCK cluster.

- n_cores:

  Optional integer number of cores for parallel execution. If `NULL` and
  `parallel = TRUE`, defaults to `max(1, parallel::detectCores() - 1)`.

- verbose:

  Logical; if `TRUE`, emits progress logs via
  [`.log()`](https://deltares-research.github.io/weathergenr/reference/dot-log.md).

- save_plots:

  Logical; if `TRUE`, writes plot to `out_dir`. See the Saved
  diagnostics section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

- plot_dpi:

  Numeric; raster resolution for the diagnostic plots this function
  writes (default 300). Ignored when `save_plots = FALSE`.

- plot_device:

  Optional graphics device passed to
  [`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html).
  `NULL` (the default) lets `ggsave()` infer it from the file extension.
  Supplying a faster device, for example
  [`ragg::agg_png`](https://ragg.r-lib.org/reference/agg_png.html),
  typically halves the render cost. `ragg` is not a dependency of this
  package; pass the function only if you have it installed.

- plot_style:

  Optional presentation list; see the Plot styles section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  These controls do not change scientific configuration, seeds or
  generated weather values.

- return_plots:

  Logical; if TRUE, add a named `plots` list containing
  `obs_power_spectra`, `warm_annual_precip`, `warm_annual_stats`,
  `warm_annual_wavelet`, and `warm_annual_components` (not with
  `n_components = 0`). Works independently of `save_plots`; FALSE
  preserves the original return shape and avoids plot construction when
  saving is also disabled.

- obs_period:

  Observed years to use, as `c(first, last)`, for example
  `c(1991, 2020)`. Both years are included and follow
  `year_start_month`: with `year_start_month = 10`, year 1991 runs from
  October 1990 to September 1991. Every year in the range must be
  complete, and the range must span at least 16 years. `NULL` (default)
  uses the longest run of complete years. When `n_years` is `NULL`, the
  simulation is as long as this period.

- plot_caption:

  Logical; if TRUE, also draw each caption below its saved figure. The
  captions are always written to `figure_captions.md`; see
  [`figure_captions`](https://deltares-research.github.io/weathergenr/reference/figure_captions.md).
  Default FALSE.

- n_components:

  Integer. Number of principal components of annual `warm_var` to
  simulate; default 3. Fewer are used when the grid cells or years
  support fewer, so a single grid cell always uses one. Use 0 to leave
  out the principal components: WARM then simulates the area average,
  and analogue years are chosen by the area average alone, as in
  Steinschneider & Brown (2013).

## Value

A list with:

- resampled:

  Tibble/data.frame with one column per realization. Each column
  contains historical observation dates (`dateo`) selected as analogues
  for each simulated day. Column names are `rlz_1`, `rlz_2`, ...

- dates:

  Vector of class `Date` giving the simulated daily time axis (Feb 29
  excluded).

- plots:

  Only with `return_plots = TRUE`: the named list of figures described
  under that argument.

The output holds dates, not weather values.
[`prepare_evaluation_data`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
turns them into daily values per grid cell.

## Details

**Calendar handling (robust Gregorian input):** Inputs may be on the
Gregorian calendar and may include Feb 29. Internally, the function
enforces a 365-day calendar by removing Feb 29 from `obs_dates` and
dropping the corresponding rows from every element of `obs_data`. All
downstream processing and outputs therefore use a 365-day calendar.

**Workflow:**

1.  **Historical preprocessing:** Enforce a 365-day calendar, compute
    calendar/water-year indices, and build a historical dates table used
    for KNN matching and Markov chain sequencing.

2.  **Annual WARM simulation:** Aggregate `warm_var` to annual means per
    grid cell (by water year if applicable), standardize each cell, and
    take the leading `n_components` principal components. For each
    component, run the wavelet analysis, simulate candidate annual
    traces via
    [`simulate_warm`](https://deltares-research.github.io/weathergenr/reference/simulate_warm.md),
    and subset traces using
    [`filter_warm_pool`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md).
    The components are simulated independently.

3.  **Analogue years:** For each simulated year, select the observed
    years whose component scores are closest over all components.
    Components keep their variance, so the leading ones count most.

4.  **Daily disaggregation:** For each realization, call
    [`resample_weather_dates`](https://deltares-research.github.io/weathergenr/reference/resample_weather_dates.md)
    to generate a simulated sequence of historical analogue dates (in
    the internal 365-day calendar).

5.  **Output construction:** Map resampled internal dates back to
    historical observation dates (`dateo`) and return simulated dates.

**Principal components of the annual field:** Steinschneider & Brown
(2013) simulate one annual series, the area average. It can't tell a
year that is wet in one part of the domain from a year that is wet in
another. Several components keep such differences. The first component
is close to the area average; on a domain of a few neighbouring cells it
explains nearly all variance, and further components change little
there. Three components are the default: tests on eight climates and
grids of 5 x 5 to 15 x 15 cells needed at least two, and more than three
gave no further gain.

**WARM, and how it relates to Steinschneider & Brown (2013):** The
annual generator follows the wavelet autoregressive model (WARM) of Kwon
et al. (2007), as adopted by Steinschneider & Brown (2013), but differs
in the decomposition and in component selection. Both differences are
deliberate; neither is a partial implementation.

In the original, a continuous wavelet transform (CWT) decomposes the
annual series, the scales whose global wavelet power exceeds a red-noise
significance level are retained as low-frequency signals, and the model
is an autoregression per retained signal *plus* an autoregression on the
residual. Nothing is discarded: what is not retained becomes the
residual term. Steinschneider & Brown's own application retained a
single signal.

This package decomposes with a MODWT multiresolution analysis instead.
That basis is exactly additive – the detail bands and the smooth sum
back to the input, with reconstruction error at machine precision – so
there is no residual left over to model separately, and every component
is fitted with an ARMA. On a 20-year annual series the decomposition
yields two components, `D1` and `S1`, so the fitted structure reduces to
the same shape as the original with one retained signal. That is a
consequence of how few levels a short record supports, not a
correspondence between a MODWT band and the residual term: a longer
record yields `D1`, `D2`, `S2` and no band plays that role.

Significance is therefore *not* used to select components, for two
reasons. There is no residual term to relegate a non-significant band
to, so dropping one would discard variance rather than reclassify it –
in the area average of the packaged example `D1` carries about a fifth
of the total. And on records of this length the CWT global-power test
against a red-noise background detects nothing at any conventional
level, so a selection rule would either never fire or would collapse the
model to a single ARMA on the whole series, discarding the scale
structure the method exists to represent.

Note that MODWT MRA components are additive but not orthogonal, so their
variances do not sum to the total; on the packaged example the
cross-covariance accounts for about a fifth.
[`simulate_warm`](https://deltares-research.github.io/weathergenr/reference/simulate_warm.md)
corrects for this when recombining simulated components.

Daily disaggregation currently requires `vars` to include `"precip"` and
`"temp"`, which are used as precipitation and temperature drivers in
KNN + Markov resampling.

## Saved files

The function writes these files to `out_dir`:

- `resampled_dates.csv`:

  `resampled`, the observed date behind each simulated day, with one
  column per realization.

- `sim_dates.csv`:

  `dates`, the simulated date of each row.

- `*.png` and `figure_captions.md`:

  Only with `save_plots = TRUE`: the figures named under `return_plots`
  and their captions.

## References

Kwon, H.-H., Lall, U., & Khalil, A. F. (2007). Stochastic simulation
model for nonstationary time series using an autoregressive wavelet
decomposition: Applications to rainfall and temperature. *Water
Resources Research*, 43(5), W05407.
[doi:10.1029/2006WR005258](https://doi.org/10.1029/2006WR005258)

Steinschneider, S., & Brown, C. (2013). A semiparametric multivariate,
multisite weather generator with low-frequency variability for use in
climate risk assessments. *Water Resources Research*, 49(11), 7205-7220.
[doi:10.1002/wrcr.20528](https://doi.org/10.1002/wrcr.20528)

## See also

[`run_weather_generator`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
to generate and evaluate in one call,
[`prepare_evaluation_data`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
for daily values, and
[`evaluate_weather_generator`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md).

## Examples

``` r
# \donttest{
nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
obs <- read_netcdf(nc_file)

# A small candidate pool keeps the example quick; use the default or more
out <- generate_weather(
  obs_data = obs$data,
  obs_grid = obs$grid,
  obs_dates = obs$date,
  vars = c("precip", "temp"),
  n_years = 20,
  start_year = 2020,
  n_realizations = 2,
  warm_pool_size = 500,
  out_dir = tempdir(),
  save_plots = FALSE,
  seed = 123
)
head(out$resampled)
#> # A tibble: 6 × 2
#>   rlz_1      rlz_2     
#>   <date>     <date>    
#> 1 2018-01-01 2012-01-01
#> 2 2018-01-06 2012-01-02
#> 3 2018-01-05 2012-01-02
#> 4 2018-01-03 2012-01-03
#> 5 2018-01-04 2012-01-07
#> 6 2018-01-07 2002-01-07
# }
```
