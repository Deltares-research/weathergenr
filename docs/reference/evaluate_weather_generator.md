# Evaluate Stochastic Weather Generator Performance

Run a comprehensive diagnostic evaluation comparing synthetic weather
simulations against historical observations across multiple grid cells.
Computes summary statistics, wet-day counts, wet and dry spell lengths,
and inter-site correlations, generates diagnostic plots, and places each
observed statistic among the realizations to assess stochastic weather
generator performance.

## Usage

``` r
evaluate_weather_generator(
  daily_sim = NULL,
  daily_obs = NULL,
  vars = NULL,
  variable_labels = NULL,
  n_realizations = NULL,
  year_start_month = 1L,
  wet_q = 0.2,
  extreme_q = 0.8,
  out_dir = NULL,
  save_plots = TRUE,
  show_title = FALSE,
  verbose = TRUE,
  parallel = FALSE,
  n_cores = NULL,
  eval_max_grids = 25,
  seed = NULL,
  plot_dpi = 300,
  plot_device = NULL,
  output_dir = NULL,
  plot_style = NULL,
  wet_threshold = 1,
  plot_caption = FALSE,
  heat_var = NULL,
  cold_var = NULL,
  hot_q = 0.95,
  cold_q = 0.05
)
```

## Arguments

- daily_sim:

  List of simulated weather realizations. Each element should be a list
  of data frames (one per grid cell), containing daily values and a
  `date` column.

- daily_obs:

  List of observed weather data frames (one per grid cell). Each should
  contain a `date` column and the variables specified in `vars`.

- vars:

  Character vector of variable names to evaluate (e.g.,
  `c("precip", "temp")`). Must include "precip" for wet/dry spell
  analysis.

- variable_labels:

  Optional character vector with a name for each variable in `vars`, in
  the same order or named by variable. The figures and the ensemble
  check use these names. Narrow panels shorten common words, such as
  "temperature" to "temp.". Defaults to `vars` if `NULL`.

- n_realizations:

  Integer. Number of synthetic realizations in `daily_sim`.

- year_start_month:

  Integer in 1:12. First month of the simulation year. Use 1 for
  calendar-year simulations (default), or another month for water-year
  simulations (e.g., 10 for October). Used to correctly identify
  complete observed and simulated years.

- wet_q:

  Numeric between 0 and 1. Quantile threshold for wet days (default =
  0.2), taken from the observed days with precipitation of each grid
  cell and calendar month. Used only when `wet_threshold = NULL`, but
  always validated, including against `extreme_q`.

- extreme_q:

  Numeric between 0 and 1. Quantile threshold for extremely wet days
  (default = 0.8).

- out_dir:

  Character. Directory path to save generated plots. If `NULL`, plots
  are not saved to disk. Named `out_dir` to match
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
  and
  [`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md);
  see `output_dir` below.

- save_plots:

  Logical. Whether to save plots to `out_dir` (default = `TRUE`). See
  the Saved diagnostics section of
  [`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

- show_title:

  Logical. Whether to add a title above each figure (default = `FALSE`).

- verbose:

  Logical. Whether to report the steps in the console. The two tables
  are returned and not printed.

- parallel:

  Logical. Whether to parallelize per-realization summaries (default =
  `FALSE`).

- n_cores:

  Optional integer. Number of cores to use when `parallel = TRUE`. Each
  core holds the data of its own realizations. Defaults to available
  physical cores and is capped at `n_realizations`.

- eval_max_grids:

  Integer. Maximum number of grid cells to evaluate (default = 25). If
  more grids are provided, a random subsample is used to control memory.

- seed:

  Optional integer. Random seed for reproducible grid subsampling and
  sampling ranges of the record. If NULL, the selected grids and the
  sampling ranges can vary between runs.

- plot_dpi:

  Numeric. Raster resolution for saved diagnostic plots (default = 300).
  A lower value writes the figures faster. Ignored when
  `save_plots = FALSE`.

- plot_device:

  Optional graphics device passed to
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
  (default `NULL`, letting `ggsave()` infer it from the file extension).
  Supplying a faster device, for example
  [`ragg::agg_png`](https://ragg.r-lib.org/reference/agg_png.html),
  typically halves the remaining render cost. `ragg` is not a dependency
  of this package; pass the function only if you have it installed.

- output_dir:

  Deprecated. The former name of `out_dir`. Supplying it still works but
  warns; supplying both is an error. Renamed in 2.0.0 so that one
  directory argument has one name across
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md),
  [`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
  and this function.

- plot_style:

  Optional presentation list; see the Plot styles section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  Default NULL uses the package's design.

- wet_threshold:

  Positive number or `NULL`. Wet-day threshold in the units of `precip`,
  used in every grid cell and month for the wet-day counts, the spell
  lengths and the wet and dry regimes of the conditional correlations.
  The default `1` assumes precipitation in mm/day; set it to match other
  units. `NULL` uses the `wet_q` quantile of each grid cell and month
  instead.

- plot_caption:

  Logical. Whether to also draw each caption below its saved figure
  (default = `FALSE`). The captions are always written to
  `figure_captions.md` in `out_dir`; see
  [`figure_captions()`](https://deltares-research.github.io/weathergenr/reference/figure_captions.md).

- heat_var, cold_var:

  Character or `NULL`. The variables in `vars` whose daily values define
  hot and cold days, for the heat waves and cold spells of the ensemble
  check. `NULL` (default) uses `"temp_max"` for hot days and
  `"temp_min"` for cold days, or `"temp"` for either when those are not
  in `vars`. Without such a variable the statistics are left out.

- hot_q, cold_q:

  Numbers between 0 and 1. A day is hot when its value exceeds the
  `hot_q` quantile (default 0.95) of the observed daily values of its
  grid cell, and cold when it is below their `cold_q` quantile (default
  0.05). Both quantiles are taken over the whole year.

## Value

A named list of `ggplot2` plot objects with class "weather_assessment".
The returned object also contains attributes:

- `ensemble_check`: data frame with one row per statistic, which places
  the observed value among the realizations. See the Ensemble check
  section.

- `fit_summary`: data frame with the same rows as `ensemble_check` and
  one column per realization, its difference from the observed record.
  See the Ensemble check section.

- `metadata`: list with `n_grids`, `n_realizations`, `variables`, and
  `assessment_date`.

- `statistics`: the statistics behind each plot, for drawing figures of
  your own. A named list with the same names, in the same order, as the
  plots. See the Statistics section.

## Details

After leap-day removal, the function uses the longest contiguous block
of complete years in each series. This retains the full conditioning
period for observations and allows the observed and simulated periods to
differ in length. The annual precipitation plot shows each series in its
own panel, with years counted from the start of the series. The function
optionally subsamples grid cells to manage memory and returns diagnostic
plots alongside two tables. Missing values are ignored in summary
statistics (`na.rm = TRUE`), and correlations use pairwise complete
observations. If `parallel = TRUE`, per-realization summaries run on a
cluster via
[`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html);
`n_cores` defaults to available physical cores and is capped at
`n_realizations`. Every worker first receives the daily data of its
realizations, so a cluster is not always faster; compare both settings
on your own data. Use `seed` for reproducible grid subsampling and
sampling ranges; the original RNG state is restored on exit.

The ensemble check places each observed statistic among the
realizations, and the realization summary gives the difference of each
realization from the observed record; see the Ensemble check section.
Neither ranks the realizations. A realization that differs from the
record is not a worse one: any series from the same climate differs from
the record by chance, and a set of realizations is meant to show that
variability.

A day is wet when its precipitation exceeds `wet_threshold`, and dry
otherwise. With `wet_threshold = NULL`, each grid cell and calendar
month has its own threshold, the `wet_q` quantile. A day is very wet
when its precipitation exceeds the 95th percentile of the observed wet
days of its grid cell, taken over the whole year. Spells are runs of wet
or dry days in the continuous daily series. Each spell counts once, at
its full length, in the month it starts, so a spell can run past the end
of that month. February 28 and March 1 are consecutive. Spells cut off
by the start or end of the series, by a missing value or by a gap in the
dates have an unknown length and are left out. These rules apply equally
to observed and simulated series. A month in which no complete spell
starts has no mean spell length.

The longest spell of a year is the longest complete spell that starts in
it. Observed and simulated years do not correspond, so these yearly
values are compared by rank: each grid cell's values are sorted and read
at as many evenly spaced probabilities as there are observed years.

## Ensemble check

`attr(out, "ensemble_check")` has one row per statistic of a series as a
whole. Years follow `year_start_month`. Annual precipitation is the sum
of the daily values of a year, and the annual value of another variable
is their mean; both are averaged over the grid cells. Days, spells and
events are counted in each grid cell.

- Annual precipitation: its mean, standard deviation and lag-1
  correlation, the driest and the wettest year, and the lowest and
  highest mean over 3, 5 and 10 consecutive years. A k-year mean is
  reported when the observed record has at least 3k years.

- Wet and very wet days per year, the mean and the longest length of dry
  and wet spells, the wettest day and the wettest 5 consecutive days of
  a year, averaged over the years, and the wettest day of the whole
  series. A generator that resamples observed days cannot exceed the
  wettest observed day.

- For every other variable, the mean of its annual values and their
  standard deviation after a linear trend is removed. A generator
  without a trend does not reproduce the trend of the record, so the
  variability around it is compared.

- Heat waves and cold spells, which are runs of at least 3 hot or cold
  days: their number per year and grid cell, and their mean and longest
  length. A trend in the record gathers its hot and cold days at the two
  ends and so lengthens the observed runs.

The columns are `statistic`, its `label`, the `observed` value, the
`median`, `min` and `max` across realizations, `bias`, the median minus
the observed value, `n_above`, the number of realizations above the
observed value out of `n_realizations`, `record_low` and `record_high`,
the sampling range of the record, `n_outside`, the number of
realizations outside that range, `difference` and `comparable`.
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
saves a shorter version, with the sampling range as the 95\\

The sampling range of the record is the central 95 percent of a
statistic over 1000 series, each as long as a realization and made of
observed years drawn with replacement. It shows how far a statistic of a
series of that length can differ from the record by chance, ignoring any
persistence between years. It is given for statistics that do not depend
on the order of the years, and for records of at least 10 years.

The longest spells and events, the wettest day of the series and the
multi-year means depend on the length of a series. When the observed and
simulated series differ in length, their rows have `comparable = FALSE`
and no `n_above` or `bias`.

`attr(out, "fit_summary")` has the same rows: `statistic`, `label`, the
`observed` value, one column per realization (`rlz_1`, `rlz_2`, ...)
with its difference from the observed value, and `outside_range`, the
realizations that lie outside the sampling range of the record. A
difference or bias is in percent of the observed value, or in the units
of the statistic where `difference` is `"absolute"`: lengths in days,
annual means of the other variables and the lag-1 correlation. It is
missing where the check does not compare the two, see `comparable`. A
realization named in `outside_range` is not a failure: among many
statistics and realizations some values fall outside the range by
chance.

Realizations from
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
follow annual series that were selected to match the record in mean and
standard deviation, see
[`filter_warm_pool()`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md).
Closeness of these two statistics of that variable is therefore
expected, and the daily series still differ from the annual series they
follow.

## Statistics

Each entry of `attr(out, "statistics")` is the table its plot is drawn
from, with all rows, including those the plot leaves out. Plots that are
drawn from the same table have identical entries. `rlz` is the
realization, `id` the grid cell, `mon` the calendar month and `year` the
year. `Simulated` and `Observed` hold the simulated and observed values;
in an entry that is one data frame, each simulated value sits beside the
observed value it is compared with.

- `daily_mean`, `daily_sd`, `monthly_cycle`: a data frame with `rlz`,
  `id`, `mon`, `variable`, `stat` (`"mean"`, `"sd"` or `"skewness"`),
  `Simulated` and `Observed`: statistics of the daily values of each
  grid cell and calendar month over all years. `daily_mean` and
  `monthly_cycle` use `stat == "mean"`, `daily_sd` uses `stat == "sd"`.

- `spell_length`, `wetdry_days_count`: a data frame with `rlz`, `id`,
  `mon`, `variable` (`"precip"`), `stat` (`"Dry"`, `"Wet"` or
  `"Very wet"`), `type`, `Simulated`, `Observed` and `rank`. Rows with
  `type == "days"` hold the mean number of days per month and are used
  by `wetdry_days_count`. `spell_length` uses rows with
  `type == "spells"`, the mean spell length in days, and
  `type == "longest"`, the longest spell of a year in days. The latter
  have no `mon` but a `rank`, from 1 for the year with the shortest to
  the number of observed years for the one with the longest.

- `crossgrid`: a data frame with `rlz`, `id1`, `variable1`, `id2`,
  `variable2`, `Simulated` and `Observed`: correlations of daily
  anomalies of one variable between two grid cells.

- `intergrid`: the same columns plus `variable`, the pair label such as
  `"precip:temp"`: correlations of daily anomalies between two variables
  in the same grid cell.

- `precip_cond_cor`: a data frame with `rlz`, `id1`, `variable1`, `id2`,
  `variable2`, `regime` (`"all"`, `"wet"` or `"dry"`), `transform`,
  `Simulated`, `n_sim`, `Observed` and `n_obs`: correlations between
  precipitation and another variable in the same grid cell on all, wet
  or dry days, with the number of paired days behind the simulated
  (`n_sim`) and observed (`n_obs`) value. The plot uses rows with
  `id1 == id2`.

- `annual_pattern_<variable>`: a list of two data frames, `sim` with
  `rlz`, `year`, `mon`, `variable`, `stat` and `Simulated`, and `obs`
  with the same columns but `Observed` and no `rlz`: statistics of the
  daily values of all grid cells in each month of each year. Every
  `annual_pattern_<variable>` entry holds all variables; its plot uses
  the rows of its own `variable`.

- `annual_precip`: a list of two data frames, `sim` with `rlz`, `year`,
  `variable`, `stat` and `Simulated`, and `obs` with the same columns
  but `Observed` and no `rlz`: statistics of the daily values of all
  grid cells in each year, with `year` counted from 1 at the start of
  each series. The plot uses `stat == "mean"` and
  `variable == "precip"`.

## Examples

``` r
set.seed(1)
dates <- seq.Date(as.Date("2001-01-01"), as.Date("2001-12-31"), by = "day")
dates <- dates[format(dates, "%m-%d") != "02-29"]
obs_grid <- list(data.frame(
  date = dates,
  precip = rgamma(length(dates), shape = 2, scale = 2),
  temp = rnorm(length(dates), mean = 10, sd = 3)
))
sim_grid <- list(list(data.frame(
  date = dates,
  precip = rgamma(length(dates), shape = 2, scale = 2),
  temp = rnorm(length(dates), mean = 10, sd = 3)
)))
out <- evaluate_weather_generator(
  daily_sim = sim_grid,
  daily_obs = obs_grid,
  vars = c("precip", "temp"),
  n_realizations = 1,
  out_dir = NULL,
  save_plots = FALSE,
  show_title = FALSE
)
#> 18:19:48 - eval - Evaluating precip, temp at 1 grid cells
#> 18:19:48 - eval - Years compared: 2001-2001 observed, 2001-2001 simulated
#> 18:19:48 - eval - Settings: wet_threshold = 1, extreme_q = 0.8
#> 18:19:48 - eval - Summarizing observed data
#> 18:19:48 - eval - Summarizing simulated data
#> 18:19:48 - eval - Building figures and tables
#> 18:19:52 - eval - Evaluation completed in 4.2 seconds
class(out)
#> [1] "weather_assessment" "list"              

# The statistics behind each plot, for example the annual precipitation means
statistics <- attr(out, "statistics")
identical(names(statistics), names(out))
#> [1] TRUE
annual <- statistics$annual_precip$sim
annual[annual$stat == "mean" & annual$variable == "precip", ]
#> # A tibble: 1 × 5
#>   rlz    year variable stat  Simulated
#>   <chr> <dbl> <chr>    <fct>     <dbl>
#> 1 1         1 precip   mean       4.07

# Where the observed record sits among the realizations
check <- attr(out, "ensemble_check")
check[, c("label", "observed", "record_low", "record_high", "median", "bias")]
#>                               label    observed record_low record_high
#> 1        Annual precipitation, mean 1425.910774         NA          NA
#> 4                 Wet days per year  323.000000         NA          NA
#> 5            Very wet days per year   17.000000         NA          NA
#> 6     Dry spell, mean length (days)    1.076923         NA          NA
#> 7         Dry spell, longest (days)    3.000000         NA          NA
#> 8     Wet spell, mean length (days)    7.447368         NA          NA
#> 9         Wet spell, longest (days)   25.000000         NA          NA
#> 10    Wettest day of the year, mean   19.592338         NA          NA
#> 11        Wettest day of the record   19.592338         NA          NA
#> 12 Wettest 5 days of the year, mean   44.511459         NA          NA
#> 13                Annual temp, mean    9.865282         NA          NA
#> 15              Heat waves per year    0.000000         NA          NA
#> 18             Cold spells per year    0.000000         NA          NA
#>         median        bias
#> 1  1485.601677  4.18615977
#> 4   340.000000  5.26315789
#> 5    29.000000 70.58823529
#> 6     1.086957  0.01003344
#> 7     2.000000 -1.00000000
#> 8    14.363636  6.91626794
#> 9    50.000000 25.00000000
#> 10   18.926294 -3.39950964
#> 11   18.926294 -3.39950964
#> 12   42.861331 -3.70719899
#> 13   10.047526  0.18224410
#> 15    0.000000          NA
#> 18    0.000000          NA
```
