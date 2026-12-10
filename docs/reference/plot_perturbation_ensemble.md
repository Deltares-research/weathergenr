# Compare baseline and perturbed ensembles

Draws seasonal-cycle, annual-series and return-level comparisons with
precipitation and temperature in separate panels. Each panel shows the
baseline and every supplied scenario. Bands span the minimum to maximum
across all realizations. Lines follow one realization in the first two
figures and the median across realizations in the return-level figure.

## Usage

``` r
plot_perturbation_ensemble(
  baseline,
  scenarios,
  date,
  realization = NULL,
  plot_style = NULL
)
```

## Arguments

- baseline:

  List of realizations. Each realization is a list of grid-cell data
  frames with numeric `precip` (mm/day) and `temp` (degC) columns. When
  every data frame also has `temp_max`, the return levels use it.

- scenarios:

  Named list of perturbed ensembles with the same realization, cell and
  day order as `baseline`. Names appear in the scenario legend.

- date:

  Common daily Date vector.

- realization:

  Optional index of the realization drawn as a line. By default, the
  median realization of the baseline. See Details.

- plot_style:

  Optional partial theme, `baseline` color and `ensemble_palette` for
  the scenarios. See
  [`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

## Value

Named list of ggplots, `perturbation_seasonal_cycle`,
`perturbation_annual_series` and `perturbation_return_levels`, for use
with
[`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
The plot data hold the line (`value`) and the band (`lower`, `upper`).
The first two also hold the index of the drawn `realization`.

## Details

All figures average daily amounts or temperatures across grid cells
first. They compare series on the same finite daily support across all
supplied scenarios for each variable. The seasonal cycle averages by
calendar month. The annual plot uses complete 365-day simulation years
starting from the first input month and shows incomplete years as gaps.

The median realization ranks in the middle by mean annual baseline
precipitation. With an even number of realizations, it is the one of the
two central members whose interannual standard deviation is closest to
the ensemble median. Without a complete year, the ranking uses mean
monthly precipitation. The same realization is drawn for both variables
and all scenarios, so the lines are paired and keep their interannual
variability. It is not the median value at each time step.

The baseline is the heavy dark line above the scenarios. Scenario colors
follow the order of `scenarios` and do not change when more scenarios
are appended. The default palette has eight colors. Further scenarios
repeat them with dashed and then dotted lines. An `ensemble_palette`
with fewer colors than scenarios is interpolated instead. Scenario bands
become lighter as scenarios are added. The legend sits in a left corner
of the precipitation panel, whose axis is extended when the legend would
otherwise cover data.

The bands describe the spread across realizations and widen with
ensemble size. They do not represent total climate uncertainty.

The return levels describe the wettest and hottest day of the year for
the basin average, so single grid cells can be more extreme. A
generalized extreme value (GEV) distribution is fitted by L-moments to
the annual maxima of each realization. The line is the median and the
band the range of these fits. Return periods run from 2 years to the
number of complete years, at most 50. The figure requires at least 10
complete years and is otherwise left out with a message.

A GEV fit assumes a steady climate. Under a transient scenario, the
linear trend in the change of the annual maxima relative to the baseline
is therefore removed first. The return levels then represent the average
change over the simulation, as the seasonal cycle does. Daily values
come from resampled observed days, so long return periods rest on few
independent events, however many realizations are supplied.

## References

Hosking, J. R. M. (1990). L-moments: Analysis and estimation of
distributions using linear combinations of order statistics. *Journal of
the Royal Statistical Society: Series B*, 52(1), 105-124.

## See also

[`apply_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/apply_climate_perturbations.md)
