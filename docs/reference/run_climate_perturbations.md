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
  plot_style = NULL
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

  Run output directory. Required when `save_plots = TRUE`.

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

## Value

A list with `data` (named perturbed ensembles) and `plots` (the
comparison figures).

## See also

[`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md),
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
