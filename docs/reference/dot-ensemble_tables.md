# Build the ensemble check and the realization summary

Build the ensemble check and the realization summary

## Usage

``` r
.ensemble_tables(
  obs,
  sims,
  variables,
  variable_labels,
  heat_var = NULL,
  cold_var = NULL,
  seed = NULL
)
```

## Arguments

- obs, sims:

  The yearly summary of the observed series, and a list with that of
  each realization, as returned by
  [`.summarize_years()`](https://deltares-research.github.io/weathergenr/reference/dot-summarize_years.md).

- variables, variable_labels:

  Variable names and their labels.

- heat_var, cold_var:

  Names of the variables that define hot and cold days, or `NULL`.

- seed:

  Optional integer seed for the resampling of the observed years.

## Value

List with the data frames `ensemble_check` and `fit_summary` described
in
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md).
