# Summarize one simulated realization

Kept at package level: a function defined inside
[`.summarize_simulated_data()`](https://deltares-research.github.io/weathergenr/reference/dot-summarize_simulated_data.md)
would carry the data of all realizations to every worker.

## Usage

``` r
.summarize_one_realization(
  sim_i,
  variables,
  mc_thresholds,
  sim.datemat,
  heat_var,
  cold_var
)
```

## Arguments

- sim_i:

  List of data frames, one per grid cell, of one realization.

- variables:

  Character vector of variable names to summarize.

- mc_thresholds:

  Data frame of wet-day thresholds by grid and month.

- sim.datemat:

  Data frame with the year, month and day of every date.

## Value

The list returned by
[`.compute_timeseries_stats()`](https://deltares-research.github.io/weathergenr/reference/dot-compute_timeseries_stats.md).
