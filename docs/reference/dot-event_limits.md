# Limits of hot and cold days in each grid cell

Limits of hot and cold days in each grid cell

## Usage

``` r
.event_limits(his, heat_var, cold_var, hot_q, cold_q)
```

## Arguments

- his:

  Observed daily data with an `id` column.

- heat_var, cold_var:

  Names of the variables that define hot and cold days, or `NULL`.

- hot_q, cold_q:

  Quantiles of the observed daily values.

## Value

Data frame with `id`, `hot.th` and `cold.th`; a limit is `NA` without
its variable.
