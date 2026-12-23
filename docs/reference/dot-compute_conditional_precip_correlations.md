# Conditional precip-X correlations within each grid

Days are split into wet and dry on their actual precipitation. Monthly
means are then subtracted within the days of each regime, so a
correlation reflects day-to-day departures and not the seasonal cycle of
that regime.

## Usage

``` r
.compute_conditional_precip_correlations(
  data,
  variables,
  mc_thresholds = NULL,
  wet_def = c("gt0", "monthly_quantile"),
  use_anom = TRUE,
  use_log_precip_on_wet = TRUE,
  min_pairs = 50
)
```

## Arguments

- data:

  Data frame with daily values and `date`/`id`/`mon` columns.

- variables:

  Character vector of variable names (must include `"precip"`).

- mc_thresholds:

  Optional wet-day thresholds (required for
  `wet_def = "monthly_quantile"`).

- wet_def:

  Wet-day definition: `"gt0"` or `"monthly_quantile"`.

- use_anom:

  Logical; subtract the monthly means of the regime's days before
  correlation.

- use_log_precip_on_wet:

  Logical; apply `log1p` to precip on wet days.

- min_pairs:

  Minimum number of paired values required to report a correlation.

## Value

Data frame of conditional correlations by grid, regime, and variable.
