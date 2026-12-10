# Apply Gamma-to-Gamma Quantile Mapping for Precipitation

Internal helper implementing gamma-based quantile mapping for
precipitation: values are mapped to probability space under a baseline
monthly gamma, then mapped back to precipitation under a target gamma
for each month and year. Optionally applies a tail-probability
exaggeration.

## Usage

``` r
apply_quantile_mapping(
  precip,
  mon,
  year,
  base_gamma,
  target_gamma,
  exaggerate_extremes = FALSE,
  extreme_prob_threshold = 0.95,
  extreme_k = 1.2
)
```

## Arguments

- precip:

  Numeric vector of precipitation values (subset, typically wet days).

- mon:

  Integer vector of months (1-12), same length as `precip`.

- year:

  Integer vector of year indices used to select columns in
  `target_gamma$shape/scale/mean`. This is an index (1..n_years), not
  necessarily the calendar year value.

- base_gamma:

  Data frame with `month`, `shape`, `scale`, and `mean` columns.

- target_gamma:

  List produced by
  [`compute_target_parameters()`](https://deltares-research.github.io/weathergenr/reference/compute_target_parameters.md),
  containing `shape`, `scale`, and `mean` matrices indexed as
  `[month_row, year_index]`.

- exaggerate_extremes:

  Logical. If `TRUE`, modifies probabilities above
  `extreme_prob_threshold` as `u' = 1 - (1-u0) * ((1-u)/(1-u0))^k`.

- extreme_prob_threshold:

  Numeric in (0,1). Tail threshold `u0`.

- extreme_k:

  Positive numeric. Tail exponent `k`.

## Value

Numeric vector of mapped precipitation values, same length as `precip`.
