# Standardize observed and simulated periods to complete years

Keeps the longest contiguous block of full years on each side after
leap-day removal. When \`year_start_month \> 1\`, water-year grouping is
used.

## Usage

``` r
.standardize_eval_periods(
  daily_obs,
  daily_sim,
  n_realizations,
  year_start_month = 1L
)
```

## Arguments

- daily_obs:

  List of observed data frames (one per grid).

- daily_sim:

  List of simulated realizations; each realization is a list of grids.

- n_realizations:

  Integer number of realizations.

- year_start_month:

  Integer 1-12. First month of the simulation year.

## Value

List with standardized \`daily_obs\`, \`daily_sim\`, and period bounds.
