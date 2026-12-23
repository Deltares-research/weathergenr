# Summarize one daily series by year

Summarize one daily series by year

## Usage

``` r
.summarize_years(data, spells, variables, heat_var = NULL, cold_var = NULL)
```

## Arguments

- data:

  Daily data of all grid cells with `id`, `date`, `year`, `mon`, the
  variables, and the limits `wet.th`, `very_wet.th`, `hot.th` and
  `cold.th`.

- spells:

  Data frame returned by
  [`.find_spells()`](https://deltares-research.github.io/weathergenr/reference/dot-find_spells.md)
  for `data`.

- variables:

  Character vector of variable names.

- heat_var, cold_var:

  Names of the variables that define hot and cold days, or `NULL`.

## Value

List with `yearly`, a data frame with one row per year; `record`,
statistics of the series as a whole; and `n_cells`. In `yearly`,
`precip` is the annual total and the other variables are annual means,
all averaged over the grid cells; `wet_days`, `very_wet_days`, `max_1`
and `max_5` are averages over the grid cells; the `_len` and `_n`
columns are the summed lengths and the numbers of the spells or events
that start in the year, over all grid cells.
