# Arrange daily values as one matrix per variable

One row per day and one column per grid cell, so that a column is the
series of a cell and a statistic of all cells takes one matrix
operation.

## Usage

``` r
.daily_matrices(data, variables)
```

## Arguments

- data:

  Data frame with one row per grid cell and day, and columns `id`,
  `date`, `mon` and `variables`. All grid cells share the same dates.

- variables:

  Character vector of column names.

## Value

List with `ids`, the grid cells in column order; `mon`, the month of
each row; and `values`, a list of matrices named by variable.
