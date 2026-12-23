# Correlate the columns of a matrix

Correlate the columns of a matrix

## Usage

``` r
.cor_matrix(x)
```

## Arguments

- x:

  Matrix with one row per day.

## Value

Matrix of Pearson correlations over the days on which both columns have
a value, `NA` for a constant column.
