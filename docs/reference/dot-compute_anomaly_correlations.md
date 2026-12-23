# Correlate monthly anomalies between grid cells and between variables

Computes only the pairs that the evaluation reports: the same variable
in two grid cells, and two variables in the same grid cell.

## Usage

``` r
.compute_anomaly_correlations(data, variables)
```

## Arguments

- data:

  Data frame with `date`, `id`, `mon` and the variables.

- variables:

  Character vector of variable names to correlate.

## Value

Data frame with one row per pair: `id1`, `variable1`, `id2`, `variable2`
and `value`.
