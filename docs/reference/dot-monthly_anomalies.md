# Subtract the monthly mean of each column

Subtract the monthly mean of each column

## Usage

``` r
.monthly_anomalies(x, mon)
```

## Arguments

- x:

  Matrix with one row per day.

- mon:

  Month of each row.

## Value

Matrix of departures from the mean of all days of the same month and
column; missing values are ignored and stay missing.
