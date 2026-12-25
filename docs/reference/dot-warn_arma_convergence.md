# Warn when the selected ARMA model did not converge

Warn when the selected ARMA model did not converge

## Usage

``` r
.warn_arma_convergence(fit, label)
```

## Arguments

- fit:

  List. Output from .warm_fit_arima_safe or .fit_warm_arima_forecast.

- label:

  Character. Series the model describes, such as "Band S2".

## Value

NULL, invisibly.
