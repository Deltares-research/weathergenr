# Fit one ARMA candidate

Fits one ARMA(p,q) model by maximum likelihood, without two kinds of
warning. The optimizer can try a point without a valid likelihood on its
way to the solution, which gives "NaNs produced". Non-convergence stays
available as `code` in the result, so that the caller can report it for
the selected model only.

## Usage

``` r
.fit_arma_candidate(x, p, q, ...)
```

## Arguments

- x:

  Numeric vector. Should be centered.

- p:

  Integer. AR order.

- q:

  Integer. MA order.

- ...:

  Further arguments for stats::arima.

## Value

Result of stats::arima, or NULL if the fit fails.
