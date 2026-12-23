# Choose the variables that define hot and cold days

Choose the variables that define hot and cold days

## Usage

``` r
.resolve_event_variables(
  vars,
  heat_var = NULL,
  cold_var = NULL,
  hot_q = 0.95,
  cold_q = 0.05
)
```

## Arguments

- vars:

  Character vector of the evaluated variables.

- heat_var, cold_var:

  A variable name, or `NULL` to choose one.

- hot_q, cold_q:

  Quantiles to validate.

## Value

List with `heat` and `cold`, each a variable name or `NULL` when no
suitable variable is evaluated.
