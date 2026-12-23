# Find runs of consecutive days in one state

Finds runs in the continuous daily series of each grid cell, so a run
can cross month and year boundaries. February 28 and March 1 are
consecutive. A run is complete when both neighbouring days are present
and in another state.

## Usage

``` r
.find_runs(data, state, complete = TRUE)
```

## Arguments

- data:

  Data frame with one row per grid cell and day, and columns `id`,
  `date`, `year` and `mon`.

- state:

  Vector with the state of each row of `data`; `NA` ends a run.

- complete:

  Logical. Keep only complete runs.

## Value

Data frame with one row per run: `id`, the `year` and `mon` it starts
in, its `state`, and `n_days`, its length.
