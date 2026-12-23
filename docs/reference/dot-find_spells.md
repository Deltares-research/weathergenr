# Find the complete wet and dry spells of each grid cell

Finds spells in the continuous daily series of each grid cell, so a
spell can cross month and year boundaries. Each day is classified with
its own threshold. Only complete spells count: both neighbouring days
must be observed and in the opposite state.

## Usage

``` r
.find_spells(data)
```

## Arguments

- data:

  Data frame with one row per grid cell and day, and columns `id`,
  `date`, `year`, `mon`, `precip` and `wet.th` (the wet-day threshold).

## Value

Data frame with one row per spell: `id`, the `year` and `mon` it starts
in, `wet`, and `n_days`, its length.
