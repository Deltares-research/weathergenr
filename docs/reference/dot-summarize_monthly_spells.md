# Mean wet and dry spell lengths by start month

Mean wet and dry spell lengths by start month

## Usage

``` r
.summarize_monthly_spells(spells)
```

## Arguments

- spells:

  Data frame returned by
  [`.find_spells()`](https://deltares-research.github.io/weathergenr/reference/dot-find_spells.md).

## Value

Data frame with `id`, `mon`, `Dry_spells` and `Wet_spells` (mean lengths
in days, `NA` when no complete spell of that type starts in the month).
Months without any complete spell have no row.
