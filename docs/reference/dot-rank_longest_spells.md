# Pair the longest spells of observed and simulated years by rank

Pair the longest spells of observed and simulated years by rank

## Usage

``` r
.rank_longest_spells(sim, obs)
```

## Arguments

- sim, obs:

  Data frames with `id`, `year`, `stat` and `value`, the longest spell
  that starts in the year; `sim` also has `rlz`.

## Value

Data frame with `rlz`, `id`, `variable`, `stat`, `type` (`"longest"`),
`rank`, `Simulated` and `Observed`, or `NULL` without spells.
