---
title: Evaluation compares against a random slice of the observed record
type: todo-item
sequence: 5
status: closed
branch: main
area: code
origin: BlueEarth CST WF3 consistency check, 2026-12-08
queue:
created: 2026-12-08
updated: 2026-12-18
outcome: shipped
closed_at: '2026-12-18T21:12:27.665880+00:00'
result: Evaluation uses the full observed conditioning period; landed on main in efba614
  with a regression test and NEWS entry. Owner confirmed closure 2026-12-18 after
  t010 and t012 were built and checked on top of it.
last_event: 1
---

> [!note] Overview
> **Problem** — `evaluate_weather_generator()` randomly truncates the observed reference period when it exceeds the simulation length. The resulting difference in reference climate can appear as generator bias.
>
> **Outcome** — Evaluation statistics use the full observed conditioning period regardless of the simulation length. The annual precipitation plot retains the available years on each side and verbose output logs both periods.
>
> **Size and unknowns** — Small. The evaluator's fit metrics already compare independently summarized records.

## Progress

- [x] S1 Confirm which evaluation statistics and plots need equal-length series — fit metrics compare independently summarized records, and the annual plot can display unequal-length traces.
- [x] S2 Evaluate distribution statistics on the full observed record — retain the longest contiguous complete-year block on each side.
- [x] S3 Use the full periods in the annual precipitation plot — both traces start at serial year 1, and verbose output logs the year ranges.
- [x] S4 Add a test with obs longer than n_years and record it in NEWS — the regression checks temperature mean error and the full observed trace with three observed water years and two simulated years.

## Work location

Trunk `main`. Landed 2026-12-08 as commit `efba614`.

## Evidence

In BlueEarth CST (Gabon-Ntoum, 2026-12-08), the generator was conditioned on 71 complete ERA5 years (1951–2021, 25.20 °C). Evaluation used 1952–1991 (24.86 °C), including a dry period in the 1950s. The diagnostics showed realizations about 0.34 °C warmer than that observed slice and a shifted rainfall pattern, while the simulations matched the conditioning period.

The focused evaluation tests and full `devtools::test()` suite passed, with two `stat_summary()` warnings about one non-finite row in the full assessment's plot checks. Changed-file lint passed. The baseline passed before the change. The recorder found 23 changed calendar-year evaluation fingerprints after retaining observed 2000–2020 instead of 2001–2020. Generation fingerprints and the water-year case matched the prior baseline. The regenerated baseline passed in serial and parallel. `check_only(document = FALSE)` finished with zero errors, zero warnings and two notes about local hidden configuration and path length in the source tarball.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-18T21:12:27.665880+00:00",
    "action": "close",
    "result": "Evaluation uses the full observed conditioning period; landed on main in efba614 with a regression test and NEWS entry. Owner confirmed closure 2026-12-18 after t010 and t012 were built and checked on top of it.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
