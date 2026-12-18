---
title: Evaluation spell lengths are not true spell lengths
type: todo-item
sequence: 12
status: closed
area: science
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-18
outcome: shipped
closed_at: '2026-12-18T21:12:26.156340+00:00'
result: True spell lengths, the wet_threshold option and the improved daily resampling
  step landed on main in merge 302d6dd; the package check with vignettes passed with
  0 errors and 0 warnings. Owner confirmed closure 2026-12-18.
last_event: 1
---

> [!note] Overview
> **Problem** — Evaluation computes spells as run lengths over the pooled days of one calendar month across all years, so spells are cut at month ends and joined across consecutive years, and on reanalysis data almost every day counts as wet.
>
> **Outcome** — Evaluation measures spells on the continuous daily series and attributes each spell to a month, with an option for an absolute wet-day threshold such as 1 mm.
>
> **Size and unknowns** — Medium. Spells count in the month they start (decided 2026-12-16). Unknown: whether the absolute threshold should become the default, to be decided from a small comparison.

## Progress

- [x] S1 Decide the spell-to-month attribution with the owner: the month the spell starts, once, at full length
- [x] S2 Compute spells on the continuous series and add the threshold option (`wet_threshold`)
- [x] S3 Compare the quantile threshold with 1 mm on the bundled data, and let the owner choose the default: `wet_q = 0.2` stays, and `generate_weather()` now defaults to 0.2 as well
- [x] S4 Run the end-to-end baseline gate before and after, and review any moved keys: 62 of 106 moved, accepted by the owner and re-recorded
- [x] S5 Update tests, documentation and NEWS
- [x] S6 Added by the owner during the task: improve the daily resampling step (standardized nearest-neighbour step, exact analogue-year weights, continuing with the next observed day on 60 percent of days) and compare it on thirteen climates

## Work location

Trunk `main`. Landed 2026-12-18 as merge commit `302d6dd` from branch `fix/t012` in session-1 (now parked).

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 6.
- Inferred from source reading in the review (`R/evaluate_generator.R`, about line 1149); not measured: spells are run lengths over the pooled days of one calendar month across all years. Observed and simulated series are treated alike, so the comparison is fair, but the statistic is not a true spell length.
- Measured in the review run: more than 99% of ERA5 days in the bundled data have some precipitation, so with `wet_q = 0.2` about 80% of days count as wet in every month, dry season included.
- Owner decision 2026-12-16: a spell that crosses months counts once, at full length, in the month it starts.
- Owner decision 2026-12-16: run a small experiment comparing the current quantile threshold (`wet_q = 0.2`) with a 1 mm threshold before choosing the default. Until then the quantile stays the default.

## Result so far

- Landed: true spell lengths and `wet_threshold` in the evaluation; the new daily resampling step with `annual_knn_n` deprecated; daily weather for twelve contrasting climates in `inst/extdata/climates`; a fix for the conditional correlation figure in arid climates; the Getting Started tutorial updated to the new results.
- Landing check on the merged tree: `check_only(build_vignettes = TRUE)` 0 errors, 0 warnings, 3 notes. Two notes are the known agent-configuration ones; the third is new, from relative `../reference/` links in the rewritten tutorial.
- Open questions, not yet tasks: whether the generator's wet threshold should exclude zero-rain days (measured: second-order); count-balanced state thresholds; the year-to-year spread of annual precipitation, which the new daily step does not improve.

## Refs

- `R/evaluate_generator.R`
- t004 `findings.md` (uses a 1 mm statistics threshold)
- `tests/testthat/helper-baseline.R`

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-18T21:12:26.156340+00:00",
    "action": "close",
    "result": "True spell lengths, the wet_threshold option and the improved daily resampling step landed on main in merge 302d6dd; the package check with vignettes passed with 0 errors and 0 warnings. Owner confirmed closure 2026-12-18.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
