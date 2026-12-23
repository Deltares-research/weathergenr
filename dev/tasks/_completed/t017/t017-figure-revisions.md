---
title: Revise the diagnostic figures after first use
type: todo-item
sequence: 17
status: closed
area: figures
queue:
created: 2026-12-21
updated: 2026-12-23
outcome: shipped
closed_at: '2026-12-23T16:29:22.507072+00:00'
result: 'All figure points of the owner are corrected and on main: layout, type size,
  captions, component maps and the tail mass in warm_annual_stats. Tests, lint and
  the package check passed; commits are in the note.'
last_event: 1
---

> [!note] Overview
> **Problem** — Real runs show glitches in the redesigned figures, such as overlapping legend text in obs_power_spectra.
>
> **Outcome** — Every figure the owner points out is corrected, with the shared type size and page widths kept.
>
> **Effort** — Low. One figure at a time, with the owner's review
>
> **Risk** — Low. Unknown: how many figures need a change

## Progress

- [x] S1 obs_power_spectra: separate the legend title from its bar, and make the text smaller relative to the page
- [x] S2 Further points from the owner
- [x] S3 Run the checks and land
- [x] S4 Second round of 2026-12-23: captions, component maps and the tail mass error

## Evidence

- `obs_power_spectra`: legend title clear of the color bar, legend of the global spectrum below its panel.
- The year axis of simulated series reads "Serial year" in every figure.
- Type stays 7 pt; the page follows from the number of panels, so text and scatter panels keep one proportion. Four scatter panels stand two by two.
- `fit_summary` has one row per statistic, and `run_weather_generator()` saves it and `ensemble_check` as CSV files.
- 362 tests with the baseline gate passed; the release check had no errors or warnings. The baseline moved only in the shape of `fit_summary`.
- Second round, `8b1d762` to `b2cfd8c`: captions reworded with the owner, added to the climate perturbation figures, and aligned with the panels; cell outlines and a square-root color scale in the component maps; `warm_annual_stats` draws the full difference in tail mass. Full tests, lint and the package check passed.

## Work location

Current: main. Landed on 2026-12-21 as merge d6615dd from feat/t017 in session-1.

Second landing on 2026-12-21 as dac3a2d: smaller see-through scatter points and range bars, and a thinner diagonal.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-23T16:29:22.507072+00:00",
    "action": "close",
    "result": "All figure points of the owner are corrected and on main: layout, type size, captions, component maps and the tail mass in warm_annual_stats. Tests, lint and the package check passed; commits are in the note.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
