---
title: variable_labels and verbose settings do not take effect
type: todo-item
sequence: 9
status: closed
area: code
origin: getting-started-review
queue:
branch: main
created: 2026-12-14
updated: 2026-12-21
outcome: shipped
closed_at: '2026-12-21T14:29:36.834852+00:00'
result: variable_labels names the variables in the figures and the check table, and
  run_weather_generator() passes verbose to the evaluation. Landed as ea7d3a9; 362
  tests, the baseline gate and the release check passed.
last_event: 1
---

> [!note] Overview
> **Problem** — evaluate_weather_generator() accepts and documents variable_labels but never uses it, and run_weather_generator() does not pass verbose to the evaluation, so verbose = FALSE still prints the fit table.
>
> **Outcome** — variable_labels sets the variable names in every evaluation plot, and verbose = FALSE in run_weather_generator() silences the evaluation too.
>
> **Effort** — Low. Argument forwarding and two tests.
>
> **Risk** — Medium. Removing variable_labels would change a public argument. Unknown: whether to thread it through or remove it, which is the owner's interface choice.

## Progress

- [x] S1 Decide with the owner: thread variable_labels into the plot labels, or deprecate it — connect it (3.0.0 plan, 2026-12-21)
- [x] S2 Forward verbose from run_weather_generator() to evaluate_weather_generator()
- [x] S3 Add tests for both, a NEWS entry, and drop the vignette's results: hide workaround

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendations 2 and 10.
- Inspected 2026-12-14: `R/evaluate_generator.R:214` sets `variable_labels <- vars` when it is NULL and the argument is not used after that line. The styled plots label `temp` "Temperature", not the supplied "Mean temperature".
- Reported by the review from `R/generator.R:975`: `run_weather_generator()` calls `evaluate_weather_generator()` without `verbose`, so `verbose = FALSE` still prints the fit table. The vignette hides it with `results: hide`.

## Work location

Current: main. Landed on 2026-12-21 as merge ea7d3a9 from feat/t009 in session-1.

## Refs

- `R/evaluate_generator.R`, `R/generator.R`

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-21T14:29:36.834852+00:00",
    "action": "close",
    "result": "variable_labels names the variables in the figures and the check table, and run_weather_generator() passes verbose to the evaluation. Landed as ea7d3a9; 362 tests, the baseline gate and the release check passed.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
