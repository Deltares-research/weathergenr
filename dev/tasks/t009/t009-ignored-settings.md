---
title: variable_labels and verbose settings do not take effect
type: todo-item
sequence: 9
status: active
area: code
waiting_on: agent
waiting_for: connect both settings and test them
origin: getting-started-review
queue:
branch: feat/t009
created: 2026-12-14
updated: 2026-12-20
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

Next: Pass variable_labels to the plot labels.

- [x] S1 Decide with the owner: thread variable_labels into the plot labels, or deprecate it — connect it (3.0.0 plan, 2026-12-21)
- [ ] S2 Forward verbose from run_weather_generator() to evaluate_weather_generator()
- [ ] S3 Add tests for both, a NEWS entry, and drop the vignette's results: hide workaround

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendations 2 and 10.
- Inspected 2026-12-14: `R/evaluate_generator.R:214` sets `variable_labels <- vars` when it is NULL and the argument is not used after that line. The styled plots label `temp` "Temperature", not the supplied "Mean temperature".
- Reported by the review from `R/generator.R:975`: `run_weather_generator()` calls `evaluate_weather_generator()` without `verbose`, so `verbose = FALSE` still prints the fit table. The vignette hides it with `results: hide`.

## Work location

Current: session-1, feat/t009.

## Refs

- `R/evaluate_generator.R`, `R/generator.R`
