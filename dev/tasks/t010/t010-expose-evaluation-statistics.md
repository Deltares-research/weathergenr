---
title: Evaluation statistics are reachable only through plot layers
type: todo-item
sequence: 10
status: backlog
area: code
waiting_on: owner
waiting_for: choose how evaluation statistics are returned
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-16
---

> [!note] Overview
> **Problem** — Users who want their own evaluation figure must read statistics out of returned ggplot objects (for example result$evaluation$annual_precip$layers[[i]]$data), which breaks whenever a plot's layer order changes.
>
> **Outcome** — evaluate_weather_generator() returns the statistics behind each diagnostic in a documented, stable structure beside the plots.
>
> **Size and unknowns** — Small to medium. Unknown: the shape of the returned statistics (attribute, list element or tidy table), which is an interface choice.

## Progress

- [ ] S1 Decide with the owner how the statistics are returned
- [ ] S2 Return them from evaluate_weather_generator() and document the structure
- [ ] S3 Add tests and a NEWS entry, and switch the vignette's custom figure to the new structure

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 4.
- The vignette's `annual_precip` redraw reads `result$evaluation$annual_precip$layers[[i]]$data`, which depends on layer order.
- Design choice for the owner: S1, the returned structure.

## Refs

- `R/evaluate_generator.R`
- t008 (its vignette prototype is the first consumer)
