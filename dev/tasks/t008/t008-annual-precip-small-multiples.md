---
title: Annual precipitation plot aligns years that do not correspond
type: todo-item
sequence: 8
status: backlog
area: figures
waiting_on: agent
waiting_for: ready to start
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-16
---

> [!note] Overview
> **Problem** — The annual_precip diagnostic overlays nine realizations and the observed series on one serial-year axis, inviting a year-by-year comparison that has no meaning, and its title gives no unit.
>
> **Outcome** — The annual_precip diagnostic shows each series in its own panel on shared axes against the observed mean and range, with the unit in its title.
>
> **Size and unknowns** — Small: one plot builder and its test. Unknown: whether t005's serial-year alignment needs revisiting once the overlay is gone.

## Progress

- [ ] S1 Redraw .create_annual_precip_plot() as small multiples, porting the Getting Started vignette's prototype
- [ ] S2 Update the plot test and add a NEWS entry
- [ ] S3 Replace the vignette's custom redraw with the package plot

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 3.
- The vignette redraws this figure as small multiples from the returned plot's layer data: one panel per series on shared axes, the observed mean as a line and the observed range as a band. The review rejected a band across realizations because serial years of different series do not correspond and nine members do not support percentiles.

## Refs

- `R/evaluate_generator_plots.R` (`.create_annual_precip_plot()`)
- t005 (aligned both traces at serial year 1)
- t010 (stable access to the statistics this plot draws)
