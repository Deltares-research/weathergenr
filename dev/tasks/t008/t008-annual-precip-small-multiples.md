---
title: Annual precipitation plot aligns years that do not correspond
type: todo-item
sequence: 8
status: active
area: figures
waiting_on: agent
waiting_for: redraw the plot as small multiples
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-18
---

> [!note] Overview
> **Problem** — The annual_precip diagnostic overlays nine realizations and the observed series on one serial-year axis, inviting a year-by-year comparison that has no meaning, and its title gives no unit.
>
> **Outcome** — The annual_precip diagnostic shows each series in its own panel on shared axes against the observed mean and range, with the unit in its title, and the Getting Started vignette uses it in place of its own redraw.
>
> **Size and unknowns** — Small to medium: one plot builder, its restyling path and their tests. Unknown: how the panel grid reads with many realizations (30 or more).

## Progress

Next: Claim session-1 for t008, then port the vignette's `fig-annual-precip` chunk into `.create_annual_precip_plot()`.

- [ ] S1 Redraw .create_annual_precip_plot() as small multiples, porting the Getting Started vignette's prototype
- [ ] S2 Update the plot test and add a NEWS entry
- [ ] S3 Replace the vignette's custom redraw with the package plot

## Scope and acceptance

**Design, already settled** (figure review of 2026-12-14, see Evidence). One panel per series on shared x and y axes: the observed series first, then one per realization. Every panel carries the observed mean as a horizontal line and the observed range as a band. Do not draw a band or percentiles across realizations. Each series counts its years from 1 and may differ in length, as the 2026-12 evaluation fix (t005) left it. The prototype to port is the `fig-annual-precip` chunk in `vignettes/getting_started.qmd` (lines 299 to 353). Take colours, line weights and the theme from the package's plot style (`.plot_color()`, `.PLOT_GEOM`, `theme_weathergenr()`), not from the vignette's local objects.

**In scope.**

- `R/evaluate_generator_plots.R`: `.create_annual_precip_plot()` and its roxygen. Put the unit in the title; the y label currently carries `mm/day`.
- `R/plot_review_style.R`: `style_weather_plot(p, "annual_precip")` is exported and restyles this plot through `.diagnostic_annual()`, which it shares with `warm_annual_precip` and which walks the plot's layers. It must keep working on the new plot, and `warm_annual_precip` must not change.
- Export geometry: the plot is saved in the `wide` family at 8 by 4.5 inches as an unfaceted figure. Choose the family or size that fits a panel grid through `.export_figure()`, not a hard-coded size.
- Tests that pin the old shape: `tests/testthat/test-evaluate_generator.R` (near lines 987 and 1626) and `tests/testthat/test-plot_panel_layout.R` (lines 56 to 78).
- `NEWS.md` under the development heading.
- The vignette chunk: replace the custom redraw with the package plot, and keep the caption, alt text and surrounding prose true to what is drawn.

**Out of scope.** No change to any statistic, to `attr(out, "statistics")`, to `fit_summary`, to `warm_annual_precip`, or to other diagnostics. No new dependency. `docs/` and `vignettes/_freeze/` are refreshed at release.

**The hard part.** The panel count is the number of realizations plus one, and it is not bounded: the vignette has nine, real runs can have many more. Render the plot with 9, 30 and 100 realizations and look at the results.

**Stop and report** if the grid is not legible at 30 realizations: how to summarise many realizations is the owner's design choice, not one to settle in code. Stop also if keeping `style_weather_plot()` working needs a change to its exported signature or to `warm_annual_precip`, or if any number quoted in the vignette text changes.

Done when: the builder returns the panel plot for the standard run; `style_weather_plot(p, "annual_precip")` succeeds on it, including the two-year and one-year cases the existing test covers; saved output goes through `.export_figure()` at a size that fits the grid; the vignette draws the package plot; and the checks below pass on the committed branch.

**Checks.**

- `testthat::test_file()` on `test-evaluate_generator.R`, `test-plot_panel_layout.R` and `test-plot_export.R`, then `devtools::test()`. Run `devtools::install()` first: the lint and the worker tests read the installed package.
- Lint both changed R files; `tools/lint.R --changed` sees only uncommitted files, so run it before committing or lint the files directly.
- Once, on the final commit: `source("tools/build_site_tools.R"); check_only(build_vignettes = TRUE)`.
- Look at the rendered figure at 9, 30 and 100 realizations and at the vignette figure, and keep the images in the task's `.tmp/` for the owner.
- The baseline gate is not required: plots are not fingerprinted and no statistic changes. The statistics test added on 2026-12-18 must still pass unchanged; if it needs editing, a table changed and that is a stop.

**Landing.** Commit on the task branch and leave it ready for review; the owner approves landing. Do not push.

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 3.
- The vignette redraws this figure as small multiples: one panel per series on shared axes, the observed mean as a line and the observed range as a band. The review rejected a band across realizations because serial years of different series do not correspond and nine members do not support percentiles.
- Since 2026-12-18 the vignette reads the series from `attr(result$evaluation, "statistics")$annual_precip` (t010, landed in 3c878c0).

## References

- `R/evaluate_generator_plots.R` — `.create_annual_precip_plot()`, line 823.
- `R/plot_review_style.R` — `style_weather_plot()` and `.diagnostic_annual()`, line 468.
- `vignettes/getting_started.qmd` — the prototype chunk `fig-annual-precip`.
- t005 (evaluation on the full observed record) — aligned both traces at serial year 1.
- t010 (evaluation statistics attribute) — closed; stable access to the statistics this plot draws.
