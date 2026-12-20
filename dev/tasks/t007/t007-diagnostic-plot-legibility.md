---
title: Diagnostic plots hide what their marks and bands mean
type: todo-item
sequence: 7
status: backlog
area: figures
waiting_on: agent
waiting_for: ready to start
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-20
---

> [!note] Overview
> **Problem** — Several diagnostics leave encodings unexplained at page size: styled plots repeat the title above every panel, the WARM wavelet band and line roles are unlabelled, box plots hide that 21 observed values face 180 simulated, and reference lines render near-black.
>
> **Outcome** — Each diagnostic shows its title once, labels every line role, band and unit it draws, and keeps its colour roles visible at the vignette's page size.
>
> **Effort** — Medium. Mostly plot code in the *_plots.R modules.
>
> **Risk** — Low. Only figures change, and it is easy to undo. Unknown: whether hoisting titles in .diagnostic_arrange() changes any saved-plot layout users rely on.

## Progress

- [ ] S1 Show the title once in style_weather_plot() output (.diagnostic_arrange(), R/plot_review_style.R)
- [ ] S2 warm_annual_wavelet: label the band's quantiles or draw each retained spectrum, label the four line roles, give the y axis quantity and unit, enlarge the Not compared label
- [ ] S3 annual_pattern_* and monthly_cycle: state the observed and simulated counts, and replace the shared subtitle that misdescribes box plots
- [ ] S4 Thicken styled reference lines to about 0.5 mm so their colour role reads
- [ ] S5 Update plot tests and add a NEWS entry

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendations 1, 7, 8 and 9.
- Inferred from the review's reading of the rendered figures; not measured by a test:
  - `style_weather_plot()` repeats the title and subtitle above every panel when the plot was built with titles, the pipeline default; on `wetdry_days_count` the repeated titles overlap.
  - `warm_annual_wavelet` (`R/warm_filtering_plots.R`) draws a band from the median to the 95th percentile of the retained spectra (`plot_wavelet_q = c(0.50, 0.95)`), asymmetric and unlabelled. The unstyled y label is "Power" with no unit; the styled one is a unit with no quantity. The "Not compared" label is about 6 pt, and the four line roles have no legend.
  - `annual_pattern_*` boxes compare 21 observed values with 180 pooled simulated values per month; the shared subtitle ("Value range and median from all simulations...") is wrong for box plots and for `monthly_cycle`.
  - Measured by pixel sampling in the review: styled reference lines are 0.30 mm, about one screen pixel, and read near-black rather than blue at page size.

## Refs

- `R/plot_review_style.R`, `R/warm_filtering_plots.R`, `R/evaluate_generator_plots.R`
- `vignettes/getting_started.qmd` (the `figure-helper` chunk works around the repeated titles)
