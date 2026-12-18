---
title: Wet and dry day counts are double-weighted in the fit score
type: todo-item
sequence: 11
status: active
area: science
waiting_on: agent
waiting_for: implement the single wet-day metric and panel
branch: t011
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-18
---

> [!note] Overview
> **Problem** — Dry-day counts are the month length minus wet-day counts, so the wetdry_days_count panels mirror each other and mae_days_Dry equals mae_days_Wet, which weights that one property twice in overall_score.
>
> **Outcome** — Wet-day frequency enters the fit score once, and the diagnostic shows it in one panel.
>
> **Size and unknowns** — Small in code. Unknown: whether any user compares overall_score values across versions, since the ranks would change.

## Progress

- [ ] S1 Drop one of the mirrored metrics from the score and one panel from wetdry_days_count
- [ ] S2 Run the end-to-end baseline gate before and after, and review any moved keys
- [ ] S3 Update tests and add a NEWS entry

Next: record the baseline gate on the unchanged tree, then drop `mae_days_Dry` and the dry-day panel.

## Work location

Session `session-1`, branch `t011`.

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 5.
- Measured in the review run (seed 123, 9 realizations): `mae_days_Dry` equals `mae_days_Wet` in `attr(result$evaluation, "fit_summary")`. Dry days are the month length minus wet days by construction.
- Design choice for the owner: whether changing `overall_score` and ranks needs a deprecation note.

## Refs

- `R/evaluate_generator.R` (`.summarize_realization_fit()`, about line 960)
- `tests/testthat/helper-baseline.R` (baseline gate definitions)
