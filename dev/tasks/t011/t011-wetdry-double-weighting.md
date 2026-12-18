---
title: Wet and dry day counts are double-weighted in the fit score
type: todo-item
sequence: 11
status: active
area: science
waiting_on: owner
waiting_for: review the branch and approve landing
branch: chore/t011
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

- [x] S1 Dropped `mae_days_Dry` from `fit_summary` and the score; `wetdry_days_count` draws wet days in one panel, with styled axes labelled "wet days per month"
- [x] S2 Baseline gate passed before (8 of 8); after, 14 of 104 keys moved, all `eval.*` (see Evidence); baseline re-recorded and the gate passes again
- [x] S3 Tests assert the absent column and the single panel; NEWS entry and the Getting Started text updated

Next: owner reviews branch `chore/t011` and approves landing.

## Work location

Session `session-1`, branch `chore/t011`.

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 5.
- Measured in the review run (seed 123, 9 realizations): `mae_days_Dry` equals `mae_days_Wet` in `attr(result$evaluation, "fit_summary")`. Dry days are the month length minus wet days by construction.
- Design choice for the owner: whether changing `overall_score` and ranks needs a deprecation note. The branch carries a NEWS entry only, stating that scores are not comparable with earlier versions; nothing is deprecated because the removed column duplicated a kept one.
- Baseline delta of 2026-12-18 (`Rscript tools/record_baseline.R --dry-run`): in both scenarios `eval.fit_columns` and `eval.hash_fit_summary` changed, `mae_days_Dry` disappeared, and `overall_score` rescaled from ten metrics to nine (water year 0.1000 and 0.9000 to 0.1111 and 0.8889; calendar year 0.5 and 0.5 to 0.5556 and 0.4444). The two calendar-year realizations, previously tied, swapped rank. No `gen.*` key moved.
- The frozen vignette results in `vignettes/_freeze/` are not re-rendered on the branch; earlier refreshes happened at release.

## Refs

- `R/evaluate_generator.R` (`.summarize_realization_fit()`, about line 960)
- `tests/testthat/helper-baseline.R` (baseline gate definitions)
