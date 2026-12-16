---
title: Evaluation spell lengths are not true spell lengths
type: todo-item
sequence: 12
status: active
area: science
waiting_on: agent
waiting_for: continuous spells and the threshold comparison
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-16
---

> [!note] Overview
> **Problem** — Evaluation computes spells as run lengths over the pooled days of one calendar month across all years, so spells are cut at month ends and joined across consecutive years, and on reanalysis data almost every day counts as wet.
>
> **Outcome** — Evaluation measures spells on the continuous daily series and attributes each spell to a month, with an option for an absolute wet-day threshold such as 1 mm.
>
> **Size and unknowns** — Medium. Spells count in the month they start (decided 2026-12-16). Unknown: whether the absolute threshold should become the default, to be decided from a small comparison.

## Progress

- [x] S1 Decide the spell-to-month attribution with the owner: the month the spell starts, once, at full length
- [ ] S2 Compute spells on the continuous series and add the threshold option
- [ ] S3 Compare the quantile threshold with 1 mm on the bundled data, and let the owner choose the default
- [ ] S4 Run the end-to-end baseline gate before and after, and review any moved keys
- [ ] S5 Update tests, documentation and NEWS

Next: S2 on branch `fix/t012` in session-1; keep the quantile default until the owner has seen S3.

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 6.
- Inferred from source reading in the review (`R/evaluate_generator.R`, about line 1149); not measured: spells are run lengths over the pooled days of one calendar month across all years. Observed and simulated series are treated alike, so the comparison is fair, but the statistic is not a true spell length.
- Measured in the review run: more than 99% of ERA5 days in the bundled data have some precipitation, so with `wet_q = 0.2` about 80% of days count as wet in every month, dry season included.
- Owner decision 2026-12-16: a spell that crosses months counts once, at full length, in the month it starts.
- Owner decision 2026-12-16: run a small experiment comparing the current quantile threshold (`wet_q = 0.2`) with a 1 mm threshold before choosing the default. Until then the quantile stays the default.

## Refs

- `R/evaluate_generator.R`
- t004 `findings.md` (uses a 1 mm statistics threshold)
- `tests/testthat/helper-baseline.R`
