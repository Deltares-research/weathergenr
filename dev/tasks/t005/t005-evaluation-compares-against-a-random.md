---
title: Evaluation compares against a random slice of the observed record
type: todo-item
sequence: 5
status: backlog
area: code
origin: BlueEarth CST WF3 consistency check, 2026-12-08
queue:
created: 2026-12-08
updated: 2026-12-08
---

> [!note] Overview
> **Problem** — evaluate_weather_generator() trims observed and simulated series to a common length (.align_obs_sim_periods); when the record is longer than n_years it keeps a randomly placed contiguous window (.pick_contiguous_year_window, sample.int). In BlueEarth CST (Gabon-Ntoum, 2026-12-08) the generator was conditioned on 71 complete ERA5 years (1951-2021, 25.20 C) but evaluated against 1952-1991 (24.86 C, includes a dry 1950s), so the diagnostics showed realizations ~0.34 C warmer than 'observed' and a shifted rainfall pattern, while the generator matched its conditioning record.
>
> **Outcome** — Evaluation statistics compare realizations against the full observed record used for conditioning, whatever n_years is; only serial-year figures need a common length, and any window they use is fixed and logged rather than random.
>
> **Size and unknowns** — Small to medium. Unknown which statistics in evaluate_generator.R silently assume equal-length obs and sim series.

## Progress

- [ ] S1 Confirm which evaluation statistics and plots need equal-length series
- [ ] S2 Evaluate distribution statistics on the full observed record
- [ ] S3 Give serial-year plots a deterministic, logged window (or the full record)
- [ ] S4 Add a test with obs longer than n_years and record it in NEWS
