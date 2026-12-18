---
title: Evaluation statistics are reachable only through plot layers
type: todo-item
sequence: 10
status: closed
area: code
branch: feat/t010
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-18
outcome: shipped
closed_at: '2026-12-18T20:50:15.637417+00:00'
result: attr(out, "statistics") returns each diagnostic's table under its plot name,
  documented and tested; the vignette reads it. Landed in merge 3c878c0 with all checks
  passing and no baseline key moved; t008 can start.
last_event: 1
---

> [!note] Overview
> **Problem** — Users who want their own evaluation figure must read statistics out of returned ggplot objects (for example result$evaluation$annual_precip$layers[[1]]$data), which breaks whenever a plot's layer order changes.
>
> **Outcome** — attr(out, "statistics") on the result of evaluate_weather_generator() holds the statistics behind each diagnostic, named like the plots and documented, and the Getting Started vignette reads its annual precipitation figure from it.
>
> **Size and unknowns** — Small. Unknown: whether the vignette figure and its quoted numbers stay identical once it reads the attribute instead of the plot layers.

## Progress

- [x] S1 Decide with the owner how the statistics are returned — an attribute beside `fit_summary` (owner, 2026-12-18)
- [x] S2 `attr(out, "statistics")` returns each plot's table under the plot's name; the Statistics section of `?evaluate_weather_generator` gives each entry's columns and the rows its plot uses
- [x] S3 The unmocked evaluation test asserts the names equal the plot names and checks each entry's columns; NEWS entry added; the vignette reads the attribute instead of `$layers`

## Scope and acceptance

**Decision (owner, 2026-12-18).** The statistics are returned as `attr(out, "statistics")`, beside the existing `fit_summary` and `metadata` attributes. Rejected: a `$statistics` list element, because the return value is a list of plots that callers iterate over; and one long table, because the diagnostics have incompatible keys.

**Structure.** A named list with `names(statistics)` identical to `names(out)`, including the per-variable `annual_pattern_<variable>` entries. Each entry is the table its plot builder receives in `create_all_diagnostic_plots()`: a data frame where observed and simulated values are already merged (`Observed` and `Simulated` columns), and `list(sim = , obs = )` where the builder takes two tables (`annual_pattern_*`, `annual_precip`). Entries are not pre-filtered to what the plot shows; the documentation says which rows a plot uses (for `annual_precip`: `stat == "mean"`, `variable == "precip"`).

**In scope.** `R/evaluate_generator.R` (the return value, its `@return` roxygen and example), `tests/testthat/test-evaluate_generator.R`, `NEWS.md` under the development heading, and `vignettes/getting_started.qmd` lines 305 to 308, where `annual_sim` and `annual_obs` come from `layers[[1]]$data` and `layers[[2]]$data`. Regenerate `man/` with `devtools::document()`.

**Out of scope.** No change to how any statistic is computed, to the plots, to `fit_summary`, or to the exported signature of `create_all_diagnostic_plots()`. No new dependency. The redraw of the annual precipitation plot belongs to t008, which should start after this task lands. `docs/` is refreshed at release, not here.

**The hard part.** Everything needed already exists in `plot_data` from `.build_plot_data()`; the work is naming, documenting and testing it. One table (`daily_stats_season`) feeds three plots, so three entries share it.

**Stop and report** if a statistic must be recomputed or reshaped to meet the structure above, if a baseline key moves, or if the vignette figure or any number quoted in its text changes.

Done when: `attr(out, "statistics")` has the structure above and is documented in `?evaluate_weather_generator`; a test asserts its names equal the plot names and checks the columns of each entry; the vignette no longer reads `$layers`; and the checks below pass on the committed branch.

**Checks.**

- Baseline gate before the first edit and after the last (`AGENTS.md` § Key Commands); run `devtools::install()` first so the workers load the branch. No key may move: a moved key disproves "no statistic changed".
- `testthat::test_file("tests/testthat/test-evaluate_generator.R")`, then `devtools::test()`.
- `Rscript tools/lint.R --changed`.
- Once, on the final commit: `source("tools/build_site_tools.R"); check_only(build_vignettes = TRUE)`. This also renders the vignette; compare the annual precipitation figure with the one on `main`.

**Landing.** Commit on the task branch and leave it ready for review; the owner approves landing. Do not push.

## Work location

Landed on `main` in merge `3c878c0` (2026-12-18). Formerly session `session-1`, branch `feat/t010`, commits `574d31e` and `e8f810a` (rebased from `b81b138` and `f94202a`).

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 4.
- Checks of 2026-12-18 on branch `feat/t010`, commit `b81b138`: baseline gate 8 of 8 before (at `a82b6a1`) and after, each against a private install of that tree, so no key moved; `test-evaluate_generator.R` 360 passed; `devtools::test()` 1713 passed, 4 skipped (the opt-in baseline), 0 failed; `tools/lint.R --changed` no lints; `check_only(build_vignettes = TRUE)` 0 errors, 0 warnings, 3 notes, the same three as at the t012 landing.
- Vignette figure: in the vignette's own run (seed 123, nine realizations) the attribute's precipitation means equal the former layer data column for column (180 simulated and 21 observed rows), so the figure and the quoted numbers (means 7.3 to 7.6, SDs 0.4 to 0.9, observed 7.5 and 0.7, range 5.9 to 8.8, highest 9.2, lowest 5.8) are unchanged. Compared by data, not by image.
- Owner decision of 2026-12-18: the conditional correlation counts are returned as `n_sim` and `n_obs` instead of the join's `n.x` and `n.y` (commit `f94202a`, a join suffix only; no value changes); the mixed `id1`, `id2` and `rlz` types are accepted as documented. Checks on `f94202a`: baseline gate 8 of 8 against a private install of that commit; `test-evaluate_generator.R` 360 passed; `devtools::test()` 1713 passed, 4 skipped, 0 failed; lint of both changed R files 0; `check_only(build_vignettes = TRUE)` 0 errors, 0 warnings, the same 3 notes. The landed tree equals `f94202a` outside `dev/`.

## References

- `R/evaluate_generator.R` — `evaluate_weather_generator()` returns at line 391; `.build_plot_data()` builds the tables.
- `R/evaluate_generator_plots.R` — `create_all_diagnostic_plots()` shows which table each plot receives.
- t008 (annual precipitation plot redraw) — its step S3 replaces the vignette figure this task rewires.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-18T20:50:15.637417+00:00",
    "action": "close",
    "result": "attr(out, \"statistics\") returns each diagnostic's table under its plot name, documented and tested; the vignette reads it. Landed in merge 3c878c0 with all checks passing and no baseline key moved; t008 can start.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
