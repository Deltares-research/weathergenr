---
title: Evaluation statistics are reachable only through plot layers
type: todo-item
sequence: 10
status: active
area: code
waiting_on: agent
waiting_for: implement the statistics attribute
origin: getting-started-review
queue:
created: 2026-12-14
updated: 2026-12-18
---

> [!note] Overview
> **Problem** — Users who want their own evaluation figure must read statistics out of returned ggplot objects (for example result$evaluation$annual_precip$layers[[1]]$data), which breaks whenever a plot's layer order changes.
>
> **Outcome** — attr(out, "statistics") on the result of evaluate_weather_generator() holds the statistics behind each diagnostic, named like the plots and documented, and the Getting Started vignette reads its annual precipitation figure from it.
>
> **Size and unknowns** — Small. Unknown: whether the vignette figure and its quoted numbers stay identical once it reads the attribute instead of the plot layers.

## Progress

Next: Claim session-1 for t010, then return `plot_data` from `evaluate_weather_generator()` as the `statistics` attribute.

- [x] S1 Decide with the owner how the statistics are returned — an attribute beside `fit_summary` (owner, 2026-12-18)
- [ ] S2 Return them from evaluate_weather_generator() and document the structure
- [ ] S3 Add tests and a NEWS entry, and switch the vignette's custom figure to the new structure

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

## Evidence

- Source: the Getting Started vignette figure review of 2026-12-14 (dataviz-designer stage of the vignette rewrite), which listed ten package recommendations; this item carries recommendation 4.

## References

- `R/evaluate_generator.R` — `evaluate_weather_generator()` returns at line 391; `.build_plot_data()` builds the tables.
- `R/evaluate_generator_plots.R` — `create_all_diagnostic_plots()` shows which table each plot receives.
- t008 (annual precipitation plot redraw) — its step S3 replaces the vignette figure this task rewires.
