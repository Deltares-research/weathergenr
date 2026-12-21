---
title: Replace the realization rank with an ensemble check and trace profiles
type: todo-item
sequence: 14
status: closed
branch: main
area: science
queue:
created: 2026-12-20
updated: 2026-12-21
outcome: shipped
closed_at: '2026-12-21T12:34:14.343791+00:00'
result: Score and rank replaced by an ensemble check and a per-realization difference
  table, landed on main as 3022254 with the pipeline script change c6ca88d. Tests,
  baseline gate and release check passed; evidence is in the note.
last_event: 1
---

> [!note] Overview
> **Problem** — The fit score ranks realizations by closeness to the observed statistics, so it counts natural variability as error. It also has no annual or multi-year term, and its scaling and weights are arbitrary.
>
> **Outcome** — `evaluate_weather_generator()` shows where each observed statistic sits in the spread across realizations, and describes each realization by its droughts and wet periods relative to the record. It returns no overall score or rank.
>
> **Effort** — Medium. A prototype on Ntoum, then the evaluation code, tests, baseline, tutorial and pipeline output.
>
> **Risk** — Medium. `fit_summary` changes shape, which breaks scripts that read it, and a check on few realizations can pass while proving little. Unknown: the tolerance for the basics flag.

## Progress


- [x] S1 Prototype both tables as a script on the existing Ntoum run, with no package change — [prototype-tables.md](prototype-tables.md), written by [prototype.R](prototype.R)
- [x] S2 Owner settles the statistics list, including which statistics of Najibi et al. (2024) to add, the basics tolerance, and whether the per-metric error columns stay — settled on 2026-12-21, see Decisions
- [x] S3 Build the ensemble check in `R/evaluate_generator.R`, with the record-length rule from Scope — `attr(out, "ensemble_check")` (c30405f)
- [x] S4 Build the realization profile with its marks for values outside the record's sampling range, and remove `overall_score`, `rank`, the per-metric error columns and the printed ranking — `attr(out, "fit_summary")` keeps its name (c30405f, 7352c98)
- [x] S5 Update the tests, redefine the baseline fingerprint that hashes `fit_summary`, and re-record it after review — 1c50792, 100f6ef; only evaluation keys moved
- [x] S6 Update the help pages, the tutorial's fit section, the pipeline's `fit_summary.csv` output and `NEWS.md` — the pipeline script also writes `ensemble_check.csv` (c6ca88d)

## Work location

Current: main. Landed on 2026-12-21 as merge 3022254 from feat/t014 in session-1, which is parked.

## Scope and acceptance

In scope:

- **Ensemble check.** One row per statistic: the observed value, the median and range across realizations, and how many realizations lie above the observed value. Statistics: the mean, standard deviation and lag-1 correlation of annual precipitation; wet and very wet days per year and mean spell lengths; the annual mean and detrended standard deviation of every other variable; and the length-dependent ones, which are the driest and wettest 1-, 3- and 5-year means and the longest dry and wet spells. As built, the monthly statistics and the correlations stay in the figures, which already show the range of the realizations against the observed value.
- **Realization profile.** One row per realization: its difference from the record in every statistic of the ensemble check, in percent, or in days for spell lengths. Rows are not ranked and get no pass or fail verdict.
- **Record length.** Length-dependent statistics are compared only when a realization is as long as the observed record.
- **Selection.** As built, the help page says that realizations of `generate_weather()` follow annual series selected on the mean and standard deviation. A column was dropped, because the evaluation accepts any simulated data and cannot know how it was selected.
- **Additions from Najibi et al. (2024).** The wettest day of each year (its mean over years) and of the whole record; the wettest 5 days of each year; the driest and wettest 10-year means; and heat waves per year with their mean and longest length. Cold spells mirror the heat waves, with a low percentile of the daily minimum as the limit.
- **Sampling range of the record.** The ensemble check gives the 95 % range of each statistic from resampling the record's years, for statistics that do not depend on the order of years. Any value of a realization outside that range is marked.
- **General, not fitted to one site.** Ntoum is the test case only. Limits are percentiles of each grid cell's observed record or a user setting, never fixed values: a hot day is above the 95th percentile of the observed daily values by default. Years follow `year_start_month`. A statistic is left out, with a message, when its variable is absent; precipitation is found by the name `precip`, and the variable for heat waves is an argument. A k-year mean is reported only when the record has at least 3k years. The standard deviation of annual temperature is compared after the linear trend is removed from the record. All of it works for one grid cell, one realization and a precipitation-only run.

Out of scope: automatic selection of a set of realizations that spans dry to wet, any change to generation or to the WARM trace filter, and `blueearth_cst`, which does not read the score or rank.

Done when: `fit_summary` holds no score or rank, both tables are returned and documented, the Ntoum run and a run with one grid cell, one realization, precipitation only and a year that starts in October produce them without warnings, and `devtools::test()` and the re-recorded baseline gate pass.

Decisions:

- 2026-12-20 — The owner chose to replace the score and rank, over keeping the score with extra columns or adding automatic trace selection now.
- 2026-12-21 — The owner chose to add cold spells, to mark values outside the record's 95 % resampling range in place of a basics flag with a tolerance, and to drop the per-metric error columns together with the score.
- 2026-12-21 — The owner adopted the four additions from Najibi et al. (2024) listed in scope, and stated that they serve the general generator: Ntoum is a test case, so no choice may rest on its climate.

Constraint: `inst/extcode/wegen_pipeline.R` carries uncommitted owner edits; agree with the owner before changing it in S6.

## Evidence

Read in the code on 2026-12-20, `.summarize_realization_fit()` in `R/evaluate_generator.R`:

- The score is the mean of mean-absolute-error columns for monthly means, monthly standard deviations, wet-day counts, mean spell lengths and two kinds of correlation. Nothing annual or multi-year enters it.
- Each column is min-max scaled across the realizations of the run, so the score is relative to that run and changes with the number of realizations.
- Each variable adds a mean and a standard-deviation column, all with equal weight.
- No file in `blueearth_cst` mentions `fit_summary`, `overall_score` or the rank.

Measured on the Ntoum run (45 observed years, 1981 to 2025; 11 realizations of 45 years): moving the wet-day limit to 1 mm reordered ranks 2 to 4 and 8 to 9 while the generated weather stayed identical.

Literature, with how far each source was read:

- Steinschneider and Brown (2013), evaluation section read in full: 50 simulations, each as long as the 62-year record; medians and spreads are compared with observed values, the observed spectrum lies within the 95 % bounds, and no realization is ranked. Baseline runs are described as "a range of plausible climates that could occur even without climate change".
- Stedinger and Taylor (1982), abstracts: verification covers the statistics a model reproduces by design, and reproducing statistics not used in fitting adds credibility; a 50-year record leaves considerable parameter uncertainty.
- Katz and Parlange (1998), abstract: simple daily precipitation models underestimate the variance of monthly and seasonal totals.
- Whateley, Steinschneider and Brown (2016), abstract: a subset of realizations is selected to cover a wide range of risk, from climate statistics or from a storage calculation. The criteria were not read.
- Najibi et al. (2024), Part I, full text: one 1,000-year baseline simulation is validated against observed statistics whose uncertainty comes from bootstrapping the record; the observed worst droughts fall within the distribution of traces as long as the record; observed temperature is detrended first. Its statistics are compared with the package's in the [assessment](najibi-2024-statistics.md).
- Not found: any study that ranks single realizations by closeness to observations, or a standard per-realization variability score. The two-table design is this task's proposal.

Reasoning, not from a source: for a statistic the generator is not selected on, about half of the same-length realizations should lie above the observed value, and with 11 realizations the observed value falls outside their range about one time in six by chance. A single row with all realizations on one side is therefore weak evidence.

Prototype on the Ntoum run, 2026-12-21 ([tables](prototype-tables.md)). Its monthly means, annual means, wet-day counts and mean spell lengths match the values saved by the package:

- **Selection.** The 11 realizations follow annual traces that `filter_warm_pool()` selected from 50,000 on the mean, standard deviation, tail mass and spectrum of annual precipitation. Those traces differ from the record by -0.7 to +0.5 % in the mean and -2.6 to 0 % in the standard deviation. The delivered daily series differ more, by -0.9 to +1.8 % and -11 to +11 %; their annual precipitation correlates 0.70 to 0.86 with the trace.
- **Multi-year droughts are not biased.** 5 of 11 realizations have a drier 3-year mean than the record and 8 of 11 a drier 5-year mean. The deepest simulated 5-year drought is 3.7 % below the record's.
- **Spells are slightly short.** All 11 realizations have shorter mean dry spells (median 2.97 against 3.16 days) and mean wet spells (13.5 against 14.1 days), and 9 of 11 a shorter longest dry spell (median 38.7 against 46.8 days).
- **Temperature variability is a trend effect.** The standard deviation of annual temperature is 0.44 °C observed against 0.17 to 0.25 simulated, but 0.20 °C once the linear trend is removed from the record, against a simulated median of 0.21. The generator reproduces the variability and not the trend.
- **Spread.** For the annual mean and standard deviation of precipitation, mean temperature and wet days per year, the range of the realizations covers 40 to 58 % of the 95 % range obtained by resampling the record's years. With 11 realizations this is an indication, not a test.
- **The old rank says nothing about these properties.** Rank 1 has the second-largest difference in standard deviation (+10.8 %), and the realization with the driest single year (-8.5 %) is rank 4.

Implementation on feat/t014, checked on 2026-12-21:

- The package tables for the Ntoum run equal the prototype's, and the statistics behind the figures are identical to those before the change.
- `devtools::test()` with the baseline gate: 356 tests, none failed or skipped, serial and parallel. `tools/lint.R`: no lints. `check_only(build_vignettes = TRUE)`: 0 errors, 0 warnings, 3 notes that predate the change.
- The Ntoum pipeline runs without warnings and its generated weather is identical to the earlier run.
- On the twelve bundled climates, with realizations made by drawing observed years with replacement, the evaluation gives no warning and 3 to 8 % of the values lie outside the 95 % sampling range of the record. The standard deviations of annual temperature are left out of that count, because such realizations keep the record's trend as year-to-year variance.

## References

- [Prototype tables](prototype-tables.md) — the ensemble check, the realization profile and the spread against the record's sampling range, for the Ntoum run
- [Statistics in Najibi et al. (2024)](najibi-2024-statistics.md) — which of the paper's precipitation and temperature statistics the package has, Ntoum values for the missing ones, and a proposal for each
- [Prototype script](prototype.R) — computes the tables from the saved run; its input, a saved Ntoum run, is scratch and not kept
- `R/evaluate_generator.R` — `.summarize_realization_fit()` and `.print_fit_summary_table()`, the code to replace
- `tests/testthat/helper-baseline.R` — the baseline fingerprint hashes `fit_summary`
- `vignettes/getting_started.qmd` — the section that explains the score and rank
- `inst/extcode/wegen_pipeline.R` — writes `fit_summary.csv`
- [Steinschneider and Brown (2013), Water Resources Research](https://doi.org/10.1002/wrcr.20528)
- [Stedinger and Taylor (1982), part 1](https://doi.org/10.1029/WR018i004p00909) and [part 2](https://doi.org/10.1029/WR018i004p00919)
- [Katz and Parlange (1998), Journal of Climate](https://doi.org/10.1175/1520-0442(1998)011%3C0591:OPISMO%3E2.0.CO;2)
- [Najibi et al. (2024), Climate Services, Part I](https://doi.org/10.1016/j.cliser.2024.100489)
- [Whateley, Steinschneider and Brown (2016), Journal of Water Resources Planning and Management](https://doi.org/10.1061/(ASCE)WR.1943-5452.0000631)

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-21T12:34:14.343791+00:00",
    "action": "close",
    "result": "Score and rank replaced by an ensemble check and a per-realization difference table, landed on main as 3022254 with the pipeline script change c6ca88d. Tests, baseline gate and release check passed; evidence is in the note.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
