---
title: Replace the realization rank with an ensemble check and trace profiles
type: todo-item
sequence: 14
status: backlog
area: science
waiting_on: agent
waiting_for: prototype both tables on the Ntoum run
queue:
created: 2026-12-20
updated: 2026-12-20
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

Next: Write a prototype script that reads the saved Ntoum run and prints both tables.
Stop when: The owner has seen both tables with real Ntoum numbers.

- [ ] S1 Prototype both tables as a script on the existing Ntoum run, with no package change
- [ ] S2 Owner settles the statistics list, the basics tolerance, and whether the per-metric error columns stay
- [ ] S3 Build the ensemble check in `R/evaluate_generator.R`, with the record-length rule from Scope
- [ ] S4 Build the realization profile with its basics flag, and remove `overall_score`, `rank` and the printed ranking
- [ ] S5 Update the tests, redefine the baseline fingerprint that hashes `fit_summary`, and re-record it after review
- [ ] S6 Update the help pages, the tutorial's fit section, the pipeline's `fit_summary.csv` output and `NEWS.md`

## Scope and acceptance

In scope, as proposed and open to change in S2:

- **Ensemble check.** One row per statistic: the observed value, the median and range across realizations, and how many realizations are more extreme than observed. Statistics: the monthly means and standard deviations, wet-day counts, mean spell lengths and correlations the score uses today; the mean, standard deviation and lag-1 correlation of annual precipitation; and the length-dependent ones, which are the driest and wettest 1-, 3- and 5-year means and the longest dry and wet spells.
- **Realization profile.** One row per realization: its driest and wettest 1-, 3- and 5-year means and its annual standard deviation as a percentage difference from the record, its longest dry and wet spells as a difference in days, and a basics flag that names any basic statistic outside tolerance. Rows are not ranked.
- **Record length.** Length-dependent statistics are compared only when a realization is as long as the observed record.

Out of scope: automatic selection of a set of realizations that spans dry to wet, any change to generation or to the WARM trace filter, and `blueearth_cst`, which does not read the score or rank.

Done when: `fit_summary` holds no score or rank, both tables are returned and documented, the Ntoum run produces them without warnings, and `devtools::test()` and the re-recorded baseline gate pass.

Decisions:

- 2026-12-20 — The owner chose to replace the score and rank, over keeping the score with extra columns or adding automatic trace selection now.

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
- Not found: any study that ranks single realizations by closeness to observations, or a standard per-realization variability score. The two-table design is this task's proposal.

Reasoning, not from a source: if the generator is right, about half of the same-length realizations should have a worse drought than the record; with 11 realizations the observed value falls outside their range about one time in six by chance.

## References

- `R/evaluate_generator.R` — `.summarize_realization_fit()` and `.print_fit_summary_table()`, the code to replace
- `tests/testthat/helper-baseline.R` — the baseline fingerprint hashes `fit_summary`
- `vignettes/getting_started.qmd` — the section that explains the score and rank
- `inst/extcode/wegen_pipeline.R` — writes `fit_summary.csv`
- [Steinschneider and Brown (2013), Water Resources Research](https://doi.org/10.1002/wrcr.20528)
- [Stedinger and Taylor (1982), part 1](https://doi.org/10.1029/WR018i004p00909) and [part 2](https://doi.org/10.1029/WR018i004p00919)
- [Katz and Parlange (1998), Journal of Climate](https://doi.org/10.1175/1520-0442(1998)011%3C0591:OPISMO%3E2.0.CO;2)
- [Whateley, Steinschneider and Brown (2016), Journal of Water Resources Planning and Management](https://doi.org/10.1061/(ASCE)WR.1943-5452.0000631)
