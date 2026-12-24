---
title: Release weathergenr 3.0.0
type: todo-item
sequence: 16
status: backlog
area: code
waiting_on: agent
waiting_for: blueearth_cst finishes its move to 3.0.0; keep .tmp/cst until then
queue:
created: 2026-12-21
updated: 2026-12-24
---

> [!note] Overview
> **Problem** — All work since v2.2.2 is unreleased, and it changes results, defaults and returned columns.
>
> **Outcome** — weathergenr 3.0.0 is tagged and published on GitHub, and blueearth_cst has what it needs to move its pin from 2.2.2.
>
> **Effort** — Medium. Land t015, settle t009, group NEWS, refresh the articles, run the gates, publish
>
> **Risk** — Medium. Results change for the same seed, so blueearth_cst must review its outputs before it moves its pin

## Progress

- [x] S1 Land t015, the eight test climates and the larger extents
- [x] S2 Fix t009, so that verbose and variable_labels reach the evaluation
- [x] S3 Group NEWS into breaking changes, new features and fixes, and add a short upgrade guide — done 2026-12-22 for the changes so far
- [x] S4 Install the build and run blueearth_cst against it, without changing its pin — done 2026-12-23, see "Run in blueearth_cst"
- [x] S5 Follow dev/workflows/release-and-publish.md up to the tag: bump, gates, articles and site — done 2026-12-23, see "Release preparation"; the tag belongs to S6
- [x] S6 Owner approves the push, the tag and the GitHub release — published 2026-12-23: https://github.com/Deltares-research/weathergenr/releases/tag/v3.0.0
- [x] S7 Publish the weathergenr-climates-v1 release with the 15 x 15 files — published 2026-12-21
- [x] S8 Hand the new pin and the upgrade guide to blueearth_cst — handed to its main session 2026-12-24, which works on a local branch and needs the owner's approval to merge or push

## Decision

2026-12-21, owner: the next release is 3.0.0. It is not released yet, because a few other features may join it. Do not bump the version, tag or publish until the owner says the scope is complete.

2026-12-22, owner: 3.0.0 includes t018 (annual model on 3 principal components, daily step of commit `b502f68`). Consolidate these revisions first; the scope stays open, because more features may follow.

2026-12-23, owner: rainfall above the observed record (t006) and better wet and dry spells (the open part of t018) move to a later release. 3.0.0 ships without them.

2026-12-23, owner: the unmerged branch of t013 also stays out. The scope of 3.0.0 is complete.

## Why 3.0.0

The policy in `.git-workflow.yml` counts an incompatible change as major. These changes since v2.2.2 are incompatible:

- `fit_summary` loses `rank`, `overall_score` and the `mae_*` columns.
- Generated weather differs for the same seed and settings, because the daily resampling step changed.
- `generate_weather()` defaults to `wet_q = 0.2` instead of 0.3.
- The evaluation counts a day as wet above 1 mm instead of above a monthly quantile.
- Returned figures have a new structure, so code that edits their layers can fail.

`annual_knn_n` is deprecated and ignored, with a warning. `blueearth_cst` sets it in `config/defaults/weathergenr_config.yml`, but its scripts turn R warnings off, so nobody sees the warning there.

## For the upgrade guide

`run_weather_generator()` now also saves `ensemble_check.csv`, `fit_summary.csv` and `warm_annual_components.png`. See the list for `blueearth_cst` below.

## Run in blueearth_cst

Done 2026-12-23 with CST at `c1c3e4c0` and its R 4.4.3: the rapid case (2 grid cells, 2 realizations of 40 years, 10 scenario members) through model build, scenario generation and Wflow simulation. It ran once with commit `4db77ee` from a separate R library and once with the pinned 2.2.2, in separate project folders. The pin, the installed 2.2.2 and the checkout of CST did not change.

- Both runs finished without errors and with 7 warnings each in the model build and simulation steps. CST turns R warnings off, so the generation script ran again with warnings shown: the new build warns about `annual_knn_n` and, like 2.2.2, about the convergence of one ARIMA fit.
- 438 tests of CST that touch the generator passed with `4db77ee` plus the heading fix below.
- Generated weather agrees between the versions. Over 40 realizations of the 9 simulated years, the mean longest dry spell per year is 16.4 days (2.2.2: 16.6, observed 18), the driest 60 days 58.8 mm (58.4, observed 57.3) and the wettest day 52.3 mm (51.1, observed 51.6). Both versions are too wet over the driest 90 days: 137 mm (136, observed 124).
- Flood and low-flow indicators of the two runs differ: the mean annual maximum flow is 5 to 10% lower than with 2.2.2, the 10-year flood 11 to 15% lower and the 7-day minimum flow up to 82% lower. This is consistent with other random draws in only 2 realizations, given the agreement of the weather above, but flow itself was not tested with more realizations. The low flows are near zero (below 0.2 m3/s). This case is too small to judge low flows.
- The run showed one fault in this package: the panels of most figures lost their headings, because CST hides figure titles with a blank `plot.title`. Fixed in `b62689e`, and checked by drawing CST's figures again with the fix. The resampled dates stayed the same.

What CST must change when it moves its pin (the handover adds that `annual_knn_n` is also in `blueearth_cst/shared/interchange_contracts.py` and `blueearth_cst/experiment/generation_plan.py`):

1. Remove `annual_knn_n` from `config/defaults/weathergenr_config.yml`.
2. Add `ensemble_check.csv` and `fit_summary.csv` to the output files in `blueearth_cst/shared/layout_paths.py`.
3. Correct the legend of `monthly_cycle` in `style_cst_time_series()` (`blueearth_cst/weathergen/plot_style.R`): it shows the title "colour" and draws the observed line in the color of a realization.
4. Expect a new collection id and record the baseline again, because generated weather differs for the same seed.

## Release preparation

Done 2026-12-23 on local `main`, commits `5abe5b3` (version), `356c143` (articles) and `4847e57` (site). The tag `v3.0.0` points to `2a689c5`, where all GitHub checks passed.

- The numeric baseline passed without a moved value, including the parallel case.
- The release check with the articles ran on a clean export of `356c143`: 0 errors, 0 warnings, 0 notes. `4847e57` changes only `docs/` and `vignettes/_freeze/`, which the package does not ship.
- The first check gave one note, on a link in the getting started article that does not work in the installed package. Both links of this kind now point to the site.
- The numbers in the getting started article were compared with a fresh run. The range of the tail mass was still that of the figure before `6c147a2`; it is corrected. The other numbers were right.
- The articles draw their figures with the cairo device on Windows, because the default device drew thin blue lines partly black.
- 20 help pages of functions removed since 2.2.2 are gone from the site. `quick_site()` does not remove such pages.
- `quick_site()` builds the articles before it installs the package, so the new version must be installed first. Here it was installed in a separate library.

The text of the GitHub release is in `release-notes-3-0-0.md`.

## Not planned so far

t006 (rainfall above the observed record) and the open part of t018 (longer spells) are for a later release. t013 (the unmerged temperature-extrema branch) stays out of this release and still needs an owner decision.
