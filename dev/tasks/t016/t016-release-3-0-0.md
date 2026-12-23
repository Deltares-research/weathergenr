---
title: Release weathergenr 3.0.0
type: todo-item
sequence: 16
status: backlog
area: code
waiting_on: owner
waiting_for: name the other features and say when to release
queue:
created: 2026-12-21
updated: 2026-12-23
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
- [ ] S4 Install the build and run blueearth_cst against it, without changing its pin
- [ ] S5 Follow dev/workflows/release-and-publish.md up to the tag: bump, gates, articles and site
- [ ] S6 Owner approves the push, the tag and the GitHub release
- [x] S7 Publish the weathergenr-climates-v1 release with the 15 x 15 files — published 2026-12-21
- [ ] S8 Hand the new pin and the upgrade guide to blueearth_cst

## Decision

2026-12-21, owner: the next release is 3.0.0. It is not released yet, because a few other features may join it. Do not bump the version, tag or publish until the owner says the scope is complete.

2026-12-22, owner: 3.0.0 includes t018 (annual model on 3 principal components, daily step of commit `b502f68`). Consolidate these revisions first; the scope stays open, because more features may follow.

2026-12-23, owner: rainfall above the observed record (t006) and better wet and dry spells (the open part of t018) move to a later release. 3.0.0 ships without them.

## Why 3.0.0

The policy in `.git-workflow.yml` counts an incompatible change as major. These changes since v2.2.2 are incompatible:

- `fit_summary` loses `rank`, `overall_score` and the `mae_*` columns.
- Generated weather differs for the same seed and settings, because the daily resampling step changed.
- `generate_weather()` defaults to `wet_q = 0.2` instead of 0.3.
- The evaluation counts a day as wet above 1 mm instead of above a monthly quantile.
- Returned figures have a new structure, so code that edits their layers can fail.

`annual_knn_n` is only deprecated: it still works, with a warning. `blueearth_cst` sets it in `config/defaults/weathergenr_config.yml`, so its runs will show that warning.

## For the upgrade guide

`run_weather_generator()` now also saves `ensemble_check.csv`, `fit_summary.csv` and `warm_annual_components.png`. `blueearth_cst` lists expected output files in `tests/test_project_tree_inventory.py`, which may need these names.

## Not planned so far

t006 (rainfall above the observed record) and the open part of t018 (longer spells) are for a later release. t013 (the unmerged temperature-extrema branch) needs an owner decision, not a place in this release.
