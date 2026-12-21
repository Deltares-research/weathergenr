---
title: Test climates at larger spatial extents
type: todo-item
sequence: 15
status: active
area: data
waiting_on: owner
waiting_for: approve the merge and the data upload
queue:
branch: feat/t015
created: 2026-12-21
updated: 2026-12-21
---

> [!note] Overview
> **Problem** — The package bundles twelve climates of 2 x 2 cells, so runs cannot show how the generator performs over larger areas.
>
> **Outcome** — Eight climates are bundled at 2 x 2 cells and stored outside the package at 15 x 15 cells. The pipeline script runs any block size between them, nested around one centre.
>
> **Effort** — Medium. Extend the data builder, download 1,800 cells, update the pipeline script, tests and docs
>
> **Risk** — Low. Unknown: how many cells of the coastal blocks are sea, and run time and memory at 225 cells

## Progress

Next: Merge feat/t015, apply the pipeline script change on main, then publish climate-data-1.

- [x] S1 Extend tools/build_climate_data.R and download the eight 15 x 15 blocks
- [x] S2 Drop aswan, brisbane, harare and ruhr from the package and add a nearly rain-free unit test
- [ ] S3 Add the block size to inst/extcode/wegen_pipeline.R
- [x] S4 Run small and large blocks and check run time, memory and sea cells
- [x] S5 Update the tests, README and NEWS, then run the checks

## Work location

Current: session-1, feat/t015, not merged. The change to `inst/extcode/wegen_pipeline.R` is a tested patch, kept off the branch because that file holds uncommitted owner edits; it is applied on main after the merge.

## Evidence

- All eight files hold 16,436 days for 225 cells without missing values, and each 2 x 2 file equals the centre of its 15 x 15 file.
- Pipeline runs: Phoenix 2 x 2 took 1.7 min and 0.6 GB, Phoenix 15 x 15 1.9 min and 3.4 GB, Bergen 8 x 8 3.1 min and 1.7 GB (other checks ran at the same time). A Seville run at 4 x 4 over 1991-2020 worked from another folder.
- Lint clean. `check_only(build_vignettes = TRUE)`: 0 errors, 0 warnings, 3 earlier notes.
- The download from GitHub is untested until the release exists.

## References

- [Text for the climate-data-1 release](climate-data-1-release-notes.md)
