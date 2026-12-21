---
title: Test climates at larger spatial extents
type: todo-item
sequence: 15
status: closed
area: data
queue:
branch: main
created: 2026-12-21
updated: 2026-12-21
outcome: shipped
closed_at: '2026-12-21T14:03:47.122418+00:00'
result: Eight sample climates for 1981-2025 ship at 2 x 2 cells, and 15 x 15 versions
  are an optional download, release weathergenr-climates-v1. The pipeline script selects
  location, period and number of cells. Checks are in the note.
last_event: 1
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


- [x] S1 Extend tools/build_climate_data.R and download the eight 15 x 15 blocks
- [x] S2 Drop aswan, brisbane, harare and ruhr from the package and add a nearly rain-free unit test
- [x] S3 Add the block size to inst/extcode/wegen_pipeline.R
- [x] S4 Run small and large blocks and check run time, memory and sea cells
- [x] S5 Update the tests, README and NEWS, then run the checks

## Work location

Current: main. Landed on 2026-12-21 from feat/t015 in session-1, which is parked. The pipeline script change is f4950aa; its area setting is `grid_points`, the number of cells.

## Evidence

- All eight files hold 16,436 days for 225 cells without missing values, and each 2 x 2 file equals the centre of its 15 x 15 file.
- Pipeline runs: Phoenix 2 x 2 took 1.7 min and 0.6 GB, Phoenix 15 x 15 1.9 min and 3.4 GB, Bergen 8 x 8 3.1 min and 1.7 GB (other checks ran at the same time). A Seville run at 4 x 4 over 1991-2020 worked from another folder.
- Lint clean. `check_only(build_vignettes = TRUE)`: 0 errors, 0 warnings, 3 earlier notes.
- Published on 2026-12-21 as the [weathergenr-climates-v1 release](https://github.com/Deltares-research/weathergenr/releases/tag/weathergenr-climates-v1). All eight checksums match the local files, and the pipeline script downloaded Winnipeg from it.

## References

- [Text for the weathergenr-climates-v1 release](weathergenr-climates-v1-release-notes.md)

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-21T14:03:47.122418+00:00",
    "action": "close",
    "result": "Eight sample climates for 1981-2025 ship at 2 x 2 cells, and 15 x 15 versions are an optional download, release weathergenr-climates-v1. The pipeline script selects location, period and number of cells. Checks are in the note.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
