---
title: Test climates at larger spatial extents
type: todo-item
sequence: 15
status: active
area: data
waiting_on: agent
waiting_for: build the larger climate files
queue:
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

Next: Extend the builder and start the download.

- [ ] S1 Extend tools/build_climate_data.R and download the eight 15 x 15 blocks
- [ ] S2 Drop aswan, brisbane, harare and ruhr from the package and add a nearly rain-free unit test
- [ ] S3 Add the block size to inst/extcode/wegen_pipeline.R
- [ ] S4 Run small and large blocks and check run time, memory and sea cells
- [ ] S5 Update the tests, README and NEWS, then run the checks
