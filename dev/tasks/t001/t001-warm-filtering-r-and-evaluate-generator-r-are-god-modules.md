---
title: warm_filtering.R and evaluate_generator.R are god modules
type: todo-item
sequence: 1
former_id: t2608151255
status: backlog
effort: 1
area: code
waiting_on: time
waiting_for: the next large change to either file
origin: review-2026-08-15
queue:
created: 2026-08-15
updated: 2026-12-20
---

> [!note] Overview
> **Problem** — warm_filtering.R and evaluate_generator.R have 1,903 and 1,836 lines, together 28 percent of the package, so a large change to either is hard to review. The *_plots.R split is not enough at this size.
>
> **Outcome** — The next change to either file that needs more than a small, local edit also splits it. Until then it stays as it is, without a speculative refactor.
>
> **Effort** — Low. Nothing for now; the split itself would be larger and belongs with the change that triggers it.
>
> **Risk** — Medium. A split could change results in core modules without adding a feature.

## Progress

- [ ] Check whether either file needs more than a small, local edit, and split it then

## Refs

- `dev/drafts/package-review-2026-08-15.md` § A2.
