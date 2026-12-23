---
title: warm_filtering.R is a god module
type: todo-item
sequence: 1
former_id: t2608151255
status: closed
effort: 1
area: code
origin: review-2026-08-15
queue:
created: 2026-08-15
updated: 2026-12-23
outcome: shipped
closed_at: '2026-12-23T00:26:41.937962+00:00'
result: 'Both files are split, each with the change that needed it: evaluate_generator.R
  into four files, warm_filtering.R into the selection and the scores of the candidate
  series (warm_filter_metrics.R).'
last_event: 1
---

> [!note] Overview
> **Problem** — warm_filtering.R has 1,881 lines, so a large change to it is hard to review. The *_plots.R split is not enough at this size.
>
> **Outcome** — The next change to warm_filtering.R that needs more than a small, local edit also splits it. Until then it stays as it is, without a speculative refactor.
>
> **Effort** — Low. Nothing for now; the split itself would be larger and belongs with the change that triggers it.
>
> **Risk** — Medium. A split could change results in core modules without adding a feature.

## Progress

- [x] Split evaluate_generator.R, as part of the change that made the evaluation faster — done 2026-12-23: evaluate_data.R, evaluate_statistics.R and evaluate_correlations.R
- [x] Split warm_filtering.R, as part of the change that made the filter faster — done 2026-12-23: warm_filter_metrics.R

## Refs

- `dev/drafts/package-review-2026-08-15.md` § A2.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-23T00:26:41.937962+00:00",
    "action": "close",
    "result": "Both files are split, each with the change that needed it: evaluate_generator.R into four files, warm_filtering.R into the selection and the scores of the candidate series (warm_filter_metrics.R).",
    "outcome": "shipped",
    "prior_state": "backlog"
  }
]
```
