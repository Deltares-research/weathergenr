---
title: Internal helpers use three competing naming conventions
type: todo-item
sequence: 3
former_id: t2608151255c
status: closed
effort: 1
area: code
origin: review-2026-08-15
branch: t003
queue:
created: 2026-08-15
updated: 2026-12-19
outcome: shipped
closed_at: '2026-12-19T09:41:46.898661+00:00'
result: 'Naming rule for new unexported helpers (leading dot, snake_case; generic.class
  for S3) added to AGENTS.md Conventions on main in be8e259. Legacy names are not
  migrated. Branch t003 kept: its other commits are unmerged.'
last_event: 1
---

> [!note] Overview
> **Problem** — Package-level helpers mix dot-prefixed names such as `.date_parts()` with bare names such as `fit_monthly_distributions()` and `find_local_maxima()`.
> **Outcome** — Document one naming convention for new package-level helpers in the Conventions section of `AGENTS.md`.
> **Size and unknowns** — Small. The two exports named in the original review, `criteria_string_compact()` and `get_result_index()`, are now unexported. Any migration of legacy names is separate work.

## Progress

- [x] Check current helper names and exports against the original review.
- [x] Choose `.snake_case` for new unexported package-level helpers.
- [x] Review the `AGENTS.md` convention and land T003.

## Work location

Trunk `main`. The naming rule landed 2026-12-19 as commit `be8e259`, reapplied from `ae0679c` on the former branch `t003`. That branch's three other commits are unrelated to this task and were not merged.

## Refs

- `dev/drafts/package-review-2026-08-15.md` § A5.
- Related open item `t2608151254k` (trim the export surface) — settling the
  convention would make the export list self-evident.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-19T09:41:46.898661+00:00",
    "action": "close",
    "result": "Naming rule for new unexported helpers (leading dot, snake_case; generic.class for S3) added to AGENTS.md Conventions on main in be8e259. Legacy names are not migrated. Branch t003 kept: its other commits are unmerged.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
