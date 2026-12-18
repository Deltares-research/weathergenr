---
title: Internal helpers use three competing naming conventions
type: todo-item
sequence: 3
former_id: t2608151255c
status: active
effort: 1
area: code
waiting_on: owner
waiting_for: review the naming rule in AGENTS.md
origin: review-2026-08-15
branch: t003
queue:
created: 2026-08-15
updated: 2026-12-16
---

> [!note] Overview
> **Problem** — Package-level helpers mix dot-prefixed names such as `.date_parts()` with bare names such as `fit_monthly_distributions()` and `find_local_maxima()`.
> **Outcome** — Document one naming convention for new package-level helpers in the Conventions section of `AGENTS.md`.
> **Size and unknowns** — Small. The two exports named in the original review, `criteria_string_compact()` and `get_result_index()`, are now unexported. Any migration of legacy names is separate work.

## Progress

- [x] Check current helper names and exports against the original review.
- [x] Choose `.snake_case` for new unexported package-level helpers.
- [ ] Review the `AGENTS.md` convention and land T003.

Next: Review the naming rule on `t003` before landing.

## Work location

Implementation runs in the primary checkout on `t003`. Board updates are recorded on `master`.

## Refs

- `dev/drafts/package-review-2026-08-15.md` § A5.
- Related open item `t2608151254k` (trim the export surface) — settling the
  convention would make the export list self-evident.
