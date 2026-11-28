---
title: set.seed() discipline is held by convention, not construction
type: todo-item
sequence: 2
former_id: t2608151255a
status: closed
effort: 1
area: code
origin: review-2026-08-15
branch: master
queue:
created: 2026-08-15
updated: 2026-11-28
outcome: shipped
closed_at: '2026-11-28T21:08:55.446112+00:00'
result: Pinned explicit package seeding to Mersenne-Twister and added lint enforcement.
  Verified exact WARM agreement on two PSOCK workers, unchanged opt-in numerical baselines,
  and 1,451 passing package assertions. Landed in 5480ba1.
last_event: 1
---

> [!note] Overview
> **What changes** — .set_seed_fixed_kind() is called only from resample.R; six other set.seed() sites use the bare form. None currently runs on a PSOCK worker -- .compute_gws_batch()'s parLapplyLB body is fully deterministic -- so this is not a live bug.
> **Why it matters** — AGENTS.md marks the rule IMPORTANT because a bare set.seed() under clusterSetRNGStream makes one seed mean two streams. Nothing enforces it today.
> **What it takes** — Pick it up when a function with a bare `set.seed()` gets called from a worker, most likely when `simulate_warm()` gains `parallel = TRUE`.

## Progress

- [x] Trace the seeded PSOCK paths. Existing workers already used fixed-kind seeding, so the implementation enforces the rule proactively.
- [x] Route package seed calls through `.set_seed_fixed_kind()` and reject direct `set.seed()` calls in package lint.
- [x] Verify both WARM paths on two PSOCK workers, run the opt-in numerical baseline before and after, and run the full package test suite.

## Work location

Implemented on `improvements` at `545a2cd`. Landed on `master` at `5480ba1` through merge `5550dbd`.

## Refs

- `dev/drafts/package-review-2026-08-15.md` § B1, § B2 — the six bare sites and
  the four competing save/restore idioms.
- Bare sites: `R/generator.R:258`, `R/wavelet_warm.R:215` and `:400`,
  `R/warm_filtering.R:203`, `R/wavelet_cwt.R:586`,
  `R/evaluate_generator.R:164`, `R/climate_perturbations.R:193`.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-11-28T21:08:55.446112+00:00",
    "action": "close",
    "result": "Pinned explicit package seeding to Mersenne-Twister and added lint enforcement. Verified exact WARM agreement on two PSOCK workers, unchanged opt-in numerical baselines, and 1,451 passing package assertions. Landed in 5480ba1.",
    "outcome": "shipped",
    "prior_state": "backlog"
  }
]
```
