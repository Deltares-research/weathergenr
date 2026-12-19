---
title: Journal figures for the perturbed climate
type: todo-item
sequence: 4
former_id: t2611161814
status: closed
branch: chore/t004
area: figures
queue:
doc: dev/tasks/_completed/t004/brief.md
created: 2026-11-16
updated: 2026-12-19
outcome: shipped
closed_at: '2026-12-19T10:15:02.367130+00:00'
result: 'Landed in merge c7643dc: dev/scripts/perturbation-figures.R reproduces the
  accepted pooled figure set on main (plotted CSVs identical); figure 4b dropped with
  the removed enforce_target_mean switch; findings.md marked as describing the former
  correction.'
last_event: 1
---

> [!note] Overview
> **Problem** — The three perturbation-preview figures compare targets with outcomes for one cell of one realization, so they verify the code but do not show what the perturbed climate looks like, and none is usable in a journal article.
>
> **Outcome** — One dev script renders six ensemble-based figures of perturbed temperature and precipitation as PNG and PDF, and a short findings file says how much year-to-year precipitation variability the perturbation removes.
>
> **Size and unknowns** — Medium: one script, six figures, no package behaviour change. Unknown: whether forcing each month-year to the target mean flattens annual precipitation variability enough to need a separate fix.

## Progress

- [x] Measure the interannual-variability loss under `enforce_target_mean` and record it in `findings.md` —
  median CV ratio 0.012 (range 0.001–0.028) with enforcement on, 1.000 with it off; defect confirmed
- [x] Build `dev/scripts/perturbation-figures.R` with full and smoke configurations and a cached ensemble —
  `smoke` argument, `cache/` keyed on config and `SUMMARY_VERSION`, `run-info.txt` provenance
- [x] Render figures 1–3: mechanics, seasonal cycle, daily distribution — PNG, PDF and CSV in
  `output/perturbation-figures/`
- [x] Render figures 4–6: transient trajectories, preserved structure, response surfaces — plus
  `fig4b-transient-enforce-off`, written because phase 0 confirmed the loss
- [x] Inspect every PNG at final size, run the numeric sanity checks and lint — all seven PNGs inspected;
  checks in `findings.md` (fig 3 M1/M3 and fig 6 Rx1day fail, traced to enforcement); no lints
- [x] Document the script in `dev/README.md` and write `captions.md` — usage paragraph added; captions
  generated with the figures
- [x] Owner accepts the journal figures for the pooled enforcement implementation — accepted 2026-12-19 with the decision to land the figures only
- [x] Commit the pooled figure script and its usage note on `main` — landed in merge `c7643dc` (`483ecdb`, `75da7b9`)

## Work location

Current: primary checkout, `main`. Implementation: session-1, `chore/t004`, landed in merge `c7643dc`. The former branch `feat/optional-temperature-extrema` is not merged; its other features are tracked in t013.

## Landing scope

Decided by the owner on 2026-12-19: land the figures only.

**Outcome.** On `main`, `Rscript dev/scripts/perturbation-figures.R` (and `... smoke`) run from the repository root renders the six journal figures, plus figure 4b if it still has a meaning, against the current package, so the accepted pooled figure set is reproducible from the repository.

**Starting points.** The script that produced the accepted set is the scratch `perturbation-figures-pooled.R` in the task's scratch folder, driven by `run-pooled-figures.R`, which reran three scenarios and reused cached summaries from `output/perturbation-figures/cache/`. The older committed version is `dev/scripts/perturbation-figures.R` at `e4ae00d` on the former branch, with its `dev/README.md` paragraph. The accepted outputs are in `output/perturbation-figures-pooled/` (ignored). `brief.md` is the original figure specification.

**Work.** Produce one self-contained script at `dev/scripts/perturbation-figures.R` that needs no scratch file and no archived cache from another run. `main` removed the `enforce_target_mean` switch, so drop or reword every code path, check and caption that depends on it; say in the return what replaced figure 4b's comparison, if anything. Fix the stale task ID in the header. Add the usage paragraph to `dev/README.md`. Promote `findings.md` content only if it is still true for pooled enforcement; otherwise mark it as describing the former per-year correction.

**Restrictions.** No change under `R/`, `man/`, `tests/`, `vignettes/` or `NAMESPACE`: this is a dev script, not package behaviour. Do not merge, rebase or cherry-pick whole commits from `feat/optional-temperature-extrema`, and do not delete that branch. If the script cannot run without a package function that exists only on that branch, stop and report which one. Nothing under `output/` is committed.

**Acceptance and checks.** The smoke configuration runs end to end from a clean cache and writes every figure as PNG, PDF and CSV with `captions.md` and `checks.md`. For the full configuration, reuse the cached ensemble where the cache key allows and compare at least the three rerun scenarios' plotted CSV values with `output/perturbation-figures-pooled/`; report any difference with its size. A full rerun from scratch is not required; say what was and was not rerun. Lint the script directly (`tools/lint.R --changed` sees only uncommitted files). `devtools::test()` and the baseline gate are not required, because no package file changes.

**Landing.** Approved in advance for this scope: land with `task-land --verify`, close t004 on the board, no push. If the restrictions cannot be kept, leave the branch unlanded and return.

## Scope and acceptance

The original figure assignment covered one development script, six figures, and a variance diagnostic. On 2026-12-08, the owner authorized pooled mean enforcement in the package and removal of the `enforce_target_mean` switch. The saved figures and tables document the former implementation.

Done when: the script renders all six figures in PNG and PDF from the repository root, the sanity checks
in the brief are reported, and the owner has accepted the figures.

## Evidence

The saved full-run files contain seven PNG, PDF and CSV sets, including the enforcement comparison in figure 4b. The run log identifies a working tree based on `966a5e4`. In figure 4b, the median width over years of the 5th–95th percentile annual precipitation band is 74 mm/year with enforcement on and 677 mm/year with it off in S1. In S2, the corresponding widths are 100 and 927 mm/year. Figure 6(b) shows a 14.86% decrease in Rx1day at the zero-warming, factor-1 node with enforcement on.

With pooled enforcement, the first saved Ntoum realization reached ×1.15 for the wet-day mean in every fitted calendar month and all six cells under both step and transient perturbations. The S2 step maintained an annual precipitation CV ratio of 1 in every cell, and the neutral scenario reproduced the input precipitation exactly.

The focused perturbation tests, full package suite, changed-file lint, before-and-after numerical baselines, and both updated vignette renders passed. `check_only(document = FALSE)` finished with zero errors, zero warnings, and the two existing source-package notes.

The pooled rerun uses the original 20 realizations, 30 years and six Ntoum cells. Fourteen precipitation scenarios were rerun, with the original temperature-only and PET summaries reused after a joint-call equivalence check. All tested pooled wet-day mean targets matched. The S2 median annual precipitation CV ratio was 1.000 under pooled correction and 0.012 under the former per-year correction. The neutral scenario yielded zero change in annual precipitation, Rx1day, PET and aridity. Seven refreshed figure sets and their validation data are in `output/perturbation-figures-pooled/`. The review page retains the former run as an archive.

The variance and tail fixes were evaluated by rerunning the S1 and S2 ramps and M3 on the same ensemble. The S2 fitted variance factor reached ×1.69 at the last year, and all seven validation scenarios met their pooled wet-day mean and warming targets. With the continuous tail adjustment, the M3 paired quantile ratios at cell 1 were ×1.196 at the 99th percentile and ×1.287 at the 99.9th percentile. The refreshed review page passed the local browser check. The focused tests, package suite, before-and-after numerical baseline, lint and vignette renders passed. R CMD check reported two existing notes.

Figure 4 in the review page opens on paired S0, S1 and S2 trajectories by realization, with the original across-realization percentile view available from the view selector. The 1,800 member-year-scenario records reproduce the existing figure quantiles. The member, scenario and view controls passed desktop and mobile browser checks.

The static Figure 4 uses realizations 1, 10 and 20 by ensemble index. It has one row per realization, one column per variable, a shared scale within each column and one scenario legend. The browser serves the 180 × 153 mm vector PDF, 300 dpi PNG and plotted data from the same Figure 4 view.

The perturbation step now returns paired seasonal-cycle and annual-series figures with `return_plots = TRUE`. The two Ntoum examples use realization 1 and the S2 ramp. Both figures use the CST time-series palette and solid line weights, and the annual plot values match the saved scenario summaries. The viewer serves PNG, PDF and CSV for both examples. The Before / After tab uses their plotted data for matched scales, an overlay and month-by-month or year-by-year readouts.

The plot design review uses the `ui-mockups` artifact-comparison starter. It pairs the earlier journal styling with the current CST proposal on identical Ntoum data at 180 × 86 mm. The review page and source images are in the task scratch directory.

The design review also compares the single-realization plots with overlays of realizations 1, 10 and 20 on matched axes. Gray and terracotta distinguish the baseline and S2 ramp. Circle, triangle and square markers identify the realizations on both traces.

The latest design has separate rows for realizations 1, 10 and 20 and overlays S0, S1 and S2 in every panel. It uses shared scales down the precipitation and temperature columns and one scenario legend inside the upper-left panel. The design review lists only the seasonal and annual figures, with PNG, PDF and CSV exports.

`run_climate_perturbations()` now saves the seasonal cycle and annual series to the run's `plots/` directory by default. The Ntoum run perturbed all 20 members under both scenarios, produced both PNGs, and reproduced the saved annual precipitation and temperature values for the three displayed realizations.

On 2026-12-10 the owner replaced the three-row layout with one row of two panels. For the baseline and each scenario, a line shows the median realization and a band shows the minimum to maximum across all realizations. On the regenerated Ntoum ensemble the line is realization 9, with an interannual precipitation standard deviation of 0.74 mm/day against 0.73 observed. The package figures match the reviewed values.

On 2026-12-10 the owner also approved the trace styling: a heavy near-black baseline drawn above the scenarios, and an eight-color scenario palette whose pairs stay distinct from each other and from the baseline under simulated color vision deficiency.

On 2026-12-10 the owner approved a third default figure, the return levels of the wettest and hottest day of the year for the basin average. A GEV distribution is fitted to each realization after removing the scenario trend. On the Ntoum ensemble the median 10- and 20-year precipitation levels are 84.6 and 106.3 mm, against 94.8 and 119.9 mm fitted to the 21 observed years, and lie within the 90% bootstrap interval of the observed fit. The cap that resampling puts on daily extremes is tracked in t006.

The landed script (`483ecdb`) differs from the accepted pooled version in four ways. It drops figure 4b, the former per-year correction and every `enforce_target_mean` path, because `main` can no longer produce them. It drops the ignored `annual_knn_n`. It keys scenario caches on the md5 of the two perturbation source files. It writes to `output/perturbation-journal-figures/`, so the archived former run and the accepted pooled set stay untouched. Nothing replaces figure 4b; `checks.md` reports the S2 step CV ratio instead.

Verification on 2026-12-19 against `main` at `b389a85` plus the script:

- Smoke, from a clean cache: exit 0 in 4 min. It wrote the six figures as PNG, PDF and CSV, plus `captions.md`, `checks.md` and `run-info.txt`. A cached rerun took 47 s and recomputed no scenario.
- Full configuration, all 32 scenarios rerun on the archived 20-realization ensemble: exit 0 in 20 min. The archived ensemble was generated before `b502f68`, and it matched every generator setting except the dropped `annual_knn_n`.
  - The plotted values match `output/perturbation-figures-pooled/` exactly: 0 difference over all six figure CSVs and the phase-0 and wet-day tables, 19,656 values. As a control, the former per-year run differs by up to 62 mm/day in figure 3.
  - Five PNGs are byte-identical. In `fig4-transient.png` only the legend order changed.
- Checks (full run):
  - realized M1 pairs exactly ×1.15;
  - warming deltas exact;
  - figure 3 M1 ratio 1.128–1.145 below exceedance 0.05 and 1.150 at 0.001;
  - M3 ratio 1.162, 1.196 and 1.287 at exceedance 0.02, 0.01 and 0.001;
  - neutral grid node 0% in all four panels, Rx1day included;
  - annual precipitation exact at every factor;
  - split against joint call 0 mm;
  - S2 step CV ratio 1.000.
- `lintr::lint` on the script: 0 lints.

## References

- [Implementation brief](brief.md) — the original figure specification: experiment design, per-figure specification, constraints and checks.
- [Findings](findings.md) — the variance diagnostic of the former per-year correction, retained as the record behind the pooled correction.
- `dev/scripts/perturbation-figures.R` — the landed figure script; usage in `dev/README.md` § Perturbation journal figures.
- `output/perturbation-preview/review.html` — the earlier figures this task replaces as article material.

## Closure history
<!-- todoboard:closure-history -->
```json
[
  {
    "event": 1,
    "at": "2026-12-19T10:15:02.367130+00:00",
    "action": "close",
    "result": "Landed in merge c7643dc: dev/scripts/perturbation-figures.R reproduces the accepted pooled figure set on main (plotted CSVs identical); figure 4b dropped with the removed enforce_target_mean switch; findings.md marked as describing the former correction.",
    "outcome": "shipped",
    "prior_state": "active"
  }
]
```
