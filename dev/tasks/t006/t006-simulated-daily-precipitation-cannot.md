---
title: Simulated daily precipitation cannot exceed the observed record
type: todo-item
sequence: 6
status: backlog
area: code
waiting_on: agent
waiting_for: compare methods and propose a design
origin: Return-level figure review, 2026-12-10
queue:
created: 2026-12-10
updated: 2026-12-20
---

> [!note] Overview
> **Problem** — The generator reuses observed days, so no simulated day can be wetter than the wettest day on record. In the Ntoum ensemble, the basin average peaks at the observed 164.9 mm in 20 realizations of 30 years.
>
> **Outcome** — An opt-in setting lets simulated heavy precipitation go beyond the observed record while keeping each grid cell's distribution and the rainfall pattern between cells. Default output stays unchanged.
>
> **Effort** — High. A new generator step with its own validation; choose the design and prototype first.
>
> **Risk** — Medium. The default output stays unchanged, but a poor tail fit would give misleading extremes. Unknown: whether about 21 years of record per cell can support a stable tail fit.

## Progress

- [ ] S1 Review the method in Najibi et al. (2024) and simpler alternatives, and choose a design
- [ ] S2 Prototype on the Ntoum ensemble and measure the effect on annual maxima, monthly totals and spatial correlation
- [ ] S3 Decide with the owner whether it belongs in the generator and what the default is
- [ ] S4 Implement as an opt-in setting with tests, and confirm the numeric baseline is unchanged when it is off
- [ ] S5 Document the setting, its assumptions and the minimum record length

## Scope and acceptance

In scope: daily precipitation generated without climate perturbation. Out of scope: the tail options of `apply_climate_perturbations()`, which rescale resampled days, and temperature extremes.

Done when: with the setting on, simulated annual maxima exceed the observed record at plausible rates, monthly and annual totals and between-cell correlation stay within the current evaluation tolerances, and the recorded numeric baseline is unchanged with the setting off.

## Evidence

In the last 10 years of the 20 Ntoum realizations, the 200 baseline annual maxima contain 54 distinct values. The two wettest observed days, 164.9 and 106.7 mm, appear 6 and 8 times. No observed day lies between them, so an empirical return-level curve rises in steps.

Steinschneider and Brown (2013) report a moderate negative bias in simulated extremes and link it to resampling.

Method in Najibi et al. (2024), Sections 3.2.1 and A.3:

- Fit each grid cell with a gamma distribution by month for ordinary wet days and a generalized Pareto distribution above the 99th percentile of nonzero days.
- Convert each resampled heavy value to its non-exceedance probability.
- Add random noise to those probabilities, correlated between cells by the observed rank correlation, and convert back to precipitation.
- Their 1000-year run reached 517 mm at one location against 430 mm observed.

## Questions for the design

- The 99th percentile of about 21 years leaves few days per cell. Compare a lower threshold, a tail shape shared across cells, and a longer observed record.
- Check how much the noise changes monthly and annual totals, since the annual series comes from the wavelet model.
- Decide where the step runs relative to resampling and perturbation, and how its seed reaches the parallel workers.

## Refs

- Najibi et al. (2024), Part I, Climate Services 34, 100489: https://par.nsf.gov/servlets/purl/10535410
- Steinschneider and Brown (2013): https://doi.org/10.1002/wrcr.20528
- Perturbed-climate figures: t004
