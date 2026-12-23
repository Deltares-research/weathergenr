---
title: Simulated daily precipitation cannot exceed the observed record
type: todo-item
sequence: 6
status: backlog
area: code
waiting_on: agent
waiting_for: prototype the design and compare it with Najibi et al. (2024)
origin: Return-level figure review, 2026-12-10
queue:
created: 2026-12-10
updated: 2026-12-23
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

- [x] S1 Review the method in Najibi et al. (2024) and simpler alternatives, and choose a design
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

## Design

Agreed with the owner on 2026-12-23: a separate, opt-in function takes the daily precipitation of a realization and returns it with heavier extremes. The other points below are proposals for the prototype.

- **Order:** generate dates, build daily values from them, extend heavy precipitation, evaluate and save, then perturb. It runs once per realization, so all climate scenarios share the same storms. The Markov chain, the dates and the other variables do not change.
- **Method:** that of Najibi et al. (2024), with a simpler noise formula. Convert each heavy value to a normal score `z` with the fitted tail, set `z_new = rho * z + sqrt(1 - rho^2) * e`, and convert back. The noise `e` is correlated between cells as observed. Start at `rho = 0.9`. There is no accept or reject step, and no link between days.
- **Tail:** a generalized Pareto fit per cell with one shape for the grid, pulled toward 0.114 (spread 0.045, the global values of Papalexiou and Koutsoyiannis 2013). The threshold gives a fixed number of heavy days per year, for example 3, instead of a percentile.
- **Grid:** the grid of the climate data, not that of the hydrological model.
- **Compare with:** the original method, and one storm size for the whole field (Palacios-Rodriguez et al. 2020).

Open: whether each cell's distribution takes priority over the exact storm pattern, and whether users may supply a longer record for the tail fit.

### Consequences

- `resampled_dates.csv` keeps its content but then names the source day, not the exact precipitation. `prepare_evaluation_data()` looks values up by date and would miss the change.
- `blueearth_cst` takes only the dates and rebuilds the values on a larger grid than the generator uses, so it needs one call to the new function before it saves a realization, and its evaluation has to come after that call. This is a separate task there, after a release here.

### Evidence

Noise step alone, 45 years on the 15x15 grids of the eight climates, observed day order. Similar noise sizes: `rho = 0.9`, and 0.4 for the original method.

| | Expected | Original method | New formula |
|---|---|---|---|
| Cells whose 45-year maximum beats the record | 39% | 26 to 28% | 35 to 39% |
| Values in the top 1 percent of the tail, relative to the fit | 1.00 | 0.87 to 0.91 | 0.91 to 1.00 |
| Change of joint extremes between cells | 0 | -6 to 0% | -3 to +13% |
| Change of the yearly 1-day maximum of the area average | 0 | -0.5 to +0.1% | -0.1 to +2.2% |

- Noise that is independent between cells lowers joint extremes by about 15 to 30 percent at `rho = 0.9`.
- Twenty years do not determine the tail shape: the first and last 20 years give 0.45 and 0.20 in Niamey, 0.13 and -0.21 in Seville (60 wettest days, mean of 4 cells).
- The formula is established for Gaussian fields: pCN sampling in groundwater studies (arXiv 2103.13385) and random mixing of rainfall fields (Yan et al. 2021, https://doi.org/10.5194/hess-25-3819-2021). No generator was found that applies it to resampled heavy days.
- Steinschneider et al. (2019, https://par.nsf.gov/servlets/purl/10170669) warn that Gaussian noise may weaken joint extremes. In GWEX (Evin et al. 2018, https://doi.org/10.5194/hess-22-655-2018) a Student copula helped only slightly, for the largest basins.

## Questions for the design

- The 99th percentile of about 21 years leaves few days per cell. Compare a lower threshold, a tail shape shared across cells, and a longer observed record.
- Check how much the noise changes monthly and annual totals, since the annual series comes from the wavelet model.
- Decide where the step runs relative to resampling and perturbation, and how its seed reaches the parallel workers.

## Refs

- Najibi et al. (2024), Part I, Climate Services 34, 100489: https://par.nsf.gov/servlets/purl/10535410
- Papalexiou and Koutsoyiannis (2013): https://doi.org/10.1029/2012WR012557
- Palacios-Rodriguez et al. (2020): https://hal.archives-ouvertes.fr/hal-02136681
- Steinschneider and Brown (2013): https://doi.org/10.1002/wrcr.20528
- Perturbed-climate figures: t004
