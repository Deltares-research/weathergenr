---
title: Simulated daily precipitation cannot exceed the observed record
type: todo-item
sequence: 6
status: backlog
area: code
waiting_on: owner
waiting_for: decide on the tail treatment after the tail test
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
- [ ] S2 Test the tail fit on long records, then prototype on the eight climates and Ntoum

Next: the tail test is done (Design, Result). The owner decides on the strong pull and on drawing a tail per realization; then prototype.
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
- **Noise:** as in Najibi et al. (2024), but with `z_new = rho * z + sqrt(1 - rho^2) * e` on normal scores and no accept or reject step. The noise `e` is correlated between cells. Start at `rho = 0.9`.
- **Starting scores:** place each heavy value at random within its rank interval among the observed heavy days before adding the noise. Without this the far tail is too thin, because the scores come from a few repeated days.
- **Noise correlation:** tune it so that joint extremes match the observed ones. The correlation of all days raises them, that of heavy days lowers them.
- **Tail:** a generalized Pareto fit per cell with one shape for the grid, pulled only weakly toward 0.114 (a spread of about 0.1). One central tail is the default; a low and a high tail are optional. Compare 2, 3 and 5 heavy days per year, and seasonal fits.
- **Priority:** each cell's distribution comes before the exact storm pattern. Users may supply a longer record for the tail fit.
- **Grid:** the grid of the climate data, not that of the hydrological model.
- **Compare with:** the original method, and one storm size for the whole field (Palacios-Rodriguez et al. 2020).

### Tail test

Set before any result was seen, 2026-12-23. Fit on separate blocks of 20 and 30 years, then count and size the events in all other years of the same record. Data: long gauge records (GHCN-Daily) and a long gridded analysis.

- **Compared:** exponential tail, own shape per site, shape shared across a grid, and the shape pulled toward 0.114 with a spread of 0.045 and 0.1, or fixed at 0.114.
- **Measures:** withheld events above the predicted 20-, 50- and 100-year levels relative to the expected number, and the quantile loss at those levels, which also responds to the size of a miss.
- **Pass:** at 50 and 100 years the ratio lies between 0.8 and 1.25 over all sites and between 0.67 and 1.5 in every climate group, and the loss is no larger than that of the exponential tail.

#### Result, 2026-12-23

Not passed as set, but close, and usable outside the tropics. 311 gauges worldwide (median 106 years), fits on 20 years, 3 days per year. Ratio of withheld events to the expected number (1 is right), and quantile loss at 100 years against the exponential tail:

| Tail | Ratio at 20 / 50 / 100 years | Loss |
|---|---|---|
| Exponential | 1.80 / 2.44 / 3.09 | 0% |
| Own shape per site | 1.77 / 2.39 / 3.31 | +8.5% |
| Pull toward 0.114, spread 0.1 | 1.34 / 1.49 / 1.64 | -9.6% |
| Pull toward 0.114, spread 0.045 | 1.27 / 1.31 / 1.37 | -11.4% |
| Fixed at 0.114 | 1.25 / 1.28 / 1.34 | -11.5% |

- **The weak pull in the design above is worse than the strong one.** The order is the same with 30 years and with 2 or 5 days per year.
- **The limits ignored fitting error.** In a simulation with a true shape of 0.1, the shape fixed at 0.114 gives 1.10 at 100 years, and the pulls 1.16 and 1.37.
- **Tropics fail:** 1.70 at 50 and 2.02 at 100 years with the strong pull. Only 23 gauges, 14 of them in Australia. The other groups give 1.26 to 1.42 and 1.27 to 1.43.
- **A shape shared across a grid does not replace the pull:** 1.78 at 50 and 2.13 at 100 years on 8 regions of the CPC US analysis (0.25 degrees, 1948-2006), against 1.25 and 1.33 for the fixed shape. Neighbouring cells repeat the same storms, and eight regions are weak evidence.

Explored after the test, so not confirmed by it:

- Averaging over the uncertainty of shape and scale, with the strong pull, gives 1.16 / 1.15 / 1.14. The 100-year amount is then about 3 percent too low instead of 6. In the tropics the ratio stays at 1.78 at 100 years.
- A fixed shape of 0.14 fits the gauges best: chosen on half of them, it gives 1.07 / 1.03 / 1.02 on the other half. In the tropics 0.18 to 0.20 fits best.

Limits: gauges, not reanalysis cells; single days, not storms; years with fewer than 345 valid days are left out. Scripts: `tail-test/`.

### Checks for the prototype

- Complete generator runs, fitted on short periods and compared with withheld years: rates at 1, 2, 5 and 10 record lengths, and the size of events above the record.
- Rare 1-, 3- and 5-day totals of the area average, joint extremes by distance, storm edges, and annual totals of the wettest simulated years.
- The rate of beating the record is not enough on its own: it does not respond to a wrong tail.

### Consequences

- `resampled_dates.csv` keeps its content but then names the source day, not the exact precipitation. `prepare_evaluation_data()` looks values up by date and would miss the change.
- `blueearth_cst` takes only the dates and rebuilds the values on a larger grid than the generator uses, so it needs one call to the new function before it saves a realization, and its evaluation has to come after that call. This is a separate task there, after a release here.

### Evidence

Noise step alone, 45 years on the 15x15 grids of the eight climates, observed day order, `rho = 0.9`. Rates are relative to the fitted tail, at 1, 2 and 5 times the record length; ranges are over climates.

| | Rate at 1 / 2 / 5 lengths | Joint extremes between cells |
|---|---|---|
| Expected | 1.00 | 0 |
| Original method, accept rule as printed (A3.5) | 1.59-1.65 / 2.29-2.47 / 0.99-1.30 | -4 to +8% |
| New formula, correlation of all days | 0.86-1.02 / 0.76-0.95 / 0.54-0.76 | -7 to +12% |
| New formula, correlation of heavy days | 0.92-0.98 / 0.79-0.89 / 0.58-0.72 | -7 to -18% |
| The same with scores spread within ranks | 0.89-1.00 / 0.87-0.99 / 0.84-1.04 | -5 to -17% |

- The noise changes mean rain by less than 0.1 percent and annual variability by at most 1.3 percent.
- Noise that is independent between cells lowers joint extremes by about 15 to 30 percent.
- An earlier comparison used the accept rule the other way round and is withdrawn. Which rule the authors' code uses is unknown.
- Twenty years do not determine the tail shape: the first and last 20 years give 0.45 and 0.20 in Niamey, 0.13 and -0.21 in Seville (60 wettest days, mean of 4 cells).
- Two independent method reviews (Fable 5.2 and GPT-6.3-Astra, 2026-12-23) both advised to adopt the design with changes; the changes are included above.
- The formula is established for Gaussian fields: pCN sampling in groundwater studies (arXiv 2103.13385) and random mixing of rainfall fields (Yan et al. 2021, https://doi.org/10.5194/hess-25-3819-2021). No generator was found that applies it to resampled heavy days.
- Steinschneider et al. (2019, https://par.nsf.gov/servlets/purl/10170669) warn that Gaussian noise may weaken joint extremes. In GWEX (Evin et al. 2018, https://doi.org/10.5194/hess-22-655-2018) a Student copula helped only slightly, for the largest basins.

## Refs

- Najibi et al. (2024), Part I, Climate Services 34, 100489: https://par.nsf.gov/servlets/purl/10535410
- Papalexiou and Koutsoyiannis (2013): https://doi.org/10.1029/2012WR012557
- Palacios-Rodriguez et al. (2020): https://hal.archives-ouvertes.fr/hal-02136681
- Steinschneider and Brown (2013): https://doi.org/10.1002/wrcr.20528
- Perturbed-climate figures: t004
