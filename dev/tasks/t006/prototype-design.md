---
title: Prototype design, simulated daily rainfall above the observed record
type: design
task: t006
status: proposed, for a second method review; no implementation has started
created: 2026-12-23
updated: 2026-12-23
---

# Prototype design: simulated daily rainfall above the observed record

## 1. Proposal

weathergenr builds each simulated day from an observed day, so no cell can get more rain than on its wettest observed day. This design adds one optional step after the days are chosen. It replaces the amounts of heavy days with new amounts drawn from a fitted tail, close to the observed ones, and with a pattern between cells that resembles observed storms. The user receives the same daily series as before, except that the heavy amounts differ and can exceed the record.

It is the approach of Najibi et al. (2024), adapted to short records: resample, fit a generalized Pareto tail, add noise that is correlated between cells. What differs is how the tail is estimated (section 4.1) and how the noise is applied (sections 4.3 and 4.4).

The prototype has to answer three questions:

1. Do complete generator runs with the step reach amounts above the record at the rate and size that independent data support?
2. Does the step leave storm patterns, multi-day totals, and monthly and annual totals intact?
3. Is it better than the original method, than scaling whole storms, and than doing nothing?

### What is decided

| Decision | State |
|---|---|
| A separate, optional step on daily values; off by default | Agreed 2026-12-23 |
| Order: choose days, build daily values, this step, evaluate and save, climate change perturbation | Agreed 2026-12-23 |
| Works on the grid of the climate data, not that of a hydrological model | Agreed 2026-12-23 |
| Each cell's distribution comes before the exact storm pattern | Agreed 2026-12-23 |
| The Markov chain stays and is not changed here | Agreed 2026-12-21 |
| Tail shape pulled strongly toward 0.114 | Agreed 2026-12-23, after the tail test |
| A different tail for each realization | Agreed 2026-12-23, after the tail test |
| Allowed in the tropics with a warning; users can set the shape | Agreed 2026-12-23, after the tail test |
| Everything else below, including all limits in section 6 | Proposed |

## 2. Scope

**In scope:** daily precipitation of unperturbed realizations, for any site, climate and grid, with 16 or more years of record.

**Out of scope:** temperature extremes; the length of dry and wet spells (task t018); storms at places or of kinds not observed; rain peaks within a grid cell or within a day; the tail options of `apply_climate_perturbations()`; package code, interfaces and changes to `blueearth_cst`. Section 10 only sketches what the step would mean there.

## 3. Assumptions

| Assumption | Basis | What happens if it is wrong | How it would show |
|---|---|---|---|
| Heavy daily amounts follow a generalized Pareto distribution above the threshold | Extreme value theory, valid for high thresholds | Wrong amounts above the record | Tail confirmation, section 6.4 |
| The global shape of annual maxima at gauges also suits daily excesses, and rain averaged over a grid cell | Tail test at 311 gauges and on 8 regions of a gridded US gauge analysis | Biased tail. Not tested on reanalysis rain | Section 6.4 |
| One shape holds for the whole grid | The own shape of a cell is mostly noise in 20 to 45 years | Regional differences are lost, for example coast against inland | Split of the results by sub-region |
| One tail holds for the whole year | Few heavy days per season | Wrong amounts in the season with the other storm type | Tail check by season, section 6.3 |
| The heavy days of different cells are linked as in the observed record | Observed joint extremes | Areal rain too high or too low | Section 6.3 |
| Climate is stationary over the record and the simulation | Same assumption as the generator | Trends are missed | Not covered by this design |

## 4. Method

**Notation.** Cell `j = 1..J`; observed record of `n` years of 365 days; `k` heavy days per year; simulated day `s` built from observed day `d(s)`; realization `r`; standard normal distribution function `Φ`; tail shape `ξ` (positive means heavy-tailed without an upper limit) and scale `σ` in mm. Amounts are in mm/day.

### 4.1 Tail fit, once per dataset

1. **Threshold.** `u_j` is the observed daily amount of rank `k * n + 1`. The excesses are `y = x - u_j` for all days with `x > u_j`; their number is `N_j` (at most `k * n`, less with ties). Baseline `k = 3`. Days of one storm are not merged, because the aim is the distribution of daily amounts.
2. **Fit per cell.** For each shape on a fine grid of values, find the scale with the highest likelihood. This gives the negative log-likelihood `l_j(ξ)` and the scale `σ_j(ξ)`.
3. **Shape of the grid.** Combine the cells as if the whole grid were one site, and pull toward the global value:

   `posterior(ξ) ∝ exp( -(1/J) * Σ_j l_j(ξ) ) * Normal(ξ; centre 0.114, spread 0.045)`

   Averaging the likelihoods is deliberate. Neighbouring cells record the same storms. When they counted as separate evidence, the grid overruled the global value and rare events were underestimated more (section 7).

### 4.2 One tail per realization

For realization `r`, draw once and keep for all days and cells of that realization:

- a shape `ξ_r` from `posterior(ξ)`;
- a scale error `δ_r ~ N(0, 1)`, shared by all cells: `σ_{j,r} = σ_j(ξ_r) * exp( δ_r / sqrt(N_j) )`.

The error is shared because the cells are fitted to the same storms. All climate change scenarios of a realization use the same tail. The central tail, `ξ` at its most likely value and `δ = 0`, is kept as a comparison.

**How to read the result:** differences between realizations then contain both weather variability and tail uncertainty. The prototype reports how much each adds.

### 4.3 Starting scores

For every simulated day `s` and cell `j` with observed amount above `u_j`:

1. Take the rank `i` of the source day among the `N_j` observed heavy days of the cell (1 is the smallest).
2. Place it at random within its rank interval: `p0 = (i - 1 + V) / N_j`, with `V = Φ(f)` and `f` standard normal, correlated between cells with the matrix `R` of section 4.4, independent between days.
3. Convert to a normal score: `z0 = Φ⁻¹(p0)`.

If the source days are used equally often, `z0` is exactly standard normal, and so is the score after the noise. Without this step the far tail is too thin, because the scores come from a few repeated days.

Uneven use of source days is not corrected. Within a realization it carries the wet and dry years of the annual model. The prototype reports it, and a systematic difference over all realizations is a finding.

### 4.4 Noise

`z1 = ρ * z0 + sqrt(1 - ρ²) * e`

`e` is standard normal, correlated between cells with the matrix `R`, and independent of `f` and between days. Baseline `ρ = 0.9`.

**Correlation between cells.** `R = c * R_all + (1 - c) * R_heavy`, with one number `c` between 0 and 1:

- `R_all`: from the rank correlation of daily rain on all days, `2 * sin(π/6 * r_S)`;
- `R_heavy`: a smooth function of distance fitted to the correlation of the scores on days when both cells are heavy, from pairs with at least 20 such days.

`c` is set so that joint extremes between cells match the observed ones when the step is applied to the observed record in its own order. The first gives too much dependence and the second too little (section 7). No value of `c` may fit; then the nearest end is used and the misfit is reported. Both matrices are made valid by removing negative eigenvalues and restoring the unit diagonal.

**Role of `ρ`.** With the starting scores above, `ρ` does not change the distribution of a cell. It sets how freely the order of the storms changes: near 1, only the few largest observed storms can exceed the record; lower values let other storms do so, at the cost of the observed pattern.

### 4.5 New amounts

`x_new = u_j + σ_{j,r} / ξ_r * ( (1 - Φ(z1))^(-ξ_r) - 1 )`, and `u_j - σ_{j,r} * log(1 - Φ(z1))` for `ξ_r` near zero.

The upper probability `1 - Φ(z1)` is computed directly, to stay accurate far in the tail. Every new amount stays above `u_j`. All other cells, days and variables keep their values, so no day changes between dry and wet for any wet-day limit below `u_j`.

There is no upper limit on the amounts. The prototype reports the largest amounts relative to the record; a limit is an open question (section 11).

### 4.6 When the step does not apply

- A cell with fewer than 30 heavy days, or with `u_j` at or below 1 mm, is left unchanged and counted in a warning.
- **Tropics.** With cells between 23.5° S and 23.5° N the step runs and warns: in the tail test, tropical 100-year events occurred about twice as often as predicted. Users can set the centre and the spread of the pull.

### 4.7 Settings of the prototype

| Setting | Baseline | Compared | Reason for the baseline |
|---|---|---|---|
| Heavy days per year `k` | 3 | 2, 5 | Same order of the tails for all three in the tail test |
| Centre of the shape | 0.114 | 0.14 | Published global value; 0.14 fitted our gauges best but was chosen on them |
| Spread of the shape | 0.045 | none | Published; better than 0.1 in the tail test |
| Tail per realization | drawn | central | Tail test, exploratory part |
| `ρ` | 0.9 | 0.8, 0.95 | Noise of a size similar to Najibi et al. |
| `c` | matched per dataset | 0, 1 | Section 4.4 |
| Noise between days | independent | shared within a run of heavy days | Only if the multi-day check fails |

Each realization has its own random numbers, drawn from the run's seed and the number of the realization, so it does not depend on the others.

## 5. Alternatives

| Alternative | Why it is not the proposal | When it would be better | In the prototype |
|---|---|---|---|
| **No step** | Rain never exceeds the record | Studies of droughts or mean water supply | Yes, reference |
| **Najibi et al. (2024)** | Shape per cell, unreliable for 16 to 45 years. The accept rule as printed gives about 1.6 times too many events at one record length and 2.4 times at two | Long records | Yes, as printed |
| **Storm lifting:** draw a new size for the area-average rain and scale the whole field | Doubtful on large grids with separate storms; no control of each cell's distribution | One small basin, where the storm pattern matters most | Yes |
| **Random noise without a fitted tail** | Nothing sets how far the amounts go | None for this purpose | No |
| **Fully parametric amounts**, such as GWEX | Gives up the jointly observed day | Long, dense gauge networks | No |

In the prototype, Najibi et al. use the 99th percentile of nonzero days, an own shape per cell, noise of 0.4 and the rule of equation A3.5 as printed. Whether the authors' code uses the printed rule is unknown. Storm lifting uses the tail method of section 4.1 on the area average and multiplies all cells of the day by the ratio of the new to the old average.

## 6. Validation

Every comparison is made with the step off and on, from the same simulated days, so its effect can be separated from errors that the generator already has. All limits below are proposals based on judgement, except where a reason is given. They are fixed before the runs.

### 6.1 Data

| Data | Use | Limits |
|---|---|---|
| Eight climates, MERRA-2, 1981-2025, 0.5° x 0.625°, 2x2 and 15x15 cells | Complete generator runs | Too short to judge rare events |
| New gauges, GHCN-Daily, records spanning 70 to 99 years, in 4° cells without a gauge used before | Confirm the tail | 397 such cells, 114 of them tropical, before quality checks |
| ERA5 from 1940, one point in each of the eight climates | Check the tail on reanalysis rain | Few points because of access limits; the early decades are less reliable |

### 6.2 Runs

- **Known tail:** artificial data with a known tail and known dependence, to check that the method returns them.
- **Full record:** condition on 45 years; 20 realizations of 45 years per climate and grid, so that record maxima and longest spells compare at equal length.
- **Withheld years:** condition everything, including the generator, on the first and on the last 20 years; 20 realizations of 25 years; compare with the other 25 years. This gives 16 dependent cases. It can show a large failure but cannot confirm rare events.

### 6.3 Checks on generator runs

| Question | Measure | Limit |
|---|---|---|
| Does each cell follow the fitted tails? | Events above the 1-, 2- and 5-record-length levels of the tails that were applied, relative to expected, pooled over climates | 0.9 to 1.1 at 1 and 2; 0.8 to 1.25 at 5 |
| Are joint extremes kept? | Chance that a second cell is extreme when the first is, for near and far pairs, against the observed record | Within 10 percent, or no worse than with the step off |
| Are areal and multi-day extremes kept? | Yearly maxima and 10- and 20-year levels of 1-, 3- and 5-day area averages, against observed | Error at most 2 points larger than with the step off |
| Are totals kept? | Change of mean annual rain, mean monthly rain and annual SD from off to on | 1 percent, 2 percent and 3 points |
| Do wet years stay wet? | Correlation of annual totals off and on; change in the wettest tenth of the years | At least 0.98; reported |
| Is anything else changed? | Dates, wet and dry days, spell lengths, other variables | Identical |
| Do different storms exceed the record? | Number of different source days behind the events above the record | Reported, with the choice of `ρ` |
| Are storm edges plausible? | Differences between neighbouring cells across the threshold, against observed | Reported |
| Is one tail per year enough? | Share of new amounts in each tenth of the fitted tail, by season | Reported |
| What does tail uncertainty add? | Spread between realizations with drawn and with central tails | Reported |

Spell lengths are shown next to the 1-day and 5-day amounts. Simulated spells are 4 to 6 percent too short (t018), and heavier single days must not hide that in the 5-day totals.

The rate of beating the record is shown but is not a criterion, because it hardly responds to a wrong tail.

### 6.4 Confirmation of the tail

The averaging over tail uncertainty and the one-site rule were found after the tail test was scored. They are tested again on the new gauges, with 20-year fits, `k = 3`, and the settings of section 4.7 unchanged.

- **Measure:** withheld events above the predicted 50- and 100-year levels relative to expected, and the quantile loss, which also responds to the size of a miss. Both for the drawn tails, the central tail, the fixed shape of 0.14 and the exponential tail.
- **Reference:** the same scoring on simulated records with a true shape of 0.114. Twenty years leave fitting error, so even a correct method does not give exactly 1.
- **Pass:** the ratio divided by the reference lies between 0.8 and 1.25 over all sites, and between 0.67 and 1.5 in each climate group with at least 20 sites; the loss is lower than that of the exponential tail and not higher than that of the central tail.
- **Tropics:** reported as their own group. If they fail again, the warning stays and no tropical default is set from these data.
- The one-site rule can only be checked on grids. The eight US regions were used to find it, so its confirmation stays open unless another long gridded record is found.

### 6.5 What follows from the result

| Result | Consequence |
|---|---|
| All limits met | Propose the step for the package, with a separate implementation plan |
| The tail confirmation fails over all sites | Stop; no noise formula repairs a wrong tail |
| Cells pass, storm patterns fail | Try `ρ = 0.95`, then storm lifting for small basins |
| Only multi-day totals fail | Try noise shared within a run of heavy days, once |
| No better than Najibi et al. as printed | Use the published method with the tail fit of section 4.1 |

## 7. Evidence so far

**Tail test** (311 gauges, median 106 years, fits on 20 years; and 8 regions of the CPC US gauge analysis, 0.25°, 1948-2006). Withheld events relative to expected, at 50 / 100 years:

| Tail | Gauges | US grid |
|---|---|---|
| Exponential | 2.44 / 3.09 | 2.38 / 3.09 |
| Own shape | 2.39 / 3.31 | 2.38 / 3.29 |
| Fixed at 0.114 | 1.28 / 1.34 | 1.25 / 1.33 |
| Pull with spread 0.1 | 1.49 / 1.64 | 1.73 / 2.02 |
| Pull with spread 0.045, grid weighted by its jackknife error | - | 1.61 / 1.82 |
| Pull with spread 0.045, one site or grid as one site | 1.31 / 1.37 | 1.28 / 1.37 |
| The same with drawn tails | 1.15 / 1.14 | 1.12 / 1.11 |

- The test did not pass the limits set in advance (0.8 to 1.25), which had ignored fitting error. In a simulation with a true shape of 0.1, the shape fixed at 0.114 gives 1.10 at 100 years.
- Tropical gauges give 2.02 at 100 years with the strong pull and 1.78 with drawn tails (23 gauges, 14 in Australia).
- The US regions differ widely with drawn tails, from 0.41 (Arizona) to 2.24 (New England) at 100 years. Each region holds few independent storms.
- The last two rows for the US grid, and the last row for the gauges, were explored after the test.

**Noise step alone** (eight climates, 15x15 cells, observed day order, central tail with a shared shape and no pull, `ρ = 0.9`):

| | Events at 5 record lengths, relative to the tail | Change of joint extremes |
|---|---|---|
| Correlation of all days, no spreading within ranks | 0.54 to 0.76 | -7 to +12% |
| Correlation of heavy days, no spreading | 0.58 to 0.72 | -7 to -18% |
| Correlation of heavy days, with spreading | 0.84 to 1.04 | -5 to -17% |
| Najibi et al. as printed | 0.99 to 1.30, but 2.29 to 2.47 at 2 lengths | -4 to +8% |

Mean rain changed by less than 0.1 percent and annual variability by at most 1.3 percent.

**Not tested yet:** complete generator runs; the mixed correlation; drawn tails together with the noise; reanalysis rain over long periods; rare multi-day totals. Scripts of the tail test are in `tail-test/`.

## 8. Uncertainty and limits

- **Counted:** weather variability, and the fitting error of shape and scale through the drawn tails.
- **Not counted:** the choice of threshold and of the generalized Pareto distribution, errors in the climate data, climate trends, and differences in shape within the grid.
- **Events far above the record remain an extrapolation.** Twenty realizations of 30 years hold 600 simulated years but only the information of the observed record and the global shape.
- **Amounts are averages over a grid cell.** They are lower than peaks at a gauge and are not design rainfall for a point.
- **Areas of heavy rain do not grow.** A cell below its threshold stays as observed, also next to a cell with a new record.

## 9. Computation and resources

Measured on 2026-12-23 with `cost-estimate.R`: a Windows machine with 12 logical cores, R 4.6.1, one core used, Seville, 45 years. Rows marked "estimate" were not measured.

| Part | How often | 225 cells |
|---|---|---|
| Tail fit | Once per dataset | 1.4 s |
| Correlations and their matrix | Once per dataset | 2.4 s |
| Tuning `c` (section 4.4) | Once per dataset | About 5 to 30 s, estimate |
| Noise and new amounts | Per realization | 0.4 s |
| For comparison: the generator without the step, 5 realizations | | 26.5 s |

**On grids of this size the step is cheap.** For 20 realizations it adds roughly 15 to 40 seconds to a run of up to about two minutes (estimate). It needs no more memory than the daily values of one realization, 28 MB for precipitation.

**What each proposed change costs**

| Change | Cost |
|---|---|
| Strong pull, grid as one site | None; it reuses the fit of each cell |
| A tail per realization | None worth counting in the step. More realizations may be needed for stable flood results (section 10) |
| Spreading within ranks | One more set of random numbers: about double the noise time, included above |
| Matched correlation | The tuning, once |

**Large grids.** The cost grows with the square to the cube of the number of cells, because of the correlation matrix:

| Cells | Matrix | Its decomposition | One realization, 5000 changed days |
|---|---|---|---|
| 225 | under 1 MB | under 0.1 s | 1.2 s |
| 1000 | 8 MB | 1.7 s | 10 s |
| 2000 | 31 MB | 13 s | 33 s |
| 10,000 (estimate) | 760 MB | about 25 minutes | about 15 minutes |

Two measures avoid most of this, and neither changes the method:

1. **Draw noise only for the heavy cells of a day.** On the eight climates 43 to 80 days per year have a heavy cell, and on average only 8 to 16 of 225 cells are heavy on such a day. The random numbers of those cells have the same distribution without the rest of the grid. Only days with very widespread rain stay expensive.
2. **Describe both correlations by distance** instead of storing a full matrix, above about 1000 cells. This is needed for fine data such as CHIRPS on large basins. It has to be checked, because rain can be linked differently in different directions.

The prototype uses 225 cells or fewer and times both measures; it does not solve very large grids.

**Resources for the prototype** (estimates)

| Item | Amount |
|---|---|
| Generator runs | 48: eight climates, two grid sizes, three conditioning periods; 20 realizations each. Up to about 90 minutes on one core, 25 minutes on four |
| Versions of the step | About 12 per run, on the same simulated days, so the generator is not run again. About one hour on one core, plus the statistics |
| New gauges | About 220 MB and 5 minutes to download; about 2 minutes to score on 10 cores |
| Disk | Source dates, seeds, tail values and summary tables only; daily values are not kept |
| Memory | One realization at a time per worker, 4 workers, under 1 GB each |

In all, one to three hours of computing. New packages are not needed. Realizations are independent, so they can run in parallel, and each gives the same result whatever the order or number of workers.

## 10. Use in blueearth_cst stress tests

A sketch from reading the CST code and manual; nothing was run there. Changing CST is a separate, later task.

**Where it fits.** CST takes only the dates from weathergenr, builds the daily values itself on a grid that also covers a ring of cells around the basin, saves them, applies the climate changes and runs Wflow. The step goes between building and saving:

`source days -> daily values -> new heavy amounts -> save -> each temperature and precipitation level -> regrid -> Wflow -> indicators`

**What stays the same**

- **The comparison between climate levels.** All levels of a realization share its days, its new storms and its tail. Differences between them still come only from the climate change.
- **The number of Wflow runs.** The step acts once per realization. The example project, with 2 realizations and 2 x 3 climate levels, keeps its 14 runs.
- **PET, temperature and the timing of rain.** Mean flow, dry spells and droughts should hardly change.

**What changes**

| Subject | Implication |
|---|---|
| **Flood results** | They shift over the whole response surface, including the unperturbed reference. A basin can cross a flood threshold at a milder climate change than before |
| **Reference values** | Indicators measured against the unperturbed runs shift together with them. Thresholds from the historical simulation do not shift, so more events may exceed them even without climate change |
| **Precipitation changes** | A change of +30 percent also applies to the new extremes. The option `exaggerate_extremes` would strengthen the tail a second time; it should stay off, or be treated as its own stress |
| **Return levels** | CST pools the yearly maxima of all realizations and fits one distribution. With drawn tails, that pool mixes several tails, which is intended, but the result must not be read as one climate's return level. Long return periods get more different events, not more observed information |
| **Number of realizations** | With few realizations the drawn tails matter a lot: between the 5 and 95 percent draws, the part of a 100-year amount above the threshold varies from about 20 percent below to 25 percent above the middle. Two realizations, as in the example, would shift the whole surface by chance. Flood studies would need more, perhaps 10 to 20 (judgement), and that multiplies the Wflow runs, which is the real cost |
| **Older results** | Scenario sets made with and without the step must not be compared or mixed. Sets from the GCM delta method do not contain it |

**How to use it**

- Use it for flood and other peak-flow questions. Leave it off for drought and water supply studies, where it adds uncertainty without benefit.
- Read the climate axes as before. Tail uncertainty is a lack of knowledge, not a climate stress, so show it as a band around the flood results and not as a further axis.
- For a study with few realizations, the central tail gives a steadier surface but hides the uncertainty and underestimates rare events more. Low, central and high tails, run as separate sets, are a clearer alternative.

**What CST would need later:** the call on the full grid; evaluation moved after it, so that figures show the saved rain; one switch in the settings, off by default; the tail values and the switch recorded with the scenario set; a sentence in the manual and on flood figures; a new weathergenr release.

## 11. Open questions for the reviewers

1. **Grid as one site.** Is averaging the likelihoods defensible, or should the weight rise with the size and variety of the grid, and by which rule?
2. **Shared scale error.** One `δ_r` for all cells probably overstates areal uncertainty on large grids. Is there a simple better choice?
3. **Starting scores.** Is it right not to correct for uneven use of source days? Does the random placement remove information that should be kept, above all for the largest observed day?
4. **Mixed correlation.** Is matching one number `c` to the joint extremes of the same record sound, or does it fit noise? Is a Gaussian dependence acceptable here?
5. **Role of `ρ`.** How should it be chosen, now that it no longer affects the distribution of a cell?
6. **Validation.** Can sections 6.3 and 6.4 show that the method fails? Which limit is too loose, too strict or without meaning?
7. **Upper limit.** Should the amounts be limited, and on what basis for any climate?
8. **Drawn tails.** Is it right to mix tail uncertainty and weather variability in one ensemble that is used for stress tests? With few realizations, should the tails be spread evenly over the plausible range instead of drawn at random, although a realization then depends on how many there are?
9. **Stress tests.** Does section 10 miss an effect that could mislead a flood or water supply decision?

## 12. Sources

How each was read is given in brackets.

- Najibi et al. (2024), Climate Services 34, 100489, https://par.nsf.gov/servlets/purl/10535410 (sections 3.2.1 and A.3)
- Steinschneider et al. (2019), https://par.nsf.gov/servlets/purl/10170669 (section 3.2.2 and discussion)
- Steinschneider and Brown (2013), https://doi.org/10.1002/wrcr.20528 (basis of the generator)
- Papalexiou and Koutsoyiannis (2013), https://doi.org/10.1029/2012WR012557 (the values 0.114 and 0.045 checked in the text)
- Evin et al. (2018), https://doi.org/10.5194/hess-22-655-2018 (sections 3.2 and 3.3, and the comparison of models)
- Palacios-Rodriguez et al. (2020), https://hal.archives-ouvertes.fr/hal-02136681 (search summary only)
- Yan et al. (2021), https://doi.org/10.5194/hess-25-3819-2021 (method section, for the noise formula)
- GHCN-Daily gauges, NOAA NCEI; CPC US Unified Precipitation, NOAA PSL; NASA POWER / MERRA-2 for the eight climates

## 13. Review history

| Date | Review | Outcome |
|---|---|---|
| 2026-12-23 | First method review of the approach, by Fable 5.2 and GPT-6.3-Astra, independently | Both: adopt with changes. Taken over: spreading within ranks, joint extremes as the target of the correlation, tests on withheld years, tail uncertainty, rare multi-day totals. Not taken over: a weaker pull of the shape, because the tail test showed the opposite |
