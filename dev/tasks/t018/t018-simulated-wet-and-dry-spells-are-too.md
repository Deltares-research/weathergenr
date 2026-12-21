---
title: Simulated wet and dry spells are too short
type: todo-item
sequence: 18
status: backlog
area: 
waiting_on: owner
waiting_for: agree on candidate rules after the literature screening
queue:
created: 2026-12-21
updated: 2026-12-21
---

> [!note] Overview
> **Problem** — In all eight sample climates simulated dry and wet spells are about 7 percent shorter than observed (about 8.5 percent on 15x15 grids), although the number of wet days is right.
>
> **Outcome** — Mean spell lengths stay within about 2 percent on small grids and 5 percent on large ones, without more copying of observed weeks or a change in mean rainfall.
>
> **Effort** — Medium. Changes the jump in resample_weather_dates() and re-records the baseline
>
> **Risk** — Medium. Every seeded result changes. Unknown: the effect in full generate_weather() runs

## Progress

Next: Read `handoff.md`, then screen the literature on choosing the number of components and agree on the candidates with the owner.

- [x] S1 Measure and prototype across the eight climates
- [x] S2 Decide with the owner whether jumps follow the most similar day
- [ ] S3 Implement, including the spell factors
- [ ] S4 Compare full runs before and after on eight climates and both grid sizes
- [ ] S5 Run the baseline gate, re-record, update NEWS and help

## Decision

2026-12-21, owner: the Markov chain stays the step that decides wet and dry days, because it is fundamental to the method. The prototype without the chain is not adopted. The remaining steps apply to an improved chain.

2026-12-21, owner: build on the principal-component approach of the owner's San Francisco study of 2018, extended with several components and the Markov chain, and use the daily step of 2.2.2, from before 18 December, as the baseline.

## Evidence

Prototype of 2026-12-21: the daily step alone, with the observed annual series as target, 45 years, 1 mm per cell. Median change against observed over eight climates, in percent.

| | Dry spell | Wet spell | Mean rain | Weeks copied |
|---|---|---|---|---|
| 2x2, current (5 runs) | -7.1 | -6.7 | 1.1 | 20.4 |
| 2x2, prototype (5 runs) | -1.5 | -1.4 | -0.8 | 17.4 |
| 15x15, current (3 runs) | -8.5 | -8.6 | 0.5 | 21.0 |
| 15x15, prototype (2 runs) | -4.9 | -4.4 | -0.7 | 17.0 |

- Days that continue with the next observed day keep the observed persistence. The loss is on jumps, where the next state is drawn from the chain alone and area averages stand for the whole grid.
- Prototype: a jump looks for the most similar observed day by leading spatial patterns of rain and temperature and area rain amount, and takes the day after it. The share of continued days rises from 0.60 to 0.75; copying still falls because jumps no longer land on the natural next day.
- Rejected: matching the 1 mm state only (gains about 1 point), a 1 mm chain threshold (dry spells get worse), continuing on 80 percent of days (47 percent of weeks copied), similarity of area averages (fails on 15x15 grids), patterns without the rain amount (rain 1.5 to 3.6 percent too low).
- Scripts: `prototype-measure.R`, and `prototype-variants.R` with variants `base` and `nn+root+all+c75+pc+am2+k3`.

Independent review of 2026-12-21: appropriate with conditions. The gain holds on new seeds and four further climates. Open before a merge: mean rain is low in 11 of 12 climates, large grids are only partly fixed, and the spell factors and complete generator runs are untested. The review ran a thirteenth, very dry climate (Aswan) but does not report it: dry spells 22.6 percent too long now, 7.3 percent with the prototype.

## Rain bias

16 runs per 2x2 climate with new seeds, daily step only. Mean over eight climates in percent, standard error in brackets.

| | Mean rain | Wettest 5 days | Dry spell | Wet spell |
|---|---|---|---|---|
| Current | 0.9 (0.3) | -1.6 (0.4) | -7.6 (0.2) | -6.8 (0.2) |
| Prototype, 5 neighbours | -0.8 (0.2) | -2.2 (0.3) | -1.4 (0.2) | -1.4 (0.2) |
| Prototype, 5 neighbours, balanced use | -1.0 (0.2) | -1.9 (0.3) | -1.4 (0.2) | -1.7 (0.2) |

- Weighting days so that all are used equally often does not remove the bias. Drop it.
- About 0.5 percent of the loss comes from choosing the nearest observed years, which both methods share.
- Four runs per climate are too few to compare rain amounts: single climates have a standard error of 0.3 to 1.0 percent with sixteen.

## Versions that keep the chain

Daily step only, new seeds, change against observed in percent, mean over eight climates. Standard errors: spells 0.2, rain 0.2, wettest 5 days 0.4. 2x2 with 16 runs, 15x15 with 8.

| | 2x2 dry / wet | 2x2 rain, wettest 5 days | 15x15 dry / wet | 15x15 rain, wettest 5 days |
|---|---|---|---|---|
| Current | -7.4 / -6.6 | 0.6, -2.2 | -8.3 / -8.1 | 0.4, -0.9 |
| Trace state | -5.7 / -4.2 | 0.6, -2.0 | -8.9 / -8.8 | 0.0, -1.3 |
| Trace state, pattern search | -4.3 / -3.5 | -0.4, -3.1 | -12.2 / -11.8 | -0.5, -3.1 |
| The same, continuing on 75 percent of days | -2.9 / -2.5 | -0.8, -3.5 | -8.0 / -7.7 | -0.5, -3.0 |
| The same, chain of order two | -2.8 / -2.3 | -0.6, -3.3 | -8.3 / -8.4 | -0.8, -2.7 |
| Chain draws every day, all improvements | -4.5 / -5.4 | -1.8, -5.5 | -17.4 / -17.9 | -1.4, -4.9 |

- On 15x15 grids the longest dry spell of the year gets worse with the third improvement: -4.7 against -1.4 percent.
- Estimating the chain's probabilities from similar days (`loc5`, 3 runs) gives -6.9 / -6.8 on 15x15 against -8.0 / -8.2: about one point.
- Not tested: grid sizes in between, spell factors, complete generator runs.

## Rain patterns as chain states on 15x15 grids

Suggested by the owner: principal components instead of one area average. Eight leading components of the rain field, grouped by k-means into patterns that serve as the chain's states; pattern search and 75 percent continuation as above. Three runs per climate, change against observed in percent, standard error 0.2 to 0.4 for spells and 0.5 to 1.0 for the wettest 5 days.

| | Dry / wet spell | Longest dry spell of the year | Wettest 5 days |
|---|---|---|---|
| Current | -8.0 / -8.2 | -1.2 | -1.2 |
| 8 patterns of rain amount | -8.1 / -7.2 | -6.9 | -3.7 |
| 20 patterns of rain amount | -7.7 / -6.2 | -7.2 | -2.6 |
| 12 patterns of rain above 1 mm | -7.0 / -6.5 | -6.1 | -4.8 |
| 20 patterns of rain above 1 mm | -6.5 / -5.9 | -6.8 | -4.4 |
| 12 patterns, search 15 days either side | -6.1 / -5.6 | -5.1 | -4.6 |
| 20 patterns, search 15 days either side | -6.4 / -5.8 | -6.7 | -3.2 |
| Four area states, search 15 days either side | -6.8 / -6.1 | -3.6 | -4.3 |

The spell error levels off near 6 percent, and long dry spells and 5-day totals get worse in every version. Options in `prototype-chain.R`: `p12`, `p20`, `occ`, `w15`.

## Several components of annual rain

The wavelet model runs on each leading component of standardized annual rain per cell, and analogue years are chosen by distance over all components. 15x15 grids, eight climates, 6 runs each, simulated annual targets, change against observed in percent (standard error).

| | 2.2.2 | 2.2.2, 3 components | 2.2.2, 5 components | Current, 3 components |
|---|---|---|---|---|
| Annual variability of the area average | 11.8 (1.5) | 2.5 (1.4) | 1.5 (1.4) | 5.2 (1.4) |
| Annual variability of component 2 | -20.4 (1.5) | -6.9 (1.5) | -10.0 (1.5) | -3.5 (1.6) |
| Annual variability of component 3 | -18.1 (1.5) | -12.4 (1.3) | -17.0 (1.3) | -16.2 (1.5) |
| Correlation of annual rain between cells, points x 100 | 10.4 (0.6) | 5.4 (0.6) | 5.2 (0.6) | 6.7 (0.6) |
| Driest 3-year mean | -4.8 (0.9) | -2.3 (0.9) | -1.9 (0.9) | -1.1 (0.7) |
| Mean rain | 1.6 (0.4) | 0.7 (0.4) | 0.7 (0.3) | 1.1 (0.3) |
| Dry / wet spell | -8.5 / -7.6 | -8.1 / -6.8 | -7.8 / -6.4 | -8.5 / -7.4 |
| Weeks copied | 1.3 | 1.3 | 1.3 | 20.8 |

- The first component explains 48 to 58 percent on these grids and correlates 0.97 to 1.00 with the area average; three explain 68 to 82 percent. On 2x2 grids the first explains 93 to 99 percent, so little can change there.
- Searching all analogue years while the chain draws every day gives spells 17 percent too short, so 2.2.2's preference for staying in one observed year matters.
- Not tested: small grids, complete generator runs, spell factors, the trace state on the 2.2.2 daily step.

## References

- `handoff.md`: where the work stands and how to continue; read first
- `prototype-ncomp.R`: rules for the number of components
- `method-review.md`: the review, with the tests required before a merge
- `prototype-bias.R`: the test of the rain bias
- `prototype-chain.R`: the versions that keep the chain; reads `prototype-variants.R` as `variants.R` for the statistics
- `prototype-components.R`: several components of annual rain; reads `variants.R` and the 2.2.2 `R/resample.R` as `resample-222.R`
- `prototype-measure.R`, `prototype-variants.R`: measurement and prototype scripts
