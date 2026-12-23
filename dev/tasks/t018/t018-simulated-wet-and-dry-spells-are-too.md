---
title: Simulated wet and dry spells are too short
type: todo-item
sequence: 18
status: backlog
area: 
waiting_on: owner
waiting_for: say when to continue, after the release of 3.0.0
queue:
created: 2026-12-21
updated: 2026-12-23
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

Next: Improve the spells on the new baseline, when the owner takes this up: reduce days that repeat the day before without shortening spells (see "Complete runs: repeated days"). The component model and the chain-driven daily step are merged into local `main` and the numeric baseline is re-recorded.

- [x] S1 Measure and prototype across the eight climates
- [x] S2 Decide with the owner whether jumps follow the most similar day
- [x] S3 Implement, including the spell factors
- [x] S4 Compare full runs before and after on eight climates and both grid sizes
- [x] S5 Run the baseline gate, re-record, update NEWS and help
- [ ] S6 Improve the spells on the new baseline: fewer repeated days, spells within the targets. Include the smoothing of the transition probabilities: `dirichlet_alpha / sqrt(n)` nearly vanishes for rare transitions, such as extreme to extreme (finding C7 of `dev/drafts/package-review-2026-08-15.md`)

## Decision

2026-12-21, owner: the Markov chain stays the step that decides wet and dry days, because it is fundamental to the method. The prototype without the chain is not adopted. The remaining steps apply to an improved chain.

2026-12-21, owner: build on the principal-component approach of the owner's San Francisco study of 2018, extended with several components and the Markov chain, and use the daily step of 2.2.2, from before 18 December, as the baseline.

2026-12-21, owner: the baseline is commit `b502f68` of 17 December instead of the tag `v2.2.2`. The chain still draws every day, but the nearest years carry exact weights instead of being drawn at random.

2026-12-22, owner: a fixed default of 3 components, limited by the number of cells, with `n_components` as the user setting. This replaces the wish for a number that depends on the data.

2026-12-22, owner: approved the differences from 2.2.2 as the design for 3.0.0, including the return to the daily step of `b502f68`. Built on a session branch, so that the remaining tests use complete `generate_weather()` runs. Landing and re-recording the baseline wait for the results.

2026-12-22, owner, with the repeated days known: the new baseline is (1) the original daily step in which the Markov chain draws every day, (2) observed years weighted exactly by rank instead of 100 random draws, (3) principal components of annual rain. Improve the spells later.

2026-12-23, owner: the improvement of the spells (S6) moves to a release after 3.0.0.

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

## Number of components: literature and rules

Screening of 2026-12-21. The owner agreed to compare the 70 percent share, the broken stick and the effective number; the result is in the next section.

Reading depth: F full text, S the sections on the choice of components, A abstract only, N not read. The publisher sites (AMS, Wiley, Elsevier, Springer) refused automated access, so several key papers were read only in abstract or through other papers that summarize them.

Rules for retaining components of climate fields:

| Source | Read | What it says |
|---|---|---|
| Hannachi, Jolliffe & Stephenson 2007, Int. J. Climatol. | S | No universal rule; the choice is "in general arbitrary". Common practice is a fixed share of variance, for example 80 percent. When cutting after component k, its eigenvalue should not be close to the next one. Sampling error uses the effective sample size. |
| North et al. 1982, Mon. Wea. Rev. | A, and through the three sources around it | Sampling error of an eigenvalue is about the eigenvalue times sqrt(2/N). Neighbours within that error have mixed patterns. It says which patterns are well defined, not how many to keep. |
| Quadrelli, Bretherton & Wallace 2005, J. Climate | S | Do not truncate inside a group of eigenvalues with overlapping errors. N is the effective number of independent samples. |
| van den Dool 2007, book chapter 5 | S | Sampling error is a problem for interpreting patterns, not for representing the data. Never cut in the middle of a shoulder of the spectrum; a group kept whole explains variance on independent data almost as well. |
| Overland & Preisendorfer 1982, Mon. Wea. Rev. (Rule N) | A | Keep components whose eigenvalue exceeds that of spatially and temporally uncorrelated noise of the same size. |
| Wilks 2016, J. Climate | A | Rule N is valid only for the first eigenvalue, because later tests ignore the earlier ones. Proposes a sequential test that accounts for the larger eigenvalues. |
| Horn 1965; Franklin et al. 1995 (parallel analysis) | A | The same comparison with random data, from statistics. In a survey of ecology papers two thirds had kept too many components. |
| Jackson 1993, Ecology | A | Compared the rules on simulated data: the broken-stick model was most consistent; eigenvalue above average (Kaiser) and a fixed share of variance kept too many; the scree plot one too many. |
| Cangelosi & Goriely 2007, Biology Direct | S | Broken stick tends to keep too few; Kaiser keeps more as noise grows. |
| Wold 1978, Technometrics | A | Cross-validation: hide part of the data and choose the rank that predicts it best. |
| Gavish & Donoho 2014, IEEE Trans. Inf. Theory | S | Optimal threshold on singular values, 2.86 times the median for square matrices, assuming white noise. |
| Bretherton et al. 1999, J. Climate; Hartmann, lecture notes chapter 5 | A; S | Effective number of independently varying patterns: squared sum of eigenvalues over sum of squared eigenvalues. A descriptor, not proposed as a truncation rule. |
| Cheng, Nitsche & Wallace 1995, J. Climate | A | Tests whether patterns reproduce on 50 random halves of 44 winters: the precedent for our split-half check. |
| Monahan et al. 2009, J. Climate | S | A component with little variance is not necessarily unimportant; single components should not be interpreted on their own. |

Not read: Preisendorfer 1988, Jolliffe 2002, von Storch & Zwiers 1999, Dommenget 2007, Peres-Neto et al. 2005, Bro et al. 2008, Josse & Husson 2012.

How generators chose:

| Source | Read | Components and reason |
|---|---|---|
| Steinschneider & Brown 2013 | F, in an earlier session | None: one area average. |
| Kwon, Lall & Khalil 2007 (the wavelet model) | S | None: one spatial average of eight stations. |
| Owner's San Francisco report 2018, chapter 3 | S | One of thirteen (88 percent; two give 94). The second was dropped because it showed no significant low-frequency signal and no link to climate patterns. |
| King et al. 2014 (KnnCAD) | S | One component of the daily variables for the neighbour distance, following Eum and Simonovic. |
| Buishand & Brandsma 2001, KNMI 186-II | S | Five components of daily rain at 25 stations explain 74 percent, five sub-area averages 73. They chose the averages because they are easier to interpret. |
| Steinschneider et al. 2019, WRR | S | Nine components of daily 500 hPa height, "based on scree tests", over 90 percent. |
| Najibi et al. 2024, Climate Services | S | Ten components of 500 hPa height by a scree test, over 90 percent; four components of a statewide drought index, about 80 percent. |
| Sparks et al. 2018 (IMAGE) | S | All components, to reproduce the sample variance exactly. They are resampled, not modelled. |
| Zorita & von Storch 1999, J. Climate | S | Analogues are searched among the leading components "to reduce the number of degrees of freedom"; the number is not justified. |
| van den Dool 1994, Tellus | A | With 10 to 100 years of data natural analogues exist only in two or three degrees of freedom, for example two or three leading components. |
| Najibi et al. 2021, Int. J. Climatol. | A | Chooses the number of weather regimes by generator performance over 14 statistics. Not about components, but a precedent for choosing by performance. |
| Westra et al. 2007; Zhou et al. 2019, 2020; Keylock 2012; Erkyihun et al. 2016 | A | The abstracts do not give a number or a rule. |

Not read: Kwon et al. 2009, Nowak et al. 2011. None of the generators read justifies its number with a statistical test: the choices are one, all, or a share of variance read from a scree plot.

Components chosen by each rule on annual rain standardized per cell. Full record of 45 years per climate; shorter records are the median over the eight climates and all windows of that length, with the range in brackets. Sub-grids are the centre of the 15x15 grid.

| Grid, years | 70 % share | 80 % | 90 % | Broken stick | Effective number, rounded | Rule N | Eigenvalue above average |
|---|---|---|---|---|---|---|---|
| 15x15, 45 | 3 [2-4] | 4.5 [3-6] | 8 [6-10] | 3.5 [3-4] | 3 [3-4] | 4 [4-5] | 14.5 [12-16] |
| 15x15, 20 | 3 [2-4] | 4 [2-5] | 6 [4-8] | 2 [1-3] | 3 [2-5] | 3 [2-5] | 13 [10-16] |
| 15x15, 15 | 2 [2-4] | 3 [2-5] | 5 [4-7] | 1 [1-3] | 3 [2-5] | 3 [2-4] | 12 [9-14] |
| 9x9, 45 | 2 [1-2] | 2.5 [2-3] | 4 [3-6] | 2.5 [1-3] | 2 [2-3] | 3 [2-3] | 6.5 [6-8] |
| 9x9, 20 | 2 [1-3] | 2.5 [1-4] | 4 [2-6] | 1 [1-3] | 2 [1-3] | 2 [1-3] | 6 [4-9] |
| 5x5, 45 | 1 [1-2] | 1 [1-2] | 2 [1-3] | 1 [1-2] | 1.5 [1-2] | 1 [1-2] | 2 [1-3] |
| 5x5, 20 | 1 [1-2] | 1 [1-2] | 2 [1-4] | 1 [1-2] | 1 [1-2] | 1 [1-2] | 2 [1-4] |
| 3x3 and 2x2, any (medians) | 1 | 1 | 1 to 2 | 1 | 1 | 1 | 1 to 2 |

Per climate on the full 15x15 record, with the split-half agreement of the space spanned by the first two and three components (1 is identical):

| | Bergen | Manaus | Nairobi | Niamey | Phoenix | Pune | Seville | Winnipeg |
|---|---|---|---|---|---|---|---|---|
| 70 % share | 2 | 4 | 3 | 3 | 3 | 3 | 2 | 3 |
| Broken stick | 3 | 4 | 4 | 4 | 3 | 3 | 3 | 4 |
| Effective number | 3.1 | 3.4 | 3.4 | 3.0 | 3.1 | 2.8 | 2.8 | 3.7 |
| Rule N | 4 | 5 | 5 | 5 | 4 | 4 | 4 | 4 |
| Agreement, two / three | 0.93 / 0.82 | 0.55 / 0.50 | 0.70 / 0.68 | 0.57 / 0.51 | 0.81 / 0.71 | 0.56 / 0.73 | 0.81 / 0.81 | 0.83 / 0.75 |

- Three rules that assume noise without spatial structure keep nearly everything on the gridded fields: a sequential noise test (our own approximation of a conditioned test, not Wilks' procedure) and element-wise cross-validation reach the limit of 8, and the Gavish-Donoho threshold gives 12 to 15. Neighbouring cells are strongly correlated, so every smooth pattern beats white noise and hidden cells are easy to predict from the others.
- The number of leading eigenvalues that pass North's test ranges from 1 to 6 on 15x15 grids and up to 15 on 5x5. It is unusable as a count, as the literature says.
- Share-of-variance rules ask for the most components where they are least determined: 4 in Manaus, where the space of the first two and of the first three reproduces at only 0.55 and 0.50.
- The broken stick shrinks with the record, to 1 at 15 years on a 15x15 grid. The 70 percent share and the effective number change little with record length in the median, but their range widens.
- The split-half agreement needs a correction for chance on small grids: with 4 or 9 cells any three components span most of the space.
- Script: `prototype-ncomp-rules.R`, about 15 minutes on 8 cores.

## Number of components: fixed counts compared

Runs of 2026-12-21 and 22: 0 (area average) to 5 components, grids of 5x5, 9x9 and 15x15, 45 years and two 20-year records, eight climates, 16 runs each, simulated annual targets. Done twice: on the tag `v2.2.2` and on commit `b502f68`, now the baseline. Criterion, written before the results were read: mean of five absolute errors of annual rain (variability of the area average, of cells, and of cells around the area average; driest 3-year mean; error over all cell-to-cell correlations). The paired comparison below was added afterwards.

`b502f68`, 15x15, 45 years, change against observed in percent (standard error):

| | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| Annual variability of the area average | 10.3 (0.8) | 10.5 (0.9) | 7.1 (0.8) | 5.1 (0.8) | 3.6 (0.9) | 3.1 (0.9) |
| Spread of cells around the area average | -7.8 (0.4) | -7.6 (0.4) | -3.7 (0.4) | -3.4 (0.4) | -3.6 (0.5) | -4.1 (0.5) |
| Error over cell correlations, points x 100 | 18.1 (0.2) | 18.2 (0.2) | 15.5 (0.2) | 15.2 (0.2) | 15.3 (0.2) | 15.2 (0.2) |
| Annual variability of component 2 | -19.8 (0.8) | -20.8 (0.8) | -3.1 (0.9) | -5.6 (0.9) | -6.7 (1.0) | -7.5 (0.9) |
| Annual variability of component 3 | -17.9 (0.9) | -18.3 (0.9) | -21.0 (0.8) | -13.1 (0.8) | -13.9 (0.9) | -15.0 (0.9) |
| Driest 3-year mean | -4.2 (0.5) | -4.6 (0.5) | -4.3 (0.5) | -3.7 (0.5) | -3.7 (0.5) | -3.3 (0.4) |
| Dry spell | -6.7 (0.2) | -6.8 (0.2) | -6.3 (0.2) | -6.5 (0.2) | -6.3 (0.2) | -6.3 (0.2) |
| Wet spell | -6.2 (0.1) | -5.9 (0.2) | -5.8 (0.2) | -5.5 (0.2) | -5.6 (0.2) | -5.5 (0.2) |

Error of each choice minus the error of always using 3, over all grids and records (standard error over the eight climates; positive is worse than 3). The error with 3 components is about 10.

| | `v2.2.2` | `b502f68` |
|---|---|---|
| Area average | 0.91 (0.16) | 0.95 (0.22) |
| Always 1 | 0.81 (0.17) | 0.80 (0.21) |
| Always 2 | 0.15 (0.07) | 0.30 (0.13) |
| Always 4 | 0.01 (0.10) | 0.05 (0.08) |
| 70 percent share, none below 5 percent | 0.40 (0.13) | 0.45 (0.18) |
| Broken stick | 0.42 (0.16) | 0.45 (0.16) |
| Effective number, rounded | 0.31 (0.13) | 0.43 (0.16) |
| 70 percent share, at least 2 | 0.19 (0.08) | 0.34 (0.11) |
| Broken stick, at least 2 | 0.19 (0.13) | 0.30 (0.15) |
| Effective number, at least 2 | 0.16 (0.10) | 0.32 (0.12) |

- Most of the gain comes with the second component, also on 5x5 grids. The third adds a little and a fourth nothing.
- No rule beats a constant of 3. They lose mainly by choosing 1 on 5x5 grids. On the two spatial statistics alone (spread around the area average, cell correlations) their deficit is within about 1.5 standard errors.
- With a floor of 2, added after these results were seen, the rules do as well as always 2 and still not better than 3.
- That at least 2 are needed is well supported. The advantage of 3 over 2 is modest: 2 to 3 percent of the total error, and 0.05 (0.08) and 0.23 (0.14) without the area-average statistic.
- The best count per climate is not a property of the climate: it scatters from 0 to 5 over the grids.
- A lower ceiling for short records does not help consistently: with 20 years, 2 is better on 15x15 and 3 on 9x9 and 5x5.
- One component gives little and inconsistent gain over the area average, and none in the spread between cells or in component 2.
- Components do not shorten the spell error noticeably. The change of daily step does: at 3 components on 15x15, dry / wet spells go from -7.8 / -7.1 on the tag to -6.5 / -5.5 on `b502f68`, and the run takes about 40 percent of the time.
- 2x2 grids (`b502f68`, 45 years, 16 runs): 3 components do no harm and little good. Against the area average: area-average variability 11.9 and 11.7, spread around it -13.1 and -14.9, driest 3 years -5.3 and -6.3, dry / wet spell -4.1 / -2.9 and -4.3 / -3.7.
- Limits: grids larger than 15x15, and 2x2 grids with short records, were not run, the eight climates also served to form the expectation of 3, and sub-grids and records of one climate are not independent.
- Scripts: `prototype-components.R` with variants `d17`, `d17+pc1` and so on, `prototype-ncomp-score.R`, `prototype-ncomp-paired.R`.

## Trace state, persistence and spell factors on the new baseline

Runs of 2026-12-22, all with 3 components, daily step only, change against observed in percent (standard error), 45 years, 16 runs, wet spells and dry spells per cell at 1 mm.

| | 15x15 `b502f68` | 15x15 + trace state | 15x15 `main` | 2x2 `b502f68` | 2x2 + trace state | 2x2 `main` |
|---|---|---|---|---|---|---|
| Dry spell | -6.5 (0.2) | -9.1 (0.2) | -8.8 (0.1) | -4.1 (0.2) | -3.5 (0.2) | -8.1 (0.2) |
| Wet spell | -5.5 (0.2) | -7.9 (0.2) | -7.5 (0.2) | -2.9 (0.2) | -1.4 (0.2) | -5.1 (0.2) |
| Longest dry spell of the year | -3.7 (0.2) | -5.1 (0.2) | -1.9 (0.2) | -4.9 (0.3) | -4.6 (0.4) | -4.4 (0.4) |
| Day-to-day persistence of rain | -7.0 (0.4) | -8.7 (0.4) | -10.8 (0.3) | -8.6 (0.4) | -8.4 (0.4) | -7.1 (0.4) |
| Day-to-day persistence of temperature | -4.4 (0.0) | -5.2 (0.0) | -2.4 (0.0) | -2.7 (0.0) | -3.6 (0.0) | -1.6 (0.0) |
| Heat waves | -5.4 (0.6) | -6.4 (0.6) | -7.4 (0.6) | -14.0 (0.7) | -14.3 (0.7) | -11.5 (0.8) |
| Cold spells | -10.1 (0.8) | -10.7 (0.7) | -8.5 (0.7) | -6.6 (0.9) | -9.2 (0.8) | -4.2 (0.9) |
| Mean rain | 0.8 (0.3) | 0.7 (0.2) | 1.5 (0.2) | 0.7 (0.3) | 1.0 (0.3) | 3.3 (0.3) |
| Weeks copied | 0.3 | 0.2 | 21.0 | 0.5 | 0.4 | 21.8 |

- The trace state helps a little on 2x2 grids and makes spells about 2.5 points worse on 15x15 grids. Dropped as a general change. With the state switched off the patched code gives the same dates as `b502f68`.
- Going back from `main` to `b502f68` shortens the spell error by 2 to 4 points and almost ends the copying of weeks. It costs 1 to 2 points of temperature persistence and 2 points of cold spells; heat waves get worse on 2x2 and better on 15x15.
- `main` here is the prototype's version of the current step.

Spell factors on `b502f68`, 20 years, 4 runs: ratio to a factor of 1, mean over eight climates.

| Factor | Grid | Its spell length | Other spell length | Mean rain |
|---|---|---|---|---|
| dry 0.7 | 15x15 / 2x2 | 0.91 / 0.85 | 1.00 / 1.01 | 1.07 / 1.10 |
| dry 1.5 | 15x15 / 2x2 | 1.13 / 1.24 | 1.00 / 1.00 | 0.91 / 0.87 |
| wet 0.7 | 15x15 / 2x2 | 0.93 / 0.87 | 1.06 / 1.08 | 0.89 / 0.85 |
| wet 1.5 | 15x15 / 2x2 | 1.07 / 1.15 | 0.94 / 0.93 | 1.10 / 1.15 |

- The factors work in the right direction, but cells get only a part of the requested change, less on large grids. They apply to spells of the area average below the wet threshold, not to spells per cell at 1 mm; the change in the chain's own spells was not measured.
- They change mean rain by 7 to 15 percent. Whether the later rain adjustment in `generate_weather()` corrects this has to be checked in complete runs.
- Scripts: `prototype-trace-state.R`; options `s4`, `df1.5`, `wf0.7` of `prototype-components.R`.

## Complete runs: repeated days

Runs of 2026-12-22 with complete `generate_weather()` runs of installed builds, 45 years, 16 runs, `wet_q` 0.2, change against observed in percent, mean over eight climates (standard errors 0.1 to 0.3 for spells, 0.7 to 1.0 for variability). All but the first two columns use 3 components.

| 15x15 | 2.2.2 | `main` | `b502f68` step | one repeat at most | no repeats | 60 % continued | 40 % continued |
|---|---|---|---|---|---|---|---|
| Annual variability of the area average | 8.5 | 10.6 | 3.2 | 3.2 | 3.3 | 6.3 | 6.2 |
| Annual variability of component 2 | -19.2 | -17.2 | -4.8 | -6.4 | -9.2 | -4.8 | -5.6 |
| Dry / wet spell | -7.7 / -8.0 | -8.6 / -8.4 | -5.2 / -4.7 | -9.6 / -9.0 | -17.2 / -16.6 | -8.3 / -7.5 | -11.6 / -10.8 |
| Persistence of temperature | -4.5 | -2.3 | -4.1 | -4.6 | -5.6 | -2.4 | -3.4 |
| Weeks copied | 1.8 | 20.5 | 0.4 | 0.4 | 0.5 | 20.5 | 7.8 |
| Days equal to the day before | 11.5 | 0.1 | 14.9 | 10.2 | 0.5 | 0.1 | 0.2 |

| 2x2 | 2.2.2 | `main` | `b502f68` step | one repeat at most | no repeats | 60 % continued | 40 % continued |
|---|---|---|---|---|---|---|---|
| Dry / wet spell | -5.5 / -6.1 | -7.3 / -6.0 | -4.3 / -4.9 | -7.1 / -7.5 | -12.2 / -12.4 | -7.3 / -6.4 | -9.3 / -8.1 |
| Weeks copied | 4.2 | 21.6 | 0.5 | 0.5 | 1.0 | 21.6 | 8.7 |
| Days equal to the day before | 10.3 | 0.1 | 13.8 | 9.6 | 0.4 | 0.1 | 0.2 |

- The step of `b502f68` gets its better spells by using the same observed day several times in a row: on 2x2 grids 11 percent of days are in runs of three or more identical days, and the longest runs last about 7 days. The earlier prototype tests did not measure this. Replacing a repeat by the next observed day, when it has the drawn state, gives the same result as banning repeats.
- The component model keeps its gain with every daily step, on 5x5 to 15x15 grids and with 20 years. On 2x2 grids it changes little.
- With 5x5 and 9x9 grids and with 20 years, spells of the `b502f68` step are 4 to 6 percent too short.
- Spell factors of 1.5 lengthen area-average spells by about 35 percent, and move mean rain by -6 to -11 percent (dry) and 8 to 12 percent (wet), relative to a factor of 1. Nothing in the generator corrects this; the help now says so.
- `filter_warm_pool()` did not limit the drift of the mean for component scores, in the prototype either, because scores average zero. The branch shifts the scores to the mean-to-sd ratio of the area average.
- The package step gives the same dates as the patched `b502f68` prototype for the same scores, targets and seed (Bergen, Niamey; dry factor 1 and 1.5).
- Scripts: `compare-builds.R`, `compare-builds-table.R`.

## References

- `handoff.md`: where the work stands and how to continue; read first
- `prototype-ncomp.R`: rules for the number of components
- `prototype-ncomp-rules.R`: the rules from the literature, by record length and grid size
- `method-review.md`: the review, with the tests required before a merge
- `prototype-bias.R`: the test of the rain bias
- `prototype-chain.R`: the versions that keep the chain; reads `prototype-variants.R` as `variants.R` for the statistics
- `prototype-components.R`: several components of annual rain; reads `variants.R` and the 2.2.2 `R/resample.R` as `resample-222.R`
- `prototype-measure.R`, `prototype-variants.R`: measurement and prototype scripts
