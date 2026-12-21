# Independent review: the daily jump in `resample_weather_dates()` (t018)

**Verdict: appropriate with conditions.** Confidence is high that the proposal restores spell lengths in the daily step on small grids, and low for large grids, extremes, perturbed runs and the complete generator.

## Evidence added

Fresh runs from a scratch copy of `prototype-variants.R`: seeds 101 to 104, 4 runs, the eight climates plus four unseen ones (Brisbane, Harare, Ruhr, Ntoum with 21 years); 2 runs on two cached 15x15 files (Bergen, Phoenix). Median change against observed, percent, 12 climates at 2x2. Medians agree with the task's within 0.5 point; single-site spread was not quantified.

| Variant | Dry | Wet | Mean rain | Max 5-day | 15x15 dry / wet |
|---|---|---|---|---|---|
| Current | -7.1 | -6.6 | 0.6 | -0.8 | -7.4 / -6.5 |
| Proposal | -1.9 | -1.5 | -1.0 | -2.6 | -4.9 / -4.6 |
| Chain kept, proposal's similarity | -3.8 | -4.0 | -0.6 | -1.9 | -7.7 / -6.8 |
| Proposal, area means only | -2.1 | -1.6 | -0.4 | -1.0 | -7.7 / -6.4 |

Unseen climates, dry spells: -6.2, -9.7, -5.8, -2.8 now; -2.3, -1.9, -0.3, -2.4 proposed.

## Objections, ranked

1. **Systematic dry bias.** Mean rain is low in 11 of 12 climates (to -3.6 percent: Pune, Seville, Winnipeg), the 99th percentile in 10, and the annual maximum 5-day rain in 10 (Seville -9.9). No tested constant removes it. The task's own outcome, no change in mean rainfall, is not met. Beersma et al. (2001) report the same sign for 10-day maxima.
2. **Large grids.** Only part of the deficit is recovered; Phoenix stays at -5.9 / -5.9. At most 49 candidate days serve 17 features. Evidence: two climates, two runs here.
3. **Perturbed runs are not prototyped.** Spell factors would use the weaker chain mechanism in exactly the stress-test runs.
4. **Scope.** Daily step only, observed annual target: no WARM years outside the record, no perturbation. Heat and cold spell counts stay about 9 percent low.

## Points 1 to 8

1. It does not transfer. Apipattanavis et al. compared the chain with an unconditioned multi-variable k-NN and judged spells in the chain's own states. Here the chain's states (area mean, monthly quantiles) are not the 1 mm cell events evaluated, and a three-state first-order draw discards what today's field says about tomorrow. The control row shows the cost: same similarity, same continuation, chain kept, and half the gain is lost on small grids and all of it on large ones. King et al. repaired k-NN spells with blocks, not a chain.
2. Sound, but on that control, not on `prototype-measure.R`. Chain draws that equal the natural next state land on the natural next day and count as continued, so its jump figures are selected for state changes. Illustration for chain draws with true persistence 0.80 and a 0.8 landing chance: 0.94 among those counted as continued, 0.63 among jumps. Matching the 1 mm side within the chain gains nothing (-6.7 / -6.2).
3. Little. Raising continuation alone gives -5.2 / -4.9 with 38 percent of weeks copied. The proposal at 0.60 copies 4.5 percent and keeps the gain (-1.8 / -2.3).
4. Largely answered for small grids by fresh seeds and unseen climates. Open for large grids and the full generator.
5. On 2x2 grids, k (3, 5, square root of n), weight (1, 2), square root against linear, and patterns against area means all fall within one point; area means give less bias. On 15x15, patterns are needed (area means, with or without wet fraction, gain nothing), but 4, 8 and 20 components, weight and k cannot be separated. The `root` token does nothing in the pattern variant. Justify 0.75 by copying and temperature persistence, not spells.
6. Long dry spells improve (longest 5 percent -6.7 to -0.9; annual longest -3.6 to -1.0). Multi-year drought is untested; annual standard deviation is about 11 percent high in both methods. Ntoum (21 years) behaves. Donor reuse was not measured.
7. "Adapts the framework" stays fair only if the documentation says the daily step is nearest-neighbour successor resampling with block continuation (Rajagopalan and Lall 1999; matched-block bootstrap, Carlstein et al. 1998), with the chain used only for spell perturbation.
8. None found; the chain-keeping variant is the control row.

## Required before merging, in order

1. Diagnose the dry bias (donor use against rain amount). Set tolerances first: mean rain within 1 percent in every climate; 1-day and 5-day maxima within the realization spread.
2. Prototype spell factors: achieved against requested change for factors 0.7 to 1.5, continuity at 1, wet-day share.
3. Complete `generate_weather()` runs before and after on 12 or more climates and both grid sizes, with realization spread; longest spells and worst deficits on realizations as long as the record; WARM years outside the observed range.
4. All eight 15x15 climates, five or more runs, with basin measures (wet-area fraction, simultaneous heavy rain). Replace constants that cannot be distinguished with a rule.
5. Records of 15 to 20 years; donor reuse; temperature spells no worse.
6. Baseline gate, NEWS, method wording.

## Preferred design

The proposal, with area-mean features on grids of a few cells and patterns only where shown to help. Untested: realize spell factors by reweighting neighbours by successor state, so one mechanism serves baseline and perturbed runs.

## Sources and limits

Sections read in local copies: [Beersma et al. 2001](https://cdn.knmi.nl/system/data_center_publications/files/000/066/320/original/beersma_etal_2001_koblenz_proc.pdf), [King et al.](https://arxiv.org/abs/1611.07319). Abstract only, via index records: [Apipattanavis et al. 2007](https://doi.org/10.1029/2006WR005714), [Steinschneider and Brown 2013](https://doi.org/10.1002/wrcr.20528), [Carlstein et al. 1998](https://projecteuclid.org/journals/bernoulli/volume-4/issue-3/Matched-block-bootstrap-for-dependent-data/bj/1174324983.full). From memory: [Rajagopalan and Lall 1999](https://doi.org/10.1029/1999WR900028). Skill `weather-generation` and both references were read in full. Scripts and outputs: `dev/tasks/t018/.tmp/review/`.
