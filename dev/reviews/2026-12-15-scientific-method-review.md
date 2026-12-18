# Scientific and methodological review of weathergenr

Review date: 2026-12-15. Package state: `main` at `4b91edf` (version 2.2.2). Purpose: identify the components that need a high-level rethink and the improvements with the most leverage on the scientific basis and applicability of the generator for bottom-up climate stress testing.

## Scope and evidence

The review read the generation, resampling, WARM filtering and perturbation code: `R/generator.R`, `R/resample.R`, `R/wavelet_warm.R`, `R/warm_filtering.R` and `R/climate_perturbations.R`. Quantitative statements come from the bundled Ntoum Basin ERA5 example only (2000–2020, 21 years, 6 grid cells) and from the getting-started vignette review run of the same date. Conclusions about magnitude therefore rest on one short reanalysis record in one humid tropical basin.

Each point is tagged with its evidence and its standing in practice:

- **Evidence:** *inspected* (read in the code), *measured* (computed on the example data), or *inferred* (follows from the code but not measured).
- **Standing:** *established*, *emerging* or *speculative* practice.
- **Gate:** whether a change would move numeric output and so require the end-to-end baseline gate in `AGENTS.md`.

Scoring defects in the evaluation module are tracked separately and not repeated here: double-weighted wet/dry counts in the fit score (`dev/tasks/_completed/t011/`) and the spell-length definition (`dev/tasks/_completed/t012/`).

## Overall assessment

The daily engine is a sound, established design. It follows Steinschneider & Brown (2013): wavelet-based annual simulation (WARM), annual nearest-neighbour year selection, a monthly three-state Markov chain and joint daily nearest-neighbour resampling of whole multisite dates. Resampling whole dates preserves cross-site and cross-variable coherence by construction. The weaknesses lie in two places. The first is how the ensemble represents variability beyond the 21-year record, which is exactly what a stress test probes. The second is how occurrence states and perturbations relate to physical wet and dry days.

## Components needing a high-level rethink

### 1. The WARM pool filter collapses the ensemble onto the observed sample

`generate_weather()` simulates 5,000 annual precipitation series and `filter_warm_pool()` keeps those within 3% of the observed mean and SD (`filter_warm_bounds_defaults()`), plus tail-mass and spectral filters. `simulate_warm(match_variance = TRUE)` additionally rescales component variance. On the example record the annual CV is 0.098. The standard error of the mean is therefore about 2.1% of the mean, so the 3% band is about ±1.4 standard errors. The relative standard error of the SD is about 1/√(2(n−1)) ≈ 16%, so the 3% band is about ±0.2 standard errors. In effect every realization inherits the interannual variance of 2000–2020, which removes the sampling uncertainty of the climatology. That uncertainty is a central question for drought stress testing: what if the record understates variability?

Direction: accept candidates whose statistics are plausible under the sampling distribution of the observed record (for example a bootstrap or model-based interval per statistic) rather than near its point value, and report the variance spread of the ensemble as an explicit output.

*Evidence:* inspected; tolerance-to-standard-error ratios measured; the effect on multiyear drought metrics inferred. *Standing:* conditioning on a fitted low-frequency model is established; filtering to the point statistics of one sample is not. *Gate:* yes.

### 2. The annual target is only partly enforced in daily disaggregation

For each simulated year, `resample_weather_dates()` selects the k = ⌈√21⌉ = 5 observed years nearest to the WARM annual total and draws `annual_knn_n` years from them. The daily Markov chain and nearest-neighbour steps then run with no constraint toward the WARM total. A WARM year drier than any observed year is assembled from the driest five real years, so part of its deficit, and of any multiyear deficit, may be lost between the annual and daily stages. The review run showed some simulated years above the observed range, so output is not strictly capped at the record, but the size of the attenuation is unmeasured.

Direction: add a realized-versus-target annual total diagnostic and a multiyear cumulative-deficit comparison, then decide between a bounded per-year rescaling toward the target and documenting the attenuation as a limit.

*Evidence:* inferred. *Standing:* the concern is established for annual-conditioned resampling; the choice of remedy is open. *Gate:* yes, for any remedy.

### 3. Occurrence states are relative classes, not physical wet days

The Markov states use `wet_q = 0.3` as a quantile of all days in each month, and `extreme_q` as a quantile of positive days. "Dry" therefore always means the lowest 30% of days. In ERA5 over 99% of days carry some precipitation, so the chain does not represent physical wet-day frequency. Spell factors and wet-day frequency cannot be stated or perturbed in mm terms, and the evaluation module applies yet another definition (t012).

Direction: define states with a physical threshold (for example 1 mm/day), optionally after a drizzle correction for reanalysis input, and keep the quantile form only as a fallback for sparse records.

*Evidence:* inspected; ERA5 drizzle share measured in the review run. *Standing:* a physical wet-day threshold is established. *Gate:* yes.

### 4. Two occurrence pathways, one of which breaks spatial coherence

`apply_climate_perturbations(precip_occurrence_factor = )` calls `.adjust_occurrence()` inside the per-cell loop. It adds or removes wet days at random positions, independently for each cell and each month-year, and gives added days independent Gamma amounts. This breaks wet/dry agreement across cells and changes spell structure uncontrollably. The generator's `dry_spell_factor` and `wet_spell_factor` change occurrence through the Markov chain and keep coherence, because every cell takes the same resampled date.

Direction: make the spell factors the documented route for occurrence change, and either retire `precip_occurrence_factor` or reimplement it as domain-wide day selection guided by the Markov states.

*Evidence:* inspected. *Standing:* preserving multisite coherence under perturbation is established. *Gate:* yes, for perturbation outputs.

### 5. A single basin-average series conditions everything

The Markov chain and the daily nearest-neighbour step condition on basin-mean precipitation and temperature, and one resampled date applies to every cell. This keeps spatial coherence but limits within-domain contrasts to repeats of observed patterns. On large or climatically heterogeneous domains, such as orographic gradients or monsoon transitions, the basin mean is a weak conditioning variable.

Direction: allow conditioning on a few spatial features (for example leading principal components of the field) or on sub-regions; meanwhile document a domain-size caveat.

*Evidence:* inspected. *Standing:* principal-component conditioning for multisite nearest-neighbour resampling is emerging. *Gate:* yes.

### 6. The temperature trend in the record becomes noise

Temperature is not detrended before resampling. The example record warms by 0.49 °C per decade, about 1 °C over 21 years. Shuffling dates converts that trend into extra variance, and the baseline sits at the record mean (around 2010) rather than at a stated reference year.

Direction: optionally detrend temperature to a stated reference year before resampling and reintroduce warming through the perturbation step.

*Evidence:* measured (trend); inspected (no detrending in `resample.R` or `generator.R`). *Standing:* established. *Gate:* yes.

## Improvements to applicability

1. **Out-of-sample validation focused on failure mechanisms.** All current diagnostics are in-sample. Add a split-record or leave-years-out check of the decision-relevant quantities: multiyear cumulative deficits, longest dry spell and multi-day annual maxima. Compare them with simulated segments of the observed record length, with tolerances fixed in advance in physical units. *Standing:* established.
2. **Carry additional variables.** Because output is a sequence of resampled dates, radiation, humidity and wind can be carried consistently with precipitation and temperature. This would enable Penman–Monteith PET alongside Hargreaves. *Standing:* established for the carrying; the size of the Hargreaves bias in humid tropical basins is speculative here and unmeasured.
3. **Climate-index conditioning.** Condition the annual nearest-neighbour step, or WARM, on ENSO, IOD or a similar index so users can stress teleconnection-driven persistence. *Standing:* emerging.
4. **Warming-linked extreme scaling.** Offer a scenario option that scales daily precipitation extremes with the temperature change at a chosen rate (Clausius–Clapeyron, about 7% per °C, or user-set), alongside the existing `exaggerate_extremes`. *Standing:* established as a scenario-design device.

## Suggested priority

Points 1–3 have the largest effect on drought stress testing and should be resolved first; point 3 also unblocks a consistent wet-day definition across generation, perturbation and evaluation (t012). Point 4 is a contained API and documentation decision. Points 5 and 6 and the applicability items extend scope and can follow. Every generation-side change needs the baseline gate before and after.

## Reproducing the measurements

The ratios and trend were computed on the example data returned by the getting-started vignette (`ncdata`: daily fields for 6 cells, 2000-01-01 to 2020-12-31), using basin-mean calendar-year aggregates:

```r
p  <- rowMeans(sapply(ncdata$data, function(x) x$precip))
t  <- rowMeans(sapply(ncdata$data, function(x) x$temp))
yr <- as.integer(format(ncdata$date, "%Y"))
a  <- tapply(p, yr, sum); ta <- tapply(t, yr, mean); n <- length(a)
cv <- sd(a) / mean(a)                      # 0.098
cv / sqrt(n)                               # SE(mean)/mean, 0.021
1 / sqrt(2 * (n - 1))                      # relative SE(sd), 0.158 (normal approximation)
10 * coef(lm(ta ~ as.numeric(names(ta))))[2]  # 0.485 degC per decade
```

## Refs

- Steinschneider, S., & Brown, C. (2013). A semiparametric multivariate, multisite weather generator with low-frequency variability for use in climate risk assessments. *Water Resources Research*, 49(11), 7205–7220. doi:10.1002/wrcr.20528
- `R/warm_filtering.R` — `filter_warm_pool()`, `filter_warm_bounds_defaults()`
- `R/wavelet_warm.R` — `simulate_warm()`
- `R/resample.R` — `resample_weather_dates()`, `.markov_month_probs()`
- `R/climate_perturbations.R` — `apply_climate_perturbations()`, `.adjust_occurrence()`
- `dev/tasks/_completed/t011/`, `dev/tasks/_completed/t012/` — evaluation scoring items
