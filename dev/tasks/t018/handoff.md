# Handoff: daily spells and the component-based annual model (t018)

Written 2026-12-21 for a fresh session. Read this first, then the task note for the full tables. Everything here is prototype work: `R/` has not been changed for t018.

## Goal

Improve weathergenr as a general generator, on small and large grids: simulated dry and wet spells are 6 to 9 percent too short, and year-to-year rain differences across a large area are not reproduced.

## Decisions by the owner

1. The Markov chain stays the step that decides wet and dry days, also when the spell factors are 1. A better-scoring version without it was declined.
2. The baseline is the daily step of commit `b502f68` (17 December 2026): the chain draws every day, and the nearest years carry exact weights (`annual_knn_n` is ignored). It replaces the tag `v2.2.2`, which draws 120 years at random and takes about 2.5 times as long. Numbers labelled 2.2.2 below are from the tag. The version on `main` continues with the next observed day on 60 percent of days.
3. The annual model builds on the owner's San Francisco study of 2018: start from principal components of annual rain instead of the area average, then wavelet model, annual nearest neighbours, Markov chain and daily nearest neighbours. That study was a simplified pilot with one component and no Markov chain; its idea is to be extended, not copied.
4. The number of components must depend on the data. How to choose it is still open: the owner wants a literature screening in addition to the data-driven choice.

## Design so far

1. Standardize annual rain per cell and take its principal components.
2. Run the wavelet model (`analyze_wavelet_additive()`, `simulate_warm()`, `filter_warm_pool()`) on each retained component.
3. For each simulated year choose the nearest observed years by distance over all retained component scores, weighted by 1/rank.
4. Generate the days with the step of `b502f68`.

## What is established

15x15 grids, eight climates, 6 runs each, change against observed in percent. Standard error about 1.5 for variability, 0.9 for the driest 3 years, 0.2 to 0.4 for spells.

| | 2.2.2 | 2.2.2 + 3 components | 2.2.2 + 5 components |
|---|---|---|---|
| Annual variability of the area average | 11.8 | 2.5 | 1.5 |
| Annual variability of component 2 / 3 | -20.4 / -18.1 | -6.9 / -12.4 | -10.0 / -17.0 |
| Driest 3-year mean | -4.8 | -2.3 | -1.9 |
| Dry / wet spell | -8.5 / -7.6 | -8.1 / -6.8 | -7.8 / -6.4 |

- One component changes nothing: on 15x15 grids it correlates 0.97 to 1.00 with the area average. It explains 48 to 58 percent there and 93 to 99 percent on 2x2 grids.
- Components beyond the third are poorly determined by 45 years: patterns from two random halves of the years agree 0.51 to 0.60 for the fourth, against 0.96 to 0.99 for the first.
- The components improve years, not daily spells.
- On large grids a chain that draws every day needs the preference for staying in one observed year. Without it spells are 17 percent too short.
- On 2x2 grids, a fourth chain state for days with a trace of rain (up to 1 mm) and a day chosen by spatial patterns, with 75 percent continued days, cut the spell error from about 7 to under 3 percent. On 15x15 grids it gained nothing. This was tested on the current daily step, not on 2.2.2.

## Open: number of components

The method is undecided. The literature screening and the count each rule gives are done (task note, "Number of components: literature and rules"); the owner chose three rules to compare. Result (task note, "fixed counts compared"): 2 or more components are needed, 3 is as good as 4 or 5, and no rule beats a constant of 3. With a floor of 2 the rules do as well as always 2. Proposed, not agreed: a fixed default of 3, limited by the number of cells, with `n_components` as the user setting. This conflicts with decision 4 above, so the owner has to replace that decision or choose a rule with a floor of 2, for example the effective number of patterns.

Earlier candidate, which did not beat the constant: the fewest components that together explain at least 70 percent of annual variance, none below 5 percent, with a user setting such as `n_components` and the choice reported in the log. It gives 1 on every 2x2 grid; on 15x15 grids 2 in Bergen and Seville, 4 in Manaus and 3 elsewhere. The thresholds are common-sense values.

## Next steps

1. Decide how to choose the number of components:
   1. Done 2026-12-21: literature screened on the rules for climate fields and on how generators chose; reading depth is recorded per source in the task note. Wilks 2016, North et al. 1982, Westra et al. 2007 and Najibi et al. 2021 were read in abstract only, because the publishers refuse automated access.
   2. Done 2026-12-21: `prototype-ncomp-rules.R` counts the components per rule for the eight climates, records of 15 to 45 years and grids from 2x2 to 15x15.
   3. Done 2026-12-22: compared on 5x5, 9x9 and 15x15 grids with 45 and 20 years. On 2x2 grids (45 years) 3 components do no harm.
   4. The owner decides on the number of components.
2. Add the trace state to the chain of `b502f68`, on top of the components, and measure daily spells on both grid sizes.
3. Add to the comparison: lag-1 persistence of temperature and rain, heat waves and cold spells. The 18 December change was made for persistence, so going back may lose some.
4. Test the spell factors: requested against achieved change for 0.7 to 1.5.
5. Test complete `generate_weather()` runs, records of 15 to 20 years, and grids between 2x2 and 15x15.
6. Bring the owner the comparison and options before changing the package. Then implement on a session branch with tests, NEWS, help text, method wording and the baseline gate.

Do not build the choice into the package before the owner has decided.

## Running the prototypes

From the repository root, in Bash. The scripts load the installed package and take the baseline daily step from Git: variant `d17` is commit `b502f68`, `old` is the tag `v2.2.2`.

```bash
LARGE="$(Rscript -e "cat(gsub('\\\\', '/', tools::R_user_dir('weathergenr', 'cache'), fixed = TRUE))")/climates"
Rscript dev/tasks/t018/prototype-components.R dev/tasks/t018 "$LARGE" 6 d17,d17+pc3 9     # 15x15 grids
Rscript dev/tasks/t018/prototype-components.R dev/tasks/t018 inst/extdata/climates 6 d17,d17+pc3 9   # 2x2 grids
Rscript dev/tasks/t018/prototype-ncomp.R "$LARGE" inst/extdata/climates                  # selection rules
```

- `prototype-components.R` holds the current design. `prototype-chain.R` holds the versions of the chain, with observed annual targets. Both read `prototype-variants.R` for the statistics.
- Variant `old` is slow: seven variants with 6 runs on 15x15 grids took about 7 minutes. Try one run first and put long runs in the background.
- Four runs per climate are too few to compare rain amounts. Use at least 6, better 16, and show standard errors. An earlier conclusion from four runs had to be withdrawn.
- Not all scripts share the same target: spell results with observed and with simulated annual targets are not directly comparable.

## State of the repository

- Local `main` is far ahead of `origin/main`. Nothing may be pushed without the owner's explicit approval.
- `.Rbuildignore` and `inst/extcode/wegen_pipeline.R` hold the owner's uncommitted lines. Keep them, and never commit them.
- Session 1 is parked and free. No branch exists for t018.
- t017 (figures) is finished and merged, but its folder is held open by another program, so `todoboard done t017` fails. Retry it when the folder is free.
- 3.0.0 is planned in t016 and waits for the owner to call the scope complete. Do not change the version, tag or publish.
