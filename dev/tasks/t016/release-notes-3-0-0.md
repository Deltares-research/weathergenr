See [NEWS.md](https://github.com/Deltares-research/weathergenr/blob/v3.0.0/NEWS.md) for the full changelog and the upgrade guide.

## Breaking changes

* **The same seed now gives different weather.** The annual model simulates three principal components of annual precipitation instead of one area average, and the daily resampling scales precipitation and temperature by their monthly standard deviations. Compare ensembles by their evaluation, not by seed. `n_components = 0` simulates the area average alone, as before.
* **`wet_q` in `generate_weather()` now defaults to 0.2.** It was 0.3. Set it yourself if you relied on the old default.
* **`annual_knn_n` is ignored, with a warning.** Remove it from your calls and `config`.
* **The evaluation no longer scores or ranks the realizations.** `attr(out, "fit_summary")` loses `rank`, `overall_score` and `mae_*`. It now has one row per statistic and one column per realization.
* **A day is wet above 1 mm/day in the evaluation.** Wet days were previously set by a quantile of each cell and month. `wet_threshold = NULL` restores that definition.
* **Spell lengths in the evaluation change.** Spells are measured on the continuous daily series and are no longer cut at month ends.
* **Returned figures have a new structure.** Read `attr(out, "statistics")` instead of the data or layers of a figure.
* **`out_dir` receives new files:** `ensemble_check.csv`, `fit_summary.csv`, and with saved figures also `warm_annual_components.png` and `figure_captions.md`.

## Bug fixes

* `evaluate_weather_generator()` includes every pair of grid cells in the correlations between cells. With ten or more evaluated cells it left some out.
* The conditional correlations split days into wet and dry on their actual precipitation, not on the difference from the monthly mean.
* `filter_warm_pool()` switches off the wavelet criterion when relaxing it is not enough. The step had no effect before.
* `variable_labels` now sets the names in the figures, and `run_weather_generator()` passes `verbose` to the evaluation.
* `apply_climate_perturbations(diagnostic = TRUE)` returns one entry per grid cell, also when the last cell has too few wet days to fit.

## New features

* `evaluate_weather_generator()` returns an ensemble check: for each statistic the observed value with its 95 percent confidence interval, and the range, median and bias of the realizations.
* The evaluation also covers very wet days, the longest dry and wet spell of each year, heat waves and cold spells.
* `obs_period` in `generate_weather()` selects the observed years to use.
* `run_climate_perturbations(template_path = )` writes each perturbed realization to a NetCDF file, so memory use hardly grows with the number of scenarios.
* All diagnostic figures have a new design and a short caption for use in a report. `figure_captions()` returns the captions.
* The package includes daily weather for eight contrasting climates, from hot desert to tropical rainforest.

## Performance

* `filter_warm_pool()` is about seven times faster, the evaluation of large grids about four times, the daily resampling about two times, and the climate perturbations several times.
