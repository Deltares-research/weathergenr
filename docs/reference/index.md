# Package index

## Read and write data

- [`read_netcdf()`](https://deltares-research.github.io/weathergenr/reference/read_netcdf.md)
  : Read gridded daily weather from a NetCDF file
- [`write_netcdf()`](https://deltares-research.github.io/weathergenr/reference/write_netcdf.md)
  : Write Gridded Data to a NetCDF File (Template-Based)

## Generate weather

- [`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
  : Run weathergenr end-to-end (generate and evaluate)
- [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
  : Generate Synthetic Gridded Daily Weather Series
- [`prepare_evaluation_data()`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
  : Prepare Generator Output for Evaluation

## Evaluate an ensemble

- [`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)
  : Evaluate Stochastic Weather Generator Performance
- [`create_all_diagnostic_plots()`](https://deltares-research.github.io/weathergenr/reference/create_all_diagnostic_plots.md)
  : Create all diagnostic plots

## Climate change scenarios

- [`run_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/run_climate_perturbations.md)
  : Perturb a weather ensemble and export its comparison figures
- [`apply_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/apply_climate_perturbations.md)
  : Apply Monthly Climate Perturbations to Gridded Daily Weather Series
- [`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md)
  : Compare baseline and perturbed ensembles
- [`adjust_precipitation_qm()`](https://deltares-research.github.io/weathergenr/reference/adjust_precipitation_qm.md)
  : Adjust Daily Precipitation with Gamma Quantile Mapping Under Monthly
  Scenario Factors
- [`diagnose_precip_qm()`](https://deltares-research.github.io/weathergenr/reference/diagnose_precip_qm.md)
  : Compute Diagnostics for Precipitation Quantile Mapping
- [`validate_quantile_mapping()`](https://deltares-research.github.io/weathergenr/reference/validate_quantile_mapping.md)
  : Validate precipitation quantile mapping adjustments
- [`print(`*`<precip_qm_diagnostics>`*`)`](https://deltares-research.github.io/weathergenr/reference/print.precip_qm_diagnostics.md)
  : Print method for precipitation QM diagnostics
- [`summary(`*`<precip_qm_diagnostics>`*`)`](https://deltares-research.github.io/weathergenr/reference/summary.precip_qm_diagnostics.md)
  : Summarize precipitation QM diagnostics
- [`calculate_monthly_pet()`](https://deltares-research.github.io/weathergenr/reference/calculate_monthly_pet.md)
  : Calculate Monthly Potential Evapotranspiration (PET)

## Figures

- [`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md)
  : Export a weather diagnostic figure
- [`style_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/style_weather_plot.md)
  : Restyle a diagnostic figure
- [`arrange_weather_panels()`](https://deltares-research.github.io/weathergenr/reference/arrange_weather_panels.md)
  : Arrange plots at a fixed physical panel size
- [`figure_captions()`](https://deltares-research.github.io/weathergenr/reference/figure_captions.md)
  : Captions of the diagnostic figures
- [`theme_weathergenr()`](https://deltares-research.github.io/weathergenr/reference/theme_weathergenr.md)
  : weathergenr house theme

## Annual model

The steps of the wavelet autoregressive model (WARM) inside
generate_weather().

- [`simulate_warm()`](https://deltares-research.github.io/weathergenr/reference/simulate_warm.md)
  : Simulate synthetic series with Wavelet Autoregressive Modeling
  (WARM)
- [`filter_warm_pool()`](https://deltares-research.github.io/weathergenr/reference/filter_warm_pool.md)
  : Filter and sample WARM realizations using distributional, tail, and
  spectral criteria
- [`filter_warm_bounds_defaults()`](https://deltares-research.github.io/weathergenr/reference/filter_warm_bounds_defaults.md)
  : WARM filtering default bounds
- [`analyze_wavelet_additive()`](https://deltares-research.github.io/weathergenr/reference/analyze_wavelet_additive.md)
  : Additive wavelet analysis with CWT diagnostics
- [`print(`*`<wavelet_additive>`*`)`](https://deltares-research.github.io/weathergenr/reference/print.wavelet_additive.md)
  : Print method for additive wavelet analysis
- [`analyze_wavelet_spectrum()`](https://deltares-research.github.io/weathergenr/reference/analyze_wavelet_spectrum.md)
  : Continuous Wavelet Spectral Analysis with COI-Aware Significance
- [`modwt_mra()`](https://deltares-research.github.io/weathergenr/reference/modwt_mra.md)
  : MODWT multiresolution analysis (MRA)
- [`plot_wavelet_power()`](https://deltares-research.github.io/weathergenr/reference/plot_wavelet_power.md)
  : Plot Wavelet Power and Global Wavelet Spectrum
- [`plot_wavelet_global_spectrum()`](https://deltares-research.github.io/weathergenr/reference/plot_wavelet_global_spectrum.md)
  : Plot Global Wavelet Spectrum

## Daily resampling

The steps of the Markov chain and nearest-neighbour resampling inside
generate_weather().

- [`resample_weather_dates()`](https://deltares-research.github.io/weathergenr/reference/resample_weather_dates.md)
  : Resample Daily Weather Dates Using Annual KNN and Markov Chain Logic
- [`estimate_monthly_markov_probs()`](https://deltares-research.github.io/weathergenr/reference/estimate_monthly_markov_probs.md)
  : Estimate Monthly Occurrence-State Markov Transition Probabilities
- [`markov_next_state()`](https://deltares-research.github.io/weathergenr/reference/markov_next_state.md)
  : Determine Next State in a First-Order Markov Chain
- [`knn_sample()`](https://deltares-research.github.io/weathergenr/reference/knn_sample.md)
  : K-Nearest Neighbor (KNN) Sampling from Candidates
- [`compute_area_averages()`](https://deltares-research.github.io/weathergenr/reference/compute_area_averages.md)
  : Compute Area-Averaged Daily and Annual Climate Series

## Calendar

- [`normalize_calendar()`](https://deltares-research.github.io/weathergenr/reference/normalize_calendar.md)
  : Normalize Calendar to 365 Days
- [`generate_noleap_dates()`](https://deltares-research.github.io/weathergenr/reference/generate_noleap_dates.md)
  : Generate a no-leap (365-day) daily date sequence
- [`find_leap_day_indices()`](https://deltares-research.github.io/weathergenr/reference/find_leap_day_indices.md)
  : Find leap-day (Feb 29) indices in a date vector
- [`build_historical_dates()`](https://deltares-research.github.io/weathergenr/reference/build_historical_dates.md)
  : Build Historical Date Table
- [`compute_water_year()`](https://deltares-research.github.io/weathergenr/reference/compute_water_year.md)
  : Calculate water year from a date vector
