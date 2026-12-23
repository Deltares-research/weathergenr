# Captions of the diagnostic figures

Returns a short caption for each diagnostic figure, written to be placed
below the figure in a report or paper. Captions are kept apart from the
drawings and state the settings of the run, such as the number of
realizations and the wet-day threshold.

## Usage

``` r
figure_captions(plots)
```

## Arguments

- plots:

  A diagnostic figure, or a named list of them, such as the result of
  [`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)
  or the `plots` element returned by
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md).

## Value

A named character vector with one caption per figure. Plots without a
caption are left out.

## Details

Saving diagnostics also writes the captions to `figure_captions.md` in
the same folder. To draw a caption below a figure instead, set
`plot_caption = TRUE` in
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
or
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md),
`config$plot_caption` in
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md),
`plot_caption = TRUE` in
[`run_climate_perturbations()`](https://deltares-research.github.io/weathergenr/reference/run_climate_perturbations.md),
or `caption = TRUE` in
[`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

## Examples

``` r
x <- 1:40
series <- 5 + sin(x / 2)
w <- analyze_wavelet_spectrum(series, mode = "complete", seed = 1)
p <- plot_wavelet_power(series, period = w$period, power = w$power, gws = w$gws,
  gws_signif = w$gws_signif, coi = w$coi, signif_mask = w$sigm)
figure_captions(list(obs_power_spectra = p))
#>                                                                                                                                                                                                                                                                                 obs_power_spectra 
#> "Wavelet analysis of the observed annual series, 1–40. a) Wavelet power by year and period; contours enclose significant power. b) Global wavelet spectrum, the average of the power over time, with its significance threshold. Power in the faded areas is affected by the ends of the record." 
```
