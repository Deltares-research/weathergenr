# Restyle a diagnostic figure

Redraws a returned package figure with other colors, theme settings or
panel sizes, without generating weather or computing statistics again.
The diagnostics already have the package's design; use this function to
adapt them to a report.

## Usage

``` r
style_weather_plot(plot, id, plot_style = NULL, panel_layout = NULL)
```

## Arguments

- plot:

  A returned weather diagnostic ggplot or patchwork.

- id:

  Stable returned plot ID (not a filename).

- plot_style:

  Partial theme and semantic colors, as documented in
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  NULL keeps the style the figure was made with.

- panel_layout:

  Optional named arguments for
  [`arrange_weather_panels`](https://deltares-research.github.io/weathergenr/reference/arrange_weather_panels.md),
  excluding `plots`, to give the panels a fixed physical size. NULL
  keeps the standard page. It has no effect on figures with one panel,
  on `annual_precip`, on `obs_power_spectra`, `warm_annual_components`
  and the perturbation comparisons.

## Value

A styled ggplot or patchwork with automatic export geometry.

## Details

Diagnostics are drawn again from their data, so changes made to the
returned object with `+` are not kept. Add them after this function
instead.

All diagnostics share one set of type sizes, line widths and point
styles. Pages are 180 mm wide or less. A page grows with its number of
panels, so that panels and text keep the same proportion. `observed`
colors observed series and agreement lines (blue by default),
`simulated` colors realizations, ranges and points (gray), and
`reference` colors significance thresholds (red) and the limit of
reliable periods in `obs_power_spectra`. Unit labels use Unicode; for
vector export choose a Unicode-capable device such as
[`grDevices::cairo_pdf`](https://rdrr.io/r/grDevices/cairo.html).

## Examples

``` r
x <- 1:40
series <- 5 + sin(x / 2)
w <- analyze_wavelet_spectrum(series, mode = "complete", seed = 1)
p <- plot_wavelet_power(series, period = w$period, power = w$power, gws = w$gws,
  gws_signif = w$gws_signif, coi = w$coi, signif_mask = w$sigm)
styled <- style_weather_plot(p, "obs_power_spectra",
  plot_style = list(colors = c(observed = "darkgreen")))
```
