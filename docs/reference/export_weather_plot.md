# Export a weather diagnostic figure

Saves a returned ggplot or patchwork using the package's automatic
geometry, or explicit dimensions in millimetres. No scientific data are
recomputed.

## Usage

``` r
export_weather_plot(
  plot,
  filename,
  width = NULL,
  height = NULL,
  dpi = 300,
  device = NULL,
  bg = "white",
  caption = FALSE
)
```

## Arguments

- plot:

  A ggplot or patchwork object.

- filename:

  Output path, including extension. Its parent must exist.

- width, height:

  Positive dimensions in millimetres. Either may be omitted to use that
  dimension from automatic geometry: the page size of a package
  diagnostic, or square panels for other plots. Without the caption: see
  `caption`.

- dpi:

  Positive raster resolution. Default 300.

- device:

  Graphics device function or name; NULL infers from extension.

- bg:

  Background color. Default white; use "transparent" for transparency.

- caption:

  Whether to draw the figure's caption below it. The page grows by the
  height of the text and the panels keep their size. Default FALSE; see
  [`figure_captions()`](https://deltares-research.github.io/weathergenr/reference/figure_captions.md)
  for the text itself.

## Value

The exported plot, invisibly, with effective export typography.

## Plot styles

Plotting entry points accept `plot_style = NULL` or a named list with:

- theme:

  A partial
  [`ggplot2::theme()`](https://ggplot2.tidyverse.org/reference/theme.html).
  Applied after local settings, so unspecified layout choices survive.
  Explicit font sizes win over automatic export scaling. A blank
  `plot.title` hides the title of the figure, not the headings of its
  panels. No global theme or options are changed.

- colors:

  A named character vector, with any of `observed`, `simulated`,
  `reference`, `baseline`, or `perturbed`. Observed covers measured
  series and the agreement and zero lines of comparisons; simulated
  covers points, ensemble summaries, monochrome members and ribbons;
  reference covers significance thresholds and the limit of reliable
  wavelet periods. Baseline and perturbed apply to the paired climate
  perturbation plots. Omitted roles retain each plot's original colors,
  which can differ between figures.

- ensemble_palette:

  Color vector for the realizations in `warm_annual_precip`,
  interpolated when there are more realizations than colors, or for the
  scenarios in
  [`plot_perturbation_ensemble()`](https://deltares-research.github.io/weathergenr/reference/plot_perturbation_ensemble.md).
  Omitted roles use each plot's default colors.

- power_palette:

  Color vector interpolated across log2 wavelet power. Omitted: the
  viridis C scale.

These are presentation settings only. YAML parsing and any
consumer-specific translation belong to the caller. Unknown fields and
color roles are errors.

## Saved diagnostics

[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md),
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)
and
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
save their diagnostics at fixed page sizes with 7 pt labels: 180 mm wide
or less. A page grows with its number of panels, so that panels and text
keep the same proportion. Figures of one type share their panel
proportions, and all figures share their line widths and point sizes.
The figures are the returned plots. Their captions are written to
`figure_captions.md` in the same folder, and also below each figure with
`plot_caption = TRUE`.

## Examples

``` r
p <- plot_wavelet_global_spectrum(1:4, rep(2, 4), c(1, 3, 2, 1))
export_weather_plot(p, tempfile(fileext = ".png"), width = 160, height = 100)
```
