# Create all diagnostic plots

Runs the full set of diagnostic plotting routines and returns a named
list of ggplot objects. Optionally saves plots to disk (delegated to the
individual plot exporters).

## Usage

``` r
create_all_diagnostic_plots(
  plot_data,
  plot_config,
  variables,
  show_title,
  save_plots,
  out_dir = NULL,
  output_dir = NULL,
  plot_style = NULL
)
```

## Arguments

- plot_data:

  List of precomputed diagnostic datasets produced by the evaluation
  pipeline.

- plot_config:

  List of plotting settings. Recognized entries are `dpi`, `device`,
  `plot_style`, `plot_caption` (draw the caption below each saved
  figure) and `wet_rule`, the wet-day definition as worded in the
  captions, such as `"precipitation above 1 mm/day"`, and
  `variable_labels`, names for the variables, named by variable. All are
  optional.

- variables:

  Character vector of variable names to loop over for monthly pattern
  plots.

- show_title:

  Logical; if `TRUE`, adds a title above each figure.

- save_plots:

  Logical; if `TRUE`, writes the figures and their captions to
  `out_dir`; see the Saved diagnostics section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).

- out_dir:

  Character; output directory for saved plots.

- output_dir:

  Deprecated. The former name of `out_dir`. Supplying it still works but
  warns; supplying both is an error.

- plot_style:

  Optional presentation list; see the Plot styles section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  Default NULL uses the package's design.

## Value

Named list of ggplot objects for all diagnostics created.

## Details

This helper expects the precomputed plot data returned by the evaluation
pipeline. It does not validate plot input structure beyond basic use in
downstream plotting.

## Examples

``` r
if (FALSE) { # \dontrun{
  plots <- create_all_diagnostic_plots(
    plot_data = plot_data,
    plot_config = list(dpi = 300),
    variables = c("precip", "temp"),
    show_title = FALSE,
    save_plots = FALSE,
    out_dir = NULL
  )
} # }
```
