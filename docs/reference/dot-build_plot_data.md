# Build data for plotting

Build data for plotting

## Usage

``` r
.build_plot_data(obs_results, sim_results, variables)
```

## Arguments

- obs_results:

  Output from
  [`.summarize_observed_data()`](https://deltares-research.github.io/weathergenr/reference/dot-summarize_observed_data.md).

- sim_results:

  Output from
  [`.summarize_simulated_data()`](https://deltares-research.github.io/weathergenr/reference/dot-summarize_simulated_data.md).

- variables:

  Character vector of variable names.

## Value

List of standardized data frames for diagnostic plots.
