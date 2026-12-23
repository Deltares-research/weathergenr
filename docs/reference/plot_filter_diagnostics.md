# Create diagnostic plots for filtered pool

Internal function used by filter_warm_pool() to create diagnostic plots.
Shows time series, relative differences in summary statistics (including
the driest and wettest means over 3 and 5 consecutive years), and
wavelet GWS comparisons. Differences in multi-year extremes also reflect
the length of the series: a longer simulation reaches further extremes
than a short record. The filter compares spectra only up to the longest
period the shorter series supports, which can be less than the figure
shows.

## Usage

``` r
plot_filter_diagnostics(
  obs_series,
  sim_series,
  pool,
  rel_diff_mean,
  rel_diff_sd,
  tail_metrics,
  power_period,
  power_obs,
  power_signif,
  wavelet_pars,
  wavelet_q = c(0, 1),
  plot_style = NULL,
  tail_p = c(0.2, 0.8)
)
```

## Arguments

- obs_series:

  Numeric vector of observed values

- sim_series:

  Numeric matrix of simulated values, years in rows. Its length may
  differ from `obs_series`.

- pool:

  Integer vector of pool indices

- rel_diff_mean:

  Relative differences in mean

- rel_diff_sd:

  Relative differences in SD

- tail_metrics:

  Tail metrics list

- power_period:

  Wavelet periods

- power_obs:

  Observed GWS

- power_signif:

  Significance curve, for display only. Pass the unmasked variant
  (`gws_signif_unmasked`); the COI-masked inference curve is NA wherever
  the cone of influence cannot support a test, which draws the threshold
  as a stub over the short periods instead of across the axis.

- wavelet_pars:

  Named list. Wavelet settings passed to analyze_wavelet_spectrum()
  (signif_level, noise_type, period_lower_limit, detrend).

- wavelet_q:

  Two probabilities, the quantiles of the simulated spectra that bound
  the shaded band. The default `c(0, 1)` is their full range.

- plot_style:

  Optional presentation list; see the Plot styles section of
  [`export_weather_plot`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  Default NULL uses the package's design.

- tail_p:

  Two probabilities, the observed quantiles that bound the lower and the
  upper tail in `tail_metrics`. Used in the caption only.

## Value

List of ggplot objects (timeseries, stats, wavelet_gws)
