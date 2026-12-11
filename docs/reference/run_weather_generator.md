# Run weathergenr end-to-end (generate and evaluate)

Top-level convenience wrapper that runs:
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
[`prepare_evaluation_data()`](https://deltares-research.github.io/weathergenr/reference/prepare_evaluation_data.md)
[`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)

All execution and evaluation settings are taken from `config`. Optional
logging writes console output to a timestamped file in `out_dir` while
continuing to display output on the console.

## Usage

``` r
run_weather_generator(
  obs_data,
  obs_grid,
  obs_dates,
  out_dir,
  config,
  eval_max_grids = 25L,
  log_messages = FALSE
)
```

## Arguments

- obs_data:

  Observed data (e.g. `ncdata$data`).

- obs_grid:

  Observed grid metadata (e.g. `ncdata$grid`).

- obs_dates:

  Observed dates (e.g. `ncdata$date`).

- out_dir:

  Character. Output directory.

- config:

  List. Full simulation/evaluation configuration. Entries are forwarded
  to
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)
  and
  [`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)
  under the same names, including `warm_filter_bounds`, `relax_order`,
  `variable_labels`, `plot_dpi`, `plot_device`, `plot_style` and
  `return_plots`. With `save_plots = FALSE, return_plots = TRUE`,
  generation diagnostics are in `gen_output$plots` and evaluation
  diagnostics are in `evaluation`, ready for
  [`export_weather_plot()`](https://deltares-research.github.io/weathergenr/reference/export_weather_plot.md).
  Presentation controls are not scientific parameters.
  `config$relax_priority` is the superseded spelling of
  `config$relax_order` and still works, with a warning. An entry that is
  absent (`NULL`) is not forwarded at all, so it falls back to the
  receiving function's default – only `vars` and `n_realizations` are
  required. A config therefore needs to name only what it wants to
  change.

- eval_max_grids:

  Integer. Maximum number of grids to evaluate.

- log_messages:

  Logical. If TRUE, save console output to `log_YYYYMMDD_HHMMSS.txt` in
  `out_dir`.

## Value

A list with components:

- `gen_output`: output of
  [`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md)

- `evaluation`: output of
  [`evaluate_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/evaluate_weather_generator.md)

- `log_path`: path to the log file (or NULL if `log_messages=FALSE`)
