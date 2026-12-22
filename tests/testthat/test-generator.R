# Functions tested (relative paths):
# - R/generator.R: generate_weather()
# - R/generator.R: run_weather_generator()

make_generator_inputs <- function() {
  set.seed(123)
  obs_dates <- seq.Date(as.Date("2000-01-01"), as.Date("2015-12-31"), by = "day")

  n <- length(obs_dates)
  precip <- 5 + sin(seq(0, 20 * pi, length.out = n)) + rnorm(n, sd = 0.5)
  temp <- 10 + cos(seq(0, 10 * pi, length.out = n)) + rnorm(n, sd = 0.3)

  obs_data <- list(data.frame(precip = precip, temp = temp))
  obs_grid <- data.frame(xind = 1, yind = 1, x = 0, y = 0)

  list(
    obs_data = obs_data,
    obs_grid = obs_grid,
    obs_dates = obs_dates,
    vars = c("precip", "temp")
  )
}

testthat::test_that("returning styled generation plots preserves scientific output and RNG", {
  inputs <- make_generator_inputs()
  out_dir <- tempfile("wgr-return-plots-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  args <- c(inputs, list(
    n_years = 16, n_realizations = 2, warm_pool_size = 10,
    year_start_month = 1, seed = 42,
    out_dir = out_dir, save_plots = FALSE, verbose = FALSE
  ))
  plain <- suppressWarnings(do.call(generate_weather, args))
  rng <- .Random.seed
  style <- list(colors = c(observed = "orange", simulated = "purple", reference = "green"),
                theme = ggplot2::theme(text = ggplot2::element_text(size = 9)))
  styled <- suppressWarnings(do.call(generate_weather, c(args, list(
    return_plots = TRUE, plot_style = style
  ))))
  testthat::expect_named(plain, c("resampled", "dates"))
  testthat::expect_identical(styled$resampled, plain$resampled)
  testthat::expect_identical(styled$dates, plain$dates)
  testthat::expect_identical(.Random.seed, rng)
  testthat::expect_named(styled$plots, c(
    "obs_power_spectra", "warm_annual_precip", "warm_annual_stats", "warm_annual_wavelet",
    "warm_annual_components"
  ))
  testthat::expect_length(list.files(out_dir, pattern = "\\.png$"), 0)
  testthat::expect_equal(styled$plots$obs_power_spectra[[2]]$theme$text$size, 9)
  for (p in styled$plots[-1]) testthat::expect_equal(p$theme$text$size, 9)
  testthat::expect_identical(
    styled$plots$warm_annual_precip$layers[[2]]$aes_params$colour, "orange"
  )
  # The observed and the filter spectra share their periods.
  observed <- attr(styled$plots$obs_power_spectra, "weathergenr_build")$args
  filter <- attr(styled$plots$warm_annual_wavelet, "weathergenr_build")$args
  testthat::expect_identical(filter$period, observed$period)
  testthat::expect_identical(filter$obs, observed$gws)
  testthat::expect_length(figure_captions(styled$plots), 5)
})

testthat::test_that("generate_weather returns expected structure quickly", {
  inputs <- make_generator_inputs()
  out_dir <- file.path(tempdir(), "weathergenr-generator")

  out <- suppressWarnings(generate_weather(
    obs_data = inputs$obs_data,
    obs_grid = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    vars = inputs$vars,
    n_years = 16,
    start_year = 2020,
    year_start_month = 1,
    n_realizations = 1,
    warm_var = "precip",
    warm_signif = 0.8,
    warm_pool_size = 3,
    wet_q = 0.3,
    extreme_q = 0.8,
    out_dir = out_dir,
    seed = 42,
    parallel = FALSE,
    verbose = FALSE
  ))

  testthat::expect_true(all(c("resampled", "dates") %in% names(out)))
  testthat::expect_s3_class(out$dates, "Date")
  testthat::expect_length(out$dates, 16 * 365)
  testthat::expect_true(is.data.frame(out$resampled))
  testthat::expect_equal(nrow(out$resampled), length(out$dates))
  testthat::expect_true(all(grepl("^rlz_", names(out$resampled))))
  testthat::expect_false(anyNA(out$resampled))
})

testthat::test_that("generate_weather validates wet/extreme thresholds", {
  inputs <- make_generator_inputs()

  testthat::expect_error(
    generate_weather(
      obs_data = inputs$obs_data,
      obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates,
      vars = inputs$vars,
      n_years = 16,
      start_year = 2020,
      year_start_month = 1,
      n_realizations = 1,
      warm_var = "precip",
      warm_signif = 0.8,
      warm_pool_size = 3,
      wet_q = 0.8,
      extreme_q = 0.8,
      out_dir = tempdir(),
      seed = 42,
      parallel = FALSE,
      verbose = FALSE
    ),
    "extreme_q must be greater than wet_q"
  )
})

testthat::test_that("generate_weather validates required daily variables", {
  inputs <- make_generator_inputs()

  testthat::expect_error(
    generate_weather(
      obs_data = inputs$obs_data,
      obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates,
      vars = "precip",
      n_years = 2,
      start_year = 2020,
      year_start_month = 1,
      n_realizations = 1,
      warm_var = "precip",
      warm_signif = 0.8,
      warm_pool_size = 3,
      wet_q = 0.3,
      extreme_q = 0.8,
      out_dir = tempdir(),
      seed = 42,
      parallel = FALSE,
      verbose = FALSE
    ),
    "vars must include 'precip' and 'temp' for daily disaggregation"
  )
})

# ==============================================================================
# run_weather_generator(): top-level orchestration
#
# The three downstream steps are mocked throughout. The point of these tests is
# the wiring -- validation, grid-ID derivation, argument threading, logging and
# sink hygiene -- not the numerics of generation, which the generate_weather()
# tests above and test-warm.R / test-resample.R already cover. Mocking also
# keeps this whole block well under a second.
# ==============================================================================

# Minimal well-formed stubs for the three steps run_weather_generator() calls.
# Each records the arguments it received into `calls` so a test can assert on
# what was threaded through.
.mock_run_steps <- function(calls) {
  sim_dates <- seq.Date(as.Date("2021-01-01"), by = "day", length.out = 4L)

  list(
    generate_weather = function(...) {
      calls$generate <- list(...)
      list(
        resampled = data.frame(rlz_1 = sim_dates),
        dates = sim_dates
      )
    },
    prepare_evaluation_data = function(...) {
      calls$prepare <- list(...)
      list(sim_data = list(), obs_data = list())
    },
    evaluate_weather_generator = function(...) {
      calls$evaluate <- list(...)
      structure(list(mocked = TRUE), class = "weather_assessment")
    }
  )
}

# Applies the stubs for the duration of the calling test.
.local_mock_run_steps <- function(calls, frame = parent.frame()) {
  m <- .mock_run_steps(calls)
  testthat::local_mocked_bindings(
    generate_weather           = m$generate_weather,
    prepare_evaluation_data    = m$prepare_evaluation_data,
    evaluate_weather_generator = m$evaluate_weather_generator,
    .env                       = frame
  )
  invisible(m)
}

.run_config <- function(...) {
  utils::modifyList(
    list(
      vars = c("precip", "temp"),
      n_realizations = 1L,
      n_years = 2,
      start_year = 2021,
      year_start_month = 1,
      warm_var = "precip",
      wet_q = 0.3,
      extreme_q = 0.8,
      parallel = FALSE,
      seed = 42,
      verbose = FALSE,
      save_plots = FALSE
    ),
    list(...)
  )
}

testthat::test_that("run wrapper forwards presentation controls independently of saving", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)
  style <- list(colors = c(observed = "orange"))
  run_weather_generator(inputs$obs_data, inputs$obs_grid, inputs$obs_dates,
    out_dir = tempdir(), config = .run_config(
      return_plots = TRUE, plot_style = style, save_plots = FALSE
    ))
  testthat::expect_true(calls$generate$return_plots)
  testthat::expect_false(calls$generate$save_plots)
  testthat::expect_false(calls$evaluate$save_plots)
  testthat::expect_identical(calls$generate$plot_style, style)
  testthat::expect_identical(calls$evaluate$plot_style, style)
})

testthat::test_that("run wrapper applies the parallel settings to generation and evaluation", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)
  run <- function(...) {
    run_weather_generator(inputs$obs_data, inputs$obs_grid, inputs$obs_dates,
      out_dir = tempdir(), config = .run_config(...))
  }

  run(parallel = TRUE, n_cores = 2L)
  for (step in c("generate", "evaluate")) {
    testthat::expect_true(calls[[step]]$parallel)
    testthat::expect_identical(calls[[step]]$n_cores, 2L)
  }

  run(parallel = FALSE)
  testthat::expect_false(calls$evaluate$parallel)
  testthat::expect_null(calls$evaluate$n_cores)
})

testthat::test_that("run_weather_generator rejects a malformed config", {
  inputs <- make_generator_inputs()

  args <- list(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = tempdir()
  )

  testthat::expect_error(
    do.call(run_weather_generator, c(args, list(config = "not-a-list"))),
    "'config' must be a list"
  )

  testthat::expect_error(
    do.call(run_weather_generator, c(args, list(config = list(n_realizations = 1L)))),
    "'config\\$vars' must be provided"
  )

  testthat::expect_error(
    do.call(
      run_weather_generator,
      c(args, list(config = list(vars = character(0), n_realizations = 1L)))
    ),
    "'config\\$vars' must be provided"
  )

  testthat::expect_error(
    do.call(
      run_weather_generator,
      c(args, list(config = list(vars = c("precip", "temp"))))
    ),
    "'config\\$n_realizations' must be provided"
  )
})

testthat::test_that("run_weather_generator returns generation and evaluation output", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  out <- run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = tempdir(),
    config    = .run_config()
  )

  testthat::expect_true(all(c("resampled", "dates") %in% names(out$gen_output)))
  testthat::expect_s3_class(out$evaluation, "weather_assessment")

  # log_messages defaults to FALSE, so no log is written and no sink is left open.
  #
  # Note the return shape here: `res$log_path <- NULL` *removes* the element
  # rather than storing a NULL, so with logging off the returned list carries
  # only two components. `out$log_path` is still NULL -- which is the contract
  # callers actually rely on -- but `names(out)` does not list it, unlike the
  # @return block, which describes log_path as a component that is NULL. This
  # test pins the behavior as it stands rather than asserting the docs.
  testthat::expect_named(out, c("gen_output", "evaluation"))
  testthat::expect_null(out$log_path)
  testthat::expect_identical(sink.number(), 0L)
})

testthat::test_that("run_weather_generator threads config and out_dir into generate_weather", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  out_dir <- file.path(tempdir(), "weathergenr-run-threading")
  config <- .run_config(n_realizations = 3L, seed = 7, wet_q = 0.25, extreme_q = 0.95)

  run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = out_dir,
    config    = config
  )

  gen <- calls$generate
  testthat::expect_identical(gen$vars, config$vars)
  testthat::expect_identical(gen$n_realizations, 3L)
  testthat::expect_identical(gen$seed, 7)
  testthat::expect_identical(gen$wet_q, 0.25)
  testthat::expect_identical(gen$extreme_q, 0.95)
  testthat::expect_identical(gen$warm_var, "precip")
  testthat::expect_false(gen$parallel)

  # out_dir is the function argument, not a config field
  testthat::expect_identical(gen$out_dir, out_dir)

  # eval_max_grids is likewise a function argument and reaches the evaluator
  testthat::expect_identical(calls$evaluate$eval_max_grids, 25L)
  testthat::expect_identical(calls$evaluate$n_realizations, 3L)
})

testthat::test_that("run_weather_generator omits absent config entries rather than passing NULL", {
  # The documented contract: "an entry that is absent (NULL) falls back to the
  # receiving function's default". Passing config$x directly does the opposite --
  # an absent entry becomes an explicit NULL that replaces the default and then
  # fails validation, so a minimal config died on
  # "dry_spell_factor must have length 12" instead of defaulting to rep(1, 12).
  #
  # Asserting on *absence from the forwarded call* rather than on the run
  # succeeding: that is the mechanism, and it holds for every argument at once.
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = file.path(tempdir(), "weathergenr-run-minimal"),
    config    = list(vars = c("precip", "temp"), n_realizations = 1L)
  )

  omitted <- c("dry_spell_factor", "wet_spell_factor", "wet_q", "extreme_q",
               "warm_var", "warm_signif", "warm_pool_size", "annual_knn_n", "n_components",
               "start_year", "year_start_month", "relax_order",
               "warm_filter_bounds", "n_years", "seed")
  for (nm in omitted) {
    testthat::expect_false(nm %in% names(calls$generate), info = nm)
  }

  # The third call is easy to miss -- it is the one that still failed after the
  # other two were fixed.
  testthat::expect_false("year_start_month" %in% names(calls$prepare))
  testthat::expect_false("wet_q" %in% names(calls$evaluate))

  # What the caller did supply still arrives.
  testthat::expect_identical(calls$generate$vars, c("precip", "temp"))
  testthat::expect_identical(calls$generate$n_realizations, 1L)

  # plot_dpi keeps its explicit default rather than being dropped, since both
  # halves of a run must agree on it.
  testthat::expect_identical(calls$generate$plot_dpi, 300)
  testthat::expect_identical(calls$evaluate$plot_dpi, 300)
})

testthat::test_that("run_weather_generator threads plot_dpi and plot_device into both halves", {
  # These reached the evaluator only, so the four figures generate_weather()
  # writes ignored the documented setting and used ggsave()'s own default. The
  # assertion is on both call records because forwarding to one and not the
  # other is exactly the state this fixes.
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  config <- .run_config(plot_dpi = 150, plot_device = grDevices::png)

  run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = file.path(tempdir(), "weathergenr-run-plotargs"),
    config    = config
  )

  testthat::expect_identical(calls$generate$plot_dpi, 150)
  testthat::expect_identical(calls$generate$plot_device, grDevices::png)
  testthat::expect_identical(calls$evaluate$plot_dpi, 150)
  testthat::expect_identical(calls$evaluate$plot_device, grDevices::png)
})

testthat::test_that("run_weather_generator passes verbose to the evaluation", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)
  verbose <- function(config) {
    run_weather_generator(obs_data = inputs$obs_data, obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates, out_dir = tempdir(), config = config)
    calls$evaluate$verbose
  }

  testthat::expect_true(verbose(.run_config(verbose = TRUE)))
  testthat::expect_false(verbose(.run_config(verbose = FALSE)))
  # Absent: quiet, like generate_weather().
  config <- .run_config()
  config$verbose <- NULL
  testthat::expect_false(verbose(config))
})

testthat::test_that("run_weather_generator sends wet_threshold to the evaluation only", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = file.path(tempdir(), "weathergenr-run-wet-threshold"),
    config    = .run_config(wet_threshold = 1)
  )

  testthat::expect_identical(calls$evaluate$wet_threshold, 1)
  testthat::expect_false("wet_threshold" %in% names(calls$generate))

  # Absent: the evaluation's own default. Set to NULL: the 'wet_q' quantile.
  run <- function(config) {
    run_weather_generator(obs_data = inputs$obs_data, obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates, out_dir = tempdir(), config = config)
    calls$evaluate
  }
  testthat::expect_false("wet_threshold" %in% names(run(.run_config())))
  config <- .run_config()
  config["wet_threshold"] <- list(NULL)
  evaluated <- run(config)
  testthat::expect_true("wet_threshold" %in% names(evaluated))
  testthat::expect_null(evaluated$wet_threshold)
})

testthat::test_that("run_weather_generator defaults plot_dpi to 300 for both halves", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  run_weather_generator(
    obs_data  = inputs$obs_data,
    obs_grid  = inputs$obs_grid,
    obs_dates = inputs$obs_dates,
    out_dir   = file.path(tempdir(), "weathergenr-run-plotargs-default"),
    config    = .run_config()
  )

  testthat::expect_identical(calls$generate$plot_dpi, 300)
  testthat::expect_null(calls$generate$plot_device)
  testthat::expect_identical(calls$evaluate$plot_dpi, 300)
})

testthat::test_that("run_weather_generator derives grid IDs from each supported obs_grid shape", {
  inputs <- make_generator_inputs()

  grid_id_for <- function(obs_grid) {
    calls <- new.env(parent = emptyenv())
    .local_mock_run_steps(calls)
    run_weather_generator(
      obs_data  = inputs$obs_data,
      obs_grid  = obs_grid,
      obs_dates = inputs$obs_dates,
      out_dir   = tempdir(),
      config    = .run_config()
    )
    calls$prepare$grid_ids
  }

  # explicit ids win, from a list or a data.frame
  testthat::expect_identical(grid_id_for(list(id = c(11L, 12L))), c(11L, 12L))
  testthat::expect_identical(
    grid_id_for(data.frame(id = c(5L, 6L), x = 0, y = 0)),
    c(5L, 6L)
  )

  # otherwise fall back to a row/coordinate sequence
  testthat::expect_identical(grid_id_for(data.frame(x = c(0, 1, 2), y = 0)), 1:3)
  testthat::expect_identical(grid_id_for(list(lon = c(0, 1), lat = c(0, 1))), 1:2)
})

testthat::test_that("run_weather_generator errors when grid IDs cannot be derived", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)

  testthat::expect_error(
    run_weather_generator(
      obs_data  = inputs$obs_data,
      obs_grid  = list(crs = "EPSG:4326"),
      obs_dates = inputs$obs_dates,
      out_dir   = tempdir(),
      config    = .run_config()
    ),
    "Unable to derive grid IDs"
  )
})

testthat::test_that("run_weather_generator writes and merges a log when log_messages = TRUE", {
  inputs <- make_generator_inputs()
  calls <- new.env(parent = emptyenv())
  m <- .mock_run_steps(calls)

  # Emit a message and a warning from inside the run so the merge path is covered
  testthat::local_mocked_bindings(
    generate_weather = function(...) {
      message("mock-generator-message")
      warning("mock-generator-warning", call. = FALSE)
      m$generate_weather(...)
    },
    prepare_evaluation_data    = m$prepare_evaluation_data,
    evaluate_weather_generator = m$evaluate_weather_generator
  )

  # out_dir deliberately does not exist yet: run_weather_generator must create it
  out_dir <- file.path(tempdir(), "weathergenr-run-log")
  unlink(out_dir, recursive = TRUE)
  testthat::expect_false(dir.exists(out_dir))

  on.exit(
    {
      while (sink.number() > 0) sink(NULL)
      unlink(out_dir, recursive = TRUE)
    },
    add = TRUE
  )

  # Both are suppressed only at the console: run_weather_generator's calling
  # handlers deliberately do not muffle, so the message and warning still reach
  # the capture file before these outer suppressors swallow them.
  out <- suppressMessages(suppressWarnings(
    run_weather_generator(
      obs_data     = inputs$obs_data,
      obs_grid     = inputs$obs_grid,
      obs_dates    = inputs$obs_dates,
      out_dir      = out_dir,
      config       = .run_config(),
      log_messages = TRUE
    )
  ))

  testthat::expect_true(dir.exists(out_dir))
  testthat::expect_type(out$log_path, "character")
  testthat::expect_true(file.exists(out$log_path))
  testthat::expect_match(basename(out$log_path), "^log_[0-9]{8}_[0-9]{6}\\.txt$")

  log_lines <- readLines(out$log_path, warn = FALSE)
  testthat::expect_true(any(grepl("weathergenr run log", log_lines, fixed = TRUE)))

  # messages and warnings are merged in from the separate capture file...
  testthat::expect_true(any(grepl("mock-generator-message", log_lines, fixed = TRUE)))
  testthat::expect_true(any(grepl("mock-generator-warning", log_lines, fixed = TRUE)))

  # ...and the temporary capture file is cleaned up afterwards
  testthat::expect_length(list.files(out_dir, pattern = "_messages\\.txt$"), 0L)

  # the sink stack must be unwound even though logging was enabled
  testthat::expect_identical(sink.number(), 0L)
})

# ==============================================================================
# Renamed arguments (2.0.0)
# ==============================================================================

# out_dir/output_dir and relax_order/relax_priority were each one concept under
# two names across a boundary the value is forwarded over. The old spellings
# still work, with a warning, and supplying both is an error rather than a
# silent choice between them.

test_that("generate_weather() accepts relax_priority with a deprecation warning", {
  inputs <- make_generator_inputs()

  expect_warning(
    out <- generate_weather(
      obs_data = inputs$obs_data, obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates, vars = c("precip", "temp"),
      n_realizations = 1L, warm_pool_size = 200L,
      out_dir = tempdir(), seed = 1L, verbose = FALSE, save_plots = FALSE,
      relax_priority = c("mean", "sd", "tail_low", "tail_high", "wavelet")
    ),
    "relax_priority.*deprecated"
  )
  expect_true(is.list(out))
})

test_that("supplying both relax_order and relax_priority is an error", {
  inputs <- make_generator_inputs()

  expect_error(
    generate_weather(
      obs_data = inputs$obs_data, obs_grid = inputs$obs_grid,
      obs_dates = inputs$obs_dates, vars = c("precip", "temp"),
      n_realizations = 1L, out_dir = tempdir(), verbose = FALSE,
      save_plots = FALSE,
      relax_order    = c("mean", "sd", "tail_low", "tail_high", "wavelet"),
      relax_priority = c("wavelet", "sd", "tail_low", "tail_high", "mean")
    ),
    "Both 'relax_order' and 'relax_priority'"
  )
})

test_that("run_weather_generator() resolves config$relax_priority", {
  expect_warning(
    resolved <- .resolve_renamed_arg(
      new = NULL, old = c("mean", "sd", "tail_low", "tail_high", "wavelet"),
      new_name = "config$relax_order", old_name = "config$relax_priority",
      new_supplied = FALSE, old_supplied = TRUE
    ),
    "config[$]relax_priority.*deprecated"
  )
  expect_identical(resolved[1], "mean")
})

test_that("the renamed-argument helper resolves on suppliedness, not on value", {
  # An explicit NULL under the new name is a choice, not an absence, so it must
  # win over a value carried under the old one.
  expect_null(
    .resolve_renamed_arg(
      new = NULL, old = "stale",
      new_name = "out_dir", old_name = "output_dir",
      new_supplied = TRUE, old_supplied = FALSE
    )
  )

  # Neither supplied: the new default passes through untouched, no warning.
  expect_silent(
    val <- .resolve_renamed_arg(
      new = "default", old = NULL,
      new_name = "out_dir", old_name = "output_dir",
      new_supplied = FALSE, old_supplied = FALSE
    )
  )
  expect_identical(val, "default")
})

test_that("generation, resampling and evaluation share the default wet_q", {
  expect_identical(formals(generate_weather)$wet_q, 0.2)
  expect_identical(formals(resample_weather_dates)$wet_q, 0.2)
  expect_identical(formals(evaluate_weather_generator)$wet_q, 0.2)
})

# ==============================================================================
# obs_period: restricting the observed years
# ==============================================================================

# 32 years from 1 July 1999, so there are years to cut at both ends.
make_long_inputs <- function() {
  inputs <- make_generator_inputs()
  inputs$obs_data <- lapply(inputs$obs_data, function(x) rbind(x, x))
  inputs$obs_dates <- seq(as.Date("1999-07-01"), by = "day", length.out = nrow(inputs$obs_data[[1]]))
  inputs
}

testthat::test_that("generate_weather() with obs_period equals passing only those years", {
  inputs <- make_long_inputs()
  run <- function(x, ...) {
    suppressWarnings(generate_weather(
      x$obs_data, x$obs_grid, x$obs_dates, x$vars,
      n_realizations = 1, warm_pool_size = 10, seed = 42,
      out_dir = tempdir(), save_plots = FALSE, ...
    ))
  }
  years <- c(2003, 2019)
  for (month in c(1, 10)) {
    first <- as.Date(sprintf("%d-%02d-01", years[1] - (month > 1), month))
    last <- as.Date(sprintf("%d-%02d-01", years[2] + (month == 1), month)) - 1
    keep <- inputs$obs_dates >= first & inputs$obs_dates <= last
    manual <- inputs
    manual$obs_dates <- inputs$obs_dates[keep]
    manual$obs_data <- lapply(inputs$obs_data, function(x) x[keep, , drop = FALSE])

    out <- run(inputs, obs_period = years, year_start_month = month)
    testthat::expect_identical(out, run(manual, year_start_month = month))
    testthat::expect_length(out$dates, 17 * 365)
    testthat::expect_true(all(out$resampled$rlz_1 >= first & out$resampled$rlz_1 <= last))
  }
})

testthat::test_that("obs_period rejects malformed, incomplete and short periods", {
  inputs <- make_generator_inputs()
  subset_years <- function(period, month = 1) {
    .subset_obs_period(inputs$obs_data, inputs$obs_dates, period, month)
  }
  for (bad in list(2005, c(2010, 2005), c(2001.5, 2010), c(NA, 2010), c("2001", "2010"))) {
    testthat::expect_error(subset_years(bad), "must be two whole years")
  }
  testthat::expect_error(subset_years(c(2001, 2015)), "at least 16 years, not 15")
  testthat::expect_length(subset_years(c(2000, 2015))$dates, length(inputs$obs_dates))
  testthat::expect_error(subset_years(c(1998, 2005)), "complete observations: 1998, 1999\\.")
  # Water year 2000 starts in October 1999, before the observations.
  testthat::expect_error(subset_years(c(2000, 2005), 10), "complete observations: 2000\\.")

  gap <- inputs$obs_dates != as.Date("2003-06-15")
  testthat::expect_error(
    .subset_obs_period(
      lapply(inputs$obs_data, function(x) x[gap, ]), inputs$obs_dates[gap], c(2001, 2005)
    ),
    "complete observations: 2003\\."
  )
})

testthat::test_that("run_weather_generator() generates and evaluates on the same obs_period", {
  inputs <- make_long_inputs()
  calls <- new.env(parent = emptyenv())
  .local_mock_run_steps(calls)
  run <- function(config) {
    run_weather_generator(
      inputs$obs_data, inputs$obs_grid, inputs$obs_dates,
      out_dir = tempdir(), config = config
    )
  }

  run(.run_config(obs_period = c(2003, 2019)))
  expected <- seq(as.Date("2003-01-01"), as.Date("2019-12-31"), by = "day")
  testthat::expect_identical(calls$generate$obs_dates, expected)
  testthat::expect_identical(calls$prepare$obs_dates, expected)
  testthat::expect_identical(calls$prepare$obs_data, calls$generate$obs_data)
  testthat::expect_identical(nrow(calls$generate$obs_data[[1]]), length(expected))

  run(.run_config())
  testthat::expect_identical(calls$prepare$obs_dates, inputs$obs_dates)
})

.toy_annual_cells <- function() {
  set.seed(7)
  wyear <- rep(2001:2020, each = 10)
  year_signal <- matrix(rnorm(20 * 4), 20)[wyear - 2000, ]
  lapply(1:4, function(k) data.frame(precip = 5 + k * year_signal[, k] + year_signal[, 1]))
}

testthat::test_that(".annual_components returns scores that rebuild the area average", {
  cells <- .toy_annual_cells()
  wyear <- rep(2001:2020, each = 10)
  pc <- .annual_components(cells, seq_along(wyear), wyear, "precip", 10)

  annual <- sapply(cells, function(x) tapply(x$precip, wyear, mean))
  testthat::expect_equal(dim(pc$scores), c(20L, 4L))
  testthat::expect_equal(as.numeric(pc$area_mean + pc$scores %*% pc$area_weights), unname(rowMeans(annual)))
  testthat::expect_equal(sum(pc$share), 1)
  testthat::expect_equal(pc$correlation, unname(stats::cor(annual, pc$scores)))
  testthat::expect_equal(abs(pc$scores), abs(stats::prcomp(annual, scale. = TRUE)$x), ignore_attr = TRUE)
})

testthat::test_that(".annual_components drops what carries no variance", {
  cells <- .toy_annual_cells()
  wyear <- rep(2001:2020, each = 10)
  days <- seq_along(wyear)
  n_pc <- function(x, n = 3) ncol(.annual_components(x, days, wyear, "precip", n)$scores)

  testthat::expect_identical(n_pc(cells), 3L)
  testthat::expect_identical(n_pc(cells[1]), 1L)
  testthat::expect_identical(n_pc(cells[c(1, 1, 1)]), 1L)

  dry <- data.frame(precip = rep(0, length(wyear)))
  with_dry <- .annual_components(c(cells, list(dry)), days, wyear, "precip", 4)
  testthat::expect_true(all(is.na(with_dry$correlation[5, ])))
  testthat::expect_equal(with_dry$scores, .annual_components(cells, days, wyear, "precip", 4)$scores)
  testthat::expect_error(.annual_components(list(dry), days, wyear, "precip", 3), "no variability to simulate")
})

testthat::test_that("generate_weather() uses and validates n_components", {
  inputs <- make_generator_inputs()
  cell <- inputs$obs_data[[1]]
  set.seed(8)
  year <- as.integer(format(inputs$obs_dates, "%Y")) - 1999L
  other <- function() transform(cell, precip = precip + rnorm(16)[year])
  inputs$obs_data <- list(cell, other(), other(), other())
  inputs$obs_grid <- data.frame(xind = 1:4, yind = 1, x = 1:4, y = 0)
  run <- function(...) suppressWarnings(do.call(generate_weather, c(inputs, list(
    n_years = 16, n_realizations = 2, warm_pool_size = 50, seed = 42,
    out_dir = tempfile("wgr-pc-"), save_plots = FALSE, ...))))

  default <- run()
  testthat::expect_identical(run(n_components = 3), default)
  testthat::expect_false(identical(run(n_components = 1), default))
  testthat::expect_identical(run(n_components = 4), run(n_components = 9))
  testthat::expect_error(run(n_components = -1), "n_components must be 0 or a positive integer")

  # 0 leaves out the components: the annual model runs on the area average
  area <- rowMeans(sapply(inputs$obs_data, `[[`, "precip"))
  args <- NULL
  testthat::local_mocked_bindings(simulate_warm = function(components, ...) {
    args <<- c(args, list(rowSums(components)))
    matrix(rnorm(16 * 50), 16)
  })
  plots <- run(n_components = 0, return_plots = TRUE)$plots
  noleap <- format(inputs$obs_dates, "%m-%d") != "02-29"
  annual <- tapply(area[noleap], year[noleap], mean)
  testthat::expect_length(args, 1)
  testthat::expect_equal(args[[1]], as.numeric(annual - mean(annual)))
  testthat::expect_false("warm_annual_components" %in% names(plots))
})

testthat::test_that("the log of generate_weather() starts with the package version", {
  log <- testthat::capture_messages(suppressWarnings(do.call(generate_weather, c(make_generator_inputs(), list(
    n_years = 16, n_realizations = 1, warm_pool_size = 10, seed = 42,
    out_dir = tempfile("wgr-log-"), save_plots = FALSE, verbose = TRUE)))))
  testthat::expect_match(log[1], "init - Starting weathergenr v[0-9.]+ \\(.+\\) in sequential mode")
})

testthat::test_that("the log reports every annual component", {
  inputs <- make_generator_inputs()
  set.seed(9)
  year <- as.integer(format(inputs$obs_dates, "%Y")) - 1999L
  inputs$obs_data <- lapply(1:4, function(i) transform(inputs$obs_data[[1]], precip = precip + rnorm(16)[year]))
  inputs$obs_grid <- data.frame(xind = 1:4, yind = 1, x = 1:4, y = 0)
  log <- testthat::capture_messages(suppressWarnings(do.call(generate_weather, c(inputs, list(
    n_years = 16, n_realizations = 1, warm_pool_size = 20, seed = 42,
    out_dir = tempfile("wgr-log-"), save_plots = FALSE, verbose = TRUE)))))
  testthat::expect_length(grep("Area average - Significant periods", log), 1)
  # The components are derived before WARM simulates them
  steps <- vapply(c("Principal components \\(PCs\\) of annual precip: 3, explaining", "WARM simulation: 20 candidate series per PC",
                    "PC 1/3 - Significant periods"), function(step) grep(step, log)[1L], integer(1))
  testthat::expect_false(is.unsorted(steps, na.rm = FALSE))
  for (q in 1:3) {
    testthat::expect_length(grep(paste0("warm - PC ", q, "/3 - Significant periods"), log), 1)
    testthat::expect_length(grep(paste0("filter - PC ", q, "/3 - .* of 20 series pass; 1 selected"), log), 1)
  }
  # No internal steps, and nothing is reported twice
  testthat::expect_length(grep("decorrelated|matched to the observations", log), 0)
  testthat::expect_false(any(duplicated(sub("^[0-9:]+ - ", "", log))))
})
