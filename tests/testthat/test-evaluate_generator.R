# ==============================================================================
# Tests for evaluate_weather_generator()
# ==============================================================================
# Functions under test:
# - R/evaluate_generator.R: evaluate_weather_generator()
# - R/evaluate_generator_plots.R: create_all_diagnostic_plots(), generate_symmetric_dummy_points()
#
# Objective: keep unit coverage while preventing CI/runtime termination.
# Strategy:
#   - Keep validation tests "real" (no mocks) since they exit early and are fast.
#   - For tests that require a successful full run, mock the expensive internals:
#       * .summarize_observed_data()
#       * .summarize_simulated_data()
#       * .build_plot_data()
#       * create_all_diagnostic_plots()
#       * .summarize_realization_fit()
#     This preserves return structure, class, attributes, and key behaviors
#     (subsampling, leap-day handling, seed determinism), without correlation/plot cost.
# ==============================================================================

# ------------------------------------------------------------------------------
# Helper: Create synthetic grid data frame
# ------------------------------------------------------------------------------

library(testthat)

# Ensure package namespace is available when this file is run directly
# (e.g., testthat::test_file()) without the normal testthat package loader.
if (!"weathergenr" %in% loadedNamespaces()) {
  testthat::skip_if_not_installed("pkgload")
  pkgload::load_all(path = testthat::test_path("../.."), quiet = TRUE, export_all = FALSE)
}


make_test_grid_df <- function(dates, id_shift = 0) {

  n <- length(dates)
  data.frame(
    date = dates,
    precip = rgamma(n, shape = 2, scale = 2) + id_shift * 0.1,
    temp = rnorm(n, mean = 10 + id_shift, sd = 3)
  )
}

# ------------------------------------------------------------------------------
# Helper: Apply fast mocks for successful-run tests
# ------------------------------------------------------------------------------

.with_fast_eval_mocks <- function(code) {

  # Minimal ggplot object generator (fast, stable)
  .p <- function() ggplot2::ggplot() + ggplot2::geom_blank()

  # Minimal plot list (must include keys used in tests)
  .mock_create_all_diagnostic_plots <- function(plot_data, plot_config, variables,
                                                show_title, save_plots, out_dir) {
    plots <- list(
      daily_mean = .p(),
      daily_sd = .p(),
      annual_precip = .p()
    )
    plots
  }

  # Minimal observed results structure used downstream
  .mock_summarize_observed_data <- function(daily_obs, variables, grid_count,
                                            wet_quantile, extreme_quantile,
                                            year_start_month = 1L,
                                            wet_threshold = NULL) {

    # thresholds table used by .summarize_simulated_data()
    mc_thresholds <- dplyr::tibble(
      id = 1L,
      mon = 1L,
      wet.th = 0,
      extreme.th = 0
    )

    # minimal long tables used by .summarize_realization_fit() (but we mock that too)
    empty_tbl <- dplyr::tibble()

    list(
      data = empty_tbl,
      datemat = empty_tbl,
      mc_thresholds = mc_thresholds,
      stats.season = empty_tbl,
      stats.mon.aavg = empty_tbl,
      stats.annual.aavg = empty_tbl,
      wetdry = empty_tbl,
      cor = empty_tbl,
      cor.cond = empty_tbl
    )
  }

  # Minimal simulated results structure
  .mock_summarize_simulated_data <- function(daily_sim, n_realizations, variables, mc_thresholds,
                                             year_start_month = 1L,
                                             parallel = FALSE, n_cores = NULL, seed = NULL) {

    empty_tbl <- dplyr::tibble()

    list(
      stats.season = empty_tbl,
      stats.mon.aavg = empty_tbl,
      stats.annual.aavg = empty_tbl,
      cor = empty_tbl,
      wetdry = empty_tbl,
      cor.cond = empty_tbl
    )
  }

  # Minimal plot_data structure; create_all_diagnostic_plots is mocked anyway
  .mock_build_plot_data <- function(obs_results, sim_results, variables) {
    list()
  }

  # Deterministic, minimal fit summary required by tests
  .mock_summarize_realization_fit <- function(obs_results, sim_results, variables) {
    dplyr::tibble(
      rlz = 1L,
      rank = 1L,
      overall_score = 0
    )
  }

  testthat::local_mocked_bindings(
    create_all_diagnostic_plots = .mock_create_all_diagnostic_plots,
    .summarize_observed_data = .mock_summarize_observed_data,
    .summarize_simulated_data = .mock_summarize_simulated_data,
    .build_plot_data = .mock_build_plot_data,
    .summarize_realization_fit = .mock_summarize_realization_fit
  )

  force(code)
}

# ==============================================================================
# TEST: Basic output structure and class
# ==============================================================================

testthat::test_that("evaluate_weather_generator returns weather_assessment with expected structure", {

  .with_fast_eval_mocks({

    set.seed(123)

    # Create observed dates (3 full years, no leap days)
    obs_dates <- seq.Date(as.Date("2001-01-01"), as.Date("2003-12-31"), by = "day")
    obs_dates <- obs_dates[format(obs_dates, "%m-%d") != "02-29"]

    # Create simulated dates (3 full years, no leap days)
    sim_dates <- seq.Date(as.Date("2011-01-01"), as.Date("2013-12-31"), by = "day")
    sim_dates <- sim_dates[format(sim_dates, "%m-%d") != "02-29"]

    n_grid <- 3
    n_realizations <- 2

    # Build observed data list (one data.frame per grid cell)
    daily_obs <- lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(obs_dates, id_shift = i)
    })

    # Build simulated data list (outer: realizations, inner: grid cells)
    daily_sim <- lapply(seq_len(n_realizations), function(r) {
      lapply(seq_len(n_grid), function(i) {
        make_test_grid_df(sim_dates, id_shift = i + r)
      })
    })

    # Run evaluation
    out <- evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = n_realizations,
      wet_q = 0.2,
      extreme_q = 0.8,
      out_dir = NULL,
      save_plots = FALSE,
      show_title = FALSE,
      eval_max_grids = 25,
      verbose = FALSE
    )

    # Check class
    testthat::expect_s3_class(out, "weather_assessment")
    testthat::expect_true(is.list(out))
    testthat::expect_true(length(out) > 0)

    # Check expected plot elements exist and are ggplot objects
    testthat::expect_true(inherits(out$daily_mean, "ggplot"))
    testthat::expect_true(inherits(out$daily_sd, "ggplot"))
    testthat::expect_true(inherits(out$annual_precip, "ggplot"))

    # Check fit_summary attribute
    fit_summary <- attr(out, "fit_summary")
    testthat::expect_true(is.data.frame(fit_summary))
    testthat::expect_true(all(c("rlz", "rank", "overall_score") %in% names(fit_summary)))

    # Check metadata attribute
    metadata <- attr(out, "metadata")
    testthat::expect_true(is.list(metadata))
    testthat::expect_equal(metadata$n_grids, n_grid)
    testthat::expect_equal(metadata$n_realizations, n_realizations)
    testthat::expect_equal(metadata$variables, c("precip", "temp"))
    testthat::expect_true(inherits(metadata$assessment_date, "Date"))
  })
})

# ==============================================================================
# TEST: Grid subsampling when exceeding eval_max_grids
# ==============================================================================

testthat::test_that("evaluate_weather_generator subsamples grids when exceeding eval_max_grids", {

  .with_fast_eval_mocks({

    set.seed(999)

    # Create dates (2 full years, no leap days)
    dates_obs <- seq.Date(as.Date("2001-01-01"), as.Date("2002-12-31"), by = "day")
    dates_obs <- dates_obs[format(dates_obs, "%m-%d") != "02-29"]

    dates_sim <- seq.Date(as.Date("2011-01-01"), as.Date("2012-12-31"), by = "day")
    dates_sim <- dates_sim[format(dates_sim, "%m-%d") != "02-29"]

    n_grid <- 10
    eval_max_grids <- 4
    n_realizations <- 2

    daily_obs <- lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(dates_obs, id_shift = i)
    })

    daily_sim <- lapply(seq_len(n_realizations), function(r) {
      lapply(seq_len(n_grid), function(i) {
        make_test_grid_df(dates_sim, id_shift = i + r)
      })
    })

    out <- evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = n_realizations,
      out_dir = NULL,
      save_plots = FALSE,
      show_title = FALSE,
      eval_max_grids = eval_max_grids,
      verbose = FALSE
    )

    # Check that grid count was reduced
    metadata <- attr(out, "metadata")
    testthat::expect_equal(metadata$n_grids, eval_max_grids)
  })
})

# ==============================================================================
# TEST: Input validation - quantile parameters
# ==============================================================================

testthat::test_that("evaluate_weather_generator validates quantile parameters", {

  dates <- seq.Date(as.Date("2001-01-01"), as.Date("2002-12-31"), by = "day")
  dates <- dates[format(dates, "%m-%d") != "02-29"]

  df <- data.frame(
    date = dates,
    precip = rep(1, length(dates)),
    temp = rep(10, length(dates))
  )

  daily_obs <- list(df, df)
  daily_sim <- list(list(df, df))

  # extreme_q must be greater than wet_q
  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      wet_q = 0.9,
      extreme_q = 0.8,
      verbose = FALSE
    ),
    "extreme_q"
  )

  # wet_q = 0 is invalid (must be strictly between 0 and 1)
  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      wet_q = 0,
      extreme_q = 0.8,
      verbose = FALSE
    ),
    "wet_q"
  )

  # extreme_q = 1 is invalid (must be strictly between 0 and 1)
  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      wet_q = 0.2,
      extreme_q = 1,
      verbose = FALSE
    ),
    "extreme_q"
  )

  # NA values should error
  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      wet_q = NA_real_,
      extreme_q = 0.8,
      verbose = FALSE
    ),
    "wet_q"
  )

  # wet_threshold is an amount: one finite positive number, or NULL
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
    testthat::expect_error(
      evaluate_weather_generator(
        daily_sim = daily_sim,
        daily_obs = daily_obs,
        vars = c("precip", "temp"),
        n_realizations = 1,
        wet_threshold = bad,
        verbose = FALSE
      ),
      "wet_threshold"
    )
  }
})

# ==============================================================================
# TEST: Input validation - parallel options
# ==============================================================================

testthat::test_that("evaluate_weather_generator validates parallel arguments", {

  dates <- seq.Date(as.Date("2001-01-01"), as.Date("2002-12-31"), by = "day")
  dates <- dates[format(dates, "%m-%d") != "02-29"]

  df <- data.frame(
    date = dates,
    precip = rep(1, length(dates)),
    temp = rep(10, length(dates))
  )

  daily_obs <- list(df, df)
  daily_sim <- list(list(df, df))

  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      parallel = "yes",
      verbose = FALSE
    ),
    "parallel"
  )

  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      parallel = TRUE,
      n_cores = 0,
      verbose = FALSE
    ),
    "n_cores"
  )
})

# ==============================================================================
# TEST: Input validation - daily_sim length must match n_realizations
# ==============================================================================

testthat::test_that("evaluate_weather_generator validates daily_sim length", {

  dates <- seq.Date(as.Date("2001-01-01"), as.Date("2002-12-31"), by = "day")
  dates <- dates[format(dates, "%m-%d") != "02-29"]

  df <- data.frame(
    date = dates,
    precip = rep(1, length(dates)),
    temp = rep(10, length(dates))
  )

  daily_obs <- list(df, df)
  daily_sim <- list(list(df, df))  # Only 1 realization

  # Claiming n_realizations = 2 but providing only 1 should error
  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 2,
      verbose = FALSE
    ),
    "daily_sim"
  )
})

# ==============================================================================
# TEST: Input validation - date column required
# ==============================================================================

testthat::test_that("evaluate_weather_generator requires date column in data", {

  dates <- seq.Date(as.Date("2001-01-01"), as.Date("2001-12-31"), by = "day")
  dates <- dates[format(dates, "%m-%d") != "02-29"]

  # Data frame missing date column
  df_no_date <- data.frame(
    precip = rep(1, length(dates)),
    temp = rep(10, length(dates))
  )

  # Data frame with date column
  df_with_date <- data.frame(
    date = dates,
    precip = rep(1, length(dates)),
    temp = rep(10, length(dates))
  )

  # daily_obs missing date column
  daily_obs <- list(df_no_date, df_with_date)
  daily_sim <- list(list(df_with_date, df_with_date))

  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      verbose = FALSE
    ),
    "date"
  )

  # daily_sim missing date column
  daily_obs <- list(df_with_date, df_with_date)
  daily_sim <- list(list(df_no_date, df_with_date))

  testthat::expect_error(
    evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = 1,
      verbose = FALSE
    ),
    "date"
  )
})

# ==============================================================================
# TEST: Leap day handling via period standardization
# ==============================================================================

testthat::test_that("evaluate_weather_generator handles leap days without error", {

  .with_fast_eval_mocks({

    set.seed(202)

    # Create dates that include leap days (Feb 29)
    # Year 2000 and 2004 are leap years
    obs_dates <- seq.Date(as.Date("2000-01-01"), as.Date("2002-12-31"), by = "day")
    sim_dates <- seq.Date(as.Date("2012-01-01"), as.Date("2014-12-31"), by = "day")

    n_grid <- 2
    n_realizations <- 2

    daily_obs <- lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(obs_dates, id_shift = i)
    })

    daily_sim <- lapply(seq_len(n_realizations), function(r) {
      lapply(seq_len(n_grid), function(i) {
        make_test_grid_df(sim_dates, id_shift = i + r)
      })
    })

    # Should handle leap days gracefully via internal standardization
    out <- evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = n_realizations,
      out_dir = NULL,
      save_plots = FALSE,
      show_title = FALSE,
      verbose = FALSE
    )

    testthat::expect_s3_class(out, "weather_assessment")
    testthat::expect_true(inherits(out$daily_mean, "ggplot"))
  })
})

# ==============================================================================
# TEST: Reproducibility with seed
# ==============================================================================

testthat::test_that("evaluate_weather_generator produces reproducible results with seed", {

  .with_fast_eval_mocks({

    set.seed(42)

    # Create dates (2 full years, no leap days)
    obs_dates <- seq.Date(as.Date("2001-01-01"), as.Date("2002-12-31"), by = "day")
    obs_dates <- obs_dates[format(obs_dates, "%m-%d") != "02-29"]

    sim_dates <- seq.Date(as.Date("2011-01-01"), as.Date("2012-12-31"), by = "day")
    sim_dates <- sim_dates[format(sim_dates, "%m-%d") != "02-29"]

    n_grid <- 5
    n_realizations <- 2
    eval_max_grids <- 3

    # Create data with enough grids to trigger subsampling
    daily_obs <- lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(obs_dates, id_shift = i)
    })

    daily_sim <- lapply(seq_len(n_realizations), function(r) {
      lapply(seq_len(n_grid), function(i) {
        make_test_grid_df(sim_dates, id_shift = i + r)
      })
    })

    # Run twice with same seed
    out1 <- evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = n_realizations,
      eval_max_grids = eval_max_grids,
      seed = 12345,
      out_dir = NULL,
      save_plots = FALSE,
      verbose = FALSE
    )

    out2 <- evaluate_weather_generator(
      daily_sim = daily_sim,
      daily_obs = daily_obs,
      vars = c("precip", "temp"),
      n_realizations = n_realizations,
      eval_max_grids = eval_max_grids,
      seed = 12345,
      out_dir = NULL,
      save_plots = FALSE,
      verbose = FALSE
    )

    # Metadata should be identical
    meta1 <- attr(out1, "metadata")
    meta2 <- attr(out2, "metadata")

    testthat::expect_equal(meta1$n_grids, meta2$n_grids)
    testthat::expect_equal(meta1$n_realizations, meta2$n_realizations)

    # Fit summaries should be identical
    fit1 <- attr(out1, "fit_summary")
    fit2 <- attr(out2, "fit_summary")

    testthat::expect_equal(fit1, fit2)
  })
})


# Small but complete input for create_all_diagnostic_plots().
make_plot_data <- function(n_realizations = 2, variables = c("precip", "temp")) {
  with_values <- function(d, observed) {
    d$Observed <- observed
    d$Simulated <- observed * (1 + (d$rlz - 1.5) / 50)
    d
  }
  grid <- function(...) expand.grid(..., stringsAsFactors = FALSE)
  rlz <- seq_len(n_realizations)
  daily <- grid(rlz = rlz, id = 1:2, mon = 1:3, variable = variables, stat = c("mean", "sd"))
  days <- rbind(
    grid(rlz = rlz, id = 1:2, mon = 1:3, rank = NA, stat = c("Dry", "Wet", "Very wet"),
         type = "days"),
    grid(rlz = rlz, id = 1:2, mon = 1:3, rank = NA, stat = c("Dry", "Wet"), type = "spells"),
    grid(rlz = rlz, id = NA, mon = NA, rank = 1:4, stat = c("Dry", "Wet"), type = "longest"))
  cross <- grid(rlz = rlz, id1 = 1, id2 = 2:3, variable1 = variables)
  cross$variable2 <- cross$variable1
  inter <- grid(rlz = rlz, id1 = 1:2, variable1 = "precip", variable2 = "temp")
  inter$id2 <- inter$id1
  conditional <- rbind(cbind(inter, regime = "all"), cbind(inter, regime = "dry"),
                       cbind(inter, regime = "wet"))
  monthly <- grid(rlz = rlz, year = 1:4, mon = 1:12, variable = variables,
                  stat = c("mean", "sd", "skewness"))
  monthly <- with_values(monthly, monthly$mon + monthly$year / 10)
  annual <- grid(rlz = rlz, year = 1:4, variable = "precip", stat = "mean")
  annual <- with_values(annual, 2 + annual$year %% 3)
  observed <- function(d) d[d$rlz == 1, setdiff(names(d), c("rlz", "Simulated"))]
  simulated <- function(d) d[setdiff(names(d), "Observed")]
  list(
    daily_stats_season = with_values(daily, daily$mon + daily$id / 10),
    stats_wetdry = with_values(days, 3 + ifelse(is.na(days$mon), days$rank, days$mon)),
    stats_crosscor = with_values(cross, cross$id2 / 5),
    stats_intercor = with_values(inter, inter$id1 / 5),
    stats_precip_cor_cond = with_values(conditional, conditional$id1 / 5),
    stats_mon_aavg_sim = simulated(monthly), stats_mon_aavg_obs = observed(monthly),
    stats_annual_aavg_sim = simulated(annual), stats_annual_aavg_obs = observed(annual)
  )
}

test_that("create_all_diagnostic_plots returns every figure with its size and caption", {
  plots <- create_all_diagnostic_plots(make_plot_data(), list(), c("precip", "temp"),
                                       show_title = FALSE, save_plots = FALSE, out_dir = NULL)
  expect_setequal(names(plots), c(
    "daily_mean", "daily_sd", "spell_length", "wetdry_days_count", "crossgrid", "intergrid",
    "precip_cond_cor", "monthly_cycle", "annual_precip",
    "annual_pattern_precip", "annual_pattern_temp"))
  for (id in names(plots)) {
    p <- plots[[id]]
    expect_s3_class(p, "ggplot")
    expect_false(attr(p, "weathergenr_empty"), info = id)
    expect_gt(nchar(attr(p, "weathergenr_caption")), 60)
    # Every panel draws something.
    panels <- if (inherits(p, "patchwork")) lapply(seq_along(p), function(i) p[[i]]) else list(p)
    for (panel in panels) {
      built <- expect_no_warning(ggplot2::ggplot_build(panel))
      expect_gt(sum(vapply(built$data, nrow, integer(1))), 0L)
    }
  }
  # Dry, wet and very wet days; mean and longest spells of both kinds.
  titles <- function(p) vapply(seq_along(p), function(i) p[[i]]$labels$title, character(1))
  expect_length(titles(plots$wetdry_days_count), 3)
  expect_equal(titles(plots$spell_length)[[3]], "c) Longest dry spell (days)")
  expect_equal(titles(plots$precip_cond_cor),
               c("a) Precip. and temp. | dry", "b) Precip. and temp. | wet"))
})

test_that("create_all_diagnostic_plots saves every figure at its own size", {
  captured <- list()
  local_mocked_bindings(ggsave = function(...) {
    a <- list(...)
    captured[[basename(a$filename)]] <<- a
  })
  out_dir <- tempfile("wgr-figures-")
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  # A dpi that is not the default, so a call that ignores it fails here.
  plots <- create_all_diagnostic_plots(make_plot_data(), list(dpi = 150), c("precip", "temp"),
                                       show_title = FALSE, save_plots = TRUE, out_dir = out_dir)
  files <- c("daily_mean.png", "daily_sd.png", "spell_length.png",
             "wetdry_days_count.png", "crossgrid_correlations.png",
             "intergrid_correlations.png", "precip_conditional_correlations.png",
             "annual_pattern_precip.png", "annual_pattern_temp.png", "monthly_cycle.png",
             "annual_precip.png")
  expect_setequal(names(captured), files)
  for (a in captured) {
    expect_identical(a$units, "in")
    expect_identical(a$bg, "white")
    expect_equal(a$dpi, 150)
    expect_false("device" %in% names(a))
  }
  size <- function(file) unlist(captured[[file]][c("width", "height")], use.names = FALSE) * 25.4
  expect_equal(size("daily_mean.png"), c(95, 54.5))
  expect_equal(size("daily_mean.png"), size("crossgrid_correlations.png"))
  expect_equal(size("spell_length.png"), c(95, 102))

  # The captions are kept beside the figures, not in them.
  captions <- readLines(file.path(out_dir, "figure_captions.md"), encoding = "UTF-8")
  expect_setequal(sub("^## ", "", grep("^## ", captions, value = TRUE)), files)
  expect_null(captured[["daily_mean.png"]]$plot$patches$annotation$caption)
})

test_that("diagnostics without data to compare are marked empty and not saved", {
  d <- make_plot_data(n_realizations = 1, variables = "precip")
  d$stats_crosscor <- d$stats_crosscor[0, ]
  d$stats_precip_cor_cond$Observed <- NA_real_
  out_dir <- tempfile("wgr-figures-")
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  local_mocked_bindings(ggsave = function(filename, ...) file.create(filename))
  plots <- expect_no_warning(create_all_diagnostic_plots(
    d, list(), "precip", show_title = FALSE, save_plots = TRUE, out_dir = out_dir))
  expect_true(attr(plots$crossgrid, "weathergenr_empty"))
  expect_true(attr(plots$precip_cond_cor, "weathergenr_empty"))
  expect_false(file.exists(file.path(out_dir, "crossgrid_correlations.png")))
  expect_true(file.exists(file.path(out_dir, "daily_mean.png")))
  expect_match(attr(plots$daily_mean, "weathergenr_caption"), "single realization")

  # A regime without values is left out rather than drawn empty.
  d <- make_plot_data()
  d$stats_precip_cor_cond$Observed[d$stats_precip_cor_cond$regime == "wet"] <- NA_real_
  plots <- create_all_diagnostic_plots(d, list(), "precip", show_title = FALSE,
                                       save_plots = FALSE, out_dir = NULL)
  expect_match(plots$precip_cond_cor$labels$title, "| dry", fixed = TRUE)
})


# ==============================================================================
# prepare_evaluation_data(): reshaping generator output for evaluation
#
# Exported, and reached in production only from run_weather_generator(), which
# mocks it in test-generator.R -- so it needs direct coverage here. No mocking
# is required: the function is pure reshaping over small inputs and runs in
# milliseconds.
# ==============================================================================

# Two grid cells over two whole non-leap years, plus a one-realization
# resampling of those same dates. Deliberately small and deterministic.
.make_prep_inputs <- function(n_realizations = 1L, seed = 99) {
  set.seed(seed)

  obs_dates <- seq.Date(as.Date("2021-01-01"), as.Date("2022-12-31"), by = "day")
  n <- length(obs_dates)

  mk_cell <- function(offset) {
    data.frame(
      precip = seq_len(n) + offset,
      temp   = -seq_len(n) - offset
    )
  }
  obs_data <- list(cell_a = mk_cell(0), cell_b = mk_cell(1000))

  resampled <- as.data.frame(
    vapply(
      seq_len(n_realizations),
      function(i) sample(obs_dates, n, replace = TRUE),
      numeric(n)
    )
  )
  names(resampled) <- paste0("rlz_", seq_len(n_realizations))
  resampled[] <- lapply(resampled, function(x) as.Date(x, origin = "1970-01-01"))

  list(
    gen_output = list(resampled = resampled, dates = obs_dates),
    obs_data   = obs_data,
    obs_dates  = obs_dates,
    grid_ids   = names(obs_data),
    variables  = c("precip", "temp")
  )
}

.call_prep <- function(inputs, ...) {
  args <- list(
    gen_output = inputs$gen_output,
    obs_data   = inputs$obs_data,
    obs_dates  = inputs$obs_dates,
    grid_ids   = inputs$grid_ids,
    variables  = inputs$variables,
    verbose    = FALSE
  )

  # Replace wholesale rather than via modifyList(): the list-valued arguments
  # would otherwise be merged recursively, so an override meant to remove a
  # component (or empty a list) would silently keep the default.
  overrides <- list(...)
  args[names(overrides)] <- overrides

  do.call(prepare_evaluation_data, args)
}

testthat::test_that("prepare_evaluation_data validates its inputs", {
  inputs <- .make_prep_inputs()

  testthat::expect_error(
    .call_prep(inputs, gen_output = list(resampled = inputs$gen_output$resampled)),
    "'gen_output' must be output from generate_weather"
  )
  testthat::expect_error(
    .call_prep(inputs, obs_data = list()),
    "'obs_data' must be a non-empty list"
  )
  testthat::expect_error(
    .call_prep(inputs, obs_dates = as.character(inputs$obs_dates)),
    "'obs_dates' must be a Date vector"
  )
  testthat::expect_error(
    .call_prep(inputs, obs_dates = inputs$obs_dates[-1]),
    "'obs_dates' length must match"
  )
  testthat::expect_error(
    .call_prep(inputs, variables = character(0)),
    "'variables' must be a non-empty character vector"
  )
  testthat::expect_error(
    .call_prep(inputs, variables = c("precip", "sunshine")),
    "Variables not found in obs_data: sunshine"
  )
  testthat::expect_error(
    .call_prep(inputs, grid_ids = c("cell_a", "cell_z")),
    "'grid_ids' must match names or indices of obs_data"
  )
  testthat::expect_error(
    .call_prep(inputs, min_days_per_year = 0L),
    "'min_days_per_year' must be a positive integer"
  )
  testthat::expect_error(
    .call_prep(inputs, year_start_month = 13),
    "'year_start_month' must be an integer between 1 and 12"
  )
  testthat::expect_error(
    .call_prep(inputs, verbose = c(TRUE, FALSE)),
    "'verbose' must be TRUE or FALSE"
  )
})

testthat::test_that("prepare_evaluation_data returns per-realization, per-grid frames", {
  inputs <- .make_prep_inputs(n_realizations = 3L)
  out <- .call_prep(inputs)

  testthat::expect_named(out, c("sim_data", "obs_data"))

  # one entry per realization, each holding one frame per requested grid
  testthat::expect_length(out$sim_data, 3L)
  testthat::expect_true(all(vapply(out$sim_data, length, integer(1)) == 2L))
  testthat::expect_length(out$obs_data, 2L)
  testthat::expect_named(out$obs_data, c("cell_a", "cell_b"))

  # date column leads, then the requested variables in order
  expected_cols <- c("date", "precip", "temp")
  testthat::expect_named(out$sim_data[[1]][["cell_a"]], expected_cols)
  testthat::expect_named(out$obs_data[["cell_a"]], expected_cols)

  # both years are complete, so every simulated day survives the filter
  testthat::expect_equal(nrow(out$sim_data[[1]][["cell_a"]]), length(inputs$obs_dates))
  testthat::expect_equal(nrow(out$obs_data[["cell_a"]]), length(inputs$obs_dates))
  testthat::expect_s3_class(out$sim_data[[1]][["cell_a"]]$date, "Date")
})

testthat::test_that("prepare_evaluation_data maps each simulated day to its resampled observation", {
  inputs <- .make_prep_inputs(n_realizations = 2L)
  out <- .call_prep(inputs)

  # With every year complete, row k of the simulated frame must carry the
  # observation taken on the date resampled for day k. This is the mapping the
  # whole function exists to build, so assert it directly rather than by shape.
  for (rlz in 1:2) {
    idx <- match(inputs$gen_output$resampled[[rlz]], inputs$obs_dates)

    for (cell in c("cell_a", "cell_b")) {
      testthat::expect_identical(
        out$sim_data[[rlz]][[cell]]$precip,
        inputs$obs_data[[cell]]$precip[idx]
      )
      testthat::expect_identical(
        out$sim_data[[rlz]][[cell]]$temp,
        inputs$obs_data[[cell]]$temp[idx]
      )
    }
  }

  # the observed frames are passed through unresampled, in original date order
  testthat::expect_identical(out$obs_data[["cell_b"]]$precip, inputs$obs_data$cell_b$precip)
  testthat::expect_identical(out$obs_data[["cell_b"]]$date, inputs$obs_dates)
})

testthat::test_that("prepare_evaluation_data accepts integer grid_ids as well as names", {
  inputs <- .make_prep_inputs()

  by_name <- .call_prep(inputs, grid_ids = c("cell_a", "cell_b"))
  by_index <- .call_prep(inputs, grid_ids = 1:2)

  testthat::expect_identical(
    by_index$sim_data[[1]][[1]]$precip,
    by_name$sim_data[[1]][["cell_a"]]$precip
  )

  # a subset selects only the requested cells
  one <- .call_prep(inputs, grid_ids = "cell_b")
  testthat::expect_length(one$obs_data, 1L)
  testthat::expect_named(one$obs_data, "cell_b")
})

testthat::test_that("prepare_evaluation_data warns when resampled dates fall outside obs_dates", {
  inputs <- .make_prep_inputs()

  # push two resampled days outside the observed record
  inputs$gen_output$resampled$rlz_1[c(5L, 6L)] <- as.Date(c("1900-01-01", "1900-01-02"))

  testthat::expect_warning(
    out <- .call_prep(inputs),
    "Could not match 2 resampled dates to obs_dates"
  )

  # the unmatched rows surface as NA rather than being silently dropped
  testthat::expect_true(is.na(out$sim_data[[1]][["cell_a"]]$precip[5L]))
  testthat::expect_true(is.na(out$sim_data[[1]][["cell_a"]]$precip[6L]))
})

testthat::test_that("prepare_evaluation_data rejects a simulation with no complete years", {
  inputs <- .make_prep_inputs()

  testthat::expect_error(
    .call_prep(inputs, min_days_per_year = 400L),
    "No complete years found in simulation period"
  )
})

testthat::test_that("prepare_evaluation_data rejects gen_output with no realizations", {
  inputs <- .make_prep_inputs()
  inputs$gen_output$resampled <- inputs$gen_output$resampled[, 0L, drop = FALSE]

  testthat::expect_error(
    .call_prep(inputs),
    "no columns \\(realizations\\)"
  )
})

testthat::test_that("prepare_evaluation_data applies water years when year_start_month > 1", {
  inputs <- .make_prep_inputs()

  # An October water year splits the two calendar years into three partial
  # water years, only one of which (Oct 2021 - Sep 2022) has a full 365 days.
  out <- .call_prep(inputs, year_start_month = 10)

  testthat::expect_equal(nrow(out$sim_data[[1]][["cell_a"]]), 365L)
  testthat::expect_lt(
    nrow(out$sim_data[[1]][["cell_a"]]),
    length(inputs$obs_dates)
  )

  # the observed side is not year-filtered
  testthat::expect_equal(nrow(out$obs_data[["cell_a"]]), length(inputs$obs_dates))
})

# ==============================================================================
# .print_fit_summary_table(): the verbose-only fit summary
#
# This is the largest single uncovered block in the package. It is not mocked
# by .with_fast_eval_mocks() -- it was dark only because every existing call to
# evaluate_weather_generator() passes verbose = FALSE, and line
# `if (isTRUE(verbose)) .print_fit_summary_table(fit_summary)` never fired.
#
# It is a pure printer, so it is driven directly here with synthetic summaries
# that select each metric branch, plus one integration test that exercises the
# verbose gate itself.
# ==============================================================================

# A fit_summary carrying every metric the printer knows how to label.
.make_fit_summary_full <- function(n = 3L) {
  data.frame(
    rlz                   = seq_len(n),
    rank                  = seq_len(n),
    mae_mean_precip       = seq(0.10, by = 0.01, length.out = n),
    mae_mean_temp         = seq(0.20, by = 0.01, length.out = n),
    mae_sd_precip         = seq(0.30, by = 0.01, length.out = n),
    mae_days_Wet          = seq(0.40, by = 0.01, length.out = n),
    mae_spell_Wet         = seq(0.50, by = 0.01, length.out = n),
    mae_cor_crossgrid     = seq(0.60, by = 0.01, length.out = n),
    mae_cor_intervariable = seq(0.70, by = 0.01, length.out = n),
    overall_score         = seq(0.80, by = 0.01, length.out = n)
  )
}

testthat::test_that(".print_fit_summary_table reports when there is nothing to summarize", {
  testthat::expect_output(
    testthat::expect_null(weathergenr:::.print_fit_summary_table(NULL)),
    "no fit metrics computed"
  )

  empty <- .make_fit_summary_full()[0, ]
  testthat::expect_output(
    testthat::expect_null(weathergenr:::.print_fit_summary_table(empty)),
    "no fit metrics computed"
  )
})

testthat::test_that(".print_fit_summary_table renders every metric it recognises", {
  fs <- .make_fit_summary_full()

  out <- capture.output(res <- weathergenr:::.print_fit_summary_table(fs))
  txt <- paste(out, collapse = "\n")

  # banner and column headers
  testthat::expect_match(txt, "FIT ASSESSMENT SUMMARY - ALL REALIZATIONS", fixed = TRUE)
  testthat::expect_match(txt, "Rlz")
  testthat::expect_match(txt, "Rank")
  testthat::expect_match(txt, "Score")

  # the abbreviated display names for each metric family
  testthat::expect_match(txt, "Mean.precip", fixed = TRUE)
  testthat::expect_match(txt, "SD.precip", fixed = TRUE)
  testthat::expect_match(txt, "Days.Wet", fixed = TRUE)
  testthat::expect_match(txt, "Spell.Wet", fixed = TRUE)
  testthat::expect_match(txt, "Cor.Cross", fixed = TRUE)
  testthat::expect_match(txt, "Cor.Inter", fixed = TRUE)

  # every legend branch in the description loop
  testthat::expect_match(txt, "MAE of monthly means", fixed = TRUE)
  testthat::expect_match(txt, "MAE of monthly standard deviations", fixed = TRUE)
  testthat::expect_match(txt, "MAE of wet-day counts", fixed = TRUE)
  testthat::expect_match(txt, "MAE of wet/dry spell lengths", fixed = TRUE)
  testthat::expect_match(txt, "MAE of cross-grid correlations", fixed = TRUE)
  testthat::expect_match(txt, "MAE of inter-variable correlations", fixed = TRUE)
  testthat::expect_match(txt, "Normalized overall score", fixed = TRUE)

  # closing block: best is the first row, worst the last, plus a median
  testthat::expect_match(txt, "Best realization", fixed = TRUE)
  testthat::expect_match(txt, "Worst realization", fixed = TRUE)
  testthat::expect_match(txt, "Median score", fixed = TRUE)
  testthat::expect_match(txt, "0.8000")   # first row's overall_score
  testthat::expect_match(txt, "0.8200")   # last row's overall_score

  # one row printed per realization, and the input returned invisibly
  testthat::expect_identical(res, fs)
  testthat::expect_true(sum(grepl("^\\s*[0-9]", out)) >= nrow(fs))
})

testthat::test_that(".print_fit_summary_table falls back to the first mean metric when precip is absent", {
  fs <- .make_fit_summary_full()
  fs$mae_mean_precip <- NULL

  txt <- paste(capture.output(weathergenr:::.print_fit_summary_table(fs)), collapse = "\n")

  # with no precip column it takes the first remaining mae_mean_* instead
  testthat::expect_match(txt, "Mean.temp", fixed = TRUE)
  testthat::expect_false(grepl("Mean.precip", txt, fixed = TRUE))
})

testthat::test_that(".print_fit_summary_table prints a score-only table when no MAE metrics exist", {
  minimal <- data.frame(rlz = 1:2, rank = 1:2, overall_score = c(0.25, 0.75))

  txt <- paste(capture.output(weathergenr:::.print_fit_summary_table(minimal)), collapse = "\n")

  testthat::expect_match(txt, "Score")
  testthat::expect_match(txt, "Normalized overall score", fixed = TRUE)

  # none of the MAE families should be advertised
  testthat::expect_false(grepl("Mean\\.|SD\\.|Days\\.|Spell\\.|Cor\\.", txt))

  # the summary block still resolves best/worst from the row order
  testthat::expect_match(txt, "0.2500")
  testthat::expect_match(txt, "0.7500")
})

testthat::test_that("evaluate_weather_generator prints the fit summary when verbose = TRUE", {

  # The verbose path draws to the active graphics device. With none open, base
  # R opens one itself and leaves an Rplots.pdf behind in tests/testthat/, so
  # send it to a null device and close that when the test exits.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  .with_fast_eval_mocks({

    set.seed(321)

    obs_dates <- seq.Date(as.Date("2001-01-01"), as.Date("2003-12-31"), by = "day")
    obs_dates <- obs_dates[format(obs_dates, "%m-%d") != "02-29"]

    sim_dates <- seq.Date(as.Date("2011-01-01"), as.Date("2013-12-31"), by = "day")
    sim_dates <- sim_dates[format(sim_dates, "%m-%d") != "02-29"]

    n_grid <- 2
    n_realizations <- 2

    daily_obs <- lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(obs_dates, id_shift = i)
    })
    daily_sim <- lapply(seq_len(n_realizations), function(r) {
      lapply(seq_len(n_grid), function(i) {
        make_test_grid_df(sim_dates, id_shift = i + r)
      })
    })

    run <- function(verbose) {
      capture.output(
        suppressMessages(
          evaluate_weather_generator(
            daily_sim = daily_sim,
            daily_obs = daily_obs,
            vars = c("precip", "temp"),
            n_realizations = n_realizations,
            wet_q = 0.2,
            extreme_q = 0.8,
            out_dir = NULL,
            save_plots = FALSE,
            show_title = FALSE,
            eval_max_grids = 25,
            verbose = verbose
          )
        )
      )
    }

    loud <- paste(run(TRUE), collapse = "\n")
    quiet <- paste(run(FALSE), collapse = "\n")

    # the table is emitted only on the verbose path
    testthat::expect_match(loud, "FIT ASSESSMENT SUMMARY", fixed = TRUE)
    testthat::expect_false(grepl("FIT ASSESSMENT SUMMARY", quiet, fixed = TRUE))
  })
})

# ==============================================================================
# evaluate_weather_generator(): the real, unmocked path
#
# The mocked tests above stay as they are -- they cover validation, grid
# subsampling, leap-day handling and seed determinism cheaply, and running each
# of them unmocked would add cost without adding coverage beyond what a single
# real run already gives.
#
# The assessments below exercise the summarizing and correlation internals
# that .with_fast_eval_mocks() stands in for:
# .summarize_observed_data(), .summarize_simulated_data(),
# .summarize_realization_fit(), .compute_timeseries_stats(),
# .summarize_grouped_stats(), .compute_anomaly_correlations(),
# .compute_conditional_precip_correlations(), .filter_correlation_pairs() and
# .build_plot_data(). Small fixtures keep these checks fast.
# ==============================================================================

testthat::test_that("evaluate_weather_generator produces a full assessment without mocks", {

  # Plot construction draws to the active device; keep it off the filesystem.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  set.seed(99)

  n_grid <- 3L
  n_realizations <- 2L
  n_years <- 2L

  obs_dates <- seq.Date(as.Date("2001-01-01"), by = "day", length.out = 365L * n_years)
  sim_dates <- seq.Date(as.Date("2011-01-01"), by = "day", length.out = 365L * n_years)

  daily_obs <- lapply(seq_len(n_grid), function(i) {
    make_test_grid_df(obs_dates, id_shift = i)
  })
  daily_sim <- lapply(seq_len(n_realizations), function(r) {
    lapply(seq_len(n_grid), function(i) {
      make_test_grid_df(sim_dates, id_shift = i + r)
    })
  })

  run_real <- function(plot_style = NULL) {
    suppressMessages(
      evaluate_weather_generator(
        daily_sim = daily_sim,
        daily_obs = daily_obs,
        vars = c("precip", "temp"),
        n_realizations = n_realizations,
        wet_q = 0.2,
        extreme_q = 0.8,
        out_dir = NULL,
        save_plots = FALSE,
        show_title = FALSE,
        eval_max_grids = 25,
        verbose = FALSE,
        seed = 7,
        plot_style = plot_style
      )
    )
  }

  out <- run_real()

  testthat::expect_s3_class(out, "weather_assessment")

  # The real create_all_diagnostic_plots() returns the full diagnostic set,
  # not the three-plot stub the fast mocks substitute.
  expected_plots <- c(
    "daily_mean", "daily_sd", "spell_length", "wetdry_days_count",
    "crossgrid", "intergrid", "precip_cond_cor",
    "annual_pattern_precip", "annual_pattern_temp",
    "monthly_cycle", "annual_precip"
  )
  testthat::expect_true(all(expected_plots %in% names(out)))
  for (nm in expected_plots) {
    testthat::expect_s3_class(out[[nm]], "ggplot")
  }

  # ---------------------------------------------------------------------------
  # fit_summary: computed by the real .summarize_realization_fit()
  # ---------------------------------------------------------------------------
  fs <- attr(out, "fit_summary")
  testthat::expect_true(is.data.frame(fs))
  testthat::expect_equal(nrow(fs), n_realizations)

  # Metric columns the mocked summary never produces. Their presence is what
  # distinguishes a real run from the stub.
  real_metrics <- c(
    "mae_mean_precip", "mae_mean_temp",
    "mae_sd_precip", "mae_sd_temp",
    "mae_days_Wet",
    "mae_spell_Dry", "mae_spell_Wet",
    "mae_cor_crossgrid", "mae_cor_intervariable"
  )
  testthat::expect_true(all(real_metrics %in% names(fs)))
  # Dry days are the month length minus wet days, so a dry-day column would
  # repeat mae_days_Wet and weight wet-day frequency twice in overall_score.
  testthat::expect_false("mae_days_Dry" %in% names(fs))
  days <- attr(out, "statistics")$wetdry_days_count
  testthat::expect_setequal(unique(as.character(days$stat[days$type == "days"])),
                            c("Dry", "Wet", "Very wet"))
  for (m in real_metrics) {
    testthat::expect_true(all(is.finite(fs[[m]])), info = m)
    testthat::expect_true(all(fs[[m]] >= 0), info = m)   # MAEs are non-negative
  }

  # ranks are a permutation of 1..n, ordered best-first alongside the score
  testthat::expect_setequal(fs$rank, seq_len(n_realizations))
  testthat::expect_setequal(fs$rlz, seq_len(n_realizations))
  testthat::expect_identical(fs$rank, sort(fs$rank))
  testthat::expect_true(all(is.finite(fs$overall_score)))
  testthat::expect_false(is.unsorted(fs$overall_score))

  # ---------------------------------------------------------------------------
  # metadata
  # ---------------------------------------------------------------------------
  md <- attr(out, "metadata")
  testthat::expect_equal(md$n_grids, n_grid)
  testthat::expect_equal(md$n_realizations, n_realizations)
  testthat::expect_equal(md$variables, c("precip", "temp"))
  testthat::expect_s3_class(md$assessment_date, "Date")

  # ---------------------------------------------------------------------------
  # statistics: the table behind each plot, under the plot's name
  # ---------------------------------------------------------------------------
  st <- attr(out, "statistics")
  testthat::expect_identical(names(st), names(out))

  season_cols <- c("rlz", "id", "mon", "variable", "stat", "Simulated", "Observed")
  wetdry_cols <- c(season_cols, "type")
  cor_cols <- c("rlz", "id1", "variable1", "id2", "variable2", "Simulated", "Observed")
  table_cols <- list(
    daily_mean = season_cols,
    daily_sd = season_cols,
    monthly_cycle = season_cols,
    spell_length = wetdry_cols,
    wetdry_days_count = wetdry_cols,
    crossgrid = cor_cols,
    intergrid = c(cor_cols, "variable"),
    precip_cond_cor = c(cor_cols, "regime", "transform", "n_sim", "n_obs")
  )
  for (nm in names(table_cols)) {
    testthat::expect_s3_class(st[[nm]], "data.frame")
    testthat::expect_contains(names(st[[nm]]), table_cols[[nm]])
    testthat::expect_gt(nrow(st[[nm]]), 0)
  }

  pair_cols <- list(
    annual_pattern_precip = c("year", "mon", "variable", "stat"),
    annual_pattern_temp = c("year", "mon", "variable", "stat"),
    annual_precip = c("year", "variable", "stat")
  )
  for (nm in names(pair_cols)) {
    testthat::expect_named(st[[nm]], c("sim", "obs"))
    testthat::expect_contains(
      names(st[[nm]]$sim), c("rlz", pair_cols[[nm]], "Simulated")
    )
    testthat::expect_contains(names(st[[nm]]$obs), c(pair_cols[[nm]], "Observed"))
  }

  # Plots drawn from one table share it.
  testthat::expect_identical(st$daily_sd, st$daily_mean)
  testthat::expect_identical(st$monthly_cycle, st$daily_mean)
  testthat::expect_identical(st$wetdry_days_count, st$spell_length)

  # ---------------------------------------------------------------------------
  # the same inputs and seed reproduce the same metrics
  # ---------------------------------------------------------------------------
  again <- run_real()
  testthat::expect_equal(
    as.data.frame(attr(again, "fit_summary")),
    as.data.frame(fs)
  )
  rng <- .Random.seed
  style <- list(
    theme = ggplot2::theme(text = ggplot2::element_text(size = 9)),
    colors = c(observed = "orange", simulated = "purple", reference = "green"),
    ensemble_palette = c("pink", "navy")
  )
  styled <- run_real(style)
  testthat::expect_identical(attr(styled, "fit_summary"), attr(again, "fit_summary"))
  testthat::expect_identical(.Random.seed, rng)
  first <- function(p) if (inherits(p, "patchwork")) p[[1]] else p
  for (nm in expected_plots) {
    testthat::expect_equal(first(styled[[nm]])$theme$text$size, 9, info = nm)
    testthat::expect_equal(first(styled[[nm]])$data, first(again[[nm]])$data, info = nm)
    testthat::expect_no_error(ggplot2::ggplot_build(styled[[nm]]))
  }
  point <- styled$daily_mean[[1]]$layers[[3]]$aes_params
  testthat::expect_identical(point$fill, "purple")
  testthat::expect_identical(styled$daily_mean[[1]]$layers[[1]]$aes_params$colour, "orange")
})

testthat::test_that("evaluation retains the full observed period for a shorter simulation", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  make_grids <- function(first_date, last_date, year_offsets) {
    dates <- seq.Date(as.Date(first_date), as.Date(last_date), by = "day")
    dates <- dates[format(dates, "%m-%d") != "02-29"]
    day_pattern <- seq_len(365) %% 7L
    offsets <- rep(year_offsets, each = 365L)
    grid <- data.frame(
      date = dates,
      precip = rep(day_pattern^3 / 20, length(year_offsets)),
      temp = rep(day_pattern + 10, length(year_offsets)) + offsets
    )
    list(grid, transform(grid, precip = precip * 1.5, temp = temp + 2))
  }

  obs <- make_grids("1999-10-01", "2002-09-30", c(0, 3, 9))
  sim <- make_grids("2010-10-01", "2012-09-30", c(4, 4))

  out <- evaluate_weather_generator(
    daily_sim = list(sim),
    daily_obs = obs,
    vars = c("precip", "temp"),
    n_realizations = 1,
    year_start_month = 10L,
    save_plots = FALSE,
    verbose = FALSE,
    seed = 7
  )

  # The observed monthly means include all three water years, averaging to a
  # 4-degree offset. Either two-year window would have a different mean.
  testthat::expect_equal(attr(out, "fit_summary")$mae_mean_temp, 0)
  # Each series counts its own years from 1.
  args <- attr(out$annual_precip, "weathergenr_build")$args
  testthat::expect_equal(range(args$sim$year), c(1, 2))
  testthat::expect_equal(range(args$obs$year), c(1, 3))
})

# ==============================================================================
# Wet and dry spells on the continuous daily series
# ==============================================================================

testthat::test_that("spells count once, complete, in the month they start", {

  # 2004 is a leap year; February 29 is absent, as in every evaluated series.
  dates <- seq.Date(as.Date("2004-01-27"), as.Date("2004-03-04"), by = "day")
  dates <- dates[format(dates, "%m-%d") != "02-29"]
  mon <- as.integer(format(dates, "%m"))

  precip <- c(
    0, 0,           # Jan 27-28: dry, cut off by the series start
    3, 3, 3, 6,     # Jan 29-Feb 1: wet, 4 days
    3, 3, 3, 3,     # Feb 2-5: dry below the February threshold, 4 days
    9,              # Feb 6: wet, 1 day
    0, 0, NA, 0, 0, # Feb 7-11: dry, cut off by the missing day
    9, 9,           # Feb 12-13: wet, 2 days
    rep(0, 13),     # Feb 14-26: dry, 13 days
    9, 9, 9,        # Feb 27-Mar 1: wet, 3 days
    0,              # Mar 2: dry, 1 day
    9, 9            # Mar 3-4: wet, cut off by the series end
  )
  cell <- data.frame(
    id = 1L, date = dates, year = 2004L, mon = mon, precip = precip,
    wet.th = c(1, 5, 1)[mon]
  )
  always_dry <- transform(cell, id = 2L, precip = 0)

  out <- .summarize_monthly_spells(.find_spells(rbind(always_dry, cell)[c(74:38, 1:37), ]))
  testthat::expect_equal(out$id, c(1L, 1L, 1L))
  testthat::expect_equal(out$mon, 1:3)
  testthat::expect_equal(out$Dry_spells, c(NA, (4 + 13) / 2, 1))
  testthat::expect_equal(out$Wet_spells, c(4, (1 + 2 + 3) / 3, NA))

  # A date gap inside the 13-day dry spell leaves its full length unknown.
  gap <- .summarize_monthly_spells(.find_spells(cell[cell$date != as.Date("2004-02-20"), ]))
  testthat::expect_equal(gap$Dry_spells, c(NA, 4, 1))
})

testthat::test_that("wet_threshold sets wet days and spells in both series", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  # A 5-day cycle with two days above 1 mm, unbroken across months and years.
  make_grids <- function(first_year) {
    dates <- generate_noleap_dates(paste0(first_year, "-01-01"), 3 * 365)
    i <- seq_along(dates)
    grid <- data.frame(
      date = dates,
      precip = rep_len(c(0.2, 0.4, 0.6, 2, 3), length(i)),
      temp = 10 + sin(i)
    )
    list(grid, transform(grid, temp = temp + cos(i)))
  }
  run <- function(wet_threshold) {
    evaluate_weather_generator(
      daily_sim = list(make_grids(2030)),
      daily_obs = make_grids(2001),
      vars = c("precip", "temp"),
      n_realizations = 1,
      wet_threshold = wet_threshold,
      save_plots = FALSE,
      verbose = FALSE
    )
  }

  out <- run(1)
  spells <- attr(out, "statistics")$spell_length
  spells <- spells[spells$type == "spells", ]
  expected <- ifelse(spells$stat == "Wet", 2, 3)
  testthat::expect_equal(nrow(spells), 2 * 12 * 2)
  testthat::expect_equal(spells$Observed, expected)
  testthat::expect_equal(spells$Simulated, expected)

  wet_per_year <- function(x) {
    days <- attr(x, "statistics")$wetdry_days_count
    sum(days$Observed[days$type == "days" & days$stat == "Wet" & days$id == 1])
  }
  testthat::expect_equal(wet_per_year(out), 365 * 2 / 5)
  # The monthly quantile also counts the 0.6 mm days as wet.
  testthat::expect_gte(wet_per_year(run(NULL)), 365 * 3 / 5)
})

testthat::test_that("conditional correlations split days on precipitation, not on its anomaly", {
  # Half the days are wet in every month, but with very different amounts, so a
  # threshold applied to monthly anomalies would misplace the weak wet days.
  .set_seed_fixed_kind(11)
  dates <- generate_noleap_dates("2001-01-01", 4 * 365)
  mon <- as.integer(format(dates, "%m"))
  wet <- rep_len(c(TRUE, FALSE), length(dates))
  amount <- ifelse(wet, 1.1 + stats::rexp(length(dates), 1 / mon), stats::runif(length(dates)))
  data <- data.frame(id = 1L, mon = mon, date = dates, precip = amount,
                     temp = 20 + mon - 0.5 * log1p(amount) + stats::rnorm(length(dates)))
  thresholds <- data.frame(id = 1L, mon = 1:12, wet.th = 1)
  out <- .compute_conditional_precip_correlations(
    data, c("precip", "temp"), thresholds, wet_def = "monthly_quantile")
  testthat::expect_identical(out$n[match(c("all", "wet", "dry"), out$regime)],
                             c(nrow(data), sum(wet), sum(!wet)))

  within_month <- function(x, m) x - stats::ave(x, m)
  expected <- stats::cor(within_month(log1p(data$precip[wet]), mon[wet]),
                         within_month(data$temp[wet], mon[wet]))
  testthat::expect_equal(unname(out$value[out$regime == "wet"]), expected)

  # Dry days without any rain are constant: no correlation, and no warning.
  data$precip[!wet] <- 0
  out <- testthat::expect_no_warning(.compute_conditional_precip_correlations(
    data, c("precip", "temp"), thresholds, wet_def = "monthly_quantile"))
  testthat::expect_true(is.na(out$value[out$regime == "dry"]))
})

testthat::test_that("very wet days use one limit per cell and longest spells pair by rank", {
  # Two cells and three observed years; the simulation has five years.
  series <- function(first_year, n_years, seed) {
    .set_seed_fixed_kind(seed)
    dates <- generate_noleap_dates(paste0(first_year, "-01-01"), n_years * 365)
    lapply(1:2, function(id) data.frame(
      date = dates,
      precip = ifelse(stats::runif(length(dates)) < 0.6, stats::rexp(length(dates), 0.2 * id), 0),
      temp = stats::rnorm(length(dates))))
  }
  obs <- series(2001, 3, 1)
  sim <- list(series(2030, 5, 2))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  out <- evaluate_weather_generator(sim, obs, vars = c("precip", "temp"), n_realizations = 1,
                                    save_plots = FALSE, verbose = FALSE)
  st <- as.data.frame(attr(out, "statistics")$wetdry_days_count)

  days <- st[st$type == "days" & st$stat == "Very wet" & st$id == 2, ]
  p <- obs[[2]]$precip
  limit <- stats::quantile(p[p > 1], 0.95, names = FALSE)
  testthat::expect_equal(sum(days$Observed), sum(p > limit) / 3)
  testthat::expect_equal(sum(days$Simulated), sum(sim[[1]][[2]]$precip > limit) / 5)

  longest <- st[st$type == "longest" & st$stat == "Dry" & st$id == 1, ]
  yearly <- function(df) {
    runs <- rle(df$precip > 1)
    last <- length(runs$lengths)
    first <- cumsum(c(1, runs$lengths[-last]))
    keep <- !runs$values & !seq_len(last) %in% c(1, last)
    as.numeric(tapply(runs$lengths[keep], format(df$date[first[keep]], "%Y"), max))
  }
  testthat::expect_equal(longest$rank, 1:3)
  testthat::expect_equal(longest$Observed, sort(yearly(obs[[1]])))
  testthat::expect_equal(longest$Simulated, stats::quantile(
    yearly(sim[[1]][[1]]), c(1, 3, 5) / 6, type = 5, names = FALSE))
})
