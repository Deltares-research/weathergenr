# Tests for the ensemble check and the realization summary

# A daily series of two grid cells and two years with known wet days, spells
# and hot and cold runs.
make_known_series <- function() {
  dates <- seq.Date(as.Date("2001-01-01"), by = "day", length.out = 730L)
  day <- seq_len(730L)
  cell <- function(id) {
    data.frame(
      id = id, date = dates, year = rep(1:2, each = 365L),
      mon = as.integer(format(dates, "%m")),
      precip = 0, temp = 20,
      wet.th = 1, very_wet.th = 50, hot.th = 30, cold.th = 0
    )
  }
  one <- cell(1L)
  two <- cell(2L)
  one$precip[day %in% 10:14] <- 10      # a wet spell of 5 days
  one$precip[day == 100] <- 60          # one very wet day
  one$precip[day == 365 + 200] <- 5     # one wet day in the second year
  one$temp[day %in% 50:53] <- 35        # a heat wave of 4 days
  one$temp[day %in% 60:61] <- 35        # two hot days are not a heat wave
  two$temp[day %in% (365 + 300:302)] <- -5   # a cold spell of 3 days
  rbind(one, two)
}

# The yearly summary of a series with the given annual precipitation totals.
make_summary <- function(precip) {
  n <- length(precip)
  list(
    yearly = data.frame(
      year = seq_len(n), precip = precip,
      wet_days = 100 + seq_len(n) %% 3, very_wet_days = 5, max_1 = precip / 20, max_5 = precip / 10,
      dry_len = 200, dry_n = 20, wet_len = 150, wet_n = 20
    ),
    record = c(wettest_day_record = max(precip) / 15, dry = 30, wet = 12),
    n_cells = 1L
  )
}

test_that(".find_runs links days across February 29 and within one grid cell", {
  dates <- as.Date(c("2004-02-26", "2004-02-27", "2004-02-28", "2004-03-01", "2004-03-02"))
  data <- data.frame(id = 1L, date = dates, year = 2004L, mon = c(2L, 2L, 2L, 3L, 3L))

  runs <- weathergenr:::.find_runs(data, c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(nrow(runs), 1L)
  expect_true(runs$state)
  expect_equal(runs$n_days, 3L)
  expect_equal(runs$mon, 2L)

  # Runs cut off by the ends of the series are kept on request only.
  all_runs <- weathergenr:::.find_runs(data, c(TRUE, TRUE, TRUE, TRUE, FALSE), complete = FALSE)
  expect_equal(all_runs$n_days, c(4L, 1L))
  expect_equal(nrow(weathergenr:::.find_runs(data, c(TRUE, TRUE, TRUE, TRUE, FALSE))), 0L)

  # A missing state ends a run, and a run does not pass from one cell to the next.
  gaps <- weathergenr:::.find_runs(data, c(TRUE, TRUE, NA, TRUE, TRUE), complete = FALSE)
  expect_equal(gaps$n_days, c(2L, 1L, 2L))
  two_cells <- rbind(data, transform(data, id = 2L))
  expect_equal(weathergenr:::.find_runs(two_cells, rep(TRUE, 10L), complete = FALSE)$n_days, c(5L, 5L))
})

test_that(".summarize_years counts days, spells and events of each year", {
  data <- make_known_series()
  spells <- weathergenr:::.find_spells(data)
  out <- weathergenr:::.summarize_years(data, spells, c("precip", "temp"), "temp", "temp")
  yearly <- out$yearly

  expect_equal(out$n_cells, 2L)
  expect_equal(yearly$year, 1:2)
  # Averages over the two cells; the second cell has no precipitation.
  expect_equal(yearly$precip, c(55, 2.5))
  expect_equal(yearly$wet_days, c(3, 0.5))
  expect_equal(yearly$very_wet_days, c(0.5, 0))
  expect_equal(yearly$max_1, c(30, 2.5))
  expect_equal(yearly$max_5, c(30, 2.5))
  # Sums over the cells of the complete spells that start in the year. The dry
  # spell from day 101 runs into the second year and counts in the first.
  expect_equal(yearly$wet_n, c(2, 1))
  expect_equal(yearly$wet_len, c(6, 1))
  expect_equal(yearly$dry_n, c(2, 0))
  expect_equal(yearly$dry_len, c(85 + 464, 0))
  expect_equal(yearly$heat_n, c(1, 0))
  expect_equal(yearly$heat_len, c(4, 0))
  expect_equal(yearly$cold_n, c(0, 1))
  expect_equal(yearly$cold_len, c(0, 3))

  expect_equal(out$record[["wettest_day_record"]], 30)
  expect_equal(out$record[["dry"]], 464)
  expect_equal(out$record[["wet"]], 5)
  expect_equal(out$record[["heat"]], 4)
  expect_equal(out$record[["cold"]], 3)

  stats <- weathergenr:::.order_free_statistics(yearly, out$n_cells, "temp")
  expect_equal(stats[["precip_annual_mean"]], 28.75)
  expect_equal(stats[["wet_days"]], 1.75)
  expect_equal(stats[["dry_spell_mean"]], 274.5)
  expect_equal(stats[["wet_spell_mean"]], 7 / 3)
  expect_equal(stats[["wettest_day_mean"]], 16.25)
  # One heat wave in two years and two cells.
  expect_equal(stats[["heat_waves"]], 0.25)
  expect_equal(stats[["heat_wave_mean"]], 4)
  expect_equal(stats[["cold_spells"]], 0.25)
  expect_equal(stats[["cold_spell_mean"]], 3)
})

test_that("a series without events has a frequency of zero and no length", {
  data <- make_known_series()
  data$temp <- 20
  out <- weathergenr:::.summarize_years(
    data, weathergenr:::.find_spells(data), c("precip", "temp"), "temp", "temp")

  expect_equal(out$yearly$heat_n, c(0, 0))
  expect_true(is.na(out$record[["heat"]]))
  stats <- weathergenr:::.order_free_statistics(out$yearly, out$n_cells, "temp")
  expect_equal(stats[["heat_waves"]], 0)
  expect_true(is.na(stats[["heat_wave_mean"]]))

  # Without the variables there are no event columns at all.
  none <- weathergenr:::.summarize_years(data, weathergenr:::.find_spells(data), "precip")
  expect_false(any(c("heat_n", "cold_n") %in% names(none$yearly)))
  expect_named(none$record, c("wettest_day_record", "dry", "wet"))
})

test_that(".detrend removes a linear trend and keeps the mean", {
  x <- c(1, 2, 4, 3, 6, 5, 8)
  detrended <- weathergenr:::.detrend(x)
  expect_equal(mean(detrended), mean(x))
  expect_equal(unname(stats::coef(stats::lm(detrended ~ seq_along(x)))[2]), 0)
  expect_equal(weathergenr:::.detrend(10 + 2 * 1:6), rep(17, 6))
  # Too short to estimate a trend.
  expect_equal(weathergenr:::.detrend(c(1, 5)), c(1, 5))
})

test_that(".ensemble_tables places the record among the realizations", {
  precip <- 1000 + c(40, -60, 10, 90, -30, 0, 70, -80, 20, 50, -10, -100)
  obs <- make_summary(precip)
  sims <- list(make_summary(precip), make_summary(precip * 1.5))

  out <- weathergenr:::.ensemble_tables(obs, sims, "precip", "precip", seed = 1)
  check <- out$ensemble_check
  fit <- out$fit_summary
  at <- function(key) check[check$statistic == key, ]
  differs <- function(key) unlist(fit[fit$statistic == key, c("rlz_1", "rlz_2")], use.names = FALSE)

  # Twelve observed years allow 1- and 3-year means, not 5- or 10-year means.
  expect_contains(check$statistic, c("driest_1yr", "driest_3yr", "wettest_3yr"))
  expect_false(any(c("driest_5yr", "driest_10yr") %in% check$statistic))
  expect_equal(at("driest_3yr")$observed, min(stats::filter(precip, rep(1 / 3, 3)), na.rm = TRUE))
  expect_equal(at("wettest_1yr")$observed, max(precip))

  expect_equal(at("precip_annual_mean")$observed, mean(precip))
  expect_equal(at("precip_annual_mean")$min, mean(precip))
  expect_equal(at("precip_annual_mean")$max, 1.5 * mean(precip))
  expect_equal(at("precip_annual_mean")$n_above, 1)
  expect_equal(at("precip_annual_mean")$bias, 25)
  expect_equal(unique(check$n_realizations), 2L)

  # The first realization is the record; the second is half as much again.
  expect_equal(differs("precip_annual_mean"), c(0, 50))
  expect_equal(differs("driest_3yr"), c(0, 50))
  # A correlation differs in its own units, and scaling leaves it unchanged.
  expect_equal(at("precip_annual_lag1")$difference, "absolute")
  expect_equal(differs("precip_annual_lag1"), c(0, 0))
  # Lengths differ in days: both realizations have the record's spells.
  expect_equal(at("dry_spell_longest")$difference, "absolute")
  expect_equal(differs("dry_spell_longest"), c(0, 0))
  expect_equal(at("wet_days")$difference, "percent")

  # The sampling range holds the record, is given only where the order of the
  # years does not matter, and marks the realization that lies outside it.
  mean_row <- at("precip_annual_mean")
  expect_true(mean_row$record_low < mean(precip) && mean(precip) < mean_row$record_high)
  expect_equal(mean_row$n_outside, 1)
  expect_true(is.na(at("driest_3yr")$record_low))
  expect_true(is.na(at("precip_annual_lag1")$n_outside))
  expect_identical(fit$outside_range[fit$statistic == "precip_annual_mean"], "rlz_2")
  expect_identical(fit$outside_range[fit$statistic == "driest_3yr"], "")

  # The same seed gives the same ranges and leaves no other trace.
  expect_identical(weathergenr:::.ensemble_tables(obs, sims, "precip", "precip", seed = 1), out)
  # Both tables have the same rows.
  expect_named(fit, c("statistic", "label", "observed", "difference", "rlz_1", "rlz_2", "outside_range"))
  shared <- c("statistic", "label", "observed", "difference")
  expect_identical(fit[shared], check[shared])
})

test_that(".ensemble_tables does not compare length-dependent statistics of unequal series", {
  precip <- 1000 + c(40, -60, 10, 90, -30, 0, 70, -80, 20, 50, -10, -100)
  obs <- make_summary(precip)
  short <- list(make_summary(precip[1:6] * 2))

  out <- weathergenr:::.ensemble_tables(obs, short, "precip", "precip", seed = 1)
  check <- out$ensemble_check
  by_length <- grepl("yr$|longest$|record$", check$statistic)

  expect_false(any(check$comparable[by_length]))
  expect_true(all(check$comparable[!by_length]))
  expect_true(all(is.na(check$n_above[by_length])))
  expect_true(all(is.na(check$bias[by_length])))
  # The values are still reported.
  expect_equal(check$median[check$statistic == "wettest_1yr"], max(precip[1:6]) * 2)
  fit <- out$fit_summary
  expect_true(all(is.na(fit$rlz_1[by_length])))
  expect_equal(fit$rlz_1[fit$statistic == "precip_annual_mean"],
               100 * (2 * mean(precip[1:6]) / mean(precip) - 1))
})

test_that(".ensemble_tables gives no sampling range for a short record", {
  obs <- make_summary(1000 + 10 * 1:6)
  out <- weathergenr:::.ensemble_tables(obs, list(obs), "precip", "precip")
  expect_true(all(is.na(out$ensemble_check$record_low)))
  expect_true(all(is.na(out$ensemble_check$n_outside)))
  expect_true(all(out$fit_summary$outside_range == ""))
})

test_that(".resolve_event_variables picks temperature variables and validates", {
  resolve <- weathergenr:::.resolve_event_variables
  expect_equal(resolve(c("precip", "temp", "temp_min", "temp_max")),
               list(heat = "temp_max", cold = "temp_min"))
  expect_equal(resolve(c("precip", "temp")), list(heat = "temp", cold = "temp"))
  expect_equal(resolve("precip"), list(heat = NULL, cold = NULL))
  expect_equal(resolve(c("precip", "rad"), heat_var = "rad"), list(heat = "rad", cold = NULL))

  expect_error(resolve(c("precip", "temp"), heat_var = "wind"), "heat_var")
  expect_error(resolve(c("precip", "temp"), cold_var = "precip"), "cold_var")
  expect_error(resolve(c("precip", "temp"), hot_q = 1), "hot_q")
  expect_error(resolve(c("precip", "temp"), cold_q = "low"), "cold_q")
})

test_that("the evaluation works for one cell, one realization, precipitation only and water years", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(11)

  make_grid <- function(first) {
    dates <- seq.Date(as.Date(first), by = "day", length.out = 13L * 366L)
    dates <- dates[format(dates, "%m-%d") != "02-29"][seq_len(12L * 365L)]
    data.frame(date = dates, precip = stats::rgamma(length(dates), shape = 0.4, scale = 8))
  }
  run <- function() {
    evaluate_weather_generator(
      daily_sim = list(list(make_grid("2030-10-01"))),
      daily_obs = list(make_grid("1990-10-01")),
      vars = "precip", n_realizations = 1, year_start_month = 10L,
      save_plots = FALSE, verbose = FALSE, seed = 3
    )
  }
  expect_no_warning(out <- run())

  check <- attr(out, "ensemble_check")
  fit <- attr(out, "fit_summary")
  expect_equal(grep("^rlz_", names(fit), value = TRUE), "rlz_1")
  expect_contains(check$statistic, c("precip_annual_mean", "driest_3yr", "wettest_5day_mean"))
  # No other variable: no annual means of them, no heat waves, no cold spells.
  expect_false(any(grepl("heat|cold|temp", check$statistic)))
  expect_true(all(check$comparable))
  expect_false(anyNA(check$record_low[check$statistic %in% c("precip_annual_mean", "wet_days")]))
  expect_equal(unique(check$n_realizations), 1L)
})

test_that("heat waves follow the chosen variable and quantile", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(12)

  make_grid <- function(first) {
    dates <- seq.Date(as.Date(first), by = "day", length.out = 3L * 365L)
    data.frame(date = dates, precip = stats::rgamma(length(dates), shape = 0.4, scale = 8),
               rad = stats::rnorm(length(dates), 200, 30))
  }
  run <- function(...) {
    out <- evaluate_weather_generator(
      daily_sim = list(list(make_grid("2031-01-01"))), daily_obs = list(make_grid("2001-01-01")),
      vars = c("precip", "rad"), n_realizations = 1, save_plots = FALSE, verbose = FALSE, ...
    )
    attr(out, "ensemble_check")
  }

  # No temperature variable: nothing is assumed about hot or cold days.
  expect_false(any(grepl("heat|cold", run()$statistic)))

  chosen <- run(heat_var = "rad", hot_q = 0.5)
  expect_contains(chosen$statistic, c("heat_waves", "heat_wave_mean", "heat_wave_longest"))
  expect_false(any(grepl("cold", chosen$statistic)))
  # Half of all days are hot, so runs of three or more are common.
  expect_gt(chosen$observed[chosen$statistic == "heat_waves"], 5)
})

test_that(".fit_summary_csv adds the interval, count and unit, and rounds", {
  keys <- c("precip_annual_mean", "dry_spell_mean", "precip_annual_lag1", "temp_annual_mean", "wind_annual_mean")
  fit <- data.frame(statistic = keys, label = LETTERS[1:5],
                    observed = c(2112.34, 10.0307, -0.016970, 0, 4.5678),
                    difference = c("percent", rep("absolute", 4)),
                    rlz_1 = c(-2.73066, NA, 0.0582, -0.5036, 0), rlz_12 = c(0.04, 1.996, 0, 0, 0),
                    outside_range = c("rlz_1", "", "", "", ""))
  # In another order than `fit`, to check that rows are matched by statistic
  check <- data.frame(statistic = keys, record_low = c(1950.2, 9.591, NA, -0.5, 4.4),
                      record_high = c(2280.7, 10.522, NA, 0, 4.7),
                      n_outside = c(1L, 0L, NA, 0L, 2L), n_realizations = 2L)[5:1, ]
  out <- .fit_summary_csv(fit, check)

  expect_named(out, c("statistic", "label", "observed", "ci_95", "outside_ci", "unit", "rlz_1", "rlz_12"))
  expect_identical(out$statistic, keys)
  expect_equal(out$observed, c(2112, 10.0, -0.0170, 0, 4.57))
  expect_identical(out$ci_95, c("1950 to 2281", "9.59 to 10.5", "-", "-0.500 to 0.00", "4.40 to 4.70"))
  expect_identical(out$outside_ci, c("1 of 2", "0 of 2", "-", "0 of 2", "2 of 2"))
  expect_identical(out$unit, c("%", "days", "-", "degC", "data unit"))
  expect_equal(out$rlz_1, c(-2.7, NA, 0.06, -0.50, 0))
  expect_equal(out$rlz_12, c(0, 2, 0, 0, 0))
})

test_that(".ensemble_check_csv gives the observed interval and the simulated range, median and bias", {
  check <- data.frame(
    statistic = c("precip_annual_mean", "dry_spell_longest", "wet_spell_mean"), label = LETTERS[1:3],
    observed = c(1234.5, 40, 2.30939), median = c(1200, 38, 2.22732),
    min = c(1100, 30, 2.17255), max = c(1300, 45, 2.26703), bias = c(-2.794, NA, -0.08207),
    n_above = c(2L, NA, 0L), n_realizations = 5L, record_low = c(1150, NA, 2.23756),
    record_high = c(1320, NA, 2.37485), n_outside = c(1L, NA, 3L),
    difference = c("percent", "absolute", "absolute"), comparable = c(TRUE, FALSE, TRUE)
  )
  out <- .ensemble_check_csv(check)

  expect_named(out, c("statistic", "label", "observed", "ci_95", "sim_range", "sim_median", "bias", "unit"))
  expect_equal(out$observed, c(1234, 40, 2.31))
  # No interval for an extreme, and no bias where the series differ in length
  expect_identical(out$ci_95, c("1150 to 1320", "-", "2.24 to 2.37"))
  expect_identical(out$sim_range, c("1100 to 1300", "30.0 to 45.0", "2.17 to 2.27"))
  expect_equal(out$sim_median, c(1200, 38, 2.23))
  expect_equal(out$bias, c(-2.8, NA, -0.08))
  expect_identical(out$unit, c("%", "days", "days"))
})
