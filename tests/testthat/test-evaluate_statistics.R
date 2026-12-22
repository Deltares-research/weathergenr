# Tests for R/evaluate_statistics.R

testthat::test_that("simulated data are summarized alike in parallel and in sequence", {
  set.seed(5)
  dates <- seq.Date(as.Date("2011-01-01"), by = "day", length.out = 365L * 2L)
  daily_sim <- lapply(1:3, function(r) {
    lapply(1:2, function(i) make_test_grid_df(dates, id_shift = i + r))
  })
  names(daily_sim) <- paste0("rlz_", 1:3)
  thresholds <- .summarize_observed_data(
    daily_sim[[1]], variables = c("precip", "temp"), grid_count = 2L,
    wet_quantile = 0.2, extreme_quantile = 0.8, heat_var = "temp", cold_var = "temp"
  )$mc_thresholds

  summarize <- function(...) {
    .summarize_simulated_data(
      daily_sim, n_realizations = 3L, variables = c("precip", "temp"),
      mc_thresholds = thresholds,
      heat_var = "temp", cold_var = "temp", seed = 1, ...
    )
  }

  testthat::expect_identical(
    summarize(parallel = TRUE, n_cores = 2L),
    summarize(parallel = FALSE)
  )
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
