test_that("bundled climate files read as complete, physically consistent records", {
  files <- list.files(
    system.file("extdata", "climates", package = "weathergenr"),
    pattern = "\\.nc$", full.names = TRUE
  )
  expect_length(files, 8)

  for (f in files) {
    x <- read_netcdf(f)
    label <- basename(f)
    expect_equal(x$date, seq(as.Date("1981-01-01"), as.Date("2025-12-31"), by = "day"), label = label)
    expect_equal(nrow(x$grid), 4, label = label)

    cells <- do.call(rbind, x$data)
    expect_named(cells, c("precip", "temp", "temp_min", "temp_max"), label = label)
    expect_false(anyNA(cells), label = label)
    expect_true(all(cells$precip >= 0), label = label)
    expect_true(all(cells$temp_min <= cells$temp & cells$temp <= cells$temp_max), label = label)
    # Catches Kelvin or unscaled values.
    expect_true(all(cells$temp_min > -60 & cells$temp_max < 60), label = label)
  }
})

test_that("a nearly rain-free climate is generated and evaluated without warnings", {
  # Two wet days in each year, as in a hyper-arid desert.
  dates <- seq(as.Date("1991-01-01"), as.Date("2010-12-31"), by = "day")
  year <- format(dates, "%Y")
  set.seed(1)
  rain <- numeric(length(dates))
  for (y in unique(year)) {
    rain[sample(which(year == y & format(dates, "%m-%d") != "02-29"), 2)] <- runif(2, 1.5, 9)
  }
  temp <- 25 + 8 * sin(2 * pi * as.numeric(format(dates, "%j")) / 365) + rnorm(length(dates))
  obs <- lapply(c(1, 0.8), function(k) {
    data.frame(precip = k * rain, temp = temp, temp_min = temp - 6, temp_max = temp + 6)
  })
  grid <- data.frame(id = 1:2, xind = 1:2, yind = 1L, x = c(0, 1), y = 0)

  out_dir <- tempfile("dry")
  expect_no_warning(utils::capture.output(
    out <- run_weather_generator(
      obs_data = obs, obs_grid = grid, obs_dates = dates, out_dir = out_dir,
      config = list(
        vars = names(obs[[1]]), n_realizations = 2L, n_years = 20L, warm_pool_size = 500L,
        seed = 1L, parallel = FALSE, verbose = FALSE, save_plots = FALSE
      )
    )
  ))
  expect_false(anyNA(out$gen_output$resampled))
  check <- attr(out$evaluation, "ensemble_check")
  mean_rain <- check[check$statistic == "precip_annual_mean", ]
  expect_equal(mean_rain$observed, 0.9 * sum(rain) / 20, tolerance = 1e-6)
  expect_gt(mean_rain$min, 0)

  # Both tables are saved without being asked for.
  for (name in c("ensemble_check", "fit_summary")) {
    saved <- utils::read.csv(file.path(out_dir, paste0(name, ".csv")))
    full <- attr(out$evaluation, name)
    full <- if (name == "fit_summary") .fit_summary_csv(full, check) else .ensemble_check_csv(full)
    expect_named(saved, names(full))
    expect_equal(saved$observed, full$observed)
  }
})

test_that("the Haughton example data are complete", {
  x <- read_netcdf(system.file("extdata", "haughton_era5_data.nc", package = "weathergenr"))

  expect_length(x$data, 12L)
  expect_identical(range(x$date), as.Date(c("1961-01-01", "2020-12-31")))
  expect_true(all(diff(x$date) == 1))
  for (cell in x$data) {
    expect_named(cell, c("precip", "temp", "temp_min", "temp_max"))
    expect_false(anyNA(cell))
    expect_true(all(cell$precip >= 0 & cell$temp_min <= cell$temp & cell$temp <= cell$temp_max))
  }
})
