test_that("R planner agrees with the language-agnostic measured-width fixtures", {
  fixtures <- utils::read.csv(test_path("fixtures", "panel-layout.csv"))
  for (i in seq_len(nrow(fixtures))) {
    row <- fixtures[i, ]
    call <- function() .choose_panel_grid(row$panel_count, c(3, 2),
      c(row$width_3_mm, row$width_2_mm), row$max_width_mm)
    if (row$expected_columns == 0) {
      expect_error(call(), "do not fit")
    } else {
      expect_equal(unname(call()), c(row$expected_columns, row$expected_rows),
                   info = row$case)
    }
  }
  expect_equal(.choose_panel_grid(1, 1, 90, 180), c(columns = 1, rows = 1))
  expect_equal(.choose_panel_grid(2, c(3, 2), c(250, 170), 180),
               c(columns = 2, rows = 1))
})

test_that("physical panel layouts preserve size, type and input plots", {
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) +
    ggplot2::geom_point() + theme_weathergenr(base_size = 7)
  for (count in c(1, 2, 3, 4, 9)) {
    width <- if (count == 9) 270 else 180
    result <- arrange_weather_panels(rep(list(p), count), max_width_mm = width)
    layout <- attr(result, "weathergenr_panel_layout")
    expect_equal(layout$columns, if (count == 1) 1 else if (count == 9) 3 else 2)
    expect_equal(layout$rows, ceiling(count / layout$columns))
    expect_lte(layout$canvas_mm[["width"]], width + 1e-6)
    expect_equal(layout$panel_width_mm, 70)
    expect_equal(layout$panel_height_mm, 70)
    expect_equal(p$theme$text$size, 7)
  }
  expect_error(arrange_weather_panels(list(p, p), max_width_mm = 100), "do not fit")
  expect_error(arrange_weather_panels(list()), "nonempty")
  expect_error(arrange_weather_panels(list(p), preferred_columns = 1), "at least two")
})

test_that("panel measurement falls back when a bitmap device does not open", {
  path <- tempfile(fileext = ".png")
  on.exit(unlink(path), add = TRUE)
  opened <- length(grDevices::dev.list())
  working <- c(if (capabilities("cairo")) "cairo", getOption("bitmapType"), "quartz")
  device <- .open_measuring_device(path, 100, 72, types = c("unavailable", working))
  expect_length(grDevices::dev.list(), opened + 1L)
  grDevices::dev.off(device)
  expect_error(.open_measuring_device(path, 100, 72, types = "unavailable"), "bitmap device")
  expect_length(grDevices::dev.list(), opened)
})

test_that("compact style is opt-in and preserves annual values, RNG and defaults", {
  sim <- expand.grid(year = 1:6, rlz = 1:2)
  sim$stat <- "mean"
  sim$variable <- "precip"
  sim$Simulated <- seq_len(nrow(sim)) / 2
  obs <- data.frame(year = 1:6, stat = "mean", variable = "precip", Observed = 1:6)
  original <- .create_annual_precip_plot(sim, obs, list(), FALSE, FALSE, NULL)
  before <- ggplot2::ggplot_build(original)
  aes_before <- lapply(original$layers, function(layer) layer$aes_params)
  .set_seed_fixed_kind(42)
  seed <- .Random.seed
  result <- style_weather_plot(original, "annual_precip")
  expect_identical(.Random.seed, seed)
  expect_identical(lapply(original$layers, function(layer) layer$aes_params), aes_before)
  after <- ggplot2::ggplot_build(result)
  # Position columns differ by layer: the band has ymin/ymax, the mean line
  # yintercept, the series x and y.
  for (i in seq_along(before$data)) {
    cols <- intersect(c("x", "y", "ymin", "ymax", "yintercept", "PANEL", "group"),
                      names(before$data[[i]]))
    expect_identical(before$data[[i]][cols], after$data[[i]][cols])
  }
  # One panel per series, observed first.
  expect_identical(levels(after$layout$layout$series),
                   c("Observed", "Realization 1", "Realization 2"))
  geoms <- vapply(result$layers, function(l) class(l$geom)[1], character(1))
  sim_line <- which(geoms == "GeomLine")[1]
  obs_line <- which(geoms == "GeomLine")[2]
  expect_equal(result$layers[[sim_line]]$aes_params$alpha, 0.6)
  expect_equal(result$layers[[obs_line]]$aes_params$linewidth, 0.45)
  # The observed band and mean line are recoloured but keep their own weight.
  band <- result$layers[[which(geoms == "GeomRect")]]$aes_params
  mean_line <- result$layers[[which(geoms == "GeomHline")]]$aes_params
  expect_identical(band$fill, "#0D38E0")
  expect_identical(band$alpha, original$layers[[which(geoms == "GeomRect")]]$aes_params$alpha)
  expect_identical(mean_line$colour, "#0D38E0")
  expect_identical(mean_line$linewidth,
                   original$layers[[which(geoms == "GeomHline")]]$aes_params$linewidth)
  expect_equal(result$labels$x, "Serial year")
  expect_error(style_weather_plot(original, "unknown"), "stable plot ID")
  short <- .create_annual_precip_plot(sim[sim$year <= 2, ], obs[obs$year <= 2, ],
    list(), FALSE, FALSE, NULL)
  expect_no_error(style_weather_plot(short, "annual_precip"))
  empty <- .create_annual_precip_plot(sim[sim$year == 1, ], obs[obs$year == 1, ],
    list(), FALSE, FALSE, NULL)
  expect_no_error(style_weather_plot(empty, "annual_precip"))
})

test_that("compact facets handle four variables and keep singleton units", {
  daily <- expand.grid(variable = c("precip", "temp", "temp_min", "temp_max"),
    mon = 1:3, rlz = 1:2)
  daily$stat <- "mean"
  daily$Observed <- daily$mon + as.integer(daily$variable)
  daily$Simulated <- daily$Observed + daily$rlz / 10
  original <- .create_daily_mean_plot(daily, list(alpha = 0.3), FALSE, FALSE, NULL)
  result <- style_weather_plot(original, "daily_mean")
  expect_equal(attr(result, "weathergenr_panel_layout")$rows, 2)
  expect_equal(attr(result, "weathergenr_panel_layout")$columns, 2)
  expect_equal(.diagnostic_panel_letter(27), "aa")
  singleton <- daily[daily$variable == "temp_min", ]
  p <- .create_daily_mean_plot(singleton, list(alpha = 0.3), FALSE, FALSE, NULL)
  styled <- style_weather_plot(p, "daily_mean", plot_style = list(
    theme = ggplot2::theme(strip.text = ggplot2::element_text(size = 9))))
  expect_match(styled[[1]]$labels$x, "Observed daily mean")
  expect_match(styled[[1]]$labels$x, "\u00b0C", fixed = TRUE)
  expect_s3_class(styled[[1]]$theme$strip.text, "element_blank")
  monthly <- .create_monthly_cycle_plot(singleton, list(), FALSE, FALSE, NULL)
  styled <- style_weather_plot(monthly, "monthly_cycle")
  expect_equal(styled[[1]]$labels$y, "Minimum temperature (\u00b0C)")
  simulated <- expand.grid(variable = "temp_min", rlz = 1:2,
    year = 2001:2004, mon = 1:12)
  simulated$stat <- "mean"
  simulated$Simulated <- simulated$mon + simulated$rlz + simulated$year / 1000
  observed <- simulated[simulated$rlz == 1, ]
  observed$rlz <- NULL
  observed$Observed <- observed$Simulated - 0.2
  observed$Simulated <- NULL
  p <- .create_monthly_pattern_plot(simulated, observed, "temp_min",
    list(colors = c(Observed = "blue", Simulated = "black")),
    FALSE, FALSE, NULL)
  styled <- style_weather_plot(p, "annual_pattern_temp_min")
  expect_equal(styled[[1]]$labels$y, "Mean (\u00b0C)")
})

test_that("the conditional correlation figure leaves out a regime without values", {
  cond <- expand.grid(id1 = 1:4, rlz = 1:3, regime = c("all", "wet", "dry"),
    stringsAsFactors = FALSE)
  cond$id2 <- cond$id1
  cond$variable1 <- "precip"
  cond$variable2 <- "temp"
  cond$Observed <- cond$id1 / 10
  cond$Simulated <- cond$Observed + cond$rlz / 100
  # An arid climate has too few wet days to report a wet-day correlation.
  cond[cond$regime == "wet", c("Observed", "Simulated")] <- NA_real_
  p <- .create_precip_cond_cor_plot(cond, list(alpha = 0.4), FALSE, FALSE, NULL)
  built <- expect_no_warning(ggplot2::ggplot_build(p))
  expect_equal(as.character(built$layout$layout$regime), c("all", "dry"))
  styled <- style_weather_plot(p, "precip_cond_cor")
  expect_equal(nrow(attr(styled, "weathergenr_panel_layout")$cells), 2)
})

test_that("compact panels reproduce the layers and axis ranges of the faceted original", {
  # style_weather_plot() splits a faceted diagnostic into one plot per panel
  # without rebuilding the original, so the equivalence is asserted here.
  expect_same_panels <- function(original, styled, ranges = TRUE) {
    before <- ggplot2::ggplot_build(original)
    expect_identical(.facet_layout(original), before$layout$layout)
    key <- function(plot) vapply(plot$layers, function(layer)
      paste(class(layer$geom)[1], class(layer$stat)[1]), character(1))
    # Restyling reorders the comparison layers; the monthly lines keep their order.
    reordered <- !anyDuplicated(key(original))
    panels <- seq_len(nrow(before$layout$layout))
    expect_equal(nrow(attr(styled, "weathergenr_panel_layout")$cells), length(panels))
    for (i in panels) {
      after <- ggplot2::ggplot_build(styled[[i]])
      for (j in seq_along(after$data)) {
        k <- if (reordered) match(key(styled[[i]])[j], key(original)) else j
        expected <- before$data[[k]]
        expected <- expected[as.integer(expected$PANEL) == i, , drop = FALSE]
        cols <- intersect(c("x", "y", "ymin", "lower", "middle", "upper", "ymax"),
                          names(expected))
        expect_equal(as.list(after$data[[j]][cols]), as.list(expected[cols]),
                     tolerance = 0, ignore_attr = TRUE)
      }
      if (ranges) for (axis in c("x.range", "y.range")) {
        expect_equal(after$layout$panel_params[[1]][[axis]],
                     before$layout$panel_params[[i]][[axis]], tolerance = 0)
      }
    }
  }
  daily <- expand.grid(variable = c("precip", "temp", "temp_min", "temp_max"),
    mon = 1:3, rlz = 1:2)
  daily$stat <- "mean"
  daily$Observed <- daily$mon + as.integer(daily$variable)
  daily$Simulated <- daily$Observed + daily$rlz / 10
  p <- .create_daily_mean_plot(daily, list(alpha = 0.3), FALSE, FALSE, NULL)
  expect_same_panels(p, style_weather_plot(p, "daily_mean"))
  p <- .create_monthly_cycle_plot(daily, list(), FALSE, FALSE, NULL)
  expect_same_panels(p, style_weather_plot(p, "monthly_cycle"))

  cond <- expand.grid(id1 = 1:4, rlz = 1:3, regime = c("all", "wet", "dry"),
    variable2 = c("temp", "temp_min"), stringsAsFactors = FALSE)
  cond$id2 <- cond$id1
  cond$variable1 <- "precip"
  cond$Observed <- cond$id1 / 10 + (cond$regime == "dry") / 5
  cond$Simulated <- cond$Observed + cond$rlz / 100
  p <- .create_precip_cond_cor_plot(cond, list(alpha = 0.4), FALSE, FALSE, NULL)
  expect_same_panels(p, style_weather_plot(p, "precip_cond_cor"))

  simulated <- expand.grid(variable = "precip", rlz = 1:2, year = 2001:2004,
    mon = 1:12, stat = c("mean", "sd"), stringsAsFactors = FALSE)
  simulated$Simulated <- simulated$mon + simulated$rlz + simulated$year / 1000 +
    (simulated$stat == "sd") * 3
  observed <- simulated[simulated$rlz == 1, ]
  observed$rlz <- NULL
  observed$Observed <- observed$Simulated - 0.2
  observed$Simulated <- NULL
  p <- .create_monthly_pattern_plot(simulated, observed, "precip",
    list(colors = c(Observed = "blue", Simulated = "black")), FALSE, FALSE, NULL)
  expect_same_panels(p, style_weather_plot(p, "annual_pattern_precip"), ranges = FALSE)

  expect_error(arrange_weather_panels(list(p)), "exactly one panel")
})