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

test_that("arranged plots must have one panel each", {
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point() +
    ggplot2::facet_wrap(~cyl)
  expect_error(arrange_weather_panels(list(p)), "exactly one panel")
})
