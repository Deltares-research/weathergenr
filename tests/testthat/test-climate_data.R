test_that("bundled climate files read as complete, physically consistent records", {
  files <- list.files(
    system.file("extdata", "climates", package = "weathergenr"),
    pattern = "\\.nc$", full.names = TRUE
  )
  expect_length(files, 12)

  for (f in files) {
    x <- read_netcdf(f)
    label <- basename(f)
    expect_equal(x$date, seq(as.Date("1981-01-01"), as.Date("2023-12-31"), by = "day"), label = label)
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
