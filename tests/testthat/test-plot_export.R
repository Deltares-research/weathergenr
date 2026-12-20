# Functions tested (relative paths):
# - R/plot_export.R: theme_weathergenr(), .base_size_for(), .panel_dims(),
#   export_weather_plot()

################################################################################
# .base_size_for()
################################################################################

testthat::test_that(".base_size_for grows with figure extent", {
  testthat::expect_equal(.base_size_for(c(8, 9.1)), 12)
  testthat::expect_lt(.base_size_for(c(8, 5.1)), 12)
  testthat::expect_gt(.base_size_for(c(12, 9.1)), 12)
})

testthat::test_that(".base_size_for clamps both ends", {
  testthat::expect_equal(.base_size_for(c(1, 1)), 9)
  testthat::expect_equal(.base_size_for(c(60, 60)), 16)
})


################################################################################
# .panel_dims()
################################################################################

# One fixture per layout the package actually produces. These are the assertions
# that bind the facet_grid defect: the previous implementation read
# p$facet$params$ncol/nrow, which facet_grid never populates.

make_facet_data <- function() {
  data.frame(
    x = 1:24, y = 1:24,
    g = rep(letters[1:4], 6),
    regime = rep(c("dry", "normal", "wet"), 8),
    variable = rep(c("m", "n"), 12)
  )
}

testthat::test_that(".panel_dims reads an explicit facet_wrap grid", {
  d <- make_facet_data()
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~ g, ncol = 2, nrow = 2)

  testthat::expect_equal(.panel_dims(p), c(ncol = 2L, nrow = 2L))
})

testthat::test_that(".panel_dims infers a facet_wrap grid given only nrow", {
  # warm_annual_stats is facet_wrap(~par, nrow = 1) with no ncol, so the number
  # of columns exists only in the built layout.
  d <- make_facet_data()
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~ g, nrow = 1)

  testthat::expect_equal(.panel_dims(p), c(ncol = 4L, nrow = 1L))
})

testthat::test_that(".panel_dims reads a facet_grid layout", {
  # The regression test for the reported defect. precip_conditional_correlations
  # is facet_grid(regime ~ variable) with three regimes; the previous exporter
  # returned 2x2 here and wrote three rows of panels into a two-row canvas.
  d <- make_facet_data()
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point() +
    ggplot2::facet_grid(regime ~ variable)

  testthat::expect_equal(.panel_dims(p), c(ncol = 2L, nrow = 3L))
})

testthat::test_that(".panel_dims returns a single panel for an unfaceted plot", {
  d <- make_facet_data()
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_point()

  testthat::expect_equal(.panel_dims(p), c(ncol = 1L, nrow = 1L))
})

testthat::test_that(".panel_dims handles a plot built from an empty ggplot()", {
  # $data is a waiver rather than a data frame.
  d <- make_facet_data()
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(data = d, ggplot2::aes(.data$x, .data$y))

  testthat::expect_equal(.panel_dims(p), c(ncol = 1L, nrow = 1L))
})

testthat::test_that(".panel_dims treats a patchwork as a single canvas", {
  # patchwork exposes no stable accessor for its grid, so the contract is that
  # it degrades to 1x1 without erroring and the call site passes `size`.
  d <- make_facet_data()
  one <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_point()

  pw <- one + one
  testthat::expect_no_error(.panel_dims(pw))
  testthat::expect_equal(.panel_dims(pw), c(ncol = 1L, nrow = 1L))
})


################################################################################
# theme_weathergenr()
################################################################################

testthat::test_that("theme_weathergenr is a complete theme distinguishable from its neighbours", {
  th <- theme_weathergenr()

  testthat::expect_s3_class(th, "theme")

  # panel.border$colour is the discriminator the plot tests use, because it
  # separates all three themes this package used to mix. panel.background$fill
  # does not: theme_light() and theme_bw() both give white.
  testthat::expect_identical(th$panel.border$colour,
                             ggplot2::theme_light()$panel.border$colour)
  testthat::expect_false(
    identical(th$panel.border$colour, ggplot2::theme_bw()$panel.border$colour)
  )
  testthat::expect_false(
    identical(th$panel.border$colour, ggplot2::theme_grey()$panel.border$colour)
  )
})

testthat::test_that("theme_weathergenr defaults to base_size 12 and scales with it", {
  # 12 matches what the evaluation pipeline produced before this existed, so the
  # standardization moves geometry without also moving type size.
  testthat::expect_equal(theme_weathergenr()$text$size, 12)
  testthat::expect_equal(theme_weathergenr(base_size = 9)$text$size, 9)
})

testthat::test_that("theme_weathergenr title sizes are relative, not absolute", {
  # They were flat 14 and 10 points, which would have been stranded by any
  # change to base_size.
  th <- theme_weathergenr()
  testthat::expect_s3_class(th$plot.title$size, "rel")
  testthat::expect_s3_class(th$plot.subtitle$size, "rel")
})

testthat::test_that("theme_weathergenr rejects a nonsense base_size", {
  testthat::expect_error(theme_weathergenr(base_size = -1), "positive")
  testthat::expect_error(theme_weathergenr(base_size = c(10, 12)), "single")
})


################################################################################
# export_weather_plot()
################################################################################

local_ggsave_recorder <- function(env = parent.frame()) {
  calls <- new.env(parent = emptyenv())
  calls$args <- list()
  testthat::local_mocked_bindings(
    ggsave = function(...) {
      calls$args[[length(calls$args) + 1L]] <- list(...)
      invisible(NULL)
    },
    .package = "weathergenr",
    .env = env
  )
  calls
}

make_point_plot <- function() {
  ggplot2::ggplot(mtcars, ggplot2::aes(.data$wt, .data$mpg)) + ggplot2::geom_point()
}

testthat::test_that("export_weather_plot sets units, dpi, background and an optional device", {
  rec <- local_ggsave_recorder()
  export_weather_plot(make_point_plot(), "f.png")
  a <- rec$args[[1]]
  testthat::expect_identical(a$units, "in")
  testthat::expect_identical(a$bg, "white")
  testthat::expect_equal(a$dpi, 300)
  testthat::expect_equal(c(a$width, a$height), c(4, 4.5))

  # ggsave() infers the device from the extension when the argument is absent;
  # an explicit NULL is not the same thing.
  testthat::expect_false("device" %in% names(a))
  export_weather_plot(make_point_plot(), "g.png", device = grDevices::png)
  testthat::expect_true("device" %in% names(rec$args[[2]]))
})

testthat::test_that("export_weather_plot sizes a plot of your own from its panels", {
  rec <- local_ggsave_recorder()
  p <- make_point_plot() + ggplot2::facet_wrap(~ cyl, nrow = 1)
  out <- export_weather_plot(p, "f.png")
  testthat::expect_equal(c(rec$args[[1]]$width, rec$args[[1]]$height), c(12, 4.5))
  testthat::expect_equal(out$theme$text$size, .base_size_for(c(12, 4.5)))
  export_weather_plot(p, "f.png", width = 254)
  testthat::expect_equal(c(rec$args[[2]]$width, rec$args[[2]]$height), c(10, 4.5))
})
