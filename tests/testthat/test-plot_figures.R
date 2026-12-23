# The shared design in R/plot_figures.R and its rebuild by style_weather_plot().

make_scatter <- function(values = 1:6, panel_count = 4, ...) {
  d <- expand.grid(key = seq_along(values), rlz = 1:3, panel = letters[seq_len(panel_count)],
                   stringsAsFactors = FALSE)
  d$Observed <- values[d$key]
  d$Simulated <- d$Observed + (d$rlz - 2) / 10
  titles <- stats::setNames(paste("Panel", letters[seq_len(panel_count)]),
                            letters[seq_len(panel_count)])
  .scatter_panels(d, titles, ...)
}

make_power_plot <- function(...) {
  series <- 5 + sin(seq_len(40) / 2)
  w <- analyze_wavelet_spectrum(series, mode = "complete", seed = 1)
  plot_wavelet_power(series, period = w$period, power = w$power, gws = w$gws,
                     gws_signif = w$gws_signif, coi = w$coi, signif_mask = w$sigm, ...)
}

test_that("figures of one type share their widths and panel proportions", {
  # Square panels: the same height per row in every grid on the same page width.
  expect_equal(unname(.figure_canvas("scatter", 4, 1)), c(180, 52))
  expect_equal(unname(.figure_canvas("scatter", 3, 2)), c(180, 127))
  for (columns in 1:4) {
    one <- .figure_canvas("scatter", columns, 1)
    two <- .figure_canvas("scatter", columns, 2)
    expect_equal(one[["width"]], two[["width"]])
    expect_equal(two[["height"]] - one[["height"]], one[["width"]] / columns)
  }
  expect_equal(unname(.figure_canvas("months", 3, 1)), c(180, 58))
  # No figure is wider than a journal page.
  types <- c("scatter", "months", "wide", "tall", "small")
  for (type in types) expect_lte(.figure_canvas(type, 12, 3)[["width"]], 180)
})

test_that("a point keeps its own range when two observed values are equal", {
  p <- make_scatter(values = c(1, 1, 2), panel_count = 1)[[1]]
  expect_equal(nrow(p$data), 3)
  expect_equal(p$data$highest - p$data$lowest, rep(0.2, 3))
})

test_that("scatter axes are equal, share a span on request and stop at the largest value", {
  limits <- function(p) p$coordinates$limits
  for (p in make_scatter()) expect_equal(limits(p)$x, limits(p)$y)
  d <- data.frame(panel = rep(c("a", "b"), each = 4), key = rep(1:2, 4), rlz = rep(1:2, each = 2),
                  Observed = c(0.1, 0.5, 0.1, 0.5, 0.97, 0.99, 0.97, 0.99))
  d$Simulated <- d$Observed
  p <- .scatter_panels(d, c(a = "A", b = "B"), same_span = TRUE, upper = 1)
  expect_equal(diff(limits(p[[1]])$x), diff(limits(p[[2]])$x))
  expect_equal(limits(p[[2]])$x[[2]], 1)
  expect_gte(length(.scatter_axis(c(10.9, 18.3))$breaks), 2)
  # One point still has an axis, also on a log scale.
  expect_gt(diff(.scatter_axis(c(3, 3))$limits), 0)
  expect_gt(diff(.scatter_axis(c(3, 3), log = TRUE)$limits), 0)
  expect_null(.scatter_panels(d[0, ], c(a = "A")))
})

test_that("a scatter point is the median and range of its realizations", {
  # Key "1" occurs in both panels, and point 2 of panel a has one realization less.
  d <- data.frame(panel = c("a", "b", "a", "a", "b", "a", "a"), key = c("1", "1", "2", "1", "1", "2", "1"),
                  Observed = c(10, 20, 30, 10, 20, 30, 10), Simulated = c(12, 21, 28, 8, 25, 33, 9))
  out <- .point_ranges(d)
  out <- out[order(out$panel, out$key), ]
  expect_equal(out$panel, c("a", "a", "b"))
  expect_equal(out$key, c("1", "2", "1"))
  expect_equal(out$Observed, c(10, 30, 20))
  expect_equal(out$Simulated, c(9, 30.5, 23))
  expect_equal(out$lowest, c(8, 28, 21))
  expect_equal(out$highest, c(12, 33, 25))
})

test_that("captions stay outside the figure unless asked for", {
  calls <- list()
  local_mocked_bindings(ggsave = function(...) calls[[length(calls) + 1L]] <<- list(...))
  p <- make_power_plot()
  expect_match(figure_captions(list(obs = p)), "^Wavelet analysis")
  expect_named(figure_captions(list(obs = p, other = ggplot2::ggplot())), "obs")
  expect_error(figure_captions("a"), "figure")

  export_weather_plot(p, "f.png")
  export_weather_plot(p, "f.png", caption = TRUE)
  expect_null(calls[[1]]$plot$patches$annotation$caption)
  expect_match(calls[[2]]$plot$patches$annotation$caption, "^Wavelet analysis")
  # The page grows by the text, so the panels keep their size.
  expect_equal(calls[[2]]$width, calls[[1]]$width)
  expect_gt(calls[[2]]$height, calls[[1]]$height)
  expect_warning(export_weather_plot(ggplot2::ggplot(), "f.png", caption = TRUE), "no caption")
})

test_that("a drawn caption is as wide as the panels", {
  text <- paste(rep("Points show the median of all realizations.", 12), collapse = " ")
  # Wide axis labels move the panel to the right
  labelled <- function(label) {
    ggplot2::ggplot(data.frame(x = 1:2, y = label), ggplot2::aes(x, y)) + ggplot2::geom_point()
  }
  narrow <- labelled(c("a", "b"))
  wide <- labelled(c("a", "a label that takes a lot of room"))
  devices <- grDevices::dev.list()
  a <- .fit_caption(narrow, text, 180)
  b <- .fit_caption(wide, text, 180)
  expect_identical(grDevices::dev.list(), devices)
  expect_gt(b$indent, a$indent + 20)
  expect_gt(length(b$lines), length(a$lines))
  expect_equal(paste(b$lines, collapse = " "), text)

  # One plot is aligned by ggplot2, a composition by the indent
  sized <- function(p) {
    attr(p, "weathergenr_geometry") <- list(size = c(180, 90) / 25.4)
    p
  }
  expect_equal(.annotate_figure(sized(wide), caption = text)$theme$plot.caption.position, "panel")
  both <- patchwork::wrap_plots(wide, narrow)
  margin <- .annotate_figure(sized(both), caption = text)$patches$annotation$theme$plot.caption$margin
  expect_equal(grid::convertUnit(margin[4], "mm", valueOnly = TRUE),
               .fit_caption(both, text, 180)$indent)

  # The caption starts where the first panel starts
  table <- patchwork::patchworkGrob(.annotate_figure(sized(both), caption = text))
  at <- function(name) min(table$layout$l[startsWith(table$layout$name, name)])
  between <- sum(table$widths[seq(at("caption"), at("panel") - 1L)])
  expect_equal(grid::convertWidth(between, "mm", valueOnly = TRUE),
               grid::convertUnit(margin[4], "mm", valueOnly = TRUE), tolerance = 0.1)

  # A title starts at the same place, with or without a caption
  title <- .annotate_figure(sized(both), title = "Title")$patches$annotation$theme$plot.title$margin
  expect_equal(grid::convertUnit(title[4], "mm", valueOnly = TRUE),
               grid::convertUnit(margin[4], "mm", valueOnly = TRUE))
  expect_equal(.annotate_figure(sized(wide), title = "Title")$theme$plot.title.position, "panel")

  # PDF files draw the text larger, so fewer words fit on a line
  expect_gt(nchar(a$lines[[1L]]), nchar(.fit_caption(narrow, text, 180, pdf = TRUE)$lines[[1L]]))
})

test_that("a title and a caption can be drawn together", {
  calls <- list()
  local_mocked_bindings(ggsave = function(...) calls[[length(calls) + 1L]] <<- list(...))
  dir <- tempfile("wgr-titles-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  height <- function(show_title, plot_caption, figure) {
    .save_figure(figure, "f.png", dir, show_title = show_title, plot_caption = plot_caption)
    calls[[length(calls)]]$height
  }
  grid <- make_power_plot()
  plain <- height(FALSE, FALSE, grid)
  expect_gt(height(TRUE, FALSE, grid), plain)
  expect_gt(height(TRUE, TRUE, grid), calls[[2]]$height)
  drawn <- calls[[3]]$plot$patches$annotation
  expect_match(drawn$title, "^Wavelet power")
  expect_match(drawn$caption, "^Wavelet analysis")

  # One panel keeps its own title, which names the variable and unit.
  daily <- data.frame(variable = "precip", mon = 1:3, rlz = 1, id = 1, stat = "mean",
                      Observed = 1:3, Simulated = 1:3)
  one <- .build_figure(".daily_figure", list(stats = daily, stat = "mean"))
  height(TRUE, TRUE, one)
  labels <- calls[[4]]$plot$labels
  expect_match(labels$subtitle, "mm/day")
  expect_identical(labels$title, attr(one, "weathergenr_title"))
  expect_match(labels$caption, "single realization")
})

test_that("captions state the settings of the run", {
  expect_equal(vapply(c(1, 2, 3, 11, 20, 82, 2.5), .ordinal, ""),
               c("1st", "2nd", "3rd", "11th", "20th", "82nd", "2.5th"))
  stats <- data.frame(mean = 1:2, sd = 1:2, tail_low = 1:2, tail_high = 1:2, min3 = 1:2,
                      max3 = 1:2, min5 = 1:2, max5 = 1:2)
  expect_match(.warm_stats_figure(stats, tail_p = c(0.1, 0.9))$caption, "10th percentile.*the 90th;")
  expect_equal(.significance_label(0.975), "97.5% significance")
  expect_equal(.significance_label(0.8), "80% significance")
})

test_that("the caption file keeps the entries of earlier calls", {
  dir <- tempfile("wgr-captions-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "figure_captions.md")
  .write_figure_captions(dir, c(a.png = "First (\u00b0C).", b.png = "Second."))
  .write_figure_captions(dir, c(b.png = "Changed.", c.png = "Third."))
  once <- readLines(path, encoding = "UTF-8")
  expect_equal(once, c("# Figure captions", "", "## a.png", "", "First (\u00b0C).", "",
                       "## b.png", "", "Changed.", "", "## c.png", "", "Third."))
  .write_figure_captions(dir, c(c.png = "Third."))
  expect_equal(readLines(path, encoding = "UTF-8"), once)
})

test_that("style_weather_plot draws a diagnostic again with another style or layout", {
  p <- make_power_plot()
  .set_seed_fixed_kind(42)
  seed <- .Random.seed
  styled <- style_weather_plot(p, "obs_power_spectra",
                               plot_style = list(colors = c(observed = "orange")))
  expect_identical(.Random.seed, seed)
  color <- function(p) {
    ggplot2::ggplot_build(p[[2]])$plot$scales$get_scales("colour")$map("Observed")
  }
  expect_equal(unname(color(styled)), "orange")
  expect_equal(styled[[2]]$data, p[[2]]$data)
  # Without a style the figure keeps the one it has.
  expect_equal(unname(color(style_weather_plot(styled, "obs_power_spectra"))), "orange")

  expect_error(style_weather_plot(p, "unknown"), "stable plot ID")
  expect_error(style_weather_plot(p, "obs_power_spectra", panel_layout = list(size = 1)),
               "panel_layout")
  expect_error(style_weather_plot(ggplot2::ggplot(), "daily_mean"), "not a diagnostic")
})

test_that("panel_layout gives the panels of a diagnostic a fixed size", {
  daily <- expand.grid(variable = c("precip", "temp", "temp_min"), mon = 1:3, rlz = 1:2, id = 1)
  daily$stat <- "mean"
  daily$Observed <- daily$mon + as.integer(daily$variable)
  daily$Simulated <- daily$Observed + daily$rlz / 10
  p <- .build_figure(".daily_figure", list(stats = daily, stat = "mean"))
  expect_equal(attr(p, "weathergenr_panel_layout")$columns, 3L)
  styled <- style_weather_plot(p, "daily_mean", panel_layout = list(
    panel_width_mm = 60, panel_height_mm = 60, preferred_columns = 2))
  layout <- attr(styled, "weathergenr_panel_layout")
  expect_equal(c(layout$columns, layout$rows, layout$panel_width_mm), c(2, 2, 60))
  expect_equal(attr(styled, "weathergenr_geometry")$size * 25.4, unname(layout$canvas_mm))
})

test_that("variables are named, ordered and lettered consistently", {
  expect_equal(.order_variables(c("wind", "temp_min", "precip")), c("precip", "temp_min", "wind"))
  expect_equal(.variable_pair_title("temp_max", "temp_min"), "Max. and min. temp.")
  expect_equal(.variable_pair_title("precip", "wind"), "Precip. and wind")
  expect_equal(.with_unit("Wind", "wind"), "Wind")
  expect_equal(.panel_letter(27), "aa")
})

test_that("the component figure maps each component above its scores", {
  grid <- expand.grid(x = 1:4, y = 50:52)
  set.seed(1)
  scores <- matrix(rnorm(30 * 5), 30)
  build <- function(k, x = grid$x, y = grid$y) .build_figure(".warm_components_figure", list(
    x = x, y = y, correlation = matrix(seq(-1, 1, length.out = length(x) * k), ncol = k),
    year = 1991:2020, scores = scores[, seq_len(k), drop = FALSE], share = (5:1)[seq_len(k)] / 20))

  # The color bar comes first, then the maps and the scores
  p <- build(3)
  expect_equal(p[[2]]$labels$title, "a) Component 1: 25% of variance")
  expect_equal(p[[4]]$labels$title, "c) Component 3: 15% of variance")
  # The scores belong to the map above them and repeat no title
  expect_null(p[[5]]$labels$title)
  # One color bar, in its own row above the maps
  layout <- patchwork::patchworkGrob(p)$layout
  bar <- layout[grepl("guide", layout$name), ]
  expect_equal(nrow(bar), 1)
  expect_lt(bar$b, min(layout$t[grepl("^title", layout$name)]))
  expect_equal(.degree_labels("E", "W")(c(-6, 0, 2.5, 354, NA)),
               c("6\u00b0W", "0\u00b0", "2.5\u00b0E", "6\u00b0W", NA))
  expect_equal(p[[6]]$data$score, scores[, 2])
  expect_match(attr(p, "weathergenr_caption"), "3 components together explain 60% of the variance")

  # Weak correlations get a visible color: 0.25 lies halfway between 0 and 1
  fill <- p[[2]]$scales$get_scales("fill")
  expect_equal(fill$get_transformation()$transform(c(-1, -0.25, 0, 0.25, 1)), c(-1, -0.5, 0, 0.5, 1))

  # Four at most are drawn, and the caption says so
  expect_match(attr(build(5), "weathergenr_caption"), "5 components together.*The first 4 are shown")
  # One cell, a single row of cells, and projected coordinates
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  expect_no_error(export_weather_plot(build(1, 5, 50), file, dpi = 72))
  expect_no_error(export_weather_plot(build(2, 1:4, rep(50, 4)), file, dpi = 72))
  expect_equal(build(1, grid$x * 1e5, grid$y * 1e5)[[2]]$labels$x, "x")
  expect_equal(build(1)[[2]]$labels$title, "Component 1: 25% of variance")
  # A title and a caption keep the color bar where it is
  noted <- .annotate_figure(p, title = "Title", caption = "Caption")
  expect_equal(noted$patches$annotation$theme$legend.position, "top")
  restyled <- style_weather_plot(p, "warm_annual_components",
                                 plot_style = list(colors = c(observed = "orange")))
  expect_equal(restyled[[5]]$layers[[2]]$aes_params$colour, "orange")
})

test_that("a theme without titles keeps the headings of the panels", {
  statistics <- data.frame(type = rep(c("dry", "wet"), each = 3), x = 1:6)
  builder <- function(plot_style = NULL, n = 2L) {
    panel <- function(name) {
      ggplot2::ggplot(statistics[statistics$type == name, ], ggplot2::aes(x, x)) +
        ggplot2::geom_point() + ggplot2::labs(title = name) + .theme_figure()
    }
    list(panels = lapply(c("dry", "wet")[seq_len(n)], panel), type = "scatter", columns = 2L)
  }
  blank <- list(theme = ggplot2::theme(plot.title = ggplot2::element_blank()))
  heading <- function(figure) ggplot2::calc_element("plot.title", ggplot2::theme_grey() + figure$theme)

  for (layout in list(NULL, list(panel_width_mm = 45, panel_height_mm = 45))) {
    figure <- .build_figure(builder, list(), blank, layout)
    panels <- c(figure$patches$plots, list(figure))
    panels <- Filter(function(p) !is.null(p$labels$title), panels)
    expect_equal(sort(vapply(panels, function(p) p$labels$title, "")), c("a) dry", "b) wet"))
    for (p in panels) expect_s3_class(heading(p), "element_text")
  }
  # The title of a single panel is that of the figure, and stays hidden.
  expect_s3_class(heading(.build_figure(builder, list(n = 1L), blank)), "element_blank")
})
