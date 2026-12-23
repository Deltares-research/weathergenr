# ==============================================================================
# Shared design of the diagnostic figures
# ==============================================================================
#
# Every diagnostic is built in two steps. A builder in a `*_plots.R` file turns
# its data into panels and a caption; .build_figure() below assembles the panels
# on a page. Sizes, line widths, point styles and colors live here only, so the
# same role looks the same in every figure.

# Widths in mm, point sizes in ggplot2 units.
.FIGURE_MARKS <- list(
  point     = list(size = 1.2, colour = "#333333", alpha = 0.55),
  observed  = 0.6,   # an observed series
  simulated = 0.45,  # a simulated series or ensemble mean
  trace     = 0.25,  # one of many overlapping realizations
  agreement = 0.25,  # diagonal of simulated equal to observed
  reference = 0.4,   # zero line, significance level
  guide     = 0.3,   # boundaries and observed means
  range     = list(linewidth = 0.45, alpha = 0.5)  # lowest to highest realization of one point
)

.FIGURE_COLORS <- list(
  observed = "#0B3BE0", simulated = "#6E6E6E", simulated_mean = "black",
  reference = "#C62828", trace_observed = "#4B5966", range = "#5A5A5A",
  ink = "#203344", muted = "#526778", frame = "#90A4AE", grid = "#E4EAEC"
)

# Page sizes in mm by figure type. The type is 7 pt in every figure, so the page
# follows from the number of panels: a panel keeps its size, and the text its
# size relative to the panel. No page is wider than 180 mm, a journal page.
# - scatter: square observed-against-simulated panels
# - months:  panels with the calendar months on the x-axis
# - wide:    one panel with years or periods on the x-axis
# - tall:    one page that also holds a color scale or a list of statistics
# - small:   one small panel per series
.figure_canvas <- function(type = c("scatter", "months", "wide", "tall", "small"),
                           columns = 1L, rows = 1L) {
  type <- match.arg(type)
  # A wider grid than the table knows takes the full page.
  pick <- function(widths) widths[[min(columns, length(widths))]]
  size <- switch(type,
    scatter = {
      panel <- min(60, 180 / columns)
      c(columns * panel, rows * panel + 7)
    },
    months = c(pick(c(130, 180, 180)), pick(c(65, 60, 55)) * rows + 3),
    wide = c(180, 85),
    tall = c(180, 100),
    small = c(180, (if (columns > 4L) 27 else 34) * rows + 14)
  )
  c(width = size[[1L]], height = size[[2L]])
}

# The house theme at the type size of the saved figures.
.theme_figure <- function() {
  colors <- .FIGURE_COLORS
  theme_weathergenr(base_size = 7) + theme(
    text = element_text(colour = colors$ink),
    axis.text = element_text(size = 6.5, colour = colors$muted),
    axis.title = element_text(size = 7, colour = colors$ink),
    axis.ticks = element_line(linewidth = 0.2, colour = colors$frame),
    panel.border = element_rect(linewidth = 0.3, colour = colors$frame, fill = NA),
    panel.grid.major = element_line(linewidth = 0.2, colour = colors$grid),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 7.5, colour = colors$ink, margin = margin(b = 4)),
    plot.title.position = "panel",
    strip.background = element_blank(),
    strip.text = element_text(size = 7, colour = colors$ink, hjust = 0, margin = margin(b = 2)),
    strip.clip = "off",
    legend.text = element_text(size = 6.5),
    legend.title = element_text(size = 6.5),
    legend.background = element_rect(fill = "white", colour = NA)
  )
}

# A legend inside a panel, in the given corner.
.theme_inside_legend <- function(x = c("left", "right")) {
  x <- match.arg(x)
  at <- if (x == "left") 0.01 else 0.99
  theme(
    legend.position = "inside",
    legend.position.inside = c(at, 0.99),
    legend.justification.inside = c(if (x == "left") 0 else 1, 1),
    legend.box.just = "left",
    legend.key.width = grid::unit(5, "mm"), legend.key.height = grid::unit(2.8, "mm"),
    legend.key.spacing.y = grid::unit(0, "mm"), legend.spacing.y = grid::unit(0, "mm"),
    legend.margin = margin(0.5, 1, 0.5, 1)
  )
}

# ------------------------------------------------------------------------------
# Assembly
# ------------------------------------------------------------------------------

# Build a figure and record how it was built, so style_weather_plot() can build
# it again with other presentation settings. `builder` is the name of a function
# that returns:
#   panels   list of single-panel ggplots, lettered if titled, or `plot`, one ggplot with facets
#   type     page type, see .figure_canvas()
#   columns  panel columns; `rows` is needed for `plot` only
#   widths   optional relative panel widths; `heights` likewise for the rows
#   legend_height  optional; collects the legends into one row of this height in
#            mm above all panels, and needs `heights`
#   size     optional page size in mm, c(width, height), instead of that of `type`
#   title, caption  text kept outside the drawing
# A builder without anything to draw returns list(empty = "reason").
.build_figure <- function(builder, args, plot_style = NULL, panel_layout = NULL) {
  .validate_plot_style(plot_style)
  spec <- do.call(builder, c(args, list(plot_style = plot_style)))
  th <- plot_style$theme

  if (!is.null(spec$empty)) {
    figure <- ggplot() + annotate("text", 0, 0, label = spec$empty, size = 2.5,
                                  colour = .FIGURE_COLORS$muted) +
      .theme_figure() + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                              panel.grid.major = element_blank()) + labs(x = NULL, y = NULL)
    spec$type <- "wide"
    spec$panels <- list(figure)
  } else if (!is.null(spec$plot)) {
    figure <- .add_plot_theme(spec$plot, th)
  } else {
    n <- length(spec$panels)
    titled <- which(vapply(spec$panels, function(p) !is.null(p$labels$title), logical(1)))
    panels <- lapply(seq_len(n), function(i) {
      p <- spec$panels[[i]]
      # A single panel needs no letter, nor does one that belongs to the panel above.
      if (length(titled) > 1L && i %in% titled) p <- p + labs(title = paste0(.panel_letter(match(i, titled)), ") ", p$labels$title))
      p <- .add_plot_theme(p, th)
      # A theme without titles hides that of the figure. The headings must stay,
      # because nothing else says what a panel shows.
      if (n > 1L && i %in% titled && inherits(th$plot.title, "element_blank")) {
        p <- p + theme(plot.title = .theme_figure()$plot.title)
      }
      p
    })
    if (n == 1L) {
      figure <- panels[[1L]]
    } else if (length(panel_layout) > 0L && is.null(spec$widths)) {
      defaults <- list(preferred_columns = max(2L, spec$columns), repeat_y_title = FALSE)
      figure <- do.call(arrange_weather_panels, c(
        list(plots = panels), utils::modifyList(defaults, as.list(panel_layout))))
    } else {
      # The y title belongs to the first column; other panels keep their tick values.
      inner <- (seq_len(n) - 1L) %% spec$columns != 0L
      panels[inner] <- lapply(panels[inner], function(p) p + labs(y = NULL))
      if (is.null(spec$legend_height)) {
        figure <- patchwork::wrap_plots(panels, ncol = spec$columns, widths = spec$widths,
                                        heights = spec$heights)
      } else {
        # A collected legend otherwise sits between the titles and the panels. Its
        # row comes first, because patchwork takes the last panel for the figure.
        cells <- lapply(seq_len(n), function(i) {
          patchwork::area((i - 1L) %/% spec$columns + 2L, (i - 1L) %% spec$columns + 1L)
        })
        cells <- c(list(patchwork::area(1L, 1L, 1L, spec$columns)), cells)
        figure <- patchwork::wrap_plots(
          c(list(patchwork::guide_area()), panels), design = do.call(c, cells),
          widths = spec$widths, guides = "collect",
          heights = grid::unit(c(spec$legend_height, spec$heights),
                               c("mm", rep("null", length(spec$heights)))))
        figure <- figure & theme(legend.position = "top", legend.justification = "right",
                                 legend.margin = margin(0, 0, 0, 0))
      }
    }
  }

  if (is.null(attr(figure, "weathergenr_panel_layout"))) {
    n <- if (is.null(spec$n_panels)) length(spec$panels) else spec$n_panels
    columns <- if (is.null(spec$columns)) 1L else as.integer(spec$columns)
    rows <- as.integer(ceiling(n / columns))
    canvas <- if (is.null(spec$size)) .figure_canvas(spec$type, columns, rows) else spec$size
    attr(figure, "weathergenr_geometry") <- list(size = unname(canvas) / 25.4,
                                                fixed_text = TRUE)
    # Panels of unequal width are one composition, not a grid.
    if (n > 1L && is.null(spec$widths)) {
      attr(figure, "weathergenr_panel_layout") <- list(
        columns = columns, rows = rows, canvas_mm = canvas,
        cells = data.frame(panel = seq_len(n), row = (seq_len(n) - 1L) %/% columns + 1L,
                           column = (seq_len(n) - 1L) %% columns + 1L))
    }
  } else {
    attr(figure, "weathergenr_geometry")$fixed_text <- TRUE
  }
  attr(figure, "weathergenr_title") <- spec$title
  attr(figure, "weathergenr_caption") <- spec$caption
  attr(figure, "weathergenr_empty") <- !is.null(spec$empty)
  attr(figure, "weathergenr_build") <- list(builder = builder, args = args,
                                              plot_style = plot_style)
  figure
}

.panel_letter <- function(index) {
  label <- ""
  while (index > 0) {
    index <- index - 1L
    label <- paste0(letters[index %% 26L + 1L], label)
    index <- index %/% 26L
  }
  label
}

.CAPTION_SIZE <- 6.5

# Break a caption into lines that fit between the left edge of the first panel
# and the right edge of the last one. Gives the lines and the distance in mm by
# which patchwork has to indent them. page_width is in mm. pdf: whether the figure
# goes to a PDF or PostScript file, which draw 6.5 pt text at 7 pt.
.fit_caption <- function(figure, caption, page_width, pdf = FALSE) {
  # Text can only be measured on an open device.
  previous <- grDevices::dev.cur()
  file <- tempfile(fileext = ".png")
  if (pdf) grDevices::pdf(NULL) else grDevices::png(file, 7, 7, units = "in", res = 300)
  on.exit({
    grDevices::dev.off()
    if (previous > 1L) grDevices::dev.set(previous)
    unlink(file)
  })
  # Drawing the figure gives the same warnings again.
  suppressWarnings({
    table <- if (inherits(figure, "patchwork")) patchwork::patchworkGrob(figure) else ggplotGrob(figure)
    panels <- table$layout[startsWith(table$layout$name, "panel"), ]
    width <- function(columns) {
      grid::convertWidth(sum(table$widths[columns]), "mm", valueOnly = TRUE)
    }
    left <- width(seq_len(min(panels$l) - 1L))
    right <- width(seq(max(panels$r) + 1L, length(table$widths)))
    # Devices differ slightly in text width, so leave 1% free.
    available <- 0.99 * (page_width - left - right)
    fits <- function(line) {
      text <- grid::textGrob(line, gp = grid::gpar(fontsize = .CAPTION_SIZE))
      grid::convertWidth(grid::grobWidth(text), "mm", valueOnly = TRUE) <= available
    }
    lines <- character(0)
    line <- ""
    for (word in strsplit(caption, "\\s+")[[1L]]) {
      longer <- trimws(paste(line, word))
      if (nzchar(line) && !fits(longer)) {
        lines <- c(lines, line)
        longer <- word
      }
      line <- longer
    }
    # The caption of a patchwork starts after the margins of page and first plot.
    list(lines = c(lines, line), indent = left - width(1:2))
  })
}

# Add a title above or a caption below a figure. The page grows by the height of
# the text, so the panels keep their size. Both start at the first panel, and the
# caption is as wide as the panels.
.annotate_figure <- function(figure, title = NULL, caption = NULL, pdf = FALSE) {
  if (is.null(title) && is.null(caption)) return(figure)
  kept <- attributes(figure)
  kept <- kept[startsWith(names(kept), "weathergenr_")]
  size <- kept$weathergenr_geometry$size
  lines <- 0L
  fitted <- .fit_caption(figure, if (is.null(caption)) "" else caption, size[[1L]] * 25.4, pdf)
  if (!is.null(caption)) {
    lines <- length(fitted$lines)
    caption <- paste(fitted$lines, collapse = "\n")
  }
  # patchwork ignores plot.title.position and plot.caption.position, so its text
  # is indented instead.
  indent <- if (inherits(figure, "patchwork")) fitted$indent else 0
  text <- theme(
    plot.title = element_text(size = 8, colour = .FIGURE_COLORS$ink, hjust = 0,
                              margin = margin(b = 1.9, l = indent, unit = "mm")),
    plot.title.position = "panel",
    plot.caption = element_text(size = .CAPTION_SIZE, colour = .FIGURE_COLORS$muted, hjust = 0,
                                margin = margin(t = 1.4, l = indent, unit = "mm")),
    plot.caption.position = "panel"
  )
  # Only what is given: a NULL would remove a title added earlier.
  labels <- list(title = title, caption = caption)
  labels <- labels[!vapply(labels, is.null, logical(1))]
  if (inherits(figure, "patchwork")) {
    # Keeps the position of a shared legend
    text <- theme() + figure$patches$annotation$theme + text
    figure <- figure + do.call(patchwork::plot_annotation, c(labels, list(theme = text)))
  } else {
    # A single panel may already have a title, with its variable and unit.
    if (!is.null(title)) labels$subtitle <- figure$labels$title
    figure <- figure + do.call(ggplot2::labs, labels) + text +
      theme(plot.subtitle = element_text(size = 7.5, colour = .FIGURE_COLORS$ink))
  }
  extra <- (if (is.null(title)) 0 else 5) + (if (lines > 0L) 2 + 3 * lines else 0)
  kept$weathergenr_geometry$size[[2L]] <- size[[2L]] + extra / 25.4
  for (name in names(kept)) attr(figure, name) <- kept[[name]]
  figure
}

# Save a figure built by .build_figure() and return it.
.save_figure <- function(figure, filename, out_dir, save_plots = TRUE, show_title = FALSE,
                         plot_caption = FALSE, dpi = 300, device = NULL) {
  if (isTRUE(show_title)) {
    figure <- .annotate_figure(figure, title = attr(figure, "weathergenr_title"))
  }
  # Nothing was drawn, so there is nothing to save.
  if (isTRUE(save_plots) && !is.null(out_dir) && !isTRUE(attr(figure, "weathergenr_empty"))) {
    export_weather_plot(figure, file.path(out_dir, filename), dpi = dpi, device = device,
                        caption = plot_caption)
    .write_figure_captions(out_dir, stats::setNames(attr(figure, "weathergenr_caption"), filename))
  }
  invisible(figure)
}

# ------------------------------------------------------------------------------
# Captions
# ------------------------------------------------------------------------------

#' Captions of the diagnostic figures
#'
#' Returns a short caption for each diagnostic figure, written to be placed below
#' the figure in a report or paper. Captions are kept apart from the drawings and
#' state the settings of the run, such as the number of realizations and the
#' wet-day threshold.
#'
#' @details
#' Saving diagnostics also writes the captions to `figure_captions.md` in the same
#' folder. To draw a caption below a figure instead, set `plot_caption = TRUE` in
#' [generate_weather()] or [evaluate_weather_generator()], `config$plot_caption`
#' in [run_weather_generator()], `plot_caption = TRUE` in
#' [run_climate_perturbations()], or `caption = TRUE` in [export_weather_plot()].
#'
#' @param plots A diagnostic figure, or a named list of them, such as the result
#'   of [evaluate_weather_generator()] or the `plots` element returned by
#'   [generate_weather()].
#' @return A named character vector with one caption per figure. Plots without a
#'   caption are left out.
#' @examples
#' x <- 1:40
#' series <- 5 + sin(x / 2)
#' w <- analyze_wavelet_spectrum(series, mode = "complete", seed = 1)
#' p <- plot_wavelet_power(series, period = w$period, power = w$power, gws = w$gws,
#'   gws_signif = w$gws_signif, coi = w$coi, signif_mask = w$sigm)
#' figure_captions(list(obs_power_spectra = p))
#' @export
figure_captions <- function(plots) {
  if (inherits(plots, "ggplot")) plots <- list(plots)
  if (!is.list(plots)) stop("plots must be a figure or a list of figures.", call. = FALSE)
  captions <- lapply(unclass(plots), attr, which = "weathergenr_caption", exact = TRUE)
  unlist(captions[!vapply(captions, is.null, logical(1))])
}

# Generation and evaluation save into the same folder, one figure at a time, so
# each call replaces its own entries and keeps the others.
.write_figure_captions <- function(out_dir, captions) {
  path <- file.path(out_dir, "figure_captions.md")
  if (file.exists(path)) {
    lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
    at <- which(startsWith(lines, "## "))
    last <- c(at[-1L] - 1L, length(lines))[seq_along(at)]
    old <- vapply(seq_along(at), function(i) {
      text <- lines[at[[i]] + seq_len(last[[i]] - at[[i]])]
      paste(text[nzchar(text)], collapse = " ")
    }, character(1))
    names(old) <- sub("^## ", "", lines[at])
    old[names(captions)] <- captions
    captions <- old
  }
  text <- c("# Figure captions", rbind("", paste("##", names(captions)), "", captions))
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(enc2utf8(text), con, useBytes = TRUE)
}

# "the median of 11 realizations" wording shared by the scatter captions.
.caption_points <- function(n) {
  if (n == 1L) {
    return("Points show the single realization; the diagonal marks perfect agreement.")
  }
  paste0("Points show the median and bars the full range of ", n, " realizations; ",
         "the diagonal marks perfect agreement.")
}

.CAPTION_SPAN <- paste("The axes of all panels are equally wide, so distances from the diagonal",
                       "can be compared.")

.CAPTION_YEARS <- paste("Years are counted from the start of each series, so simulated years do",
                        "not correspond to observed ones.")

# "20th", "2.5th" or "91st".
.ordinal <- function(x) {
  ending <- if (x %% 100 %in% 11:13) "th" else switch(as.character(x %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
  paste0(x, ending)
}

# "the realization" or "the 11 realizations".
.caption_members <- function(n) {
  if (n == 1L) "the realization" else paste("the", n, "realizations")
}

# ------------------------------------------------------------------------------
# Variable names and units
# ------------------------------------------------------------------------------

.VARIABLE_NAMES <- list(
  precip   = c(long = "Precipitation", short = "Precipitation", pair = "precip.", unit = "mm/day"),
  temp     = c(long = "Temperature", short = "Temperature", pair = "temp.", unit = "\u00b0C"),
  temp_max = c(long = "Maximum temperature", short = "Max. temperature", pair = "max. temp.",
               unit = "\u00b0C"),
  temp_min = c(long = "Minimum temperature", short = "Min. temperature", pair = "min. temp.",
               unit = "\u00b0C")
)

# `labels` are the caller's own names for the variables, named by variable. Any
# variable without one that the package does not know is shown under its own
# name, without a unit.
.variable_name <- function(variable, form = "long", labels = NULL) {
  if (variable %in% names(labels)) return(.shorten_label(labels[[variable]], form))
  known <- .VARIABLE_NAMES[[variable]]
  if (is.null(known)) variable else known[[form]]
}

# Shorten a label the way .VARIABLE_NAMES does, so it fits a narrow panel.
.shorten_label <- function(label, form) {
  if (form == "long") return(label)
  label <- sub("^Minimum ", "Min. ", sub("^Maximum ", "Max. ", label))
  if (form == "short") return(label)
  label <- gsub("temperature", "temp.", label, ignore.case = TRUE)
  .lower_first(gsub("precipitation", "precip.", label, ignore.case = TRUE))
}

# Lower the first letter of a name inside a sentence, but keep abbreviations.
.lower_first <- function(x) {
  if (grepl("^[A-Z][^a-z]", x)) return(x)
  paste0(tolower(substr(x, 1L, 1L)), substring(x, 2L))
}

.with_unit <- function(label, variable) {
  known <- .VARIABLE_NAMES[[variable]]
  if (is.null(known)) label else paste0(label, " (", known[["unit"]], ")")
}

# The package's variables first, in a fixed order, then any others as given.
.order_variables <- function(variables) {
  variables <- unique(as.character(variables))
  c(intersect(names(.VARIABLE_NAMES), variables), setdiff(variables, names(.VARIABLE_NAMES)))
}

.variable_pair_title <- function(first, second, labels = NULL) {
  text <- paste(.variable_name(first, "pair", labels), "and", .variable_name(second, "pair", labels))
  # "Max. and min. temp." rather than "Max. temp. and min. temp."
  text <- sub("^max\\. temp\\. and min\\. temp\\.$", "max. and min. temp.", text)
  paste0(toupper(substr(text, 1L, 1L)), substring(text, 2L))
}

# ------------------------------------------------------------------------------
# Observed against simulated
# ------------------------------------------------------------------------------

# Square panels of simulated against observed values.
# d: panel, key (what one point is), Observed, Simulated (one row per realization).
# panels: titles in drawing order, named by the values of d$panel.
# log: draw both axes on a log scale.
# same_span: give every panel the same axis length, so distances from the
#   diagonal compare between panels; `upper` is the largest possible value.
.scatter_panels <- function(d, panels, plot_style = NULL, log = FALSE,
                            same_span = FALSE, upper = Inf) {
  d <- d[is.finite(d$Observed) & is.finite(d$Simulated) & d$panel %in% names(panels), ]
  if (nrow(d) == 0L) return(NULL)
  q <- .point_ranges(d)
  panels <- panels[names(panels) %in% q$panel]
  span <- max(vapply(split(q, q$panel), function(b) {
    diff(range(b$Observed, b$lowest, b$highest))
  }, numeric(1)))
  marks <- .FIGURE_MARKS
  range_color <- .plot_color(plot_style, "simulated", .FIGURE_COLORS$range)

  lapply(names(panels), function(name) {
    b <- q[q$panel == name, ]
    axis <- .scatter_axis(range(b$Observed, b$lowest, b$highest), log,
                          if (same_span) span, upper)
    ggplot(b, aes(x = .data$Observed, y = .data$Simulated)) +
      geom_abline(slope = 1, intercept = 0, linewidth = marks$agreement,
                  colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed)) +
      geom_linerange(aes(ymin = .data$lowest, ymax = .data$highest), colour = range_color,
                     linewidth = marks$range$linewidth, alpha = marks$range$alpha) +
      geom_point(shape = 16, size = marks$point$size, alpha = marks$point$alpha,
                 colour = .plot_color(plot_style, "simulated", marks$point$colour)) +
      scale_x_continuous(breaks = axis$breaks, transform = axis$transform) +
      scale_y_continuous(breaks = axis$breaks, transform = axis$transform) +
      coord_equal(xlim = axis$limits, ylim = axis$limits, expand = FALSE) +
      labs(x = "Observed", y = "Simulated", title = panels[[name]]) +
      .theme_figure()
  })
}

# One row per point of a scatter panel: its observed value and the median and
# range of its simulated values. All points take one sort of the table, because
# a large grid has tens of thousands of pairs of cells.
.point_ranges <- function(d) {
  # Group by key, not by observed value: two points can share an observed value.
  panel <- factor(d$panel)
  group <- (as.numeric(factor(d$key)) - 1) * nlevels(panel) + as.integer(panel)
  sorted <- order(group, d$Simulated)
  simulated <- d$Simulated[sorted]
  first <- which(!duplicated(group[sorted]))
  size <- diff(c(first, length(sorted) + 1L))
  origin <- match(group[sorted][first], group)
  data.frame(
    panel = d$panel[origin], key = d$key[origin], Observed = d$Observed[origin],
    Simulated = (simulated[first + (size - 1L) %/% 2L] + simulated[first + size %/% 2L]) / 2,
    lowest = simulated[first], highest = simulated[first + size - 1L]
  )
}

.scatter_axis <- function(limits, log = FALSE, span = NULL, upper = Inf) {
  if (!is.null(span)) limits <- mean(limits) + c(-0.5, 0.5) * span
  # One point, or equal values, has no extent of its own.
  if (diff(limits) <= 0) {
    limits <- if (log) limits * c(0.8, 1.25) else {
      limits + c(-1, 1) * max(0.05 * abs(limits[[1L]]), 0.01)
    }
  }
  if (log) {
    limits <- exp(log(limits) + c(-1, 1) * 0.04 * diff(log(limits)))
    breaks <- c(outer(c(1, 2, 5), 10^(-3:5)))
    breaks <- breaks[breaks >= limits[[1L]] & breaks <= limits[[2L]]]
    if (length(breaks) < 2L) breaks <- scales::breaks_extended(3)(limits)
    return(list(limits = limits, breaks = breaks, transform = "log10"))
  }
  limits <- limits + c(-1, 1) * 0.04 * diff(limits)
  limits <- limits - max(0, limits[[2L]] - upper) # shift, so the axis ends at the largest value
  # Round breaks can fall outside a short axis; show at least two.
  for (n in 4:8) {
    breaks <- scales::breaks_extended(n)(limits)
    breaks <- breaks[breaks >= limits[[1L]] & breaks <= limits[[2L]]]
    if (length(breaks) >= 2L) break
  }
  list(limits = limits, breaks = breaks, transform = "identity")
}

# Columns for n square panels: at most three, and two by two for four panels, so
# the panels are never small next to their text.
.scatter_columns <- function(n) if (n == 4L) 2L else min(n, 3L)

# First letters of the months on the x-axis of a monthly panel.
.scale_x_months <- function(...) {
  scale_x_continuous(breaks = 1:12, labels = substr(month.name, 1L, 1L), ...)
}

# Year 1, then every 10, 20 or 50 years of a series counted from its start.
.serial_year_breaks <- function(limits) {
  last <- limits[[2L]]
  step <- if (last <= 12) 2 else if (last <= 60) 10 else if (last <= 150) 20 else 50
  unique(c(1, seq(step, max(step, last), step)))
}
