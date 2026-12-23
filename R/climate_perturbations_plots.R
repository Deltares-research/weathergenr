# Dark neutral reserved for the baseline, so no scenario color reads as gray.
.perturbation_baseline_color <- "#333333"

# Ordered so that every leading subset stays distinct from the baseline and from
# each other, including under simulated color vision deficiency.
.perturbation_scenario_colors <- c("#0083E0", "#FD6324", "#9F0F80", "#566609",
                                   "#13C097", "#BC98F9", "#4838BF", "#C66295")

# Average the grid cells of a series for each day. The figures need nothing else,
# so the cells themselves do not have to stay in memory. Gives one column per
# variable, with temp_max only if every cell has it.
.basin_daily_means <- function(cells) {
  columns <- c("precip", "temp")
  if (all(vapply(cells, function(cell) is.numeric(cell$temp_max), logical(1)))) {
    columns <- c(columns, "temp_max")
  }
  means <- lapply(columns, function(variable) {
    rowMeans(do.call(cbind, lapply(cells, `[[`, variable)))
  })
  do.call(cbind, stats::setNames(means, columns))
}

# Summarize the daily means of all scenarios on their common finite days.
.summarize_perturbation_series <- function(daily, date, month, hottest = "temp") {
  variables <- c("precip", "temp")
  columns <- union(variables, hottest)
  daily <- lapply(daily, function(values) unname(values[, columns, drop = FALSE]))
  paired <- Reduce(`&`, lapply(daily, is.finite))
  daily <- lapply(daily, function(values) {
    values[!paired] <- NA_real_
    values
  })

  year <- compute_water_year(date, month[which.min(date)])
  serial <- year - min(year) + 1L
  years <- seq_len(max(serial))
  complete <- tapply(date, serial, function(days) length(days) == 365L && !anyDuplicated(days))
  full_year <- serial %in% as.integer(names(complete)[complete])

  aggregate_pair <- function(period, positions, keep, drop_missing, statistic = mean,
                             source = 1:2) {
    rows <- lapply(names(daily), function(series) {
      do.call(rbind, lapply(seq_along(variables), function(i) {
        by_period <- tapply(daily[[series]][keep, source[[i]]],
                            factor(period[keep], levels = positions),
                            statistic, na.rm = drop_missing)
        data.frame(period = positions, variable = variables[i], series = series,
                   value = as.numeric(by_period))
      }))
    })
    data <- do.call(rbind, rows)
    data$value[is.nan(data$value)] <- NA_real_
    data$series <- factor(data$series, levels = names(daily))
    data$variable <- factor(data$variable, levels = variables)
    data
  }

  list(
    seasonal = aggregate_pair(month, 1:12, rep(TRUE, length(date)), drop_missing = TRUE),
    annual = aggregate_pair(serial, years, full_year, drop_missing = FALSE),
    maxima = aggregate_pair(serial, years, full_year, drop_missing = FALSE, statistic = max,
                            source = c(1L, match(hottest, columns)))
  )
}

.perturbation_annual_axis <- function(years) {
  ticks <- .year_axis_breaks(years)
  ggplot2::scale_x_continuous(breaks = ticks$major, minor_breaks = ticks$minor,
                              guide = ggplot2::guide_axis(minor.ticks = TRUE))
}

# Put the legend in the top-left corner of the precipitation panel, or the bottom
# left when only that corner is free. Extend the precipitation axis if neither is.
.perturbation_inside_legend <- function(data, height_mm, log_x = FALSE) {
  entries <- levels(data$series)
  columns <- if (length(entries) > 6L) 2L else 1L
  # Approximate sizes at the fixed 180 mm export width.
  panel_mm <- c(width = 80, height = height_mm - 18)
  share <- c(width = columns * (11 + 1.2 * max(nchar(entries))),
             height = 3 + 3.2 * ceiling(length(entries) / columns)) / panel_mm

  rows <- data[data$variable == "precip", ]
  lower <- if (is.null(rows$lower)) rows$value else rows$lower
  upper <- if (is.null(rows$upper)) rows$value else rows$upper
  finite <- is.finite(lower) & is.finite(upper)
  corner <- 1
  headroom <- NULL
  if (any(finite)) {
    # Scales expand each side by 5%, so a panel spans 1.1 times the data range.
    position <- if (log_x) log10(rows$period) else rows$period
    period <- range(position)
    edge <- period[[1L]] + (1.1 * share[["width"]] - 0.05) * diff(period)
    beyond <- position[position >= edge]
    under <- finite & position <= if (length(beyond)) min(beyond) else period[[2L]]
    if (!any(under)) under <- finite
    low <- min(lower[finite])
    high <- max(upper[finite])
    needed <- low + (max(upper[under]) - low) / max(1.05 - 1.1 * share[["height"]], 0.2)
    bottom_free <- min(lower[under]) >= low + (1.1 * share[["height"]] - 0.05) * (high - low)
    if (needed > high && bottom_free) {
      corner <- 0
    } else if (needed > high) {
      top <- rows[which(finite)[[1L]], ]
      top$value <- needed
      headroom <- ggplot2::geom_blank(data = top)
    }
  }
  list(
    headroom,
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = columns)),
    ggplot2::theme(
      legend.position = "inside",
      # The small offset keeps the white background off the panel border.
      legend.position.inside = c(0.003, abs(corner - 0.007)),
      legend.justification.inside = c(0, corner),
      legend.background = ggplot2::element_rect(fill = scales::alpha("white", 0.8), colour = NA),
      legend.key = ggplot2::element_blank(),
      legend.key.height = grid::unit(3, "mm"),
      legend.key.spacing.y = grid::unit(0, "mm"),
      legend.margin = ggplot2::margin(0.5, 0.5, 0.5, 0.5, unit = "mm"),
      legend.box.spacing = grid::unit(0, "mm")
    )
  )
}

# Build the paired diagnostics from final daily values on the same grid and dates.
# transient: whether all changes build up over the years.
.plot_perturbation_comparisons <- function(baseline, perturbed, date, month, plot_style,
                                           transient = FALSE) {
  daily <- lapply(list(Baseline = baseline, Perturbed = perturbed), .basin_daily_means)
  data <- .summarize_perturbation_series(daily, date, month)
  annual <- .perturbation_comparison_plot(data$annual, "Serial year", plot_style) +
    .perturbation_annual_axis(unique(data$annual$period))
  seasonal <- .perturbation_comparison_plot(data$seasonal, "Month", plot_style) +
    ggplot2::scale_x_continuous(breaks = 1:12, labels = month.abb, minor_breaks = NULL)

  attr(seasonal, "weathergenr_caption") <- paste(
    "Mean seasonal cycle of precipitation and temperature in a single realization before (baseline)",
    "and after the perturbation, averaged over all years and grid cells.")
  attr(annual, "weathergenr_caption") <- paste0(
    "Annual mean precipitation and temperature of a single realization before (baseline) and after ",
    "the perturbation, averaged over all grid cells. ",
    if (transient) "The change builds up gradually from the first year. ",
    "Years are counted from the start of the simulation.")
  list(perturbation_seasonal_cycle = seasonal, perturbation_annual_series = annual)
}

.perturbation_comparison_plot <- function(data, x_label, plot_style) {
  pt_to_mm <- 25.4 / 72
  labels <- c(precip = "a) Precipitation (mm/day)",
              temp = "b) Temperature (\u00B0C)")
  widths <- c(Baseline = 1.5, Perturbed = 0.65) * pt_to_mm
  line_rows <- stats::ave(is.finite(data$value), data$variable, data$series, FUN = sum) >= 2L
  p <- ggplot2::ggplot(data, ggplot2::aes(.data$period, .data$value, colour = .data$series)) +
    ggplot2::geom_line(ggplot2::aes(linewidth = .data$series, alpha = .data$series),
                       data = data[line_rows, ], na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$series, alpha = .data$series),
                        size = 0.9 * pt_to_mm, na.rm = TRUE,
                        show.legend = if (any(line_rows)) FALSE else NA) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable), nrow = 1L, scales = "free_y",
                        labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_linewidth_manual(values = widths, guide = "none") +
    ggplot2::scale_alpha_manual(values = c(Baseline = 1, Perturbed = 0.95), guide = "none") +
    ggplot2::scale_shape_manual(values = c(Baseline = 16, Perturbed = 18), guide = "none") +
    ggplot2::labs(x = x_label, y = NULL) +
    .perturbation_time_series_theme() +
    .perturbation_inside_legend(data, 86) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = unname(widths))))
  attr(p, "weathergenr_geometry") <- list(size = c(180, 86) / 25.4)
  .style_perturbation_comparison(p, plot_style)
}

.perturbation_time_series_theme <- function() {
  pt_to_mm <- 25.4 / 72
  theme_weathergenr(base_size = 7, base_family = "sans") +
    ggplot2::theme(
      legend.key.width = grid::unit(8, "mm"),
      strip.background = ggplot2::element_rect(fill = "white", colour = NA),
      strip.text = ggplot2::element_text(hjust = 0, colour = "#17303C", size = 7),
      panel.spacing = grid::unit(4, "mm"),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(
        colour = scales::alpha("#C7D1D8", 0.55), linewidth = 0.5 * pt_to_mm),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#8FA5B1", linewidth = 0.9 * pt_to_mm),
      axis.ticks = ggplot2::element_line(colour = "#82939B", linewidth = 0.6 * pt_to_mm),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.text = ggplot2::element_text(colour = "#536875", size = 6),
      axis.title = ggplot2::element_text(colour = "#17303C", size = 7)
    )
}

.style_perturbation_comparison <- function(plot, plot_style) {
  colors <- c(Baseline = .plot_color(plot_style, "baseline", .perturbation_baseline_color),
              Perturbed = .plot_color(plot_style, "perturbed", "#CC593D"))
  partial <- ggplot2::theme(text = ggplot2::element_text(size = 7))
  if (!is.null(plot_style$theme)) partial <- partial + plot_style$theme
  # Ensemble figures carry their own scenario colors.
  if (!setequal(levels(plot$data$series), names(colors))) {
    return(.style_plot(plot, list(theme = partial)))
  }
  styled <- suppressMessages(plot + ggplot2::scale_colour_manual(values = colors, name = NULL))
  .style_plot(styled, list(theme = partial))
}

#' Compare baseline and perturbed ensembles
#'
#' Draws seasonal-cycle, annual-series and return-level comparisons with
#' precipitation and temperature in separate panels. Each panel shows the baseline
#' and every supplied scenario. Bands span the minimum to maximum across all
#' realizations. Lines follow one realization in the first two figures and the
#' median across realizations in the return-level figure.
#'
#' @param baseline List of realizations. Each realization is a list of grid-cell
#'   data frames with numeric `precip` (mm/day) and `temp` (degC) columns. When
#'   every data frame also has `temp_max`, the return levels use it.
#' @param scenarios Named list of perturbed ensembles with the same realization,
#'   cell and day order as `baseline`. Names appear in the scenario legend.
#' @param date Common daily Date vector.
#' @param realization Optional index of the realization drawn as a line. By
#'   default, the median realization of the baseline. See Details.
#' @param plot_style Optional partial theme, `baseline` color and
#'   `ensemble_palette` for the scenarios. See [export_weather_plot()].
#'
#' @details
#' All figures average daily amounts or temperatures across grid cells first. They
#' compare series on the same finite daily support across all supplied
#' scenarios for each variable. The seasonal cycle averages by calendar month.
#' The annual plot uses complete 365-day simulation years starting from the first
#' input month and shows incomplete years as gaps.
#'
#' The median realization ranks in the middle by mean annual baseline
#' precipitation. With an even number of realizations, it is the one of the two
#' central members whose interannual standard deviation is closest to the
#' ensemble median. Without a complete year, the ranking uses mean monthly
#' precipitation. The same realization is drawn for both variables and all
#' scenarios, so the lines are paired and keep their interannual variability. It
#' is not the median value at each time step.
#'
#' The baseline is the heavy dark line above the scenarios. Scenario colors follow
#' the order of `scenarios` and do not change when more scenarios are appended.
#' The default palette has eight colors. Further scenarios repeat them with dashed
#' and then dotted lines. An `ensemble_palette` with fewer colors than scenarios
#' is interpolated instead. Scenario bands become lighter as scenarios are added.
#' The legend sits in a left corner of the precipitation panel, whose axis is
#' extended when the legend would otherwise cover data.
#'
#' The bands describe the spread across realizations and widen with ensemble
#' size. They do not represent total climate uncertainty.
#'
#' The return levels describe the wettest and hottest day of the year for the
#' basin average, so single grid cells can be more extreme. A generalized extreme
#' value (GEV) distribution is fitted by L-moments to the annual maxima of each
#' realization. The line is the median and the band the range of these fits.
#' Return periods run from 2 years to the number of complete years, at most 50.
#' The figure requires at least 10 complete years and is otherwise left out with
#' a message.
#'
#' A GEV fit assumes a steady climate. Under a transient scenario, the linear trend
#' in the change of the annual maxima relative to the baseline is therefore
#' removed first. The return levels then represent the average change over the
#' simulation, as the seasonal cycle does. Daily values come from resampled
#' observed days, so long return periods rest on few independent events, however
#' many realizations are supplied.
#'
#' @return Named list of ggplots, `perturbation_seasonal_cycle`,
#'   `perturbation_annual_series` and `perturbation_return_levels`, for use with
#'   [export_weather_plot()]. The plot data hold the line (`value`) and the band
#'   (`lower`, `upper`). The first two also hold the index of the drawn
#'   `realization`.
#' @references
#' Hosking, J. R. M. (1990). L-moments: Analysis and estimation of distributions
#' using linear combinations of order statistics. *Journal of the Royal Statistical
#' Society: Series B*, 52(1), 105-124.
#' @seealso [apply_climate_perturbations()]
#' @export
plot_perturbation_ensemble <- function(baseline, scenarios, date, realization = NULL,
                                       plot_style = NULL) {
  .validate_plot_style(plot_style)
  if (!is.list(baseline) || !length(baseline)) {
    stop("baseline must be a nonempty list of realizations.", call. = FALSE)
  }
  n <- length(baseline)
  .validate_perturbation_scenarios(scenarios)
  if (!all(vapply(scenarios, function(members) is.list(members) && length(members) == n,
                  logical(1)))) {
    stop("Each scenario must contain the same realizations as baseline.", call. = FALSE)
  }
  .validate_perturbation_ensemble(date, realization, n)

  valid_cell <- function(cell) {
    is.data.frame(cell) && nrow(cell) == length(date) &&
      is.numeric(cell$precip) && is.numeric(cell$temp)
  }
  daily <- lapply(stats::setNames(nm = c("Baseline", names(scenarios))), function(name) {
    members <- if (name == "Baseline") baseline else scenarios[[name]]
    lapply(seq_len(n), function(i) {
      cells <- members[[i]]
      if (!is.list(cells) || !length(cells) || length(cells) != length(baseline[[i]]) ||
          !all(vapply(cells, valid_cell, logical(1)))) {
        stop("Invalid grid-cell series for realization ", i, " in ", name, ".", call. = FALSE)
      }
      .basin_daily_means(cells)
    })
  })
  .plot_perturbation_ensemble(daily, date, realization, plot_style)
}

.validate_perturbation_ensemble <- function(date, realization, n) {
  if (!inherits(date, "Date") || !length(date) || any(!is.finite(date)) || anyDuplicated(date)) {
    stop("date must contain unique finite dates.", call. = FALSE)
  }
  if (!is.null(realization) &&
      (!is.numeric(realization) || length(realization) != 1L || !is.finite(realization) ||
       realization < 1 || realization > n || realization %% 1 != 0)) {
    stop("realization must be a single valid realization index.", call. = FALSE)
  }
}

# Draw the figures from the daily basin means of each series, a list by scenario
# (the baseline first) and realization. transient: whether all changes of all
# scenarios build up over the years; FALSE if not or unknown.
.plot_perturbation_ensemble <- function(daily, date, realization, plot_style, transient = FALSE) {
  captions <- .perturbation_captions(length(daily[[1L]]), length(daily) - 1L, realization, transient)
  month <- .date_parts(date)$month
  has_maximum <- vapply(unlist(daily, recursive = FALSE),
                        function(values) "temp_max" %in% colnames(values), logical(1))
  hottest <- if (all(has_maximum)) "temp_max" else "temp"
  summaries <- lapply(seq_along(daily[[1L]]), function(i) {
    .summarize_perturbation_series(lapply(daily, `[[`, i), date, month, hottest)
  })
  if (is.null(realization)) realization <- .median_realization(summaries)

  plots <- list(
    perturbation_seasonal_cycle = .perturbation_ensemble_plot(
      .perturbation_ensemble_range(summaries, "seasonal", realization), "seasonal", plot_style),
    perturbation_annual_series = .perturbation_ensemble_plot(
      .perturbation_ensemble_range(summaries, "annual", realization), "annual", plot_style)
  )
  levels <- .perturbation_return_levels(summaries)
  if (is.null(levels)) {
    message("Return levels need at least 10 complete years and were left out.")
  } else {
    labels <- c(precip = "a) Wettest day of the year, basin average (mm)",
                temp = if (hottest == "temp_max") {
                  "b) Hottest day of the year, basin-average maximum (\u00B0C)"
                } else {
                  "b) Hottest day of the year, basin-average mean (\u00B0C)"
                })
    plots$perturbation_return_levels <- .perturbation_ensemble_plot(
      levels, "return_level", plot_style, labels)
  }
  for (name in names(plots)) attr(plots[[name]], "weathergenr_caption") <- captions[[name]]
  plots
}

# n: number of realizations. realization: the one the user chose to draw, or NULL.
.perturbation_captions <- function(n, n_scenarios, realization, transient) {
  scenarios <- paste("in the baseline and", n_scenarios,
                     if (n_scenarios == 1L) "climate scenario" else "climate scenarios")
  lines <- if (n == 1L) "Lines show the single realization." else paste0(
    "Lines follow ", if (is.null(realization)) {
      "one realization, the median by mean annual baseline precipitation"
    } else paste("realization", realization),
    ". Shaded bands show the full range of ", n, " realizations.")
  list(
    perturbation_seasonal_cycle = paste0(
      "Mean seasonal cycle of precipitation and temperature ", scenarios,
      ", averaged over all years and grid cells. ", lines),
    perturbation_annual_series = paste0(
      "Annual mean precipitation and temperature ", scenarios, ", averaged over all grid cells. ",
      lines, if (transient) " The changes build up gradually from the first year.",
      " Years are counted from the start of the simulation."),
    perturbation_return_levels = paste0(
      "Return levels of the wettest and the hottest day of the year ", scenarios,
      ", for the average over all grid cells. A generalized extreme value distribution is fitted ",
      "to the annual maxima of ", if (n == 1L) "the realization. " else paste0(
        "each realization; lines show the median and shaded bands the full range of the ", n, " fits. "),
      "Gradual changes are represented by their average over the simulation. Simulated days are ",
      "resampled from the observed record, so long return periods rest on few independent events.")
  )
}

# Fit a GEV distribution from sample L-moments (Hosking, 1990). L-moments stay
# stable for the short series of a single realization.
.fit_gev <- function(x) {
  x <- sort(x)
  n <- length(x)
  i <- seq_len(n)
  b0 <- mean(x)
  b1 <- sum((i - 1) * x) / (n * (n - 1))
  b2 <- sum((i - 1) * (i - 2) * x) / (n * (n - 1) * (n - 2))
  l2 <- 2 * b1 - b0
  if (l2 <= 1e-8 * max(1, abs(b0))) return(c(location = b0, scale = 0, shape = 0))
  offset <- 2 / (3 + (6 * b2 - 6 * b1 + b0) / l2) - log(2) / log(3)
  k <- 7.8590 * offset + 2.9554 * offset^2
  if (abs(k) < 1e-6) {
    scale <- l2 / log(2)
    return(c(location = b0 + digamma(1) * scale, scale = scale, shape = 0))
  }
  scale <- l2 * k / ((1 - 2^-k) * gamma(1 + k))
  c(location = b0 - scale * (1 - gamma(1 + k)) / k, scale = scale, shape = -k)
}

.gev_return_level <- function(fit, return_period) {
  y <- -log1p(-1 / return_period)
  growth <- if (fit[["shape"]] == 0) -log(y) else (y^-fit[["shape"]] - 1) / fit[["shape"]]
  fit[["location"]] + fit[["scale"]] * growth
}

# Return levels of annual maxima by realization, as a median and a range.
.perturbation_return_levels <- function(summaries, min_years = 10L) {
  index <- summaries[[1L]]$maxima
  values <- do.call(cbind, lapply(summaries, function(summary) summary$maxima$value))
  series <- levels(index$series)
  maxima <- function(variable, name) {
    values[index$variable == variable & index$series == name, , drop = FALSE]
  }
  complete <- lapply(levels(index$variable), function(variable) {
    Reduce(`&`, lapply(series, function(name) rowSums(!is.finite(maxima(variable, name))) == 0))
  })
  years <- vapply(complete, sum, integer(1))
  if (min(years) < min_years) return(NULL)
  return_period <- exp(seq(log(2), log(min(years, 50)), length.out = 40L))

  rows <- lapply(seq_along(complete), function(v) {
    variable <- levels(index$variable)[[v]]
    time <- which(complete[[v]])
    baseline <- maxima(variable, series[[1L]])[time, , drop = FALSE]
    do.call(rbind, lapply(series, function(name) {
      annual <- .remove_change_trend(maxima(variable, name)[time, , drop = FALSE], baseline,
                                     time, relative = variable == "precip")
      fitted <- matrix(apply(annual, 2L, function(x) .gev_return_level(.fit_gev(x), return_period)),
                       nrow = length(return_period))
      # A fitted curve can fall below zero only outside the physical range.
      if (variable == "precip") fitted <- pmax(fitted, 0)
      data.frame(period = return_period, variable = variable, series = name,
                 value = apply(fitted, 1L, stats::median), lower = apply(fitted, 1L, min),
                 upper = apply(fitted, 1L, max))
    }))
  })
  data <- do.call(rbind, rows)
  data$series <- factor(data$series, levels = series)
  data$variable <- factor(data$variable, levels = levels(index$variable))
  data
}

# Rescale each year from its point on a transient ramp to the average change. The
# paired change is nearly free of weather noise, unlike a trend in the maxima.
.remove_change_trend <- function(annual, baseline, time, relative) {
  change <- if (relative) {
    rowMeans(annual) / rowMeans(baseline)
  } else {
    rowMeans(annual) - rowMeans(baseline)
  }
  if (!all(is.finite(change))) return(annual)
  trend <- stats::fitted(stats::lm(change ~ time))
  if (!relative) return(annual - trend + mean(trend))
  if (min(trend) <= 0) return(annual)
  annual * mean(trend) / trend
}

# Pick an actual member: a pointwise median would remove interannual variability.
.median_realization <- function(summaries) {
  baseline_precip <- function(period) {
    lapply(summaries, function(summary) {
      data <- summary[[period]]
      values <- data$value[data$series == "Baseline" & data$variable == "precip"]
      values[is.finite(values)]
    })
  }
  values <- baseline_precip("annual")
  if (!all(lengths(values) > 0L)) values <- baseline_precip("seasonal")
  n <- length(values)
  central <- order(vapply(values, mean, numeric(1)))[unique(c((n + 1L) %/% 2L, n %/% 2L + 1L))]
  spread <- vapply(values, stats::sd, numeric(1))
  distance <- abs(spread[central] - stats::median(spread, na.rm = TRUE))
  # A single year has no spread, so the lower central member is used.
  if (all(is.na(distance))) central[[1L]] else central[[which.min(distance)]]
}

# Line values from one member, with the finite range across all members.
.perturbation_ensemble_range <- function(summaries, period, realization) {
  values <- do.call(cbind, lapply(summaries, function(summary) summary[[period]]$value))
  finite_range <- function(x, f) if (any(is.finite(x))) f(x[is.finite(x)]) else NA_real_
  data <- summaries[[realization]][[period]]
  data$lower <- apply(values, 1L, finite_range, f = min)
  data$upper <- apply(values, 1L, finite_range, f = max)
  data$realization <- as.integer(realization)
  data
}

.perturbation_ensemble_plot <- function(data, figure, plot_style, labels = NULL) {
  series <- levels(data$series)
  n <- length(series) - 1L
  palette <- plot_style$ensemble_palette
  linetypes <- rep("solid", n)
  if (is.null(palette)) {
    # Repeat the colors with a new line type instead of adding similar hues.
    block <- (seq_len(n) - 1L) %/% length(.perturbation_scenario_colors)
    linetypes <- c("solid", "42", "12")[block %% 3L + 1L]
    palette <- rep_len(.perturbation_scenario_colors, n)
  } else if (length(palette) < n) {
    palette <- grDevices::colorRampPalette(palette)(n)
  }
  colors <- stats::setNames(
    c(.plot_color(plot_style, "baseline", .perturbation_baseline_color), palette[seq_len(n)]),
    series)
  linetypes <- stats::setNames(c("solid", linetypes), series)
  if (is.null(labels)) {
    labels <- c(precip = "a) Precipitation (mm/day)",
                temp = "b) Temperature (\u00B0C)")
  }
  x_axis <- switch(figure,
    seasonal = ggplot2::scale_x_continuous(breaks = 1:12, labels = month.abb,
                                           minor_breaks = NULL),
    annual = .perturbation_annual_axis(unique(data$period)),
    return_level = ggplot2::scale_x_log10(breaks = c(2, 5, 10, 20, 50), minor_breaks = NULL)
  )
  x_label <- c(seasonal = "Month", annual = "Serial year",
               return_level = "Return period (years)")[[figure]]
  # Lines and bands need two finite periods; mark a lone period with a point.
  drawable <- stats::ave(is.finite(data$value), data$variable, data$series, FUN = sum) >= 2L
  # The baseline has its own layers so its line lies above every scenario.
  is_baseline <- data$series == series[[1L]]
  reference <- data[drawable & is_baseline, ]
  perturbed <- data[drawable & !is_baseline, ]
  band <- ggplot2::aes(ymin = .data$lower, ymax = .data$upper)

  plot <- ggplot2::ggplot(data, ggplot2::aes(.data$period, .data$value, colour = .data$series,
                                             fill = .data$series, linetype = .data$series)) +
    # Lighter scenario bands keep many overlapping ranges from hiding the lines.
    ggplot2::geom_ribbon(band, data = perturbed, alpha = min(0.2, 0.5 / n), colour = NA,
                         show.legend = FALSE) +
    ggplot2::geom_ribbon(band, data = reference, alpha = 0.2, colour = NA, show.legend = FALSE) +
    ggplot2::geom_line(data = perturbed, linewidth = 0.5, na.rm = TRUE) +
    # A white edge separates the baseline from the scenario lines it crosses.
    ggplot2::geom_line(data = reference, colour = "white", linewidth = 1.15, na.rm = TRUE,
                       show.legend = FALSE) +
    ggplot2::geom_line(data = reference, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(data = data[!drawable, ], size = 0.9, na.rm = TRUE,
                        show.legend = if (any(drawable)) FALSE else NA) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable), nrow = 1L, scales = "free_y",
                        labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_colour_manual(values = colors, limits = series, name = NULL) +
    ggplot2::scale_fill_manual(values = colors, limits = series, guide = "none") +
    ggplot2::scale_linetype_manual(values = linetypes, limits = series, name = NULL) +
    x_axis +
    ggplot2::labs(x = x_label, y = NULL) +
    .perturbation_time_series_theme() +
    .perturbation_inside_legend(data, 90, log_x = figure == "return_level")
  attr(plot, "weathergenr_geometry") <- list(size = c(180, 90) / 25.4)
  partial <- ggplot2::theme(text = ggplot2::element_text(size = 7))
  if (!is.null(plot_style$theme)) partial <- partial + plot_style$theme
  .style_plot(plot, list(theme = partial))
}
