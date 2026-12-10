# Dark neutral reserved for the baseline, so no scenario color reads as gray.
.perturbation_baseline_color <- "#333333"

# Ordered so that every leading subset stays distinct from the baseline and from
# each other, including under simulated color vision deficiency.
.perturbation_scenario_colors <- c("#0083E0", "#FD6324", "#9F0F80", "#566609",
                                   "#13C097", "#BC98F9", "#4838BF", "#C66295")

# Summarize all scenarios on their common finite grid and day support.
.summarize_perturbation_series <- function(series, date, month) {
  variables <- c("precip", "temp")
  daily_mean <- function(cells) {
    do.call(cbind, lapply(variables, function(variable) {
      values <- vapply(cells, `[[`, numeric(length(date)), variable)
      rowMeans(matrix(values, nrow = length(date)))
    }))
  }
  daily <- lapply(series, daily_mean)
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

  aggregate_pair <- function(period, positions, keep, drop_missing) {
    rows <- lapply(names(daily), function(series) {
      do.call(rbind, lapply(seq_along(variables), function(i) {
        by_period <- tapply(daily[[series]][keep, i], factor(period[keep], levels = positions),
                           mean, na.rm = drop_missing)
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
    annual = aggregate_pair(serial, years, full_year, drop_missing = FALSE)
  )
}

.perturbation_annual_axis <- function(years) {
  annual_breaks <- if (length(years) <= 6L) years else years[years %% 5L == 0L | years == 1L]
  ggplot2::scale_x_continuous(breaks = annual_breaks, minor_breaks = NULL)
}

# Put the legend in the top-left corner of the precipitation panel, or the bottom
# left when only that corner is free. Extend the precipitation axis if neither is.
.perturbation_inside_legend <- function(data, height_mm) {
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
    period <- range(data$period)
    edge <- period[[1L]] + (1.1 * share[["width"]] - 0.05) * diff(period)
    beyond <- rows$period[rows$period >= edge]
    under <- finite & rows$period <= if (length(beyond)) min(beyond) else period[[2L]]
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
.plot_perturbation_comparisons <- function(baseline, perturbed, date, month, plot_style) {
  data <- .summarize_perturbation_series(list(Baseline = baseline, Perturbed = perturbed), date, month)
  annual <- .perturbation_comparison_plot(data$annual, "Serial year", plot_style) +
    .perturbation_annual_axis(unique(data$annual$period))
  seasonal <- .perturbation_comparison_plot(data$seasonal, "Month", plot_style) +
    ggplot2::scale_x_continuous(breaks = 1:12, labels = month.abb, minor_breaks = NULL)

  list(perturbation_seasonal_cycle = seasonal, perturbation_annual_series = annual)
}

.perturbation_comparison_plot <- function(data, x_label, plot_style) {
  pt_to_mm <- 25.4 / 72
  labels <- c(precip = "a) Precipitation (mm day\u207B\u00B9)",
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
#' Draws seasonal-cycle and annual-series comparisons with precipitation and
#' temperature in separate panels. Each panel shows the baseline and every
#' supplied scenario. Lines follow one realization, and bands span the minimum
#' to maximum across all realizations.
#'
#' @param baseline List of realizations. Each realization is a list of grid-cell
#'   data frames with numeric `precip` (mm/day) and `temp` (degC) columns.
#' @param scenarios Named list of perturbed ensembles with the same realization,
#'   cell and day order as `baseline`. Names appear in the scenario legend.
#' @param date Common daily Date vector.
#' @param realization Optional index of the realization drawn as a line. By
#'   default, the median realization of the baseline. See Details.
#' @param plot_style Optional partial theme, `baseline` color and
#'   `ensemble_palette` for the scenarios. See [export_weather_plot()].
#'
#' @details
#' Both figures average daily amounts or temperatures across grid cells. They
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
#' @return Named list of two ggplots, `perturbation_seasonal_cycle` and
#'   `perturbation_annual_series`, for use with [export_weather_plot()]. The plot
#'   data hold the line (`value`), the band (`lower`, `upper`) and the index of
#'   the drawn `realization`.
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
  if (!inherits(date, "Date") || !length(date) || any(!is.finite(date)) || anyDuplicated(date)) {
    stop("date must contain unique finite dates.", call. = FALSE)
  }
  if (!is.null(realization) &&
      (!is.numeric(realization) || length(realization) != 1L || !is.finite(realization) ||
       realization < 1 || realization > n || realization %% 1 != 0)) {
    stop("realization must be a single valid realization index.", call. = FALSE)
  }

  month <- .date_parts(date)$month
  valid_cell <- function(cell) {
    is.data.frame(cell) && nrow(cell) == length(date) &&
      is.numeric(cell$precip) && is.numeric(cell$temp)
  }
  summaries <- lapply(seq_len(n), function(i) {
    paired <- c(list(Baseline = baseline[[i]]), lapply(scenarios, `[[`, i))
    for (name in names(paired)) {
      cells <- paired[[name]]
      if (!is.list(cells) || !length(cells) || length(cells) != length(baseline[[i]]) ||
          !all(vapply(cells, valid_cell, logical(1)))) {
        stop("Invalid grid-cell series for realization ", i, " in ", name, ".", call. = FALSE)
      }
    }
    .summarize_perturbation_series(paired, date, month)
  })
  if (is.null(realization)) realization <- .median_realization(summaries)

  list(
    perturbation_seasonal_cycle = .perturbation_ensemble_plot(
      .perturbation_ensemble_range(summaries, "seasonal", realization), TRUE, plot_style),
    perturbation_annual_series = .perturbation_ensemble_plot(
      .perturbation_ensemble_range(summaries, "annual", realization), FALSE, plot_style)
  )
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

.perturbation_ensemble_plot <- function(data, seasonal, plot_style) {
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
  labels <- c(precip = "a) Precipitation (mm day\u207B\u00B9)",
              temp = "b) Temperature (\u00B0C)")
  x_axis <- if (seasonal) {
    ggplot2::scale_x_continuous(breaks = 1:12, labels = month.abb, minor_breaks = NULL)
  } else {
    .perturbation_annual_axis(unique(data$period))
  }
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
    ggplot2::labs(x = if (seasonal) "Month" else "Serial year", y = NULL) +
    .perturbation_time_series_theme() +
    .perturbation_inside_legend(data, 90)
  attr(plot, "weathergenr_geometry") <- list(size = c(180, 90) / 25.4)
  partial <- ggplot2::theme(text = ggplot2::element_text(size = 7))
  if (!is.null(plot_style$theme)) partial <- partial + plot_style$theme
  .style_plot(plot, list(theme = partial))
}
