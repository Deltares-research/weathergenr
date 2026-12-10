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
  ggplot2::scale_x_continuous(breaks = annual_breaks, minor_breaks = setdiff(years, annual_breaks),
                              guide = ggplot2::guide_axis(minor.ticks = TRUE))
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
                        size = 0.9 * pt_to_mm, na.rm = TRUE) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable), nrow = 1L, scales = "free_y",
                        labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_linewidth_manual(values = widths, guide = "none") +
    ggplot2::scale_alpha_manual(values = c(Baseline = 1, Perturbed = 0.95), guide = "none") +
    ggplot2::scale_shape_manual(values = c(Baseline = 16, Perturbed = 18), name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(linewidth = unname(widths), size = 1.2))) +
    ggplot2::labs(x = x_label, y = NULL) +
    .perturbation_time_series_theme()
  attr(p, "weathergenr_geometry") <- list(size = c(180, 86) / 25.4)
  .style_perturbation_comparison(p, plot_style)
}

.perturbation_time_series_theme <- function() {
  pt_to_mm <- 25.4 / 72
  theme_weathergenr(base_size = 7, base_family = "sans") +
    ggplot2::theme(
      legend.position = "bottom",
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
      axis.minor.ticks.length = grid::unit(1.5, "pt"),
      axis.text = ggplot2::element_text(colour = "#536875", size = 6),
      axis.title = ggplot2::element_text(colour = "#17303C", size = 7)
    )
}

.style_perturbation_comparison <- function(plot, plot_style) {
  colors <- c(Baseline = .plot_color(plot_style, "baseline", "#777777"),
              Perturbed = .plot_color(plot_style, "perturbed", "#CC593D"))
  partial <- ggplot2::theme(text = ggplot2::element_text(size = 7))
  if (!is.null(plot_style$theme)) partial <- partial + plot_style$theme
  styled <- suppressMessages(plot + ggplot2::scale_colour_manual(values = colors, name = NULL))
  .style_plot(styled, list(theme = partial))
}

#' Compare baseline and perturbed realizations
#'
#' Draws seasonal-cycle and annual-series comparisons with one row per
#' realization and columns for precipitation and temperature. Each row
#' shows the baseline and every supplied scenario on the same axes. A shared
#' scenario legend sits inside the upper-left panel.
#'
#' @param baseline List of realizations. Each realization is a list of grid-cell
#'   data frames with numeric `precip` (mm/day) and `temp` (degC) columns.
#' @param scenarios Named list of perturbed ensembles with the same realization,
#'   cell and day order as `baseline`. Names appear in the scenario legend.
#' @param date Common daily Date vector.
#' @param realizations Optional vector of realization indices in plotting order.
#'   By default, select up to three evenly spaced indices, rounding down.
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
#' @return Named list of two patchwork plots, `perturbation_seasonal_cycle` and
#'   `perturbation_annual_series`, for use with [export_weather_plot()].
#' @seealso [apply_climate_perturbations()]
#' @export
plot_perturbation_ensemble <- function(baseline, scenarios, date, realizations = NULL,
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
  if (is.null(realizations)) {
    realizations <- as.integer(floor(seq(1L, n, length.out = min(n, 3L))))
  }
  if (!is.numeric(realizations) || !length(realizations) || any(!is.finite(realizations)) ||
      any(realizations < 1 | realizations > n | realizations %% 1 != 0) || anyDuplicated(realizations)) {
    stop("realizations must contain unique valid realization indices.", call. = FALSE)
  }

  month <- .date_parts(date)$month
  row_labels <- paste0("R", realizations)
  valid_cell <- function(cell) {
    is.data.frame(cell) && nrow(cell) == length(date) &&
      is.numeric(cell$precip) && is.numeric(cell$temp)
  }
  summaries <- lapply(seq_along(realizations), function(row) {
    i <- realizations[[row]]
    paired <- c(list(Baseline = baseline[[i]]), lapply(scenarios, `[[`, i))
    for (name in names(paired)) {
      cells <- paired[[name]]
      if (!is.list(cells) || !length(cells) || length(cells) != length(baseline[[i]]) ||
          !all(vapply(cells, valid_cell, logical(1)))) {
        stop("Invalid grid-cell series for realization ", i, " in ", name, ".", call. = FALSE)
      }
    }
    lapply(.summarize_perturbation_series(paired, date, month), function(data) {
      data$realization <- factor(row_labels[[row]], levels = row_labels)
      data
    })
  })

  combine <- function(period) do.call(rbind, lapply(summaries, `[[`, period))
  list(
    perturbation_seasonal_cycle = .perturbation_scenario_grid(combine("seasonal"), TRUE, plot_style),
    perturbation_annual_series = .perturbation_scenario_grid(combine("annual"), FALSE, plot_style)
  )
}

.perturbation_scenario_grid <- function(data, seasonal, plot_style) {
  scenarios <- levels(data$series)
  n <- length(scenarios)
  default <- c("#0D38E0", "#CC593D", "#8054B3", "#00B389", "#66768A", "#D99A19")
  palette <- plot_style$ensemble_palette
  if (is.null(palette)) {
    palette <- if (n - 1L <= length(default)) default else grDevices::hcl.colors(n - 1L, "Dark 3")
  }
  if (length(palette) < n - 1L) palette <- grDevices::colorRampPalette(palette)(n - 1L)
  colors <- stats::setNames(c(.plot_color(plot_style, "baseline", "#777777"), palette[seq_len(n - 1L)]),
                            scenarios)
  widths <- stats::setNames(c(0.53, rep(0.32, n - 1L)), scenarios)
  shapes <- stats::setNames(rep(c(16L, 17L, 18L, 15L, 8L, 3L, 4L), length.out = n), scenarios)
  periods <- unique(data$period)
  x_label <- if (seasonal) "Month" else "Serial year"
  x_axis <- if (seasonal) {
    ggplot2::scale_x_continuous(breaks = 1:12, labels = month.abb, minor_breaks = NULL)
  } else {
    .perturbation_annual_axis(periods)
  }
  marked <- if (seasonal) c(1L, 4L, 7L, 10L) else if (length(periods) < 5L) periods else periods[periods %% 5L == 0L]
  title <- c(precip = "a) Precipitation (mm day\u207B\u00B9)", temp = "b) Temperature (\u00B0C)")

  column <- function(variable) {
    column_data <- data[data$variable == variable, ]
    line_rows <- stats::ave(is.finite(column_data$value), column_data$realization,
                            column_data$series, FUN = sum) >= 2L
    plot <- ggplot2::ggplot(column_data,
                            ggplot2::aes(.data$period, .data$value, colour = .data$series)) +
      ggplot2::geom_line(ggplot2::aes(linewidth = .data$series),
                         data = column_data[line_rows, ], na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(shape = .data$series),
                          data = column_data[column_data$period %in% marked, ],
                          size = 0.9, stroke = 0.2, na.rm = TRUE) +
      ggplot2::facet_grid(rows = ggplot2::vars(.data$realization), switch = "y", axes = "all_y") +
      ggplot2::scale_colour_manual(values = colors, name = NULL) +
      ggplot2::scale_shape_manual(values = shapes, name = NULL) +
      ggplot2::scale_linewidth_manual(values = widths, guide = "none") +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = unname(widths),
                                                                       size = 1.4))) +
      x_axis +
      ggplot2::labs(title = title[[variable]], y = NULL, x = NULL) +
      .perturbation_time_series_theme() +
      ggplot2::theme(
        panel.spacing.y = grid::unit(3, "mm"),
        plot.title = ggplot2::element_text(size = 7, colour = "#17303C",
                                           margin = ggplot2::margin(b = 5)),
        strip.placement = "outside",
        strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold",
                                                  margin = ggplot2::margin(3, 5, 3, 5)),
        strip.background = ggplot2::element_rect(fill = "#EDF2F4", colour = NA)
      )
    .style_plot(plot, plot_style)
  }

  precip <- column("precip") + ggplot2::theme(
    legend.position = "inside",
    legend.position.inside = c(0.012, 0.988),
    legend.justification.inside = c(0, 1),
    legend.direction = "vertical",
    legend.background = ggplot2::element_rect(fill = "white", colour = "#D7E1E5", linewidth = 0.22),
    legend.key = ggplot2::element_blank(),
    legend.key.width = grid::unit(6, "mm"),
    legend.key.height = grid::unit(2.7, "mm"),
    legend.margin = ggplot2::margin(1.5, 4, 1.5, 4),
    legend.text = ggplot2::element_text(size = 6)
  )
  temp <- column("temp") + ggplot2::theme(
    legend.position = "none", strip.text.y.left = ggplot2::element_blank(),
    strip.background = ggplot2::element_blank()
  )
  panels <- patchwork::wrap_plots(precip, temp, ncol = 2L, guides = "keep")
  label <- patchwork::wrap_elements(full = grid::textGrob(
    x_label, gp = grid::gpar(col = "#17303C", fontsize = 7, fontfamily = "sans")
  ))
  result <- patchwork::wrap_plots(panels, label, ncol = 1L,
                                  heights = grid::unit.c(grid::unit(1, "null"), grid::unit(5, "mm")))
  height <- 86 + (nlevels(data$realization) - 1L) * 33.5
  attr(result, "weathergenr_geometry") <- list(size = c(180, height) / 25.4)
  attr(result, "weathergenr_style_theme") <- ggplot2::theme(text = ggplot2::element_text(size = 7))
  result
}
