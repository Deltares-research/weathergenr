# ==============================================================================
# Internal Plotting Function for filter_warm_pool()
# ==============================================================================

#' Create diagnostic plots for filtered pool
#'
#' @description
#' Internal function used by filter_warm_pool() to create diagnostic plots.
#' Shows time series, relative differences in summary statistics (including the
#' driest and wettest means over 3 and 5 consecutive years), and wavelet GWS
#' comparisons. Differences in multi-year extremes also reflect the length of the
#' series: a longer simulation reaches further extremes than a short record. The
#' filter compares spectra only up to the longest period the shorter series
#' supports, which can be less than the figure shows.
#'
#' @param obs_series Numeric vector of observed values
#' @param sim_series Numeric matrix of simulated values, years in rows. Its
#'   length may differ from \code{obs_series}.
#' @param pool Integer vector of pool indices
#' @param rel_diff_mean Relative differences in mean
#' @param rel_diff_sd Relative differences in SD
#' @param tail_metrics Tail metrics list
#' @param power_period Wavelet periods
#' @param power_obs Observed GWS
#' @param power_signif Significance curve, for display only. Pass the unmasked
#' variant (\code{gws_signif_unmasked}); the COI-masked inference curve is NA
#' wherever the cone of influence cannot support a test, which draws the
#' threshold as a stub over the short periods instead of across the axis.
#' @param wavelet_pars Named list. Wavelet settings passed to analyze_wavelet_spectrum() (signif_level,
#' noise_type, period_lower_limit, detrend).
#' @param wavelet_q Two probabilities, the quantiles of the simulated spectra that
#'   bound the shaded band. The default \code{c(0, 1)} is their full range.
#' @param tail_p Two probabilities, the observed quantiles that bound the lower and
#'   the upper tail in \code{tail_metrics}. Used in the caption only.
#' @return List of ggplot objects (timeseries, stats, wavelet_gws)
#'
#' @keywords internal
#' @import ggplot2
#' @importFrom stats quantile
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @export
plot_filter_diagnostics <- function(obs_series, sim_series, pool,
                                    rel_diff_mean, rel_diff_sd, tail_metrics,
                                    power_period, power_obs, power_signif,
                                    wavelet_pars,
                                    wavelet_q = c(0, 1), plot_style = NULL,
                                    tail_p = c(0.2, 0.8))
  {

  .validate_plot_style(plot_style)

  # Validate inputs
  if (!is.numeric(obs_series) || !is.vector(obs_series)) {
    stop("obs_series must be numeric vector.", call. = FALSE)
  }
  if (!is.matrix(sim_series) || !is.numeric(sim_series)) {
    stop("sim_series must be numeric matrix.", call. = FALSE)
  }
  # The series may differ in length: each is drawn whole from year 1.
  if (!is.numeric(wavelet_q) || length(wavelet_q) != 2L ||
      any(!is.finite(wavelet_q)) || any(wavelet_q < 0) || any(wavelet_q > 1) ||
      wavelet_q[1] >= wavelet_q[2]) {
    stop("wavelet_q must be two probabilities in [0,1] with q1<q2.", call. = FALSE)
  }

  # Extract pool data
  sim_pool <- sim_series[, pool, drop = FALSE]
  if (is.null(colnames(sim_pool))) colnames(sim_pool) <- paste0("rlz_", pool)

  # Relative to an observed tail mass of zero there is no difference to draw.
  percent <- function(sim, obs) if (isTRUE(obs > 0)) 100 * (sim[pool] / obs - 1) else NA_real_
  stats_df <- data.frame(idx = pool, mean = rel_diff_mean[pool] * 100, sd = rel_diff_sd[pool] * 100,
                         tail_low = percent(tail_metrics$M_sim_low, tail_metrics$M_obs_low),
                         tail_high = percent(tail_metrics$M_sim_high, tail_metrics$M_obs_high))

  if (is.null(wavelet_pars) || !is.list(wavelet_pars)) {
    stop("wavelet_pars must be a named list (signif_level, noise_type, period_lower_limit, detrend).",
         call. = FALSE)
  }

  # Lowest and highest means over 3 and 5 consecutive years. A long simulation
  # reaches further extremes than a short record by its length alone.
  observed_runs <- .consecutive_year_extremes(obs_series)
  runs <- apply(sim_pool, 2L, .consecutive_year_extremes)
  stats_df <- cbind(stats_df, t(100 * (runs / observed_runs - 1)))

  list(
    timeseries = .build_figure(".warm_timeseries_figure",
                               list(obs = obs_series, sim = sim_pool), plot_style),
    stats = .build_figure(".warm_stats_figure", list(stats = stats_df, tail_p = tail_p), plot_style),
    wavelet_gws = .build_figure(".warm_wavelet_figure", list(
      sim = sim_pool, wavelet_pars = wavelet_pars, period = as.numeric(power_period),
      obs = as.numeric(power_obs), signif = as.numeric(power_signif), wavelet_q = wavelet_q
    ), plot_style)
  )
}

.consecutive_year_extremes <- function(x) {
  unlist(lapply(c(3L, 5L), function(k) {
    ends <- c(NA_real_, NA_real_)
    if (length(x) >= k) ends <- range(stats::filter(x, rep(1 / k, k)), na.rm = TRUE)
    stats::setNames(ends, paste0(c("min", "max"), k))
  }))
}

# The functions below are builders for .build_figure(), which describes what they
# return.

# Colors that stay distinct among many realizations: the scenario colors, then four
# chosen to differ most from those and from the observed gray, with normal and
# red-green color-blind vision. Beyond twelve the colors repeat.
.TRACE_COLORS <- c(.perturbation_scenario_colors, "#C7545A", "#60C9C7", "#803F42", "#88C96F")

# Annual series of the observed record and the retained realizations.
.warm_timeseries_figure <- function(obs, sim, plot_style = NULL) {
  n <- ncol(sim)
  members <- data.frame(year = rep(seq_len(nrow(sim)), n),
                        series = factor(rep(colnames(sim), each = nrow(sim)), colnames(sim)),
                        value = as.vector(sim))
  palette <- plot_style$ensemble_palette
  if (is.null(palette)) {
    simulated <- .plot_color(plot_style, "simulated", NULL)
    palette <- rep_len(if (is.null(simulated)) .TRACE_COLORS else simulated, n)
  } else if (length(palette) < n) {
    palette <- grDevices::colorRampPalette(palette)(n)
  }
  plot <- ggplot() +
    geom_line(data = members, aes(.data$year, .data$value, colour = .data$series),
              linewidth = .FIGURE_MARKS$trace,
              # Fainter as the number of traces grows, so the observed line stays clear.
              alpha = max(0.1, 0.25 * min(1, sqrt(20 / n)))) +
    geom_line(data = data.frame(year = seq_along(obs), value = obs), aes(.data$year, .data$value),
              colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$trace_observed),
              linewidth = .FIGURE_MARKS$observed) +
    scale_colour_manual(values = unname(palette[seq_len(n)]), guide = "none") +
    scale_x_continuous(breaks = .serial_year_breaks, expand = expansion(add = 0.5)) +
    labs(x = "Serial year", y = "mm/day") +
    .theme_figure() + theme(panel.grid.major.x = element_blank())
  list(
    panels = list(plot), type = "wide", title = "Annual mean precipitation of the annual model",
    caption = paste0(
      "Annual mean precipitation, averaged over all grid cells, of the observed record (thick line) ",
      "and of ", .caption_members(n), " of the annual model (thin line", if (n > 1L) "s", "). ",
      .CAPTION_YEARS)
  )
}

# Relative differences of each realization, one row per statistic.
.warm_stats_figure <- function(stats, tail_p = c(0.2, 0.8), plot_style = NULL) {
  # Overall, dry and wet statistics, in that order.
  rows <- c(
    mean = "Mean", sd = "Standard\ndeviation",
    tail_low = "Dry extremes\n(lower-tail mass)", min3 = "Driest\n3-year mean",
    min5 = "Driest\n5-year mean",
    tail_high = "Wet extremes\n(upper-tail mass)", max3 = "Wettest\n3-year mean",
    max5 = "Wettest\n5-year mean")
  groups <- c(1, 1, 2, 2, 2, 3, 3, 3)
  d <- data.frame(series = rep(seq_len(nrow(stats)), length(rows)),
                  row = rep(seq_along(rows), each = nrow(stats)),
                  value = unlist(stats[names(rows)], use.names = FALSE))
  d <- d[is.finite(d$value), ]
  if (nrow(d) == 0L) return(list(empty = "No statistics to compare"))
  # A statistic the record is too short for has no row.
  shown <- sort(unique(d$row))
  d$row <- match(d$row, shown)
  groups <- groups[shown]
  k <- length(shown)
  n <- nrow(stats)
  # Spread the points by a fixed pattern: the figure is the same every time and
  # drawing it leaves the random seed alone.
  d$y <- d$row + 0.42 * ((d$series * 0.618034) %% 1 - 0.5)
  box <- stats::aggregate(value ~ row, d, range)
  box <- data.frame(row = box$row, lowest = box$value[, 1L], highest = box$value[, 2L])
  # 25% either side of zero, so small differences look small; wider if needed.
  most <- max(abs(d$value))
  limit <- if (most <= 25) 25 else ceiling(most / 10) * 10
  step <- if (limit == 25) 5 else if (limit <= 60) 10 else 10 * ceiling(limit / 60)
  marks <- .FIGURE_MARKS
  simulated <- .plot_color(plot_style, "simulated", marks$point$colour)
  plot <- ggplot(d) +
    geom_hline(yintercept = which(diff(groups) != 0) + 0.5, colour = .FIGURE_COLORS$frame,
               linewidth = 0.25) +
    geom_vline(xintercept = 0, linewidth = marks$reference,
               colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed)) +
    geom_rect(data = box, aes(xmin = .data$lowest, xmax = .data$highest,
                              ymin = .data$row - 0.32, ymax = .data$row + 0.32),
              fill = simulated, alpha = 0.12) +
    geom_point(aes(.data$value, .data$y), shape = 16, size = marks$point$size,
               colour = simulated, alpha = marks$point$alpha) +
    scale_x_continuous(limits = c(-limit, limit), expand = expansion(mult = 0.02),
                       breaks = seq(-floor(limit / step), floor(limit / step)) * step,
                       labels = function(v) ifelse(v > 0, paste0("+", v), v)) +
    scale_y_reverse(limits = c(k + 0.5, 0.5), breaks = seq_len(k), labels = unname(rows[shown]),
                    expand = c(0, 0)) +
    labs(x = "% difference", y = NULL) +
    .theme_figure() +
    theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 7, colour = .FIGURE_COLORS$ink, lineheight = 0.95,
                                     margin = margin(r = 6)))
  list(
    panels = list(plot), type = "tall", title = "Annual statistics of the annual model",
    caption = paste0(
      "Difference between simulated and observed statistics of annual mean precipitation, in ",
      "percent of the observed value. Points show ", .caption_members(n),
      if (n > 1L) " and shaded boxes their full range",
      ". Lower-tail mass measures how often and how far years fall below the observed ",
      .ordinal(round(100 * tail_p[[1L]], 1)), " percentile, and upper-tail mass how often and how ",
      "far they exceed the ", .ordinal(round(100 * tail_p[[2L]], 1)), "; for both, positive values ",
      "mean stronger extremes. The driest and wettest means are the lowest and highest averages ",
      "over 3 and 5 consecutive years.")
  )
}

# Global wavelet spectra of the observed and simulated annual series.
# limits: period range of the axis; reliable: longest period inside the observed
# cone of influence. Both come from the observed wavelet figure when there is one.
.warm_wavelet_figure <- function(sim, wavelet_pars, period, obs, signif, wavelet_q = c(0, 1),
                                 limits = range(period), reliable = NULL, plot_style = NULL) {
  n <- ncol(sim)
  spectra <- vapply(seq_len(n), function(j) {
    w <- analyze_wavelet_spectrum(
      sim[, j], signif = wavelet_pars$signif_level, noise = wavelet_pars$noise_type,
      min_period = wavelet_pars$period_lower_limit, detrend = isTRUE(wavelet_pars$detrend),
      mode = "fast")
    fill_nearest(as.numeric(gws_regrid(w, target_period = period, use_unmasked = TRUE)))
  }, numeric(length(period)))
  spectra <- matrix(spectra, ncol = n)
  quantiles <- apply(spectra, 1L, stats::quantile, probs = wavelet_q, na.rm = TRUE, names = FALSE)
  band <- data.frame(period = period, lowest = quantiles[1L, ], highest = quantiles[2L, ],
                     mean = rowMeans(spectra, na.rm = TRUE))
  observed <- data.frame(period = period, obs = obs, signif = signif)

  full <- all(wavelet_q == c(0, 1))
  band_key <- if (full) "Simulated range" else {
    paste0("Simulated ", round(100 * wavelet_q[[1L]]), "\u2013", .percent(wavelet_q[[2L]]))
  }
  keys <- c("Observed", "Simulated mean", .significance_label(wavelet_pars$signif_level))
  marks <- .FIGURE_MARKS
  simulated <- .plot_color(plot_style, "simulated", NULL)
  values <- c(.plot_color(plot_style, "observed", .FIGURE_COLORS$observed),
              if (is.null(simulated)) .FIGURE_COLORS$simulated_mean else simulated,
              .plot_color(plot_style, "reference", .FIGURE_COLORS$reference))
  top <- max(pretty(c(0, band$highest, band$mean, obs, signif)))
  plot <- ggplot() +
    geom_ribbon(data = band, aes(.data$period, ymin = .data$lowest, ymax = .data$highest,
                                 fill = band_key), alpha = 0.2) +
    geom_line(data = observed, na.rm = TRUE, linewidth = marks$reference,
              aes(.data$period, .data$signif, colour = keys[[3L]], linetype = keys[[3L]])) +
    geom_line(data = band, linewidth = marks$simulated,
              aes(.data$period, .data$mean, colour = keys[[2L]], linetype = keys[[2L]])) +
    geom_line(data = observed, na.rm = TRUE, linewidth = marks$observed,
              aes(.data$period, .data$obs, colour = keys[[1L]], linetype = keys[[1L]])) +
    scale_colour_manual(NULL, values = stats::setNames(values, keys), breaks = keys) +
    scale_linetype_manual(NULL, values = stats::setNames(c("solid", "solid", "32"), keys),
                          breaks = keys) +
    scale_fill_manual(NULL, values = stats::setNames(
      if (is.null(simulated)) .FIGURE_COLORS$simulated else simulated, band_key)) +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1),
           fill = guide_legend(order = 2)) +
    .scale_period("x") +
    coord_cartesian(xlim = limits, ylim = c(0, top), expand = FALSE) +
    labs(x = "Period (years)", y = "(mm/day)\u00b2") +
    .theme_figure() + .theme_inside_legend()
  faded <- !is.null(reliable) && reliable < limits[[2L]]
  if (faded) {
    plot <- plot +
      annotate("rect", xmin = reliable, xmax = limits[[2L]], ymin = 0, ymax = top,
               fill = "white", alpha = 0.65) +
      geom_vline(xintercept = reliable, colour = .FIGURE_COLORS$ink, linewidth = marks$guide,
                 linetype = "22")
  }
  list(
    panels = list(plot), type = "wide", title = "Global wavelet spectra of the annual series",
    caption = paste0(
      "Global wavelet spectra of observed and simulated annual mean precipitation. ",
      if (n > 1L) paste0("The simulated line shows the mean and the shaded band ", if (full) "the full range" else {
        paste0("the ", sub("^Simulated ", "", band_key), " range")
      }, " of ", n, " realizations. "),
      "The dashed curve marks the ", if (!is.null(wavelet_pars$signif_level)) {
        paste0(.percent(wavelet_pars$signif_level, 1L), " ")
      }, "significance threshold of the observed series.",
      if (faded) " Power in the faded area is affected by the ends of the record.")
  )
}

# Axis labels such as 6\u00b0W, which make an axis title unnecessary. Longitudes can
# run from 0 to 360.
.degree_labels <- function(positive, negative) {
  function(v) {
    v <- ifelse(v > 180, v - 360, v)
    ifelse(is.na(v), NA, paste0(vapply(abs(v), format, character(1)), "\u00b0",
                                ifelse(v > 0, positive, ifelse(v < 0, negative, ""))))
  }
}

# Principal components of the annual field: a map per component above its scores.
# x and y are cell coordinates, correlation is cells x components, scores is
# years x components, and share the variance explained by each component.
.warm_components_figure <- function(x, y, correlation, year, scores, share, plot_style = NULL) {
  n_used <- ncol(scores)
  # More than four columns make the maps too small to read
  k <- min(n_used, 4L)
  marks <- .FIGURE_MARKS

  # Coordinates that can be degrees are drawn as such; a degree of longitude
  # shrinks away from the equator.
  degrees <- max(abs(x)) <= 360 && max(abs(y)) <= 90
  spacing <- function(v) {
    v <- sort(unique(v))
    if (length(v) > 1L) min(diff(v)) else NA_real_
  }
  cell <- c(spacing(x), spacing(y))
  cell[is.na(cell)] <- if (all(is.na(cell))) 1 else cell[!is.na(cell)]
  extent <- c(diff(range(x)), diff(range(y))) + cell
  aspect <- extent[[2L]] / extent[[1L]] / (if (degrees) cos(mean(y) * pi / 180) else 1)

  # The page height gives the maps their true proportions, within limits for a
  # very long or flat domain.
  width <- c(80, 130, 180, 180)[[k]]
  map_height <- (width - 8) / k * 0.86 * min(max(aspect, 0.4), 1.5)
  if (map_height > 75) {
    width <- max(width * 75 / map_height, 60)
    map_height <- 75
  }
  score_height <- 27

  # Purple and orange carry no meaning of wet or dry, because the sign is arbitrary
  colors <- c("#7F3B08", "#E08214", "#FEE0B6", "#F7F7F7", "#D8DAEB", "#8073AC", "#2D004B")
  # Later components correlate weakly with most cells. Square-root distances from
  # zero give those correlations visible colors.
  stretch <- scales::trans_new("signed_sqrt", function(r) sign(r) * sqrt(abs(r)),
                               function(z) sign(z) * z^2)

  maps <- lapply(seq_len(k), function(q) {
    ggplot(data.frame(x = x, y = y, z = correlation[, q])) +
      # Mid-gray outlines separate the cells on dark and on pale colors
      geom_tile(aes(.data$x, .data$y, fill = .data$z), width = cell[[1L]], height = cell[[2L]],
                colour = scales::alpha("grey60", 0.6), linewidth = 0.12) +
      scale_fill_gradientn(
        colours = colors, limits = c(-1, 1), na.value = "grey70", name = "Correlation",
        transform = stretch, breaks = c(-1, -0.5, -0.1, 0, 0.1, 0.5, 1),
        labels = c("-1", "-0.5", "-0.1", "0", "0.1", "0.5", "1"),
        guide = if (q == 1L) "colourbar" else "none") +
      scale_x_continuous(n.breaks = 4, labels = if (degrees) .degree_labels("E", "W") else waiver()) +
      scale_y_continuous(n.breaks = 4, labels = if (degrees) .degree_labels("N", "S") else waiver()) +
      coord_cartesian(expand = FALSE) +
      labs(x = if (degrees) NULL else "x", y = if (degrees) NULL else "y",
           title = paste0("Component ", q, ": ", .percent(share[[q]]), if (k < 4L) " of variance")) +
      .theme_figure() +
      theme(panel.grid.major = element_blank(), plot.margin = margin(2, 4, 0, 2),
            legend.key.height = grid::unit(2, "mm"), legend.key.width = grid::unit(7.5, "mm"),
            legend.title = element_text(vjust = 1, margin = margin(r = 6)))
  })

  ticks <- .year_axis_breaks(range(year), max_labels = c(8L, 6L, 5L, 4L)[[k]])
  # One scale for all: a component counts in the choice of years by its spread
  limits <- range(scores[, seq_len(k)]) * 1.05
  series <- lapply(seq_len(k), function(q) {
    ggplot(data.frame(year = year, score = scores[, q]), aes(.data$year, .data$score)) +
      geom_hline(yintercept = 0, colour = .FIGURE_COLORS$frame, linewidth = marks$guide) +
      geom_line(colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed),
                linewidth = marks$simulated) +
      scale_x_continuous(breaks = ticks$major, expand = expansion(add = 0.5)) +
      coord_cartesian(ylim = limits) +
      labs(x = NULL, y = "Score", title = NULL) +
      .theme_figure() + theme(panel.grid.major.x = element_blank(), plot.margin = margin(3, 4, 2, 2))
  })

  list(
    panels = c(maps, series), type = "tall", columns = k, widths = rep(1, k),
    heights = c(map_height, score_height), size = c(width, map_height + score_height + 24),
    legend_height = 5,
    title = "Principal components of the observed annual field",
    caption = paste0(
      if (n_used == 1L) "Principal component" else "Principal components",
      " of the observed annual means of all grid cells, ", min(year), "\u2013", max(year),
      ", as used by the annual model. ",
      if (n_used > 1L) paste0("The ", n_used, " components together explain ", .percent(sum(share)),
                              " of the variance. "),
      if (n_used > k) paste0("The first ", k, " are shown. "),
      if (k == 4L) "Percentages are shares of the variance. ",
      "Maps show the correlation between the annual series of each grid cell and the score of the ",
      "component. The color scale is stretched near zero to show weak correlations. ",
      if (anyNA(correlation)) "Gray cells do not vary from year to year. ",
      "Lines show the score in each year, on a common scale; the further from zero, the stronger ",
      "the pattern of the map in that year. The sign of a component is arbitrary.")
  )
}
