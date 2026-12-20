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
                                    wavelet_q = c(0, 1), plot_style = NULL)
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

  # Compute approximate relative differences for plotting
  # Convert log-ratio back to percentage for readability
  e <- tail_metrics$M_obs_low  # Use small epsilon
  if (!is.finite(e)) e <- 1e-5

  lr_low  <- log((tail_metrics$M_sim_low[pool]  + e) / (tail_metrics$M_obs_low  + e))
  lr_high <- log((tail_metrics$M_sim_high[pool] + e) / (tail_metrics$M_obs_high + e))

  stats_df <- data.frame(idx = pool, mean = rel_diff_mean[pool] * 100,
                         sd   = rel_diff_sd[pool]   * 100, tail_low  = (exp(lr_low)  - 1) * 100,
                         tail_high = (exp(lr_high) - 1) * 100)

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
    stats = .build_figure(".warm_stats_figure", list(stats = stats_df), plot_style),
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
              alpha = max(0.2, 0.5 * min(1, sqrt(20 / n)))) +
    geom_line(data = data.frame(year = seq_along(obs), value = obs), aes(.data$year, .data$value),
              colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$trace_observed),
              linewidth = .FIGURE_MARKS$observed) +
    scale_colour_manual(values = unname(palette[seq_len(n)]), guide = "none") +
    scale_x_continuous(breaks = .serial_year_breaks, expand = expansion(add = 0.5)) +
    labs(x = "Year of series", y = "mm/day") +
    .theme_figure() + theme(panel.grid.major.x = element_blank())
  list(
    panels = list(plot), type = "wide", title = "Annual mean precipitation of the annual model",
    caption = paste0(
      "Annual mean precipitation of the observed record (thick gray line) and of ",
      .caption_members(n), " selected from the annual model (thin colored line",
      if (n > 1L) "s", "). Years are counted from the start of each series.")
  )
}

# Relative differences of each realization, one row per statistic.
.warm_stats_figure <- function(stats, plot_style = NULL) {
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
  simulated <- .plot_color(plot_style, "simulated", marks$point$fill)
  plot <- ggplot(d) +
    geom_hline(yintercept = which(diff(groups) != 0) + 0.5, colour = .FIGURE_COLORS$frame,
               linewidth = 0.25) +
    geom_vline(xintercept = 0, linewidth = marks$reference,
               colour = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed)) +
    geom_rect(data = box, aes(xmin = .data$lowest, xmax = .data$highest,
                              ymin = .data$row - 0.32, ymax = .data$row + 0.32),
              fill = simulated, alpha = 0.22) +
    geom_point(aes(.data$value, .data$y), shape = 21, size = marks$point$size,
               stroke = marks$point$stroke, colour = marks$point$colour, fill = simulated,
               alpha = if (n <= 20L) 1 else 0.5) +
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
      "Statistics of simulated annual mean precipitation relative to the observed record. Points ",
      "show ", .caption_members(n), if (n > 1L) " and shaded boxes their full range",
      ". Dry and wet extremes are the mass in the lower and upper tails of the distribution; the ",
      "driest and wettest means are the extremes over 3 and 5 consecutive years.")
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
      if (n > 1L) paste0("The shaded band shows ", if (full) "the full range" else {
        paste0("the ", sub("^Simulated ", "", band_key), " range")
      }, " of ", n, " realizations. "),
      "The dashed red line marks the ", if (!is.null(wavelet_pars$signif_level)) {
        paste0(.percent(wavelet_pars$signif_level), " ")
      }, "significance threshold",
      if (faded) "; power beyond the vertical dashed line is affected by the ends of the record",
      ".")
  )
}
