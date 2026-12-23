#' Plot Wavelet Power and Global Wavelet Spectrum
#'
#' @description
#' Produces a two-panel diagnostic figure for a 1D time series wavelet analysis:
#' (1) the time-period wavelet power field and (2) the global wavelet spectrum
#' (time-averaged power by period) with its significance threshold.
#'
#' @details
#' \strong{What this plot is for}
#' \itemize{
#'   \item Identify when specific periodicities are active in time (power field).
#'   \item Summarize dominant variability scales across the full record (global spectrum).
#'   \item Check edge effects and statistical significance (COI and contour).
#' }
#'
#' \strong{Key plotting choices}
#' \itemize{
#'   \item Power is colored on a \eqn{\log_2} scale after discarding non-finite values and
#'   non-positive power. Periods are on a \eqn{\log_2} axis.
#'   \item Below the dashed line, the cone of influence, the ends of the record bias the
#'   power. That area is drawn paler in both panels.
#'   \item The power field is drawn on the native wavelet grid (no interpolation) using
#'   explicit cell boundaries, which avoids smoothing artifacts.
#'   \item Color limits are set using robust quantiles (5th-95th percentile) to avoid
#'   low-contrast fields when dynamic range is large.
#'   \item Both panels show periods up to half the record length when the record
#'   is longer than 30 time steps, and up to the whole record otherwise. The
#'   longest periods are dominated by edge effects.
#' }
#'
#' \strong{Inputs must be consistent}
#' \itemize{
#'   \item \code{n_time = length(series)} and \code{n_period = length(period)}.
#'   \item \code{power} and \code{signif_mask} must have dimensions
#'   \code{n_period x n_time}.
#'   \item \code{coi} must have length \code{n_time}.
#'   \item \code{period} must be strictly increasing.
#'   \item If supplied, \code{time} must be strictly increasing and have length \code{n_time}.
#' }
#'
#' @param series Numeric vector. The time series used to define the time dimension
#'   (length must match the number of columns in \code{power}).
#' @param time Optional numeric vector of length \code{length(series)} used for the x-axis.
#'   Must be strictly increasing. If \code{NULL}, uses \code{seq_len(length(series))}.
#' @param period Numeric vector of wavelet periods (scales), typically in years (or days),
#'   strictly increasing.
#' @param power Numeric matrix of wavelet power with dimensions
#'   \code{length(period) x length(series)}.
#' @param gws Numeric vector. Global wavelet spectrum (mean power for each \code{period}).
#'   Must have length \code{length(period)}.
#' @param gws_signif Numeric vector. Significance threshold for \code{gws}. Must have length
#'   \code{length(period)}.
#' @param coi Numeric vector of length \code{length(series)} giving the cone of influence
#'   in the same units as \code{period}. Values outside the plotted period range are ignored.
#' @param signif_mask Numeric matrix with dimensions \code{length(period) x length(series)}.
#'   A contour is drawn at \code{1}. This is typically a significance ratio or a binary mask
#'   encoded as 0/1 (or NA).
#' @param unit Character. Unit of \code{series}, used in the power labels
#'   (default: \code{"mm/day"}).
#' @param signif_level Optional number between 0 and 1, the significance level behind
#'   \code{gws_signif} and \code{signif_mask}, named in the legend and the caption.
#'
#' @return A \code{patchwork} object combining the power-field panel and the global spectrum panel.
#'
#' @seealso
#' \code{\link{plot_wavelet_global_spectrum}} for a standalone global spectrum plot.
#'
#' @examples
#' \dontrun{
#' # Assuming you computed wavelet outputs elsewhere:
#' # w <- analyze_wavelet_spectrum(series)
#' p <- plot_wavelet_power(
#'   series      = series,
#'   time        = years,
#'   period      = w$period,
#'   power       = w$power,
#'   gws         = w$gws,
#'   gws_signif  = w$gws_signif,
#'   coi         = w$coi,
#'   signif_mask = w$signif_mask,
#'   unit        = "mm"
#' )
#' print(p)
#' }
#'
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @export
#' @import ggplot2
#' @import patchwork
#' @import scales
#' @importFrom stats quantile
plot_wavelet_power <- function(
    series,
    time = NULL,
    period,
    power,
    gws,
    gws_signif,
    coi,
    signif_mask,
    unit = "mm/day",
    plot_style = NULL,
    signif_level = NULL
) {

  .validate_plot_style(plot_style)

  if (!is.numeric(series)) stop("'series' must be numeric.", call. = FALSE)
  n_time <- length(series)
  n_period <- length(period)

  if (!is.matrix(power) || nrow(power) != n_period || ncol(power) != n_time) {
    stop("Invalid 'power' dimensions.", call. = FALSE)
  }
  if (!is.matrix(signif_mask)) stop("'signif_mask' must be a matrix.", call. = FALSE)

  time_axis <- if (is.null(time)) seq_len(n_time) else time

  # Show periods up to half the record when it is longer than 30 steps, else
  # up to the whole record: the longest periods are edge effects.
  step <- if (n_time > 1L) stats::median(diff(time_axis)) else 1
  shown <- period <= (if (n_time > 30L) n_time / 2 else n_time) * step
  if (sum(shown) >= 2L) {
    period <- period[shown]
    power <- power[shown, , drop = FALSE]
    signif_mask <- signif_mask[shown, , drop = FALSE]
    gws <- gws[shown]
    gws_signif <- gws_signif[shown]
    n_period <- length(period)
  }

  .build_figure(".wavelet_power_figure", list(
    time = time_axis, period = period, power = power, gws = gws, gws_signif = gws_signif,
    coi = coi, signif_mask = signif_mask, unit = unit, signif_level = signif_level
  ), plot_style)
}

# Builder for .build_figure(): the wavelet power field and the global spectrum.
.wavelet_power_figure <- function(time, period, power, gws, gws_signif, coi, signif_mask,
                                  unit, signif_level = NULL, plot_style = NULL) {
  n_time <- length(time)
  n_period <- length(period)
  years <- .cell_edges(time)
  # Cell edges halfway between periods on the log axis.
  edges <- 2^.cell_edges(log2(period))
  power[!is.finite(power) | power <= 0] <- NA_real_
  field <- data.frame(
    x = rep(time, times = n_period), y = rep(period, each = n_time),
    xmin = rep(years[-length(years)], times = n_period), xmax = rep(years[-1L], times = n_period),
    ymin = rep(edges[-length(edges)], each = n_time), ymax = rep(edges[-1L], each = n_time),
    z = as.vector(t(log2(power))), signif = as.vector(t(signif_mask))
  )
  x_limits <- range(years)
  longest <- max(edges)
  y_limits <- c(longest, min(edges)) # short periods on top
  # Extend the cone to the panel edges, half a year beyond the first and last year.
  cone <- data.frame(x = c(x_limits[[1L]], time, x_limits[[2L]]),
                     y = pmin(c(coi[[1L]], coi, coi[[n_time]]), longest))
  reliable <- max(cone$y, na.rm = TRUE)
  color_limits <- stats::quantile(field$z[is.finite(field$z)], c(0.05, 0.95), names = FALSE)

  marks <- .FIGURE_MARKS
  guide_color <- .plot_color(plot_style, "reference", .FIGURE_COLORS$ink)
  palette <- plot_style$power_palette
  if (is.null(palette)) palette <- scales::viridis_pal(option = "C")(256L)
  power_unit <- paste0("(", unit, ")\u00b2")
  level <- .significance_label(signif_level)

  left <- ggplot(field) +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax,
                  fill = .data$z)) +
    geom_ribbon(data = cone, aes(x = .data$x, ymin = .data$y, ymax = longest),
                fill = "white", alpha = 0.55) +
    geom_line(data = cone, aes(.data$x, .data$y), colour = guide_color,
              linewidth = marks$guide, linetype = "22") +
    scale_fill_gradientn(
      colours = palette, limits = color_limits, oob = scales::squish, na.value = "white",
      breaks = scales::breaks_width(max(1, ceiling(diff(color_limits) / 6))),
      labels = function(z) ifelse(z < 0, paste0("1/", 2^-z), 2^z),
      name = paste("Power", power_unit)) +
    .scale_period("y") +
    coord_cartesian(xlim = x_limits, ylim = y_limits, expand = FALSE) +
    labs(x = "Year", y = "Period (years)", title = "Wavelet power spectrum") +
    .theme_figure() +
    theme(legend.position = "bottom", legend.justification.bottom = "left",
          legend.key.height = grid::unit(2, "mm"), legend.key.width = grid::unit(12, "mm"),
          legend.title = element_text(vjust = 1, margin = margin(r = 8)),
          legend.margin = margin(0, 0, 0, 0))
  # Without significant power there is no contour to draw.
  mask <- field$signif[is.finite(field$signif)]
  if (length(mask) > 0L && min(mask) < 1 && max(mask) >= 1) {
    left <- left + stat_contour(aes(.data$x, .data$y, z = .data$signif), breaks = 1,
                                colour = "black", linewidth = marks$reference)
  }

  spectrum <- data.frame(period = period, gws = gws, signif = gws_signif)
  top <- max(pretty(c(0, spectrum$gws, spectrum$signif)))
  keys <- c("Observed", level)
  colors <- c(.plot_color(plot_style, "observed", .FIGURE_COLORS$observed),
              .plot_color(plot_style, "reference", .FIGURE_COLORS$reference))
  right <- ggplot(spectrum, aes(y = .data$period)) +
    geom_path(aes(x = .data$signif, colour = level, linetype = level),
              linewidth = marks$reference, na.rm = TRUE) +
    geom_path(aes(x = .data$gws, colour = "Observed", linetype = "Observed"),
              linewidth = marks$observed, na.rm = TRUE) +
    annotate("rect", xmin = 0, xmax = top, ymin = reliable, ymax = longest,
             fill = "white", alpha = 0.65) +
    geom_hline(yintercept = reliable, colour = guide_color, linewidth = marks$guide,
               linetype = "22") +
    scale_colour_manual(NULL, values = stats::setNames(colors, keys), breaks = keys) +
    scale_linetype_manual(NULL, values = stats::setNames(c("solid", "32"), keys), breaks = keys) +
    .scale_period("y") +
    coord_cartesian(xlim = c(0, top), ylim = y_limits, expand = FALSE) +
    labs(x = paste("Power", power_unit), y = NULL, title = "Global wavelet spectrum") +
    # Below the panel, because the lines can run through any corner.
    .theme_figure() +
    theme(legend.position = "bottom", legend.justification.bottom = "left",
          legend.direction = "vertical", legend.key.width = grid::unit(5, "mm"),
          legend.key.height = grid::unit(2.8, "mm"), legend.key.spacing.y = grid::unit(0, "mm"),
          legend.margin = margin(0, 0, 0, 0))

  list(
    panels = list(left, right), type = "tall", columns = 2L, widths = c(2.6, 1),
    title = "Wavelet power of the observed annual series",
    caption = paste0(
      "Wavelet analysis of the observed annual series, ", min(time), "\u2013", max(time),
      ". a) Wavelet power by year and period; contours enclose ",
      if (is.null(signif_level)) "significant power" else {
        paste("power that is significant at the", .percent(signif_level, 1L), "level")
      },
      ". b) Global wavelet spectrum, the average of the power over time, with its ",
      if (!is.null(signif_level)) paste0(.percent(signif_level, 1L), " "),
      "significance threshold. Power in the faded areas is affected by the ends of the record.")
  )
}

# Edges of cells centered on increasing positions.
.cell_edges <- function(x) {
  n <- length(x)
  if (n == 1L) return(x + c(-0.5, 0.5))
  mids <- (x[-1L] + x[-n]) / 2
  c(2 * x[[1L]] - mids[[1L]], mids, 2 * x[[n]] - mids[[n - 1L]])
}

.percent <- function(x, digits = 0L) paste0(round(100 * x, digits), "%")

.significance_label <- function(signif_level) {
  if (is.null(signif_level)) "Significance" else paste(.percent(signif_level, 1L), "significance")
}

# Periods on a log2 axis: increasing to the right, or downward.
.scale_period <- function(axis) {
  breaks <- c(2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128)
  if (axis == "y") scale_y_continuous(transform = c("log2", "reverse"), breaks = breaks)
  else scale_x_continuous(transform = "log2", breaks = breaks)
}


# Draw the filter's spectrum comparison over the same periods as the observed
# wavelet figure, with the same limit of reliable periods. The filter itself
# compares a shorter range of periods, the one the shorter series supports.
.align_wavelet_axes <- function(power_plot, filter_plot, plot_style = NULL) {
  observed <- attr(power_plot, "weathergenr_build")$args
  args <- attr(filter_plot, "weathergenr_build")$args
  args$period <- observed$period
  args$obs <- observed$gws
  args$signif <- observed$gws_signif
  args$limits <- range(2^.cell_edges(log2(observed$period)))
  args$reliable <- max(observed$coi, na.rm = TRUE)
  .build_figure(".warm_wavelet_figure", args, plot_style)
}


#' Plot Global Wavelet Spectrum
#'
#' @description
#' Plots the global wavelet spectrum (time-averaged wavelet power by period)
#' for an observed series, together with a period-wise significance threshold.
#' Optionally overlays the ensemble mean of simulated global spectra.
#'
#' @details
#' \strong{What this plot is for}
#' \itemize{
#'   \item Identify dominant variability scales (peaks in global power).
#'   \item Compare observed spectral structure to a simulated ensemble.
#'   \item Interpret variability relative to a significance threshold.
#' }
#'
#' \strong{Ensemble behavior}
#' When \code{sim_power} is provided, the function adds the ensemble mean as a solid line.
#' This function intentionally keeps the default view simple; if you want an ensemble
#' envelope (e.g., min/max or quantiles) add it outside this function.
#'
#' @param period Numeric vector of wavelet periods (scales), typically in years (or days).
#'   Should be strictly increasing for meaningful interpretation.
#' @param signif Numeric vector of length \code{length(period)} giving the global-spectrum
#'   significance threshold at each period.
#' @param obs_power Numeric vector of length \code{length(period)} giving the observed
#'   global wavelet spectrum.
#' @param sim_power Optional numeric matrix of simulated global spectra with
#'   \code{nrow(sim_power) == length(period)} and one column per simulation.
#'
#' @return A \code{ggplot} object.
#'
#' @seealso
#' \code{\link{plot_wavelet_power}} for a combined diagnostic plot including the time-period power field.
#'
#' @examples
#' \dontrun{
#' p <- plot_wavelet_global_spectrum(
#'   period   = w$period,
#'   signif   = w$gws_signif,
#'   obs_power = w$gws,
#'   sim_power = w$gws_sim  # matrix: period x n_sim (optional)
#' )
#' print(p)
#' }
#'
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @export
#' @import ggplot2
#' @importFrom tibble tibble
plot_wavelet_global_spectrum <- function(
    period,
    signif,
    obs_power,
    sim_power = NULL,
    plot_style = NULL
) {

  .validate_plot_style(plot_style)

  df_obs <- data.frame(
    period = period,
    obs = obs_power,
    signif = signif
  )

  marks <- .FIGURE_MARKS
  p <- ggplot(df_obs, aes(x = period)) +
    .theme_figure() +
    geom_line(aes(y = obs), color = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed),
              linewidth = marks$observed) +
    geom_line(aes(y = signif), linetype = "32", linewidth = marks$reference,
              color = .plot_color(plot_style, "reference", .FIGURE_COLORS$reference)) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Period (years)", y = "Power (mm/day)\u00b2")

  if (!is.null(sim_power)) {
    sim_mu <- rowMeans(sim_power, na.rm = TRUE)
    p <- p + geom_line(
      data = tibble(period = period, sim_mu = sim_mu),
      aes(x = period, y = sim_mu),
      color = .plot_color(plot_style, "simulated", "black"),
      linewidth = marks$simulated
    )
  }

  p <- .add_plot_theme(p, plot_style$theme)
  attr(p, "weathergenr_geometry") <- list(size = unname(.figure_canvas("wide")) / 25.4,
                                         fixed_text = TRUE)
  p
}
