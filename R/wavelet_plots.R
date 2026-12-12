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
#'   \item Power is shown on a \eqn{\log_2} scale after discarding non-finite values and
#'   non-positive power.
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
#' @param unit Character. Unit label used in the global spectrum axis label (default: \code{"mm"}).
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
#'   \code{\link{export_weather_plot}}. Default NULL preserves existing styling.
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
    unit = "mm",
    plot_style = NULL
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

  .cell_bounds <- function(x) {
    mids <- (x[-1L] + x[-length(x)]) / 2
    list(
      lower = c(x[1L] - (mids[1L] - x[1L]), mids),
      upper = c(mids, x[length(x)] + (x[length(x)] - mids[length(mids)]))
    )
  }

  xb <- .cell_bounds(time_axis)
  yb <- .cell_bounds(period)

  power[!is.finite(power) | power <= 0] <- NA_real_
  z <- log2(power)

  df_power <- data.frame(
    x = rep(time_axis, times = n_period),
    y = rep(period, each = n_time),
    xmin = rep(xb$lower, times = n_period),
    xmax = rep(xb$upper, times = n_period),
    ymin = rep(yb$lower, each = n_time),
    ymax = rep(yb$upper, each = n_time),
    z = as.vector(t(z))
  )

  # compute limits from finite z only (but do NOT drop rows)
  zlims <- stats::quantile(df_power$z[is.finite(df_power$z)], c(0.05, 0.95), na.rm = TRUE)

  y_limits <- range(c(yb$lower, yb$upper), finite = TRUE)
  x_limits <- range(c(xb$lower, xb$upper), finite = TRUE)

  p_spectrum <- ggplot(df_power) +
    theme_weathergenr() +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = z)) +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    (if (is.null(plot_style$power_palette)) {
      scale_fill_viridis_c(option = "C", na.value = "white",
                          limits = zlims, oob = scales::squish)
    } else {
      scale_fill_gradientn(colors = plot_style$power_palette, na.value = "white",
                           limits = zlims, oob = scales::squish)
    }) +
    coord_cartesian(xlim = x_limits, ylim = rev(y_limits), expand = FALSE) +
    labs(x = "Time", y = "Period (years)") +
    guides(fill = "none") +
    geom_line(
      data = data.frame(x = time_axis, y = coi),
      aes(x = x, y = y),
      linetype = "dashed", color = .plot_color(plot_style, "reference", "red"),
      linewidth = .PLOT_GEOM$line$reference$linewidth
    ) +
    stat_contour(
      data = data.frame(
        x = rep(time_axis, times = n_period),
        y = rep(period, each = n_time),
        z = as.vector(t(signif_mask))
      ),
      aes(x = x, y = y, z = z),
      breaks = 1,
      color = .plot_color(plot_style, "reference", "black"))

  gws_df <- data.frame(period = period, gws = gws, signif = gws_signif)

  p_gws <- ggplot(gws_df, aes(x = period, y = gws)) +
    theme_weathergenr() +
    geom_line(color = .plot_color(plot_style, "observed", "blue"), linewidth = .PLOT_GEOM$line$observed$linewidth) +
    geom_line(aes(y = signif), color = .plot_color(plot_style, "reference", "red"), linetype = "dashed",
              linewidth = .PLOT_GEOM$line$reference$linewidth) +
    scale_x_reverse(expand = c(0,0)) +
    coord_flip(xlim = range(period), expand = FALSE) +
    labs(y = bquote(Power ~ (.(unit)^2)), x = "")

  p <- .style_plot(p_spectrum + p_gws + plot_layout(widths = c(3, 1.2)), plot_style)
  attr(p, "weathergenr_geometry") <- list(size = c(9, 4.5))
  p
}


# Put the observed global spectrum (panel b of plot_wavelet_power()) and the
# WARM filter's spectrum comparison on the same axes: the periods the power
# field shows and power from zero to a rounded maximum of both. The observed
# spectrum and its significance line run over the whole axis in both. The filter
# compares the simulated spectra over a shorter window, the cone of influence of
# the shorter series, so their band and mean end there and the rest of the axis
# is shaded as not compared. The axes are also recorded as an attribute, for
# styling that rebuilds scales.
.align_wavelet_axes <- function(power_plot, filter_plot) {
  field <- power_plot[[1]]$data
  gws <- power_plot[[2]]$data
  periods <- range(c(field$ymin, field$ymax), finite = TRUE)
  has <- function(layer, column) is.data.frame(layer$data) && column %in% names(layer$data)
  compared <- max(unlist(lapply(filter_plot$layers, function(layer) {
    if (has(layer, "mean")) layer$data$period
  })))
  observed <- data.frame(period = gws$period, obs = gws$gws, signif = gws$signif)
  filter_plot$layers <- lapply(filter_plot$layers, function(layer) {
    if (!has(layer, "obs")) return(layer)
    copy <- ggplot2::ggproto(NULL, layer)
    copy$data <- observed
    copy
  })
  values <- c(gws$gws, gws$signif, unlist(lapply(filter_plot$layers, function(layer) {
    data <- layer$data
    if (!is.data.frame(data)) return(NULL)
    unlist(data[intersect(names(data), c("lo", "hi", "mean", "obs", "signif"))])
  })))
  top <- max(pretty(c(0, max(values, na.rm = TRUE))))
  geometry <- attr(power_plot, "weathergenr_geometry")
  suppressMessages({
    power_plot[[2]] <- power_plot[[2]] +
      coord_flip(xlim = periods, ylim = c(0, top), expand = FALSE)
    filter_plot <- filter_plot +
      coord_cartesian(xlim = periods, ylim = c(0, top), expand = FALSE)
    if (compared < periods[2]) {
      filter_plot <- filter_plot +
        annotate("rect", xmin = compared, xmax = periods[2], ymin = -Inf, ymax = Inf,
                 fill = "grey50", alpha = 0.08) +
        annotate("text", x = (compared + periods[2]) / 2, y = top * 0.95,
                 label = "Not compared", colour = "grey40", size = 2.1, vjust = 1)
    }
  })
  attr(power_plot, "weathergenr_geometry") <- geometry
  axes <- list(period = periods, power = c(0, top))
  attr(power_plot, "weathergenr_wavelet_axes") <- axes
  attr(filter_plot, "weathergenr_wavelet_axes") <- axes
  list(power = power_plot, filter = filter_plot)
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
#'   \code{\link{export_weather_plot}}. Default NULL preserves existing styling.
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

  p <- ggplot(df_obs, aes(x = period)) +
    theme_weathergenr() +
    geom_line(aes(y = obs), color = .plot_color(plot_style, "observed", "blue"), linewidth = .PLOT_GEOM$line$observed$linewidth) +
    geom_line(aes(y = signif), color = .plot_color(plot_style, "reference", "red"), linetype = "dashed",
              linewidth = .PLOT_GEOM$line$reference$linewidth) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Period (years)", y = expression(paste("Power (", mm^2, ")")))

  if (!is.null(sim_power)) {
    sim_mu <- rowMeans(sim_power, na.rm = TRUE)
    p <- p + geom_line(
      data = tibble(period = period, sim_mu = sim_mu),
      aes(x = period, y = sim_mu),
      color = .plot_color(plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$reference$linewidth
    )
  }

  .style_plot(p, plot_style)
}
