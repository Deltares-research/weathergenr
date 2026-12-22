#' Restyle a diagnostic figure
#'
#' Redraws a returned package figure with other colors, theme settings or panel
#' sizes, without generating weather or computing statistics again. The diagnostics
#' already have the package's design; use this function to adapt them to a report.
#'
#' @param plot A returned weather diagnostic ggplot or patchwork.
#' @param id Stable returned plot ID (not a filename).
#' @param plot_style Partial theme and semantic colors, as documented in
#'   \code{\link{export_weather_plot}}. NULL keeps the style the figure was made with.
#' @param panel_layout Optional named arguments for \code{\link{arrange_weather_panels}},
#'   excluding `plots`, to give the panels a fixed physical size. NULL keeps the
#'   standard page. It has no effect on figures with one panel, on `annual_precip`,
#'   on `obs_power_spectra`, `warm_annual_components` and the perturbation comparisons.
#' @return A styled ggplot or patchwork with automatic export geometry.
#' @details
#' Diagnostics are drawn again from their data, so changes made to the returned
#' object with `+` are not kept. Add them after this function instead.
#'
#' All diagnostics share one set of type sizes, line widths and point styles.
#' Pages are 180 mm wide or less. A page grows with its number of panels, so that
#' panels and text keep the same proportion. `observed` colors observed
#' series and agreement lines (blue by default), `simulated` colors realizations,
#' ranges and points (gray), and `reference` colors significance thresholds (red)
#' and the limit of reliable periods in `obs_power_spectra`.
#' Unit labels use Unicode; for vector export choose a Unicode-capable device
#' such as \code{grDevices::cairo_pdf}.
#' @examples
#' x <- 1:40
#' series <- 5 + sin(x / 2)
#' w <- analyze_wavelet_spectrum(series, mode = "complete", seed = 1)
#' p <- plot_wavelet_power(series, period = w$period, power = w$power, gws = w$gws,
#'   gws_signif = w$gws_signif, coi = w$coi, signif_mask = w$sigm)
#' styled <- style_weather_plot(p, "obs_power_spectra",
#'   plot_style = list(colors = c(observed = "darkgreen")))
#' @export
style_weather_plot <- function(plot, id, plot_style = NULL, panel_layout = NULL) {
  if (!inherits(plot, "ggplot") || !is.character(id) || length(id) != 1L ||
      is.na(id) || (!id %in% .DIAGNOSTIC_IDS && !grepl("^annual_pattern_.+$", id))) {
    stop("Supply a returned weather diagnostic and its stable plot ID.",
         call. = FALSE)
  }
  .validate_plot_style(plot_style)
  if (length(panel_layout) > 0L && (!is.list(panel_layout) ||
      is.null(names(panel_layout)) || anyDuplicated(names(panel_layout)) ||
      any(!names(panel_layout) %in% setdiff(names(formals(arrange_weather_panels)),
                                           "plots")))) {
    stop("panel_layout must contain named arrange_weather_panels arguments.",
         call. = FALSE)
  }
  if (startsWith(id, "perturbation_")) {
    if (is.null(plot_style)) {
      plot_style <- list(theme = attr(plot, "weathergenr_style_theme"))
    }
    return(.style_perturbation_comparison(plot, plot_style))
  }
  build <- attr(plot, "weathergenr_build")
  if (is.null(build)) {
    stop("This plot is not a diagnostic returned by this version of weathergenr.",
         call. = FALSE)
  }
  if (is.null(plot_style)) plot_style <- build$plot_style
  .build_figure(build$builder, build$args, plot_style, panel_layout)
}

# Plot IDs style_weather_plot() accepts, besides any `annual_pattern_<variable>`.
.DIAGNOSTIC_IDS <- c("obs_power_spectra", "warm_annual_precip", "warm_annual_stats",
  "warm_annual_wavelet", "warm_annual_components", "daily_mean", "daily_sd", "spell_length",
  "wetdry_days_count", "crossgrid", "intergrid", "precip_cond_cor",
  "monthly_cycle", "annual_precip", "perturbation_seasonal_cycle",
  "perturbation_annual_series", "perturbation_return_levels")

# Tick positions for an axis in years (calendar, serial or period). Labels sit
# on multiples of the smallest step in 1, 2, 5, 10, 20, 25, 50, ... that gives
# at most eight of them; minor ticks mark every year over a span of 40 years or
# less, and half-steps beyond, so a long record does not carry a tick per year.
.year_axis_breaks <- function(limits, max_labels = 8L) {
  limits <- range(limits, finite = TRUE)
  span <- diff(limits)
  ladder <- c(1, 2, 5) * rep(10^(0:4), each = 3L)
  ladder <- sort(unique(c(ladder, 25 * 10^(0:3))))
  step <- ladder[which(span / ladder <= max_labels)[1L]]
  major <- seq(ceiling(limits[1] / step) * step, floor(limits[2] / step) * step, by = step)
  minor_step <- if (span <= 40) 1 else step / 2
  minor <- seq(ceiling(limits[1] / minor_step) * minor_step, floor(limits[2]), by = minor_step)
  list(major = major, minor = setdiff(minor, major))
}
