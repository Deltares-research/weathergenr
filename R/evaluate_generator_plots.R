#' Create all diagnostic plots
#'
#' @description
#' Runs the full set of diagnostic plotting routines and returns a named list of ggplot
#' objects. Optionally saves plots to disk (delegated to the individual plot exporters).
#'
#' @details
#' This helper expects the precomputed plot data returned by the evaluation pipeline.
#' It does not validate plot input structure beyond basic use in downstream plotting.
#'
#' @param plot_data List of precomputed diagnostic datasets produced by the evaluation pipeline.
#' @param plot_config List of plotting configuration options (theme, alpha, colors, subtitle).
#' @param variables Character vector of variable names to loop over for monthly pattern plots.
#' @param show_title Logical; if \code{TRUE}, titles/subtitles are added to the
#'   returned plots where supported. Figures saved in the compact profile have no
#'   title block.
#' @param save_plots Logical; if \code{TRUE}, plots are written to \code{out_dir}
#'   in the compact profile; see the Saved diagnostics section of
#'   \code{\link{export_weather_plot}}.
#' @param out_dir Character; output directory for saved plots.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL preserves existing styling.
#' @param output_dir Deprecated. The former name of \code{out_dir}. Supplying it
#'   still works but warns; supplying both is an error.
#'
#' @return Named list of ggplot objects for all diagnostics created.
#'
#' @examples
#' \dontrun{
#'   plot_data <- list()
#'   plot_config <- list(
#'     subtitle = "Example",
#'     alpha = 0.4,
#'     colors = c(Observed = "blue3", Simulated = "gray40")
#'   )
#'   plots <- create_all_diagnostic_plots(
#'     plot_data = plot_data,
#'     plot_config = plot_config,
#'     variables = c("precip", "temp"),
#'     show_title = FALSE,
#'     save_plots = FALSE,
#'     out_dir = NULL
#'   )
#' }
#'
#' @import ggplot2
#' @import dplyr
#' @import tidyr
#' @export
create_all_diagnostic_plots <- function(plot_data, plot_config, variables,
                                        show_title, save_plots, out_dir = NULL,
                                        output_dir = NULL, plot_style = NULL) {

  # See evaluate_weather_generator(): 'output_dir' is the superseded name.
  # Positional callers are unaffected -- out_dir occupies the same position.
  out_dir <- .resolve_renamed_arg(
    new = out_dir, old = output_dir,
    new_name = "out_dir", old_name = "output_dir",
    new_supplied = !missing(out_dir), old_supplied = !missing(output_dir)
  )

  if (!is.null(plot_style)) plot_config$plot_style <- plot_style
  .validate_plot_style(plot_config$plot_style)

  plots <- list()

  plots$daily_mean <- .create_daily_mean_plot(
    daily_stats_season = plot_data$daily_stats_season,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$daily_sd <- .create_daily_sd_plot(
    daily_stats_season = plot_data$daily_stats_season,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$spell_length <- .create_spell_length_plot(
    stats_wetdry = plot_data$stats_wetdry,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$wetdry_days_count <- .create_wetdry_days_plot(
    stats_wetdry = plot_data$stats_wetdry,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$crossgrid <- .create_crossgrid_cor_plot(
    stats_crosscor = plot_data$stats_crosscor,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$intergrid <- .create_intergrid_cor_plot(
    stats_intercor = plot_data$stats_intercor,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$precip_cond_cor <- .create_precip_cond_cor_plot(
    stats_precip_cor_cond = plot_data$stats_precip_cor_cond,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  # Monthly patterns per variable (use var name as label)
  for (v in variables) {
    plot_name <- paste0("annual_pattern_", v)
    plots[[plot_name]] <- .create_monthly_pattern_plot(
      stats_mon_aavg_sim = plot_data$stats_mon_aavg_sim,
      stats_mon_aavg_obs = plot_data$stats_mon_aavg_obs,
      variable = v,
      plot_config = plot_config,
      show_title = show_title,
      save_plots = save_plots,
      out_dir = out_dir
    )
  }

  plots$monthly_cycle <- .create_monthly_cycle_plot(
    daily_stats_season = plot_data$daily_stats_season,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots$annual_precip <- .create_annual_precip_plot(
    stats_annual_aavg_sim = plot_data$stats_annual_aavg_sim,
    stats_annual_aavg_obs = plot_data$stats_annual_aavg_obs,
    plot_config = plot_config,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  plots
}


#' Create daily mean diagnostic plot
#'
#' Faceted observed-vs-simulated comparison of daily mean values by variable, using
#' summary ranges and medians across grid cells/months. Optionally saves the plot.
#'
#' @param daily_stats_season Data frame of seasonal daily statistics including columns
#'   \code{stat}, \code{Observed}, \code{Simulated}, and \code{variable}.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_daily_mean_plot <- function(daily_stats_season, plot_config,
                                   show_title, save_plots, out_dir) {

  data_mean <- daily_stats_season %>%
    dplyr::filter(stat == "mean")

  dummy_points <- generate_symmetric_dummy_points(
    df = data_mean,
    facet_var = "variable",
    x_col = "Observed",
    y_col = "Simulated"
  )

  p <- ggplot(data_mean, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    labs(x = "Observed", y = "Simulated") +
    facet_wrap(~ variable, scales = "free", ncol = 2, nrow = 2)

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "daily_mean.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Daily means for all grid cells and months",
    subtitle = plot_config$subtitle,
    out_dir = out_dir
  )
}


#' Create daily standard deviation diagnostic plot
#'
#' Faceted observed-vs-simulated comparison of daily standard deviations by variable,
#' using summary ranges and medians across grid cells/months. Optionally saves the plot.
#'
#' @param daily_stats_season Data frame of seasonal daily statistics including columns
#'   \code{stat}, \code{Observed}, \code{Simulated}, and \code{variable}.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_daily_sd_plot <- function(daily_stats_season, plot_config,
                                 show_title, save_plots, out_dir) {

  data_sd <- daily_stats_season %>%
    dplyr::filter(stat == "sd")

  dummy_points <- generate_symmetric_dummy_points(
    df = data_sd,
    facet_var = "variable",
    x_col = "Observed",
    y_col = "Simulated"
  )

  p <- ggplot(data_sd, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    labs(x = "Observed", y = "Simulated") +
    facet_wrap(~ variable, scales = "free", ncol = 2, nrow = 2)

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "daily_sd.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Daily standard deviations for all grid cells and months",
    subtitle = plot_config$subtitle,
    out_dir = out_dir
  )
}


#' Create wet/dry spell length diagnostic plot
#'
#' Observed-vs-simulated comparison of average wet and dry spell lengths, faceted by
#' spell type/statistic. Uses dummy points to enforce symmetric axes per facet.
#'
#' @param stats_wetdry Data frame of wet/dry diagnostics including spell statistics.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
#' @import tidyr
.create_spell_length_plot <- function(stats_wetdry, plot_config,
                                     show_title, save_plots, out_dir) {

  data_spells <- stats_wetdry %>%
    dplyr::filter(type == "spells")

  dummy_points <- data_spells %>%
    dplyr::group_by(stat) %>%
    dplyr::summarize(
      minval = min(Simulated, Observed, na.rm = TRUE),
      maxval = max(Simulated, Observed, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_longer(
      cols = c(minval, maxval),
      names_to = "type",
      values_to = "value"
    ) %>%
    dplyr::select(stat, Observed = value, Simulated = value)

  p <- ggplot(data_spells, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    # A month in which no complete spell starts has no mean length to draw.
    stat_summary(
      geom = "linerange",
      na.rm = TRUE,
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", na.rm = TRUE, alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    facet_wrap(~ stat, ncol = 2, nrow = 1, scales = "free") +
    labs(x = "Observed", y = "Simulated")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "spell_length.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Average dry and wet spell length per month, across all grid cells",
    subtitle = plot_config$subtitle,
    out_dir = out_dir
  )
}


#' Create wet-day count diagnostic plot
#'
#' Observed-vs-simulated comparison of average monthly wet-day counts in a single
#' panel. Dry-day counts are the month length minus the wet-day counts, so a second
#' panel would mirror the first. Uses dummy points to enforce symmetric axes.
#'
#' @param stats_wetdry Data frame of wet/dry diagnostics including day-count statistics.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
#' @import tidyr
.create_wetdry_days_plot <- function(stats_wetdry, plot_config,
                                    show_title, save_plots, out_dir) {

  data_days <- stats_wetdry %>%
    dplyr::filter(type == "days", stat == "Wet")

  dummy_points <- data_days %>%
    dplyr::group_by(stat) %>%
    dplyr::summarize(
      minval = min(Simulated, Observed, na.rm = TRUE),
      maxval = max(Simulated, Observed, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_longer(
      cols = c(minval, maxval),
      names_to = "type",
      values_to = "value"
    ) %>%
    dplyr::select(stat, Observed = value, Simulated = value)

  p <- ggplot(data_days, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    # One facet level: the strip names the statistic, and style_weather_plot()
    # reads the panel title from the facet.
    facet_wrap(~ stat, scales = "free") +
    labs(x = "Observed", y = "Simulated")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "wetdry_days_count.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Average number of wet days per month across all grid cells",
    subtitle = plot_config$subtitle,
    out_dir = out_dir
  )
}


#' Create cross-grid correlation diagnostic plot
#'
#' Observed-vs-simulated comparison of cross-grid correlations, faceted by the first
#' variable in each correlation pair. Uses dummy points to enforce symmetric axes.
#'
#' @param stats_crosscor Data frame of cross-grid correlation summaries with columns
#'   \code{Observed}, \code{Simulated}, and \code{variable1}.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
.create_crossgrid_cor_plot <- function(stats_crosscor, plot_config,
                                      show_title, save_plots, out_dir) {

  dummy_points <- generate_symmetric_dummy_points(
    df = stats_crosscor,
    facet_var = "variable1",
    x_col = "Observed",
    y_col = "Simulated"
  )

  p <- ggplot(stats_crosscor, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    facet_wrap(~ variable1, ncol = 2, nrow = 2, scales = "free") +
    labs(x = "Observed", y = "Simulated")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "crossgrid_correlations.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Cross-grid correlations",
    subtitle = paste0(plot_config$subtitle, "\nCorrelations calculated over daily series"),
    out_dir = out_dir
  )
}


#' Create inter-variable correlation diagnostic plot
#'
#' Observed-vs-simulated comparison of inter-variable correlations, faceted by variable.
#' Uses dummy points to enforce symmetric axes per facet.
#'
#' @param stats_intercor Data frame of inter-variable correlation summaries with columns
#'   \code{Observed}, \code{Simulated}, and \code{variable}.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
.create_intergrid_cor_plot <- function(stats_intercor, plot_config,
                                      show_title, save_plots, out_dir) {

  dummy_points <- generate_symmetric_dummy_points(
    df = stats_intercor,
    facet_var = "variable",
    x_col = "Observed",
    y_col = "Simulated"
  )

  p <- ggplot(stats_intercor, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    facet_wrap(~ variable, ncol = 3, nrow = 2, scales = "free") +
    labs(x = "Observed", y = "Simulated")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "intergrid_correlations.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Inter-variable correlations",
    subtitle = paste0(plot_config$subtitle, "\nCorrelations calculated over daily series"),
    out_dir = out_dir
  )
}


#' Create conditional precipitation correlation diagnostic plot
#'
#' Observed-vs-simulated within-grid correlations between precipitation and other variables,
#' stratified by precipitation regime (e.g., all/wet/dry). One panel per regime (rows) and
#' variable pair (columns), each with equal x and y ranges so the reference line is the
#' 1:1 diagonal.
#'
#' @param stats_precip_cor_cond Data frame of conditional correlation summaries with columns
#'   \code{variable1}, \code{variable2}, \code{id1}, \code{id2}, \code{regime},
#'   \code{Observed}, and \code{Simulated}.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_precip_cond_cor_plot <- function(stats_precip_cor_cond, plot_config,
                                        show_title, save_plots, out_dir) {

  dat <- stats_precip_cor_cond %>%
    dplyr::mutate(variable = paste0(variable1, ":", variable2)) %>%
    dplyr::filter(id1 == id2)

  # A regime with too few days reports no correlation (for example wet days in
  # an arid climate). It has nothing to draw and no finite limits, so its
  # panel is left out.
  drawable <- is.finite(dat$Observed) & is.finite(dat$Simulated)
  if (any(drawable)) dat <- dat[drawable, , drop = FALSE]

  # Equal x and y ranges per panel, not per row and column as facet_grid would
  # share them, so the 1:1 line is each panel's diagonal.
  dummy_points <- generate_symmetric_dummy_points(
    df = dat,
    facet_var = c("regime", "variable"),
    x_col = "Observed",
    y_col = "Simulated"
  )

  p <- ggplot(dat, aes(x = Observed, y = Simulated)) +
    theme_weathergenr() +
    geom_abline(color = .plot_color(plot_config$plot_style, "reference", "blue"), linewidth = .PLOT_GEOM$line$reference$linewidth) +
    geom_point(data = dummy_points, color = "blue", alpha = 0) +
    stat_summary(
      geom = "linerange",
      fun.max = max,
      fun.min = min,
      alpha = plot_config$alpha,
      color = .plot_color(plot_config$plot_style, "simulated", "black"),
      linewidth = .PLOT_GEOM$line$range$linewidth
    ) +
    stat_summary(fun = "median", geom = "point", alpha = plot_config$alpha,
                 size = .PLOT_GEOM$point$summary$size,
                 color = .plot_color(plot_config$plot_style, "simulated", "black")) +
    facet_wrap(c("regime", "variable"), scales = "free",
               ncol = dplyr::n_distinct(dat$variable)) +
    labs(x = "Observed", y = "Simulated")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "precip_conditional_correlations.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Conditional precip-variable correlations (within-grid)",
    subtitle = "Rows: all/wet/dry. Wet uses log1p(precip) if enabled.",
    out_dir = out_dir
  )
}


#' Create monthly pattern plot for a single variable
#'
#' Compares observed and simulated monthly distributions (boxplots) for a given variable,
#' faceted by statistic. Simulated distributions are shown across realizations.
#'
#' @param stats_mon_aavg_sim Data frame of simulated monthly aggregated statistics.
#' @param stats_mon_aavg_obs Data frame of observed monthly aggregated statistics.
#' @param variable Character; variable name to plot (must exist in the inputs).
#' @param plot_config List of plotting configuration options (theme, alpha, colors, subtitle, etc.).
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_monthly_pattern_plot <- function(stats_mon_aavg_sim, stats_mon_aavg_obs,
                                        variable, plot_config,
                                        show_title, save_plots, out_dir) {

  dat_sim <- stats_mon_aavg_sim %>%
    dplyr::filter(variable == !!variable) %>%
    dplyr::mutate(
      rlz = as.integer(rlz),
      type = "Simulated"
    ) %>%
    dplyr::rename(value = Simulated)

  dat_obs <- stats_mon_aavg_obs %>%
    dplyr::mutate(rlz = 0L, .before = year) %>%
    dplyr::filter(variable == !!variable, !is.nan(Observed)) %>%
    dplyr::mutate(type = "Observed") %>%
    dplyr::rename(value = Observed)

  dat <- dplyr::bind_rows(dat_sim, dat_obs)

  colors <- plot_config$colors
  if (length(plot_config$plot_style$colors)) {
    if (is.null(names(colors))) names(colors) <- c("Observed", "Simulated")
    colors <- c(Observed = .plot_color(plot_config$plot_style, "observed", colors[["Observed"]]),
                Simulated = .plot_color(plot_config$plot_style, "simulated", colors[["Simulated"]]))
  }

  p <- ggplot(dat, aes(
    x = as.factor(mon),
    y = value,
    fill = type,
    color = type
  )) +
    theme_weathergenr() +
    geom_boxplot(alpha = .PLOT_GEOM$area$box$alpha) +
    facet_wrap(~ stat, scales = "free", ncol = 2, nrow = 2) +
    scale_fill_manual("", values = colors) +
    scale_color_manual("", values = colors) +
    stat_summary(
      fun = "mean",
      size = .PLOT_GEOM$point$member$size,
      geom = "point",
      position = position_dodge(0.8),
      shape = 18
    ) +
    labs(x = "", y = "") +
    # This is the only exported figure with a visible legend, so its styling
    # stays local rather than becoming a package-wide rule inferred from one
    # case. rel(1) reproduces the previous flat 12 pt at base_size 12 while now
    # tracking base_size.
    theme(
      legend.position = "inside",
      legend.position.inside = c(1, 0),
      legend.justification.inside = c(1, 0),
      legend.background = element_rect(fill = "white", color = NA),
      legend.text = element_text(size = rel(1))
    ) +
    scale_x_discrete(labels = substr(month.name, 1, 1))

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = paste0("annual_pattern_", variable, ".png"),
    show_title = show_title,
    save_plots = save_plots,
    title = paste0("Monthly patterns for ", variable),
    subtitle = paste0(plot_config$subtitle, "\nResults averaged across all grid cells"),
    out_dir = out_dir
  )
}


#' Create monthly cycle diagnostic plot
#'
#' Plots annual cycles by month for each variable: simulated cycles are shown for all
#' realizations, while the observed cycle is shown as a single reference line.
#'
#' @param daily_stats_season Data frame of daily seasonal statistics including mean values.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title/subtitle.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object (returned invisibly by \code{.export_figure()}).
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_monthly_cycle_plot <- function(daily_stats_season, plot_config,
                                      show_title, save_plots, out_dir) {

  sim_avg <- daily_stats_season %>%
    dplyr::group_by(rlz, mon, variable) %>%
    dplyr::filter(stat == "mean") %>%
    dplyr::summarize(value = mean(Simulated, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(type = "Simulated")

  obs_avg <- daily_stats_season %>%
    dplyr::group_by(mon, variable) %>%
    dplyr::filter(stat == "mean") %>%
    dplyr::summarize(value = mean(Observed, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(type = "Observed")

  # Drop (rlz, variable) and (variable) groups with <2 points; geom_line warns
  # otherwise ("Each group consists of only one observation").
  sim_line <- sim_avg %>%
    dplyr::group_by(rlz, variable) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    dplyr::ungroup()

  obs_line <- obs_avg %>%
    dplyr::group_by(variable) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    dplyr::ungroup()

  p <- ggplot(sim_avg, aes(x = as.factor(mon), y = value)) +
    theme_weathergenr() +
    facet_wrap(~ variable, scales = "free", ncol = 2, nrow = 2)

  if (nrow(sim_line) > 0) {
    p <- p + geom_line(
      data = sim_line,
      aes(group = rlz, color = rlz),
      linewidth = .PLOT_GEOM$line$trace_hued$linewidth,
      alpha = .PLOT_GEOM$line$trace_hued$alpha
    )
  }

  if (nrow(obs_line) > 0) {
    p <- p + geom_line(
      data = obs_line,
      color = .plot_color(plot_config$plot_style, "observed", "black"),
      group = 1,
      linewidth = .PLOT_GEOM$line$observed$linewidth
    )
  }

  if (!is.null(plot_config$plot_style$ensemble_palette)) {
    palette <- plot_config$plot_style$ensemble_palette
    if (is.numeric(sim_avg$rlz)) {
      p <- p + scale_color_gradientn(colors = palette)
    } else {
      p <- p + scale_color_manual(values = grDevices::colorRampPalette(
        palette)(length(unique(sim_avg$rlz))))
    }
  }

  p <- p +
    scale_x_discrete(labels = substr(month.name, 1, 1)) +
    labs(x = "", y = "") +
    guides(color = "none")

  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "monthly_cycle.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Annual cycles of variables",
    subtitle = paste0(plot_config$subtitle, "\nResults averaged over all grid cells and across each month"),
    out_dir = out_dir
  )
}


#' Create annual mean precipitation diagnostic plot
#'
#' Draws the annual mean precipitation of each series in its own panel on
#' shared axes: the observed series first, then one panel per realization.
#' Every panel carries the observed mean as a horizontal line and the observed
#' range as a band, so each realization is read against the observed record
#' rather than year by year against it: each series counts its years from 1,
#' and a simulated year has no observed counterpart.
#'
#' @param stats_annual_aavg_sim Data frame of simulated annual aggregated statistics.
#' @param stats_annual_aavg_obs Data frame of observed annual aggregated statistics.
#' @param plot_config List of plotting configuration options (subtitle, alpha,
#'   colors, dpi, device). The theme is not among them: every builder calls
#'   \code{\link{theme_weathergenr}} directly.
#' @param show_title Logical; if \code{TRUE}, adds title to the plot.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#' @param out_dir Character; output directory for saved plots.
#'
#' @return ggplot object returned invisibly.
#'
#' @keywords internal
#' @import ggplot2
#' @import dplyr
.create_annual_precip_plot <- function(stats_annual_aavg_sim, stats_annual_aavg_obs,
                                      plot_config, show_title, save_plots, out_dir) {

  sim_precip <- stats_annual_aavg_sim %>%
    dplyr::filter(stat == "mean", variable == "precip")

  obs_precip <- stats_annual_aavg_obs %>%
    dplyr::filter(stat == "mean", variable == "precip")

  # One panel per series: the observed record first, then the realizations in
  # their own order. Each layer keeps its own data, with Observed or Simulated
  # in it, because style_weather_plot() assigns a layer's role from its columns.
  rlz_levels <- sort(unique(sim_precip$rlz))
  series_levels <- c("Observed", paste("Realization", rlz_levels))
  sim_precip$series <- factor(paste("Realization", sim_precip$rlz),
                              levels = series_levels)
  obs_precip$series <- factor(rep("Observed", nrow(obs_precip)),
                              levels = series_levels)

  observed_col <- .plot_color(plot_config$plot_style, "observed", "blue")
  simulated_col <- .plot_color(plot_config$plot_style, "simulated", "black")

  p <- ggplot() + theme_weathergenr()

  # The observed range and mean have no series column, so they repeat in every
  # panel. No band is drawn across realizations: serial years of different
  # series do not correspond.
  if (nrow(obs_precip) > 0) {
    observed_ref <- data.frame(
      ymin = min(obs_precip$Observed, na.rm = TRUE),
      ymax = max(obs_precip$Observed, na.rm = TRUE),
      yintercept = mean(obs_precip$Observed, na.rm = TRUE)
    )
    p <- p +
      geom_rect(
        data = observed_ref,
        aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
        inherit.aes = FALSE,
        fill = observed_col,
        # Half the ribbon alpha: the band fills most of every panel and sits
        # behind the series, so at full ribbon alpha it outweighs them.
        alpha = .PLOT_GEOM$area$ribbon$alpha / 2
      ) +
      geom_hline(
        yintercept = observed_ref$yintercept,
        color = observed_col,
        linewidth = .PLOT_GEOM$line$trace_hued$linewidth
      )
  }

  p <- .add_line_if_possible(
    p = p,
    data = sim_precip,
    mapping = aes(x = year, y = Simulated, group = rlz),
    linewidth = .PLOT_GEOM$line$trace_hued$linewidth,
    alpha = .PLOT_GEOM$line$trace_hued$alpha,
    color = simulated_col,
    group_col = "rlz"
  )
  if (nrow(sim_precip) > 0) {
    p <- p + geom_point(
      data = sim_precip,
      aes(x = year, y = Simulated),
      color = simulated_col,
      size = .PLOT_GEOM$point$summary$size / 2,
      alpha = .PLOT_GEOM$line$trace_hued$alpha
    )
  }

  if (nrow(obs_precip) >= 2) {
    p <- p + geom_line(
      data = obs_precip,
      aes(x = year, y = Observed, group = 1),
      color = observed_col,
      linewidth = .PLOT_GEOM$line$trace_hued$linewidth
    )
  }
  if (nrow(obs_precip) > 0) {
    p <- p + geom_point(
      data = obs_precip,
      aes(x = year, y = Observed),
      color = observed_col,
      size = .PLOT_GEOM$point$summary$size / 2
    )
  }

  # Wider than tall: about two columns for every row.
  n_panels <- length(series_levels)
  p <- p +
    facet_wrap(~series, ncol = ceiling(sqrt(2 * n_panels)), drop = FALSE) +
    labs(x = "Serial year", y = "mm/day") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )

  # The title block is attached by .export_figure(), not here: it is what tells
  # the exporter to allow height for it.
  .export_figure(
    plot_config = plot_config,
    p = p,
    filename = "annual_precip.png",
    show_title = show_title,
    save_plots = save_plots,
    title = "Annual mean precipitation (mm/day)",
    out_dir = out_dir,
    family = "small"
  )
}



#' Generate Dummy Points to Enforce Symmetric Facet Axes
#'
#' @description
#' Creates invisible points with x = y at the min/max range per facet to force ggplot
#' to use symmetric x/y limits within each facet when scales are free.
#'
#' @details
#' The output includes two points per facet (min and max). These points can be added
#' with \code{geom_blank()} to enforce consistent axis limits without affecting
#' the visible data.
#'
#' @param df Data frame containing the plotted data.
#' @param facet_var Character; name of the facet column in \code{df}.
#' @param x_col Character; name of the x column in \code{df}.
#' @param y_col Character; name of the y column in \code{df}.
#'
#' @return Data frame with columns \code{facet_var}, \code{Observed}, \code{Simulated}
#'   (using \code{x_col} and \code{y_col} names) containing min/max dummy points.
#'
#' @examples
#' df <- data.frame(
#'   variable = c("precip", "precip", "temp", "temp"),
#'   Observed = c(1, 5, 10, 12),
#'   Simulated = c(0.5, 6, 9, 13)
#' )
#' generate_symmetric_dummy_points(df, "variable", "Observed", "Simulated")
#'
#' @import dplyr
#' @import rlang
#' @keywords internal
#' @noRd
generate_symmetric_dummy_points <- function(df, facet_var, x_col, y_col) {

  if (!is.data.frame(df)) stop("df must be a data.frame.", call. = FALSE)
  if (!is.character(facet_var) || length(facet_var) < 1L) stop("facet_var must name one or more columns.", call. = FALSE)
  if (!is.character(x_col) || length(x_col) != 1L) stop("x_col must be a single character string.", call. = FALSE)
  if (!is.character(y_col) || length(y_col) != 1L) stop("y_col must be a single character string.", call. = FALSE)

  if (!all(facet_var %in% names(df))) stop("facet_var not found in df.", call. = FALSE)
  if (!x_col %in% names(df)) stop("x_col not found in df.", call. = FALSE)
  if (!y_col %in% names(df)) stop("y_col not found in df.", call. = FALSE)

  # compute symmetric limits per facet
  out <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(facet_var))) %>%
    dplyr::summarise(
      .min = min(c(.data[[x_col]], .data[[y_col]]), na.rm = TRUE),
      .max = max(c(.data[[x_col]], .data[[y_col]]), na.rm = TRUE),
      .groups = "drop"
    )

  # two points per facet: (min,min) and (max,max)
  out <- dplyr::bind_rows(
    out %>% dplyr::transmute(dplyr::across(dplyr::all_of(facet_var)), !!x_col := .min, !!y_col := .min),
    out %>% dplyr::transmute(dplyr::across(dplyr::all_of(facet_var)), !!x_col := .max, !!y_col := .max)
  )

  out
}

#' Add geom_line only for groups with >= 2 observations
#' @keywords internal
.add_line_if_possible <- function(p, data, mapping, group_col, ...) {

  if (is.null(data) || nrow(data) < 2) return(p)
  if (!group_col %in% names(data)) return(p)

  # count rows per group and keep groups with >=2 points
  tab <- table(data[[group_col]])
  keep <- names(tab)[tab >= 2]

  if (length(keep) == 0) return(p)

  data2 <- data[data[[group_col]] %in% keep, , drop = FALSE]
  if (nrow(data2) < 2) return(p)

  p + ggplot2::geom_line(data = data2, mapping = mapping, inherit.aes = FALSE, ...)
}


