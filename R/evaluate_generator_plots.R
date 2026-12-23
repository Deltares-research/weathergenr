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
#' @param plot_config List of plotting settings. Recognized entries are
#'   \code{dpi}, \code{device}, \code{plot_style}, \code{plot_caption} (draw
#'   the caption below each saved figure) and \code{wet_rule}, the wet-day
#'   definition as worded in the captions, such as
#'   \code{"precipitation above 1 mm/day"}, and \code{variable_labels}, names for
#'   the variables, named by variable. All are optional.
#' @param variables Character vector of variable names to loop over for monthly pattern plots.
#' @param show_title Logical; if \code{TRUE}, adds a title above each figure.
#' @param save_plots Logical; if \code{TRUE}, writes the figures and their captions
#'   to \code{out_dir}; see the Saved diagnostics section of
#'   \code{\link{export_weather_plot}}.
#' @param out_dir Character; output directory for saved plots.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @param output_dir Deprecated. The former name of \code{out_dir}. Supplying it
#'   still works but warns; supplying both is an error.
#'
#' @return Named list of ggplot objects for all diagnostics created.
#'
#' @examples
#' \dontrun{
#'   plots <- create_all_diagnostic_plots(
#'     plot_data = plot_data,
#'     plot_config = list(dpi = 300),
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
#' @importFrom rlang .data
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

  if (is.null(plot_style)) plot_style <- plot_config$plot_style
  .validate_plot_style(plot_style)
  wet_rule <- plot_config$wet_rule
  labels <- plot_config$variable_labels
  dpi <- if (is.null(plot_config$dpi)) 300 else plot_config$dpi

  draw <- function(filename, builder, ...) {
    .save_figure(.build_figure(builder, list(...), plot_style), filename, out_dir,
                 save_plots = save_plots, show_title = show_title,
                 plot_caption = isTRUE(plot_config$plot_caption),
                 dpi = dpi, device = plot_config$device)
  }

  plots <- list(
    daily_mean = draw("daily_mean.png", ".daily_figure",
                      stats = plot_data$daily_stats_season, stat = "mean", labels = labels),
    daily_sd = draw("daily_sd.png", ".daily_figure",
                    stats = plot_data$daily_stats_season, stat = "sd", labels = labels),
    spell_length = draw("spell_length.png", ".spell_length_figure",
                        stats = plot_data$stats_wetdry, wet_rule = wet_rule),
    wetdry_days_count = draw("wetdry_days_count.png", ".wetdry_days_figure",
                             stats = plot_data$stats_wetdry, wet_rule = wet_rule),
    crossgrid = draw("crossgrid_correlations.png", ".crossgrid_figure",
                     stats = plot_data$stats_crosscor, labels = labels),
    intergrid = draw("intergrid_correlations.png", ".intergrid_figure",
                     stats = plot_data$stats_intercor, labels = labels),
    precip_cond_cor = draw("precip_conditional_correlations.png", ".precip_cond_cor_figure",
                           stats = plot_data$stats_precip_cor_cond, wet_rule = wet_rule,
                           labels = labels)
  )

  for (v in variables) {
    name <- paste0("annual_pattern_", v)
    plots[[name]] <- draw(paste0(name, ".png"), ".annual_pattern_figure",
                          sim = plot_data$stats_mon_aavg_sim,
                          obs = plot_data$stats_mon_aavg_obs, variable = v, labels = labels)
  }

  plots$monthly_cycle <- draw("monthly_cycle.png", ".monthly_cycle_figure",
                              stats = plot_data$daily_stats_season, labels = labels)
  plots$annual_precip <- draw("annual_precip.png", ".annual_precip_figure",
                              sim = plot_data$stats_annual_aavg_sim,
                              obs = plot_data$stats_annual_aavg_obs)
  plots
}


# The functions below are builders for .build_figure(), which describes what they
# return. Each takes tables from .build_plot_data() and the plot style.

# Means or standard deviations of the daily values of each grid cell and month.
.daily_figure <- function(stats, stat, labels = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  s <- s[s$stat == stat, ]
  # A table without grid cells or months has one point per row of a realization.
  key <- .point_key(s, c("id", "mon"))
  d <- data.frame(panel = as.character(s$variable), key = key, s[c("Observed", "Simulated")])
  variables <- .order_variables(d$panel)
  titles <- vapply(variables, function(v) .with_unit(.variable_name(v, "short", labels), v),
                   character(1))
  panels <- .scatter_panels(d, stats::setNames(titles, variables), plot_style)
  if (is.null(panels)) return(list(empty = "No daily statistics to compare"))
  what <- if (stat == "mean") "means" else "standard deviations"
  list(
    panels = panels, type = "scatter", columns = .scatter_columns(length(panels)),
    title = paste("Daily", what, "by grid cell and month"),
    caption = paste0("Observed and simulated ", what, " of daily values. Each point is one grid ",
                     "cell in one calendar month. ", .caption_points(length(unique(s$rlz))))
  )
}

# Identify what one point is from the columns that are there.
.point_key <- function(data, columns) {
  columns <- intersect(columns, names(data))
  if (length(columns) == 0L) {
    return(stats::ave(seq_len(nrow(data)), data$rlz, FUN = seq_along))
  }
  do.call(paste, unname(as.list(data[columns])))
}

# How the captions state the wet-day definition.
.wet_rule_text <- function(wet_rule) {
  if (is.null(wet_rule)) "precipitation above the wet-day threshold" else wet_rule
}

# Mean spell lengths by month, and the longest spell of each year by rank.
.spell_length_figure <- function(stats, wet_rule = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  means <- s[s$type == "spells", ]
  longest <- s[s$type == "longest", ]
  d <- data.frame(panel = paste("mean", means$stat), key = .point_key(means, c("id", "mon")),
                  means[c("Observed", "Simulated")])
  if (nrow(longest) > 0L) {
    # Yearly extremes of neighbouring cells say nearly the same, so average them.
    longest <- stats::aggregate(longest[c("Observed", "Simulated")],
                                longest[c("stat", "rank", "rlz")], mean)
    d <- rbind(d, data.frame(panel = paste("longest", longest$stat),
                             key = as.character(longest$rank), longest[c("Observed", "Simulated")]))
  }
  titles <- c("mean Dry" = "Mean dry spell (days)", "mean Wet" = "Mean wet spell (days)",
              "longest Dry" = "Longest dry spell (days)", "longest Wet" = "Longest wet spell (days)")
  panels <- .scatter_panels(d, titles, plot_style, log = TRUE)
  if (is.null(panels)) return(list(empty = "No complete wet or dry spells to compare"))
  list(
    panels = panels, type = "scatter", columns = min(2L, length(panels)),
    title = "Dry and wet spell lengths",
    caption = paste0(
      "Observed and simulated lengths of dry and wet spells, on logarithmic axes. ",
      if (nrow(longest) > 0L) "For the mean length, each" else "Each",
      " point is one grid cell and the calendar month in which the spells start. ",
      if (nrow(longest) > 0L) paste0(
        "For the longest spell of each year, the years are ranked by length and each point is one ",
        "rank, averaged over all grid cells. "),
      "Wet days have ", .wet_rule_text(wet_rule), ". ", .caption_points(length(unique(s$rlz))))
  )
}

# Number of dry, wet and very wet days per month.
.wetdry_days_figure <- function(stats, wet_rule = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  s <- s[s$type == "days", ]
  d <- data.frame(panel = as.character(s$stat), key = .point_key(s, c("id", "mon")),
                  s[c("Observed", "Simulated")])
  titles <- c(Dry = "Dry days per month", Wet = "Wet days per month",
              "Very wet" = "Very wet days per month")
  panels <- .scatter_panels(d, titles, plot_style)
  if (is.null(panels)) return(list(empty = "No wet or dry days to compare"))
  list(
    panels = panels, type = "scatter", columns = length(panels),
    title = "Dry, wet and very wet days per month",
    caption = paste0(
      "Observed and simulated number of dry, wet and very wet days per month. Each point is one ",
      "grid cell in one calendar month. Wet days have ", .wet_rule_text(wet_rule),
      "; very wet days exceed the ", round(100 * .VERY_WET_QUANTILE), "th percentile of ",
      "the observed wet days of the grid cell. ", .caption_points(length(unique(s$rlz))))
  )
}

# Correlation of one variable between two grid cells.
.crossgrid_figure <- function(stats, labels = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  d <- data.frame(panel = as.character(s$variable1), key = paste(s$id1, s$id2),
                  s[c("Observed", "Simulated")])
  variables <- .order_variables(d$panel)
  titles <- vapply(variables, .variable_name, character(1), form = "short", labels = labels)
  panels <- .scatter_panels(d, stats::setNames(titles, variables), plot_style,
                            same_span = TRUE, upper = 1)
  if (is.null(panels)) return(list(empty = "No pairs of grid cells to compare"))
  list(
    panels = panels, type = "scatter", columns = .scatter_columns(length(panels)),
    title = "Correlations between grid cells",
    caption = paste0(
      "Observed and simulated correlations between grid cells. Each point is one pair of grid ",
      "cells. The correlations are those of daily anomalies, the departures from the monthly mean. ",
      .caption_points(length(unique(s$rlz))), " ", .CAPTION_SPAN)
  )
}

# Correlation of two variables in one grid cell.
.intergrid_figure <- function(stats, labels = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  d <- data.frame(panel = .pair_key(s$variable1, s$variable2), key = as.character(s$id1),
                  s[c("Observed", "Simulated")])
  panels <- .scatter_panels(d, .pair_titles(c(s$variable1, s$variable2), labels), plot_style,
                            same_span = TRUE, upper = 1)
  if (is.null(panels)) return(list(empty = "No pairs of variables to compare"))
  list(
    panels = panels, type = "scatter", columns = .scatter_columns(length(panels)),
    title = "Correlations between variables",
    caption = paste0(
      "Observed and simulated correlations between variables. Each point is one grid cell. The ",
      "correlations are those of daily anomalies, the departures from the monthly mean. ",
      .caption_points(length(unique(s$rlz))), " ", .CAPTION_SPAN)
  )
}

# One key per pair of variables, whichever comes first in the table.
.pair_key <- function(first, second) {
  order <- .order_variables(c(first, second))
  a <- match(first, order)
  b <- match(second, order)
  paste(order[pmin(a, b)], order[pmax(a, b)], sep = ":")
}

.pair_titles <- function(variables, labels = NULL) {
  variables <- .order_variables(variables)
  if (length(variables) < 2L) return(character(0))
  pairs <- utils::combn(variables, 2L)
  stats::setNames(
    apply(pairs, 2L, function(p) .variable_pair_title(p[[1L]], p[[2L]], labels)),
    apply(pairs, 2L, paste, collapse = ":")
  )
}

# Correlation of precipitation with another variable on dry and on wet days. The
# table also has rows for all days; the intergrid figure shows those.
.precip_cond_cor_figure <- function(stats, wet_rule = NULL, labels = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  s <- s[s$id1 == s$id2 & s$regime %in% c("dry", "wet"), ]
  others <- .order_variables(s$variable2)
  grid <- expand.grid(variable = others, regime = c("dry", "wet"), stringsAsFactors = FALSE)
  titles <- stats::setNames(
    paste(vapply(grid$variable, function(v) .variable_pair_title("precip", v, labels),
                 character(1)), "|", grid$regime),
    paste(grid$regime, grid$variable))
  d <- data.frame(panel = paste(s$regime, s$variable2), key = as.character(s$id1),
                  s[c("Observed", "Simulated")])
  # A regime with too few days has no correlation, and no panel.
  panels <- .scatter_panels(d, titles, plot_style, same_span = TRUE, upper = 1)
  if (is.null(panels)) return(list(empty = "Too few wet or dry days for a correlation"))
  list(
    panels = panels, type = "scatter",
    # One row per regime; a single other variable puts both regimes on one row.
    columns = if (length(others) == 1L) length(panels) else min(length(others), length(panels)),
    title = "Correlations between precipitation and other variables on dry and wet days",
    caption = paste0(
      "Observed and simulated correlations between precipitation and other variables on dry and on ",
      "wet days. Each point is one grid cell. The correlations are those of daily anomalies, the ",
      "departures from the monthly mean of the dry or the wet days. Wet days have ",
      .wet_rule_text(wet_rule), ", and their precipitation is log-transformed. ",
      .caption_points(length(unique(s$rlz))), " ", .CAPTION_SPAN)
  )
}

# Box plots of the monthly statistics of all years.
.annual_pattern_figure <- function(sim, obs, variable, labels = NULL, plot_style = NULL) {
  sources <- c("Observed", "Simulated")
  pick <- function(d, column) {
    d <- as.data.frame(d)
    d <- d[d$variable == variable & is.finite(d[[column]]), ]
    data.frame(source = rep(column, nrow(d)), mon = d$mon, stat = as.character(d$stat),
               value = d[[column]])
  }
  d <- rbind(pick(obs, "Observed"), pick(sim, "Simulated"))
  titles <- c(mean = .with_unit("Mean", variable), sd = .with_unit("Standard deviation", variable),
              skewness = "Skewness")
  titles <- titles[names(titles) %in% d$stat]
  if (length(titles) == 0L) return(list(empty = "No monthly statistics to compare"))
  boxes <- .box_statistics(d)
  style <- .box_style(plot_style, sources)
  panels <- lapply(seq_along(titles), function(i) {
    stat <- names(titles)[[i]]
    .month_box_panel(boxes$box[boxes$box$stat == stat, ], boxes$outlier[boxes$outlier$stat == stat, ],
                     style, titles[[i]], legend = i == 1L)
  })
  years <- function(x) length(unique(as.data.frame(x)$year))
  name <- .lower_first(.variable_name(variable, labels = labels))
  list(
    panels = panels, type = "months", columns = length(panels),
    title = paste0("Monthly statistics of daily values: ", name),
    caption = paste0(
      "Mean, standard deviation and skewness of daily ", name, " by calendar month. Each box ",
      "summarizes one value per year, calculated from the days of all grid cells: ", years(obs), " observed years and ", length(unique(sim$rlz)),
      if (length(unique(sim$rlz)) == 1L) " realization" else " realizations", " of ", years(sim),
      " years. Boxes show the median and the interquartile range, whiskers extend to the last ",
      "value within 1.5 times the interquartile range, and dots are outliers.")
  )
}

# Standard box-plot statistics: whiskers reach the last value within 1.5 box
# heights of the box, and values beyond them are outliers.
.box_statistics <- function(d) {
  parts <- lapply(split(d, d[c("source", "mon", "stat")], drop = TRUE), function(g) {
    q <- stats::quantile(g$value, c(0.25, 0.5, 0.75), names = FALSE)
    reach <- 1.5 * (q[[3L]] - q[[1L]])
    inside <- g$value >= q[[1L]] - reach & g$value <= q[[3L]] + reach
    list(box = data.frame(g[1L, c("source", "mon", "stat")], low = min(g$value[inside]),
                          q25 = q[[1L]], q50 = q[[2L]], q75 = q[[3L]], high = max(g$value[inside])),
         outlier = g[!inside, ])
  })
  list(box = do.call(rbind, lapply(parts, `[[`, "box")),
       outlier = do.call(rbind, lapply(parts, `[[`, "outlier")))
}

# Fill, border and median colors of the observed and simulated boxes.
.box_style <- function(plot_style, sources) {
  style <- data.frame(row.names = sources, fill = c("#9DB1F5", "#D9D9D9"),
                      border = c("#0A2FB8", "#262626"), median = c("#071F7A", "black"))
  for (source in sources) {
    color <- .plot_color(plot_style, tolower(source), NULL)
    if (is.null(color)) next
    style[source, ] <- list(grDevices::colorRampPalette(c("white", color))(5L)[[3L]], color, color)
  }
  style
}

.month_box_panel <- function(box, outlier, style, title, legend) {
  half <- 0.17
  side <- function(source) ifelse(source == "Observed", -0.2, 0.2)
  box$x <- box$mon + side(box$source)
  outlier$x <- outlier$mon + side(outlier$source)
  box$source <- factor(box$source, levels = rownames(style))
  border <- style[as.character(box$source), "border"]
  ggplot(box) +
    geom_point(data = outlier, aes(.data$x, .data$value), size = 0.7, stroke = 0, alpha = 0.35,
               colour = style[outlier$source, "border"]) +
    geom_segment(aes(x = .data$x, xend = .data$x, y = .data$low, yend = .data$q25),
                 colour = border, linewidth = .FIGURE_MARKS$guide) +
    geom_segment(aes(x = .data$x, xend = .data$x, y = .data$q75, yend = .data$high),
                 colour = border, linewidth = .FIGURE_MARKS$guide) +
    geom_rect(aes(xmin = .data$x - half, xmax = .data$x + half, ymin = .data$q25,
                  ymax = .data$q75, fill = .data$source, colour = .data$source),
              linewidth = 0.22) +
    geom_segment(aes(x = .data$x - half, xend = .data$x + half, y = .data$q50, yend = .data$q50),
                 colour = style[as.character(box$source), "median"], linewidth = 0.8) +
    scale_colour_manual(NULL, values = stats::setNames(style$border, rownames(style))) +
    scale_fill_manual(NULL, values = stats::setNames(style$fill, rownames(style))) +
    .scale_x_months(limits = c(0.5, 12.5), expand = c(0, 0)) +
    # Headroom keeps the legend clear of the boxes, whatever the season.
    scale_y_continuous(expand = expansion(mult = c(0.05, if (legend) 0.2 else 0.05))) +
    labs(x = NULL, y = NULL, title = title) +
    .theme_figure() +
    theme(panel.grid.major.x = element_blank()) +
    (if (legend) .theme_inside_legend() + theme(
      legend.direction = "horizontal", legend.key.width = grid::unit(3, "mm"),
      legend.key.height = grid::unit(2.5, "mm"), legend.background = element_blank())
     else theme(legend.position = "none"))
}

# Mean seasonal cycle over all grid cells.
.monthly_cycle_figure <- function(stats, labels = NULL, plot_style = NULL) {
  s <- as.data.frame(stats)
  s <- s[s$stat == "mean" & is.finite(s$Simulated) & is.finite(s$Observed), ]
  if (nrow(s) == 0L) return(list(empty = "No monthly means to compare"))
  s$variable <- as.character(s$variable)
  sim <- stats::aggregate(Simulated ~ rlz + mon + variable, s, mean)
  obs <- stats::aggregate(Observed ~ mon + variable, s, mean)
  band <- stats::aggregate(Simulated ~ mon + variable, sim, range)
  band <- data.frame(band[c("mon", "variable")], lowest = band$Simulated[, 1L],
                     highest = band$Simulated[, 2L])
  n <- length(unique(sim$rlz))
  variables <- .order_variables(s$variable)
  simulated <- .plot_color(plot_style, "simulated", .FIGURE_COLORS$simulated)
  panels <- lapply(seq_along(variables), function(i) {
    v <- variables[[i]]
    p <- ggplot(obs[obs$variable == v, ], aes(x = .data$mon)) +
      geom_ribbon(data = band[band$variable == v, ], alpha = 0.35,
                  aes(ymin = .data$lowest, ymax = .data$highest, fill = "Simulated range")) +
      geom_line(aes(y = .data$Observed, colour = "Observed"), linewidth = .FIGURE_MARKS$observed) +
      scale_colour_manual(NULL, values = c(
        Observed = .plot_color(plot_style, "observed", .FIGURE_COLORS$observed),
        Simulated = simulated)) +
      (if (n > 1L) scale_fill_manual(NULL, values = c("Simulated range" = simulated))) +
      guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
      .scale_x_months(expand = expansion(add = 0.4)) +
      labs(x = NULL, y = NULL, title = .with_unit(.variable_name(v, labels = labels), v)) +
      .theme_figure() + theme(panel.grid.major.x = element_blank()) +
      (if (i == 1L) .theme_inside_legend() else theme(legend.position = "none"))
    # One realization has no range, so draw it as a line.
    if (n == 1L) {
      p$layers[[1L]] <- geom_line(data = sim[sim$variable == v, ], linewidth = .FIGURE_MARKS$simulated,
                                  aes(y = .data$Simulated, colour = "Simulated"))
    }
    if (v == "precip") {
      p <- p + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05)))
    }
    p
  })
  list(
    panels = panels, type = "months", columns = min(2L, length(panels)),
    title = "Mean seasonal cycle",
    caption = paste0(
      "Mean seasonal cycle of daily values, averaged over all years and grid cells. Lines show the ",
      "observed record and ",
      if (n > 1L) paste("shaded bands the full range of", n, "realizations.") else "the single realization.")
  )
}

# Annual mean precipitation, one panel per series. Simulated years have no
# observed counterpart, so each series is read against the observed mean and
# range rather than year by year.
.annual_precip_figure <- function(sim, obs, plot_style = NULL) {
  pick <- function(d) {
    d <- as.data.frame(d)
    d[d$variable == "precip" & d$stat == "mean", ]
  }
  sim <- pick(sim)
  obs <- pick(obs)
  if (nrow(sim) == 0L || nrow(obs) == 0L) return(list(empty = "No annual precipitation to compare"))
  # Realization numbers can be text: order them as numbers, so 10 follows 9.
  ids <- unique(as.character(sim$rlz))
  number <- suppressWarnings(as.numeric(ids))
  ids <- if (anyNA(number)) sort(ids) else ids[order(number)]
  panels <- c("Observed", paste("Realization", ids))
  sim$panel <- factor(paste("Realization", sim$rlz), levels = panels)
  obs$panel <- factor("Observed", levels = panels)
  reference <- data.frame(lowest = min(obs$Observed), highest = max(obs$Observed),
                          mean = mean(obs$Observed))
  observed <- .plot_color(plot_style, "observed", .FIGURE_COLORS$observed)
  simulated <- .plot_color(plot_style, "simulated", .FIGURE_COLORS$simulated)
  # A line needs two years.
  series <- function(data, y, color, width) {
    if (length(unique(data$year)) > 1L) {
      geom_line(data = data, aes(x = .data$year, y = .data[[y]]), colour = color, linewidth = width)
    } else {
      geom_point(data = data, aes(x = .data$year, y = .data[[y]]), colour = color,
                 size = .FIGURE_MARKS$point$size)
    }
  }
  columns <- min(6L, ceiling(sqrt(length(panels))))
  plot <- ggplot() +
    geom_rect(data = reference, aes(xmin = -Inf, xmax = Inf, ymin = .data$lowest,
                                    ymax = .data$highest), fill = observed, alpha = 0.08) +
    geom_hline(data = reference, aes(yintercept = .data$mean), colour = observed,
               linewidth = .FIGURE_MARKS$guide) +
    series(sim, "Simulated", simulated, .FIGURE_MARKS$simulated) +
    series(obs, "Observed", observed, .FIGURE_MARKS$observed) +
    facet_wrap(~panel, ncol = columns, drop = FALSE) +
    scale_x_continuous(breaks = .serial_year_breaks, expand = expansion(add = 1)) +
    labs(x = "Serial year", y = "mm/day") +
    .theme_figure() +
    theme(panel.grid.major.x = element_blank(), panel.spacing = grid::unit(2.5, "mm"))
  list(
    plot = plot, n_panels = length(panels), type = "small", columns = columns,
    title = "Annual mean precipitation",
    caption = paste0(
      "Annual mean precipitation, averaged over all grid cells, of the observed record and of ",
      .caption_members(length(ids)), ". The horizontal line and shaded band in every panel show ",
      "the observed mean and full range. ", .CAPTION_YEARS)
  )
}
