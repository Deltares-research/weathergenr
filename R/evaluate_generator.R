#' Evaluate Stochastic Weather Generator Performance
#'
#' @description
#' Run a comprehensive diagnostic evaluation comparing synthetic weather
#' simulations against historical observations across multiple grid cells.
#' Computes summary statistics, wet-day counts, wet and dry spell lengths, and
#' inter-site correlations, generates diagnostic plots, and places each observed
#' statistic among the realizations to assess stochastic weather generator
#' performance.
#'
#' @details
#' After leap-day removal, the function uses the longest contiguous block of
#' complete years in each series. This retains the full conditioning period for
#' observations and allows the observed and simulated periods to differ in length.
#' The annual precipitation plot shows each series in its own panel, with years
#' counted from the start of the series. The function optionally subsamples grid cells to
#' manage memory and returns diagnostic plots alongside two tables. Missing values
#' are ignored in summary statistics (`na.rm = TRUE`), and correlations use
#' pairwise complete observations. If `parallel = TRUE`, per-realization summaries
#' run on a cluster via `parallel::makeCluster()`; `n_cores` defaults to available
#' physical cores and is capped at `n_realizations`. Every worker first receives
#' the daily data of its realizations, which can take longer than the summaries
#' themselves, so compare both settings on your own data. Use `seed` for reproducible
#' grid subsampling and sampling ranges; the original RNG state is restored on
#' exit.
#'
#' The ensemble check places each observed statistic among the realizations, and
#' the realization summary gives the difference of each realization from the
#' observed record; see the Ensemble check section. Neither ranks the
#' realizations. A realization that differs from the record is not a worse one:
#' any series from the same climate differs from the record by chance, and a
#' set of realizations is meant to show that variability.
#'
#' A day is wet when its precipitation exceeds `wet_threshold`, and dry
#' otherwise. With `wet_threshold = NULL`, each grid cell and calendar month has
#' its own threshold, the `wet_q` quantile. A day is very wet when its
#' precipitation exceeds the 95th percentile of the observed wet days of its
#' grid cell, taken over the whole year. Spells are runs of wet or dry days in the
#' continuous daily series. Each spell counts once, at its full length, in the
#' month it starts, so a spell can run past the end of that month. February 28
#' and March 1 are consecutive. Spells cut off by the start or end of the
#' series, by a missing value or by a gap in the dates have an unknown length
#' and are left out. These rules apply equally to observed and simulated series.
#' A month in which no complete spell starts has no mean spell length.
#'
#' The longest spell of a year is the longest complete spell that starts in it.
#' Observed and simulated years do not correspond, so these yearly values are
#' compared by rank: each grid cell's values are sorted and read at as many
#' evenly spaced probabilities as there are observed years.
#'
#' @param daily_sim List of simulated weather realizations. Each element should be
#'   a list of data frames (one per grid cell), containing daily values and a `date` column.
#' @param daily_obs List of observed weather data frames (one per grid cell). Each
#'   should contain a `date` column and the variables specified in `vars`.
#' @param vars Character vector of variable names to evaluate (e.g., `c("precip", "temp")`).
#'   Must include "precip" for wet/dry spell analysis.
#' @param variable_labels Optional character vector with a name for each variable
#'   in \code{vars}, in the same order or named by variable. The figures and the
#'   ensemble check use these names. Narrow panels shorten common words, such as
#'   "temperature" to "temp.".
#'   Defaults to `vars` if `NULL`.
#' @param n_realizations Integer. Number of synthetic realizations in `daily_sim`.
#' @param year_start_month Integer in 1:12. First month of the simulation year.
#'   Use 1 for calendar-year simulations (default), or another month for
#'   water-year simulations (e.g., 10 for October). Used to correctly identify
#'   complete observed and simulated years.
#' @param wet_q Numeric between 0 and 1. Quantile threshold for wet days
#'   (default = 0.2), taken from the observed days with precipitation of each
#'   grid cell and calendar month. Used only when `wet_threshold = NULL`, but
#'   always validated, including against `extreme_q`.
#' @param extreme_q Numeric between 0 and 1. Quantile threshold for extremely
#'   wet days (default = 0.8).
#' @param out_dir Character. Directory path to save generated plots. If `NULL`,
#'   plots are not saved to disk. Named `out_dir` to match
#'   [generate_weather()] and [run_weather_generator()]; see `output_dir` below.
#' @param save_plots Logical. Whether to save plots to `out_dir` (default = `TRUE`).
#'   See the Saved diagnostics section of [export_weather_plot()].
#' @param show_title Logical. Whether to add a title above each figure
#'   (default = `FALSE`).
#' @param verbose Logical. Whether to report the steps in the console. The two
#'   tables are returned and not printed.
#' @param parallel Logical. Whether to parallelize per-realization summaries
#'   (default = `FALSE`).
#' @param n_cores Optional integer. Number of cores to use when `parallel = TRUE`.
#'   Each core holds the data of its own realizations. Defaults to available physical cores and is capped at `n_realizations`.
#' @param eval_max_grids Integer. Maximum number of grid cells to evaluate (default = 25).
#'   If more grids are provided, a random subsample is used to control memory.
#' @param seed Optional integer. Random seed for reproducible grid subsampling
#'   and sampling ranges of the record. If NULL, the selected grids and the
#'   sampling ranges can vary between runs.
#' @param plot_dpi Numeric. Raster resolution for saved diagnostic plots
#'   (default = 300). A lower value writes the figures faster. Ignored when
#'   `save_plots = FALSE`.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @param wet_threshold Positive number or `NULL`. Wet-day threshold in the units
#'   of `precip`, used in every grid cell and month for the wet-day counts, the
#'   spell lengths and the wet and dry regimes of the conditional correlations.
#'   The default `1` assumes precipitation in mm/day; set it to match other
#'   units. `NULL` uses the `wet_q` quantile of each grid cell and month instead.
#' @param plot_caption Logical. Whether to also draw each caption below its saved
#'   figure (default = `FALSE`). The captions are always written to
#'   `figure_captions.md` in `out_dir`; see [figure_captions()].
#' @param heat_var,cold_var Character or `NULL`. The variables in `vars` whose
#'   daily values define hot and cold days, for the heat waves and cold spells
#'   of the ensemble check. `NULL` (default) uses `"temp_max"` for hot days and
#'   `"temp_min"` for cold days, or `"temp"` for either when those are not in
#'   `vars`. Without such a variable the statistics are left out.
#' @param hot_q,cold_q Numbers between 0 and 1. A day is hot when its value
#'   exceeds the `hot_q` quantile (default 0.95) of the observed daily values of
#'   its grid cell, and cold when it is below their `cold_q` quantile (default
#'   0.05). Both quantiles are taken over the whole year.
#' @param plot_device Optional graphics device passed to [ggplot2::ggsave()]
#'   (default `NULL`, letting `ggsave()` infer it from the file extension).
#'   Supplying a faster device, for example `ragg::agg_png`, typically halves
#'   the remaining render cost. `ragg` is not a dependency of this package; pass
#'   the function only if you have it installed.
#' @param output_dir Deprecated. The former name of `out_dir`. Supplying it
#'   still works but warns; supplying both is an error. Renamed in 2.0.0 so that
#'   one directory argument has one name across [generate_weather()],
#'   [run_weather_generator()] and this function.
#'
#' @return A named list of `ggplot2` plot objects with class "weather_assessment".
#'   The returned object also contains attributes:
#'   \itemize{
#'     \item \code{ensemble_check}: data frame with one row per statistic,
#'       which places the observed value among the realizations. See the
#'       Ensemble check section.
#'     \item \code{fit_summary}: data frame with the same rows as
#'       \code{ensemble_check} and one column per realization, its difference
#'       from the observed record. See the Ensemble check section.
#'     \item \code{metadata}: list with \code{n_grids}, \code{n_realizations},
#'       \code{variables}, and \code{assessment_date}.
#'     \item \code{statistics}: the statistics behind each plot, for drawing
#'       figures of your own. A named list with the same names, in the same
#'       order, as the plots. See the Statistics section.
#'   }
#'
#' @section Ensemble check:
#' \code{attr(out, "ensemble_check")} has one row per statistic of a series as
#' a whole. Years follow \code{year_start_month}. Annual precipitation is the
#' sum of the daily values of a year, and the annual value of another variable
#' is their mean; both are averaged over the grid cells. Days, spells and
#' events are counted in each grid cell.
#' \itemize{
#'   \item Annual precipitation: its mean, standard deviation and lag-1
#'     correlation, the driest and the wettest year, and the lowest and highest
#'     mean over 3, 5 and 10 consecutive years. A k-year mean is reported when
#'     the observed record has at least 3k years.
#'   \item Wet and very wet days per year, the mean and the longest length of
#'     dry and wet spells, the wettest day and the wettest 5 consecutive days of
#'     a year, averaged over the years, and the wettest day of the whole series.
#'     A generator that resamples observed days cannot exceed the wettest
#'     observed day.
#'   \item For every other variable, the mean of its annual values and their
#'     standard deviation after a linear trend is removed. A generator without
#'     a trend does not reproduce the trend of the record, so the variability
#'     around it is compared.
#'   \item Heat waves and cold spells, which are runs of at least 3 hot or
#'     cold days: their number per year and grid cell, and their mean and
#'     longest length. A trend in the record gathers its hot and cold days at
#'     the two ends and so lengthens the observed runs.
#' }
#' The columns are \code{statistic}, its \code{label}, the \code{observed}
#' value, the \code{median}, \code{min} and \code{max} across realizations,
#' \code{bias}, the median minus the observed value,
#' \code{n_above}, the number of realizations above the observed value out of
#' \code{n_realizations}, \code{record_low} and \code{record_high}, the
#' sampling range of the record, \code{n_outside}, the number of realizations
#' outside that range, \code{difference} and \code{comparable}.
#' [run_weather_generator()] saves a shorter version, with the sampling range as
#' the 95\% confidence interval of the observed value.
#'
#' The sampling range of the record is the central 95 percent of a statistic
#' over 1000 series, each as long as a realization and made of observed years
#' drawn with replacement. It shows how far a statistic of a series of that
#' length can differ from the record by chance, ignoring any persistence
#' between years. It is given for statistics that do not depend on the order
#' of the years, and for records of at least 10 years.
#'
#' The longest spells and events, the wettest day of the series and the
#' multi-year means depend on the length of a series. When the observed and
#' simulated series differ in length, their rows have \code{comparable = FALSE}
#' and no \code{n_above} or \code{bias}.
#'
#' \code{attr(out, "fit_summary")} has the same rows: \code{statistic},
#' \code{label}, the \code{observed} value, one column per realization
#' (\code{rlz_1}, \code{rlz_2}, ...) with its difference from the observed
#' value, and \code{outside_range}, the realizations that lie outside the
#' sampling range of the record. A difference or bias is in percent of the observed
#' value, or in the units of the statistic where \code{difference} is
#' \code{"absolute"}: lengths in days, annual means of the other variables and
#' the lag-1 correlation. It is missing where the check does not compare the
#' two, see \code{comparable}. A realization named in
#' \code{outside_range} is not a failure: among many statistics and
#' realizations some values fall outside the range by chance.
#'
#' Realizations from [generate_weather()] follow annual series that were
#' selected to match the record in mean and standard deviation, see
#' [filter_warm_pool()]. Closeness of these two statistics of that variable is
#' therefore expected, and the daily series still differ from the annual series
#' they follow.
#'
#' @section Statistics:
#' Each entry of \code{attr(out, "statistics")} is the table its plot is drawn
#' from, with all rows, including those the plot leaves out. Plots that are
#' drawn from the same table have identical entries. \code{rlz} is the
#' realization, \code{id} the grid cell, \code{mon} the calendar month and
#' \code{year} the year. \code{Simulated} and \code{Observed} hold the
#' simulated and observed values; in an entry that is one data frame, each
#' simulated value sits beside the observed value it is compared with.
#' \itemize{
#'   \item \code{daily_mean}, \code{daily_sd}, \code{monthly_cycle}: a data
#'     frame with \code{rlz}, \code{id}, \code{mon}, \code{variable}, \code{stat}
#'     (\code{"mean"}, \code{"sd"} or \code{"skewness"}), \code{Simulated} and
#'     \code{Observed}: statistics of the daily values of each grid cell and
#'     calendar month over all years. \code{daily_mean} and \code{monthly_cycle}
#'     use \code{stat == "mean"}, \code{daily_sd} uses \code{stat == "sd"}.
#'   \item \code{spell_length}, \code{wetdry_days_count}: a data frame with
#'     \code{rlz}, \code{id}, \code{mon}, \code{variable} (\code{"precip"}),
#'     \code{stat} (\code{"Dry"}, \code{"Wet"} or \code{"Very wet"}), \code{type},
#'     \code{Simulated}, \code{Observed} and \code{rank}. Rows with
#'     \code{type == "days"} hold the mean number of days per month and are used
#'     by \code{wetdry_days_count}. \code{spell_length} uses rows with
#'     \code{type == "spells"}, the mean spell length in days, and
#'     \code{type == "longest"}, the longest spell of a year in days. The latter
#'     have no \code{mon} but a \code{rank}, from 1 for the year with the
#'     shortest to the number of observed years for the one with the longest.
#'   \item \code{crossgrid}: a data frame with \code{rlz}, \code{id1},
#'     \code{variable1}, \code{id2}, \code{variable2}, \code{Simulated} and
#'     \code{Observed}: correlations of daily anomalies of one variable between
#'     two grid cells.
#'   \item \code{intergrid}: the same columns plus \code{variable}, the pair
#'     label such as \code{"precip:temp"}: correlations of daily anomalies
#'     between two variables in the same grid cell.
#'   \item \code{precip_cond_cor}: a data frame with \code{rlz}, \code{id1},
#'     \code{variable1}, \code{id2}, \code{variable2}, \code{regime}
#'     (\code{"all"}, \code{"wet"} or \code{"dry"}), \code{transform},
#'     \code{Simulated}, \code{n_sim}, \code{Observed} and \code{n_obs}:
#'     correlations between precipitation and another variable in the same
#'     grid cell on all, wet or dry days, with the number of paired days behind
#'     the simulated (\code{n_sim}) and observed (\code{n_obs}) value. The plot uses
#'     rows with \code{id1 == id2}.
#'   \item \code{annual_pattern_<variable>}: a list of two data frames,
#'     \code{sim} with \code{rlz}, \code{year}, \code{mon}, \code{variable},
#'     \code{stat} and \code{Simulated}, and \code{obs} with the same columns
#'     but \code{Observed} and no \code{rlz}: statistics of the daily values of
#'     all grid cells in each month of each year. Every
#'     \code{annual_pattern_<variable>} entry holds all variables; its plot
#'     uses the rows of its own \code{variable}.
#'   \item \code{annual_precip}: a list of two data frames, \code{sim} with
#'     \code{rlz}, \code{year}, \code{variable}, \code{stat} and
#'     \code{Simulated}, and \code{obs} with the same columns but
#'     \code{Observed} and no \code{rlz}: statistics of the daily values of all
#'     grid cells in each year, with \code{year} counted from 1 at the start of
#'     each series. The plot uses \code{stat == "mean"} and
#'     \code{variable == "precip"}.
#' }
#'
#' @examples
#' set.seed(1)
#' dates <- seq.Date(as.Date("2001-01-01"), as.Date("2001-12-31"), by = "day")
#' dates <- dates[format(dates, "%m-%d") != "02-29"]
#' obs_grid <- list(data.frame(
#'   date = dates,
#'   precip = rgamma(length(dates), shape = 2, scale = 2),
#'   temp = rnorm(length(dates), mean = 10, sd = 3)
#' ))
#' sim_grid <- list(list(data.frame(
#'   date = dates,
#'   precip = rgamma(length(dates), shape = 2, scale = 2),
#'   temp = rnorm(length(dates), mean = 10, sd = 3)
#' )))
#' out <- evaluate_weather_generator(
#'   daily_sim = sim_grid,
#'   daily_obs = obs_grid,
#'   vars = c("precip", "temp"),
#'   n_realizations = 1,
#'   out_dir = NULL,
#'   save_plots = FALSE,
#'   show_title = FALSE
#' )
#' class(out)
#'
#' # The statistics behind each plot, for example the annual precipitation means
#' statistics <- attr(out, "statistics")
#' identical(names(statistics), names(out))
#' annual <- statistics$annual_precip$sim
#' annual[annual$stat == "mean" & annual$variable == "precip", ]
#'
#' # Where the observed record sits among the realizations
#' check <- attr(out, "ensemble_check")
#' check[, c("label", "observed", "record_low", "record_high", "median", "bias")]
#'
#' @import dplyr
#' @import tidyr
#' @import ggplot2
#' @importFrom e1071 skewness
#' @importFrom stats cor sd quantile
#' @importFrom utils combn
#' @export
evaluate_weather_generator <- function(
    daily_sim = NULL,
    daily_obs = NULL,
    vars = NULL,
    variable_labels = NULL,
    n_realizations = NULL,
    year_start_month = 1L,
    wet_q = 0.2,
    extreme_q = 0.8,
    out_dir = NULL,
    save_plots = TRUE,
    show_title = FALSE,
    verbose = TRUE,
    parallel = FALSE,
    n_cores = NULL,
    eval_max_grids = 25,
    seed = NULL,
    plot_dpi = 300,
    plot_device = NULL,
    output_dir = NULL,
    plot_style = NULL,
    wet_threshold = 1,
    plot_caption = FALSE,
    heat_var = NULL,
    cold_var = NULL,
    hot_q = 0.95,
    cold_q = 0.05
) {

  # ============================================================================
  # RENAMED ARGUMENTS
  # ============================================================================

  .validate_plot_style(plot_style)

  # 'output_dir' was this function's name for the directory that
  # generate_weather() and run_weather_generator() both call 'out_dir'. One
  # concept under two names across the generate/evaluate boundary; 'out_dir'
  # wins because two of the three entry points already used it.
  out_dir <- .resolve_renamed_arg(
    new = out_dir, old = output_dir,
    new_name = "out_dir", old_name = "output_dir",
    new_supplied = !missing(out_dir), old_supplied = !missing(output_dir)
  )

  # ============================================================================
  # INPUT VALIDATION
  # ============================================================================

  .validate_assessment_inputs(
    daily_sim = daily_sim,
    daily_obs = daily_obs,
    vars = vars,
    n_realizations = n_realizations,
    wet_q = wet_q,
    extreme_q = extreme_q,
    verbose = verbose,
    parallel = parallel,
    n_cores = n_cores,
    wet_threshold = wet_threshold
  )

  if (!.is_int_scalar(eval_max_grids) || eval_max_grids < 1L) {
    stop("'eval_max_grids' must be a positive integer", call. = FALSE)
  }

  if (!is.numeric(year_start_month) || length(year_start_month) != 1L ||
      is.na(year_start_month) || !year_start_month %in% 1:12) {
    stop("'year_start_month' must be an integer between 1 and 12", call. = FALSE)
  }
  year_start_month <- as.integer(year_start_month)

  event_vars <- .resolve_event_variables(vars, heat_var, cold_var, hot_q, cold_q)

  # ============================================================================
  # RNG STATE MANAGEMENT
  # ============================================================================

  if (!is.null(seed)) {
    if (!.is_int_scalar(seed)) {
      stop("'seed' must be NULL or a single integer", call. = FALSE)
    }
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
    .set_seed_fixed_kind(seed)
  }

  # ============================================================================
  # SETUP
  # ============================================================================

  eval_start <- Sys.time()  # nolint: object_usage_linter. used in a .log() glue string

  figure_labels <- .resolve_variable_labels(variable_labels, vars)
  variable_labels <- if (is.null(figure_labels)) vars else unname(figure_labels)

  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
  } else {
    save_plots <- FALSE
  }


  options(dplyr.summarise.inform = FALSE, tidyverse.quiet = TRUE)

  plot_config <- list(
    plot_style = plot_style,
    plot_caption = isTRUE(plot_caption),
    variable_labels = figure_labels,
    dpi = plot_dpi,
    device = plot_device,
    wet_rule = if (is.null(wet_threshold)) {
      paste0("precipitation above the ", round(100 * wet_q), "th percentile of observed rainy days ",
             "in the grid cell and month")
    } else {
      paste("precipitation above", format(wet_threshold), "mm/day")
    }
  )

  plots <- list()

  # ============================================================================
  # GRID SUBSAMPLING TO CONTROL MEMORY USE
  # ============================================================================

  grid_count <- length(daily_obs)
  grid_note <- paste(format(grid_count, big.mark = ","), "grid cells")  # nolint: object_usage_linter. used in a .log() glue string

  if (grid_count > eval_max_grids) {

    sel.grids <- sort(sample(seq_len(grid_count), eval_max_grids))
    daily_obs <- daily_obs[sel.grids]
    daily_sim <- lapply(daily_sim, function(rlz) rlz[sel.grids])
    grid_count <- length(daily_obs)

    grid_note <- paste(format(grid_count, big.mark = ","), "of", grid_note, "drawn at random")
  }
  .log("Evaluating {paste(vars, collapse = ', ')} at {grid_note}",
       tag = "EVAL", verbose = verbose)

  # ============================================================================
  # STANDARDIZE PERIODS TO COMPLETE YEARS
  # ============================================================================

  std <- .standardize_eval_periods(
    daily_obs = daily_obs,
    daily_sim = daily_sim,
    n_realizations = n_realizations,
    year_start_month = year_start_month
  )

  daily_obs <- std$daily_obs
  daily_sim <- std$daily_sim

  .log("Years compared: {std$obs_year_start}-{std$obs_year_end} observed, {std$sim_year_start}-{std$sim_year_end} simulated",
       verbose = verbose, tag = "EVAL")
  wet_note <- if (is.null(wet_threshold)) paste("wet_q =", wet_q) else paste("wet_threshold =", wet_threshold)  # nolint: object_usage_linter. used in a .log() glue string
  .log("Settings: {wet_note}, extreme_q = {extreme_q}", verbose = verbose, tag = "EVAL")

  # ============================================================================
  # PROCESS OBSERVED DATA
  # ============================================================================

  .log("Summarizing observed data", verbose = verbose, tag = "EVAL")

  obs_results <- .summarize_observed_data(
    daily_obs = daily_obs,
    variables = vars,
    grid_count = grid_count,
    wet_quantile = wet_q,
    extreme_quantile = extreme_q,
    year_start_month = year_start_month,
    wet_threshold = wet_threshold,
    heat_var = event_vars$heat,
    cold_var = event_vars$cold,
    hot_q = hot_q,
    cold_q = cold_q)

  # ============================================================================
  # PROCESS SIMULATED DATA
  # ============================================================================

  sim_results <- .summarize_simulated_data(
    daily_sim = daily_sim,
    n_realizations = n_realizations,
    variables = vars,
    mc_thresholds = obs_results$mc_thresholds,
    year_start_month = year_start_month,
    heat_var = event_vars$heat,
    cold_var = event_vars$cold,
    parallel = parallel,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose)

  # ============================================================================
  # MERGE AND PREPARE PLOT DATA
  # ============================================================================

  plot_data <- .build_plot_data(
    obs_results = obs_results,
    sim_results = sim_results,
    variables = vars
  )

  # ============================================================================
  # GENERATE DIAGNOSTIC PLOTS
  # ============================================================================

  .log("Building figures and tables", verbose = verbose, tag = "EVAL")

  plots <- create_all_diagnostic_plots(
    plot_data = plot_data,
    plot_config = plot_config,
    variables = vars,
    show_title = show_title,
    save_plots = save_plots,
    out_dir = out_dir
  )

  # The tables each plot was drawn from, under the plot's name and in the
  # order create_all_diagnostic_plots() builds them, so a user can draw a
  # figure of their own without reading ggplot layers. Plots that share a
  # table share it here too.
  stats_annual_pattern <- list(
    sim = plot_data$stats_mon_aavg_sim,
    obs = plot_data$stats_mon_aavg_obs
  )
  statistics <- list(
    daily_mean = plot_data$daily_stats_season,
    daily_sd = plot_data$daily_stats_season,
    spell_length = plot_data$stats_wetdry,
    wetdry_days_count = plot_data$stats_wetdry,
    crossgrid = plot_data$stats_crosscor,
    intergrid = plot_data$stats_intercor,
    precip_cond_cor = plot_data$stats_precip_cor_cond
  )
  for (v in vars) {
    statistics[[paste0("annual_pattern_", v)]] <- stats_annual_pattern
  }
  statistics$monthly_cycle <- plot_data$daily_stats_season
  statistics$annual_precip <- list(
    sim = plot_data$stats_annual_aavg_sim,
    obs = plot_data$stats_annual_aavg_obs
  )

  # ============================================================================
  # ENSEMBLE CHECK AND REALIZATION SUMMARY
  # ============================================================================

  tables <- .ensemble_tables(
    obs = obs_results$summary,
    sims = sim_results$summary,
    variables = vars,
    variable_labels = variable_labels,
    heat_var = event_vars$heat,
    cold_var = event_vars$cold,
    seed = seed
  )

  .log("Evaluation completed in {format_elapsed(eval_start)}",
       verbose = verbose, tag = "EVAL")

  structure(
    plots,
    class = c("weather_assessment", "list"),
    ensemble_check = tables$ensemble_check,
    fit_summary = tables$fit_summary,
    metadata = list(
      n_grids = grid_count,
      n_realizations = n_realizations,
      variables = vars,
      assessment_date = Sys.Date()
    ),
    statistics = statistics
  )
}

#' Validate inputs for weather assessment
#' @keywords internal
.validate_assessment_inputs <- function(
    daily_sim,
    daily_obs,
    vars,
    n_realizations,
    wet_q,
    extreme_q,
    verbose,
    parallel,
    n_cores,
    wet_threshold = NULL
) {

  if (is.null(daily_sim)) stop("'daily_sim' must not be NULL", call. = FALSE)
  if (is.null(daily_obs)) stop("'daily_obs' must not be NULL", call. = FALSE)
  if (is.null(vars)) stop("'vars' must not be NULL", call. = FALSE)
  if (is.null(n_realizations)) stop("'n_realizations' must not be NULL", call. = FALSE)

  if (!is.list(daily_sim)) stop("'daily_sim' must be a list", call. = FALSE)
  if (!is.list(daily_obs)) stop("'daily_obs' must be a list", call. = FALSE)
  if (!is.character(vars)) stop("'vars' must be a character vector", call. = FALSE)
  if (!.is_int_scalar(n_realizations) || n_realizations < 1L) {
    stop("'n_realizations' must be a positive integer", call. = FALSE)
  }

  if (length(daily_sim) != n_realizations) {
    stop("Length of 'daily_sim' must equal 'n_realizations'", call. = FALSE)
  }

  if (length(daily_obs) == 0) {
    stop("'daily_obs' must contain at least one grid cell", call. = FALSE)
  }

  if (!"precip" %in% vars) {
    stop("'vars' must include 'precip' for wet/dry spell analysis", call. = FALSE)
  }

  missing.vars <- setdiff(vars, names(daily_obs[[1]]))
  if (length(missing.vars) > 0) {
    stop("Vars not found in daily_obs: ", paste(missing.vars, collapse = ", "), call. = FALSE)
  }

  if (!"date" %in% names(daily_obs[[1]])) {
    stop("'daily_obs' must contain a 'date' column", call. = FALSE)
  }
  if (!"date" %in% names(daily_sim[[1]][[1]])) {
    stop("'daily_sim' must contain a 'date' column", call. = FALSE)
  }

  if (!is.numeric(wet_q) || !is.finite(wet_q) ||
      wet_q <= 0 || wet_q >= 1) {
    stop("'wet_q' must be between 0 and 1", call. = FALSE)
  }

  if (!is.numeric(extreme_q) || !is.finite(extreme_q) ||
      extreme_q <= 0 || extreme_q >= 1) {
    stop("'extreme_q' must be between 0 and 1", call. = FALSE)
  }

  if (extreme_q <= wet_q) {
    stop("'extreme_q' must be greater than 'wet_q'", call. = FALSE)
  }

  if (!is.null(wet_threshold) &&
      (!is.numeric(wet_threshold) || length(wet_threshold) != 1L ||
       !is.finite(wet_threshold) || wet_threshold <= 0)) {
    stop("'wet_threshold' must be NULL or a single positive number", call. = FALSE)
  }

  if (!is.logical(verbose) || length(verbose) != 1L) {
    stop("'verbose' must be TRUE or FALSE", call. = FALSE)
  }

  if (!is.logical(parallel) || length(parallel) != 1L) {
    stop("'parallel' must be TRUE or FALSE", call. = FALSE)
  }

  if (!is.null(n_cores)) {
    if (!.is_int_scalar(n_cores) || n_cores < 1L) {
      stop("'n_cores' must be NULL or a positive integer", call. = FALSE)
    }
  }

  invisible(TRUE)
}

# The labels of `vars`, named by variable, or NULL when none are given.
.resolve_variable_labels <- function(variable_labels, vars) {
  if (is.null(variable_labels)) return(NULL)
  if (!is.character(variable_labels) || length(variable_labels) != length(vars) ||
        anyNA(variable_labels)) {
    stop("'variable_labels' must have one label for each variable in 'vars'", call. = FALSE)
  }
  if (is.null(names(variable_labels))) return(stats::setNames(variable_labels, vars))
  if (!setequal(names(variable_labels), vars)) {
    stop("The names of 'variable_labels' must be the variables in 'vars'", call. = FALSE)
  }
  variable_labels[vars]
}
