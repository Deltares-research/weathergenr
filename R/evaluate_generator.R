#' Evaluate Stochastic Weather Generator Performance
#'
#' @description
#' Run a comprehensive diagnostic evaluation comparing synthetic weather
#' simulations against historical observations across multiple grid cells.
#' Computes summary statistics, wet-day counts, wet and dry spell lengths, and
#' inter-site correlations, and generates diagnostic plots to assess
#' stochastic weather generator performance.
#'
#' @details
#' After leap-day removal, the function uses the longest contiguous block of
#' complete years in each series. This retains the full conditioning period for
#' observations and allows the observed and simulated periods to differ in length.
#' The annual precipitation plot shows both periods from their respective first
#' years on a serial-year axis. The function optionally subsamples grid cells to
#' manage memory and returns diagnostic plots alongside a fit table. Missing values
#' are ignored in summary statistics (`na.rm = TRUE`), and correlations use
#' pairwise complete observations. If `parallel = TRUE`, per-realization summaries
#' run on a cluster via `parallel::makeCluster()`; `n_cores` defaults to available
#' physical cores and is capped at `n_realizations`. For small/medium workloads,
#' cluster startup overhead can outweigh gains; parallelization is most beneficial
#' with many realizations and/or large grid counts. Use `seed` for reproducible
#' grid subsampling; the original RNG state is restored on exit.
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
#' A month in which no complete spell starts has no mean spell length and is
#' left out of the spell errors.
#'
#' The longest spell of a year is the longest complete spell that starts in it.
#' Observed and simulated years do not correspond, so these yearly values are
#' compared by rank: each grid cell's values are sorted and read at as many
#' evenly spaced probabilities as there are observed years. Very wet days and
#' longest spells are diagnostics only and do not enter the fit score.
#'
#' @param daily_sim List of simulated weather realizations. Each element should be
#'   a list of data frames (one per grid cell), containing daily values and a `date` column.
#' @param daily_obs List of observed weather data frames (one per grid cell). Each
#'   should contain a `date` column and the variables specified in `vars`.
#' @param vars Character vector of variable names to evaluate (e.g., `c("precip", "temp")`).
#'   Must include "precip" for wet/dry spell analysis.
#' @param variable_labels Optional character vector of variable labels for plots.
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
#'   Saved figures use the compact profile; see the Saved diagnostics section of
#'   [export_weather_plot()].
#' @param show_title Logical. Whether to display titles in the returned plots
#'   (default = `TRUE`). Figures saved in the compact profile have no title block.
#' @param verbose Logical. Whether to emit console messages and the fit summary table.
#' @param parallel Logical. Whether to parallelize per-realization summaries
#'   (default = `FALSE`).
#' @param n_cores Optional integer. Number of cores to use when `parallel = TRUE`.
#'   Defaults to available physical cores and is capped at `n_realizations`.
#' @param eval_max_grids Integer. Maximum number of grid cells to evaluate (default = 25).
#'   If more grids are provided, a random subsample is used to control memory.
#' @param seed Optional integer. Random seed for reproducible grid subsampling.
#'   If NULL and grids are subsampled, the selected grids can vary between runs.
#' @param plot_dpi Numeric. Raster resolution for saved diagnostic plots
#'   (default = 300). Rendering and writing the PNGs is roughly a quarter of an
#'   evaluation run, and that cost scales with `dpi`, so lowering this is the
#'   simplest way to speed up iterative work. Ignored when `save_plots = FALSE`.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL preserves existing styling.
#' @param wet_threshold Positive number or `NULL`. Wet-day threshold in the units
#'   of `precip`, used in every grid cell and month for the wet-day counts, the
#'   spell lengths and the wet and dry regimes of the conditional correlations.
#'   The default `1` assumes precipitation in mm/day; set it to match other
#'   units. `NULL` uses the `wet_q` quantile of each grid cell and month instead.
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
#'     \item \code{fit_summary}: data frame of per-realization fit metrics and ranks.
#'     \item \code{metadata}: list with \code{n_grids}, \code{n_realizations},
#'       \code{variables}, and \code{assessment_date}.
#'     \item \code{statistics}: the statistics behind each plot, for drawing
#'       figures of your own. A named list with the same names, in the same
#'       order, as the plots. See the Statistics section.
#'   }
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
    show_title = TRUE,
    verbose = TRUE,
    parallel = FALSE,
    n_cores = NULL,
    eval_max_grids = 25,
    seed = NULL,
    plot_dpi = 300,
    plot_device = NULL,
    output_dir = NULL,
    plot_style = NULL,
    wet_threshold = 1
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

  .log(
    paste0(
      "Evaluation Started: Variables = {paste(vars, collapse = ',')}"
    ),
    verbose = verbose,
    tag = "EVAL"
  )
  wet_note <- if (is.null(wet_threshold)) {  # nolint: object_usage_linter. used in a .log() glue string
    paste0("wet.q = ", wet_q)
  } else {
    paste0("wet.threshold = ", wet_threshold)
  }
  .log(
    "Parameters: {wet_note} | extreme.q = {extreme_q}",
    verbose = verbose,
    tag = "EVAL"
  )


  if (is.null(variable_labels)) variable_labels <- vars

  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
  } else {
    save_plots <- FALSE
  }

  # save_plots is forced FALSE just above when out_dir is NULL, so this note is
  # non-empty only when a directory was actually written to.
  out_note <- if (isTRUE(save_plots)) paste0(" | Saved to: ", out_dir) else ""  # nolint: object_usage_linter. used in a .log() glue string

  options(dplyr.summarise.inform = FALSE, tidyverse.quiet = TRUE)

  # Pure data: a subtitle, two numbers, a device or NULL, and a colour vector.
  # The theme used to live here too, which put a ggplot2 object in a
  # computational file and left the wavelet and warm-filtering plots -- which
  # never receive plot_config -- on themes of their own. Every builder now calls
  # theme_weathergenr() directly instead, which is what makes one theme reach
  # all three plot modules.
  plot_config <- list(
    plot_style = plot_style,
    subtitle = "Value range and median from all simulations shown against observed",
    dpi = plot_dpi,
    device = plot_device,
    alpha = .PLOT_GEOM$point$summary$alpha,
    colors = stats::setNames(c("blue3", "gray40"), c("Observed", "Simulated"))
  )

  plots <- list()

  # ============================================================================
  # GRID SUBSAMPLING TO CONTROL MEMORY USE
  # ============================================================================

  grid_count <- length(daily_obs)
  grid_count_original <- grid_count  # nolint: object_usage_linter. used in a .log() glue string

  if (grid_count > eval_max_grids) {

    sel.grids <- sort(sample(seq_len(grid_count), eval_max_grids))
    daily_obs <- daily_obs[sel.grids]
    daily_sim <- lapply(daily_sim, function(rlz) rlz[sel.grids])
    grid_count <- length(daily_obs)

    .log("Grid count reduced from {format(grid_count_original, big.mark = ',')} to {format(grid_count, big.mark = ',')} for memory control.", tag = "EVAL", verbose = verbose)
  }

  # ============================================================================
  # STANDARDIZE PERIODS TO COMPLETE YEARS
  # ============================================================================

  .log("Standardizing observed and simulated periods to full years", verbose = verbose, tag = "EVAL")

  std <- .standardize_eval_periods(
    daily_obs = daily_obs,
    daily_sim = daily_sim,
    n_realizations = n_realizations,
    year_start_month = year_start_month
  )

  daily_obs <- std$daily_obs
  daily_sim <- std$daily_sim

  .log(paste0(
    "Standardized period | ",
    "Obs = ", std$obs_year_start, "-", std$obs_year_end, " | ",
    "Sim = ", std$sim_year_start, "-", std$sim_year_end),
    verbose = verbose, tag = "EVAL")

  # ============================================================================
  # PROCESS OBSERVED DATA
  # ============================================================================

  .log("Processing observed data", verbose = verbose, tag = "EVAL")

  obs_results <- .summarize_observed_data(
    daily_obs = daily_obs,
    variables = vars,
    grid_count = grid_count,
    wet_quantile = wet_q,
    extreme_quantile = extreme_q,
    year_start_month = year_start_month,
    wet_threshold = wet_threshold)

  # ============================================================================
  # PROCESS SIMULATED DATA
  # ============================================================================

  .log("Processing simulated data ({format(n_realizations, big.mark = ',')} realizations)", verbose = verbose, tag = "EVAL")

  sim_results <- .summarize_simulated_data(
    daily_sim = daily_sim,
    n_realizations = n_realizations,
    variables = vars,
    mc_thresholds = obs_results$mc_thresholds,
    year_start_month = year_start_month,
    parallel = parallel,
    n_cores = n_cores,
    seed = seed)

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

  .log("Generating diagnostic plots", verbose = verbose, tag = "EVAL")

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
  # COMPUTE FIT METRICS SUMMARY TABLE
  # ============================================================================

  .log("Computing fit metrics for all realizations", verbose = verbose, tag = "EVAL")

  fit_summary <- .summarize_realization_fit(
    obs_results = obs_results,
    sim_results = sim_results,
    variables = vars
  )

  # ============================================================================
  # DISPLAY FIT SUMMARY TABLE
  # ============================================================================

  .log("Displaying fit assessment summary", verbose = verbose, tag = "EVAL")

  if (isTRUE(verbose)) {
    .print_fit_summary_table(fit_summary)
  }

  .log("Completed in {format_elapsed(eval_start)}{out_note}",
       verbose = verbose, tag = "EVAL")

  structure(
    plots,
    class = c("weather_assessment", "list"),
    fit_summary = fit_summary,
    metadata = list(
      n_grids = grid_count,
      n_realizations = n_realizations,
      variables = vars,
      assessment_date = Sys.Date()
    ),
    statistics = statistics
  )
}

# ==============================================================================
# FIT SUMMARY DISPLAY
# ==============================================================================

#' Display fit summary table for all realizations
#'
#' Formats and prints a compact summary of fit metrics across realizations.
#' This is primarily intended for interactive review of model performance.
#'
#' @param fit_summary Data frame returned by `.summarize_realization_fit()`.
#' @return Invisibly returns `fit_summary`.
#' @keywords internal
.print_fit_summary_table <- function(fit_summary) {

  if (is.null(fit_summary) || nrow(fit_summary) == 0) {
    cat("\n")
    cat("Warning: no fit metrics computed.\n")
    cat("\n")
    return(invisible(NULL))
  }

  # Select key metrics for display (good coverage of different features)
  key_metrics <- character(0)

  # 1. Mean accuracy - select first variable if precip exists, otherwise first variable
  if ("mae_mean_precip" %in% names(fit_summary)) {
    key_metrics <- c(key_metrics, "mae_mean_precip")
  } else {
    mean_cols <- grep("^mae_mean_", names(fit_summary), value = TRUE)
    if (length(mean_cols) > 0) key_metrics <- c(key_metrics, mean_cols[1])
  }

  # 2. Variability accuracy - select first variable
  sd_cols <- grep("^mae_sd_", names(fit_summary), value = TRUE)
  if (length(sd_cols) > 0) key_metrics <- c(key_metrics, sd_cols[1])

  # 3. Wet-day counts
  if ("mae_days_Wet" %in% names(fit_summary)) {
    key_metrics <- c(key_metrics, "mae_days_Wet")
  }

  # 4. Spell lengths
  if ("mae_spell_Wet" %in% names(fit_summary)) {
    key_metrics <- c(key_metrics, "mae_spell_Wet")
  }

  # 5. Cross-grid correlation
  if ("mae_cor_crossgrid" %in% names(fit_summary)) {
    key_metrics <- c(key_metrics, "mae_cor_crossgrid")
  }

  # 6. Inter-variable correlation
  if ("mae_cor_intervariable" %in% names(fit_summary)) {
    key_metrics <- c(key_metrics, "mae_cor_intervariable")
  }

  # 7. Overall score (always include)
  key_metrics <- c(key_metrics, "overall_score")

  # Filter to available metrics
  key_metrics <- key_metrics[key_metrics %in% names(fit_summary)]

  # Prepare display data
  display_data <- fit_summary[, c("rlz", "rank", key_metrics), drop = FALSE]

  # Create nice column names for display
  col_names <- names(display_data)
  display_names <- col_names
  display_names <- gsub("^mae_mean_", "Mean.", display_names)
  display_names <- gsub("^mae_sd_", "SD.", display_names)
  display_names <- gsub("^mae_days_", "Days.", display_names)
  display_names <- gsub("^mae_spell_", "Spell.", display_names)
  display_names <- gsub("mae_cor_crossgrid", "Cor.Cross", display_names)
  display_names <- gsub("mae_cor_intervariable", "Cor.Inter", display_names)
  display_names <- gsub("overall_score", "Score", display_names)
  display_names <- gsub("rlz", "Rlz", display_names)
  display_names <- gsub("rank", "Rank", display_names)

  # Calculate column widths
  col_widths <- pmax(
    nchar(display_names),
    vapply(
      col_names,
      function(nm) {
        if (nm %in% c("rlz", "rank")) {
          max(nchar(format(display_data[[nm]], big.mark = ",")))
        } else {
          max(nchar(format(display_data[[nm]], digits = 4, nsmall = 4)))
        }
      },
      integer(1)
    )
  ) + 2

  # Ensure minimum widths
  col_widths <- pmax(col_widths, 6)

  # Print header
  cat("\n")
  cat(strrep("=", sum(col_widths) + length(col_widths) - 1), "\n")
  cat(" FIT ASSESSMENT SUMMARY - ALL REALIZATIONS\n")
  cat(strrep("=", sum(col_widths) + length(col_widths) - 1), "\n")
  cat("\n")

  # Print metric descriptions
  cat(" Metrics shown (Mean Absolute Error, lower is better):\n")
  cat("  MAE measures average magnitude of errors between simulated and observed\n")
  cat("\n")
  for (i in seq_along(key_metrics)) {
    if (key_metrics[i] == "overall_score") {
      cat("  - Score       : Normalized overall score across all metrics\n")
    } else if (grepl("^mae_mean_", key_metrics[i])) {
      var <- sub("^mae_mean_", "", key_metrics[i])
      cat("  - Mean.", var, "   : MAE of monthly means\n", sep = "")
    } else if (grepl("^mae_sd_", key_metrics[i])) {
      var <- sub("^mae_sd_", "", key_metrics[i])
      cat("  - SD.", var, "     : MAE of monthly standard deviations\n", sep = "")
    } else if (grepl("^mae_days_", key_metrics[i])) {
      cat("  - Days.", sub("^mae_days_", "", key_metrics[i]), "   : MAE of wet-day counts\n", sep = "")
    } else if (grepl("^mae_spell_", key_metrics[i])) {
      cat("  - Spell.", sub("^mae_spell_", "", key_metrics[i]), "  : MAE of wet/dry spell lengths (days)\n", sep = "")
    } else if (key_metrics[i] == "mae_cor_crossgrid") {
      cat("  - Cor.Cross   : MAE of cross-grid correlations\n")
    } else if (key_metrics[i] == "mae_cor_intervariable") {
      cat("  - Cor.Inter   : MAE of inter-variable correlations\n")
    }
  }
  cat("\n")

  # Print column headers
  header_line <- paste(
    mapply(function(name, width) {
      format(name, width = width, justify = "right")
    }, display_names, col_widths),
    collapse = " "
  )
  cat(header_line, "\n")
  cat(strrep("-", sum(col_widths) + length(col_widths) - 1), "\n")

  # Print data rows
  for (i in seq_len(nrow(display_data))) {
    row_values <- as.character(display_data[i, ])

    # Format numeric values
    for (j in seq_along(row_values)) {
      if (col_names[j] %in% c("rlz", "rank")) {
        row_values[j] <- format(
          as.integer(display_data[i, j]),
          width = col_widths[j],
          justify = "right",
          big.mark = ","
        )
      } else {
        row_values[j] <- format(
          round(as.numeric(display_data[i, j]), 4),
          width = col_widths[j],
          justify = "right",
          nsmall = 4
        )
      }
    }

    cat(paste(row_values, collapse = " "), "\n")
  }

  cat(strrep("=", sum(col_widths) + length(col_widths) - 1), "\n")

  # Print summary statistics
  best_rlz <- fit_summary$rlz[1]
  worst_rlz <- fit_summary$rlz[nrow(fit_summary)]
  median_score <- median(fit_summary$overall_score, na.rm = TRUE)

  cat("\n")
  cat(" Summary:\n")
  cat("  - Best realization  : ", format(best_rlz, big.mark = ","), " (score = ",
      format(round(fit_summary$overall_score[1], 4), nsmall = 4), ")\n", sep = "")
  cat("  - Worst realization : ", format(worst_rlz, big.mark = ","), " (score = ",
      format(round(fit_summary$overall_score[nrow(fit_summary)], 4), nsmall = 4), ")\n", sep = "")
  cat("  - Median score      : ", format(round(median_score, 4), nsmall = 4), "\n", sep = "")
  cat("\n")

  invisible(fit_summary)
}

# ==============================================================================
# HELPERS
# ==============================================================================

#' Find full (365-day) years after leap-day removal and return longest contiguous block
#'
#' @param dates Date vector (leap days should already be removed).
#' @param year_start_month Integer 1-12. First month of the simulation year.
#'   When > 1, groups by water year via `compute_water_year()`.
#' @return List with a `years` integer vector. Empty if no full-year blocks exist.
#' @keywords internal
.get_full_year_run <- function(dates, year_start_month = 1L) {

  if (!inherits(dates, "Date")) stop("dates must be Date", call. = FALSE)

  if (year_start_month == 1L) {
    yrs <- .date_parts(dates)$year
  } else {
    yrs <- compute_water_year(dates, year_start_month)
  }

  tab <- dplyr::tibble(date = dates, year = yrs) %>%
    dplyr::count(.data$year, name = "n_days") %>%
    dplyr::filter(.data$n_days == 365) %>%
    dplyr::arrange(.data$year)

  if (nrow(tab) == 0) {
    return(list(years = integer(0)))
  }

  years_full <- tab$year
  # Build contiguous runs
  run_id <- cumsum(c(TRUE, diff(years_full) != 1L))
  runs <- split(years_full, run_id)

  # Take the longest run; if tie, take the first
  lens <- vapply(runs, length, integer(1))
  best <- runs[[which.max(lens)]]

  list(years = as.integer(best))
}

#' Row index selecting the rows of a shared date vector falling in given years
#'
#' Every grid within `daily_obs` (and within one realization of `daily_sim`)
#' shares a single date vector, so the row index is computed once here and
#' reused across grids rather than recomputing the year vector per grid. With
#' 25 grids and 3 realizations that is one call instead of 100.
#'
#' @param dates Date vector shared by every grid on this side.
#' @param years_keep Integer vector of years (calendar or water years) to retain.
#' @param year_start_month Integer 1-12. When > 1, uses water-year grouping.
#' @return Logical vector, length `length(dates)`.
#' @keywords internal
.year_keep_index <- function(dates, years_keep, year_start_month = 1L) {

  yrs <- if (year_start_month == 1L) {
    .date_parts(dates)$year
  } else {
    compute_water_year(dates, year_start_month)
  }
  yrs %in% years_keep
}

#' Standardize observed and simulated periods to complete years
#'
#' Keeps the longest contiguous block of full years on each side after leap-day
#' removal. When `year_start_month > 1`, water-year grouping is used.
#'
#' @param daily_obs List of observed data frames (one per grid).
#' @param daily_sim List of simulated realizations; each realization is a list of grids.
#' @param n_realizations Integer number of realizations.
#' @param year_start_month Integer 1-12. First month of the simulation year.
#' @return List with standardized `daily_obs`, `daily_sim`, and period bounds.
#' @keywords internal
.standardize_eval_periods <- function(daily_obs, daily_sim, n_realizations,
                                      year_start_month = 1L) {

  # 1) Remove leap days consistently (based on each series' date vector)
  #    Assumption: all grids share the same date vector within obs and within each realization.
  obs_dates <- daily_obs[[1]]$date
  sim_dates <- daily_sim[[1]][[1]]$date

  obs_leap <- find_leap_day_indices(obs_dates)
  sim_leap <- find_leap_day_indices(sim_dates)

  if (!is.null(obs_leap)) {
    daily_obs <- lapply(daily_obs, function(df) df[-obs_leap, , drop = FALSE])
    obs_dates <- daily_obs[[1]]$date
  }

  if (!is.null(sim_leap)) {
    daily_sim <- lapply(daily_sim, function(rlz) {
      lapply(rlz, function(df) df[-sim_leap, , drop = FALSE])
    })
    sim_dates <- daily_sim[[1]][[1]]$date
  }

  # 2) Identify longest contiguous full-year blocks (water-year-aware)
  obs_block <- .get_full_year_run(obs_dates, year_start_month = year_start_month)$years
  sim_block <- .get_full_year_run(sim_dates, year_start_month = year_start_month)$years

  if (length(obs_block) == 0) stop("Observed series has no complete 365-day years after leap-day removal.", call. = FALSE)
  if (length(sim_block) == 0) stop("Simulated series has no complete 365-day years after leap-day removal.", call. = FALSE)

  # 3) Apply year filtering (water-year-aware).
  #    The row index is identical for every grid on a side -- they share one
  #    date vector, which the leap-day removal in step 1 already relies on -- so
  #    derive it once per side instead of once per grid per realization.
  obs_keep <- .year_keep_index(obs_dates, obs_block, year_start_month)
  sim_keep <- .year_keep_index(sim_dates, sim_block, year_start_month)

  # Make the shared-date-vector assumption explicit: a grid of a different
  # length would be silently mis-subset by a shared index.
  .check_shared_length <- function(grids, n, what) {
    lens <- vapply(grids, nrow, integer(1))
    if (any(lens != n)) {
      stop("All ", what, " grids must share one date vector; found row counts ",
           paste(unique(lens), collapse = ", "), " against ", n, " dates.",
           call. = FALSE)
    }
  }
  .check_shared_length(daily_obs, length(obs_keep), "observed")
  for (i in seq_len(n_realizations)) {
    .check_shared_length(daily_sim[[i]], length(sim_keep), "simulated")
  }

  daily_obs2 <- lapply(daily_obs, function(df) df[obs_keep, , drop = FALSE])

  daily_sim2 <- lapply(seq_len(n_realizations), function(i) {
    lapply(daily_sim[[i]], function(df) df[sim_keep, , drop = FALSE])
  })

  list(
    daily_obs = daily_obs2,
    daily_sim = daily_sim2,
    obs_year_start = min(obs_block),
    obs_year_end = max(obs_block),
    sim_year_start = min(sim_block),
    sim_year_end = max(sim_block)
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

# Very wet days exceed this quantile of a grid cell's observed wet days.
.VERY_WET_QUANTILE <- 0.95

#' Summarize observed weather data
#' @keywords internal
.summarize_observed_data <- function(daily_obs, variables, grid_count,
                                     wet_quantile, extreme_quantile,
                                     year_start_month = 1L,
                                     wet_threshold = NULL) {

  his.date <- daily_obs[[1]]$date

  # Use water year for the 'year' column when year_start_month > 1;
  # 'mon' stays as calendar month (correct for monthly statistics).
  his.parts <- .date_parts(his.date)

  if (year_start_month == 1L) {
    yr_vec <- his.parts$year
  } else {
    yr_vec <- compute_water_year(his.date, year_start_month)
  }

  his.datemat <- dplyr::tibble(
    date = his.date,
    year = yr_vec,
    mon = his.parts$month,
    day = his.parts$day)

  his <- lapply(seq_len(grid_count), function(i) {
    df <- daily_obs[[i]][, variables, drop = FALSE]
    dplyr::bind_cols(his.datemat, df)
  }) %>%
    dplyr::bind_rows(.id = "id") %>%
    dplyr::mutate(id = as.integer(.data$id))

  mc_thresholds <- his %>%
    dplyr::group_by(.data$id, .data$mon) %>%
    dplyr::summarize(
      wet.th = {
        ppos <- .data$precip[is.finite(.data$precip) & .data$precip > 0]
        if (length(ppos) >= 5) stats::quantile(ppos, wet_quantile, names = FALSE, na.rm = TRUE) else 0
      },
      extreme.th = {
        ppos <- .data$precip[is.finite(.data$precip) & .data$precip > 0]
        if (length(ppos) >= 5) stats::quantile(ppos, extreme_quantile, names = FALSE, na.rm = TRUE) else 0
      },
      .groups = "drop")

  if (!is.null(wet_threshold)) mc_thresholds$wet.th <- wet_threshold

  # One limit per grid cell over the whole year: a limit per month would give
  # every month the same share of very wet days by construction.
  very_wet <- his %>%
    dplyr::left_join(mc_thresholds, by = c("id", "mon")) %>%
    dplyr::filter(.data$precip > pmax(.data$wet.th, 0)) %>%
    dplyr::group_by(.data$id) %>%
    dplyr::summarize(
      very_wet.th = stats::quantile(.data$precip, .VERY_WET_QUANTILE, names = FALSE),
      .groups = "drop")
  mc_thresholds <- dplyr::left_join(mc_thresholds, very_wet, by = "id")

  his.stats <- .compute_timeseries_stats(
    data = his,
    variables = variables,
    mc_thresholds = mc_thresholds
  )

  list(
    data = his,
    datemat = his.datemat,
    mc_thresholds = mc_thresholds,
    stats.season = his.stats$stats.season %>% dplyr::rename(Observed = "value"),
    stats.mon.aavg = his.stats$stats.mon.aavg %>% dplyr::rename(Observed = "value"),
    stats.annual.aavg = his.stats$stats.annual.aavg %>% dplyr::rename(Observed = "value"),
    wetdry = his.stats$wetdry %>% dplyr::rename(Observed = "value"),
    longest = his.stats$longest,
    cor = his.stats$cor %>% dplyr::rename(Observed = "value"),
    cor.cond = his.stats$cor.cond %>% dplyr::rename(Observed = "value")
  )
}

#' Summarize simulated weather data
#' @keywords internal
.summarize_simulated_data <- function(daily_sim, n_realizations, variables, mc_thresholds,
                                      year_start_month = 1L,
                                      parallel = FALSE, n_cores = NULL, seed = NULL) {

  sim.date <- daily_sim[[1]][[1]]$date

  sim.parts <- .date_parts(sim.date)

  if (year_start_month == 1L) {
    yr_vec <- sim.parts$year
  } else {
    yr_vec <- compute_water_year(sim.date, year_start_month)
  }

  sim.datemat <- dplyr::tibble(
    date = sim.date,
    year = yr_vec,
    mon = sim.parts$month,
    day = sim.parts$day
  )

  .summarize_one_realization <- function(i, daily_sim, variables, mc_thresholds, sim.datemat) {
    sim_i <- dplyr::bind_rows(daily_sim[[i]], .id = "id")
    sim_i <- dplyr::mutate(sim_i, id = as.integer(.data$id))
    sim_i <- dplyr::left_join(sim_i, sim.datemat, by = "date")

    .compute_timeseries_stats(
      data = sim_i,
      variables = variables,
      mc_thresholds = mc_thresholds
    )
  }

  n_cores_use <- n_cores
  if (is.null(n_cores_use)) {
    n_cores_use <- parallel::detectCores(logical = FALSE)
    if (!is.finite(n_cores_use) || n_cores_use < 1L) {
      n_cores_use <- 1L
    }
  }
  n_cores_use <- min(as.integer(n_cores_use), n_realizations)
  use_parallel <- isTRUE(parallel) && n_cores_use > 1L && n_realizations > 1L

  if (use_parallel) {
    cl <- parallel::makeCluster(n_cores_use)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(weathergenr)) })
    if (!is.null(seed)) {
      parallel::clusterSetRNGStream(cl, seed)
    }
    sim.stats.list <- parallel::parLapply(
      cl,
      seq_len(n_realizations),
      .summarize_one_realization,
      daily_sim = daily_sim,
      variables = variables,
      mc_thresholds = mc_thresholds,
      sim.datemat = sim.datemat
    )
  } else {
    sim.stats.list <- vector("list", n_realizations)
    for (i in seq_len(n_realizations)) {
      sim.stats.list[[i]] <- .summarize_one_realization(
        i = i,
        daily_sim = daily_sim,
        variables = variables,
        mc_thresholds = mc_thresholds,
        sim.datemat = sim.datemat
      )
    }
  }

  list(
    stats.season = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "stats.season"), .id = "rlz") %>%
      dplyr::mutate(id = as.numeric(.data$id)) %>%
      dplyr::rename(Simulated = "value"),

    stats.mon.aavg = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "stats.mon.aavg"), .id = "rlz") %>%
      dplyr::rename(Simulated = "value"),

    stats.annual.aavg = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "stats.annual.aavg"), .id = "rlz") %>%
      dplyr::mutate(year = .data$year - min(.data$year) + 1) %>%
      dplyr::rename(Simulated = "value"),

    cor = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "cor"), .id = "rlz") %>%
      dplyr::rename(Simulated = "value"),

    wetdry = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "wetdry"), .id = "rlz") %>%
      dplyr::mutate(id = as.numeric(.data$id)) %>%
      dplyr::rename(Simulated = "value"),

    longest = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "longest"), .id = "rlz"),

    cor.cond = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "cor.cond"), .id = "rlz") %>%
      dplyr::rename(Simulated = "value")
  )
}

#' Compute fit metrics for each realization
#'
#' Computes Mean Absolute Error (MAE) for all key metrics.
#' MAE measures the average magnitude of errors between simulated and observed values.
#' Lower MAE indicates better fit.
#'
#' @param obs_results Observed data results from .summarize_observed_data
#' @param sim_results Simulated data results from .summarize_simulated_data
#' @param variables Character vector of variable names
#'
#' @keywords internal
.summarize_realization_fit <- function(obs_results, sim_results, variables) {

  # --- 1. MAE for means (by variable, across all grid-months) ---
  # `stat` belongs in the join key: obs stats.season holds mean, sd AND skewness
  # rows per (id, mon, variable), so joining without it matched every simulated
  # mean against all three observed statistics and averaged the differences
  # together.
  mae_mean <- sim_results$stats.season %>%
    dplyr::filter(.data$stat == "mean") %>%
    dplyr::left_join(
      obs_results$stats.season %>%
        dplyr::select("id", "mon", "variable", "stat", Observed),
      by = c("id", "mon", "variable", "stat")
    ) %>%
    dplyr::group_by(.data$rlz, .data$variable) %>%
    dplyr::summarize(
      mae_mean = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(names_from = "variable", values_from = "mae_mean", names_prefix = "mae_mean_")

  # --- 2. MAE for SDs ---
  mae_sd <- sim_results$stats.season %>%
    dplyr::filter(.data$stat == "sd") %>%
    dplyr::left_join(
      obs_results$stats.season %>%
        dplyr::select("id", "mon", "variable", "stat", Observed),
      by = c("id", "mon", "variable", "stat")
    ) %>%
    dplyr::group_by(.data$rlz, .data$variable) %>%
    dplyr::summarize(
      mae_sd = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(names_from = "variable", values_from = "mae_sd", names_prefix = "mae_sd_")

  # --- 3. MAE for wet-day counts ---
  # Wet days only: dry days are the month length minus wet days, so their MAE
  # is the same number and a second column would weight wet-day frequency twice
  # in the overall score.
  # `type` belongs in the join key for the same reason: obs wetdry holds a
  # "days" and a "spells" row per (id, mon, stat).
  mae_wetdry_days <- sim_results$wetdry %>%
    dplyr::filter(.data$type == "days", .data$stat == "Wet") %>%
    dplyr::left_join(
      obs_results$wetdry %>% dplyr::select("id", "mon", "stat", "type", Observed),
      by = c("id", "mon", "stat", "type")
    ) %>%
    dplyr::group_by(.data$rlz, .data$stat) %>%
    dplyr::summarize(
      mae = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(names_from = "stat", values_from = "mae", names_prefix = "mae_days_")

  # --- 4. MAE for spell lengths ---
  mae_spells <- sim_results$wetdry %>%
    dplyr::filter(.data$type == "spells") %>%
    dplyr::left_join(
      obs_results$wetdry %>% dplyr::select("id", "mon", "stat", "type", Observed),
      by = c("id", "mon", "stat", "type")
    ) %>%
    dplyr::group_by(.data$rlz, .data$stat) %>%
    dplyr::summarize(
      mae = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(names_from = "stat", values_from = "mae", names_prefix = "mae_spell_")

  # --- 5. MAE for cross-grid correlations ---
  mae_cor_crossgrid <- sim_results$cor %>%
    dplyr::filter(.data$variable1 == .data$variable2, .data$id1 != .data$id2) %>%
    dplyr::left_join(
      obs_results$cor %>%
        dplyr::filter(.data$variable1 == .data$variable2, .data$id1 != .data$id2) %>%
        dplyr::select("id1", "variable1", "id2", "variable2", Observed),
      by = c("id1", "variable1", "id2", "variable2")
    ) %>%
    dplyr::group_by(.data$rlz) %>%
    dplyr::summarize(
      mae_cor_crossgrid = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    )

  # --- 6. MAE for inter-variable correlations ---
  mae_cor_intervariable <- sim_results$cor %>%
    dplyr::filter(.data$id1 == .data$id2, .data$variable1 != .data$variable2) %>%
    dplyr::left_join(
      obs_results$cor %>%
        dplyr::filter(.data$id1 == .data$id2, .data$variable1 != .data$variable2) %>%
        dplyr::select("id1", "variable1", "id2", "variable2", Observed),
      by = c("id1", "variable1", "id2", "variable2")
    ) %>%
    dplyr::group_by(.data$rlz) %>%
    dplyr::summarize(
      mae_cor_intervariable = mean(abs(.data$Simulated - .data$Observed), na.rm = TRUE),
      .groups = "drop"
    )

  # --- 7. Merge all metrics ---
  summary_df <- mae_mean %>%
    dplyr::left_join(mae_sd, by = "rlz") %>%
    dplyr::left_join(mae_wetdry_days, by = "rlz") %>%
    dplyr::left_join(mae_spells, by = "rlz") %>%
    dplyr::left_join(mae_cor_crossgrid, by = "rlz") %>%
    dplyr::left_join(mae_cor_intervariable, by = "rlz")

  # --- 8. Compute overall score (normalized, lower = better) ---
  # Normalize all MAE metrics to 0-1 scale for fair weighting when combining
  metric_cols <- setdiff(names(summary_df), "rlz")

  summary_df <- summary_df %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(metric_cols),
        ~ {
          rng <- range(.x, na.rm = TRUE)
          den <- rng[2] - rng[1]
          if (!is.finite(den) || den == 0) {
            # constant / all-NA column -> neutral 0 (won't affect means with na.rm=TRUE)
            return(rep(0, length(.x)))
          }
          (.x - rng[1]) / den
        },
        .names = "norm_{.col}"
      )
    )

  norm_cols <- grep("^norm_", names(summary_df), value = TRUE)

  summary_df <- summary_df %>%
    dplyr::mutate(
      overall_score = rowMeans(dplyr::across(dplyr::all_of(norm_cols)), na.rm = TRUE)
    ) %>%
    dplyr::select(-dplyr::all_of(norm_cols)) %>%
    dplyr::arrange(.data$overall_score) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>%
    dplyr::select("rlz", "rank", "overall_score", dplyr::everything())

  summary_df
}


#' Compute time series statistics
#'
#' @param data Data frame with daily values and a `date` column.
#' @param variables Character vector of variable names to summarize.
#' @param mc_thresholds Data frame of wet-day thresholds by grid and month.
#' @return List of seasonal, monthly, and annual stats plus wet/dry and correlation data.
#' @keywords internal
.compute_timeseries_stats <- function(data, variables, mc_thresholds) {

  stat_fns <- list(mean = mean, sd = stats::sd, skewness = e1071::skewness)
  year.num <- length(unique(data$year))

  stats.season <- .summarize_grouped_stats(
    df = data,
    variables = variables,
    group_vars = c("id", "mon"),
    stat_fns = stat_fns
  )

  stats.mon.aavg <- .summarize_grouped_stats(
    df = data,
    variables = variables,
    group_vars = c("year", "mon"),
    stat_fns = stat_fns
  )

  stats.annual.aavg <- .summarize_grouped_stats(
    df = data,
    variables = variables,
    group_vars = "year",
    stat_fns = stat_fns
  ) %>%
    dplyr::mutate(year = .data$year - min(.data$year) + 1)

  data_th <- dplyr::left_join(data, mc_thresholds, by = c("id", "mon"))

  spells <- .find_spells(data_th)
  longest <- spells %>%
    dplyr::group_by(.data$id, .data$year, stat = ifelse(.data$wet, "Wet", "Dry")) %>%
    dplyr::summarize(value = max(.data$n_days), .groups = "drop")

  wetdry <- data_th %>%
    dplyr::group_by(.data$id, .data$mon) %>%
    dplyr::summarize(
      Wet_days = {
        th <- .data$wet.th[1]
        # If threshold is 0 (fallback or quantile result), treat wet as strictly > 0
        if (!is.finite(th) || th <= 0) sum(.data$precip > 0, na.rm = TRUE) / year.num
        else sum(.data$precip > th, na.rm = TRUE) / year.num
      },
      Dry_days = {
        th <- .data$wet.th[1]
        if (!is.finite(th) || th <= 0) sum(.data$precip <= 0, na.rm = TRUE) / year.num
        else sum(.data$precip <= th, na.rm = TRUE) / year.num
      },
      # A grid cell without observed wet days has no limit, and no count.
      `Very wet_days` = if (is.na(.data$very_wet.th[1])) NA_real_ else
        sum(.data$precip > .data$very_wet.th, na.rm = TRUE) / year.num,
      .groups = "drop"
    ) %>%
    dplyr::left_join(.summarize_monthly_spells(spells), by = c("id", "mon")) %>%
    tidyr::pivot_longer(
      cols = c("Wet_days", "Dry_days", "Very wet_days", "Dry_spells", "Wet_spells"),
      names_to = "stat.full",
      values_to = "value"
    ) %>%
    tidyr::separate("stat.full", into = c("stat", "type"), sep = "_") %>%
    dplyr::mutate(variable = "precip", .after = "mon")


  cor.data <- .compute_anomaly_correlations(data, variables)

  cor.cond <- .compute_conditional_precip_correlations(
    data = data,
    variables = variables,
    mc_thresholds = mc_thresholds,
    wet_def = "monthly_quantile",
    use_anom = TRUE,
    use_log_precip_on_wet = TRUE,
    method = "pearson",
    min_pairs = 50
  )

  list(
    stats.season = stats.season,
    stats.mon.aavg = stats.mon.aavg,
    stats.annual.aavg = stats.annual.aavg,
    wetdry = wetdry,
    longest = longest,
    cor = cor.data,
    cor.cond = cor.cond
  )
}

#' Find the complete wet and dry spells of each grid cell
#'
#' Finds spells in the continuous daily series of each grid cell, so a spell can
#' cross month and year boundaries. Each day is classified with its own
#' threshold. Only complete spells count: both neighbouring days must be
#' observed and in the opposite state.
#'
#' @param data Data frame with one row per grid cell and day, and columns `id`,
#'   `date`, `year`, `mon`, `precip` and `wet.th` (the wet-day threshold).
#' @return Data frame with one row per spell: `id`, the `year` and `mon` it starts
#'   in, `wet`, and `n_days`, its length.
#' @keywords internal
.find_spells <- function(data) {

  data <- data[order(data$id, data$date), , drop = FALSE]
  n <- nrow(data)

  # Same fallback as the day counts: without a usable threshold, wet is > 0.
  threshold <- ifelse(is.finite(data$wet.th) & data$wet.th > 0, data$wet.th, 0)
  wet <- data$precip > threshold
  observed <- !is.na(wet)

  # A two-day step from the 28th to the 1st can only skip February 29.
  step <- as.numeric(diff(data$date))
  day <- .date_parts(data$date)$day
  leap_step <- step == 2 & day[-n] == 28L & day[-1] == 1L
  linked <- diff(data$id) == 0 & (step == 1 | leap_step) &
    observed[-n] & observed[-1]

  same_spell <- linked & wet[-n] == wet[-1]
  first <- which(c(TRUE, !same_spell))
  last <- which(c(!same_spell, TRUE))
  complete <- c(FALSE, linked)[first] & c(linked, FALSE)[last]
  first <- first[complete]
  last <- last[complete]

  dplyr::tibble(
    id = data$id[first],
    year = data$year[first],
    mon = data$mon[first],
    wet = wet[first],
    n_days = last - first + 1L
  )
}

#' Mean wet and dry spell lengths by start month
#'
#' @param spells Data frame returned by `.find_spells()`.
#' @return Data frame with `id`, `mon`, `Dry_spells` and `Wet_spells` (mean
#'   lengths in days, `NA` when no complete spell of that type starts in the
#'   month). Months without any complete spell have no row.
#' @keywords internal
.summarize_monthly_spells <- function(spells) {

  spells %>%
    dplyr::group_by(.data$id, .data$mon) %>%
    dplyr::summarize(
      Dry_spells = if (all(.data$wet)) NA_real_ else mean(.data$n_days[!.data$wet]),
      Wet_spells = if (any(.data$wet)) mean(.data$n_days[.data$wet]) else NA_real_,
      .groups = "drop"
    )
}

#' Summarize grouped statistics
#'
#' @param df Data frame to summarize.
#' @param variables Character vector of variables to summarize.
#' @param group_vars Character vector of grouping columns.
#' @param stat_fns Named list of summary functions.
#' @return Long-format data frame with `variable`, `stat`, and `value`.
#' @keywords internal
.summarize_grouped_stats <- function(df, variables, group_vars, stat_fns) {

  df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarize(
      dplyr::across(dplyr::all_of(variables), stat_fns, .names = "{.col}:{.fn}"),
      .groups = "drop"
    ) %>%
    tidyr::pivot_longer(
      cols = -dplyr::all_of(group_vars),
      names_to = "variable",
      values_to = "value"
    ) %>%
    tidyr::separate("variable", into = c("variable", "stat"), sep = ":") %>%
    dplyr::mutate(
      stat = factor(.data$stat, levels = names(stat_fns)),
      variable = as.character(.data$variable)
    )
}

#' Compute correlation matrix on monthly anomalies
#'
#' @param data Data frame with `date`, `id`, and variables.
#' @param variables Character vector of variable names to correlate.
#' @return Long-format data frame of upper-triangle pairwise correlations.
#' @keywords internal
.compute_anomaly_correlations <- function(data, variables) {

  dat2 <- data %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(variables),
      names_to = "variable",
      values_to = "value"
    ) %>%
    dplyr::group_by(.data$id, .data$mon, .data$variable) %>%
    dplyr::mutate(value = value - mean(value, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    tidyr::unite("id.variable", "id", "variable", sep = ":") %>%
    dplyr::select("date", "id.variable", "value") %>%
    tidyr::pivot_wider(names_from = "id.variable", values_from = "value") %>%
    dplyr::arrange(.data$date)

  mat <- as.matrix(dat2 %>% dplyr::select(-"date"))
  cmat <- stats::cor(mat, use = "pairwise.complete.obs", method = "pearson")

  tri <- upper.tri(cmat, diag = FALSE)

  dplyr::tibble(
    id.variable1 = colnames(cmat)[row(cmat)[tri]],
    id.variable2 = colnames(cmat)[col(cmat)[tri]],
    value = cmat[tri]
  ) %>%
    tidyr::separate("id.variable1", c("id1", "variable1"), sep = ":") %>%
    tidyr::separate("id.variable2", c("id2", "variable2"), sep = ":")
}

#' Conditional precip-X correlations within each grid
#'
#' Days are split into wet and dry on their actual precipitation. Monthly means
#' are then subtracted within the days of each regime, so a correlation reflects
#' day-to-day departures and not the seasonal cycle of that regime.
#'
#' @param data Data frame with daily values and `date`/`id` columns.
#' @param variables Character vector of variable names (must include `"precip"`).
#' @param mc_thresholds Optional wet-day thresholds (required for `wet_def = "monthly_quantile"`).
#' @param wet_def Wet-day definition: `"gt0"` or `"monthly_quantile"`.
#' @param use_anom Logical; subtract the monthly means of the regime's days before correlation.
#' @param use_log_precip_on_wet Logical; apply `log1p` to precip on wet days.
#' @param method Correlation method passed to `stats::cor`.
#' @param min_pairs Minimum number of paired values required to report a correlation.
#' @return Data frame of conditional correlations by grid, regime, and variable.
#' @keywords internal
.compute_conditional_precip_correlations <- function(data,
                                                     variables,
                                                     mc_thresholds = NULL,
                                                     wet_def = c("gt0", "monthly_quantile"),
                                                     use_anom = TRUE,
                                                     use_log_precip_on_wet = TRUE,
                                                     method = "pearson",
                                                     min_pairs = 50) {

  wet_def <- match.arg(wet_def)

  # keep only variables we actually have
  if (!("precip" %in% variables)) stop("variables must include 'precip'", call. = FALSE)
  targets <- setdiff(variables, "precip")
  if (length(targets) == 0) {
    return(dplyr::tibble(
      id1 = integer(), variable1 = character(),
      id2 = integer(), variable2 = character(),
      regime = character(), transform = character(),
      value = numeric(), n = integer()
    ))
  }

  # The per-cell block below reads the threshold from df_id$wet.th.
  if (wet_def == "monthly_quantile") {
    if (is.null(mc_thresholds)) stop("mc_thresholds required when wet_def='monthly_quantile'", call. = FALSE)
    data <- data %>% dplyr::left_join(mc_thresholds, by = c("id", "mon"))
  }

  by_id <- split(data, data$id)

  out2 <- lapply(by_id, function(df_id) {

    # As for the day counts: without a usable threshold, a day is wet above 0.
    threshold <- if (wet_def == "monthly_quantile") {
      ifelse(is.finite(df_id$wet.th) & df_id$wet.th > 0, df_id$wet.th, 0)
    } else {
      0
    }
    wet_flag <- !is.na(df_id$precip) & df_id$precip > threshold
    dry_flag <- !wet_flag & !is.na(df_id$precip)

    anomaly <- function(x, keep) {
      x <- x[keep]
      if (!use_anom) return(x)
      x - stats::ave(x, df_id$mon[keep], FUN = function(v) mean(v, na.rm = TRUE))
    }

    .safe_cor <- function(x, y) {
      ok <- is.finite(x) & is.finite(y)
      n <- sum(ok)
      # A constant series, such as dry days without any rain, has no correlation.
      if (n < min_pairs || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
        return(c(value = NA_real_, n = n))
      }
      c(value = stats::cor(x[ok], y[ok], method = method), n = n)
    }

    lapply(targets, function(v) {

      regime_cor <- function(precip, keep) {
        .safe_cor(anomaly(precip, keep), anomaly(df_id[[v]], keep))
      }
      res_all <- regime_cor(df_id$precip, rep(TRUE, nrow(df_id)))
      p_wet <- if (use_log_precip_on_wet) log1p(pmax(df_id$precip, 0)) else df_id$precip
      tr_wet <- if (use_log_precip_on_wet) "log1p_precip" else "precip"
      res_wet <- regime_cor(p_wet, wet_flag)
      res_dry <- regime_cor(df_id$precip, dry_flag)

      dplyr::tibble(
        id1 = df_id$id[1],
        variable1 = "precip",
        id2 = df_id$id[1],
        variable2 = v,
        regime = c("all", "wet", "dry"),
        transform = c("precip", tr_wet, "precip"),
        value = c(res_all["value"], res_wet["value"], res_dry["value"]),
        n = c(as.integer(res_all["n"]), as.integer(res_wet["n"]), as.integer(res_dry["n"]))
      )
    }) %>% dplyr::bind_rows()

  }) %>% dplyr::bind_rows()

  out2
}


#' Filter correlations by type (cross-grid or inter-variable)
#'
#' @param cor_data Data frame of correlations.
#' @param same_var Logical; require same-variable pairs.
#' @param same_id Logical; require same-grid pairs.
#' @param allowed_pairs Character vector of allowed pair keys.
#' @param pair_type `"id"` for grid pairs or `"variable"` for variable pairs.
#' @return Filtered data frame of correlations.
#' @keywords internal
.filter_correlation_pairs <- function(cor_data, same_var, same_id, allowed_pairs, pair_type) {

  result <- cor_data %>%
    dplyr::filter(
      (.data$variable1 == .data$variable2) == same_var,
      (.data$id1 == .data$id2) == same_id
    )

  if (pair_type == "id") {
    result <- result %>%
      dplyr::mutate(
        pair = paste(pmin(.data$id1, .data$id2), pmax(.data$id1, .data$id2), sep = ":")
      ) %>%
      dplyr::filter(.data$pair %in% allowed_pairs) %>%
      dplyr::select(-"pair")

  } else if (pair_type == "variable") {
    result <- result %>%
      dplyr::mutate(
        pair = paste(pmin(.data$variable1, .data$variable2),
                     pmax(.data$variable1, .data$variable2), sep = ":"),
        variable = .data$pair
      ) %>%
      dplyr::filter(.data$pair %in% allowed_pairs) %>%
      dplyr::select(-"pair")
  }

  result
}

#' Build data for plotting
#'
#' @param obs_results Output from `.summarize_observed_data()`.
#' @param sim_results Output from `.summarize_simulated_data()`.
#' @param variables Character vector of variable names.
#' @return List of standardized data frames for diagnostic plots.
#' @keywords internal
.build_plot_data <- function(obs_results, sim_results, variables) {

  # Define statistical functions for reference
  stat_fns <- list(mean = mean, sd = stats::sd, skewness = e1071::skewness)

  # Merge seasonal statistics
  daily.stats.season <- sim_results$stats.season %>%
    dplyr::left_join(
      obs_results$stats.season,
      by = c("id", "mon", "variable", "stat")
    ) %>%
    dplyr::mutate(
      variable = factor(.data$variable),
      stat = factor(.data$stat, levels = names(stat_fns))
    )

  # Merge correlations (unconditional anomalies)
  stats.allcor <- sim_results$cor %>%
    dplyr::left_join(
      obs_results$cor,
      by = c("id1", "variable1", "id2", "variable2")
    )

  # Merge conditional precip correlations (within-grid; new)
  stats.allcor.cond <- sim_results$cor.cond %>%
    dplyr::left_join(
      obs_results$cor.cond,
      by = c("id1", "variable1", "id2", "variable2", "regime", "transform"),
      suffix = c("_sim", "_obs")
    )

  # ---------------------------------------------------------------------------
  # Robust ID + variable pairing without assuming ids are 1..n
  # ---------------------------------------------------------------------------

  # Prefer IDs from the observed long data if available; otherwise infer from correlations
  ids_from_obs <- NULL
  if (!is.null(obs_results$data) && "id" %in% names(obs_results$data)) {
    ids_from_obs <- sort(unique(obs_results$data$id))
  }

  ids_from_cor <- NULL
  if (nrow(stats.allcor) > 0) {
    ids_from_cor <- sort(unique(c(stats.allcor$id1, stats.allcor$id2)))
  }

  ids <- ids_from_obs
  if (is.null(ids) || length(ids) == 0) ids <- ids_from_cor
  if (is.null(ids) || length(ids) < 2) {
    # no meaningful cross-grid pairs can be formed
    ids <- unique(ids)
  }

  # Allowed grid-pair keys (order-invariant)
  id_pairs_allowed <- character(0)
  if (!is.null(ids) && length(ids) >= 2) {
    id_pairs_allowed <- apply(utils::combn(ids, 2), 2, function(x) paste(x[1], x[2], sep = ":"))
  }

  # Allowed variable-pair keys (order-invariant)
  vars_use <- unique(as.character(variables))
  var_pairs_allowed <- character(0)
  if (length(vars_use) >= 2) {
    var_pairs_allowed <- apply(utils::combn(sort(vars_use), 2), 2, function(x) paste(x[1], x[2], sep = ":"))
  }

  # ---------------------------------------------------------------------------
  # Cross-grid correlations: same variable, different grids
  # ---------------------------------------------------------------------------

  stats.crosscor <- .filter_correlation_pairs(
    cor_data = stats.allcor,
    same_var = TRUE,
    same_id = FALSE,
    allowed_pairs = id_pairs_allowed,
    pair_type = "id"
  )

  # ---------------------------------------------------------------------------
  # Inter-variable correlations: same grid, different variables
  # ---------------------------------------------------------------------------

  stats.intercor <- .filter_correlation_pairs(
    cor_data = stats.allcor,
    same_var = FALSE,
    same_id = TRUE,
    allowed_pairs = var_pairs_allowed,
    pair_type = "variable"
  )

  # ---------------------------------------------------------------------------
  # Wet/dry statistics
  # ---------------------------------------------------------------------------

  stats.wetdry <- sim_results$wetdry %>%
    dplyr::left_join(
      obs_results$wetdry,
      by = c("id", "mon", "variable", "stat", "type")
    ) %>%
    dplyr::bind_rows(.rank_longest_spells(sim_results$longest, obs_results$longest)) %>%
    dplyr::mutate(stat = factor(.data$stat, levels = c("Dry", "Wet", "Very wet")))

  list(
    daily_stats_season = daily.stats.season,
    stats_mon_aavg_sim = sim_results$stats.mon.aavg,
    stats_mon_aavg_obs = obs_results$stats.mon.aavg,
    stats_annual_aavg_sim = sim_results$stats.annual.aavg,
    stats_annual_aavg_obs = obs_results$stats.annual.aavg,
    stats_crosscor = stats.crosscor,
    stats_intercor = stats.intercor,
    stats_wetdry = stats.wetdry,
    stats_precip_cor_cond = stats.allcor.cond
  )
}


#' Pair the longest spells of observed and simulated years by rank
#'
#' @param sim,obs Data frames with `id`, `year`, `stat` and `value`, the longest
#'   spell that starts in the year; `sim` also has `rlz`.
#' @return Data frame with `rlz`, `id`, `variable`, `stat`, `type`
#'   (`"longest"`), `rank`, `Simulated` and `Observed`, or `NULL` without spells.
#' @keywords internal
.rank_longest_spells <- function(sim, obs) {

  if (is.null(sim) || is.null(obs) || nrow(sim) == 0L || nrow(obs) == 0L) return(NULL)
  n_years <- length(unique(obs$year))
  # Probabilities rather than sorted values, so that a simulation with another
  # number of years stays comparable.
  ranked <- function(x) {
    x %>%
      dplyr::group_by(dplyr::across(dplyr::any_of(c("rlz", "id", "stat")))) %>%
      dplyr::group_modify(~ dplyr::tibble(
        rank = seq_len(n_years),
        value = stats::quantile(.x$value, (seq_len(n_years) - 0.5) / n_years,
                                type = 5, names = FALSE)
      )) %>%
      dplyr::ungroup()
  }
  dplyr::inner_join(
    dplyr::rename(ranked(sim), Simulated = "value"),
    dplyr::rename(ranked(obs), Observed = "value"),
    by = c("id", "stat", "rank")
  ) %>%
    dplyr::mutate(variable = "precip", type = "longest")
}

#' Prepare Generator Output for Evaluation
#'
#' @description
#' Transforms the output from \code{\link{generate_weather}} into the format
#' required by \code{\link{evaluate_weather_generator}}. This helper function
#' handles the date resampling, complete-year filtering, and data extraction
#' that is typically needed between generation and evaluation steps.
#'
#' @details
#' The function performs the following transformations:
#' \enumerate{
#'   \item Maps resampled dates back to row indices in the original observations
#'   \item Filters the simulation period to complete years only (>= 365 days)
#'   \item Extracts the specified variables from observed data using resampled indices
#'   \item Formats both simulated and observed data as required by the evaluator
#' }
#'
#' Complete years are identified by calendar-year or water-year boundaries
#' depending on \code{year_start_month}.
#'
#' @param gen_output List returned by \code{\link{generate_weather}}, containing
#'   \code{resampled} (tibble of resampled observation dates per realization)
#'   and \code{dates} (vector of simulated dates).
#' @param obs_data Named list of data frames from \code{\link{read_netcdf}$data},
#'   one per grid cell. Each data frame must contain columns for all variables.
#' @param obs_dates Date vector corresponding to rows in each \code{obs_data}
#'   element. Typically from \code{read_netcdf()$date}.
#' @param grid_ids Character or integer vector of grid cell identifiers to
#'   include in the evaluation. Must match names or indices in \code{obs_data}.
#' @param variables Character vector of variable names to extract
#'   (e.g., \code{c("precip", "temp")}).
#' @param year_start_month Integer in 1:12. First month of the simulation year.
#'   When > 1, complete years are identified using water-year boundaries
#'   (via \code{compute_water_year()}) instead of calendar-year boundaries.
#'   Default is 1 (calendar year).
#' @param min_days_per_year Integer. Minimum number of days required to consider
#'   a year complete. Default is 365. Use 360 for 360-day calendars.
#' @param verbose Logical. If \code{TRUE}, prints progress messages to console
#'   via the internal \code{.log()} function. Default is \code{TRUE}.
#'
#' @return A list with two elements:
#' \describe{
#'   \item{sim_data}{List of length \code{n_realizations}. Each element is a
#'     list of data frames (one per grid cell) with columns \code{date} followed
#'     by the requested \code{variables}.}
#'   \item{obs_data}{List of data frames (one per grid cell) with columns
#'     \code{date} followed by the requested \code{variables}.}
#' }
#'
#' @examples
#' \dontrun{
#' # After running generate_weather()
#' ncdata <- read_netcdf("climate_data.nc")
#' gen_output <- generate_weather(
#'   obs_data = ncdata$data,
#'   obs_grid = ncdata$grid,
#'   obs_dates = ncdata$date,
#'   ...
#' )
#'
#' # Prepare data for evaluation
#' eval_data <- prepare_evaluation_data(
#'   gen_output = gen_output,
#'   obs_data   = ncdata$data,
#'   obs_dates  = ncdata$date,
#'   grid_ids   = ncdata$grid$id,
#'   variables  = c("precip", "temp")
#' )
#'
#' # Run evaluation
#' results <- evaluate_weather_generator(
#'   daily_sim = eval_data$sim_data,
#'   daily_obs = eval_data$obs_data,
#'   ...
#' )
#' }
#'
#' @seealso \code{\link{generate_weather}}, \code{\link{evaluate_weather_generator}}
#' @export
prepare_evaluation_data <- function(gen_output,
                                    obs_data,
                                    obs_dates,
                                    grid_ids,
                                    variables,
                                    year_start_month = 1L,
                                    min_days_per_year = 365L,
                                    verbose = TRUE) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (!is.list(gen_output) ||
      !all(c("resampled", "dates") %in% names(gen_output))) {
    stop("'gen_output' must be output from generate_weather() with ",
         "'resampled' and 'dates' elements.", call. = FALSE)
  }

  if (!is.list(obs_data) || length(obs_data) == 0L) {
    stop("'obs_data' must be a non-empty list of data frames.", call. = FALSE)
  }

  if (!inherits(obs_dates, "Date")) {
    stop("'obs_dates' must be a Date vector.", call. = FALSE)
  }

  if (length(obs_dates) != nrow(obs_data[[1]])) {
    stop("'obs_dates' length must match number of rows in obs_data elements.",
         call. = FALSE)
  }

  if (!is.character(variables) || length(variables) == 0L) {
    stop("'variables' must be a non-empty character vector.", call. = FALSE)
  }

  missing_vars <- setdiff(variables, names(obs_data[[1]]))
  if (length(missing_vars) > 0L) {
    stop("Variables not found in obs_data: ",
         paste(missing_vars, collapse = ", "), call. = FALSE)
  }

  if (!all(grid_ids %in% names(obs_data)) &&
      !all(grid_ids %in% seq_along(obs_data))) {
    stop("'grid_ids' must match names or indices of obs_data.", call. = FALSE)
  }

  min_days_per_year <- as.integer(min_days_per_year)
  if (is.na(min_days_per_year) || min_days_per_year < 1L) {
    stop("'min_days_per_year' must be a positive integer.", call. = FALSE)
  }

  if (!is.numeric(year_start_month) || length(year_start_month) != 1L ||
      is.na(year_start_month) || !year_start_month %in% 1:12) {
    stop("'year_start_month' must be an integer between 1 and 12.", call. = FALSE)
  }
  year_start_month <- as.integer(year_start_month)

  if (!is.logical(verbose) || length(verbose) != 1L) {
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Extract dimensions
  # ---------------------------------------------------------------------------
  .log("Preparing evaluation data", tag = "EVAL", verbose = verbose)

  n_realizations <- ncol(gen_output$resampled)
  sim_dates      <- gen_output$dates

  if (n_realizations == 0L) {
    stop("gen_output$resampled has no columns (realizations).", call. = FALSE)
  }

  n_grids <- length(grid_ids)  # nolint: object_usage_linter. used in a .log() glue string
  n_vars  <- length(variables)  # nolint: object_usage_linter. used in a .log() glue string

  .log(
    "Configuration: {n_realizations} realizations, {n_grids} grids, {n_vars} variables",
    tag = "EVAL",
    verbose = verbose
  )

  # ---------------------------------------------------------------------------
  # Build resampling index matrix
  # ---------------------------------------------------------------------------
  .log("Building resampling index matrix", tag = "EVAL", verbose = verbose)

  # Maps each simulated day to its corresponding row in obs_data
  day_order <- vapply(
    seq_len(n_realizations),
    function(n) match(gen_output$resampled[[n]], obs_dates),
    integer(length(sim_dates))
  )

  # Check for unmatched dates
  if (anyNA(day_order)) {
    n_missing <- sum(is.na(day_order))
    warning("Could not match ", n_missing, " resampled dates to obs_dates. ",
            "These rows will contain NA values.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Identify complete years (water-year-aware when year_start_month > 1)
  # ---------------------------------------------------------------------------
  .log("Identifying complete years (min {min_days_per_year} days)", tag = "EVAL", verbose = verbose)

  if (year_start_month == 1L) {
    sim_years <- .date_parts(sim_dates)$year
  } else {
    sim_years <- compute_water_year(sim_dates, year_start_month)
  }
  year_counts <- table(sim_years)
  complete_years <- as.integer(names(year_counts)[year_counts >= min_days_per_year])

  if (length(complete_years) == 0L) {
    stop("No complete years found in simulation period (min_days = ",
         min_days_per_year, ").", call. = FALSE)
  }

  complete_year_idx <- which(sim_years %in% complete_years)

  .log(
    "Found {length(complete_years)} complete years: {min(complete_years)}-{max(complete_years)}",
    tag = "EVAL",
    verbose = verbose
  )

  # ---------------------------------------------------------------------------
  # Extract simulated data
  # ---------------------------------------------------------------------------
  .log("Extracting simulated data for {n_realizations} realizations", tag = "EVAL", verbose = verbose)

  sim_data <- vector("list", n_realizations)

  for (n in seq_len(n_realizations)) {
    sim_data[[n]] <- lapply(obs_data[grid_ids], function(grid_df) {
      # Reorder observations according to resampled dates
      resampled_df <- grid_df[day_order[, n], variables, drop = FALSE]

      # Add date column and filter to complete years
      resampled_df$date <- sim_dates
      resampled_df <- resampled_df[complete_year_idx, c("date", variables)]

      # Reset row names for cleaner output
      rownames(resampled_df) <- NULL
      resampled_df
    })
  }

  # ---------------------------------------------------------------------------
  # Extract observed data
  # ---------------------------------------------------------------------------
  .log("Extracting observed data for {n_grids} grid cells", tag = "EVAL", verbose = verbose)

  obs_data_eval <- lapply(obs_data[grid_ids], function(grid_df) {
    out <- grid_df[, variables, drop = FALSE]
    out$date <- obs_dates
    out <- out[, c("date", variables)]
    rownames(out) <- NULL
    out
  })

  # ---------------------------------------------------------------------------
  # Return formatted output
  # ---------------------------------------------------------------------------
  .log("Evaluation data preparation complete", tag = "EVAL", verbose = verbose)

  list(
    sim_data = sim_data,
    obs_data = obs_data_eval
  )
}
