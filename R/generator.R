#' Generate Synthetic Gridded Daily Weather Series
#'
#' @description
#' Generates stochastic gridded daily weather by coupling an annual-scale
#' low-frequency generator with daily-scale resampling and persistence logic.
#' The workflow combines:
#' \itemize{
#'   \item principal components of annual \code{warm_var} over the grid cells,
#'     and Wavelet Autoregressive Modeling (WARM) of each leading component to
#'     simulate low-frequency variability,
#'   \item annual K-nearest-neighbor (KNN) matching to select historical analogue years,
#'   \item a three-state (dry, wet, extreme) daily Markov chain to control spell persistence,
#'   \item daily KNN resampling of precipitation and temperature anomalies.
#' }
#'
#' The simulation-year definition is inferred from \code{year_start_month}:
#' \itemize{
#'   \item \code{year_start_month == 1}: calendar-year simulation,
#'   \item \code{year_start_month != 1}: water-year simulation starting in \code{year_start_month}.
#' }
#'
#' @details
#' \strong{Calendar handling (robust Gregorian input):}
#' Inputs may be on the Gregorian calendar and may include Feb 29. Internally,
#' the function enforces a 365-day calendar by removing Feb 29 from \code{obs_dates}
#' and dropping the corresponding rows from every element of \code{obs_data}.
#' All downstream processing and outputs therefore use a 365-day calendar.
#'
#' \strong{Workflow:}
#' \enumerate{
#'   \item \strong{Historical preprocessing:} Enforce a 365-day calendar, compute
#'     calendar/water-year indices, and build a historical dates table used for
#'     KNN matching and Markov chain sequencing.
#'   \item \strong{Annual WARM simulation:} Aggregate \code{warm_var} to annual
#'     means per grid cell (by water year if applicable), standardize each cell,
#'     and take the leading \code{n_components} principal components. For each
#'     component, run the wavelet analysis, simulate candidate annual traces via
#'     \code{\link{simulate_warm}}, and subset traces using
#'     \code{\link{filter_warm_pool}}. The components are simulated independently.
#'   \item \strong{Analogue years:} For each simulated year, select the observed
#'     years whose component scores are closest over all components. Components
#'     keep their variance, so the leading ones count most.
#'   \item \strong{Daily disaggregation:} For each realization, call
#'     \code{\link{resample_weather_dates}} to generate a simulated sequence of
#'     historical analogue dates (in the internal 365-day calendar).
#'   \item \strong{Output construction:} Map resampled internal dates back to
#'     historical observation dates (\code{dateo}) and return simulated dates.
#' }
#'
#' \strong{Principal components of the annual field:}
#' Steinschneider & Brown (2013) simulate one annual series, the area average.
#' It can't tell a year that is wet in one part of the domain from a year that is
#' wet in another. Several components keep such differences. The first component is
#' close to the area average; on a domain of a few neighbouring cells it explains
#' nearly all variance, and further components change little there. Three
#' components are the default: tests on eight climates and grids of 5 x 5 to
#' 15 x 15 cells needed at least two, and more than three gave no further gain.
#'
#' \strong{WARM, and how it relates to Steinschneider & Brown (2013):}
#' The annual generator follows the wavelet autoregressive model (WARM) of
#' Kwon et al. (2007), as adopted by Steinschneider & Brown (2013), but differs
#' in the decomposition and in component selection. Both differences are
#' deliberate; neither is a partial implementation.
#'
#' In the original, a continuous wavelet transform (CWT) decomposes the annual
#' series, the scales whose global wavelet power exceeds a red-noise
#' significance level are retained as low-frequency signals, and the model is an
#' autoregression per retained signal \emph{plus} an autoregression on the
#' residual. Nothing is discarded: what is not retained becomes the residual
#' term. Steinschneider & Brown's own application retained a single signal.
#'
#' This package decomposes with a MODWT multiresolution analysis instead. That
#' basis is exactly additive -- the detail bands and the smooth sum back to the
#' input, with reconstruction error at machine precision -- so there is no
#' residual left over to model separately, and every component is fitted with an
#' ARMA. On a 20-year annual series the decomposition yields two components,
#' \code{D1} and \code{S1}, so the fitted structure reduces to the same shape as
#' the original with one retained signal. That is a consequence of how few
#' levels a short record supports, not a correspondence between a MODWT band and
#' the residual term: a longer record yields \code{D1}, \code{D2}, \code{S2} and
#' no band plays that role.
#'
#' Significance is therefore \emph{not} used to select components, for two
#' reasons. There is no residual term to relegate a non-significant band to, so
#' dropping one would discard variance rather than reclassify it -- in the area
#' average of the packaged example \code{D1} carries about a fifth of the total. And on records of
#' this length the CWT global-power test against a red-noise background detects
#' nothing at any conventional level, so a selection rule would either never
#' fire or would collapse the model to a single ARMA on the whole series,
#' discarding the scale structure the method exists to represent.
#'
#' Note that MODWT MRA components are additive but not orthogonal, so their
#' variances do not sum to the total; on the packaged example the cross-covariance
#' accounts for about a fifth. \code{\link{simulate_warm}} corrects for this when
#' recombining simulated components.
#'
#' Daily disaggregation currently requires \code{vars} to include
#' \code{"precip"} and \code{"temp"}, which are used as precipitation and
#' temperature drivers in KNN + Markov resampling.
#'
#' @references
#' Kwon, H.-H., Lall, U., & Khalil, A. F. (2007). Stochastic simulation model
#' for nonstationary time series using an autoregressive wavelet decomposition:
#' Applications to rainfall and temperature. \emph{Water Resources Research},
#' 43(5), W05407. \doi{10.1029/2006WR005258}
#'
#' Steinschneider, S., & Brown, C. (2013). A semiparametric multivariate,
#' multisite weather generator with low-frequency variability for use in climate
#' risk assessments. \emph{Water Resources Research}, 49(11), 7205-7220.
#' \doi{10.1002/wrcr.20528}
#'
#' @param obs_data Named list of data.frames (one per grid cell) with observed
#'   daily weather. Each data.frame must have one row per day corresponding to
#'   \code{obs_dates}, and columns for all \code{vars}.
#' @param obs_grid Data.frame describing grid cells. Must contain columns
#'   \code{xind}, \code{yind}, \code{x}, \code{y}. If \code{id} is missing, it is
#'   created as a sequential index.
#' @param obs_dates Vector of class \code{Date} corresponding to rows of each
#'   \code{obs_data[[i]]}. May include Feb 29; Feb 29 is removed internally along
#'   with the corresponding rows in \code{obs_data}.
#' @param vars Character vector of daily variables to simulate
#'   (e.g., \code{c("precip","temp")}).
#' @param n_years Integer number of years to simulate. If \code{NULL}, defaults
#'   to the number of complete historical simulation-years available after
#'   enforcing the 365-day calendar and restricting to the longest contiguous
#'   block of complete years.
#' @param start_year Integer first simulation year (calendar year if
#'   \code{year_start_month == 1}, otherwise first water year label).
#' @param year_start_month Integer in \code{1:12}. First month of the simulation year.
#'   Use \code{1} for calendar years; use \code{10} for Oct--Sep water years, etc.
#' @param n_realizations Integer number of realizations to generate.
#' @param warm_var Character name of the annual driver variable used in WARM.
#'   Must be present in \code{vars}.
#' @param warm_signif Numeric in (0,1). Significance level for the wavelet
#'   spectrum tests, against a red-noise background.
#'
#'   It does \strong{not} select which wavelet components are simulated: every
#'   MODWT MRA component is modelled, significant or not. See the WARM section of
#'   \emph{Details}. Its two live effects are:
#'   \itemize{
#'     \item the threshold above which an observed spectral peak counts as
#'       significant in \code{\link{filter_warm_pool}}, and therefore must be
#'       reproduced by a candidate trace to pass the \code{wavelet} criterion;
#'     \item raising the MODWT level count when the continuous wavelet transform
#'       finds a significant period. On records of 20-40 years this test rarely
#'       fires, so in practice the level count is set by series length alone.
#'   }
#' @param warm_pool_size Integer number of candidate annual traces to generate
#'   before filtering down to \code{n_realizations}.
#' @param warm_filter_bounds Named list of filtering thresholds and relaxation controls
#'   forwarded to \code{\link{filter_warm_pool}} as \code{filter_bounds}. Any entry
#'   overrides internal defaults. Uses snake_case keys (e.g. \code{tail_low_p}).
#' @param relax_order Character vector giving the order in which WARM filtering
#'   criteria are relaxed, forwarded to \code{\link{filter_warm_pool}} under the
#'   same name.
#'   Must contain each of \code{c("mean","sd","tail_low","tail_high","wavelet")} exactly once.
#'   Filters are relaxed iteratively by loosening the currently most restrictive criterion
#'   (lowest pass rate), subject to this ordering.
#' @param relax_priority Deprecated. The former name of \code{relax_order}.
#'   Supplying it still works but warns; supplying both is an error. Renamed in
#'   2.0.0 so this argument and the \code{\link{filter_warm_pool}} argument it is
#'   forwarded to share one name.
#' @param annual_knn_n Deprecated and ignored, with a warning when supplied. The
#'   annual KNN step now gives each of the nearest observed years its exact
#'   weight instead of drawing years at random; see
#'   \code{\link{resample_weather_dates}}.
#' @param wet_q Numeric in (0,1). Wet-day threshold quantile used in the daily
#'   Markov chain classification.
#' @param extreme_q Numeric in (0,1). Extreme-day threshold quantile used in the
#'   daily Markov chain classification. Must be greater than \code{wet_q}.
#' @param dry_spell_factor Numeric length-12 vector. Per-month multiplier on the
#'   \strong{mean dry spell length}: 1.5 makes dry spells half again as long,
#'   2 doubles them. 1 (the default) leaves the month untouched.
#' @param wet_spell_factor Numeric length-12 vector. The same, for mean wet spell
#'   length, where a wet spell is an unbroken run of wet or extreme days.
#'
#'   Note these are not independent of wet-day frequency: in a Markov chain,
#'   time spent dry and time spent wet must trade off, so lengthening dry spells
#'   alone lowers the wet-day fraction (on the packaged example, a
#'   \code{dry_spell_factor} of 2 lowers it by about 14 percent), and with it
#'   mean precipitation. That is a property of the chain rather than an artefact,
#'   and nothing later in the generator corrects it. Adjust both factors together
#'   to lengthen spells while holding the wet-day fraction roughly fixed.
#'
#'   Both factors act on the spells of the area average, as classified by
#'   \code{wet_q}. Spells in single grid cells change by less, and by less again
#'   on larger domains.
#' @param out_dir Character directory for diagnostics and CSV outputs. The
#'   directory is created if it does not exist.
#' @param seed Optional integer seed for reproducibility. Used to initialize
#'   RNG streams for annual (WARM) and daily resampling components.
#' @param parallel Logical; if \code{TRUE}, run the daily disaggregation across
#'   realizations in parallel using a PSOCK cluster, and the wavelet spectra of
#'   the WARM candidates as well.
#' @param n_cores Optional integer number of cores for parallel execution. If
#'   \code{NULL} and \code{parallel = TRUE}, defaults to
#'   \code{max(1, parallel::detectCores() - 1)}.
#' @param verbose Logical; if \code{TRUE}, emits progress logs via \code{.log()}.
#' @param save_plots Logical; if \code{TRUE}, writes plot to \code{out_dir}.
#'   See the Saved diagnostics section of
#'   \code{\link{export_weather_plot}}.
#' @param return_plots Logical; if TRUE, add a named \code{plots} list containing
#'   \code{obs_power_spectra}, \code{warm_annual_precip},
#'   \code{warm_annual_stats}, \code{warm_annual_wavelet}, and
#'   \code{warm_annual_components} (not with \code{n_components = 0}). Works independently
#'   of \code{save_plots}; FALSE preserves the original return shape and avoids
#'   plot construction when saving is also disabled.
#' @param obs_period Observed years to use, as \code{c(first, last)}, for example
#'   \code{c(1991, 2020)}. Both years are included and follow
#'   \code{year_start_month}: with \code{year_start_month = 10}, year 1991 runs
#'   from October 1990 to September 1991. Every year in the range must be complete,
#'   and the range must span at least 16 years.
#'   \code{NULL} (default) uses the longest run of complete years. When
#'   \code{n_years} is \code{NULL}, the simulation is as long as this period.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. These controls do not change scientific
#'   configuration, seeds or generated weather values.
#' @param plot_caption Logical; if TRUE, also draw each caption below its saved
#'   figure. The captions are always written to \code{figure_captions.md}; see
#'   \code{\link{figure_captions}}. Default FALSE.
#' @param n_components Integer. Number of principal components of annual
#'   \code{warm_var} to simulate; default 3. Fewer are used when the grid cells
#'   or years support fewer, so a single grid cell always uses one. Use 0 to
#'   leave out the principal components: WARM then simulates the area average,
#'   and analogue years are chosen by the area average alone, as in
#'   Steinschneider & Brown (2013).
#' @param plot_dpi Numeric; raster resolution for the diagnostic plots this
#'   function writes (default 300). Ignored when \code{save_plots = FALSE}.
#' @param plot_device Optional graphics device passed to
#'   \code{\link[ggplot2]{ggsave}}. \code{NULL} (the default) lets \code{ggsave()}
#'   infer it from the file extension. Supplying a faster device, for example
#'   \code{ragg::agg_png}, typically halves the render cost. \code{ragg} is not a
#'   dependency of this package; pass the function only if you have it installed.
#'
#' @return A list with:
#' \describe{
#'   \item{resampled}{Tibble/data.frame with one column per realization. Each
#'     column contains historical observation dates (\code{dateo}) selected as
#'     analogues for each simulated day. Column names are \code{rlz_1}, \code{rlz_2}, ...}
#'   \item{dates}{Vector of class \code{Date} giving the simulated daily time axis
#'     (Feb 29 excluded).}
#'   \item{plots}{Only with \code{return_plots = TRUE}: the named list of figures
#'     described under that argument.}
#' }
#' The output holds dates, not weather values. \code{\link{prepare_evaluation_data}}
#' turns them into daily values per grid cell.
#'
#' @section Saved files:
#' The function writes these files to \code{out_dir}:
#' \describe{
#'   \item{\code{resampled_dates.csv}}{\code{resampled}, the observed date behind
#'     each simulated day, with one column per realization.}
#'   \item{\code{sim_dates.csv}}{\code{dates}, the simulated date of each row.}
#'   \item{\code{*.png} and \code{figure_captions.md}}{Only with
#'     \code{save_plots = TRUE}: the figures named under \code{return_plots} and
#'     their captions.}
#' }
#'
#' @seealso \code{\link{run_weather_generator}} to generate and evaluate in one
#'   call, \code{\link{prepare_evaluation_data}} for daily values, and
#'   \code{\link{evaluate_weather_generator}}.
#'
#' @examples
#' \donttest{
#' nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
#' obs <- read_netcdf(nc_file)
#'
#' # A small candidate pool keeps the example quick; use the default or more
#' out <- generate_weather(
#'   obs_data = obs$data,
#'   obs_grid = obs$grid,
#'   obs_dates = obs$date,
#'   vars = c("precip", "temp"),
#'   n_years = 20,
#'   start_year = 2020,
#'   n_realizations = 2,
#'   warm_pool_size = 500,
#'   out_dir = tempdir(),
#'   save_plots = FALSE,
#'   seed = 123
#' )
#' head(out$resampled)
#' }
#'
#' @export
#' @import ggplot2
#' @import tidyr
#' @import patchwork
#' @import dplyr
#' @importFrom dplyr mutate
#' @importFrom foreach %dopar%
generate_weather <- function(
    obs_data = NULL,
    obs_grid = NULL,
    obs_dates = NULL,
    vars = NULL,
    n_years = NULL,
    start_year = 2020,
    year_start_month = 1,
    n_realizations = 5,
    warm_var = "precip",
    warm_signif = 0.90,
    warm_pool_size = 5000,
    warm_filter_bounds = list(),
    relax_order = c("wavelet", "sd", "tail_low", "tail_high", "mean"),
    relax_priority = NULL,
    annual_knn_n = NULL,
    wet_q = 0.2,
    extreme_q = 0.8,
    dry_spell_factor = rep(1, 12),
    wet_spell_factor = rep(1, 12),
    out_dir = tempdir(),
    seed = NULL,
    parallel = FALSE,
    n_cores = NULL,
    verbose = FALSE,
    save_plots = TRUE,
    plot_dpi = 300,
    plot_device = NULL,
    plot_style = NULL,
    return_plots = FALSE,
    obs_period = NULL,
    plot_caption = FALSE,
    n_components = 3
) {


  start_time <- Sys.time()  # nolint: object_usage_linter. used in a .log() glue string
  verbose <- isTRUE(verbose)
  save_plots <- isTRUE(save_plots)
  .validate_plot_style(plot_style)
  return_plots <- isTRUE(return_plots)
  plot_caption <- isTRUE(plot_caption)
  if (!is.null(annual_knn_n)) .warn_annual_knn_n()
  generation_plots <- list()

  # ---------------------------------------------------------------------------
  # Setup
  # ---------------------------------------------------------------------------
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ---------------------------------------------------------------------------
  # Config-driven defaults
  # ---------------------------------------------------------------------------
  # run_weather_generator() supplies these from a config list, where an absent
  # entry arrives as NULL rather than as a missing argument -- so the formal
  # defaults never fire. Treat NULL as "use the default".
  RELAX_FILTERS <- c("wavelet", "sd", "tail_low", "tail_high", "mean")

  # 'relax_priority' was this function's name for what filter_warm_pool() calls
  # 'relax_order'. One concept under two names across the same call it is
  # forwarded on; 'relax_order' wins because the argument is a sequence rather
  # than a ranking. Resolved on suppliedness, so an explicit NULL still falls
  # through to RELAX_FILTERS below.
  relax_order <- .resolve_renamed_arg(
    new = relax_order, old = relax_priority,
    new_name = "relax_order", old_name = "relax_priority",
    new_supplied = !missing(relax_order), old_supplied = !missing(relax_priority)
  )

  if (is.null(relax_order)) relax_order <- RELAX_FILTERS
  if (is.null(warm_filter_bounds)) warm_filter_bounds <- list()

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  stopifnot(
    "obs_data must be a list" = is.list(obs_data),
    "obs_grid must be a data frame" = is.data.frame(obs_grid),
    "obs_dates must be a Date vector" = inherits(obs_dates, "Date"),
    "obs_data must be non-empty" = length(obs_data) >= 1L,
    "obs_dates length must match data rows" = length(obs_dates) == nrow(obs_data[[1]]),
    "All grid cells must have the same number of rows" = length(unique(vapply(obs_data, nrow, integer(1)))) == 1L,
    "year_start_month must be 1-12" = year_start_month %in% 1:12,
    "vars must be non-empty" = length(vars) > 0,
    "vars must exist in obs_data" = all(vars %in% names(obs_data[[1]])),
    "vars must include 'precip' and 'temp' for daily disaggregation" = all(c("precip", "temp") %in% vars),
    "dry_spell_factor must have length 12" = length(dry_spell_factor) == 12,
    "wet_spell_factor must have length 12" = length(wet_spell_factor) == 12,
    "wet_q must be in (0,1)" = is.numeric(wet_q) && wet_q > 0 && wet_q < 1,
    "extreme_q must be in (0,1)" = is.numeric(extreme_q) && extreme_q > 0 && extreme_q < 1,
    "extreme_q must be greater than wet_q" = extreme_q > wet_q,
    "warm_var must be in vars" = warm_var %in% vars,
    "obs_grid must have required columns" = all(c("xind", "yind", "x", "y") %in% names(obs_grid)),
    "verbose must be TRUE or FALSE" = is.logical(verbose) && length(verbose) == 1L,
    "n_components must be 0 or a positive integer" = .is_int_scalar(n_components) && n_components >= 0,
    "warm_filter_bounds must be a list" = is.list(warm_filter_bounds),
    "relax_order must be a character vector" = is.character(relax_order),
    # Checked here rather than left to filter_warm_pool, which validates the
    # same contract but only after the wavelet analysis and the WARM pool
    # simulation have already run. A typo should not cost that wait.
    "relax_order must contain each of 'mean', 'sd', 'tail_low', 'tail_high', 'wavelet' exactly once" =
      setequal(relax_order, RELAX_FILTERS) && !anyDuplicated(relax_order)
  )

  observed <- .subset_obs_period(obs_data, obs_dates, obs_period, year_start_month)
  obs_data <- observed$data
  obs_dates <- observed$dates

  if (!("id" %in% names(obs_grid))) obs_grid$id <- seq_len(nrow(obs_grid))

  # ---------------------------------------------------------------------------
  # CONSTANTS -- no user-level change needed for now
  # ---------------------------------------------------------------------------

  # WARM constants
  DETREND <- TRUE
  MIN_PERIOD <- 2
  WARM_FILTER <- "la8"


  # ---------------------------------------------------------------------------
  # RNG management
  # ---------------------------------------------------------------------------

  # save and restore state
  if (!is.null(seed)) {
    old_rng_state <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({
      if (!is.null(old_rng_state)) assign(".Random.seed", old_rng_state, envir = .GlobalEnv)
    }, add = TRUE)
    .set_seed_fixed_kind(seed)
  }

  warm_seed  <- sample.int(.Machine$integer.max, 1L)
  daily_seed <- sample.int(.Machine$integer.max, 1L)

  # ---------------------------------------------------------------------------
  # Parallel computing setup
  # ---------------------------------------------------------------------------
  if (isTRUE(parallel)) {
    if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 1L)

    # The cluster is created later, immediately before the daily disaggregation
    # that uses it -- not here. filter_warm_pool() runs before that point and
    # spawns its own PSOCK cluster (once per relaxation iteration, of which
    # there are typically several). Holding a registered cluster across that
    # call put 2 * n_cores worker processes on the machine, half of them idle,
    # each paying Windows PSOCK startup for nothing.
    .log("Starting {.package_build()} in parallel mode ({n_cores} cores)", tag = "INIT", verbose = verbose)
  } else {
    .log("Starting {.package_build()} in sequential mode", tag = "INIT", verbose = verbose)
  }

  # ---------------------------------------------------------------------------
  # Initial Logging
  # ---------------------------------------------------------------------------

  .log("Output folder: {normalizePath(out_dir, winslash = '/', mustWork = FALSE)}",
       tag = "INIT", verbose = verbose)
  .log(paste0("Observations: {obs_dates[1]} to {obs_dates[length(obs_dates)]}, ",
              "{length(obs_data)} grid cells, {length(vars)} variables ({paste(vars, collapse = ', ')})"),
       tag = "INIT", verbose = verbose)

  # ---------------------------------------------------------------------------
  # Preprocessing
  # ---------------------------------------------------------------------------

  # 4a. Normalize calendar (remove leap days)
  cal_norm <- normalize_calendar(obs_dates, obs_data, verbose = verbose)
  obs_dates <- cal_norm$dates
  obs_data  <- cal_norm$data

  # 4b. Build historical date table
  hist_dates <- build_historical_dates(obs_dates, year_start_month, verbose = verbose)
  dates_d      <- hist_dates$dates_df
  wyear_idx    <- hist_dates$wyear_idx

  # 4c. Compute area averages
  area_avg <- compute_area_averages(obs_data, wyear_idx, dates_d$wyear, vars)
  climate_d_aavg <- area_avg$daily
  climate_a_aavg <- area_avg$annual

  # ---------------------------------------------------------------------------
  # Simulation date table (internal 365-day calendar)
  # ---------------------------------------------------------------------------
  if (is.null(n_years)) n_years <- length(unique(dates_d$wyear))
  n_years <- as.integer(n_years)
  .log("Simulation: {n_realizations} realizations of {n_years} years; {if (is.null(seed)) 'no seed, so not reproducible' else paste('seed', seed)}",
       tag = "INIT", verbose = verbose)

  sim_year_end   <- start_year + n_years
  sim_date_start <- as.Date(sprintf("%04d-%02d-01", start_year, year_start_month))
  sim_date_end   <- as.Date(sprintf("%04d-%02d-01", sim_year_end, year_start_month)) - 1

  sim_date_ini <- seq.Date(sim_date_start, sim_date_end, by = "day")
  sim_lt <- as.POSIXlt(sim_date_ini)
  sim_date_ini <- sim_date_ini[!(sim_lt$mon == 1L & sim_lt$mday == 29L)]

  # One POSIXlt conversion feeds all three fields; see .date_parts().
  sim_parts <- .date_parts(sim_date_ini)

  sim_dates_d <- tibble::tibble(
    dateo = sim_date_ini,
    year  = sim_parts$year,
    wyear = compute_water_year(sim_date_ini, year_start_month),
    month = sim_parts$month,
    day   = sim_parts$day
  ) |>
    dplyr::mutate(
      date = if (year_start_month == 1) {
        dateo
      } else {
        as.Date(sprintf("%04d-%02d-%02d", wyear, month, day))
      }
    )

  if (anyNA(sim_dates_d$date)) stop("Internal error: sim_dates_d$date contains NA.", call. = FALSE)

  # ---------------------------------------------------------------------------
  # Annual time-series generation (WARM) - Hybrid CWT/MODWT approach
  # ---------------------------------------------------------------------------

  # Mean-center (anomaly by mean only)
  warm_series_obs <- climate_a_aavg[[warm_var]]
  warm_series_obs_mean <- mean(warm_series_obs)
  warm_series_obs_anom <- warm_series_obs - warm_series_obs_mean

  # Analysis of the area average, for the spectrum figure and the log only. The
  # simulation runs on the principal components below.
  warm_analysis <- analyze_wavelet_additive(
    series = warm_series_obs_anom,
    signif = warm_signif,
    noise = "red",
    min_period = MIN_PERIOD,
    detrend = DETREND,
    filter = WARM_FILTER,
    n_levels = NULL,
    include_smooth = TRUE,
    cwt_mode = "complete",
    diagnostics = FALSE
  )

  if (save_plots || return_plots) {

    # Use CWT results for power spectrum visualization
    p <- plot_wavelet_power(
      series = warm_series_obs,
      time = climate_a_aavg$wyear,
      period = warm_analysis$cwt$period,
      power = warm_analysis$cwt$power,
      gws = warm_analysis$cwt$gws_unmasked,
      gws_signif = warm_analysis$cwt$gws_signif_unmasked,
      coi = warm_analysis$cwt$coi,
      signif_mask = warm_analysis$cwt$sigm,
      plot_style = plot_style,
      signif_level = warm_signif
    )

  }

  # Log significant periodicities from CWT analysis
  signif_periods <- function(analysis) {  # nolint: object_usage_linter. used in a .log() glue string
    if (!isTRUE(analysis$has_significance)) return("none")
    paste(paste(round(analysis$cwt_signif_periods, 2), collapse = ", "), "years")
  }
  if (n_components >= 1) {
    .log("Area average - Significant periods (CWT): {signif_periods(warm_analysis)}", tag = "WARM", verbose = verbose)
  }

  # Principal components of the annual field; each is simulated on its own
  use_pc <- n_components >= 1
  annual_pc <- if (use_pc) {
    .annual_components(obs_data, wyear_idx, dates_d$wyear, warm_var, n_components)
  } else {
    # The area average takes the place of a single component
    list(scores = cbind(warm_series_obs_anom), area_mean = warm_series_obs_mean, area_weights = 1)
  }
  n_pc <- ncol(annual_pc$scores)
  if (use_pc) {
    shares <- paste0(round(100 * annual_pc$share), "%", collapse = ", ")  # nolint: object_usage_linter. used in a .log() glue string
    .log("Principal components (PCs) of annual {warm_var}: {n_pc}, explaining {round(100 * sum(annual_pc$share))}% of the variance{if (n_pc > 1L) paste0(' (', shares, ')') else ''}",
         tag = "WARM", verbose = verbose)
  } else {
    .log("Annual model: area average of annual {warm_var}, without principal components",
         tag = "WARM", verbose = verbose)
  }
  pc_label <- if (use_pc) paste0("PC ", seq_len(n_pc), "/", n_pc) else ""

  filter_wavelet_args <- list(signif_level = warm_signif, noise_type = "red",
                              period_lower_limit = MIN_PERIOD, detrend = DETREND)
  # Observed ratio of mean to standard deviation of the area average
  mean_to_sd <- warm_series_obs_mean / stats::sd(warm_series_obs)
  if (!is.finite(mean_to_sd)) mean_to_sd <- 0

  # One years x components matrix per realization
  sim_scores <- rep(list(matrix(NA_real_, n_years, n_pc)), n_realizations)

  .log("Running annual WARM simulation: {format(warm_pool_size, big.mark = ',', scientific = FALSE)} candidate series{if (n_pc > 1L) ' per PC' else ''}", tag = "WARM", verbose = verbose)
  for (q in seq_len(n_pc)) .with_log_label(pc_label[q], {
    score <- annual_pc$scores[, q]
    # simulate_warm() offsets its seed by 1000 per wavelet component
    pc_seed <- .seed_offset(warm_seed, (q - 1L) * 100000L)

    # Use MODWT MRA additive components for WARM simulation
    pc_analysis <- analyze_wavelet_additive(
      series = score, signif = warm_signif, noise = "red", min_period = MIN_PERIOD,
      detrend = DETREND, filter = WARM_FILTER, n_levels = NULL, include_smooth = TRUE,
      cwt_mode = "complete", diagnostics = FALSE
    )
    .log("Significant periods (CWT): {signif_periods(pc_analysis)}; bands (MODWT): {paste(pc_analysis$component_names, collapse = ', ')}",
         tag = "WARM", verbose = verbose)

    sim_score <- simulate_warm(
      components = pc_analysis$components, n = n_years, n_sim = warm_pool_size,
      seed = pc_seed, match_variance = TRUE, verbose = verbose)

    # Scores average zero, where the relative tolerance on the mean has no
    # meaning. Shifted by this constant, they have the mean-to-sd ratio of the
    # area average, so the tolerance limits a drift as it would for the area average.
    shift <- mean_to_sd * stats::sd(score)
    filtered <- filter_warm_pool(
      obs_series = score + shift,
      sim_series = sim_score + shift,
      n_select = n_realizations,
      seed = .seed_offset(pc_seed, 1L),
      filter_bounds = warm_filter_bounds,
      relax_order = relax_order,
      wavelet_args = filter_wavelet_args,
      verbose = verbose,
      parallel = parallel,
      n_cores  = n_cores)

    if (filtered$summary$selection_mode[1L] == "closest_mean_fallback") {
      .log("Too few series pass the filter; using those with the closest mean",
           level = "warn", tag = "WARM", verbose = verbose)
    }
    for (n in seq_len(n_realizations)) sim_scores[[n]][, q] <- filtered$selected[, n] - shift
  })

  if (save_plots || return_plots) {
    # The figures show the area average implied by the simulated components.
    # Every series is shown, so the filter must not drop or relax anything.
    sim_area <- vapply(sim_scores, function(s) {
      annual_pc$area_mean + as.numeric(s %*% annual_pc$area_weights)
    }, numeric(n_years))
    filter_plots <- filter_warm_pool(
      obs_series = warm_series_obs,
      sim_series = matrix(sim_area, nrow = n_years),
      n_select = n_realizations,
      seed = .seed_offset(warm_seed, 1L),
      filter_bounds = utils::modifyList(warm_filter_bounds, list(relax_max_iter = 0L)),
      relax_order = relax_order,
      make_plots = TRUE,
      plot_style = plot_style,
      wavelet_args = filter_wavelet_args)$plots
    if (!is.null(filter_plots)) {
      # Show the observed and the filter spectra over the same periods.
      filter_plots$wavelet_gws <- .align_wavelet_axes(p, filter_plots$wavelet_gws, plot_style)
    }
    components_plot <- if (use_pc) .build_figure(".warm_components_figure", list(
      x = obs_grid$x, y = obs_grid$y, correlation = annual_pc$correlation,
      year = climate_a_aavg$wyear, scores = annual_pc$scores, share = annual_pc$share
    ), plot_style)
    figures <- list(obs_power_spectra = p, warm_annual_precip = filter_plots$timeseries,
                    warm_annual_stats = filter_plots$stats,
                    warm_annual_wavelet = filter_plots$wavelet_gws,
                    warm_annual_components = components_plot)
    for (id in names(figures)) {
      if (is.null(figures[[id]])) next
      tryCatch(
        generation_plots[[id]] <- .save_figure(
          figures[[id]], paste0(id, ".png"), out_dir, save_plots = save_plots,
          plot_caption = plot_caption, dpi = plot_dpi, device = plot_device),
        error = function(e) .log("Failed to save {id}: {e$message}", level = "warn", verbose = verbose)
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Daily disaggregation (KNN + Markov chain) -> resampled historical dates
  # ---------------------------------------------------------------------------
  # Realizations are the only unit of parallelism here: the daily loop carries
  # state across days (the Markov chain) and across years (the calendar-year
  # transition safeguard), so it cannot be split within a realization without
  # changing results. Throughput is therefore capped by n_realizations, and any
  # worker beyond that would idle while still paying PSOCK startup and memory.
  # Matches the cap .summarize_simulated_data() already applies.
  n_cores_daily <- max(1L, min(as.integer(n_cores), n_realizations))
  use_parallel_daily <- isTRUE(parallel) && n_cores_daily > 1L && n_realizations > 1L

  cores_note <- if (use_parallel_daily) paste0(" on ", n_cores_daily, " cores") else ""  # nolint: object_usage_linter. used in a .log() glue string
  .log("Resampling daily weather (KNN + Markov chain): {n_realizations} realizations{cores_note}",
       tag = "RESAMPLE", verbose = verbose)
  resample_start <- Sys.time()  # nolint: object_usage_linter. used in a .log() glue string

  if (use_parallel_daily) {

    # Create the cluster here, not at setup: filter_warm_pool() above spawns its
    # own, and holding this one across that call doubled the worker count.
    cl <- parallel::makeCluster(n_cores_daily)
    doParallel::registerDoParallel(cl)
    if (!is.null(seed)) parallel::clusterSetRNGStream(cl, iseed = daily_seed)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    # Parallel: foreach %dopar%. Workers cannot report progress to this console,
    # so the start and completion lines are the only signal here.
    resampled_ini <- foreach::foreach(n = seq_len(n_realizations)) %dopar% {
      resample_weather_dates(
        sim_annual_precip = sim_scores[[n]],
        obs_annual_precip = annual_pc$scores,
        obs_daily_precip  = climate_d_aavg$precip,
        obs_daily_temp  = climate_d_aavg$temp,
        year_start  = start_year,
        n_years     = n_years,
        obs_dates_df = dates_d,
        sim_dates_df = sim_dates_d,
        year_start_month = year_start_month,
        wet_q           = wet_q,
        extreme_q       = extreme_q,
        dry_spell_factor = dry_spell_factor,
        wet_spell_factor = wet_spell_factor,
        seed = .seed_offset(daily_seed, n))
    }

  } else {

    # Sequential: plain for loop with milestone progress. Emitting one line per
    # realization is unreadable past a few dozen; a single line assembled after
    # the loop reports nothing while the work is actually running.
    resampled_ini <- vector("list", n_realizations)

    for (n in seq_len(n_realizations)) {

      resampled_ini[[n]] <-  resample_weather_dates(
        sim_annual_precip = sim_scores[[n]],
        obs_annual_precip = annual_pc$scores,
        obs_daily_precip  = climate_d_aavg$precip,
        obs_daily_temp  = climate_d_aavg$temp,
        year_start  = start_year,
        n_years     = n_years,
        obs_dates_df = dates_d,
        sim_dates_df = sim_dates_d,
        year_start_month = year_start_month,
        wet_q  = wet_q,
        extreme_q   = extreme_q,
        dry_spell_factor = dry_spell_factor,
        wet_spell_factor = wet_spell_factor,
        seed = .seed_offset(daily_seed, n))

      .log_progress(n, n_realizations, tag = "RESAMPLE", verbose = verbose)
    }
  }

  .log("Resampling completed in {format_elapsed(resample_start)}",
       tag = "RESAMPLE", verbose = verbose)

  # ---------------------------------------------------------------------------
  # Map internal simulated dates -> original historical observation dates (dateo)
  # ---------------------------------------------------------------------------
  resampled_dates <- vector("list", n_realizations)
  names(resampled_dates) <- paste0("rlz_", seq_len(n_realizations))

  for (i in seq_len(n_realizations)) {
    resampled_dates[[i]] <- dates_d$dateo[match(resampled_ini[[i]], dates_d$date)]
  }
  resampled_dates <- tibble::as_tibble(resampled_dates)

  # ---------------------------------------------------------------------------
  # Outputs
  # ---------------------------------------------------------------------------
  tryCatch(
    utils::write.csv(data.frame(date = sim_dates_d$date), file.path(out_dir, "sim_dates.csv"), row.names = FALSE),
    error = function(e) {
      msg <- paste0("Failed to write sim_dates.csv: ", conditionMessage(e))
      .log(msg, level = "error", verbose = verbose)
    }
  )

  tryCatch(
    utils::write.csv(resampled_dates, file.path(out_dir, "resampled_dates.csv"), row.names = FALSE),
    error = function(e) {
      msg <- paste0("Failed to write resampled_dates.csv: ", conditionMessage(e))
      .log(msg, level = "error", verbose = verbose)
    }
  )

  .log("Generation completed in {format_elapsed(start_time)}", tag = "COMPLETE", verbose = verbose)

  result <- list(resampled = resampled_dates, dates = sim_dates_d$dateo)
  if (return_plots) result$plots <- generation_plots
  result
}



#' Run weathergenr end-to-end (generate and evaluate)
#'
#' @description
#' Top-level convenience wrapper that runs:
#' \code{generate_weather()}
#' \code{prepare_evaluation_data()}
#' \code{evaluate_weather_generator()}
#'
#' All execution and evaluation settings are taken from \code{config}.
#' Optional logging writes console output to a timestamped file in \code{out_dir}
#' while continuing to display output on the console.
#'
#' @param obs_data Observed data (e.g. \code{ncdata$data}).
#' @param obs_grid Observed grid metadata (e.g. \code{ncdata$grid}).
#' @param obs_dates Observed dates (e.g. \code{ncdata$date}).
#' @param out_dir Character. Output directory.
#' @param config List of settings. Only `vars` and `n_realizations` are required.
#'   See the Settings section.
#' @param eval_max_grids Integer. Maximum number of grid cells to evaluate. With
#'   more cells, a random sample of this size is used.
#' @param log_messages Logical. If TRUE, save console output to
#'   \code{log_YYYYMMDD_HHMMSS.txt} in \code{out_dir}.
#'
#' @return A list with components:
#' \itemize{
#'   \item \code{gen_output}: output of \code{generate_weather()}
#'   \item \code{evaluation}: output of \code{evaluate_weather_generator()}
#'   \item \code{log_path}: path to the log file (or NULL if \code{log_messages=FALSE})
#' }
#' The function also saves `ensemble_check.csv` and `fit_summary.csv`, the tables
#' described in [evaluate_weather_generator()], in `out_dir`, next to the files
#' of [generate_weather()]. The files are laid out for reading, with rounded
#' numbers. Both give the observed value with its 95 percent confidence interval
#' (`ci_95`). `ensemble_check.csv` adds the range and median of the realizations
#' and the bias, which is the median minus the observed value, in the given
#' `unit`. `fit_summary.csv` adds the number of realizations outside the interval
#' (`outside_ci`) and the difference of each realization from the observed value
#' in the given `unit`. The returned tables have the full numbers and more
#' columns.
#'
#' @section Settings:
#' The entries of `config` have the names of the arguments of
#' [generate_weather()] and [evaluate_weather_generator()], where each is
#' described. An entry that is absent or `NULL` takes the default of that
#' function, so a config needs to name only what it changes.
#'
#' * Generation and evaluation: `vars`, `n_realizations`, `year_start_month`,
#'   `obs_period`, `wet_q`, `extreme_q`, `seed` and `verbose`.
#' * Generation only: `n_years`, `start_year`, `warm_var`, `n_components`,
#'   `warm_signif`, `warm_pool_size`, `warm_filter_bounds`, `relax_order`,
#'   `dry_spell_factor`, `wet_spell_factor`, `parallel` and `n_cores`. The
#'   evaluation always runs on one core.
#' * Evaluation only: `variable_labels`, `wet_threshold`, `heat_var`, `cold_var`,
#'   `hot_q` and `cold_q`. Generation always uses `wet_q` for its wet days.
#'   `list(wet_threshold = NULL)` evaluates with the `wet_q` quantile; without
#'   the entry the evaluation uses its default of 1 mm/day.
#' * Figures: `save_plots`, `return_plots`, `plot_dpi`, `plot_device`,
#'   `plot_style` and `plot_caption`. Set `save_plots` to `TRUE` or `FALSE`:
#'   without the entry only the figures of the annual model are saved. The
#'   evaluation figures are always in `evaluation`; `return_plots = TRUE` adds
#'   those of the annual model as `gen_output$plots`.
#'
#' `relax_priority`, the former name of `relax_order`, still works with a
#' warning. `annual_knn_n` is ignored, with a warning.
#'
#' @seealso [generate_weather()], [evaluate_weather_generator()],
#'   [prepare_evaluation_data()] for the daily values of the realizations, and
#'   [run_climate_perturbations()] for climate change scenarios.
#'
#' @examples
#' \donttest{
#' nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
#' obs <- read_netcdf(nc_file)
#'
#' # A small candidate pool and few cells keep the example quick
#' config <- list(
#'   vars = c("precip", "temp"),
#'   n_realizations = 3,
#'   n_years = 20,
#'   warm_pool_size = 500,
#'   seed = 123,
#'   save_plots = FALSE
#' )
#' result <- run_weather_generator(
#'   obs_data = obs$data, obs_grid = obs$grid, obs_dates = obs$date,
#'   out_dir = tempdir(), config = config, eval_max_grids = 2
#' )
#'
#' # The observed date behind each simulated day
#' head(result$gen_output$resampled)
#' # Observed statistics beside the range of the realizations
#' check <- attr(result$evaluation, "ensemble_check")
#' check[1:3, c("label", "observed", "min", "median", "max")]
#' # Save one of the figures
#' export_weather_plot(result$evaluation$monthly_cycle, tempfile(fileext = ".png"))
#' }
#'
#' @export
run_weather_generator <- function(
    obs_data,
    obs_grid,
    obs_dates,
    out_dir,
    config,
    eval_max_grids = 25L,
    log_messages = FALSE
) {
  if (!is.list(config)) {
    stop("'config' must be a list.", call. = FALSE)
  }
  if (is.null(config$vars) || length(config$vars) == 0) {
    stop("'config$vars' must be provided.", call. = FALSE)
  }
  if (is.null(config$n_realizations)) {
    stop("'config$n_realizations' must be provided.", call. = FALSE)
  }

  # config keys are generate_weather() argument names, so the relax_order rename
  # reaches them too. Resolved here rather than left to generate_weather(),
  # because a key is either present or absent -- there is no missing() to test
  # once it has been unpacked from the list.
  config$relax_order <- .resolve_renamed_arg(
    new = config$relax_order, old = config$relax_priority,
    new_name = "config$relax_order", old_name = "config$relax_priority",
    new_supplied = !is.null(config$relax_order),
    old_supplied = !is.null(config$relax_priority)
  )
  config$relax_priority <- NULL

  # ---------------------------------------------------------------------------
  # Optional console logging (console + file)
  # ---------------------------------------------------------------------------

  .strip_ansi <- function(x) gsub("\033\\[[0-9;]*[A-Za-z]", "", x)

  log_path <- NULL
  con <- NULL
  msg_con <- NULL
  msg_file <- NULL

  if (isTRUE(log_messages)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    if (file.access(out_dir, 2) != 0) {
      stop(
        "Cannot write to out_dir: ",
        normalizePath(out_dir, winslash = "/", mustWork = FALSE),
        call. = FALSE
      )
    }

    ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
    log_path <- file.path(out_dir, paste0("log_", ts, ".txt"))
    msg_file <- file.path(out_dir, paste0("log_", ts, "_messages.txt"))

    # Main log connection (regular output via sink)
    con <- file(log_path, open = "wt", encoding = "UTF-8")
    writeLines(
      c(
        "weathergenr run log",
        paste0("started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        ""
      ),
      con = con,
      useBytes = TRUE
    )
    flush(con)

    # Mirror regular output (cat/print) to file while keeping console output visible
    sink(con, split = TRUE)

    # Messages/warnings are captured separately via handlers (Windows limitation)
    msg_con <- file(msg_file, open = "wt", encoding = "UTF-8")

    on.exit({
      # Unwind sink stack (regular output only)
      while (sink.number() > 0) sink(NULL)

      if (!is.null(con) && isOpen(con)) close(con)
      if (!is.null(msg_con) && isOpen(msg_con)) close(msg_con)

      # Sanitize and merge messages into main log, then remove message temp file
      if (!is.null(log_path) && file.exists(log_path)) {
        main <- readLines(log_path, warn = FALSE, encoding = "UTF-8")
        main <- .strip_ansi(main)
        main <- gsub("\r$", "", main)

        if (!is.null(msg_file) && file.exists(msg_file)) {
          msgs <- readLines(msg_file, warn = FALSE, encoding = "UTF-8")
          msgs <- .strip_ansi(msgs)
          msgs <- gsub("\r$", "", msgs)

          out <- c(main, msgs)
          writeLines(out, log_path, useBytes = TRUE)

          suppressWarnings(file.remove(msg_file))
        } else {
          writeLines(main, log_path, useBytes = TRUE)
        }
      }
    }, add = TRUE)
  }

  # ---------------------------------------------------------------------------
  # Run body (wrapped so we can tee messages/warnings without modifying internals)
  # ---------------------------------------------------------------------------

  run_body <- function() {
    run_start <- Sys.time()  # nolint: object_usage_linter. used in a .log() glue string
    # -------------------------------------------------------------------------
    # Derive grid IDs
    # -------------------------------------------------------------------------
    derive_grid_ids <- function(grid) {
      if (is.list(grid) && !is.null(grid$id)) return(grid$id)
      if (is.data.frame(grid) && "id" %in% names(grid)) return(grid$id)

      n <- NA_integer_
      if (is.data.frame(grid)) n <- nrow(grid)
      if (is.matrix(grid)) n <- nrow(grid)
      if (is.list(grid) && !is.null(grid$lon) && !is.null(grid$lat)) {
        if (is.numeric(grid$lon) && is.numeric(grid$lat)) {
          n <- length(grid$lon)
        }
      }

      if (is.na(n) || n <= 0L) {
        stop(
          "Unable to derive grid IDs from 'obs_grid'. ",
          "Provide 'obs_grid$id' or a data.frame with column 'id'.",
          call. = FALSE
        )
      }
      seq_len(n)
    }

    grid_ids <- derive_grid_ids(obs_grid)

    # Subset here, not in generate_weather(), so that the evaluation compares
    # against the same observed years the generator was fitted to.
    observed <- .subset_obs_period(
      obs_data, obs_dates, config$obs_period,
      if (is.null(config$year_start_month)) 1 else config$year_start_month
    )
    obs_data <- observed$data
    obs_dates <- observed$dates

    # -------------------------------------------------------------------------
    # Step 1: Generate synthetic weather
    # -------------------------------------------------------------------------
    if (identical(generate_weather, run_weather_generator)) {
      stop(
        "Internal error: 'generate_weather' resolves to run_weather_generator(), causing recursion.",
        call. = FALSE
      )
    }

    gen_output <- .call_dropping_null(
      generate_weather,
      obs_data           = obs_data,
      obs_grid           = obs_grid,
      obs_dates          = obs_dates,
      vars               = config$vars,
      n_years            = config$n_years,
      start_year         = config$start_year,
      year_start_month   = config$year_start_month,
      n_realizations     = config$n_realizations,
      warm_var           = config$warm_var,
      n_components       = config$n_components,
      warm_signif        = config$warm_signif,
      warm_pool_size     = config$warm_pool_size,
      warm_filter_bounds = config$warm_filter_bounds,
      relax_order     = config$relax_order,
      annual_knn_n       = config$annual_knn_n,
      wet_q              = config$wet_q,
      extreme_q          = config$extreme_q,
      dry_spell_factor   = config$dry_spell_factor,
      wet_spell_factor   = config$wet_spell_factor,
      out_dir            = out_dir,
      parallel           = config$parallel,
      n_cores            = config$n_cores,
      seed               = config$seed,
      verbose            = config$verbose,
      save_plots         = config$save_plots,
      # Same defaulting as the evaluate_weather_generator() call below, so both
      # halves of a run honour one setting.
      plot_dpi           = if (is.null(config$plot_dpi)) 300 else config$plot_dpi,
      plot_device        = config$plot_device,
      plot_style         = config$plot_style,
      plot_caption       = config$plot_caption,
      return_plots       = config$return_plots
    )

    # -------------------------------------------------------------------------
    # Step 2: Prepare evaluation data (internal)
    # -------------------------------------------------------------------------
    eval_data <- .call_dropping_null(
      prepare_evaluation_data,
      gen_output = gen_output,
      obs_data   = obs_data,
      obs_dates  = obs_dates,
      grid_ids   = grid_ids,
      variables  = config$vars,
      year_start_month = config$year_start_month,
      verbose    = isTRUE(config$verbose)
    )

    # -------------------------------------------------------------------------
    # Step 3: Evaluate generator performance
    # -------------------------------------------------------------------------
    evaluation_args <- list(
      daily_sim       = eval_data$sim_data,
      daily_obs       = eval_data$obs_data,
      vars            = config$vars,
      variable_labels = config$variable_labels,
      verbose         = isTRUE(config$verbose),
      n_realizations  = config$n_realizations,
      year_start_month = config$year_start_month,
      eval_max_grids  = eval_max_grids,
      wet_q           = config$wet_q,
      extreme_q       = config$extreme_q,
      out_dir      = out_dir,
      save_plots      = isTRUE(config$save_plots),
      # One core whatever config$parallel says: every worker needs a copy of the
      # daily series of its realizations, and the cluster gave no gain.
      parallel        = FALSE,
      seed            = config$seed,
      plot_dpi        = if (is.null(config$plot_dpi)) 300 else config$plot_dpi,
      plot_device     = config$plot_device,
      plot_style      = config$plot_style,
      plot_caption    = config$plot_caption,
      wet_threshold   = config$wet_threshold,
      heat_var        = config$heat_var,
      cold_var        = config$cold_var,
      hot_q           = config$hot_q,
      cold_q          = config$cold_q
    )
    evaluation_args <- evaluation_args[!vapply(evaluation_args, is.null, logical(1))]
    # An entry set to NULL asks for the 'wet_q' quantile, which is not the default.
    if ("wet_threshold" %in% names(config) && is.null(config$wet_threshold)) {
      evaluation_args["wet_threshold"] <- list(NULL)
    }
    evaluation <- do.call(evaluate_weather_generator, evaluation_args)

    for (name in c("ensemble_check", "fit_summary")) {
      table <- attr(evaluation, name)
      if (is.null(table)) next
      table <- if (name == "fit_summary") {
        .fit_summary_csv(table, attr(evaluation, "ensemble_check"))
      } else {
        .ensemble_check_csv(table)
      }
      # The tables are also in the result, so a locked file must not end the run.
      tryCatch(
        utils::write.csv(table, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE),
        error = function(e) {
          warning("Could not save ", name, ".csv: ", conditionMessage(e), call. = FALSE)
        }
      )
    }

    .log("Run completed in {format_elapsed(run_start)}", tag = "COMPLETE", verbose = isTRUE(config$verbose))

    list(
      gen_output = gen_output,
      evaluation = evaluation
    )
  }

  if (!isTRUE(log_messages)) {
    res <- run_body()
    res$log_path <- NULL
    return(res)
  }

  # With logging: tee messages/warnings to msg_file while keeping console output.
  res <- withCallingHandlers(
    run_body(),

    message = function(m) {
      # Let R print the message normally (do NOT call message() here)
      txt <- conditionMessage(m)

      # Write a clean single line to msg_file
      if (!is.null(msg_con) && isOpen(msg_con)) {
        txt2 <- sub("[\r\n]+$", "", txt)          # remove trailing newline(s) only
        cat(.strip_ansi(txt2), "\n", file = msg_con, sep = "")
        flush(msg_con)
      }

      # Do NOT muffle -> message continues to console once
      NULL
    },

    warning = function(w) {
      # Let R print the warning normally (do NOT call warning() here)
      txt <- conditionMessage(w)

      if (!is.null(msg_con) && isOpen(msg_con)) {
        txt2 <- sub("[\r\n]+$", "", txt)
        cat("WARNING: ", .strip_ansi(txt2), "\n", file = msg_con, sep = "")
        flush(msg_con)
      }

      # Do NOT muffle -> warning continues to console once
      NULL
    }
  )


  res$log_path <- log_path
  res
}
