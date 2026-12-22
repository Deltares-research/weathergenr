# Daily series for the evaluation: extracting them from the generator output, and
# cutting observed and simulated series to complete years.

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
  n_realizations <- ncol(gen_output$resampled)
  sim_dates      <- gen_output$dates

  if (n_realizations == 0L) {
    stop("gen_output$resampled has no columns (realizations).", call. = FALSE)
  }

  n_grids <- length(grid_ids)  # nolint: object_usage_linter. used in a .log() glue string

  # ---------------------------------------------------------------------------
  # Build resampling index matrix
  # ---------------------------------------------------------------------------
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
  n_partial <- length(year_counts) - length(complete_years)

  .log(
    paste0("Extracting daily series: {n_realizations} realizations, {n_grids} grid cells",
           if (n_partial > 0L) "; incomplete years left out: {n_partial}"),
    tag = "EVAL",
    verbose = verbose
  )

  # ---------------------------------------------------------------------------
  # Extract simulated data
  # ---------------------------------------------------------------------------
  sim_data <- vector("list", n_realizations)

  for (n in seq_len(n_realizations)) {
    # The observed day behind each simulated day of the complete years
    rows <- day_order[complete_year_idx, n]
    sim_data[[n]] <- lapply(obs_data[grid_ids], .extract_days,
                            rows = rows, dates = sim_dates[complete_year_idx], variables = variables)
  }

  # ---------------------------------------------------------------------------
  # Extract observed data
  # ---------------------------------------------------------------------------
  obs_data_eval <- lapply(obs_data[grid_ids], .extract_days,
                          rows = NULL, dates = obs_dates, variables = variables)

  # ---------------------------------------------------------------------------
  # Return formatted output
  # ---------------------------------------------------------------------------
  list(
    sim_data = sim_data,
    obs_data = obs_data_eval
  )
}

# The variables of one grid cell on the given rows (NULL for all), with new
# dates. Taken column by column: indexing a data frame with repeated rows spends
# most of its time on making the row names unique.
.extract_days <- function(grid_df, rows, dates, variables) {
  columns <- lapply(stats::setNames(variables, variables), function(v) {
    x <- grid_df[[v]]
    if (is.null(rows)) x else x[rows]
  })
  out <- c(list(date = dates), columns)
  attr(out, "row.names") <- .set_row_names(length(dates))
  class(out) <- class(grid_df)
  out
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

  keep_rows <- function(grids, keep) {
    if (all(keep)) return(grids)
    lapply(grids, function(df) df[keep, , drop = FALSE])
  }
  daily_obs2 <- keep_rows(daily_obs, obs_keep)
  daily_sim2 <- lapply(daily_sim[seq_len(n_realizations)], keep_rows, keep = sim_keep)

  list(
    daily_obs = daily_obs2,
    daily_sim = daily_sim2,
    obs_year_start = min(obs_block),
    obs_year_end = max(obs_block),
    sim_year_start = min(sim_block),
    sim_year_end = max(sim_block)
  )
}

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
