# Statistics of the observed series and of each realization, and the tables that
# place them side by side for the figures.

# Very wet days exceed this quantile of a grid cell's observed wet days.
.VERY_WET_QUANTILE <- 0.95

#' Summarize observed weather data
#' @keywords internal
.summarize_observed_data <- function(daily_obs, variables, grid_count,
                                     wet_quantile, extreme_quantile,
                                     year_start_month = 1L,
                                     wet_threshold = NULL,
                                     heat_var = NULL, cold_var = NULL,
                                     hot_q = 0.95, cold_q = 0.05) {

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
  mc_thresholds <- dplyr::left_join(
    mc_thresholds, .event_limits(his, heat_var, cold_var, hot_q, cold_q), by = "id")

  his.stats <- .compute_timeseries_stats(
    data = his,
    variables = variables,
    mc_thresholds = mc_thresholds,
    heat_var = heat_var,
    cold_var = cold_var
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
    summary = his.stats$summary,
    cor = his.stats$cor %>% dplyr::rename(Observed = "value"),
    cor.cond = his.stats$cor.cond %>% dplyr::rename(Observed = "value")
  )
}

#' Summarize simulated weather data
#' @keywords internal
.summarize_simulated_data <- function(daily_sim, n_realizations, variables, mc_thresholds,
                                      year_start_month = 1L,
                                      heat_var = NULL, cold_var = NULL,
                                      parallel = FALSE, n_cores = NULL, seed = NULL,
                                      verbose = FALSE) {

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

  n_cores_use <- n_cores
  if (is.null(n_cores_use)) {
    n_cores_use <- parallel::detectCores(logical = FALSE)
    if (!is.finite(n_cores_use) || n_cores_use < 1L) {
      n_cores_use <- 1L
    }
  }
  n_cores_use <- min(as.integer(n_cores_use), n_realizations)
  use_parallel <- isTRUE(parallel) && n_cores_use > 1L && n_realizations > 1L

  cores_note <- if (use_parallel) paste0(" on ", n_cores_use, " cores") else ""  # nolint: object_usage_linter. used in a .log() glue string
  .log("Summarizing simulated data{cores_note}", verbose = verbose, tag = "EVAL")

  if (use_parallel) {
    cl <- parallel::makeCluster(n_cores_use)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(weathergenr)) })
    if (!is.null(seed)) {
      parallel::clusterSetRNGStream(cl, seed)
    }
    sim.stats.list <- parallel::parLapply(
      cl,
      # Without names, as in the sequential branch, so realizations are numbered.
      unname(daily_sim[seq_len(n_realizations)]),
      .summarize_one_realization,
      variables = variables,
      mc_thresholds = mc_thresholds,
      sim.datemat = sim.datemat,
      heat_var = heat_var,
      cold_var = cold_var
    )
  } else {
    sim.stats.list <- vector("list", n_realizations)
    for (i in seq_len(n_realizations)) {
      sim.stats.list[[i]] <- .summarize_one_realization(
        sim_i = daily_sim[[i]],
        variables = variables,
        mc_thresholds = mc_thresholds,
        sim.datemat = sim.datemat,
        heat_var = heat_var,
        cold_var = cold_var
      )
      .log_progress(i, n_realizations, tag = "EVAL", verbose = verbose)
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

    summary = lapply(sim.stats.list, `[[`, "summary"),

    cor.cond = dplyr::bind_rows(lapply(sim.stats.list, `[[`, "cor.cond"), .id = "rlz") %>%
      dplyr::rename(Simulated = "value")
  )
}

#' Summarize one simulated realization
#'
#' Kept at package level: a function defined inside `.summarize_simulated_data()`
#' would carry the data of all realizations to every worker.
#'
#' @param sim_i List of data frames, one per grid cell, of one realization.
#' @param sim.datemat Data frame with the year, month and day of every date.
#' @inheritParams .compute_timeseries_stats
#' @return The list returned by `.compute_timeseries_stats()`.
#' @keywords internal
.summarize_one_realization <- function(sim_i, variables, mc_thresholds, sim.datemat,
                                       heat_var, cold_var) {
  sim_i <- dplyr::bind_rows(sim_i, .id = "id")
  sim_i <- dplyr::mutate(sim_i, id = as.integer(.data$id))
  sim_i <- dplyr::left_join(sim_i, sim.datemat, by = "date")

  .compute_timeseries_stats(
    data = sim_i,
    variables = variables,
    mc_thresholds = mc_thresholds,
    heat_var = heat_var,
    cold_var = cold_var
  )
}

#' Compute time series statistics
#'
#' @param data Data frame with daily values and a `date` column.
#' @param variables Character vector of variable names to summarize.
#' @param mc_thresholds Data frame of wet-day thresholds by grid and month.
#' @return List of seasonal, monthly, and annual stats plus wet/dry and correlation data.
#' @keywords internal
.compute_timeseries_stats <- function(data, variables, mc_thresholds,
                                      heat_var = NULL, cold_var = NULL) {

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
    dplyr::summarize(value = max(.data$n_days, 0L), .groups = "drop")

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
    min_pairs = 50
  )

  list(
    stats.season = stats.season,
    stats.mon.aavg = stats.mon.aavg,
    stats.annual.aavg = stats.annual.aavg,
    wetdry = wetdry,
    longest = longest,
    summary = .summarize_years(data_th, spells, variables, heat_var, cold_var),
    cor = cor.data,
    cor.cond = cor.cond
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

  # Same fallback as the day counts: without a usable threshold, wet is > 0.
  threshold <- ifelse(is.finite(data$wet.th) & data$wet.th > 0, data$wet.th, 0)
  runs <- .find_runs(data, data$precip > threshold)

  dplyr::tibble(
    id = runs$id,
    year = runs$year,
    mon = runs$mon,
    wet = runs$state,
    n_days = runs$n_days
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

  # The same variable in two grid cells, and two variables in one grid cell
  stats.crosscor <- dplyr::filter(stats.allcor, .data$variable1 == .data$variable2)
  stats.intercor <- stats.allcor %>%
    dplyr::filter(.data$variable1 != .data$variable2) %>%
    dplyr::mutate(
      variable = paste(pmin(.data$variable1, .data$variable2),
                       pmax(.data$variable1, .data$variable2), sep = ":")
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
      dplyr::summarize(
        rank = list(seq_len(n_years)),
        value = list(stats::quantile(.data$value, (seq_len(n_years) - 0.5) / n_years,
                                     type = 5, names = FALSE)),
        .groups = "drop"
      ) %>%
      tidyr::unnest(dplyr::all_of(c("rank", "value")))
  }
  dplyr::inner_join(
    dplyr::rename(ranked(sim), Simulated = "value"),
    dplyr::rename(ranked(obs), Observed = "value"),
    by = c("id", "stat", "rank")
  ) %>%
    dplyr::mutate(variable = "precip", type = "longest")
}
