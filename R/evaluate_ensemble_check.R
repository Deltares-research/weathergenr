# Statistics of a daily series as a whole, and the two tables built from them:
# the ensemble check, which places each observed value among the realizations,
# and the realization summary, which says how each realization differs from the
# observed record.

# Shortest run of hot or cold days that counts as a heat wave or cold spell.
.EVENT_MIN_DAYS <- 3L

# Lengths in years of the driest and wettest multi-year means. A k-year mean is
# reported only when the observed record has at least .YEARS_PER_WINDOW * k years.
.MULTI_YEAR_WINDOWS <- c(1L, 3L, 5L, 10L)
.YEARS_PER_WINDOW <- 3L

# The sampling range of the record: its years are drawn with replacement
# .RESAMPLE_N times, and the range holds the central 95 percent of the results.
# Shorter records than .RESAMPLE_MIN_YEARS get no range.
.RESAMPLE_N <- 1000L
.RESAMPLE_MIN_YEARS <- 10L

.sum_or_na <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
.max_or_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
.min_or_na <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
.mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

#' Find runs of consecutive days in one state
#'
#' Finds runs in the continuous daily series of each grid cell, so a run can
#' cross month and year boundaries. February 28 and March 1 are consecutive. A
#' run is complete when both neighbouring days are present and in another state.
#'
#' @param data Data frame with one row per grid cell and day, and columns `id`,
#'   `date`, `year` and `mon`.
#' @param state Vector with the state of each row of `data`; `NA` ends a run.
#' @param complete Logical. Keep only complete runs.
#' @return Data frame with one row per run: `id`, the `year` and `mon` it starts
#'   in, its `state`, and `n_days`, its length.
#' @keywords internal
.find_runs <- function(data, state, complete = TRUE) {

  ord <- order(data$id, data$date)
  data <- data[ord, , drop = FALSE]
  state <- state[ord]
  n <- nrow(data)
  observed <- !is.na(state)

  # A two-day step from the 28th to the 1st can only skip February 29.
  step <- as.numeric(diff(data$date))
  day <- .date_parts(data$date)$day
  leap_step <- step == 2 & day[-n] == 28L & day[-1] == 1L
  linked <- diff(data$id) == 0 & (step == 1 | leap_step) &
    observed[-n] & observed[-1]

  same_run <- linked & state[-n] == state[-1]
  first <- which(c(TRUE, !same_run))
  last <- which(c(!same_run, TRUE))
  if (isTRUE(complete)) {
    keep <- c(FALSE, linked)[first] & c(linked, FALSE)[last]
    first <- first[keep]
    last <- last[keep]
  }

  dplyr::tibble(
    id = data$id[first],
    year = data$year[first],
    mon = data$mon[first],
    state = state[first],
    n_days = last - first + 1L
  )
}

#' Limits of hot and cold days in each grid cell
#'
#' @param his Observed daily data with an `id` column.
#' @param heat_var,cold_var Names of the variables that define hot and cold
#'   days, or `NULL`.
#' @param hot_q,cold_q Quantiles of the observed daily values.
#' @return Data frame with `id`, `hot.th` and `cold.th`; a limit is `NA` without
#'   its variable.
#' @keywords internal
.event_limits <- function(his, heat_var, cold_var, hot_q, cold_q) {
  limit <- function(variable, q) {
    if (is.null(variable)) return(rep(NA_real_, length(unique(his$id))))
    as.numeric(tapply(his[[variable]], his$id, stats::quantile, q, names = FALSE, na.rm = TRUE))
  }
  dplyr::tibble(
    id = sort(unique(his$id)),
    hot.th = limit(heat_var, hot_q),
    cold.th = limit(cold_var, cold_q)
  )
}

# Sum over the k days that end on each day; NA until k days are available.
.rolling_sum <- function(x, k) {
  if (length(x) < k) return(rep(NA_real_, length(x)))
  as.numeric(stats::filter(x, rep(1, k), sides = 1))
}

# Remove a linear trend from a yearly series and keep its mean.
.detrend <- function(x) {
  ok <- is.finite(x)
  if (sum(ok) < 3L) return(x)
  t <- seq_along(x)
  slope <- stats::cov(t[ok], x[ok]) / stats::var(t[ok])
  x - slope * (t - mean(t[ok]))
}

#' Summarize one daily series by year
#'
#' @param data Daily data of all grid cells with `id`, `date`, `year`, `mon`,
#'   the variables, and the limits `wet.th`, `very_wet.th`, `hot.th` and
#'   `cold.th`.
#' @param spells Data frame returned by `.find_spells()` for `data`.
#' @param variables Character vector of variable names.
#' @param heat_var,cold_var Names of the variables that define hot and cold
#'   days, or `NULL`.
#' @return List with `yearly`, a data frame with one row per year; `record`,
#'   statistics of the series as a whole; and `n_cells`. In `yearly`, `precip` is
#'   the annual total and the other variables are annual means, all averaged over
#'   the grid cells; `wet_days`, `very_wet_days`, `max_1` and `max_5` are
#'   averages over the grid cells; the `_len` and `_n` columns are the summed
#'   lengths and the numbers of the spells or events that start in the year, over
#'   all grid cells.
#' @keywords internal
.summarize_years <- function(data, spells, variables, heat_var = NULL, cold_var = NULL) {

  data <- data[order(data$id, data$date), , drop = FALSE]
  others <- setdiff(variables, "precip")

  # The same rule as the wet-day counts: without a usable limit, wet is > 0.
  wet_limit <- ifelse(is.finite(data$wet.th) & data$wet.th > 0, data$wet.th, 0)
  data$.wet <- data$precip > wet_limit
  data$.very_wet <- data$precip > data$very_wet.th
  data$.five <- stats::ave(data$precip, data$id, FUN = function(p) .rolling_sum(p, 5L))

  yearly <- data %>%
    dplyr::group_by(.data$id, .data$year) %>%
    dplyr::summarize(
      wet_days = .sum_or_na(.data$.wet),
      very_wet_days = .sum_or_na(.data$.very_wet),
      max_1 = .max_or_na(.data$precip),
      max_5 = .max_or_na(.data$.five),
      dplyr::across(dplyr::all_of(others), .mean_or_na),
      # Last, because a summary replaces the daily column of the same name.
      precip = .sum_or_na(.data$precip),
      .groups = "drop"
    ) %>%
    dplyr::select(-dplyr::all_of("id")) %>%
    dplyr::group_by(.data$year) %>%
    dplyr::summarize(dplyr::across(dplyr::everything(), .mean_or_na), .groups = "drop") %>%
    dplyr::arrange(.data$year)

  for (v in others) yearly[[paste0(v, ".detrended")]] <- .detrend(yearly[[v]])

  runs <- list(dry = spells[!spells$wet, , drop = FALSE], wet = spells[spells$wet, , drop = FALSE])
  events <- function(state) {
    found <- .find_runs(data, state, complete = FALSE)
    found[found$state %in% TRUE & found$n_days >= .EVENT_MIN_DAYS, , drop = FALSE]
  }
  if (!is.null(heat_var)) runs$heat <- events(data[[heat_var]] > data$hot.th)
  if (!is.null(cold_var)) runs$cold <- events(data[[cold_var]] < data$cold.th)

  for (name in names(runs)) {
    at <- match(yearly$year, sort(unique(runs[[name]]$year)))
    per_year <- function(x) {
      out <- as.numeric(x)[at]
      out[is.na(out)] <- 0
      out
    }
    yearly[[paste0(name, "_len")]] <- per_year(tapply(runs[[name]]$n_days, runs[[name]]$year, sum))
    yearly[[paste0(name, "_n")]] <- per_year(tapply(runs[[name]]$n_days, runs[[name]]$year, length))
  }

  # The longest run of each grid cell that has one, averaged over those cells.
  longest <- function(x) if (nrow(x) == 0L) NA_real_ else mean(tapply(x$n_days, x$id, max))
  record <- c(
    wettest_day_record = .mean_or_na(tapply(data$precip, data$id, .max_or_na)),
    vapply(runs, longest, numeric(1))
  )

  list(yearly = as.data.frame(yearly), record = record, n_cells = length(unique(data$id)))
}

# Statistics that do not depend on the order of the years, so that they can be
# recomputed for resampled years.
.order_free_statistics <- function(yearly, n_cells, others) {
  mean_length <- function(name) {
    n <- sum(yearly[[paste0(name, "_n")]])
    if (n > 0) sum(yearly[[paste0(name, "_len")]]) / n else NA_real_
  }
  per_year <- function(name) sum(yearly[[paste0(name, "_n")]]) / (nrow(yearly) * n_cells)

  out <- c(
    precip_annual_mean = .mean_or_na(yearly$precip),
    precip_annual_sd = stats::sd(yearly$precip, na.rm = TRUE),
    wet_days = .mean_or_na(yearly$wet_days),
    very_wet_days = .mean_or_na(yearly$very_wet_days),
    dry_spell_mean = mean_length("dry"),
    wet_spell_mean = mean_length("wet"),
    wettest_day_mean = .mean_or_na(yearly$max_1),
    wettest_5day_mean = .mean_or_na(yearly$max_5)
  )
  for (v in others) {
    out[[paste0(v, "_annual_mean")]] <- .mean_or_na(yearly[[v]])
    out[[paste0(v, "_annual_sd")]] <- stats::sd(yearly[[paste0(v, ".detrended")]], na.rm = TRUE)
  }
  if ("heat_n" %in% names(yearly)) {
    out[["heat_waves"]] <- per_year("heat")
    out[["heat_wave_mean"]] <- mean_length("heat")
  }
  if ("cold_n" %in% names(yearly)) {
    out[["cold_spells"]] <- per_year("cold")
    out[["cold_spell_mean"]] <- mean_length("cold")
  }
  out
}

# All statistics of one series, in no particular order.
.series_statistics <- function(series, others, windows) {
  x <- series$yearly$precip
  n <- length(x)

  lag1 <- NA_real_
  if (n >= 3L && all(is.finite(x)) && stats::sd(x[-1]) > 0 && stats::sd(x[-n]) > 0) {
    lag1 <- stats::cor(x[-1], x[-n])
  }
  multi_year <- unlist(lapply(windows, function(k) {
    means <- if (k == 1L) x else if (n < k) NA_real_ else .rolling_sum(x, k)[-seq_len(k - 1L)] / k
    stats::setNames(c(.min_or_na(means), .max_or_na(means)), paste0(c("driest_", "wettest_"), k, "yr"))
  }))
  record <- series$record
  names(record) <- c(
    wettest_day_record = "wettest_day_record", dry = "dry_spell_longest", wet = "wet_spell_longest",
    heat = "heat_wave_longest", cold = "cold_spell_longest"
  )[names(record)]

  c(.order_free_statistics(series$yearly, series$n_cells, others),
    precip_annual_lag1 = lag1, multi_year, record)
}

# The statistics of the ensemble check in the order they are reported: their
# labels, whether a realization's difference from the record is a percentage or,
# for lengths in days, means of other variables and the correlation, absolute,
# whether they depend on the length of the series, and whether they can be
# recomputed for resampled years.
.ensemble_registry <- function(variables, variable_labels, windows, heat_var, cold_var) {
  row <- function(statistic, label, difference = "percent", length_dependent = FALSE,
                  resampled = !length_dependent) {
    data.frame(statistic = statistic, label = label, difference = difference,
               length_dependent = length_dependent, resampled = resampled)
  }
  multi_year <- function(prefix, word) {
    lapply(windows, function(k) {
      row(paste0(prefix, k, "yr"),
          if (k == 1L) paste(word, "year") else paste0(word, " ", k, "-year mean"),
          length_dependent = TRUE)
    })
  }
  others <- setdiff(variables, "precip")
  labels <- stats::setNames(variable_labels, variables)
  # Labels follow "Annual"; a variable's own name keeps its spelling.
  given <- labels != variables
  labels[given] <- vapply(labels[given], .lower_first, character(1))

  rows <- c(
    list(
      row("precip_annual_mean", "Annual precipitation, mean"),
      row("precip_annual_sd", "Annual precipitation, SD"),
      row("precip_annual_lag1", "Annual precipitation, lag-1 correlation", "absolute", resampled = FALSE)
    ),
    multi_year("driest_", "Driest"),
    multi_year("wettest_", "Wettest"),
    list(
      row("wet_days", "Wet days per year"),
      row("very_wet_days", "Very wet days per year"),
      row("dry_spell_mean", "Dry spell, mean length (days)", "absolute"),
      row("dry_spell_longest", "Dry spell, longest (days)", "absolute", length_dependent = TRUE),
      row("wet_spell_mean", "Wet spell, mean length (days)", "absolute"),
      row("wet_spell_longest", "Wet spell, longest (days)", "absolute", length_dependent = TRUE),
      row("wettest_day_mean", "Wettest day of the year, mean"),
      row("wettest_day_record", "Wettest day of the record", length_dependent = TRUE),
      row("wettest_5day_mean", "Wettest 5 days of the year, mean")
    ),
    unlist(lapply(others, function(v) {
      list(
        row(paste0(v, "_annual_mean"), paste0("Annual ", labels[[v]], ", mean"), "absolute"),
        row(paste0(v, "_annual_sd"), paste0("Annual ", labels[[v]], ", SD without trend"))
      )
    }), recursive = FALSE),
    if (!is.null(heat_var)) list(
      row("heat_waves", "Heat waves per year"),
      row("heat_wave_mean", "Heat wave, mean length (days)", "absolute"),
      row("heat_wave_longest", "Heat wave, longest (days)", "absolute", length_dependent = TRUE)
    ),
    if (!is.null(cold_var)) list(
      row("cold_spells", "Cold spells per year"),
      row("cold_spell_mean", "Cold spell, mean length (days)", "absolute"),
      row("cold_spell_longest", "Cold spell, longest (days)", "absolute", length_dependent = TRUE)
    )
  )
  do.call(rbind, rows)
}

#' Build the ensemble check and the realization summary
#'
#' @param obs,sims The yearly summary of the observed series, and a list with
#'   that of each realization, as returned by `.summarize_years()`.
#' @param variables,variable_labels Variable names and their labels.
#' @param heat_var,cold_var Names of the variables that define hot and cold
#'   days, or `NULL`.
#' @param seed Optional integer seed for the resampling of the observed years.
#' @return List with the data frames `ensemble_check` and `fit_summary`
#'   described in [evaluate_weather_generator()].
#' @keywords internal
.ensemble_tables <- function(obs, sims, variables, variable_labels,
                             heat_var = NULL, cold_var = NULL, seed = NULL) {

  others <- setdiff(variables, "precip")
  n_obs <- nrow(obs$yearly)
  n_sim <- nrow(sims[[1L]]$yearly)
  windows <- .MULTI_YEAR_WINDOWS[n_obs >= .YEARS_PER_WINDOW * .MULTI_YEAR_WINDOWS]

  registry <- .ensemble_registry(variables, variable_labels, windows, heat_var, cold_var)
  keys <- registry$statistic
  observed <- .series_statistics(obs, others, windows)[keys]
  simulated <- vapply(sims, function(s) .series_statistics(s, others, windows)[keys], observed)
  simulated <- matrix(simulated, nrow = length(keys), dimnames = list(keys, NULL))

  # Statistics that grow with the length of a series are compared only between
  # series of the same length.
  comparable <- !(registry$length_dependent & n_obs != n_sim)

  # Sampling range of the record, for series as long as a realization.
  low <- high <- stats::setNames(rep(NA_real_, length(keys)), keys)
  if (n_obs >= .RESAMPLE_MIN_YEARS) {
    if (!is.null(seed)) .set_seed_fixed_kind(seed)
    free <- keys[registry$resampled]
    draws <- vapply(seq_len(.RESAMPLE_N), function(i) {
      rows <- sample.int(n_obs, n_sim, replace = TRUE)
      .order_free_statistics(obs$yearly[rows, , drop = FALSE], obs$n_cells, others)[free]
    }, numeric(length(free)))
    draws <- matrix(draws, nrow = length(free))
    low[free] <- apply(draws, 1L, stats::quantile, 0.025, names = FALSE, na.rm = TRUE)
    high[free] <- apply(draws, 1L, stats::quantile, 0.975, names = FALSE, na.rm = TRUE)
  }
  outside <- !is.na(simulated) & !is.na(low) & (simulated < low | simulated > high)

  check <- data.frame(
    statistic = keys,
    label = registry$label,
    observed = unname(observed),
    median = apply(simulated, 1L, function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)),
    min = apply(simulated, 1L, .min_or_na),
    max = apply(simulated, 1L, .max_or_na),
    bias = NA_real_,
    n_above = ifelse(comparable & !is.na(observed), rowSums(simulated > observed, na.rm = TRUE), NA),
    n_realizations = ncol(simulated),
    record_low = unname(low),
    record_high = unname(high),
    n_outside = ifelse(is.na(low), NA, rowSums(outside)),
    difference = registry$difference,
    comparable = comparable,
    row.names = NULL
  )

  # How each realization differs from the record.
  differences <- simulated - observed
  percent <- registry$difference == "percent"
  differences[percent, ] <- 100 * differences[percent, , drop = FALSE] /
    ifelse(observed[percent] == 0, NA, observed[percent])
  differences[!comparable, ] <- NA

  bias <- check$median - check$observed
  bias[percent] <- 100 * bias[percent] / ifelse(observed[percent] == 0, NA, observed[percent])
  check$bias <- ifelse(comparable, bias, NA)

  realizations <- paste0("rlz_", seq_len(ncol(simulated)))
  colnames(differences) <- realizations
  fit_summary <- data.frame(
    check[c("statistic", "label", "observed", "difference")],
    differences,
    outside_range = apply(outside, 1L, function(x) paste(realizations[x], collapse = ", ")),
    row.names = NULL
  )

  # A statistic that is missing for the record and every realization says nothing.
  empty <- is.na(check$observed) & is.na(check$median)
  list(
    ensemble_check = check[!empty, , drop = FALSE],
    fit_summary = fit_summary[!empty, , drop = FALSE]
  )
}

#' Lay out the realization summary for its CSV file
#'
#' Puts the confidence interval of the record and the number of realizations
#' outside it next to the observed value, and rounds the numbers. Observed values
#' and intervals keep three significant digits, or whole numbers when larger.
#' Differences keep one decimal in percent and two in the unit of the statistic.
#' @param fit,check Data frames `fit_summary` and `ensemble_check` returned by
#'   `.ensemble_tables()`.
#' @return Data frame with the columns `statistic`, `label`, `observed`,
#'   `ci_95`, `outside_ci`, `unit` and one per realization.
#' @keywords internal
#' @noRd
.fit_summary_csv <- function(fit, check) {
  check <- check[match(fit$statistic, check$statistic), , drop = FALSE]
  decimals <- function(x) {
    size <- abs(signif(x, 3))
    pmax(0, 2 - floor(log10(ifelse(is.na(size) | size == 0, 1, size))))
  }
  text <- function(x) mapply(function(v, d) formatC(v, format = "f", digits = d), x, decimals(x))
  percent <- fit$difference == "percent"

  out <- data.frame(
    statistic = fit$statistic,
    label = fit$label,
    observed = round(fit$observed, decimals(fit$observed)),
    ci_95 = ifelse(is.na(check$record_low), "-", paste(text(check$record_low), "to", text(check$record_high))),
    outside_ci = ifelse(is.na(check$n_outside), "-", paste(check$n_outside, "of", check$n_realizations)),
    unit = ifelse(percent, "%", vapply(fit$statistic, .statistic_unit, character(1)))
  )
  for (name in grep("^rlz_[0-9]+$", names(fit), value = TRUE)) {
    out[[name]] <- round(fit[[name]], ifelse(percent, 1, 2))
  }
  out
}

# Unit of a statistic whose differences are not in percent. Plain ASCII, because
# Excel misreads a degree sign in a CSV file. The package does not know the units
# of variables other than its own.
.statistic_unit <- function(statistic) {
  if (statistic == "precip_annual_lag1") return("-")
  if (grepl("^(dry_spell|wet_spell|heat_wave|cold_spell)_(mean|longest)$", statistic)) return("days")
  known <- .VARIABLE_NAMES[[sub("_annual_mean$", "", statistic)]]
  if (is.null(known)) "data unit" else sub("\u00b0", "deg", known[["unit"]], fixed = TRUE)
}

#' Print the ensemble check
#'
#' Gives the observed value with the 95 percent confidence interval of the
#' record, and the range, median and bias of the realizations. It draws no
#' conclusion: what counts as a good match depends on the study.
#' @param check Data frame `ensemble_check` returned by `.ensemble_tables()`.
#' @return Invisibly returns `check`.
#' @keywords internal
.print_ensemble_check <- function(check) {
  # `digits` significant digits, keeping trailing zeros
  number <- function(x, digits = 3L, sign = FALSE) {
    vapply(x, function(v) {
      if (is.na(v)) return("-")
      v <- signif(v, digits)
      decimals <- if (v == 0) 0 else max(0, digits - 1 - floor(log10(abs(v))))
      paste0(if (sign && v > 0) "+", formatC(v, format = "f", digits = decimals, big.mark = ","))
    }, character(1), USE.NAMES = FALSE)
  }
  span <- function(low, high) ifelse(is.na(low) | is.na(high), "-", paste(number(low), "to", number(high)))
  bias <- ifelse(is.na(check$bias), "-",
                 ifelse(check$difference == "percent", sprintf("%+.1f%%", check$bias), number(check$bias, 2L, sign = TRUE)))

  columns <- list(
    c("", "Statistic", check$label),
    c("", "Value", number(check$observed)),
    c("", "95% CI", span(check$record_low, check$record_high)),
    c("", "Range", span(check$min, check$max)),
    c("", "Median", number(check$median)),
    c("", "Bias", bias)
  )
  widths <- vapply(columns, function(x) max(nchar(x)), integer(1))
  gap <- c("", "  ", "   ", "    ", "   ", "   ")
  # A group heading spans the columns of its group
  over <- function(label, j) {
    fill <- sum(widths[j], nchar(gap)[j[-1L]]) - nchar(label) - 2L
    paste0(strrep("-", fill %/% 2L), " ", label, " ", strrep("-", fill - fill %/% 2L))
  }
  heading <- paste0(strrep(" ", widths[1L]), gap[2L], over("Observed", 2:3), gap[4L], over("Simulated", 4:6))
  rows <- lapply(seq_along(columns), function(j) {
    paste0(gap[[j]], formatC(columns[[j]][-1L], width = widths[[j]], flag = if (j == 1L) "-" else ""))
  })
  rows <- do.call(paste0, rows)

  cat("\n Ensemble check: observed record and", check$n_realizations[1L], "realizations\n\n")
  cat(paste0(" ", c(heading, rows[1L], strrep("-", nchar(rows[1L])), rows[-1L]), "\n"), sep = "")
  cat("\n 95% CI: confidence interval of the observed value, from resampling the observed years;",
      "\n   - where the statistic depends on the order of the years or is an extreme of the record.",
      "\n Range, Median: lowest to highest realization, and their median.",
      "\n Bias: simulated median minus observed value, in % of the observed value or, without %,",
      "\n   in the unit of the statistic.\n\n")
  invisible(check)
}

#' Choose the variables that define hot and cold days
#'
#' @param vars Character vector of the evaluated variables.
#' @param heat_var,cold_var A variable name, or `NULL` to choose one.
#' @param hot_q,cold_q Quantiles to validate.
#' @return List with `heat` and `cold`, each a variable name or `NULL` when no
#'   suitable variable is evaluated.
#' @keywords internal
.resolve_event_variables <- function(vars, heat_var = NULL, cold_var = NULL,
                                     hot_q = 0.95, cold_q = 0.05) {
  for (name in c("hot_q", "cold_q")) {
    q <- get(name)
    if (!is.numeric(q) || length(q) != 1L || !is.finite(q) || q <= 0 || q >= 1) {
      stop("'", name, "' must be a single number between 0 and 1", call. = FALSE)
    }
  }
  choose <- function(given, name, defaults) {
    if (is.null(given)) {
      found <- intersect(defaults, vars)
      return(if (length(found) > 0L) found[[1L]] else NULL)
    }
    if (!is.character(given) || length(given) != 1L || !given %in% setdiff(vars, "precip")) {
      stop("'", name, "' must be NULL or one of 'vars' other than \"precip\"", call. = FALSE)
    }
    given
  }
  list(
    heat = choose(heat_var, "heat_var", c("temp_max", "temp")),
    cold = choose(cold_var, "cold_var", c("temp_min", "temp"))
  )
}
