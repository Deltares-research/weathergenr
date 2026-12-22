# Correlations of daily anomalies between grid cells and between variables.

#' Correlate monthly anomalies between grid cells and between variables
#'
#' Computes only the pairs that the evaluation reports: the same variable in two
#' grid cells, and two variables in the same grid cell.
#'
#' @param data Data frame with `date`, `id`, `mon` and the variables.
#' @param variables Character vector of variable names to correlate.
#' @return Data frame with one row per pair: `id1`, `variable1`, `id2`,
#'   `variable2` and `value`.
#' @keywords internal
.compute_anomaly_correlations <- function(data, variables) {

  days <- .daily_matrices(data, variables)
  anomalies <- lapply(days$values, .monthly_anomalies, mon = days$mon)
  n_ids <- length(days$ids)
  n_vars <- length(variables)

  # Two grid cells, the same variable
  between_cells <- lapply(seq_len(n_vars), function(k) {
    r <- .cor_matrix(anomalies[[k]])
    pair <- which(upper.tri(r), arr.ind = TRUE)
    data.frame(i1 = pair[, 1L], v1 = rep(k, nrow(pair)), i2 = pair[, 2L], v2 = rep(k, nrow(pair)),
               value = r[pair], row.names = NULL)
  })

  # Two variables, the same grid cell
  pair <- which(upper.tri(diag(n_vars)), arr.ind = TRUE)
  between_variables <- lapply(seq_len(n_ids), function(i) {
    r <- .cor_matrix(vapply(anomalies, function(x) x[, i], numeric(length(days$mon))))
    data.frame(i1 = rep(i, nrow(pair)), v1 = pair[, 1L], i2 = rep(i, nrow(pair)), v2 = pair[, 2L],
               value = r[pair], row.names = NULL)
  })

  out <- do.call(rbind, c(between_cells, between_variables))
  out <- out[order(out$i2, out$v2, out$i1, out$v1), ]
  dplyr::tibble(
    id1 = as.character(days$ids)[out$i1],
    variable1 = variables[out$v1],
    id2 = as.character(days$ids)[out$i2],
    variable2 = variables[out$v2],
    value = out$value
  )
}

#' Conditional precip-X correlations within each grid
#'
#' Days are split into wet and dry on their actual precipitation. Monthly means
#' are then subtracted within the days of each regime, so a correlation reflects
#' day-to-day departures and not the seasonal cycle of that regime.
#'
#' @param data Data frame with daily values and `date`/`id`/`mon` columns.
#' @param variables Character vector of variable names (must include `"precip"`).
#' @param mc_thresholds Optional wet-day thresholds (required for `wet_def = "monthly_quantile"`).
#' @param wet_def Wet-day definition: `"gt0"` or `"monthly_quantile"`.
#' @param use_anom Logical; subtract the monthly means of the regime's days before correlation.
#' @param use_log_precip_on_wet Logical; apply `log1p` to precip on wet days.
#' @param min_pairs Minimum number of paired values required to report a correlation.
#' @return Data frame of conditional correlations by grid, regime, and variable.
#' @keywords internal
.compute_conditional_precip_correlations <- function(data,
                                                     variables,
                                                     mc_thresholds = NULL,
                                                     wet_def = c("gt0", "monthly_quantile"),
                                                     use_anom = TRUE,
                                                     use_log_precip_on_wet = TRUE,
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

  days <- .daily_matrices(data, c("precip", targets))

  # As for the day counts: without a usable threshold, a day is wet above 0.
  limits <- matrix(0, nrow = 12L, ncol = length(days$ids))
  if (wet_def == "monthly_quantile") {
    if (is.null(mc_thresholds)) stop("mc_thresholds required when wet_def='monthly_quantile'", call. = FALSE)
    at <- cbind(mc_thresholds$mon, match(mc_thresholds$id, days$ids))
    usable <- !is.na(at[, 2L]) & is.finite(mc_thresholds$wet.th) & mc_thresholds$wet.th > 0
    limits[at[usable, , drop = FALSE]] <- mc_thresholds$wet.th[usable]
  }

  results <- lapply(seq_along(days$ids), function(i) {
    daily <- vapply(days$values, function(x) x[, i], numeric(length(days$mon)))
    wet <- daily[, "precip"] > limits[days$mon, i]
    log_daily <- daily
    if (use_log_precip_on_wet) log_daily[, "precip"] <- log1p(pmax(daily[, "precip"], 0))

    # Correlations on the days of a regime, less the monthly means of those days
    regime <- function(values, keep) {
      values <- values[keep, , drop = FALSE]
      n <- colSums(!is.na(values[, "precip"]) & !is.na(values[, targets, drop = FALSE]))
      value <- rep(NA_real_, length(targets))
      if (any(n >= max(min_pairs, 2L))) {
        if (use_anom) values <- .monthly_anomalies(values, days$mon[keep])
        value <- .cor_matrix(values)["precip", targets]
        value[n < min_pairs] <- NA
      }
      list(value = value, n = as.integer(n))
    }
    found <- list(
      regime(daily, seq_along(wet)), regime(log_daily, which(wet)), regime(daily, which(!wet))
    )
    list(value = do.call(rbind, lapply(found, `[[`, "value")),
         n = do.call(rbind, lapply(found, `[[`, "n")))
  })

  # Each result has one row per regime and one column per variable.
  shape <- expand.grid(regime = c("all", "wet", "dry"), variable = targets, id = seq_along(days$ids),
                       stringsAsFactors = FALSE)
  dplyr::tibble(
    id1 = days$ids[shape$id],
    variable1 = "precip",
    id2 = days$ids[shape$id],
    variable2 = shape$variable,
    regime = shape$regime,
    transform = ifelse(shape$regime == "wet" & use_log_precip_on_wet, "log1p_precip", "precip"),
    value = unlist(lapply(results, `[[`, "value"), use.names = FALSE),
    n = unlist(lapply(results, `[[`, "n"), use.names = FALSE)
  )
}

#' Arrange daily values as one matrix per variable
#'
#' One row per day and one column per grid cell, so that a column is the series
#' of a cell and a statistic of all cells takes one matrix operation.
#'
#' @param data Data frame with one row per grid cell and day, and columns `id`,
#'   `date`, `mon` and `variables`. All grid cells share the same dates.
#' @param variables Character vector of column names.
#' @return List with `ids`, the grid cells in column order; `mon`, the month of
#'   each row; and `values`, a list of matrices named by variable.
#' @keywords internal
.daily_matrices <- function(data, variables) {
  data <- .sort_days(data)
  ids <- unique(data$id)
  n_days <- nrow(data) / length(ids)
  if (any(tabulate(match(data$id, ids)) != n_days)) {
    stop("All grid cells must have the same number of days", call. = FALSE)
  }
  list(
    ids = ids,
    mon = data$mon[seq_len(n_days)],
    values = lapply(
      stats::setNames(variables, variables),
      function(v) matrix(as.numeric(data[[v]]), nrow = n_days)
    )
  )
}

#' Sort daily data by grid cell and date
#'
#' @param data Data frame with columns `id` and `date`.
#' @return `data` in the order of `id` and `date`; unchanged when already sorted.
#' @keywords internal
.sort_days <- function(data) {
  id <- as.numeric(data$id)
  date <- as.numeric(data$date)
  n <- length(id)
  same <- id[-1] == id[-n]
  if (all((same & date[-1] >= date[-n]) | id[-1] > id[-n])) return(data)
  data[order(id, date), , drop = FALSE]
}

#' Subtract the monthly mean of each column
#'
#' @param x Matrix with one row per day.
#' @param mon Month of each row.
#' @return Matrix of departures from the mean of all days of the same month and
#'   column; missing values are ignored and stay missing.
#' @keywords internal
.monthly_anomalies <- function(x, mon) {
  row <- match(mon, sort(unique(mon)))
  days <- rowsum(1 * !is.na(x), mon)
  # The second pass removes the rounding error of the first mean, so that a
  # constant series gives anomalies of exactly zero.
  for (pass in 1:2) {
    x <- x - (rowsum(x, mon, na.rm = TRUE) / days)[row, , drop = FALSE]
  }
  x
}

#' Correlate the columns of a matrix
#'
#' @param x Matrix with one row per day.
#' @return Matrix of Pearson correlations over the days on which both columns
#'   have a value, `NA` for a constant column.
#' @keywords internal
.cor_matrix <- function(x) {
  # A constant column gives the NA that is wanted here, and a warning.
  suppressWarnings(
    stats::cor(x, use = if (anyNA(x)) "pairwise.complete.obs" else "everything")
  )
}
