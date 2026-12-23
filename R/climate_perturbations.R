# ==============================================================================
# CLIMATE PERTURBATIONS
# ==============================================================================

#' Apply Monthly Climate Perturbations to Gridded Daily Weather Series
#'
#' @description
#' Applies monthly climate perturbations to daily gridded weather simulations in a
#' modular and physically interpretable way. The function operates independently on
#' precipitation intensity, precipitation occurrence, temperature, and (optionally)
#' potential evapotranspiration (PET).
#'
#' The perturbation workflow is:
#' 1. Construct a simulation-year index from `date` (`1..n_years`).
#' 2. Optionally modify monthly wet-day probabilities within each (year index, month) group.
#' 3. Apply precipitation intensity perturbations to wet days using Gamma-based quantile mapping
#'    via [adjust_precipitation_qm()].
#' 4. Apply temperature perturbations using monthly additive deltas (step change or transient ramp).
#' 5. Optionally recompute PET from perturbed temperature fields.
#'
#' This function is intended for climate stress testing and scenario analysis, where
#' controlled changes in mean climate, variability, and extremes are required while
#' preserving realistic daily structure.
#'
#' @section Year indexing convention (critical):
#' All precipitation perturbations rely on a year index `year_idx = 1..n_years`,
#' derived internally from `date` as `calendar_year - min(calendar_year) + 1`.
#' The absolute calendar year is not passed downstream, but the *counting* is by
#' calendar year, so `n_years` here means the number of distinct calendar years
#' spanned by `date` -- not the generator's `n_years` argument.
#'
#' The two coincide only for a calendar-year run. Under a water year
#' (`year_start_month > 1`), a 20-water-year series spans 21 calendar years, and
#' a factor matrix must then be `21 x 12`; a `20 x 12` matrix is rejected. When
#' in doubt, size matrices from the date vector itself:
#' `length(unique(format(date, "%Y")))`. Supplying a length-12 vector instead of
#' a matrix sidesteps the question entirely, since it applies to every year.
#'
#' @section Transient factors and year-varying matrices:
#' A transient factor `f` specifies the average of a linear ramp from 1 to
#' `2f - 1` before lower-bound clipping. The ramp uses one number per month
#' from the first row of the factor matrix.
#'
#' Supplying a year-varying `n_years x 12` matrix *and* setting the matching
#' transient flag is therefore a contradiction, and it is now an error. Rows
#' `2:n_years` would otherwise be discarded silently, which is how a matrix
#' encoding a 50 percent reduction could come back as no change at all. Either
#' pass a length-12 vector and let the ramp build the path, or set the transient
#' flag to `FALSE` and let the matrix be applied year by year. A matrix whose
#' rows are all identical is equivalent to a vector and remains accepted.
#'
#' @param data List of data.frames, one per grid cell. Each data.frame must contain `precip`,
#'   `temp`, `temp_min`, and `temp_max`. If `compute_pet = TRUE`, a column `pet` is added or
#'   overwritten.
#' @param grid Data frame of grid metadata with `nrow(grid) == length(data)`. Must include a
#'   latitude column: `lat` (preferred) or `y` (legacy).
#' @param date Date vector with length equal to the number of rows in each grid-cell data.frame.
#'   Used to derive month and simulation-year indices.
#' @param precip_mean_factor Numeric vector of length 12 or numeric matrix `(n_years x 12)`. Monthly
#'   multiplicative factors applied to wet-day precipitation mean during intensity perturbation.
#'   Wet-day means from intensity mapping are matched for each calendar month and grid cell over
#'   the full simulation period. For year-varying factors, the period target uses their arithmetic
#'   mean for that month after the lower bound of 0.01 is applied. Subsequent occurrence changes or
#'   precipitation bounds can change the mean.
#' @param precip_var_factor Numeric vector of length 12 or numeric matrix `(n_years x 12)`. Monthly
#'   variance factors for the fitted wet-day Gamma distribution. With
#'   `scale_var_with_mean = TRUE`, they multiply the squared mean factors and
#'   default to 1. The realized variance can differ after the pooled mean correction.
#' @param precip_occurrence_factor Optional numeric vector of length 12 or numeric matrix `(n_years x 12)`.
#'   Multiplicative factors applied to monthly wet-day probability.
#' @param precip_intensity_threshold Numeric scalar `>= 0`. Defines wet days as `precip > precip_intensity_threshold`.
#'   Also passed to [adjust_precipitation_qm()] as `intensity_threshold`. Default is 0.
#' @param temp_delta Numeric vector of length 12. Monthly additive temperature deltas (degC) applied to
#'   `temp`, `temp_min`, and `temp_max`.
#' @param temp_range_factor Optional numeric vector of length 12 or numeric matrix
#'   `(n_years x 12)`. Multiplicative factors applied to the diurnal temperature
#'   range, `temp_max - temp_min`, scaled about its own midpoint so the daily
#'   mean is unchanged. `NULL` (default) leaves the range as it is.
#'
#'   Worth setting deliberately rather than leaving alone. `temp_delta` is added
#'   to `temp`, `temp_min` and `temp_max` alike, so warming on its own leaves the
#'   diurnal range untouched — and the Hargreaves PET used here goes as the
#'   square root of that range. Warming alone therefore moves PET by only about
#'   2.3 percent per degree, while the range is the term that decides how much
#'   more: at +4 degC, PET rises 3.7 percent with the range a tenth smaller,
#'   9.3 percent with it fixed, and 14.7 percent with it a tenth larger. Leaving
#'   this `NULL` is a choice for the middle of that span, not a neutral default,
#'   and it matters wherever PET drives the water balance.
#'
#'   Observed and projected diurnal-range trends vary by region and season, so
#'   there is no defensible non-null default; supply values for the region being
#'   studied, or vary the factor as one of the stress-test dimensions.
#' @param temp_transient Logical. If TRUE, temperature deltas ramp linearly from zero to twice `temp_delta`
#'   across simulation years, preserving the same mean change. Also governs
#'   `temp_range_factor`, which ramps from 1 on the same principle.
#' @param precip_transient Logical. If TRUE, each supplied precipitation mean and variance
#'   factor ramps from 1 to `2f - 1`, averaging to `f` before lower-bound clipping.
#'   When `scale_var_with_mean = TRUE`, the effective variance factor is computed
#'   from the two factors for each year after constructing the ramps.
#' @param precip_occurrence_transient Logical. If TRUE, precipitation occurrence factors ramp linearly across
#'   simulation years.
#' @param compute_pet Logical. If TRUE, recompute PET from perturbed temperature using
#'   [calculate_monthly_pet()].
#' @param pet_method Character string specifying the PET method passed to [calculate_monthly_pet()] (default:
#'   "hargreaves").
#' @param qm_fit_method Character string specifying the Gamma fitting method passed to
#'   [adjust_precipitation_qm()] (e.g., "mme", "mle").
#' @param scale_var_with_mean Logical. If TRUE, precipitation variance scaling is computed as
#'   `var_factor_use = precip_var_factor * precip_mean_factor^2`.
#' @param exaggerate_extremes Logical. If TRUE, amplify upper-tail wet-day precipitation during the intensity
#'   quantile mapping step (forwarded to [adjust_precipitation_qm()]).
#' @param extreme_prob_threshold Numeric scalar in (0, 1). Probability threshold defining the start of the tail
#'   region for amplification in [adjust_precipitation_qm()].
#' @param extreme_k Numeric scalar > 0. Tail exponent controlling amplification strength in
#'   [adjust_precipitation_qm()]. Values > 1 amplify extremes; values in (0, 1) dampen.
#' @param precip_cap_mm_day Optional numeric scalar. Absolute upper cap (mm/day) applied to precipitation after
#'   all perturbations.
#' @param precip_floor_mm_day Optional numeric scalar. Minimum precipitation amount (mm/day) applied to wet days
#'   after perturbation.
#' @param precip_cap_quantile Optional numeric scalar in (0, 1). Quantile-based cap computed from the perturbed
#'   precipitation series and applied as an additional upper bound.
#' @param seed Optional integer. Sets the random seed for reproducible precipitation occurrence perturbations
#'   and any stochastic components.
#' @param verbose Logical. If TRUE, prints progress messages and warnings.
#' @param diagnostic Logical. If TRUE (default), return precipitation quantile-mapping diagnostics from
#'   [adjust_precipitation_qm()] alongside the perturbed data.
#' @param return_plots Logical. If TRUE, return two ggplot comparisons for the
#'   supplied realization. `perturbation_seasonal_cycle` shows calendar-month
#'   means and `perturbation_annual_series` shows means for complete simulation
#'   365-day years, numbered from the first input month. Both show mean daily
#'   precipitation (mm/day) and mean temperature (degC), averaged across grid
#'   cells on paired days. Years with incomplete dates or paired values appear as gaps.
#'   Their captions, see [figure_captions()], call `data` a realization, so adapt
#'   the text if you perturb observations.
#' @param plot_style Optional partial theme and colors for the baseline and
#'   perturbed series. See the Plot styles section of [export_weather_plot()].
#'
#' @return
#' If `diagnostic = TRUE` (default) or `return_plots = TRUE`, a list with:
#' * `data`: list of data.frames (one per grid cell)
#' * `diagnostic`, when requested: per-grid results returned by [adjust_precipitation_qm()], with the large
#'   `adjusted` vector removed
#' * `plots`, when requested: named list of the seasonal and annual comparisons
#'
#' Otherwise, the list of per-grid data.frames is returned directly.
#'
#' @seealso [run_climate_perturbations()] for several scenarios over an ensemble,
#'   [adjust_precipitation_qm()], [calculate_monthly_pet()]
#'
#' @examples
#' nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
#' obs <- read_netcdf(nc_file, var = c("precip", "temp", "temp_min", "temp_max"),
#'                    keep_leap_day = FALSE)
#'
#' # 20 percent less rain on wet days and 2 degrees warmer, for two grid cells
#' future <- apply_climate_perturbations(
#'   data = obs$data[1:2], grid = obs$grid[1:2, ], date = obs$date,
#'   precip_mean_factor = rep(0.8, 12), precip_var_factor = rep(1, 12),
#'   temp_delta = rep(2, 12), seed = 1, verbose = FALSE
#' )
#' colMeans(obs$data[[1]])
#' colMeans(future$data[[1]])
#'
#' @export
apply_climate_perturbations <- function(
    data = NULL,
    grid = NULL,
    date = NULL,
    precip_mean_factor = NULL,
    precip_var_factor = NULL,
    precip_occurrence_factor = NULL,
    precip_intensity_threshold = 0,
    temp_delta = NULL,
    temp_range_factor = NULL,
    temp_transient = TRUE,
    precip_transient = TRUE,
    precip_occurrence_transient = TRUE,
    compute_pet = TRUE,
    pet_method = "hargreaves",
    qm_fit_method = "mme",
    scale_var_with_mean = TRUE,
    exaggerate_extremes = FALSE,
    extreme_prob_threshold = 0.95,
    extreme_k = 1.2,
    precip_cap_mm_day = NULL,
    precip_floor_mm_day = NULL,
    precip_cap_quantile = NULL,
    seed = NULL,
    verbose = FALSE,
    diagnostic = TRUE,
    return_plots = FALSE,
    plot_style = NULL) {

  .validate_plot_style(plot_style)
  # --------------------------------------------------------------------------
  # INPUT VALIDATION (legacy messages preserved)
  # --------------------------------------------------------------------------

  # Messages name the arguments this function actually has. They used to carry
  # the pre-rename names -- 'climate.data', 'sim.dates', 'change.factor.*' --
  # which sent anyone reading them looking for arguments that do not exist.
  if (is.null(data)) stop("'data' must not be NULL", call. = FALSE)
  if (is.null(grid)) stop("'grid' must not be NULL", call. = FALSE)
  if (is.null(date)) stop("'date' must not be NULL", call. = FALSE)
  if (is.null(precip_mean_factor)) stop("'precip_mean_factor' must not be NULL", call. = FALSE)
  if (is.null(precip_var_factor) && !isTRUE(scale_var_with_mean)) {
    stop("'precip_var_factor' must not be NULL when 'scale_var_with_mean' is FALSE",
         call. = FALSE)
  }
  if (is.null(temp_delta)) stop("'temp_delta' must not be NULL", call. = FALSE)

  if (!is.list(data)) stop("'data' must be a list of data frames", call. = FALSE)
  if (!is.data.frame(grid)) stop("'grid' must be a data frame", call. = FALSE)
  if (!inherits(date, "Date")) stop("'date' must be a Date vector", call. = FALSE)

  n_grid <- length(data)
  if (n_grid != nrow(grid)) {
    stop(
      "Length of 'data' (", n_grid, ") must match ",
      "number of rows in 'grid' (", nrow(grid), ")",
      call. = FALSE
    )
  }

  if (!("lat" %in% names(grid)) && !("y" %in% names(grid))) {
    stop("'grid' must contain a latitude column, named 'lat' or 'y'.", call. = FALSE)
  }
  lat_col <- if ("lat" %in% names(grid)) "lat" else "y"

  required_cols <- c("precip", "temp", "temp_min", "temp_max")
  n_day <- length(date)

  for (i in seq_along(data)) {
    miss <- setdiff(required_cols, names(data[[i]]))
    if (length(miss) > 0) {
      stop("Grid cell ", i, " missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
    }
    if (nrow(data[[i]]) != n_day) {
      stop("Grid cell ", i, " row count does not match the length of 'date'", call. = FALSE)
    }
  }

  if (!is.numeric(precip_intensity_threshold) || length(precip_intensity_threshold) != 1L ||
      !is.finite(precip_intensity_threshold) || precip_intensity_threshold < 0) {
    stop("'precip_intensity_threshold' must be a single finite numeric >= 0", call. = FALSE)
  }

  if (!is.null(precip_cap_mm_day)) {
    if (!is.numeric(precip_cap_mm_day) || length(precip_cap_mm_day) != 1L ||
        !is.finite(precip_cap_mm_day) || precip_cap_mm_day <= 0) {
      stop("'precip_cap_mm_day' must be a single positive finite numeric", call. = FALSE)
    }
  }

  if (!is.null(precip_floor_mm_day)) {
    if (!is.numeric(precip_floor_mm_day) || length(precip_floor_mm_day) != 1L ||
        !is.finite(precip_floor_mm_day) || precip_floor_mm_day < 0) {
      stop("'precip_floor_mm_day' must be a single finite numeric >= 0", call. = FALSE)
    }
  }

  if (!is.null(precip_cap_quantile)) {
    if (!is.numeric(precip_cap_quantile) || length(precip_cap_quantile) != 1L ||
        !is.finite(precip_cap_quantile) || precip_cap_quantile <= 0 || precip_cap_quantile >= 1) {
      stop("'precip_cap_quantile' must be a single numeric in (0, 1)", call. = FALSE)
    }
  }

  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)) {
      stop("'seed' must be a single finite numeric/integer", call. = FALSE)
    }

    # Restore the caller's RNG state on exit. Without this, seeding here
    # silently hijacked the stream for everything the caller did afterwards --
    # this was the only one of the package's seeded entry points that did not
    # put it back. The `rm()` branch matters too: if the caller had never drawn
    # a random number there was no .Random.seed to restore, and leaving one
    # behind is itself a change to their session.
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({
      if (!is.null(old_seed)) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)

    .set_seed_fixed_kind(as.integer(seed))
  }

  # --------------------------------------------------------------------------
  # TIME INDICES (simulation-year index 1..n_years)
  # --------------------------------------------------------------------------

  # One POSIXlt conversion feeds both fields; see .date_parts().
  parts <- .date_parts(date)
  cal_year <- parts$year
  year_idx <- cal_year - min(cal_year) + 1L
  month <- parts$month
  n_year <- max(year_idx)

  # --------------------------------------------------------------------------
  # HELPERS
  # --------------------------------------------------------------------------

  .as_change_matrix <- function(x, name) {
    if (is.null(dim(x))) {
      if (!is.numeric(x) || length(x) != 12L || any(!is.finite(x))) {
        stop("'", name, "' must be a finite numeric vector of length 12 or a matrix n_years x 12", call. = FALSE)
      }
      matrix(x, nrow = n_year, ncol = 12, byrow = TRUE)
    } else {
      if (!is.matrix(x) || ncol(x) != 12L) {
        stop("'", name, "' must have 12 columns (months)", call. = FALSE)
      }
      if (nrow(x) != n_year) {
        stop("'", name, "' must have nrow == number of years in 'date'", call. = FALSE)
      }
      if (any(!is.finite(x))) {
        stop("'", name, "' contains non-finite values", call. = FALSE)
      }
      x
    }
  }

  # Return n_year x 12 (years x months)
  #
  # A transient factor f specifies the average of a linear ramp from 1 to 2f-1.
  # Read one factor per month from row 1.
  #
  # That makes a year-varying matrix and `transient = TRUE` contradictory
  # instructions, and taking row 1 silently would discard the rest of the
  # scenario -- a matrix encoding a 50 percent reduction came back as no change
  # at all. Reject it rather than pick a winner.
  .ramp_matrix <- function(mat_year_month, name) {
    varies <- vapply(
      seq_len(12L),
      function(m) diff(range(mat_year_month[, m])) > 1e-12,
      logical(1)
    )

    if (any(varies)) {
      stop(
        "'", name, "' varies by year, but its transient flag is TRUE. A ",
        "transient factor ramps from 1 to 2f-1 using row 1 alone, so rows 2:",
        n_year, " would be discarded. Supply a length-12 vector of period-average ",
        "factors, or set the transient flag to ",
        "FALSE to apply the matrix year by year.",
        call. = FALSE
      )
    }

    out <- matrix(NA_real_, nrow = n_year, ncol = 12)

    for (m in 1:12) {
      end_m <- (mat_year_month[1, m] - 1) * 2 + 1
      out[, m] <- seq(1, end_m, length.out = n_year)
    }

    out
  }

  .apply_precip_safety_rails <- function(x) {
    if (!is.null(precip_floor_mm_day)) {
      wet <- x > precip_intensity_threshold
      wet[is.na(wet)] <- FALSE
      if (any(wet)) x[wet] <- pmax(x[wet], precip_floor_mm_day)
    }

    cap_mm <- precip_cap_mm_day

    if (!is.null(precip_cap_quantile)) {
      cap_q <- suppressWarnings(stats::quantile(x, probs = precip_cap_quantile, na.rm = TRUE, names = FALSE))
      if (is.finite(cap_q)) {
        cap_mm <- if (is.null(cap_mm)) cap_q else min(cap_mm, cap_q)
      }
    }

    if (!is.null(cap_mm) && is.finite(cap_mm)) {
      x <- pmin(x, cap_mm)
    }

    neg <- x < 0
    neg[is.na(neg)] <- FALSE
    if (any(neg)) x[neg] <- 0

    if (is.numeric(x)) {
      bad <- is.infinite(x) | is.nan(x)
      bad[is.na(bad)] <- FALSE
      if (any(bad)) x[bad] <- 0
    }

    x
  }

  .adjust_occurrence <- function(precip_vec, mon_vec, yidx_vec, base_gamma, target_gamma, occ_mat) {
    # The days of each month of each year, in the order they occur
    key <- yidx_vec * 12L + mon_vec
    days <- split(seq_along(key), factor(key, levels = unique(key)))

    for (idx in days) {
      m <- mon_vec[idx[1L]]
      y <- yidx_vec[idx[1L]]

      wet <- precip_vec[idx] > precip_intensity_threshold
      wet[is.na(wet)] <- FALSE

      n_wet <- sum(wet)
      n_tot <- length(idx)

      p_fac <- occ_mat[y, m]
      if (!is.finite(p_fac) || p_fac <= 0) next

      p0 <- if (n_tot > 0L) (n_wet / n_tot) else 0
      p1 <- pmin(1, p_fac * p0)
      n_target <- as.integer(round(p1 * n_tot))
      n_target <- max(0L, min(n_tot, n_target))

      if (n_target == n_wet) next

      i_month <- which(base_gamma$month == m)
      if (length(i_month) != 1L) next

      if (n_target < n_wet) {
        n_remove <- n_wet - n_target
        wet_idx <- which(wet)
        drop_local <- sample(wet_idx, size = n_remove, replace = FALSE)
        precip_vec[idx[drop_local]] <- 0
      } else {
        n_add <- n_target - n_wet
        dry_idx <- which(!wet)
        if (length(dry_idx) == 0L) next

        add_local <- sample(dry_idx, size = min(n_add, length(dry_idx)), replace = FALSE)

        shape <- target_gamma$shape[i_month, y]
        scale <- target_gamma$scale[i_month, y]
        if (!is.finite(shape) || !is.finite(scale) || shape <= 0 || scale <= 0) next

        new_amt <- stats::rgamma(length(add_local), shape = shape, scale = scale)

        too_small <- new_amt <= precip_intensity_threshold
        if (any(too_small)) {
          new_amt[too_small] <- precip_intensity_threshold + 1e-06
        }

        precip_vec[idx[add_local]] <- new_amt
      }
    }

    precip_vec
  }

  # --------------------------------------------------------------------------
  # TEMPERATURE DELTAS
  # --------------------------------------------------------------------------

  if (!is.numeric(temp_delta) || length(temp_delta) != 12L || any(!is.finite(temp_delta))) {
    stop("'temp_delta' must be a finite numeric vector of length 12", call. = FALSE)
  }

  # Build n_year x 12
  temp_mat <- matrix(NA_real_, nrow = n_year, ncol = 12)
  for (m in 1:12) {
    temp_mat[, m] <- if (isTRUE(temp_transient)) {
      seq(0, 2 * temp_delta[m], length.out = n_year)
    } else {
      rep(temp_delta[m], n_year)
    }
  }
  temp_day <- temp_mat[cbind(year_idx, month)]

  # Diurnal range. Adding the same delta to temp, temp_min and temp_max leaves
  # temp_max - temp_min untouched, which pins the one term Hargreaves PET
  # responds to besides mean temperature. That is not a neutral default: PET
  # goes as sqrt of the range, so at +4 degC the response spans +3.7 percent
  # with the range down a tenth and +14.7 percent with it up a tenth, against
  # +9.3 percent if it is held fixed. NULL keeps the range fixed, as before.
  range_day <- NULL
  if (!is.null(temp_range_factor)) {
    range_in <- .as_change_matrix(temp_range_factor, "temp_range_factor")
    range_mat <- if (isTRUE(temp_transient)) .ramp_matrix(range_in, "temp_range_factor") else range_in
    # Floored explicitly rather than reusing min_factor, which is defined with
    # the precipitation factors further down.
    range_mat <- pmax(range_mat, 0.01)
    range_day <- range_mat[cbind(year_idx, month)]
  }

  # --------------------------------------------------------------------------
  # PRECIPITATION FACTORS (intensity)
  # --------------------------------------------------------------------------

  min_factor <- 0.01

  mean_mat <- .as_change_matrix(precip_mean_factor, "precip_mean_factor")
  var_mat <- .as_change_matrix(
    if (is.null(precip_var_factor)) rep(1, 12) else precip_var_factor,
    "precip_var_factor"
  )

  if (isTRUE(precip_transient)) {
    mean_mat <- .ramp_matrix(mean_mat, "precip_mean_factor")
    var_mat <- .ramp_matrix(var_mat, "precip_var_factor")
  }

  mean_mat <- pmax(mean_mat, min_factor)
  var_mat  <- pmax(var_mat,  min_factor)

  # --------------------------------------------------------------------------
  # OPTIONAL: OCCURRENCE FACTORS (wet-day frequency)
  # --------------------------------------------------------------------------

  occ_mat <- NULL
  if (!is.null(precip_occurrence_factor)) {
    occ_in <- .as_change_matrix(precip_occurrence_factor, "precip_occurrence_factor")
    occ_mat <- if (isTRUE(precip_occurrence_transient)) .ramp_matrix(occ_in, "precip_occurrence_factor") else occ_in
    occ_mat <- pmax(occ_mat, min_factor)
  }

  # --------------------------------------------------------------------------
  # APPLY PER GRID
  # --------------------------------------------------------------------------

  out <- vector("list", n_grid)
  diag_out <- if (isTRUE(diagnostic)) vector("list", n_grid) else NULL

  for (i in seq_len(n_grid)) {
    cell <- data[[i]]

    qm_out <- .adjust_precipitation(
      precip = cell$precip,
      mean_factor = mean_mat,
      var_factor = var_mat,
      scale_var_with_mean = isTRUE(scale_var_with_mean),
      exaggerate_extremes = exaggerate_extremes,
      extreme_prob_threshold = extreme_prob_threshold,
      extreme_k = extreme_k,
      month = month,
      year = year_idx,
      intensity_threshold = precip_intensity_threshold,
      fit_method = qm_fit_method,
      min_events = 10,
      validate_output = TRUE,
      diagnostics = isTRUE(diagnostic),
      seed = seed,
      verbose = FALSE
    )

    # No fit, and so no diagnostics, for a cell without enough wet days
    precip_new <- qm_out$adjusted
    base_gamma <- qm_out$base_gamma
    target_gamma <- qm_out$target_gamma
    if (isTRUE(diagnostic) && !is.null(target_gamma)) {
      diag_out[[i]] <- qm_out[c("diagnostics", "base_gamma", "target_gamma")]
    }

    # ----------------------------------------------------------------------
    # Optional precipitation occurrence perturbation (requires Gamma params)
    # ----------------------------------------------------------------------
    if (!is.null(occ_mat) && !is.null(base_gamma) && !is.null(target_gamma)) {
      precip_new <- .adjust_occurrence(
        precip_vec = precip_new,
        mon_vec = month,
        yidx_vec = year_idx,
        base_gamma = base_gamma,
        target_gamma = target_gamma,
        occ_mat = occ_mat
      )
    } else if (!is.null(occ_mat)) {
      # Warn unconditionally, not only under verbose. A silently skipped
      # occurrence perturbation is a scenario the caller asked for and did not
      # get, which is worth interrupting for even in a quiet run.
      warning(
        "Skipping precipitation occurrence perturbation for grid cell ", i,
        ": the quantile mapping returned no Gamma fit, so there is no ",
        "distribution to draw new wet days from. This happens when the cell ",
        "is all dry, or when no month has at least 10 wet days.",
        call. = FALSE
      )
    }

    precip_new <- .apply_precip_safety_rails(precip_new)
    cell$precip <- precip_new

    cell$temp     <- cell$temp     + temp_day
    cell$temp_min <- cell$temp_min + temp_day
    cell$temp_max <- cell$temp_max + temp_day

    # Scale the diurnal range about its own midpoint, so temp_min and temp_max
    # move apart or together without shifting the daily mean. Mean temperature
    # and diurnal range stay independent knobs, which is what lets a user vary
    # PET without also varying the warming signal.
    if (!is.null(range_day)) {
      mid  <- (cell$temp_max + cell$temp_min) / 2
      half <- (cell$temp_max - cell$temp_min) / 2 * range_day
      cell$temp_min <- mid - half
      cell$temp_max <- mid + half
    }

    if (isTRUE(compute_pet)) {
      cell$pet <- calculate_monthly_pet(
        month = month,
        temp = cell$temp,
        temp_range = cell$temp_max - cell$temp_min,
        lat_deg = grid[[lat_col]][i],
        method = pet_method
      )
      if (is.numeric(cell$pet)) {
        cell$pet[!is.finite(cell$pet)] <- 0
      }
    }

    cell[] <- lapply(cell, function(x) {
      if (is.numeric(x)) {
        x[!is.finite(x)] <- 0
      }
      x
    })

    out[[i]] <- cell
  }

  if (!isTRUE(diagnostic) && !isTRUE(return_plots)) return(out)

  result <- list(data = out)
  if (isTRUE(diagnostic)) result$diagnostic <- diag_out
  if (isTRUE(return_plots)) {
    result$plots <- .plot_perturbation_comparisons(
      data, out, date, month, plot_style,
      transient = isTRUE(precip_transient) && isTRUE(temp_transient))
  }
  result
}

#' Perturb a weather ensemble and export its comparison figures
#'
#' Applies each named scenario to every baseline realization. The seasonal-cycle,
#' annual-series and return-level comparisons are saved by default under
#' `out_dir/plots/`. They show precipitation and temperature in separate panels,
#' with a line and the range across all realizations as a band for the baseline
#' and each scenario. See [plot_perturbation_ensemble()] for what the lines show.
#'
#' @param baseline List of baseline realizations, such as `sim_data` returned by
#'   [prepare_evaluation_data()]. Each realization is a list of grid-cell data frames.
#' @param grid Grid metadata shared by all realizations. See [apply_climate_perturbations()].
#' @param date Common daily Date vector.
#' @param scenarios Named list of scenario specifications. Each specification is
#'   a named list of arguments for [apply_climate_perturbations()], including
#'   `precip_mean_factor` and `temp_delta`.
#' @param out_dir Run output directory. Required when `save_plots = TRUE` or
#'   `template_path` is supplied.
#' @param realization Optional index of the realization drawn as a line. By
#'   default, the median realization, as defined in [plot_perturbation_ensemble()].
#' @param save_plots Logical. If TRUE (default), write the comparison PNGs.
#' @param plot_dpi Raster resolution in DPI (default 300).
#' @param plot_style Optional partial theme and color settings. See
#'   [export_weather_plot()].
#' @param template_path Optional path of a NetCDF file with the grid of the
#'   weather data, usually the file the observations were read from. When
#'   supplied, each perturbed realization is written to a NetCDF file as soon as
#'   it is finished instead of being kept in memory. See Details.
#' @param plot_caption Logical. If TRUE, also draw each caption below its saved
#'   figure. The captions are always written to `figure_captions.md` beside the
#'   figures; see [figure_captions()].
#'
#' @details
#' By default all perturbed series are returned, which needs a lot of memory for
#' large grids: about 120 MB for each realization and scenario with 169 grid cells
#' and 45 years. Supply `template_path` to write them to files instead. Memory use
#' then hardly grows with the number of realizations and scenarios.
#'
#' The files are `out_dir/data/<scenario>_rlz_<realization>.nc`, where characters
#' of the scenario name other than letters, digits, dots, hyphens and underscores
#' become hyphens. Existing files with these names are overwritten. Each file
#' holds all numeric variables of the perturbed grid cells in single precision, on
#' a 365-day calendar, and can be read with [read_netcdf()]. [write_netcdf()]
#' describes the requirements for the template. `grid` needs its columns `xind`
#' and `yind`, as returned by [read_netcdf()].
#'
#' @return A list with `data` (named perturbed ensembles) and `plots` (the
#'   comparison figures). With `template_path`, `files` replaces `data`: a list
#'   named by scenario with the file path of each realization.
#' @seealso [plot_perturbation_ensemble()], [run_weather_generator()]
#'
#' @examples
#' \donttest{
#' nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
#' obs <- read_netcdf(nc_file, var = c("precip", "temp", "temp_min", "temp_max"),
#'                    keep_leap_day = FALSE)
#'
#' # The observed record stands in for an ensemble; use `sim_data` of
#' # prepare_evaluation_data() to perturb generated weather
#' out <- run_climate_perturbations(
#'   baseline = list(obs$data[1:2]), grid = obs$grid[1:2, ], date = obs$date,
#'   scenarios = list(
#'     "Warm and dry" = list(precip_mean_factor = rep(0.85, 12), temp_delta = rep(2, 12)),
#'     "Hot and wet" = list(precip_mean_factor = rep(1.15, 12), temp_delta = rep(4, 12))
#'   ),
#'   save_plots = FALSE
#' )
#' names(out$data)
#' export_weather_plot(out$plots$perturbation_seasonal_cycle, tempfile(fileext = ".png"))
#' }
#' @export
run_climate_perturbations <- function(baseline, grid, date, scenarios, out_dir = NULL,
                                     realization = NULL, save_plots = TRUE,
                                     plot_dpi = 300, plot_style = NULL,
                                     template_path = NULL, plot_caption = FALSE) {
  .validate_perturbation_scenarios(scenarios)
  .validate_plot_style(plot_style)
  if (!is.list(baseline) || !length(baseline)) {
    stop("baseline must be a nonempty list of realizations.", call. = FALSE)
  }
  write_files <- !is.null(template_path)
  if ((isTRUE(save_plots) || write_files) &&
      (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir))) {
    stop("out_dir must be supplied when save_plots is TRUE or template_path is given.",
         call. = FALSE)
  }
  .validate_perturbation_ensemble(date, realization, length(baseline))
  reserved <- c("data", "grid", "date", "diagnostic", "return_plots", "plot_style")
  allowed <- setdiff(names(formals(apply_climate_perturbations)), reserved)
  for (name in names(scenarios)) {
    args <- scenarios[[name]]
    if (!is.list(args) || is.null(names(args)) || anyDuplicated(names(args)) ||
        !all(names(args) %in% allowed)) {
      stop("Scenario '", name, "' must contain named perturbation arguments.", call. = FALSE)
    }
  }

  if (write_files) {
    .validate_perturbation_template(template_path, grid, date)
    files <- .perturbation_file_names(names(scenarios), length(baseline))
  }

  # The figures need only the daily basin means, so with files the grid cells of
  # one realization are in memory at a time.
  data <- daily <- list()
  for (name in names(scenarios)) {
    members <- lapply(seq_along(baseline), function(i) {
      cells <- do.call(apply_climate_perturbations,
                       c(list(data = baseline[[i]], grid = grid, date = date, diagnostic = FALSE),
                         scenarios[[name]]))
      means <- .basin_daily_means(cells)
      if (write_files) {
        numeric_columns <- names(cells[[1L]])[vapply(cells[[1L]], is.numeric, logical(1))]
        cells <- write_netcdf(
          data = lapply(cells, function(cell) as.list(cell[numeric_columns])),
          grid = grid, out_dir = file.path(out_dir, "data"), origin_date = date[1L],
          dates = date, calendar = "noleap", template_path = template_path,
          file_prefix = files[[name]][i], verbose = FALSE
        )
      }
      list(cells = cells, means = means)
    })
    data[[name]] <- stats::setNames(lapply(members, `[[`, "cells"), names(baseline))
    daily[[name]] <- lapply(members, `[[`, "means")
  }
  daily <- c(list(Baseline = lapply(baseline, .basin_daily_means)), daily)
  transient <- vapply(scenarios, function(args) {
    # Both arguments default to TRUE
    !isFALSE(args$precip_transient) && !isFALSE(args$temp_transient)
  }, logical(1))
  plots <- .plot_perturbation_ensemble(daily, date, realization, plot_style, all(transient))
  if (isTRUE(save_plots)) {
    path <- file.path(out_dir, "plots")
    if (!dir.exists(path)) dir.create(path, recursive = TRUE)
    for (name in names(plots)) {
      export_weather_plot(plots[[name]], file.path(path, paste0(name, ".png")), dpi = plot_dpi,
                          caption = plot_caption)
    }
    captions <- figure_captions(plots)
    .write_figure_captions(path, stats::setNames(captions, paste0(names(captions), ".png")))
  }
  if (write_files) return(list(files = lapply(data, unlist), plots = plots))
  list(data = data, plots = plots)
}

# Check what write_netcdf() needs before the first perturbation, not after it.
.validate_perturbation_template <- function(template_path, grid, date) {
  if (!is.character(template_path) || length(template_path) != 1L || !file.exists(template_path)) {
    stop("template_path must be the path of an existing NetCDF file.", call. = FALSE)
  }
  if (!all(c("xind", "yind") %in% names(grid))) {
    stop("grid must contain the columns xind and yind to write files.", call. = FALSE)
  }
  if (is.unsorted(date) || any(format(date, "%m-%d") == "02-29")) {
    stop("date must be increasing and without February 29 to write files.", call. = FALSE)
  }
  nc <- ncdf4::nc_open(template_path)
  on.exit(ncdf4::nc_close(nc))
  size <- vapply(c("x_dim", "y_dim"), function(attribute) {
    name <- if ("spatial_ref" %in% names(nc$var)) ncdf4::ncatt_get(nc, "spatial_ref", attribute)$value
    if (is.character(name)) length(nc$dim[[name]]$vals) else 0L
  }, integer(1))
  if (any(size == 0L)) {
    stop("template_path must have a variable spatial_ref with the attributes x_dim and y_dim.",
         call. = FALSE)
  }
  if (!all(grid$xind %in% seq_len(size[["x_dim"]]) & grid$yind %in% seq_len(size[["y_dim"]]))) {
    stop("grid has cells outside the grid of template_path.", call. = FALSE)
  }
}

# File names without extension, by scenario and realization
.perturbation_file_names <- function(scenarios, n) {
  stems <- gsub("[^[:alnum:]._-]+", "-", scenarios)
  # Upper and lower case are the same file on Windows and macOS
  if (anyDuplicated(tolower(stems))) {
    stop("Scenario names must differ in their letters, digits, dots, hyphens or underscores ",
         "to give each scenario its own files.", call. = FALSE)
  }
  lapply(stats::setNames(stems, scenarios), paste0, "_rlz_", seq_len(n))
}

.validate_perturbation_scenarios <- function(scenarios) {
  scenario_names <- names(scenarios)
  if (!is.list(scenarios) || !length(scenarios) ||
      is.null(scenario_names) || anyNA(scenario_names) || any(!nzchar(scenario_names)) ||
      anyDuplicated(scenario_names) || "Baseline" %in% scenario_names) {
    stop("scenarios must use unique nonempty names other than 'Baseline'.", call. = FALSE)
  }
  invisible(scenarios)
}
