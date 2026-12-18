#' K-Nearest Neighbor (KNN) Sampling from Candidates
#'
#' @description
#' Given a set of candidate vectors and a target vector, selects indices of the
#' \code{k} nearest candidates (using weighted Euclidean distance) to the target,
#' then samples \code{n} indices from these neighbors, either uniformly or with
#' rank-based or distance-based probabilities. Optionally, a random seed can be
#' set for reproducibility.
#'
#' @param candidates Numeric matrix or data frame. Each row is a candidate vector.
#' @param target Numeric vector. The target vector for comparison.
#' @param k Integer. Number of nearest neighbors to consider (k <= number of candidates).
#' @param n Integer. Number of samples to draw (default = 1).
#' @param prob Logical. If TRUE, sampling probabilities favor closer neighbors;
#'   if FALSE (default), sampling is uniform among k nearest neighbors.
#' @param weights Optional numeric vector of length equal to ncol(candidates).
#'   Feature weights for distance calculation. Default is equal weights.
#' @param seed Optional integer. If provided, sets random seed for reproducible
#'   sampling. The seed state is restored on exit.
#' @param sampling Character. Sampling method when prob = TRUE. Either "rank"
#'   (default, probability decreases with neighbor rank: 1, 1/2, 1/3, ...) or
#'   "distance" (probability based on Gaussian kernel of distances).
#'   Ignored when prob = FALSE.
#' @param bandwidth Numeric. Bandwidth parameter for distance-based sampling
#'   kernel. If NULL (default), uses median nearest neighbor distance.
#'   Only used when sampling = "distance" and prob = TRUE.
#' @param epsilon Numeric. Small constant added to distance-based probabilities
#'   to prevent zero probabilities (default = 1e-8). Only used when
#'   sampling = "distance" and prob = TRUE.
#'
#' @return
#' Integer vector of length \code{n}, giving indices of sampled candidates
#' (rows of \code{candidates}).
#'
#' @details
#' The function computes the weighted Euclidean distance between each candidate
#' and the target. The \code{k} nearest neighbors (smallest distances) are
#' identified.
#'
#' Sampling modes:
#' \describe{
#'   \item{prob = FALSE}{All k neighbors sampled with equal probability (uniform)}
#'   \item{prob = TRUE, sampling = "rank"}{Probability = 1/rank, normalized.
#'         Closest neighbor has highest probability.}
#'   \item{prob = TRUE, sampling = "distance"}{Probability based on Gaussian
#'         kernel: exp(-distance^2 / (2 * bandwidth^2))}
#' }
#'
#' Sampling is with replacement. If \code{seed} is set, the random seed will be
#' temporarily changed and restored on exit.
#'
#' @examples
#' set.seed(42)
#' candidates <- matrix(rnorm(50), ncol = 2)
#' target <- c(0, 0)
#'
#' # Sample 1 index from 5 nearest neighbors, uniform probability
#' knn_sample(candidates, target, k = 5, n = 1)
#'
#' # Sample 3 indices from 5 nearest neighbors, rank-weighted probability
#' knn_sample(candidates, target, k = 5, n = 3, prob = TRUE, seed = 123)
#'
#' # Using feature weights (weight first dimension more heavily)
#' knn_sample(candidates, target, k = 5, n = 2, weights = c(2, 1), seed = 10)
#'
#' # Distance-based sampling with custom bandwidth
#' knn_sample(candidates, target, k = 10, n = 5, prob = TRUE,
#'            sampling = "distance", bandwidth = 1.5)
#' @export
knn_sample <- function(
    candidates,
    target,
    k,
    n = 1,
    prob = FALSE,
    weights = NULL,
    seed = NULL,
    sampling = c("rank", "distance"),
    bandwidth = NULL,
    epsilon = 1e-8
) {

  sampling <- match.arg(sampling)

  # -------------------------------------------------
  # RNG handling
  # -------------------------------------------------
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
    # Pins the generator as well as the seed; see .set_seed_fixed_kind(). This
    # function runs inside PSOCK workers, where the active generator is not the
    # master's.
    .set_seed_fixed_kind(seed)
  }

  candidates <- as.matrix(candidates)
  nc <- nrow(candidates)
  p <- ncol(candidates)
  if (nc == 0) {
    stop("No candidates provided to knn_sample", call. = FALSE)
  }

  if (is.null(weights)) {
    weights <- rep(1, p)
  } else {
    if (length(weights) != p) {
      stop("Length of weights must equal number of columns in candidates.", call. = FALSE)
    }
  }

  # -------------------------------------------------
  # Weighted squared Euclidean distances
  # -------------------------------------------------
  if (p == 2) {
    d1 <- candidates[, 1] - target[1]
    d2 <- candidates[, 2] - target[2]
    d2_sq <- weights[1] * d1 * d1 + weights[2] * d2 * d2

  } else if (p <= 5) {
    diffs <- sweep(candidates, 2, target, "-")
    weighted_sq <- sweep(diffs^2, 2, weights, "*")
    d2_sq <- rowSums(weighted_sq)

  } else {
    d2_sq <- numeric(nc)
    for (j in seq_len(p)) {
      dj <- candidates[, j] - target[j]
      d2_sq <- d2_sq + weights[j] * dj * dj
    }
  }

  # -------------------------------------------------
  # Partial sorting when k << n
  # -------------------------------------------------
  k_eff <- min(k, nc)

  if (k_eff < nc * 0.2) {
    threshold <- sort(d2_sq, partial = k_eff)[k_eff]
    candidates_idx <- which(d2_sq <= threshold)
    sorted_subset_order <- order(d2_sq[candidates_idx])
    nn_indices <- candidates_idx[sorted_subset_order[seq_len(k_eff)]]
  } else {
    nn_indices <- order(d2_sq)[seq_len(k_eff)]
  }

  nn_dists <- sqrt(d2_sq[nn_indices])

  # -------------------------------------------------
  # Sampling probabilities
  # -------------------------------------------------
  if (!prob) {
    probs <- rep(1 / k_eff, k_eff)

  } else if (sampling == "rank") {
    probs <- (1 / seq_len(k_eff))
    probs <- probs / sum(probs)

  } else if (sampling == "distance") {
    if (is.null(bandwidth)) {
      bandwidth <- median(nn_dists, na.rm = TRUE)
    }

    if (!is.finite(bandwidth) || bandwidth <= 0) {
      probs <- rep(1 / k_eff, k_eff)
    } else {
      probs <- exp(-(nn_dists^2) / (2 * bandwidth^2)) + epsilon
      probs <- probs / sum(probs)
    }
  }

  # -------------------------------------------------
  # Sample neighbors
  # -------------------------------------------------
  sampled_rel <- sample.int(k_eff, n, replace = TRUE, prob = probs)
  nn_indices[sampled_rel]
}


#' Single rank-weighted KNN draw from a pre-supplied uniform
#'
#' @description
#' A speed-oriented fork of [knn_sample()]'s core, used once per simulated day
#' by [resample_weather_dates()]. It reproduces that function's weighted squared
#' distance, neighbour selection and rank probabilities exactly, and differs
#' only in how the draw is made: `knn_sample()` calls `sample.int(prob = )`,
#' while this takes a uniform `u` drawn once for the whole simulation and
#' inverts the cumulative rank probabilities. Same neighbours and same
#' probabilities; a given `u` and a given seed do not select the same rank.
#'
#' The fork avoids `as.matrix()` dispatch, the per-call RNG setup and the
#' argument validation that `knn_sample()` performs, none of which is free at
#' `365 * n_years` calls per realization.
#'
#' Nothing enforces the shared behaviour but
#' `tests/testthat/test-resample.R`, which asserts neighbour selection and
#' probabilities against `knn_sample()` on both the partial-sort and full-order
#' branches. Change the distance metric, the neighbour selection or the rank
#' weights in either function and that test is what should catch the other.
#'
#' @param candidates Numeric matrix, one candidate per row.
#' @param target Numeric vector, one entry per column of `candidates`.
#' @param k Integer. Neighbours to consider.
#' @param weights Numeric vector of per-column weights, or `NULL` for equal.
#' @param u Numeric scalar in `[0, 1]`. Non-finite values fall back to 0.5.
#' @param candidate_weight Optional numeric vector, one weight per candidate,
#'   multiplied into the rank probabilities. `knn_sample()` has no equivalent.
#' @return Integer row index of the drawn candidate.
#' @keywords internal
#' @noRd
.knn_draw_one_rank <- function(candidates, target, k, weights, u,
                               candidate_weight = NULL) {
  # The sole caller passes cbind(), which is already a matrix; as.matrix()
  # would dispatch once per simulated day for nothing.
  if (!is.matrix(candidates)) candidates <- as.matrix(candidates)
  nc <- nrow(candidates)
  p <- ncol(candidates)
  if (nc < 1L) stop("No candidates provided to knn draw.", call. = FALSE)

  if (is.null(weights)) {
    weights <- rep(1, p)
  } else if (length(weights) != p) {
    stop("Length of weights must equal number of columns in candidates.", call. = FALSE)
  }

  if (p == 2L) {
    d1 <- candidates[, 1L] - target[1L]
    d2 <- candidates[, 2L] - target[2L]
    d2_sq <- weights[1L] * d1 * d1 + weights[2L] * d2 * d2
  } else if (p <= 5L) {
    diffs <- sweep(candidates, 2, target, "-")
    weighted_sq <- sweep(diffs^2, 2, weights, "*")
    d2_sq <- rowSums(weighted_sq)
  } else {
    d2_sq <- numeric(nc)
    for (j in seq_len(p)) {
      dj <- candidates[, j] - target[j]
      d2_sq <- d2_sq + weights[j] * dj * dj
    }
  }

  k_eff <- min(as.integer(k), nc)
  if (k_eff < nc * 0.2) {
    threshold <- sort(d2_sq, partial = k_eff)[k_eff]
    candidates_idx <- which(d2_sq <= threshold)
    sorted_subset_order <- order(d2_sq[candidates_idx])
    nn_indices <- candidates_idx[sorted_subset_order[seq_len(k_eff)]]
  } else {
    nn_indices <- order(d2_sq)[seq_len(k_eff)]
  }
  if (k_eff == 1L) return(nn_indices[1L])

  probs <- 1 / seq_len(k_eff)
  if (!is.null(candidate_weight)) probs <- probs * candidate_weight[nn_indices]
  probs <- probs / sum(probs)
  if (!is.finite(u)) u <- 0.5
  u <- min(max(u, 0), 1 - .Machine$double.eps)
  draw <- which(u <= cumsum(probs))[1L]
  nn_indices[draw]
}


#' Resample Daily Weather Dates Using Annual KNN and Markov Chain Logic
#'
#' @description
#' Resamples daily precipitation and temperature sequences by combining:
#' \itemize{
#'   \item annual K-nearest-neighbor (KNN) selection of observed years,
#'   \item a three-state Markov chain for wet and dry spell persistence,
#'   \item daily KNN resampling on precipitation and temperature anomalies.
#' }
#'
#' The function supports both calendar-year and water-year simulations.
#' The regime is inferred automatically from `year_start_month`:
#' if `year_start_month == 1`, calendar-year logic is used; otherwise, water-year
#' logic is assumed.
#'
#' @param sim_annual_precip Numeric vector of length `n_years`. Synthetic
#'   annual precipitation totals generated by the annual model (e.g., WARM),
#'   indexed by simulated year.
#' @param obs_annual_precip Numeric vector. Observed annual precipitation totals
#'   corresponding to historical water years.
#' @param obs_daily_precip Numeric vector. Observed daily precipitation values
#'   (no leap days), aligned with `obs_dates_df`.
#' @param obs_daily_temp Numeric vector. Observed daily temperature values
#'   (no leap days), aligned with `obs_dates_df`.
#' @param year_start Integer. First simulation year (calendar year if
#'   `year_start_month == 1`, otherwise first water year).
#' @param n_years Integer. Number of simulated years.
#' @param obs_dates_df Data frame containing observed date information. Must
#'   include columns `date`, `month`, `day`, and `wyear`.
#' @param sim_dates_df Data frame containing simulated date information
#'   (no leap days). Must include columns `month`, `day`, and `wyear`.
#' @param year_start_month Integer in 1:12. First month of the simulation year.
#'   Use 1 for calendar-year simulations, or another month for water-year
#'   simulations.
#' @param annual_knn_n Deprecated and ignored, with a warning when supplied. It
#'   set the number of random draws from the nearest observed years; those years
#'   now enter once each with their exact weights (see Details).
#' @param wet_q Numeric between 0 and 1. Quantile used to define the wet
#'   threshold for daily precipitation states.
#' @param extreme_q Numeric between 0 and 1. Quantile used to define the very
#'   wet (extreme) precipitation threshold.
#' @param dry_spell_factor Numeric vector of length 12. Per-month multiplier on
#'   the mean dry spell length: the probability of leaving the dry state is
#'   divided by the factor, so a factor of 2 doubles the mean run of dry days.
#'   The split between the dry-to-wet and dry-to-extreme exits is preserved.
#'   Lengthening dry spells necessarily lowers the wet-day fraction; see
#'   \code{\link{generate_weather}} for that trade-off.
#' @param wet_spell_factor Numeric vector of length 12. Per-month multiplier on
#'   the mean wet spell length, where a wet spell is an unbroken run of wet or
#'   extreme days. The return-to-dry probability is divided by the factor from
#'   \emph{both} non-dry states, so an extreme day does not end a spell at the
#'   historical rate while a merely wet one does.
#' @param seed Optional integer. Base random seed for reproducibility.
#'
#' @details
#' For each simulated year, the `ceiling(sqrt(N))` observed water years whose
#' annual precipitation is closest to `sim_annual_precip` are selected from the
#' `N` observed years. Their weights are proportional to `1 / rank`. Thresholds,
#' monthly means and standard deviations, and transition probabilities are
#' weighted statistics of these years. Daily weather is then generated
#' sequentially:
#'
#' \enumerate{
#'   \item The first day of each simulated year is sampled from observed
#'         days matching the simulated month and day, by year weight.
#'   \item On 60 percent of the subsequent days the simulation continues with
#'         the next observed day, which preserves day-to-day persistence in all
#'         variables. These days follow the observed transition probabilities.
#'         When `dry_spell_factor` or `wet_spell_factor` changes those
#'         probabilities, just enough of these days are replaced by a jump to
#'         meet the changed probabilities.
#'   \item On the other days a Markov chain draws the next wet or dry state and
#'         the simulation jumps to another observed day. Candidate days are
#'         selected using calendar constraints and expanded search windows.
#'   \item A daily KNN step on precipitation and temperature anomalies,
#'         each scaled by its monthly standard deviation, is used to select the
#'         next-day weather values. Candidates from the observed year of the
#'         previous day are used when there are any, and candidates from closer
#'         years are more likely to be drawn. The previous day is not repeated
#'         unless no other day fits.
#' }
#'
#' @return
#' A `Date` vector of length equal to `nrow(sim_dates_df)`, giving the
#' resampled observed dates corresponding to each simulated day.
#'
#' @importFrom stats runif
#' @export
resample_weather_dates <- function(
    sim_annual_precip,
    obs_annual_precip,
    obs_daily_precip,
    obs_daily_temp,
    year_start,
    n_years,
    obs_dates_df,
    sim_dates_df,
    year_start_month = 1,
    annual_knn_n = NULL,
    wet_q = 0.2,
    extreme_q = 0.8,
    dry_spell_factor = rep(1, 12),
    wet_spell_factor = rep(1, 12),
    seed = NULL
) {

  if (!is.numeric(year_start_month) || length(year_start_month) != 1L ||
      is.na(year_start_month) || !year_start_month %in% 1:12) {
    stop("year_start_month must be a single integer between 1 and 12", call. = FALSE)
  }

  if (!is.null(annual_knn_n)) .warn_annual_knn_n()

  # SET RNG
  base_seed <- if (is.null(seed)) NULL else seed

  .draw_one <- function(x, weight) {
    if (length(x) == 1L) x else x[sample.int(length(x), 1L, prob = weight[x])]
  }

  if (!is.null(base_seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
    # Pins the generator as well as the seed; see .set_seed_fixed_kind(). This
    # is the function generate_weather() runs on PSOCK workers, so without the
    # pin one seed produced different output under parallel = TRUE.
    .set_seed_fixed_kind(base_seed)
  }

  # Date logic and parameters
  use_water_year <- (year_start_month != 1L)
  year_month_order <- if (year_start_month == 1L) 1:12 else c(year_start_month:12, 1:(year_start_month - 1L))

  month_to_year_index <- integer(12)
  month_to_year_index[year_month_order] <- seq_along(year_month_order)

  obs_date  <- obs_dates_df$date
  obs_month <- obs_dates_df$month
  obs_day   <- obs_dates_df$day
  obs_wyear <- obs_dates_df$wyear
  obs_wyear_levels <- sort(unique(obs_dates_df$wyear))

  n_sim_day <- nrow(sim_dates_df)
  sim_month <- sim_dates_df$month
  sim_day   <- sim_dates_df$day
  sim_wyear <- sim_dates_df$wyear

  # Integer month-day key for every simulated day, built once. The simulated
  # calendar is fixed, so rebuilding this inside the daily loop was pure
  # repetition; see the matching key on the observed subset below.
  sim_monthday_key <- sim_month * 100L + sim_day

  sim_daily_precip <- numeric(n_sim_day)
  sim_daily_temp <- numeric(n_sim_day)
  sim_precip_state <- integer(n_sim_day)
  # Plain double, not a Date: every `x[i] <- v` on a classed vector dispatches
  # `[<-.Date`, which defeats R's in-place modification and copies the whole
  # vector on each of the 365 * n_years assignments below -- quadratic in
  # n_years. The Date class is restored once, at the end of the function.
  # NA_real_ rather than NA: bare NA would make this logical and coerce on the
  # first assignment.
  sim_obs_date <- rep(NA_real_, n_sim_day)
  sim_obs_idx <- integer(n_sim_day)

  # Constants
  # Share of days on which the simulation continues with the next observed day.
  # Between such days the Markov chain draws a state and the daily KNN picks a
  # day to jump to. Every jump breaks day-to-day persistence, while long runs
  # copy the observed record. At 0.6 runs average about five observed days and
  # a simulated month is almost never an exact copy of an observed one.
  continue_prob <- 0.6
  offsets7  <- -3:3
  offsets61 <- -30:30

  rn_all <- runif(n_sim_day)
  daily_knn_u <- runif(n_sim_day)
  continue_u <- runif(n_sim_day)
  k_annual <- ceiling(sqrt(length(obs_annual_precip)))
  use_spell_factors <- any(dry_spell_factor != 1) || any(wet_spell_factor != 1)
  obs_idx_by_year <- split(seq_along(obs_wyear), obs_wyear)

  for (y in seq_len(n_years)) {

    year_day0_idx <- (y - 1L) * 365L + 1L
    if (year_day0_idx > n_sim_day) break

    # Annual KNN: the k_annual observed years closest to this year's target.
    # Each year enters once, and its influence on every statistic below comes
    # from its rank weight (1, 1/2, 1/3, ...) rather than from repeated draws.
    obs_year_rank <- order(abs(obs_annual_precip - sim_annual_precip[y]))[seq_len(k_annual)]
    obs_year_near <- obs_wyear_levels[obs_year_rank]
    year_weight <- 1 / seq_len(k_annual)

    obs_year_rows <- obs_idx_by_year[as.character(obs_year_near)]
    obs_subset_idx <- unlist(obs_year_rows, use.names = FALSE)

    # Scaled to average 1 per day, so weighted counts still measure the number
    # of observed days behind them.
    obs_weight_sub <- rep(year_weight, lengths(obs_year_rows))
    obs_weight_sub <- obs_weight_sub / mean(obs_weight_sub)

    obs_precip_sub  <- obs_daily_precip[obs_subset_idx]
    obs_temp_sub  <- obs_daily_temp[obs_subset_idx]
    obs_date_sub  <- obs_date[obs_subset_idx]
    obs_month_sub <- obs_month[obs_subset_idx]
    obs_day_sub   <- obs_day[obs_subset_idx]
    obs_wyear_sub <- obs_wyear[obs_subset_idx]

    # Month-day lookup (subset-specific), indexed by the integer key
    # month * 100 + day rather than a "month.day" string. The daily loop hits
    # this 365 * n_years times per realization, so it is built once here as a
    # list addressable by integer and read with no string work at all.
    obs_monthday_key <- obs_month_sub * 100L + obs_day_sub
    obs_day_lookup <- vector("list", 1231L)  # 12 * 100 + 31
    obs_day_split <- split(seq_along(obs_monthday_key), obs_monthday_key)
    obs_day_lookup[as.integer(names(obs_day_split))] <- obs_day_split

    obs_precip_by_month <- split(obs_precip_sub, obs_month_sub)
    obs_temp_by_month <- split(obs_temp_sub, obs_month_sub)
    obs_weight_by_month <- split(obs_weight_sub, obs_month_sub)

    month_chr <- as.character(1:12)
    obs_month_mean_precip <- setNames(rep(NA_real_, 12L), month_chr)
    obs_month_mean_temp <- setNames(rep(NA_real_, 12L), month_chr)
    obs_month_sd_precip <- setNames(rep(NA_real_, 12L), month_chr)
    obs_month_sd_temp <- setNames(rep(NA_real_, 12L), month_chr)

    for (m in month_chr) {
      vals_p <- obs_precip_by_month[[m]]
      if (!is.null(vals_p) && length(vals_p)) {
        obs_month_mean_precip[m] <- stats::weighted.mean(vals_p, obs_weight_by_month[[m]])
        obs_month_sd_precip[m] <- .weighted_sd(vals_p, obs_weight_by_month[[m]])
      }

      vals_t <- obs_temp_by_month[[m]]
      if (!is.null(vals_t) && length(vals_t)) {
        obs_month_mean_temp[m] <- stats::weighted.mean(vals_t, obs_weight_by_month[[m]])
        obs_month_sd_temp[m] <- .weighted_sd(vals_t, obs_weight_by_month[[m]])
      }
    }

    obs_month_mean_precip[is.na(obs_month_mean_precip)] <- stats::weighted.mean(obs_precip_sub, obs_weight_sub)
    obs_month_mean_temp[is.na(obs_month_mean_temp)] <- stats::weighted.mean(obs_temp_sub, obs_weight_sub)

    # Global fallback
    obs_month_sd_precip[is.na(obs_month_sd_precip)] <- .weighted_sd(obs_precip_sub, obs_weight_sub)
    obs_month_sd_temp[is.na(obs_month_sd_temp)] <- .weighted_sd(obs_temp_sub, obs_weight_sub)

    # Apply SD floor (numerical consistency)
    sd_floor_precip <- 0.1
    sd_floor_temp <- 0.1
    obs_month_sd_precip <- pmax(obs_month_sd_precip, sd_floor_precip)
    obs_month_sd_temp <- pmax(obs_month_sd_temp, sd_floor_temp)

    # Weights multiply squared differences, so 1 / SD^2 puts precipitation and
    # temperature on the same unit-free scale.
    knn_weights_by_month <- lapply(seq_along(year_month_order), function(i) {
      c(1 / obs_month_sd_precip[year_month_order[i]]^2,
        1 / obs_month_sd_temp[year_month_order[i]]^2)
    })

    # Thresholds aligned to year_month_order
    wet_threshold_by_month_order <- sapply(year_month_order, function(m) {
      m <- as.character(m)
      .weighted_quantile(obs_precip_by_month[[m]], obs_weight_by_month[[m]], wet_q)
    })

    extreme_threshold_by_month_order <- sapply(year_month_order, function(m) {
      m <- as.character(m)
      pos <- obs_precip_by_month[[m]] > 0
      .weighted_quantile(obs_precip_by_month[[m]][pos], obs_weight_by_month[[m]][pos], extreme_q)
    })

    wet_threshold_by_month_order[is.na(wet_threshold_by_month_order)] <-
      .weighted_quantile(obs_precip_sub, obs_weight_sub, wet_q)
    pos <- obs_precip_sub > 0
    extreme_threshold_by_month_order[is.na(extreme_threshold_by_month_order)] <-
      .weighted_quantile(obs_precip_sub[pos], obs_weight_sub[pos], extreme_q)

    # Markov probabilities, one row per month of the simulation year.
    # .markov_month_probs() rather than the exported
    # estimate_monthly_markov_probs(): the latter broadcasts these rows across
    # all 365 * n_years simulated days, which this loop does not need -- it
    # looks up one month at a time. Avoiding the broadcast removes nine
    # length-n_sim_day allocations per simulated year.
    sim_target_year <- if (use_water_year) (year_start + y) else (year_start + y - 1L)
    in_year <- sim_wyear == sim_target_year
    month_probs <- function(dry_factor, wet_factor) .markov_month_probs(
      precip_lag0 = obs_precip_sub[-1],
      precip_lag1 = obs_precip_sub[-length(obs_precip_sub)],
      month_lag0  = obs_month_sub[-1],
      month_lag1  = obs_month_sub[-length(obs_precip_sub)],
      year_lag0   = obs_wyear_sub[-1],
      year_lag1   = obs_wyear_sub[-length(obs_wyear_sub)],
      wet_threshold = wet_threshold_by_month_order,
      extreme_threshold = extreme_threshold_by_month_order,
      month_order = year_month_order,
      months_present = year_month_order %in% unique(sim_month[in_year]),
      use_water_year = use_water_year,
      dry_spell_factor_month = dry_factor,
      wet_spell_factor_month = wet_factor,
      dirichlet_alpha = 1.0,
      wet_q = wet_q,
      extreme_q = extreme_q,
      day_weight = obs_weight_sub[-1]
    )
    markov_probs <- month_probs(dry_spell_factor, wet_spell_factor)
    if (use_spell_factors) observed_probs <- month_probs(rep(1, 12), rep(1, 12))

    # FIRST DAY OF THIS SIM YEAR
    first_month <- sim_month[year_day0_idx]
    first_month_order_idx <- match(first_month, year_month_order)

    day0_candidates <- obs_day_lookup[[sim_monthday_key[year_day0_idx]]]

    # Fallback options
    if (!length(day0_candidates)) day0_candidates <- which(obs_month_sub == first_month)
    if (!length(day0_candidates)) day0_candidates <- seq_along(obs_precip_sub)

    # The observed year that starts a simulated year is drawn by its rank weight
    obs_i0 <- .draw_one(day0_candidates, obs_weight_sub)
    sim_daily_precip[year_day0_idx] <- obs_precip_sub[obs_i0]
    sim_daily_temp[year_day0_idx] <- obs_temp_sub[obs_i0]
    sim_obs_date[year_day0_idx] <- obs_date_sub[obs_i0]
    sim_obs_idx[year_day0_idx] <- obs_i0

    # Set first day's markov state
    if (sim_daily_precip[year_day0_idx] <= wet_threshold_by_month_order[first_month_order_idx]) {
      sim_precip_state[year_day0_idx] <- 0L
    } else if (sim_daily_precip[year_day0_idx] <= extreme_threshold_by_month_order[first_month_order_idx]) {
      sim_precip_state[year_day0_idx] <- 1L
    } else {
      sim_precip_state[year_day0_idx] <- 2L
    }

    # DAILY LOOP
    t_sim <- year_day0_idx

    for (j in 2:365) {

      t_sim <- t_sim + 1L
      if (t_sim > n_sim_day) break

      t_prev <- t_sim - 1L

      # Index by the PREVIOUS day's month. The broadcast form indexed the
      # full-length vectors at t_prev, and those vectors carried the
      # probabilities of the month that day falls in -- so the month-order
      # position of sim_month[t_prev] selects exactly the same row.
      m_idx_prev <- month_to_year_index[sim_month[t_prev]]
      if (is.na(m_idx_prev)) m_idx_prev <- 1L

      cur_month <- sim_month[t_sim]
      m_idx <- month_to_year_index[cur_month]
      if (is.na(m_idx)) m_idx <- 1L

      # Continue with the next observed day. Over the observed record these days
      # follow the observed transition probabilities, so the chain is kept.
      next_state <- NA_integer_
      i <- sim_obs_idx[t_prev] + 1L
      if (continue_u[t_sim] < continue_prob && i > 1L && i <= length(obs_precip_sub) &&
          obs_wyear_sub[i] == obs_wyear_sub[i - 1L]) {
        state_obs <- (obs_precip_sub[i] > wet_threshold_by_month_order[m_idx]) +
          (obs_precip_sub[i] > extreme_threshold_by_month_order[m_idx])
        if (use_spell_factors) {
          cols <- 3L * sim_precip_state[t_prev] + 1:3
          next_state <- .coupled_state(state_obs, observed_probs[m_idx_prev, cols],
            markov_probs[m_idx_prev, cols], continue_u[t_sim] / continue_prob, rn_all[t_prev])
        }
        if (is.na(next_state)) {
          sim_daily_precip[t_sim] <- obs_precip_sub[i]
          sim_daily_temp[t_sim] <- obs_temp_sub[i]
          sim_obs_date[t_sim] <- obs_date_sub[i]
          sim_obs_idx[t_sim] <- i
          sim_precip_state[t_sim] <- state_obs
          next
        }
      }

      # Otherwise draw a state and jump to a matching observed day
      if (is.na(next_state)) {
        next_state <- markov_next_state(
          state_prev = sim_precip_state[t_prev],
          u_rand = rn_all[t_prev],
          idx = m_idx_prev,
          p00 = markov_probs[, 1L],
          p01 = markov_probs[, 2L],
          p10 = markov_probs[, 4L],
          p11 = markov_probs[, 5L],
          p20 = markov_probs[, 7L],
          p21 = markov_probs[, 8L]
        )
      }
      sim_precip_state[t_sim] <- next_state

      obs_day_candidates <- obs_day_lookup[[sim_monthday_key[t_sim]]]
      if (!length(obs_day_candidates)) obs_day_candidates <- which(obs_month_sub == cur_month)

      if (!length(obs_day_candidates)) {
        sim_daily_precip[t_sim] <- sim_daily_precip[t_prev]
        sim_daily_temp[t_sim] <- sim_daily_temp[t_prev]
        sim_obs_date[t_sim] <- sim_obs_date[t_prev]
        next
      }

      obs_window_idx <- expand_indices(obs_day_candidates, offsets7, length(obs_precip_sub))

      if (!length(obs_window_idx)) {
        i <- .draw_one(obs_day_candidates, obs_weight_sub)
        sim_daily_precip[t_sim] <- obs_precip_sub[i]
        sim_daily_temp[t_sim] <- obs_temp_sub[i]
        sim_obs_date[t_sim] <- obs_date_sub[i]
        sim_obs_idx[t_sim] <- i
        next
      }

      transition_match_pos <- match_transition_positions(
        state_from = sim_precip_state[t_prev],
        state_to = sim_precip_state[t_sim],
        precip_vec = obs_precip_sub,
        day0_idx = obs_window_idx,
        wet_threshold = wet_threshold_by_month_order[m_idx],
        extreme_threshold = extreme_threshold_by_month_order[m_idx]
      )

      if (!length(transition_match_pos)) {
        obs_window_idx <- expand_indices(obs_day_candidates, offsets61, length(obs_precip_sub))
        transition_match_pos <- match_transition_positions(
          state_from = sim_precip_state[t_prev],
          state_to = sim_precip_state[t_sim],
          precip_vec = obs_precip_sub,
          day0_idx = obs_window_idx,
          wet_threshold = wet_threshold_by_month_order[m_idx],
          extreme_threshold = extreme_threshold_by_month_order[m_idx]
        )
      }

      if (!length(transition_match_pos)) {
        fb <- which(obs_month_sub == cur_month & (seq_along(obs_precip_sub) + 1L) <= length(obs_precip_sub))
        fb <- fb[obs_wyear_sub[fb] == obs_wyear_sub[fb + 1L]]
        if (!length(fb)) {
          fb <- which((seq_along(obs_precip_sub) + 1L) <= length(obs_precip_sub))
          fb <- fb[obs_wyear_sub[fb] == obs_wyear_sub[fb + 1L]]
        }

        i <- .draw_one(fb, obs_weight_sub)
        sim_daily_precip[t_sim] <- obs_precip_sub[i]
        sim_daily_temp[t_sim] <- obs_temp_sub[i]
        sim_obs_date[t_sim] <- obs_date_sub[i]
        sim_obs_idx[t_sim] <- i
        next
      }

      obs_day0_idx <- obs_window_idx[transition_match_pos]

      # Exclude artificial transitions at year-block boundaries in the KNN subset
      obs_day0_idx <- obs_day0_idx[obs_wyear_sub[obs_day0_idx] == obs_wyear_sub[obs_day0_idx + 1L]]

      if (!length(obs_day0_idx)) {
        fb <- which(obs_month_sub == cur_month & (seq_along(obs_precip_sub) + 1L) <= length(obs_precip_sub))
        fb <- fb[obs_wyear_sub[fb] == obs_wyear_sub[fb + 1L]]
        if (!length(fb)) {
          fb <- which((seq_along(obs_precip_sub) + 1L) <= length(obs_precip_sub))
          fb <- fb[obs_wyear_sub[fb] == obs_wyear_sub[fb + 1L]]
        }

        i <- .draw_one(fb, obs_weight_sub)
        sim_daily_precip[t_sim] <- obs_precip_sub[i]
        sim_daily_temp[t_sim] <- obs_temp_sub[i]
        sim_obs_date[t_sim] <- obs_date_sub[i]
        sim_obs_idx[t_sim] <- i
        next
      }

      # Do not repeat the previous day while any other day offers the transition
      repeats <- obs_day0_idx == sim_obs_idx[t_prev] - 1L
      if (!all(repeats)) obs_day0_idx <- obs_day0_idx[!repeats]

      # Stay in the observed year of the previous day when it offers a matching
      # transition. Restricting before the KNN keeps the nearest-neighbour choice;
      # restricting after it would replace that choice with a random day.
      same_year <- obs_wyear_sub[obs_day0_idx] == obs_wyear_sub[sim_obs_idx[t_prev]]
      if (any(same_year)) obs_day0_idx <- obs_day0_idx[same_year]

      obs_day1_idx <- obs_day0_idx + 1L
      obs_precip_day1 <- obs_precip_sub[obs_day1_idx]
      obs_temp_day1 <- obs_temp_sub[obs_day1_idx]
      date_day1 <- obs_date_sub[obs_day1_idx]

      # Integer position, not as.character(cur_month): these vectors are built
      # with names "1".."12" in order, so element cur_month is the same one the
      # name lookup returned -- four fewer string coercions per simulated day.
      mean_precip_m <- obs_month_mean_precip[[cur_month]]
      mean_temp_m <- obs_month_mean_temp[[cur_month]]

      cur_sim_daily_precip_anom <- sim_daily_precip[t_prev] - mean_precip_m
      cur_sim_daily_temp_anom <- sim_daily_temp[t_prev] - mean_temp_m

      precip_day0_anom <- obs_precip_sub[obs_day0_idx] - mean_precip_m
      temp_day0_anom <- obs_temp_sub[obs_day0_idx] - mean_temp_m

      knn_daily_k <- max(1L, round(sqrt(length(obs_day0_idx))))
      knn_daily_k <- min(knn_daily_k, length(obs_day0_idx))

      knn_draw_pos <- .knn_draw_one_rank(
        candidates = cbind(precip_day0_anom, temp_day0_anom),
        target = c(cur_sim_daily_precip_anom, cur_sim_daily_temp_anom),
        k = knn_daily_k,
        weights = knn_weights_by_month[[m_idx]],
        u = daily_knn_u[t_sim],
        candidate_weight = obs_weight_sub[obs_day0_idx]
      )

      draw_idx <- get_result_index(idx = knn_draw_pos, candidate_precip = obs_precip_day1)

      if (is.na(draw_idx) || draw_idx < 1L || draw_idx > length(obs_precip_day1)) {
        draw_idx <- sample(seq_along(obs_precip_day1), 1L)
      }

      sim_daily_precip[t_sim] <- obs_precip_day1[draw_idx]
      sim_daily_temp[t_sim] <- obs_temp_day1[draw_idx]
      sim_obs_date[t_sim] <- date_day1[draw_idx]
      sim_obs_idx[t_sim] <- obs_day1_idx[draw_idx]
    }
  }

  class(sim_obs_date) <- "Date"
  sim_obs_date
}


#' State that reconciles an observed transition with adjusted probabilities
#'
#' Continuing with the next observed day reproduces the observed transition
#' probabilities `p`. When spell factors ask for other probabilities `q`, the
#' observed state `s` is kept with probability `min(1, q[s] / p[s])`, and
#' otherwise replaced by a state drawn in proportion to `max(0, q - p)`. The
#' resulting states follow `q` exactly, with as few replacements as possible.
#'
#' @param state Integer 0, 1 or 2, the state of the next observed day.
#' @param p,q Numeric vectors of length 3, observed and adjusted probabilities
#'   of the next state.
#' @param u_keep,u_draw Uniform random numbers for the two decisions.
#' @return `NA` when the observed state is kept, otherwise the new state.
#' @keywords internal
#' @noRd
.coupled_state <- function(state, p, q, u_keep, u_draw) {
  if (u_keep * p[state + 1L] <= q[state + 1L]) return(NA_integer_)
  excess <- cumsum(pmax(q - p, 0))
  which(u_draw * excess[3L] <= excess)[1L] - 1L
}


#' Weighted quantile and standard deviation
#'
#' The quantile is the smallest value whose cumulative weight share reaches
#' `prob`. Both are what the unweighted statistics converge to when each
#' observation is repeated in proportion to its weight.
#'
#' @param x Numeric vector.
#' @param w Numeric vector of non-negative weights, as long as `x`.
#' @param prob Numeric between 0 and 1.
#' @return A single number; `NA` for the quantile of an empty vector.
#' @keywords internal
#' @noRd
.weighted_quantile <- function(x, w, prob) {
  if (!length(x)) return(NA_real_)
  o <- order(x)
  share <- cumsum(w[o]) / sum(w)
  # The tolerance keeps rounding in cumsum() from moving the result up one value
  x[o][which(share >= prob - 1e-12)[1L]]
}

.weighted_sd <- function(x, w) {
  sqrt(stats::weighted.mean((x - stats::weighted.mean(x, w))^2, w))
}


#' Expand Index Positions by Fixed Offsets
#'
#' @description
#' Expands a vector of base index positions by adding a set of integer offsets,
#' returning all valid index positions within a specified upper bound. This is
#' typically used to generate moving windows or neighborhood indices around
#' reference positions (e.g., expanding event days to adjacent days).
#'
#' @param base_idx Integer vector of base index positions to be expanded.
#' @param offset_vec Integer vector of offsets to apply to each element of
#'   \code{base_idx}. Offsets may be positive, negative, or zero.
#' @param n_max Integer. Maximum allowable index length; expanded indices are
#'   constrained to the range \code{1:(n_max - 1)}.
#'
#' @details
#' For each element in \code{base_idx}, all values in \code{offset_vec} are added.
#' Resulting indices that are less than or equal to zero, or for which
#' \code{index + 1 > n_max}, are discarded. The function does not enforce
#' uniqueness or sorting of the output.
#'
#' @return
#' Integer vector of expanded index positions that satisfy the validity
#' constraints.
#'
#' @examples
#' base_idx <- c(5, 10)
#' offset_vec <- -1:1
#' weathergenr:::expand_indices(base_idx, offset_vec, n_max = 15)
#'
#' @keywords internal
expand_indices <- function(base_idx, offset_vec, n_max) {
  expanded_idx <- base_idx[rep(seq_along(base_idx), each = length(offset_vec))] +
    rep(offset_vec, times = length(base_idx))
  expanded_idx[expanded_idx > 0 & (expanded_idx + 1L) <= n_max]
}


#' Estimate Monthly Occurrence-State Markov Transition Probabilities
#'
#' @description
#' Estimates month-specific transition probabilities for a three-state
#' precipitation occurrence Markov chain (dry, wet, very wet) from observed
#' daily precipitation data, and maps these probabilities onto a simulated
#' time axis.
#'
#' Transition probabilities are inferred from observed lag-1 to lag-0
#' precipitation pairs using month-dependent wet and extreme thresholds.
#' A Dirichlet-type smoothing is applied to avoid zero-probability transitions,
#' with the effective smoothing strength decreasing automatically with the
#' number of observed transitions per month.
#'
#' The function supports both calendar-year and water-year simulations.
#' The regime is inferred from month_order: if `month_order[1] == 1`,
#' calendar-year logic is used; otherwise, water-year logic is assumed.
#'
#' Optional spell-persistence modifiers are applied to dry and wet states to
#' influence transition persistence. After these adjustments, transition
#' probabilities are explicitly normalized to ensure stochastic validity
#' (non-negativity and rows summing to one).
#'
#' The estimated monthly transition probabilities are assigned to all simulated
#' days that fall within the target simulation year and corresponding calendar
#' month.
#'
#' @param precip_lag0 Numeric vector. Observed daily precipitation at lag 0
#'   (current day) used to estimate state transitions.
#' @param precip_lag1 Numeric vector. Observed daily precipitation at lag 1
#'   (previous day) used to estimate state transitions.
#' @param month_lag0 Integer vector (1-12). Calendar month corresponding to
#'   precip_lag0.
#' @param month_lag1 Integer vector (1-12). Calendar month corresponding to
#'   precip_lag1.
#' @param year_lag0 Optional integer vector. Calendar year or water year
#'   corresponding to precip_lag0. If provided together with year_lag1,
#'   transitions are restricted to same-year pairs.
#' @param year_lag1 Optional integer vector. Calendar year or water year
#'   corresponding to precip_lag1.
#' @param wet_threshold Numeric vector of length 12. Monthly precipitation
#'   thresholds separating dry and wet states, aligned to month_order. Must not
#'   exceed \code{extreme_threshold} elementwise; an inverted pair is an error.
#' @param extreme_threshold Numeric vector of length 12. Monthly precipitation
#'   thresholds separating wet and very wet states, aligned to month_order.
#' @param month_order Integer vector of length 12 defining the simulated ordering
#'   of months (for example 1:12 for calendar years or c(10:12, 1:9) for
#'   October-start water years).
#' @param sim_month Integer vector. Calendar month for each simulated day.
#' @param sim_wyear Integer vector. Simulation year (calendar or water year,
#'   depending on regime) for each simulated day.
#' @param year_idx Integer. Index of the current simulated year (1-based).
#' @param sim_start_year Integer. First year of the simulation, interpreted as a
#'   calendar year or water year depending on the simulation regime.
#' @param dry_spell_factor_month Numeric vector of length 12. Monthly multiplicative
#'   factors controlling dry-state persistence. Values greater than 1 reduce
#'   dry-state exit probabilities (dry->wet and dry->very wet) before
#'   renormalization, which lengthens dry spells.
#' @param wet_spell_factor_month Numeric vector of length 12. Monthly multiplicative
#'   factors controlling wet-state persistence.
#' @param n_days_sim Integer. Total number of simulated days. Determines the
#'   length of the returned probability vectors.
#' @param dirichlet_alpha Numeric. Base smoothing strength for transition-probability
#'   estimation. The effective smoothing applied in each month is
#'   dirichlet_alpha / sqrt(n_transitions_m), where n_transitions_m is the number of observed transitions
#'   in that month. Note this shrinks the prior itself with sample size, so its
#'   influence falls off faster than the usual fixed-alpha smoothing: with a
#'   month's worth of daily transitions from a few decades the effective alpha
#'   is a few hundredths. \code{\link{generate_weather}} does not expose it and
#'   always uses the default.
#' @param wet_q,extreme_q Numeric in (0, 1). Quantiles defining the wet and
#'   extreme states. Used only as a fallback, to derive a pooled threshold for
#'   any month whose supplied \code{wet_threshold} or \code{extreme_threshold}
#'   is not finite. Defaults reproduce the previous fixed 0.2 / 0.8 behaviour;
#'   pass the values the rest of the run uses so a degenerate month does not
#'   silently switch to a different definition of "wet".
#'
#' @return
#' A named list of nine numeric vectors, each of length n_days_sim,
#' representing time-varying transition probabilities:
#' \itemize{
#'   \item p00_final: P(dry to dry)
#'   \item p01_final: P(dry to wet)
#'   \item p02_final: P(dry to very wet)
#'   \item p10_final: P(wet to dry)
#'   \item p11_final: P(wet to wet)
#'   \item p12_final: P(wet to very wet)
#'   \item p20_final: P(very wet to dry)
#'   \item p21_final: P(very wet to wet)
#'   \item p22_final: P(very wet to very wet)
#' }
#'
#' @details
#' Precipitation occurrence states are defined as:
#' \describe{
#'   \item{Dry}{Precipitation less than or equal to the monthly wet threshold}
#'   \item{Wet}{Precipitation greater than the wet threshold and less than or
#'              equal to the extreme threshold}
#'   \item{Very wet}{Precipitation greater than the extreme threshold}
#' }
#'
#' All transition-probability rows are explicitly normalized after smoothing and
#' spell adjustments to ensure valid Markov-chain behavior.
#'
#' @export
estimate_monthly_markov_probs <- function(
    precip_lag0,
    precip_lag1,
    month_lag0,
    month_lag1,
    year_lag0 = NULL,
    year_lag1 = NULL,
    wet_threshold,
    extreme_threshold,
    month_order,
    sim_month,
    sim_wyear,
    year_idx,
    sim_start_year,
    dry_spell_factor_month,
    wet_spell_factor_month,
    n_days_sim,
    dirichlet_alpha = 1.0,
    wet_q = 0.2,
    extreme_q = 0.8
) {

  if (!is.finite(dirichlet_alpha) || dirichlet_alpha < 0) {
    stop("dirichlet_alpha must be a non-negative finite number", call. = FALSE)
  }

  # The three-state encoding below assumes the thresholds are ordered. This was
  # previously implicit: an inverted pair silently produced a "wet" state that
  # no observation could occupy.
  if (any(wet_threshold > extreme_threshold, na.rm = TRUE)) {
    stop("wet_threshold must not exceed extreme_threshold.", call. = FALSE)
  }

  use_water_year <- (month_order[1] != 1)
  sim_target_year <- if (use_water_year) (sim_start_year + year_idx) else (sim_start_year + year_idx - 1)

  # Which months actually occur in the target simulation year. One pass over
  # sim_wyear/sim_month replaces the twelve full-length which() scans the
  # month loop used to run.
  in_year <- sim_wyear == sim_target_year
  months_present <- month_order %in% unique(sim_month[in_year])

  probs_m <- .markov_month_probs(
    precip_lag0            = precip_lag0,
    precip_lag1            = precip_lag1,
    month_lag0             = month_lag0,
    month_lag1             = month_lag1,
    year_lag0              = year_lag0,
    year_lag1              = year_lag1,
    wet_threshold          = wet_threshold,
    extreme_threshold      = extreme_threshold,
    month_order            = month_order,
    months_present         = months_present,
    use_water_year         = use_water_year,
    dry_spell_factor_month = dry_spell_factor_month,
    wet_spell_factor_month = wet_spell_factor_month,
    dirichlet_alpha        = dirichlet_alpha,
    wet_q                  = wet_q,
    extreme_q              = extreme_q
  )

  # Broadcast the per-month rows onto the simulated time axis. This is what the
  # public contract promises; callers inside the package use
  # .markov_month_probs() directly and index by month instead, avoiding nine
  # length-n_days_sim allocations per simulated year.
  idx_year <- which(in_year)
  month_pos <- match(sim_month[idx_year], month_order)

  expand <- function(k) {
    v <- rep(NA_real_, n_days_sim)
    v[idx_year] <- probs_m[month_pos, k]
    v
  }

  list(
    p00_final = expand(1L), p01_final = expand(2L), p02_final = expand(3L),
    p10_final = expand(4L), p11_final = expand(5L), p12_final = expand(6L),
    p20_final = expand(7L), p21_final = expand(8L), p22_final = expand(9L)
  )
}


#' Month-resolved Markov transition probabilities
#'
#' The computational core of [estimate_monthly_markov_probs()], returning one
#' row per entry of `month_order` instead of one value per simulated day.
#'
#' `estimate_monthly_markov_probs()` broadcasts these rows across the simulated
#' time axis, which its documented return value requires. Callers inside the
#' package do not need that: the daily loop looks up a single month at a time,
#' so it uses this matrix directly and avoids allocating nine vectors of length
#' `365 * n_years` for every simulated year -- quadratic in `n_years` in
#' aggregate.
#'
#' @inheritParams estimate_monthly_markov_probs
#' @param months_present Logical vector, one entry per `month_order` element.
#'   `FALSE` leaves that month's row `NA`, matching the old behaviour for a
#'   month with no simulated day in the target year.
#' @param use_water_year Logical. Selects the lag guard when `year_lag0` and
#'   `year_lag1` are absent.
#' @param day_weight Numeric vector as long as `precip_lag0`, the weight of each
#'   transition in the counts. It should average 1, because the smoothing is set
#'   from the unweighted number of transitions.
#' @return Numeric matrix, `length(month_order)` rows by 9 columns ordered
#'   `00, 01, 02, 10, 11, 12, 20, 21, 22`.
#' @keywords internal
#' @noRd
.markov_month_probs <- function(
    precip_lag0,
    precip_lag1,
    month_lag0,
    month_lag1,
    year_lag0,
    year_lag1,
    wet_threshold,
    extreme_threshold,
    month_order,
    months_present,
    use_water_year,
    dry_spell_factor_month,
    wet_spell_factor_month,
    dirichlet_alpha = 1.0,
    wet_q = 0.2,
    extreme_q = 0.8,
    day_weight = rep(1, length(precip_lag0))
) {

  # Evaluated before precip_lag0 is filtered below, which would shorten the default
  force(day_weight)

  use_spell_adjustment <- any(abs(dry_spell_factor_month - 1) > 1e-10) ||
    any(abs(wet_spell_factor_month - 1) > 1e-10)

  # Strong lag guard
  if (!is.null(year_lag0) && !is.null(year_lag1)) {
    keep_idx <- year_lag0 == year_lag1
    precip_lag0 <- precip_lag0[keep_idx]
    precip_lag1 <- precip_lag1[keep_idx]
    month_lag0  <- month_lag0[keep_idx]
    month_lag1  <- month_lag1[keep_idx]
    day_weight  <- day_weight[keep_idx]
  } else if (!use_water_year) {
    keep_idx <- month_lag0 >= month_lag1
    precip_lag0 <- precip_lag0[keep_idx]
    precip_lag1 <- precip_lag1[keep_idx]
    month_lag0  <- month_lag0[keep_idx]
    month_lag1  <- month_lag1[keep_idx]
    day_weight  <- day_weight[keep_idx]
  }

  # Map each observation to month index
  month_order_idx_lag1 <- match(month_lag1, month_order)
  month_order_idx_lag0 <- match(month_lag0, month_order)

  wet_threshold_lag1 <- wet_threshold[month_order_idx_lag1]
  extreme_threshold_lag1 <- extreme_threshold[month_order_idx_lag1]
  wet_threshold_lag0 <- wet_threshold[month_order_idx_lag0]
  extreme_threshold_lag0 <- extreme_threshold[month_order_idx_lag0]

  # Handle non-finite thresholds (fallback to global)
  if (any(!is.finite(wet_threshold_lag1)) || any(!is.finite(extreme_threshold_lag1))) {
    # The run's own wet/extreme definitions, not fixed 0.2/0.8. This branch is
    # unreachable from resample_weather_dates(), which fills any NA monthly
    # threshold with the configured quantiles before calling in; it exists for
    # direct callers of estimate_monthly_markov_probs(), where silently
    # substituting a different definition of "wet" would be its own bug.
    wet_threshold_global <- quantile(precip_lag1, wet_q, na.rm = TRUE)
    pos <- precip_lag1[precip_lag1 > 0]
    extreme_threshold_global <- quantile(if (length(pos)) pos else precip_lag1, extreme_q, na.rm = TRUE)

    wet_threshold_lag1[!is.finite(wet_threshold_lag1)] <- wet_threshold_global
    extreme_threshold_lag1[!is.finite(extreme_threshold_lag1)] <- extreme_threshold_global
    wet_threshold_lag0[!is.finite(wet_threshold_lag0)] <- wet_threshold_global
    extreme_threshold_lag0[!is.finite(extreme_threshold_lag0)] <- extreme_threshold_global
  }

  # Sum of two comparisons rather than nested ifelse(); see
  # match_transition_positions() for the reasoning. NA propagates identically
  # under both forms. Valid because wet_threshold <= extreme_threshold, checked
  # on entry.
  state_lag1 <- (precip_lag1 > wet_threshold_lag1) +
    (precip_lag1 > extreme_threshold_lag1)

  state_lag0 <- (precip_lag0 > wet_threshold_lag0) +
    (precip_lag0 > extreme_threshold_lag0)

  probs_m <- matrix(NA_real_, nrow = length(month_order), ncol = 9L)

  for (m in seq_along(month_order)) {

    mm <- month_order[m]
    if (!months_present[m]) next

    x <- which(month_lag1 == mm)
    n_transitions_m <- length(x)
    dirichlet_alpha_m_eff <- if (n_transitions_m > 0L) dirichlet_alpha / sqrt(n_transitions_m) else dirichlet_alpha

    if (!length(x)) {
      probs_m[m, ] <- c(1, 0, 0, 1, 0, 0, 1, 0, 0)
      next
    }

    s1 <- state_lag1[x]
    s0 <- state_lag0[x]
    w <- day_weight[x]

    n00 <- sum(w * (s1 == 0 & s0 == 0))
    n01 <- sum(w * (s1 == 0 & s0 == 1))
    n02 <- sum(w * (s1 == 0 & s0 == 2))

    n10 <- sum(w * (s1 == 1 & s0 == 0))
    n11 <- sum(w * (s1 == 1 & s0 == 1))
    n12 <- sum(w * (s1 == 1 & s0 == 2))

    n20 <- sum(w * (s1 == 2 & s0 == 0))
    n21 <- sum(w * (s1 == 2 & s0 == 1))
    n22 <- sum(w * (s1 == 2 & s0 == 2))

    p_dry <- c(n00, n01, n02) + dirichlet_alpha_m_eff
    p_wet <- c(n10, n11, n12) + dirichlet_alpha_m_eff
    p_vwt <- c(n20, n21, n22) + dirichlet_alpha_m_eff

    p_dry <- p_dry / sum(p_dry)
    p_wet <- p_wet / sum(p_wet)
    p_vwt <- p_vwt / sum(p_vwt)

    if (use_spell_adjustment) {
      # Index by calendar month (mm), not by position in month_order (m).
      # See .scale_spell_length() for what the factors mean.
      # dry/wet_spell_factor_month are length-12 vectors indexed 1=Jan..12=Dec.
      dry_factor_m <- dry_spell_factor_month[mm]
      wet_factor_m <- wet_spell_factor_month[mm]

      if (!is.finite(dry_factor_m) || dry_factor_m <= 0) dry_factor_m <- 1
      if (!is.finite(wet_factor_m) || wet_factor_m <= 0) wet_factor_m <- 1

      # A dry spell continues while the chain stays in state 0.
      if (abs(dry_factor_m - 1) > 1e-10) {
        p_dry <- .scale_spell_length(p_dry, stay = 1L, factor = dry_factor_m)
      }

      # A wet spell continues while the chain stays in EITHER non-dry state, so
      # both rows must slow their return to dry. Adjusting only the wet row --
      # as this did -- left an extreme day ending a spell at the historical
      # rate, so the factor did less the wetter the month was.
      if (abs(wet_factor_m - 1) > 1e-10) {
        p_wet <- .scale_spell_length(p_wet, stay = c(2L, 3L), factor = wet_factor_m)
        p_vwt <- .scale_spell_length(p_vwt, stay = c(2L, 3L), factor = wet_factor_m)
      }
    }

    probs_m[m, ] <- c(p_dry, p_wet, p_vwt)
  }

  probs_m
}


#' Rescale a transition row to a target mean spell length
#'
#' @description
#' Given one row of a Markov transition matrix and the states that continue the
#' current spell, rescales the row so the mean spell length is multiplied by
#' `factor`.
#'
#' @details
#' A spell that continues with probability `p_stay` has mean length
#' `1 / (1 - p_stay)`, so multiplying that length by `f` means dividing the exit
#' probability by `f`. The exit entries are scaled by `1 / f` and the staying
#' entries absorb the remainder in proportion, which leaves the relative split
#' among exit states, and among staying states, untouched.
#'
#' This replaces an earlier rule that divided the individual exit probabilities
#' by the factor and renormalised. That rule moved spell length in the right
#' direction but by an amount nobody could predict: on the packaged record a
#' `dry_spell_factor` of 3 lengthened mean dry spells by 1.46x, and 1.5 by
#' 1.11x. It also shifted the unconditional wet-day fraction as a side effect,
#' by nearly 5 percent at a factor of 3, so the knob was not separable from the
#' wet-day frequency it was not supposed to touch.
#'
#' @param p Numeric vector of transition probabilities summing to one.
#' @param stay Integer indices of `p` whose states continue the spell.
#' @param factor Positive numeric. Multiplier on the mean spell length.
#' @param eps Numeric floor and ceiling on the resulting exit probability, so a
#'   large factor cannot produce an absorbing state.
#' @return Numeric vector of the same length, summing to one.
#' @keywords internal
#' @noRd
.scale_spell_length <- function(p, stay, factor, eps = 1e-6) {
  p <- as.numeric(p)
  exit <- setdiff(seq_along(p), stay)

  p_exit_old <- sum(p[exit])
  if (!is.finite(p_exit_old) || p_exit_old <= 0) return(p)

  p_exit_new <- min(max(p_exit_old / factor, eps), 1 - eps)

  out <- p
  out[exit] <- p[exit] * (p_exit_new / p_exit_old)

  p_stay_old <- sum(p[stay])
  out[stay] <- if (p_stay_old > 0) {
    p[stay] * ((1 - p_exit_new) / p_stay_old)
  } else {
    (1 - p_exit_new) / length(stay)
  }

  normalize_probs(out, fallback_prob = p)
}


#' Normalize a Probability Vector with Robust Fallback Handling
#'
#' @description
#' Normalizes a numeric vector to sum to one, treating non-finite and negative
#' values as zero. If the total mass is zero after cleaning, a fallback
#' distribution is returned instead.
#'
#' @param prob Numeric vector of (unnormalized) probabilities or weights.
#'   Non-finite values (\code{NA}, \code{NaN}, \code{Inf}) and negative values
#'   are set to zero prior to normalization.
#' @param fallback_prob Optional numeric vector to return when \code{prob} has zero
#'   total mass after cleaning. If \code{NULL} (default), a uniform distribution
#'   of length \code{length(prob)} is returned.
#'
#' @details
#' This helper is intended for internal use in stochastic or probabilistic
#' workflows where degenerate or numerically unstable probability vectors may
#' arise. The function does not check that \code{fallback_prob} sums to one; this is
#' assumed to be ensured by the caller.
#'
#' @return
#' Numeric vector of probabilities summing to one. If a fallback is used, the
#' returned vector is either \code{fallback_prob} or a uniform distribution.
#'
#' @examples
#' \dontrun{
#' prob <- c(0.2, NA, -0.1, 0.5)
#' normalize_probs(prob)
#'
#' normalize_probs(c(0, 0, 0))
#'
#' normalize_probs(c(0, 0, 0), fallback_prob = c(0.7, 0.2, 0.1))
#' }
#'
#' @keywords internal
normalize_probs <- function(prob, fallback_prob = NULL) {
  prob[!is.finite(prob) | prob < 0] <- 0
  s <- sum(prob)
  if (s > 0) {
    prob / s
  } else {
    if (is.null(fallback_prob)) {
      rep(1 / length(prob), length(prob))
    } else {
      fallback_prob
    }
  }
}



#' Determine Next State in a First-Order Markov Chain
#'
#' Given the previous state and a random number `u_rand`, this function returns the next
#' state in a 3-state first-order Markov chain. The transition probabilities are
#' state- and index-specific.
#'
#' States are typically defined as:
#' - 0: Dry
#' - 1: Wet
#' - 2: Extreme
#'
#' The transition is determined using cumulative probabilities for the transitions
#' to state 0 and 1. Any remaining probability is assigned to state 2.
#'
#' @param state_prev Integer. The current (previous) state (0, 1, or 2).
#' @param u_rand Numeric. A random number in `[0, 1]` used to sample the next state.
#' @param idx Integer. Index for selecting transition probabilities (e.g., time step or spatial location).
#' @param p00 Numeric vector. Probability of transition from state 0 to 0.
#' @param p01 Numeric vector. Probability of transition from state 0 to 1.
#' @param p10 Numeric vector. Probability of transition from state 1 to 0.
#' @param p11 Numeric vector. Probability of transition from state 1 to 1.
#' @param p20 Numeric vector. Probability of transition from state 2 to 0.
#' @param p21 Numeric vector. Probability of transition from state 2 to 1.
#'
#' @return Integer. The next state (0, 1, or 2).
#'
#' @examples
#' set.seed(123)
#' u_rand <- runif(1)
#' markov_next_state(
#'   state_prev = 1,
#'   u_rand = u_rand,
#'   idx = 5,
#'   p00 = rep(0.7, 10),
#'   p01 = rep(0.2, 10),
#'   p10 = rep(0.3, 10),
#'   p11 = rep(0.4, 10),
#'   p20 = rep(0.1, 10),
#'   p21 = rep(0.3, 10)
#' )
#'
#' @export
markov_next_state <- function(state_prev, u_rand, idx, p00, p01, p10, p11, p20, p21) {

  if (!is.finite(u_rand)) u_rand <- 0
  if (u_rand < 0) u_rand <- 0
  if (u_rand > 1) u_rand <- 1

  if (!(state_prev %in% c(0L, 1L, 2L))) {
    if (!isTRUE(getOption("weathergenr.markov_invalid_state_warned", FALSE))) {
      warning(
        "Invalid 'state_prev' encountered; defaulting to dry state (0).",
        call. = FALSE
      )
      options(weathergenr.markov_invalid_state_warned = TRUE)
    }
    state_prev <- 0L
  }

  n <- length(p00)
  if (idx < 1L) idx <- 1L
  if (idx > n)  idx <- n

  if (state_prev == 0L) {
    p_to0 <- p00[idx]
    p_to1 <- p01[idx]
  } else if (state_prev == 1L) {
    p_to0 <- p10[idx]
    p_to1 <- p11[idx]
  } else {
    p_to0 <- p20[idx]
    p_to1 <- p21[idx]
  }

  if (!is.finite(p_to0)) p_to0 <- 0
  if (!is.finite(p_to1)) p_to1 <- 0

  if (p_to0 < 0) p_to0 <- 0
  if (p_to1 < 0) p_to1 <- 0

  row_sum <- p_to0 + p_to1
  if (row_sum > 1) {
    if (row_sum > 1.01) {
      warning(sprintf(
        "Invalid transition probabilities: sum = %.3f at index %s.",
        row_sum,
        format(idx, big.mark = ",")
      ))
    }
    p_to0 <- p_to0 / row_sum
    p_to1 <- p_to1 / row_sum
  }

  if (u_rand < p_to0) {
    0L
  } else if (u_rand < (p_to0 + p_to1)) {
    1L
  } else {
    2L
  }
}


#' Get Positions of a Specific Occurrence State Transition Within Candidate Indices
#'
#' Returns the positions within `day0_idx` where a specified state transition occurs,
#' based on wet/dry/extreme day thresholds.
#'
#' Occurrence states are defined as:
#' - 0: Dry day (precipitation <= wet_threshold)
#' - 1: Wet day (precipitation > wet_threshold and <= extreme_threshold)
#' - 2: Extreme wet day (precipitation > extreme_threshold)
#'
#' @param state_from Integer. The current occurrence state (0 = dry, 1 = wet, 2 = extreme).
#' @param state_to Integer. The next occurrence state (0 = dry, 1 = wet, 2 = extreme).
#' @param precip_vec Numeric vector of precipitation values.
#' @param day0_idx Integer vector of indices representing candidate "day 0" positions
#'   in the time series.
#' @param wet_threshold Numeric. Threshold separating dry and wet days. Must not
#'   exceed \code{extreme_threshold}; an inverted pair is an error.
#' @param extreme_threshold Numeric. Threshold above which days are considered extreme.
#'
#' @return
#' Integer vector of positions within `day0_idx` where the transition from
#' `state_from` to `state_to` occurs.
#'
#' @examples
#' precip_vec <- c(0, 0, 5, 15, 30, 0, 2, 25, 40, 0)
#' day0_idx <- 1:(length(precip_vec) - 1)
#' wet_threshold <- 1
#' extreme_threshold <- 20
#'
#' match_transition_positions(0, 1, precip_vec, day0_idx, wet_threshold, extreme_threshold)
#' match_transition_positions(1, 2, precip_vec, day0_idx, wet_threshold, extreme_threshold)
#' match_transition_positions(2, 0, precip_vec, day0_idx, wet_threshold, extreme_threshold)
#'
#' @keywords internal
#' @noRd
match_transition_positions <- function(
    state_from,
    state_to,
    precip_vec,
    day0_idx,
    wet_threshold,
    extreme_threshold) {

  if (isTRUE(wet_threshold > extreme_threshold)) {
    stop("wet_threshold must not exceed extreme_threshold.", call. = FALSE)
  }

  precip_day0 <- precip_vec[day0_idx]
  precip_day1 <- precip_vec[day0_idx + 1L]

  # Sum of two comparisons rather than nested ifelse(): the state encoding is
  # monotone in precipitation, so `(p > wet) + (p > extreme)` yields the same
  # 0/1/2 integers about 4.5x faster -- ifelse() allocates a logical mask plus
  # both branch vectors on every call, and this runs 365 * n_years times per
  # realization. Requires wet_threshold <= extreme_threshold, checked above.
  state_day0 <- (precip_day0 > wet_threshold) + (precip_day0 > extreme_threshold)
  state_day1 <- (precip_day1 > wet_threshold) + (precip_day1 > extreme_threshold)

  which(state_day0 == state_from & state_day1 == state_to)
}


#' Safely Get or Sample an Index from a Vector
#'
#' Returns a valid index from `candidate_precip` based on the provided `idx`.
#' If `idx` is missing, out of bounds, or invalid, a random index is sampled instead.
#' If `candidate_precip` is empty, `NA_integer_` is returned.
#'
#' @param idx Integer-valued scalar. Proposed index for retrieving an element
#'   from `candidate_precip`. Non-integer or invalid values trigger resampling.
#' @param candidate_precip Numeric vector. A set of candidate precipitation values (e.g., for the next day).
#'
#' @return Integer. A valid index from `candidate_precip`, or `NA_integer_` if `candidate_precip` is empty.
#'
#' @examples
#' candidate_precip <- c(0, 5, 10, 20)
#' get_result_index(2, candidate_precip)
#'
#' set.seed(1)
#' get_result_index(10, candidate_precip)
#'
#' get_result_index(NA, candidate_precip)
#' get_result_index(1, numeric(0))
#'
#' @keywords internal
#' @noRd
get_result_index <- function(idx, candidate_precip) {
  if (!length(candidate_precip)) {
    return(NA_integer_)
  }

  if (!.is_int_scalar(idx) || idx < 1L || idx > length(candidate_precip)) {
    sample.int(length(candidate_precip), 1L)
  } else {
    as.integer(idx)
  }
}
