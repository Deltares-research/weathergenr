# Scores of the simulated annual series that filter_warm_pool() selects from:
# how well their wavelet spectra and their tails match the observed series.

# ==============================================================================
# Spectral Matching Metrics
# ==============================================================================

#' Find local maxima indices in a numeric vector
#'
#' @description
#' Scans a numeric vector and returns indices of local maxima. A local maximum is
#' defined by comparing each element to its immediate neighbors.
#'
#' Uses vectorized operations for O(n) complexity instead of loop-based O(n^2).
#'
#' @param x Numeric vector. Values to scan for local maxima.
#' @param strict Logical scalar. If TRUE, requires strict inequality on both
#'   sides. If FALSE, allows ties but still requires at least one strict
#'   inequality so flat plateaus do not produce multiple peaks.
#'
#' @return Integer vector of peak indices. Returns an empty integer vector if
#'   fewer than three values are available.
#' @keywords internal
find_local_maxima <- function(x, strict = TRUE) {
  n <- length(x)
  if (n < 3L) return(integer(0))

  # Vectorized comparison: compare middle elements to neighbors
  left  <- x[seq_len(n - 2L)]       # x[1:(n-2)]
  mid   <- x[seq.int(2L, n - 1L)]   # x[2:(n-1)]
  right <- x[seq.int(3L, n)]        # x[3:n]

  if (strict) {
    is_peak <- (mid > left) & (mid > right)
  } else {
    is_peak <- (mid >= left) & (mid >= right) & ((mid > left) | (mid > right))
  }

  which(is_peak) + 1L
}


#' Identify significant peaks in an observed global wavelet spectrum
#'
#' @description
#' Detects local maxima in an observed global wavelet spectrum and keeps only
#' those peaks whose power exceeds the corresponding significance curve value.
#'
#' Peaks are ranked by signal to noise ratio defined as power divided by
#' significance, then by power. Up to \code{n_max} peaks are returned.
#'
#' If the significance curve is missing or is not aligned to \code{gws}, the
#' function returns an empty result, treating the significance information as
#' unavailable.
#'
#' @details
#' Gaps in \code{gws} are interpolated; gaps in \code{gws_signif} are not, and
#' the asymmetry is deliberate. The spectrum is a measured quantity, so
#' interpolating across a gap in it is reasonable. The significance curve is
#' \code{NA} precisely where the cone of influence leaves too few effective
#' degrees of freedom for the test to run, and filling it there would invent a
#' test the record cannot support. A scale whose threshold is \code{NA} yields
#' no significant peak, which is the correct answer rather than a missing one.
#'
#' This matters most on short records. A 20-year annual series can support a
#' test only out to periods of roughly 3.5 years, so pass \code{gws_signif}
#' unfilled -- supplying a filled curve will report peaks at decadal periods
#' from a threshold carried over from 3.5 years.
#'
#' @param gws Numeric vector. Observed global wavelet spectrum values.
#' @param gws_signif Numeric vector or NULL. Significance curve aligned to
#'   \code{gws}. Must have the same length as \code{gws}.
#' @param period Numeric vector. Period values associated with \code{gws}. Must
#'   have the same length as \code{gws}.
#' @param n_max Integer scalar. Maximum number of significant peaks to return.
#'
#' @return Data frame with one row per selected peak and columns:
#'   \code{idx} index in the spectrum,
#'   \code{period} the period at the peak,
#'   \code{power} the peak power,
#'   \code{signif} the significance curve value at the peak,
#'   \code{snr} signal to noise ratio.
#'   Returns a data frame with zero rows if no significant peaks are found.
#' @keywords internal
identify_significant_peaks <- function(gws, gws_signif, period, n_max = 3L) {

  if (length(gws) < 3L || length(period) != length(gws)) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  # The power curve is a measured quantity, so interpolating across a gap in it
  # is reasonable. The threshold is not: it is NA exactly where the cone of
  # influence leaves too few effective degrees of freedom to run the test, and
  # filling it there invents a test that the record cannot support. On a
  # 20-year annual series only periods up to about 3.5 years are testable, so a
  # filled threshold was declaring 5.8-year peaks significant off a value
  # carried over from 3.5 years. Hence: fill the power, never the threshold.
  gws_clean <- fill_nearest(as.numeric(gws))

  # If signif is missing or wrong length: treat as "no significance available"
  if (is.null(gws_signif) || !is.numeric(gws_signif) || length(gws_signif) != length(gws_clean)) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  signif_clean <- as.numeric(gws_signif)

  peak_idx <- find_local_maxima(gws_clean, strict = FALSE)
  if (length(peak_idx) == 0L) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  # Significant peaks only
  keep <- is.finite(gws_clean[peak_idx]) & is.finite(signif_clean[peak_idx]) &
    (gws_clean[peak_idx] > signif_clean[peak_idx])

  peak_idx <- peak_idx[keep]
  if (length(peak_idx) == 0L) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  snr <- gws_clean[peak_idx] / pmax(signif_clean[peak_idx], 1e-12)

  # Rank by SNR then by power
  ord <- order(snr, gws_clean[peak_idx], decreasing = TRUE)
  peak_idx <- peak_idx[ord]
  snr <- snr[ord]

  n_keep <- min(as.integer(n_max), length(peak_idx))
  peak_idx <- peak_idx[seq_len(n_keep)]
  snr <- snr[seq_len(n_keep)]

  data.frame(
    idx = peak_idx,
    period = period[peak_idx],
    power = gws_clean[peak_idx],
    signif = signif_clean[peak_idx],
    snr = snr
  )
}


# Compares simulated global wavelet spectra, one per column, with the observed one.
# Returns for each column the correlation of the log spectra, the share of the
# significant observed peaks it matches, and the mean absolute log ratio of the
# matched peaks (NA without a match). A peak is matched when the highest simulated
# power within `period_tol` (in log2 periods) agrees with the observed power
# within `mag_tol_log`. Without observed peaks every column matches.
.spectral_match <- function(gws_obs, gws_sim, period, obs_peaks,
                            period_tol = 0.5, mag_tol_log = log(1.5), eps = 1e-10) {
  gws_sim <- pmax(gws_sim, eps)
  log_obs <- log(pmax(gws_obs, eps))
  log_sim <- log(gws_sim)
  spectral_cor <- if (length(log_obs) < 3L) {
    rep(NA_real_, ncol(gws_sim))
  } else {
    as.vector(stats::cor(log_sim, log_obs))
  }

  n_peaks <- if (is.null(obs_peaks)) 0L else nrow(obs_peaks)
  n_matched <- sum_ratio <- numeric(ncol(gws_sim))
  for (i in seq_len(n_peaks)) {
    near <- which(abs(log2(period) - log2(obs_peaks$period[i])) <= period_tol)
    if (length(near) == 0L || !is.finite(obs_peaks$power[i])) next
    power <- gws_sim[near[1L], ]
    for (k in near[-1L]) power <- pmax(power, gws_sim[k, ])
    log_ratio <- abs(log((power + eps) / (obs_peaks$power[i] + eps)))
    matched <- which(log_ratio <= mag_tol_log)
    n_matched[matched] <- n_matched[matched] + 1
    sum_ratio[matched] <- sum_ratio[matched] + log_ratio[matched]
  }

  list(
    spectral_cor = spectral_cor,
    peak_match_frac = if (n_peaks == 0L) rep(1, ncol(gws_sim)) else n_matched / n_peaks,
    peak_mag_mean_abs_log_ratio = ifelse(n_matched > 0, sum_ratio / n_matched, NA_real_)
  )
}



# Global wavelet spectra of many series, one per column of `sim_matrix`, equal to
# the unmasked spectrum of analyze_wavelet_spectrum(). `period` is the grid to
# return them on; NULL keeps the native grid of the series.
#
# The wavelet transform at one scale is linear in the series, so the power
# averaged over time is |R x|^2 for a small matrix R that depends only on the
# scale and the length of the series. R is computed once per scale and applied to
# all series at the same time.
#
# tests/testthat/test-warm_filtering.R holds the two functions together. Any
# change to dj, s0, k0, the padding, the detrending or the normalization in
# analyze_wavelet_spectrum() has to be repeated here.
.compute_gws_batch <- function(sim_matrix, detrend = FALSE, period = NULL) {

  n1 <- nrow(sim_matrix)

  # The scales and frequencies of analyze_wavelet_spectrum()
  s0 <- 2
  dj <- 0.25
  scale <- s0 * 2^((0:floor((1 / dj) * log2(n1 / s0))) * dj)
  n_pad <- 2^(floor(log2(n1) + 0.4999) + 1)
  k <- c(0:floor(n_pad / 2), -rev(seq_len(floor((n_pad - 1) / 2)))) * 2 * pi / n_pad

  # Remove the linear trend if requested, and the mean
  if (isTRUE(detrend)) {
    tt <- seq_len(n1) - (n1 + 1) / 2
    slopes <- as.vector(crossprod(tt, sim_matrix)) / sum(tt^2)
    sim_matrix <- sim_matrix - tcrossprod(tt, slopes)
  }
  sim_matrix <- sim_matrix - rep(colMeans(sim_matrix), each = n1)

  # The transform of a unit impulse in each year gives the matrix of a scale
  impulses <- stats::mvfft(diag(1, n_pad, n1))
  gws <- matrix(NA_real_, length(scale), ncol(sim_matrix))
  for (a in seq_along(scale)) {
    daughter <- morlet_wavelet(k, scale[a], k0 = 6)
    wave <- stats::mvfft(impulses * daughter, inverse = TRUE)[seq_len(n1), , drop = FALSE] / n_pad
    # Directions with a negligible share of the power (below 1e-20) are left out
    dec <- svd(rbind(Re(wave), Im(wave)), nu = 0)
    keep <- dec$d > 1e-10 * dec$d[1L]
    reduced <- t(dec$v[, keep, drop = FALSE]) * dec$d[keep]
    gws[a, ] <- colSums((reduced %*% sim_matrix)^2) / n1
  }

  # Interpolate onto the target periods if they differ, for example because the
  # observed and simulated series differ in length. The caller keeps the target
  # periods inside the shorter series' cone of influence, so rule = 2 never
  # extrapolates there.
  native <- unname(morlet_parameters(k0 = 6)["fourier_factor"]) * scale
  if (is.null(period) || isTRUE(all.equal(native, as.numeric(period)))) return(gws)
  weights <- vapply(seq_along(native), function(a) {
    stats::approx(native, as.numeric(seq_along(native) == a), xout = period, rule = 2)$y
  }, numeric(length(period)))
  matrix(weights, length(period)) %*% gws
}


#' Compute spectral metrics for an ensemble of realizations
#'
#' @description
#' Computes wavelet based spectral similarity metrics between an observed annual
#' series and each realization in a simulated ensemble.
#'
#' The observed series is analyzed once to obtain a period grid, an observed
#' global wavelet spectrum, a significance curve, and a set of significant peaks.
#' The grid is limited to periods inside the cone of influence of the shorter of
#' the observed and simulated series. Each simulated realization is then
#' analyzed on that grid and is scored using:
#' 1) correlation between log transformed spectra, and
#' 2) significant peak match fraction and magnitude agreement.
#'
#' @param obs_use Numeric vector. Observed annual series.
#' @param sim_series_stats Numeric matrix. Simulated ensemble, rows are years and
#'   columns are realizations. Its length may differ from \code{obs_use}.
#' @param wavelet_pars Named list. Parameters passed to
#'   \code{analyze_wavelet_spectrum()}. Expected entries include \code{signif_level},
#'   \code{noise_type}, \code{period_lower_limit}, and \code{detrend}.
#' @param modwt_n_levels Integer or NULL. Number of MODWT levels used in WARM.
#'   Used only for diagnostics. If NULL, a value is estimated from series length.
#' @param n_sig_peaks_max Integer scalar. Maximum number of significant observed
#'   peaks to enforce when computing peak matching metrics.
#' @param peak_period_tol Numeric scalar. Period matching tolerance in log2
#'   period space.
#' @param peak_mag_tol_log Numeric scalar. Magnitude matching tolerance as an
#'   absolute log ratio.
#' @param eps Numeric scalar. Positive constant used for numerical stability in
#'   log transforms and ratios.
#' @param parallel,n_cores Not used. All series are analyzed at once on one core,
#'   which is faster than starting worker processes.
#' @param cache_gws Logical scalar. If TRUE, store simulated global wavelet
#'   spectra in \code{gws_cache}. When FALSE, \code{gws_cache} is returned as
#'   NULL and simulated spectra are not retained.
#'
#' @return Named list with:
#' \describe{
#'   \item{active}{Logical scalar. TRUE when wavelet metrics were computed.}
#'   \item{period}{Numeric vector. Period grid used for all spectra.}
#'   \item{gws_obs}{Numeric vector. Observed global wavelet spectrum on \code{period}.}
#'   \item{gws_signif}{Numeric vector or NULL. COI-masked significance curve on
#'   \code{period}, used for inference. NA at scales the cone of influence cannot
#'   test.}
#'   \item{gws_signif_display}{Numeric vector or NULL. Unmasked significance curve
#'   on \code{period}, finite at every scale. For plotting only -- never for
#'   inference; see \code{\link{plot_filter_diagnostics}}.}
#'   \item{gws_cache}{Numeric matrix or NULL. Simulated spectra on \code{period}
#'   for each realization when \code{cache_gws = TRUE}; otherwise NULL.}
#'   \item{metrics}{List with numeric vectors \code{spectral_cor},
#'   \code{peak_match_frac}, and \code{peak_mag_mean_abs_log_ratio}.}
#'   \item{diagnostics}{List. Summary information including significant peaks
#'   and observed spectrum summary statistics.}
#' }
#'
#' @keywords internal
#' @export
compute_spectral_metrics <- function(obs_use, sim_series_stats, wavelet_pars,
                                     modwt_n_levels = NULL,
                                     n_sig_peaks_max = 2L,
                                     peak_period_tol = 0.50,
                                     peak_mag_tol_log = log(1.5),
                                     eps = 1e-10,
                                     parallel = FALSE,
                                     n_cores = NULL,
                                     cache_gws = FALSE) {

  # WARM decomposes the observed record, so its length sets the levels.
  n_use <- length(obs_use)
  if (is.null(modwt_n_levels) || !is.finite(modwt_n_levels) || modwt_n_levels < 1) {
    modwt_n_levels <- max(2L, floor(log2(n_use)) - 1L)
  }
  modwt_n_levels <- as.integer(modwt_n_levels)

  # -------------------------------------------------------------------------
  # Observed wavelet analysis (sequential; only once)
  # -------------------------------------------------------------------------
  wv_obs <- analyze_wavelet_spectrum(
    obs_use,
    signif = wavelet_pars$signif_level,
    noise  = wavelet_pars$noise_type,
    min_period = wavelet_pars$period_lower_limit,
    detrend = isTRUE(wavelet_pars$detrend),
    mode = "fast"
  )

  if (is.null(wv_obs$period) || !is.numeric(wv_obs$period)) {
    stop("analyze_wavelet_spectrum(obs) must return numeric $period.", call. = FALSE)
  }

  period <- as.numeric(wv_obs$period)

  # Observed GWS (use unmasked when available)
  gws_obs <- if (!is.null(wv_obs$gws_unmasked) && is.numeric(wv_obs$gws_unmasked)) {
    as.numeric(wv_obs$gws_unmasked)
  } else {
    as.numeric(wv_obs$gws)
  }
  gws_obs <- gws_regrid(wv_obs, period, use_unmasked = TRUE)
  gws_obs <- fill_nearest(gws_obs)

  # Significance threshold aligned to 'period'.
  #
  # This is the COI-masked inference curve, not gws_signif_unmasked. The two are
  # not interchangeable: the unmasked curve floors the effective sample size at
  # 1 so a plot has no gaps, which makes it systematically permissive at exactly
  # the long periods this filter cares about. The masked curve is NA where the
  # cone of influence leaves too few degrees of freedom to test at all, and that
  # NA is the answer -- it must survive to identify_significant_peaks().
  #
  # Hence rule = 1 rather than gws_regrid()'s rule = 2: flat extrapolation would
  # carry the last testable threshold out over every untestable scale, which is
  # the same fabrication as filling it.
  gws_signif <- wv_obs$gws_signif

  if (!is.null(gws_signif) && is.numeric(gws_signif)) {
    obs_period <- as.numeric(wv_obs$period)
    keep <- is.finite(obs_period) & is.finite(gws_signif)

    gws_signif <- if (sum(keep) >= 2L) {
      stats::approx(x = obs_period[keep], y = as.numeric(gws_signif)[keep],
                    xout = period, rule = 1)$y
    } else {
      rep(NA_real_, length(period))
    }
  } else {
    gws_signif <- NULL
  }

  # Display-only companion to the curve above. Plots need a threshold that is
  # finite at every scale, or the line breaks off wherever the COI stops
  # supporting a test -- which is what made warm_annual_wavelet.png draw a red
  # stub over the first few periods while obs_power_spectra.png, which already
  # used the unmasked curve, drew it across the whole axis. Kept as a separate
  # element rather than filled into gws_signif: this one must never reach
  # identify_significant_peaks() or n_testable_scales.
  gws_signif_display <- wv_obs$gws_signif_unmasked

  if (is.null(gws_signif_display) || !is.numeric(gws_signif_display) ||
      length(gws_signif_display) != length(period)) {
    gws_signif_display <- gws_signif
  } else {
    gws_signif_display <- as.numeric(gws_signif_display)
  }

  # Common period range. The observed record and the candidates may differ in
  # length, and a spectrum is only comparable where both series resolve the
  # period: inside the cone of influence of the shorter one, whose widest point
  # is at mid-series. Beyond it the shorter series' spectrum is edge effects, or
  # (for the candidates) an extrapolation of their native period grid.
  n_short <- min(length(obs_use), nrow(sim_series_stats))
  period_max <- unname(morlet_parameters(k0 = 6)["coi"]) * floor((n_short - 1L) / 2L)
  all_peaks <- identify_significant_peaks(
    gws = gws_obs, gws_signif = gws_signif, period = period,
    n_max = length(period)
  )
  n_sig_peaks_beyond <- sum(all_peaks$period > period_max)
  common <- period <= period_max
  if (sum(common) < 2L) {
    stop("The shorter series is too short for spectral matching: no two ",
         "periods fall inside its cone of influence.", call. = FALSE)
  }
  period <- period[common]
  gws_obs <- gws_obs[common]
  if (!is.null(gws_signif)) gws_signif <- gws_signif[common]
  if (!is.null(gws_signif_display)) gws_signif_display <- gws_signif_display[common]

  # Significant observed peaks only. Peak power comes from the unmasked curve so
  # it is comparable with the simulated spectra, which are unmasked by
  # construction; only the threshold above is an inference quantity.
  obs_peaks_sig <- identify_significant_peaks(
    gws = gws_obs,
    gws_signif = gws_signif,
    period = period,
    n_max = n_sig_peaks_max
  )

  # How many scales the record can actually support a test at. Reported rather
  # than logged here: this function takes no `verbose`, and filter_warm_pool()
  # does. .spectral_match() returns peak_match_frac = 1 for an empty
  # peak set, so every candidate passes and the filter shows a 100 percent pass
  # rate -- which reads as a criterion being met rather than one that never ran,
  # and is worth saying out loud where the caller controls the output.
  n_testable_scales <- sum(is.finite(gws_signif))

  gws_sim <- .compute_gws_batch(sim_series_stats, detrend = isTRUE(wavelet_pars$detrend),
                                period = period)
  metrics <- .spectral_match(
    gws_obs = gws_obs, gws_sim = gws_sim, period = period, obs_peaks = obs_peaks_sig,
    period_tol = peak_period_tol, mag_tol_log = peak_mag_tol_log, eps = eps
  )

  spectral_diag <- list(
    modwt_n_levels = modwt_n_levels,
    n_periods = length(period),
    period_max = period_max,
    obs_peaks_sig = obs_peaks_sig,
    n_sig_peaks_found = nrow(obs_peaks_sig),
    n_sig_peaks_beyond = n_sig_peaks_beyond,
    n_testable_scales = n_testable_scales,
    gws_obs_summary = c(
      min = min(gws_obs, na.rm = TRUE),
      median = stats::median(gws_obs, na.rm = TRUE),
      max = max(gws_obs, na.rm = TRUE)
    )
  )

  list(
    active = TRUE,
    period = period,
    gws_obs = gws_obs,
    gws_signif = gws_signif,
    gws_signif_display = gws_signif_display,
    gws_cache = if (isTRUE(cache_gws)) gws_sim,
    metrics = metrics,
    diagnostics = spectral_diag
  )
}



# ==============================================================================
# Tail-mass Metrics
# ==============================================================================

#' Compute tail mass metrics for filtering
#'
#' @description
#' Computes tail mass metrics for an observed series and a simulated ensemble.
#' Tail mass metrics quantify how much probability mass lies beyond observed
#' quantile thresholds, expressed as normalized deficit or excess mass.
#'
#' The method uses robust scale estimation for normalization. The scale is chosen
#' as IQR when available, otherwise MAD, otherwise standard deviation, otherwise 1.
#' Tail masses are normalized by series length and scale to make values more
#' comparable across datasets.
#'
#' The returned log difference vectors are used by \code{filter_warm_pool()} to
#' decide whether a realization passes tail filters.
#'
#' @param obs_use Numeric vector. Observed annual values after any window
#'   alignment performed by the caller.
#' @param sim_series_stats Numeric matrix. Simulated values aligned to
#'   \code{obs_use}. Rows are years and columns are realizations.
#' @param tail_low_p Numeric scalar. Lower tail quantile probability used to
#'   compute the low threshold on the observed series.
#' @param tail_high_p Numeric scalar. Upper tail quantile probability used to
#'   compute the high threshold on the observed series.
#' @param tail_eps Numeric scalar. Positive constant added inside log transforms
#'   to avoid log of zero.
#'
#' @return Named list with tail thresholds, scale, observed and simulated tail
#'   mass metrics, and log difference vectors:
#' \describe{
#'   \item{thr_low}{Lower threshold from the observed series.}
#'   \item{thr_high}{Upper threshold from the observed series.}
#'   \item{scale_obs}{Robust scale used for normalization.}
#'   \item{M_obs_low}{Observed low tail deficit mass.}
#'   \item{M_obs_high}{Observed high tail excess mass.}
#'   \item{M_sim_low}{Vector of simulated low tail deficit masses.}
#'   \item{M_sim_high}{Vector of simulated high tail excess masses.}
#'   \item{logdiff_low}{Vector of absolute log differences for low tail mass.}
#'   \item{logdiff_high}{Vector of absolute log differences for high tail mass.}
#' }
#'
#' @keywords internal
#' @export
compute_tailmass_metrics <- function(obs_use, sim_series_stats,
                                     tail_low_p, tail_high_p, tail_eps) {

  n_use <- length(obs_use)
  n_realizations <- ncol(sim_series_stats)

  # Robust scale with fallback hierarchy: IQR -> MAD -> SD -> 1
  scale_obs <- stats::IQR(obs_use, na.rm = TRUE, type = 7)
  if (!is.finite(scale_obs) || scale_obs <= 0) {
    scale_obs <- stats::mad(obs_use, constant = 1, na.rm = TRUE)
  }
  if (!is.finite(scale_obs) || scale_obs <= 0) {
    scale_obs <- stats::sd(obs_use, na.rm = TRUE)
  }
  if (!is.finite(scale_obs) || scale_obs <= 0) scale_obs <- 1.0

  thr_low <- stats::quantile(obs_use, probs = tail_low_p, names = FALSE, type = 7, na.rm = TRUE)
  thr_high <- stats::quantile(obs_use, probs = tail_high_p, names = FALSE, type = 7, na.rm = TRUE)

  if (!is.finite(thr_low) || !is.finite(thr_high) || !is.finite(scale_obs)) {
    return(list(
      thr_low = NA_real_, thr_high = NA_real_, scale_obs = NA_real_,
      M_obs_low = NA_real_, M_obs_high = NA_real_,
      M_sim_low = rep(NA_real_, n_realizations),
      M_sim_high = rep(NA_real_, n_realizations),
      logdiff_low = rep(Inf, n_realizations),
      logdiff_high = rep(Inf, n_realizations)
    ))
  }

  # Tail mass is a per-observation quantity, so each side is normalised by its
  # own length. Dividing the simulated column sums by the observed length works
  # only while the caller has truncated both to a common length -- which it
  # does today, making this numerically identical -- but it silently encoded
  # that requirement into the metric. Normalising per side makes the function
  # correct for unequal lengths rather than merely unused with them.
  n_sim_rows <- nrow(sim_series_stats)
  denom_obs <- max(n_use * scale_obs, 1e-12)
  denom_sim <- max(n_sim_rows * scale_obs, 1e-12)

  # Lower-tail deficit mass
  X_low <- thr_low - sim_series_stats
  S_sim_low <- colSums(pmax(X_low, 0), na.rm = TRUE)
  S_obs_low <- sum(pmax(thr_low - obs_use, 0), na.rm = TRUE)

  # Upper-tail excess mass
  X_high <- sim_series_stats - thr_high
  S_sim_high <- colSums(pmax(X_high, 0), na.rm = TRUE)
  S_obs_high <- sum(pmax(obs_use - thr_high, 0), na.rm = TRUE)

  M_obs_low <- S_obs_low / denom_obs
  M_obs_high <- S_obs_high / denom_obs
  M_sim_low <- S_sim_low / denom_sim
  M_sim_high <- S_sim_high / denom_sim

  logdiff_low <- abs(log(M_sim_low + tail_eps) - log(M_obs_low + tail_eps))
  logdiff_high <- abs(log(M_sim_high + tail_eps) - log(M_obs_high + tail_eps))

  list(
    thr_low = thr_low,
    thr_high = thr_high,
    scale_obs = scale_obs,
    M_obs_low = M_obs_low,
    M_obs_high = M_obs_high,
    M_sim_low = M_sim_low,
    M_sim_high = M_sim_high,
    logdiff_low = logdiff_low,
    logdiff_high = logdiff_high
  )
}
