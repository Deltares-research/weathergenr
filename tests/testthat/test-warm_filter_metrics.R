# Functions tested (relative paths):
# - R/warm_filter_metrics.R: compute_spectral_metrics(), .compute_gws_batch(),
#   .spectral_match(), compute_tailmass_metrics()

testthat::test_that("compute_tailmass_metrics returns finite vectors", {
  obs_use <- c(1, 2, 3, 4)
  sim_series_stats <- cbind(c(1, 2, 2, 3), c(2, 3, 4, 5))

  out <- compute_tailmass_metrics(
    obs_use = obs_use,
    sim_series_stats = sim_series_stats,
    tail_low_p = 0.2,
    tail_high_p = 0.8,
    tail_eps = 1e-5
  )

  testthat::expect_true(is.finite(out$thr_low))
  testthat::expect_true(is.finite(out$thr_high))
  testthat::expect_equal(length(out$M_sim_low), ncol(sim_series_stats))
  testthat::expect_equal(length(out$logdiff_high), ncol(sim_series_stats))
})

testthat::test_that("compute_spectral_metrics returns cached spectra", {
  series <- sin(seq(0, 4 * pi, length.out = 32))
  sim_series_stats <- cbind(series, series * 0.9, series * 1.1)

  out <- compute_spectral_metrics(
    obs_use = series,
    sim_series_stats = sim_series_stats,
    wavelet_pars = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    ),
    cache_gws = TRUE
  )

  testthat::expect_true(all(c("period", "gws_cache", "metrics") %in% names(out)))
  testthat::expect_equal(nrow(out$gws_cache), length(out$period))
  testthat::expect_equal(ncol(out$gws_cache), ncol(sim_series_stats))
  testthat::expect_equal(length(out$metrics$spectral_cor), ncol(sim_series_stats))
  testthat::expect_true(is.matrix(out$gws_cache))
})

testthat::test_that("compute_spectral_metrics separates the display and inference signif curves", {
  # The bug: filter_warm_pool() handed the COI-masked inference curve to the
  # plot, so warm_annual_wavelet.png drew the red threshold only over the few
  # short periods the cone of influence can test and left the rest of the axis
  # bare. The display curve must be finite everywhere; the inference curve must
  # keep its NAs, because identify_significant_peaks() reads that NA as "not
  # testable" rather than "not significant".
  series <- sin(seq(0, 4 * pi, length.out = 32))
  sim_series_stats <- cbind(series, series * 0.9, series * 1.1)

  out <- compute_spectral_metrics(
    obs_use = series,
    sim_series_stats = sim_series_stats,
    wavelet_pars = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    )
  )

  testthat::expect_equal(length(out$gws_signif_display), length(out$period))
  testthat::expect_true(all(is.finite(out$gws_signif_display)))

  # Only meaningful if the two actually differ here -- otherwise the assertion
  # above would pass on a record long enough that nothing was masked.
  testthat::expect_true(anyNA(out$gws_signif))
  testthat::expect_false(identical(out$gws_signif, out$gws_signif_display))
})

testthat::test_that("compute_spectral_metrics keeps duplicate realizations identical", {
  series <- sin(seq(0, 6 * pi, length.out = 48))
  sim_series_stats <- cbind(series * 0.95, series * 0.95, series * 1.05)

  out <- compute_spectral_metrics(
    obs_use = series,
    sim_series_stats = sim_series_stats,
    wavelet_pars = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    ),
    cache_gws = TRUE
  )

  testthat::expect_equal(out$metrics$spectral_cor[1], out$metrics$spectral_cor[2])
  testthat::expect_equal(out$metrics$peak_match_frac[1], out$metrics$peak_match_frac[2])
  testthat::expect_equal(
    out$metrics$peak_mag_mean_abs_log_ratio[1],
    out$metrics$peak_mag_mean_abs_log_ratio[2]
  )
  testthat::expect_equal(out$gws_cache[, 1], out$gws_cache[, 2])
})

testthat::test_that("series are scored on spectral shape and matched peaks", {
  set.seed(99)
  period <- 2 * 2^(0:11 / 4)
  obs <- stats::rexp(12)
  # The last column is flat, so it has no spectral shape to compare
  sim <- cbind(obs, obs * 1.2, matrix(stats::rexp(12 * 30), 12), 0)
  peaks <- data.frame(period = period[c(3, 9)], power = obs[c(3, 9)])
  colnames(sim) <- NULL
  out <- suppressWarnings(.spectral_match(obs, sim, period, peaks, eps = 1e-10))

  one <- function(x) {
    ratio <- vapply(1:2, function(i) {
      near <- abs(log2(period) - log2(peaks$period[i])) <= 0.5
      abs(log((max(x[near]) + 1e-10) / (peaks$power[i] + 1e-10)))
    }, numeric(1))
    hit <- ratio <= log(1.5)
    c(mean(hit), if (any(hit)) mean(ratio[hit]) else NA)
  }
  ref <- apply(pmax(sim, 1e-10), 2, one)
  testthat::expect_equal(out$peak_match_frac, unname(ref[1, ]))
  testthat::expect_equal(out$peak_mag_mean_abs_log_ratio, unname(ref[2, ]))
  testthat::expect_equal(out$spectral_cor[3:32],
                         apply(log(sim[, 3:32]), 2, stats::cor, y = log(obs)))
  testthat::expect_equal(out$spectral_cor[1:2], c(1, 1))
  testthat::expect_true(is.na(out$spectral_cor[33]))

  # Without significant observed peaks there is nothing to match
  none <- suppressWarnings(.spectral_match(obs, sim, period, peaks[0, ], eps = 1e-10))
  testthat::expect_equal(none$peak_match_frac, rep(1, 33))
  testthat::expect_true(all(is.na(none$peak_mag_mean_abs_log_ratio)))
})

testthat::test_that(".compute_gws_batch reproduces analyze_wavelet_spectrum's GWS", {
  # .compute_gws_batch() is a batched reimplementation of the CWT in
  # analyze_wavelet_spectrum(), kept separate for speed over large ensembles.
  # Nothing but this test holds the two together: a change to dj, s0, k0, the
  # zero-padding, the detrend or the variance normalisation in one must be
  # mirrored in the other.
  set.seed(3)
  x <- as.numeric(stats::arima.sim(list(ar = 0.5), 40)) * 20 + 800

  for (dt in c(FALSE, TRUE)) {
    ref <- analyze_wavelet_spectrum(x, signif = 0.90, noise = "red",
                                    min_period = 2, detrend = dt, mode = "complete")
    fork <- weathergenr:::.compute_gws_batch(
      sim_matrix   = matrix(x, ncol = 1),
      detrend = dt,
      period       = NULL
    )

    testthat::expect_equal(nrow(fork), length(ref$gws_unmasked))
    testthat::expect_equal(as.numeric(fork[, 1]), as.numeric(ref$gws_unmasked),
                           tolerance = 1e-10)
  }
})

testthat::test_that(".compute_gws_batch is column-wise independent", {
  # The batching must not let one trace influence another: column j of the
  # result has to equal the single-series result for that trace.
  set.seed(4)
  m <- cbind(
    as.numeric(stats::arima.sim(list(ar = 0.3), 40)) * 10 + 500,
    as.numeric(stats::arima.sim(list(ar = 0.7), 40)) * 30 + 900
  )

  batch <- weathergenr:::.compute_gws_batch(m, detrend = TRUE)

  for (j in 1:2) {
    one <- weathergenr:::.compute_gws_batch(m[, j, drop = FALSE], detrend = TRUE)
    testthat::expect_equal(as.numeric(batch[, j]), as.numeric(one[, 1]),
                           tolerance = 1e-12)
  }

  # On other periods each spectrum is interpolated linearly
  native <- analyze_wavelet_spectrum(m[, 1], signif = 0.9, noise = "red", min_period = 2)$period
  target <- c(2.5, 7, 11.3)
  testthat::expect_equal(
    weathergenr:::.compute_gws_batch(m, detrend = TRUE, period = target)[, 2],
    stats::approx(native, batch[, 2], xout = target)$y
  )
})

testthat::test_that("compute_tailmass_metrics normalises each side by its own length", {
  set.seed(3)
  obs <- stats::rnorm(20, mean = 900, sd = 30)

  # The same trace repeated end-to-end has the same per-observation tail mass,
  # so doubling its length must not double the metric.
  one <- matrix(stats::rnorm(20, mean = 900, sd = 30), ncol = 1)
  two <- matrix(rep(one[, 1], 2), ncol = 1)

  m1 <- compute_tailmass_metrics(obs, one, tail_low_p = 0.2,
                                 tail_high_p = 0.8, tail_eps = 1e-5)
  m2 <- compute_tailmass_metrics(obs, two, tail_low_p = 0.2,
                                 tail_high_p = 0.8, tail_eps = 1e-5)

  testthat::expect_equal(m2$M_sim_low, m1$M_sim_low)
  testthat::expect_equal(m2$M_sim_high, m1$M_sim_high)

  # The observed side is unaffected by the simulated length.
  testthat::expect_equal(m2$M_obs_low, m1$M_obs_low)
})
