# Functions tested (relative paths):
# - R/warm_filtering.R: filter_warm_pool(), filter_warm_bounds_defaults(),
#   compute_tailmass_metrics(), compute_spectral_metrics(), relax_bounds_one_filter(),
#   .log_filter_summary()
# - R/warm_filtering_plots.R: plot_filter_diagnostics()

testthat::test_that("filter_warm_bounds_defaults returns expected keys", {
  b <- filter_warm_bounds_defaults()
  testthat::expect_true(all(c("mean", "sd", "tail_low_p", "tail_high_p",
                              "tail_tol_log", "tail_eps", "relax_max_iter") %in% names(b)))
  testthat::expect_true(is.numeric(b$mean))
  testthat::expect_true(is.numeric(b$sd))
  testthat::expect_true(is.numeric(b$tail_low_p))
  testthat::expect_true(is.numeric(b$tail_high_p))
})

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

testthat::test_that("plotted signif curve spans every period the spectra do", {
  # Binds the caller wiring: whatever filter_warm_pool() hands the plot must
  # render an unbroken threshold line across the full period grid.
  period <- c(2, 3, 5, 8, 12, 20)
  signif_masked <- c(0.5, 0.6, NA, NA, NA, NA)
  signif_display <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1.0)

  obs_series <- as.numeric(1:32)
  sim_series <- vapply(1:3, function(j) obs_series + j, numeric(32))
  tm <- compute_tailmass_metrics(obs_series, sim_series, 0.2, 0.8, 1e-5)

  signif_rows <- function(power_signif) {
    p <- plot_filter_diagnostics(
      obs_series = obs_series, sim_series = sim_series, pool = c(1, 2),
      rel_diff_mean = rep(0.05, 3), rel_diff_sd = rep(0.02, 3),
      tail_metrics = tm,
      power_period = period, power_obs = seq_along(period),
      power_signif = power_signif,
      wavelet_pars = list(signif_level = 0.8, noise_type = "white",
                          period_lower_limit = 2, detrend = FALSE),
      wavelet_q = c(0.5, 0.9)
    )
    # Layer 2 is the red dashed significance line.
    drawn <- ggplot2::ggplot_build(p$wavelet_gws)$data[[2]]
    drawn$x <- 2^drawn$x
    drawn
  }

  drawn <- signif_rows(signif_display)
  testthat::expect_equal(nrow(drawn), length(period))
  testthat::expect_true(all(is.finite(drawn$y)))
  testthat::expect_equal(range(drawn$x), range(period))

  # The masked curve is what produced the truncated line; keep the contrast
  # visible so this test fails if the wiring is reverted. ggplot_build() keeps
  # the NA rows, so the truncation shows up as a missing y, not a missing row.
  masked <- suppressWarnings(signif_rows(signif_masked))
  testthat::expect_lt(max(masked$x[is.finite(masked$y)]), max(period))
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

testthat::test_that("relax_bounds_one_filter updates bounds as expected", {
  b_list <- filter_warm_bounds_defaults()
  b <- list2env(b_list, parent = environment())

  wavelet_active_env <- new.env(parent = emptyenv())
  assign("wavelet_active", TRUE, envir = wavelet_active_env)

  recompute_called <- FALSE
  recompute_fn <- function() recompute_called <<- TRUE

  res_mean <- relax_bounds_one_filter("mean", b, wavelet_active_env, recompute_fn)
  testthat::expect_true(res_mean$changed)

  b$tail_tol_log <- b$relax_tail_tol_log_max
  b$tail_low_p <- min(b$tail_low_p, b$relax_tail_p_low_max - 0.05)
  res_tail <- relax_bounds_one_filter("tail_low", b, wavelet_active_env, recompute_fn)
  testthat::expect_true(res_tail$changed)
  testthat::expect_true(recompute_called)

  res_wavelet <- relax_bounds_one_filter("wavelet", b, wavelet_active_env, recompute_fn)
  testthat::expect_true(res_wavelet$changed)
})

testthat::test_that("the filter logs a short summary of the outcome", {
  set.seed(3)
  obs <- 10 + 2 * sin(2 * pi * (1:45) / 7) + rnorm(45, sd = 0.6)
  log_of <- function(sim, n) testthat::capture_messages(
    filter_warm_pool(obs_series = obs, sim_series = sim, n_select = n, seed = 1, verbose = TRUE))

  # Candidates like the record: nothing to relax
  easy <- log_of(obs + matrix(rnorm(45 * 20, sd = 0.05), 45), 2)
  testthat::expect_match(easy[1], "Pass rates: mean 100%, SD [0-9.]+%, low tail .*wavelet [0-9.]+%")
  testthat::expect_match(easy[2], "[0-9]+ of 20 series pass; 2 selected\n")
  testthat::expect_length(easy, 2)

  # Too few candidates near the observed standard deviation
  hard <- log_of(matrix(10 + rnorm(45 * 100, sd = 3 * sd(obs)), 45), 60)
  testthat::expect_match(hard[1], "Criteria relaxed in [0-9]+ steps: SD 0.03 to 0.25")
  testthat::expect_match(hard[3], "[0-9]+ of 100 series pass; 60 selected by the closest mean, because too few pass")
  testthat::expect_length(hard, 3)
})

testthat::test_that("filter_warm_pool returns expected structure", {
  set.seed(1)
  obs_series <- sin(seq(0, 2 * pi, length.out = 32))
  sim_series <- sapply(1:4, function(i) obs_series + rnorm(32, sd = 0.1))

  out <- filter_warm_pool(
    obs_series = obs_series,
    sim_series = sim_series,
    n_select = 2,
    seed = 10,
    wavelet_args = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    ),
    make_plots = FALSE,
    verbose = FALSE
  )

  testthat::expect_true(all(c("pool", "selected", "summary", "diagnostics", "plots") %in% names(out)))
  testthat::expect_equal(ncol(out$selected), 2)
  testthat::expect_equal(nrow(out$summary), 5)
  testthat::expect_equal(length(out$diagnostics$selected_idx), 2)
  testthat::expect_false("gws_cache" %in% names(out$diagnostics))
})

testthat::test_that("filter_warm_pool caches gws only when requested", {
  set.seed(2)
  obs_series <- sin(seq(0, 2 * pi, length.out = 32))
  sim_series <- sapply(1:3, function(i) obs_series + rnorm(32, sd = 0.05))

  out <- filter_warm_pool(
    obs_series = obs_series,
    sim_series = sim_series,
    n_select = 2,
    seed = 11,
    wavelet_args = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    ),
    cache_gws = TRUE,
    make_plots = FALSE,
    verbose = FALSE
  )

  testthat::expect_true("gws_cache" %in% names(out$diagnostics))
  testthat::expect_true(is.matrix(out$diagnostics$gws_cache))
  testthat::expect_equal(ncol(out$diagnostics$gws_cache), ncol(sim_series))
})

testthat::test_that("plot_filter_diagnostics returns ggplot list", {
  obs_series <- 1:32
  sim_series <- cbind(1:32, 2:33, 3:34)
  pool <- c(1, 2)

  tail_metrics <- compute_tailmass_metrics(obs_series, sim_series, 0.2, 0.8, 1e-5)
  rel_diff_mean <- c(0, 0.1, -0.1)
  rel_diff_sd <- c(0.05, -0.02, 0.01)

  power_period <- c(1, 2, 3)
  power_obs <- c(1, 2, 3)
  power_signif <- c(0.5, 0.6, 0.7)

  plots <- plot_filter_diagnostics(
    obs_series = obs_series,
    sim_series = sim_series,
    pool = pool,
    rel_diff_mean = rel_diff_mean,
    rel_diff_sd = rel_diff_sd,
    tail_metrics = tail_metrics,
    power_period = power_period,
    power_obs = power_obs,
    power_signif = power_signif,
    wavelet_pars = list(
      signif_level = 0.8,
      noise_type = "white",
      period_lower_limit = 2,
      detrend = FALSE
    ),
    wavelet_q = c(0.5, 0.9)
  )

  testthat::expect_true(all(c("timeseries", "stats", "wavelet_gws") %in% names(plots)))
  testthat::expect_true(inherits(plots$timeseries, "ggplot"))
  testthat::expect_true(inherits(plots$stats, "ggplot"))
  testthat::expect_true(inherits(plots$wavelet_gws, "ggplot"))

  rendered <- function(p) vapply(ggplot2::ggplot_build(p)$data, nrow, integer(1))

  # One line per pooled realization, then the observed record.
  testthat::expect_equal(rendered(plots$timeseries),
                         length(obs_series) * c(length(pool), 1L))

  # Eight statistics: group separators, the zero line, the ranges, the points.
  testthat::expect_equal(rendered(plots$stats), c(2L, 1L, 8L, 8L * length(pool)))

  # Band, significance, simulated mean, observed.
  testthat::expect_equal(rendered(plots$wavelet_gws), rep(length(power_period), 4))
})

testthat::test_that("the multi-year means compare the driest and wettest runs of years", {
  x <- c(5, 1, 2, 3, 9, 8, 7)
  testthat::expect_equal(.consecutive_year_extremes(x),
                         c(min3 = 2, max3 = 8, min5 = 4, max5 = 5.8))
  # A series shorter than the run has no value, and its row is left out.
  testthat::expect_equal(.consecutive_year_extremes(1:4),
                         c(min3 = 2, max3 = 3, min5 = NA, max5 = NA))
  stats <- data.frame(mean = 1:2, sd = 1:2, tail_low = 1:2, tail_high = 1:2,
                      min3 = 1:2, max3 = 1:2, min5 = NA_real_, max5 = NA_real_)
  spec <- .warm_stats_figure(stats)
  testthat::expect_equal(max(spec$panels[[1]]$data$row), 6)
})

testthat::test_that("many realizations keep distinct, fainter lines", {
  testthat::expect_length(unique(.TRACE_COLORS), 12)
  alpha <- function(n) {
    sim <- matrix(seq_len(20 * n), 20, n, dimnames = list(NULL, paste0("rlz_", seq_len(n))))
    p <- .warm_timeseries_figure(1:20, sim)$panels[[1]]
    testthat::expect_no_error(ggplot2::ggplot_build(p))
    p$layers[[1]]$aes_params$alpha
  }
  testthat::expect_equal(alpha(5), 0.25)
  testthat::expect_lt(alpha(100), 0.15)
})

testthat::test_that("plot_filter_diagnostics tracks the pool it is given", {
  # The row-count identities above only bind if they move with their inputs;
  # a panel that ignored `pool` would satisfy a single fixed number.
  obs_series <- as.numeric(1:32)
  sim_series <- vapply(1:5, function(j) obs_series + j, numeric(32))

  build <- function(pool) {
    tm <- compute_tailmass_metrics(obs_series, sim_series, 0.2, 0.8, 1e-5)
    p <- plot_filter_diagnostics(
      obs_series = obs_series, sim_series = sim_series, pool = pool,
      rel_diff_mean = rep(0.05, 5), rel_diff_sd = rep(0.02, 5),
      tail_metrics = tm,
      power_period = c(1, 2, 3), power_obs = c(1, 2, 3),
      power_signif = c(0.5, 0.6, 0.7),
      wavelet_pars = list(signif_level = 0.8, noise_type = "white",
                          period_lower_limit = 2, detrend = FALSE),
      wavelet_q = c(0.5, 0.9)
    )
    sum(vapply(ggplot2::ggplot_build(p$timeseries)$data, nrow, integer(1)))
  }

  testthat::expect_equal(build(c(1, 2)), 32L * 3L)
  testthat::expect_equal(build(c(1, 2, 3)), 32L * 4L)
  testthat::expect_equal(build(1:5), 32L * 6L)
})


################################################################################
# Fork equivalence: .compute_gws_batch() vs analyze_wavelet_spectrum()
################################################################################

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


################################################################################
# One observed record: no truncation of either series
################################################################################

testthat::test_that("the moment criteria compare with the whole observed record", {
  # A record whose last half is calm: the old tail window had half the full
  # record's spread, so candidates simulated from the full record failed it.
  set.seed(1)
  obs <- c(stats::rnorm(40, 900, 60), stats::rnorm(40, 900, 20))
  obs <- (obs - mean(obs)) / stats::sd(obs) * 45 + 900
  sim <- replicate(400, {
    x <- stats::rnorm(40)
    (x - mean(x)) / stats::sd(x) * 45 + 900
  })

  res <- filter_warm_pool(obs_series = obs, sim_series = sim, n_select = 3L,
                          seed = 1L, make_plots = FALSE, verbose = FALSE)

  testthat::expect_equal(res$diagnostics$n_obs, 80L)
  testthat::expect_equal(res$diagnostics$n_sim, 40L)
  # Every candidate matches the full record's mean and standard deviation.
  testthat::expect_equal(res$summary$n_passed[res$summary$filter == "sd"], 400L)
  testthat::expect_equal(res$summary$n_passed[res$summary$filter == "mean"], 400L)
})

testthat::test_that("spectra are compared inside the shorter series' cone of influence", {
  set.seed(2)
  coi <- unname(morlet_parameters()["coi"])
  for (lengths in list(c(obs = 72L, sim = 40L), c(obs = 20L, sim = 60L))) {
    obs <- as.numeric(stats::arima.sim(list(ar = 0.5), lengths[["obs"]])) * 30 + 900
    sim <- matrix(stats::rnorm(lengths[["sim"]] * 40, mean = 900, sd = 30),
                  nrow = lengths[["sim"]])

    res <- filter_warm_pool(obs_series = obs, sim_series = sim, n_select = 3L,
                            seed = 7L, make_plots = TRUE, verbose = FALSE)

    limit <- coi * floor((min(lengths) - 1L) / 2L)
    testthat::expect_equal(res$diagnostics$spectral_diag$period_max, limit)
    testthat::expect_true(res$diagnostics$n_periods >= 2L)
    # Selected traces are returned at full length.
    testthat::expect_equal(nrow(res$selected), lengths[["sim"]])
    testthat::expect_true(is.list(res$plots))
  }
})

testthat::test_that("the shortest admissible simulation still compares several periods", {
  set.seed(3)
  obs <- as.numeric(stats::arima.sim(list(ar = 0.5), 72)) * 30 + 900
  for (n_sim in c(16L, 20L)) {
    sim <- matrix(stats::rnorm(n_sim * 50, mean = 900, sd = 30), nrow = n_sim)
    res <- filter_warm_pool(obs_series = obs, sim_series = sim, n_select = 3L,
                            seed = 1L, make_plots = TRUE, verbose = FALSE)
    testthat::expect_gte(res$diagnostics$n_periods, 6L)
    testthat::expect_true(is.list(res$plots), info = n_sim)
  }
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

testthat::test_that("a wavelet criterion nothing passes is switched off, not looped on", {
  # White noise with the mean, sd and tails of the record, but not its 7-year cycle
  set.seed(3)
  obs <- 10 + 2 * sin(2 * pi * (1:45) / 7) + rnorm(45, sd = 0.6)
  sim <- matrix(rnorm(45 * 2000), 45)
  sim <- 10 + scale(sim) * sd(obs)
  out <- filter_warm_pool(obs_series = obs, sim_series = sim, n_select = 5, seed = 1)

  log <- out$diagnostics$relax_log
  testthat::expect_length(grep("wavelet filter disabled", log), 1)
  testthat::expect_identical(out$summary$selection_mode[1], "ranked_wavelet_priority")
  # The remaining criteria still apply
  sds <- apply(out$selected, 2, sd)
  testthat::expect_lt(max(abs(sds / sd(obs) - 1)), 0.03)
  testthat::expect_message(
    filter_warm_pool(obs_series = obs, sim_series = sim, n_select = 5, seed = 1, verbose = TRUE),
    "Criteria relaxed in .*wavelet off")
})
