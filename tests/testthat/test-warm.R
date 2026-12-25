# Functions tested (relative paths):
# - R/wavelet_warm.R: simulate_warm() and its ARMA / bootstrap / variance-matching
#   internals.
#
# The CWT and plotting functions are covered by test-wavelet.R. They used to be
# duplicated here against the since-removed R/wavelet.R; those copies were older
# and in two cases weaker, so they were dropped rather than merged.


################################################################################


testthat::test_that("seeded WARM simulations agree across uniform RNG kinds", {
  components <- cbind(sin(1:20), cos(1:20))

  simulate_with_rng_kind <- function(kind, bypass_n) {
    old_seed <- .GlobalEnv$.Random.seed
    old_kind <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (is.null(old_seed)) {
        rm(".Random.seed", envir = .GlobalEnv)
      } else {
        .GlobalEnv$.Random.seed <- old_seed
      }
    })
    set.seed(1L, kind = kind)
    caller_seed <- .GlobalEnv$.Random.seed

    # The ARMA order search can warn on noiseless sinusoids.
    result <- suppressWarnings(simulate_warm(
      components = components, n = 20, n_sim = 3, seed = 10,
      bypass_n = bypass_n, verbose = FALSE
    ))
    testthat::expect_identical(.GlobalEnv$.Random.seed, caller_seed)
    result
  }

  for (bypass_n in c(15L, 25L)) {
    mersenne <- simulate_with_rng_kind("Mersenne-Twister", bypass_n)
    lecuyer <- simulate_with_rng_kind("L'Ecuyer-CMRG", bypass_n)
    testthat::expect_equal(dim(mersenne), c(20, 3))
    testthat::expect_identical(mersenne, lecuyer)
  }
})

testthat::test_that("internal ARMA matrix simulation matches full-matrix reference", {
  ref_simulate_arma_matrix <- function(ar, ma, sd, n, n_sim, burnin = 100L) {
    ar <- as.numeric(ar)
    ma <- as.numeric(ma)
    sd <- as.numeric(sd)
    n <- as.integer(n)
    n_sim <- as.integer(n_sim)
    burnin <- as.integer(burnin)

    p <- length(ar)
    q <- length(ma)
    n_tot <- n + burnin
    max_lag <- max(p, q, 1L)

    eps <- matrix(
      stats::rnorm((n_tot + max_lag) * n_sim, mean = 0, sd = sd),
      nrow = n_tot + max_lag,
      ncol = n_sim
    )
    x <- matrix(0, nrow = n_tot + max_lag, ncol = n_sim)

    for (t in (max_lag + 1L):(n_tot + max_lag)) {
      xt <- eps[t, ]
      if (q >= 1L) xt <- xt + ma[1L] * eps[t - 1L, ]
      if (q >= 2L) xt <- xt + ma[2L] * eps[t - 2L, ]
      if (p >= 1L) xt <- xt + ar[1L] * x[t - 1L, ]
      if (p >= 2L) xt <- xt + ar[2L] * x[t - 2L, ]
      if (p > 2L) {
        for (i in 3L:p) xt <- xt + ar[i] * x[t - i, ]
      }
      if (q > 2L) {
        for (i in 3L:q) xt <- xt + ma[i] * eps[t - i, ]
      }
      x[t, ] <- xt
    }

    x[(max_lag + burnin + 1L):(max_lag + burnin + n), , drop = FALSE]
  }

  pars <- list(ar = c(0.6, -0.2), ma = c(0.3), sd = 1.1, n = 24L, n_sim = 1005L, burnin = 20L)

  set.seed(123)
  out_new <- do.call(weathergenr:::.simulate_arma_matrix, pars)
  set.seed(123)
  out_ref <- do.call(ref_simulate_arma_matrix, pars)

  testthat::expect_equal(out_new, out_ref, tolerance = 0)
})

test_that("simulate_warm bypass mode uses block bootstrap when ARIMA not viable", {
  series_obs <- rnorm(20)
  n <- length(series_obs)

  calls_viable <- 0L
  calls_boot <- 0L

  testthat::local_mocked_bindings(
    .fit_warm_arima_forecast = function(x, max_p, max_q) {
      calls_viable <<- calls_viable + 1L
      NULL
    },
    .block_bootstrap = function(x, n, block_len) {
      calls_boot <<- calls_boot + 1L
      rep(mean(x), n)
    },
    .default_block_len = function(n) 5L
  )

  out <- weathergenr::simulate_warm(
    components = NULL,
    n = n,
    n_sim = 5,
    seed = 1,
    series_obs = series_obs,
    bypass_n = 25L,          # force bypass
    verbose = FALSE
  )

  expect_equal(calls_viable, 1L)
  expect_equal(calls_boot, 5L)
  expect_true(is.matrix(out))
  expect_equal(dim(out), c(n, 5L))
})

test_that("simulate_warm bypass mode caps ARMA order for very short fits", {
  recorded_max_p <- integer(0)
  recorded_max_q <- integer(0)

  testthat::local_mocked_bindings(
    .fit_warm_arima_forecast = function(x, max_p, max_q) {
      recorded_max_p <<- c(recorded_max_p, as.integer(max_p))
      recorded_max_q <<- c(recorded_max_q, as.integer(max_q))
      NULL
    },
    .block_bootstrap = function(x, n, block_len) rep(mean(x), n),
    .default_block_len = function(n) 5L
  )

  simulate_warm(
    n = 14L,
    n_sim = 2L,
    series_obs = rnorm(14),
    bypass_n = 15L,
    verbose = FALSE
  )
  simulate_warm(
    n = 20L,
    n_sim = 2L,
    series_obs = rnorm(20),
    bypass_n = 25L,
    verbose = FALSE
  )

  expect_equal(recorded_max_p, c(1L, 2L))
  expect_equal(recorded_max_q, c(1L, 2L))
})


testthat::test_that("simulate_warm component mode uses block bootstrap when ARIMA not viable, without warnings", {

  skip_if_not_installed("forecast")

  n <- 60L
  # low uniqueness -> not viable in our gating logic
  d1 <- rep(c(0, 1), length.out = n)
  comps <- cbind(D1 = d1)

  calls_viable <- 0L
  calls_fit <- 0L
  calls_boot <- 0L

  testthat::local_mocked_bindings(
    .warm_arima_viable = function(x, min_n, sd_eps, min_unique) {
      calls_viable <<- calls_viable + 1L
      FALSE
    },
    .warm_fit_arima_safe = function(...) {
      calls_fit <<- calls_fit + 1L
      stop("should not be called")
    },
    .warm_block_bootstrap = function(x, n) {
      calls_boot <<- calls_boot + 1L
      # deterministic: return centered pattern (preserves dependence in real impl)
      x[seq_len(n)]
    }
  )

  out <- testthat::expect_silent(
    simulate_warm(
      components = comps,
      n = n,
      n_sim = 4L,
      seed = 1L,
      bypass_n = 25L,
      verbose = FALSE
    )
  )

  testthat::expect_equal(dim(out), c(n, 4L))
  testthat::expect_equal(calls_viable, 1L) # one component
  testthat::expect_equal(calls_fit, 0L)
  testthat::expect_equal(calls_boot, 4L)   # one bootstrap per realization
})


testthat::test_that("simulate_warm component mode calls ARIMA fit helper when viable and uses returned model", {

  skip_if_not_installed("forecast")

  n <- 80L
  x <- as.numeric(stats::arima.sim(model = list(ar = 0.5), n = n))
  comps <- cbind(D1 = x)

  calls_viable <- 0L
  calls_fit <- 0L

  # Use forecast::Arima so stats::simulate dispatch works with forecast:::simulate.Arima
  fit_model <- forecast::Arima(stats::ts(x - mean(x), frequency = 1),
                               order = c(1, 0, 0),
                               include.mean = FALSE)

  testthat::local_mocked_bindings(
    .warm_arima_viable = function(x, min_n, sd_eps, min_unique) {
      calls_viable <<- calls_viable + 1L
      TRUE
    },
    .warm_fit_arima_safe = function(x, max_p, max_q, stationary, include_mean, allow_drift) {
      calls_fit <<- calls_fit + 1L
      list(model = fit_model)
    }
  )

  out <- testthat::expect_silent(
    simulate_warm(
      components = comps,
      n = n,
      n_sim = 3L,
      seed = 42L,
      bypass_n = 25L,
      verbose = FALSE
    )
  )

  testthat::expect_equal(dim(out), c(n, 3L))
  testthat::expect_equal(calls_viable, 1L)
  testthat::expect_equal(calls_fit, 1L)
  testthat::expect_true(all(is.finite(out)))
})


testthat::test_that("simulate_warm constant component is carried through correctly", {

  skip_if_not_installed("forecast")

  n <- 50L
  const <- rep(10, n)
  noise <- rnorm(n)

  comps <- cbind(D1 = const, D2 = noise)

  calls_fit <- 0L

  # Again: forecast::Arima object, not stats::arima
  fit_model <- forecast::Arima(stats::ts(noise - mean(noise), frequency = 1),
                               order = c(1, 0, 0),
                               include.mean = FALSE)

  testthat::local_mocked_bindings(
    .warm_arima_viable = function(x, min_n, sd_eps, min_unique) {
      TRUE
    },
    .warm_fit_arima_safe = function(x, max_p, max_q, stationary, include_mean, allow_drift) {
      calls_fit <<- calls_fit + 1L
      list(model = fit_model)
    }
  )

  out <- suppressWarnings(
    simulate_warm(
      components = comps,
      n = n,
      n_sim = 2L,
      seed = 7L,
      bypass_n = 25L,
      verbose = FALSE
    )
  )

  testthat::expect_equal(dim(out), c(n, 2L))
  # constant contribution should shift the mean upward
  testthat::expect_true(all(colMeans(out) > 8))
  testthat::expect_equal(calls_fit, 1L) # only D2
})

test_that("simulate_warm warns on large pre-correction variance mismatch with diagnostics", {
  n <- 30L
  comp1 <- seq_len(n)
  comp2 <- 0.5 * seq_len(n)
  components <- cbind(D1 = comp1, D2 = comp2)

  testthat::local_mocked_bindings(
    .warm_arima_viable = function(x, min_n, sd_eps, min_unique) TRUE,
    .warm_fit_arima_safe = function(x, max_p, max_q, stationary, include_mean, allow_drift) {
      list(model = "mock_fit", residuals = NULL)
    },
    .warm_simulate_from_fit = function(fit, n, n_sim) matrix(0, nrow = n, ncol = n_sim)
  )

  expect_warning(
    simulate_warm(
      components = components,
      n = n,
      n_sim = 2L,
      seed = 1L,
      check_diagnostics = TRUE,
      verbose = FALSE
    ),
    "pre-correction variance mismatch is high"
  )
})

################################################################################


# ==============================================================================
# simulate_warm(): argument validation
#
# Every check is an early exit, so these are effectively free. They run in
# declaration order, which is why each case below supplies valid values for the
# arguments validated ahead of the one under test.
# ==============================================================================

testthat::test_that("simulate_warm validates its arguments", {
  ok <- as.numeric(1:40)

  testthat::expect_error(
    simulate_warm(components = NULL, n = NULL, series_obs = ok),
    "Input 'n' must be specified"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 0L, series_obs = ok),
    "'n' must be a positive integer"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 0L, series_obs = ok),
    "'n_sim' must be a positive integer"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, bypass_n = 4L, series_obs = ok),
    "'bypass_n' must be an integer >= 5"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, verbose = c(TRUE, FALSE), series_obs = ok),
    "'verbose' must be TRUE or FALSE"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, match_variance = "yes", series_obs = ok),
    "'match_variance' must be TRUE or FALSE"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, var_tol = 1.5, series_obs = ok),
    "'var_tol' must be between 0 and 1"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, check_diagnostics = 1, series_obs = ok),
    "'check_diagnostics' must be TRUE or FALSE"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, seed = "abc", series_obs = ok),
    "'seed' must be NULL or a single finite number"
  )
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, series_obs = c(1, NA, 3)),
    "'series_obs' must be numeric with no missing values"
  )

  # neither series_obs nor components: the fit length cannot be established
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L),
    "Cannot determine observed series length"
  )

  # component mode reached with NULL components is rejected separately
  testthat::expect_error(
    simulate_warm(components = NULL, n = 40L, n_sim = 2L, series_obs = ok, bypass_n = 5L),
    "Input 'components' must not be NULL for component mode"
  )
})

testthat::test_that("simulate_warm rejects malformed components in component mode", {
  n <- 40L
  good <- as.numeric(1:n)

  testthat::expect_error(
    simulate_warm(components = matrix("a", nrow = n, ncol = 2), n = n, n_sim = 2L,
                  series_obs = good, verbose = FALSE),
    "Matrix 'components' must be numeric"
  )
  testthat::expect_error(
    simulate_warm(components = matrix(1, nrow = n - 1L, ncol = 2), n = n, n_sim = 2L,
                  series_obs = good, verbose = FALSE),
    "Matrix 'components' must have n rows"
  )
  testthat::expect_error(
    simulate_warm(components = data.frame(a = as.character(seq_len(n)), b = 1),
                  n = n, n_sim = 2L, series_obs = good, verbose = FALSE),
    "All columns of 'components' must be numeric"
  )
  testthat::expect_error(
    simulate_warm(components = list(a = as.character(seq_len(n))),
                  n = n, n_sim = 2L, series_obs = good, verbose = FALSE),
    "All elements of 'components' must be numeric vectors"
  )
  testthat::expect_error(
    simulate_warm(components = list(a = good, b = good[-1]),
                  n = n, n_sim = 2L, series_obs = good, verbose = FALSE),
    "All component vectors must have length 'n_fit'"
  )
  testthat::expect_error(
    simulate_warm(components = "not-components", n = n, n_sim = 2L,
                  series_obs = good, verbose = FALSE),
    "'components' must be a matrix, data.frame, or list"
  )

  na_comp <- cbind(good, c(NA_real_, good[-1]))
  testthat::expect_error(
    simulate_warm(components = na_comp, n = n, n_sim = 2L, series_obs = good, verbose = FALSE),
    "Missing values detected in component"
  )
})

# ==============================================================================
# simulate_warm(): bypass mode, ARMA-success path
#
# The existing bypass tests above drive the block-bootstrap fallback (fit
# fails). These cover the other branch: a short series with enough structure
# for .fit_warm_arima_forecast() to return a model, which is the only route
# through .warm_simulate_from_fit() and the variance-matching step.
# ==============================================================================

testthat::test_that("simulate_warm bypass mode simulates from a successful ARMA fit", {
  set.seed(11)
  # 12 points (< default bypass_n = 15) with clear AR(1) structure
  series <- as.numeric(stats::filter(rnorm(12, sd = 1), 0.6, method = "recursive")) + 20

  sim <- simulate_warm(
    components = NULL,
    n = 12L,
    n_sim = 25L,
    series_obs = series,
    seed = 42,
    verbose = FALSE
  )

  testthat::expect_true(is.matrix(sim))
  testthat::expect_equal(dim(sim), c(12L, 25L))
  testthat::expect_true(all(is.finite(sim)))

  # the simulation is centred on the observed mean, not on zero
  testthat::expect_lt(abs(mean(sim) - mean(series)), 3 * stats::sd(series))

  # and it is reproducible for a fixed seed
  sim2 <- simulate_warm(
    components = NULL, n = 12L, n_sim = 25L,
    series_obs = series, seed = 42, verbose = FALSE
  )
  testthat::expect_identical(sim, sim2)
})

testthat::test_that("simulate_warm bypass mode reconstructs the series from components", {
  set.seed(12)
  n <- 12L
  comp1 <- as.numeric(stats::filter(rnorm(n, sd = 1), 0.5, method = "recursive"))
  comp2 <- seq(0, 2, length.out = n)
  comps <- cbind(comp1, comp2)

  # With no series_obs, bypass mode must rebuild it as the component rowSums.
  from_comps <- simulate_warm(
    components = comps, n = n, n_sim = 10L, seed = 5, verbose = FALSE
  )
  from_series <- simulate_warm(
    components = NULL, n = n, n_sim = 10L,
    series_obs = rowSums(comps), seed = 5, verbose = FALSE
  )

  testthat::expect_equal(dim(from_comps), c(n, 10L))
  testthat::expect_identical(from_comps, from_series)
})

testthat::test_that("simulate_warm bypass mode reports itself when verbose", {
  set.seed(13)
  series <- as.numeric(stats::filter(rnorm(12, sd = 1), 0.6, method = "recursive"))

  testthat::expect_message(
    simulate_warm(components = NULL, n = 12L, n_sim = 5L,
                  series_obs = series, seed = 1, verbose = TRUE),
    "Bypass mode"
  )
})

# ==============================================================================
# Internal helpers reached only from simulate_warm()
# ==============================================================================

testthat::test_that(".reconstruct_series_from_components sums across every supported shape", {
  n <- 6L
  a <- as.numeric(1:n)
  b <- as.numeric((1:n) * 10)
  expected <- a + b

  testthat::expect_identical(
    weathergenr:::.reconstruct_series_from_components(cbind(a, b), n = n),
    expected
  )
  testthat::expect_identical(
    weathergenr:::.reconstruct_series_from_components(data.frame(a = a, b = b), n = n),
    expected
  )
  testthat::expect_identical(
    weathergenr:::.reconstruct_series_from_components(list(a = a, b = b), n = n),
    expected
  )

  testthat::expect_error(
    weathergenr:::.reconstruct_series_from_components(cbind(a, b), n = n + 1L),
    "'components' must have n rows"
  )
  testthat::expect_error(
    weathergenr:::.reconstruct_series_from_components(list(a = a, b = b[-1]), n = n),
    "all component vectors must have length n"
  )
  testthat::expect_error(
    weathergenr:::.reconstruct_series_from_components("nope", n = n),
    "unsupported 'components' type"
  )
})

testthat::test_that(".warm_arima_viable screens series that cannot support an ARMA fit", {
  viable <- as.numeric(stats::filter(rnorm(40), 0.5, method = "recursive"))

  testthat::expect_true(weathergenr:::.warm_arima_viable(viable))

  testthat::expect_false(weathergenr:::.warm_arima_viable("a"))
  testthat::expect_false(weathergenr:::.warm_arima_viable(c(1, NA, 3, 4, 5, 6, 7, 8, 9)))
  testthat::expect_false(weathergenr:::.warm_arima_viable(as.numeric(1:5)))   # shorter than min_n
  testthat::expect_false(weathergenr:::.warm_arima_viable(rep(1, 20)))        # zero variance
  testthat::expect_false(
    weathergenr:::.warm_arima_viable(rep(c(1, 2), each = 10))                 # too few unique
  )
})

testthat::test_that(".fit_warm_arima_forecast delegates to the safe ARMA fitter", {
  set.seed(14)
  x <- as.numeric(stats::filter(rnorm(60), 0.6, method = "recursive"))
  x <- x - mean(x)

  fit <- weathergenr:::.fit_warm_arima_forecast(x, max_p = 2L, max_q = 2L)

  testthat::expect_type(fit, "list")
  testthat::expect_true(all(c("ar", "ma", "sigma2", "residuals", "order") %in% names(fit)))
  testthat::expect_true(is.finite(fit$sigma2))

  # the wrapper adds nothing of its own beyond forwarding its arguments
  testthat::expect_identical(
    fit,
    weathergenr:::.warm_fit_arima_safe(x, max_p = 2L, max_q = 2L)
  )

  # an unfittable series propagates the NULL rather than erroring
  testthat::expect_null(weathergenr:::.fit_warm_arima_forecast(c(1, 2), max_p = 1L, max_q = 1L))
})

testthat::test_that("only the selected ARMA model is reported when it did not converge", {
  set.seed(16)
  x <- as.numeric(stats::filter(rnorm(60), 0.6, method = "recursive"))
  x <- x - mean(x)

  # One iteration is too few: the warning is dropped, the code is kept
  testthat::expect_warning(
    stats::arima(x, order = c(2, 0, 2), include.mean = FALSE, method = "ML",
                 optim.control = list(maxit = 1)),
    "convergence problem"
  )
  testthat::expect_silent(
    stopped <- weathergenr:::.fit_arma_candidate(x, 2L, 2L, optim.control = list(maxit = 1))
  )
  testthat::expect_identical(as.integer(stopped$code), 1L)

  selected <- weathergenr:::.fit_arma_aic(x)
  testthat::expect_true(selected$converged)

  fit_candidate <- weathergenr:::.fit_arma_candidate
  is_selected <- function(p, q) p == selected$order[["p"]] && q == selected$order[["q"]]
  run <- function() {
    simulate_warm(components = cbind(D1 = x), n = 60L, n_sim = 3L, seed = 1L, verbose = FALSE)
  }
  expected <- run()

  # Every candidate except the selected one did not converge
  testthat::local_mocked_bindings(.fit_arma_candidate = function(x, p, q, ...) {
    fit <- fit_candidate(x, p, q, ...)
    if (!is_selected(p, q)) fit$code <- 1L
    fit
  })
  testthat::expect_silent(out <- run())
  testthat::expect_identical(out, expected)

  # Only the selected one did not converge: same result, with one warning
  testthat::local_mocked_bindings(.fit_arma_candidate = function(x, p, q, ...) {
    fit <- fit_candidate(x, p, q, ...)
    if (is_selected(p, q)) fit$code <- 1L
    fit
  })
  testthat::expect_warning(out <- run(), "^Band D1: the selected ARMA\\([0-2],[0-2]\\) model did not converge")
  testthat::expect_identical(out, expected)

  # A short annual series is modelled as a whole
  testthat::local_mocked_bindings(.fit_arma_candidate = function(x, p, q, ...) {
    fit <- fit_candidate(x, p, q, ...)
    fit$code <- 1L
    fit
  })
  testthat::expect_warning(
    simulate_warm(series_obs = x[1:20], n = 20L, n_sim = 3L, seed = 1L, bypass_n = 25L, verbose = FALSE),
    "^Annual series: the selected ARMA"
  )
})

testthat::test_that("simulate_warm accepts data.frame and list components in component mode", {
  set.seed(15)
  n <- 40L
  comp1 <- as.numeric(stats::filter(rnorm(n), 0.5, method = "recursive"))
  comp2 <- as.numeric(stats::filter(rnorm(n), 0.2, method = "recursive"))

  as_matrix <- simulate_warm(
    components = cbind(comp1, comp2), n = n, n_sim = 5L, seed = 3, verbose = FALSE
  )
  as_df <- simulate_warm(
    components = data.frame(comp1 = comp1, comp2 = comp2),
    n = n, n_sim = 5L, seed = 3, verbose = FALSE
  )
  as_list <- simulate_warm(
    components = list(comp1 = comp1, comp2 = comp2),
    n = n, n_sim = 5L, seed = 3, verbose = FALSE
  )

  testthat::expect_equal(dim(as_matrix), c(n, 5L))
  testthat::expect_equal(as_df, as_matrix)
  testthat::expect_equal(as_list, as_matrix)

  # Simulating a different number of years than the record holds is the normal
  # case, and it is what the list branch used to reject: it validated component
  # lengths against n (the simulated length) where the matrix and data.frame
  # branches correctly used n_fit (the observed length). Using n == n_fit above
  # is precisely why that went unnoticed.
  n_out <- 25L
  testthat::expect_false(identical(n_out, n))

  short_matrix <- simulate_warm(
    components = cbind(comp1, comp2), n = n_out, n_sim = 5L, seed = 3, verbose = FALSE
  )
  short_list <- simulate_warm(
    components = list(comp1 = comp1, comp2 = comp2),
    n = n_out, n_sim = 5L, seed = 3, verbose = FALSE
  )

  testthat::expect_equal(dim(short_matrix), c(n_out, 5L))
  testthat::expect_equal(short_list, short_matrix)

  # A genuine length mismatch between components is still rejected.
  testthat::expect_error(
    simulate_warm(components = list(comp1 = comp1, comp2 = comp2[-1]),
                  n = n_out, n_sim = 2L, verbose = FALSE),
    "must have length"
  )
})


################################################################################
# .fast_col_sd / .variance_match_matrix
################################################################################

testthat::test_that(".fast_col_sd returns the sample standard deviation", {
  set.seed(1)
  m <- matrix(stats::rnorm(40 * 5), nrow = 40)

  # Must match stats::sd, because the targets it is compared against and
  # rescaled to are produced by stats::sd. A population sd here left every
  # corrected column at target_sd * sqrt(n / (n - 1)).
  expect_equal(weathergenr:::.fast_col_sd(m), apply(m, 2, stats::sd))

  # Fewer than two rows cannot support an estimate.
  expect_true(all(is.na(weathergenr:::.fast_col_sd(matrix(1, nrow = 1, ncol = 3)))))
})

testthat::test_that(".variance_match_matrix rescales onto the target without bias", {
  set.seed(2)
  n <- 40
  s <- matrix(stats::rnorm(n * 200, mean = 900, sd = 40), nrow = n)
  target <- 69.371

  out <- weathergenr:::.variance_match_matrix(s, target_sd = target, tol = 0.1)
  sds <- apply(out, 2, stats::sd)

  # Every column here is well outside tol, so all are corrected and must land
  # exactly on the target -- not on target * sqrt(n / (n - 1)).
  expect_equal(unname(sds), rep(target, ncol(s)))
  expect_false(any(abs(sds - target * sqrt(n / (n - 1))) < 1e-8))
})

testthat::test_that(".variance_match_matrix preserves each column's own mean", {
  set.seed(3)
  n <- 40
  s <- matrix(stats::rnorm(n * 200, mean = 900, sd = 40), nrow = n)

  out <- weathergenr:::.variance_match_matrix(s, target_sd = 69.371, tol = 0.1)

  # Rescaling is about the column's own mean. Re-centring on a scalar target
  # put a point mass on it and made filter_warm_pool()'s mean criterion unable
  # to reject any corrected realization.
  expect_equal(colMeans(out), colMeans(s))
  expect_gt(length(unique(round(colMeans(out), 9))), 190)
})

testthat::test_that("simulate_warm keeps spread in the trace mean in component mode", {
  # A single variable component keeps nvar < 2, so Cholesky decorrelation is
  # skipped and the per-component variance-matching branch runs -- the branch
  # the packaged fixture never reaches.
  set.seed(11)
  comps <- cbind(
    D1 = as.numeric(stats::arima.sim(list(ar = 0.5), 40)) * 30 + 400,
    S1 = rep(500, 40)
  )
  obs_total <- rowSums(comps)

  sim <- simulate_warm(components = comps, n = 40, n_sim = 300, seed = 5,
                       match_variance = TRUE, verbose = FALSE)

  expect_true(all(is.finite(sim)))

  # The per-component means must be added back exactly once.
  expect_equal(mean(sim), mean(obs_total), tolerance = 0.01)

  # No realization's mean is pinned to a shared value.
  expect_gt(length(unique(round(colMeans(sim), 9))), 290)
  expect_gt(stats::sd(colMeans(sim)), 0)
})

testthat::test_that("simulate_warm bypass mode rescales without pinning the mean", {
  # n_fit = 12 < bypass_n forces the bypass branch, the third
  # .variance_match_matrix() call site. Unlike the other two it operates in
  # absolute space, with the observed mean already added.
  set.seed(21)
  series_obs <- as.numeric(stats::arima.sim(list(ar = 0.4), 12)) * 25 + 850
  comps <- cbind(D1 = series_obs - mean(series_obs), S1 = rep(mean(series_obs), 12))

  sim <- simulate_warm(components = comps, n = 12, n_sim = 300, seed = 9,
                       match_variance = TRUE, verbose = FALSE)

  expect_true(all(is.finite(sim)))
  expect_equal(dim(sim), c(12L, 300L))

  obs_mean <- mean(series_obs)
  obs_sd   <- stats::sd(series_obs)

  # No realization is pinned to the observed mean, and the ensemble still
  # centres on it.
  expect_equal(sum(abs(colMeans(sim) - obs_mean) < 1e-9), 0L)
  expect_equal(mean(sim), obs_mean, tolerance = 0.01)

  # Corrected traces land on the sample sd, not on obs_sd * sqrt(n / (n - 1)).
  sds <- apply(sim, 2, stats::sd)
  expect_false(any(abs(sds - obs_sd * sqrt(12 / 11)) < 1e-8))
})


testthat::test_that("simulate_warm is stable under component relabelling", {
  # Column order is a naming convention (D1..DJ, SJ), not a property of the
  # data, so reversing it must not change the ensemble. A Cholesky factor
  # whitens sequentially and did: on the packaged driver this moved the
  # ensemble lag-1 autocorrelation from 0.050 to 0.191, a 281% swing in the
  # statistic WARM exists to reproduce. The symmetric square root is
  # permutation-equivariant.
  set.seed(21)
  x <- as.numeric(stats::arima.sim(list(ar = 0.7), 64)) * 40 + 900
  w <- analyze_wavelet_additive(x - mean(x), signif = 0.90, cwt_mode = "fast")
  testthat::skip_if(ncol(w$components) < 2L, "needs >= 2 components")

  run <- function(comps) {
    simulate_warm(components = comps, n = 20L, n_sim = 400L, seed = 7L,
                  match_variance = TRUE, verbose = FALSE)
  }

  a <- run(w$components)
  b <- run(w$components[, rev(seq_len(ncol(w$components))), drop = FALSE])

  lag1 <- function(s) mean(apply(s, 2, function(v) stats::acf(v, 1, plot = FALSE)$acf[2]))

  # A residual difference remains because the per-component seed is
  # seed + k * 1000L and AIC order selection is indexed by position, so the two
  # runs consume different random numbers. That is Monte Carlo noise, not a
  # structural dependence on the ordering.
  testthat::expect_equal(stats::sd(as.numeric(b)), stats::sd(as.numeric(a)),
                         tolerance = 0.05)
  testthat::expect_equal(lag1(b), lag1(a), tolerance = 0.15)
})

testthat::test_that("fitting is silent about trial points but passes on other warnings", {
  smooth <- function(seed) {
    set.seed(seed)
    y <- as.numeric(stats::filter(rnorm(60), rep(1 / 5, 5)))[10:54]
    as.numeric(stats::filter(y, rep(1 / 3, 3), circular = TRUE))
  }
  # These series make arima() warn "NaNs produced" while it converges
  for (seed in c(11, 23, 29, 60)) testthat::expect_no_warning(.fit_arma_aic(smooth(seed)))

  testthat::local_mocked_bindings(
    arima = function(...) {
      warning("some other problem")
      NULL
    }, .package = "stats")
  testthat::expect_warning(.fit_arma_aic(smooth(11), 0, 0), "some other problem")
})
