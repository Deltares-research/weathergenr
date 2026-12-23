#' Filter and sample WARM realizations using distributional, tail, and spectral criteria
#'
#' @description
#' Filters an ensemble of annual WARM realizations against an observed annual
#' reference series. Filtering is based on three families of criteria:
#' distributional moments, tail mass behavior, and spectral similarity from the
#' global wavelet spectrum.
#'
#' The function computes pass or fail vectors for each filter family and builds
#' a candidate pool. If the pool is smaller than the requested sample size, the
#' function relaxes thresholds iteratively until enough candidates are found or
#' the maximum number of relaxation iterations is reached.
#'
#' Relaxation is adaptive. At each iteration, the currently most restrictive
#' active filter is relaxed, defined as the filter with the lowest pass rate
#' among the active filters. This is constrained by the relaxation order given
#' in \code{relax_order}, which sets which filters are eligible to be relaxed
#' and how wavelet relaxation is parameterized. The wavelet criterion is
#' switched off when it still admits too few series at its loosest bounds.
#'
#' If the pool is still smaller than \code{n_select} after relaxation, a
#' deterministic fallback selects the \code{n_select} realizations with the
#' smallest absolute relative mean difference.
#'
#' @section One observed record:
#' Every criterion compares the candidates with the whole observed record, the
#' same record the WARM components were fitted to. Neither series is truncated:
#' the observed and simulated series may differ in length, and each statistic is
#' computed on each series in full.
#'
#' The mean, standard deviation and tail mass need no common length. Truncating
#' the observed record to the simulated length used to make them score the
#' candidates against a different period than the one they were simulated from:
#' when that period was calmer or wetter than the whole record, the standard
#' deviation and tail criteria could not be met at their default bounds.
#'
#' The spectral criterion does depend on length, because a longer record
#' resolves longer periods. It therefore compares the spectra only at periods
#' inside the cone of influence of the shorter series, where both spectra rest
#' on data rather than edge effects. Observed peaks beyond that range are left
#' out of peak matching and counted in the spectral diagnostics. Both series
#' need at least 16 years, the wavelet minimum; at that length six periods are
#' compared.
#'
#' The default bounds in \code{\link{filter_warm_bounds_defaults}} are relative
#' differences, so a simulated series shorter than the observed record passes
#' the moment criteria less often purely through its larger sampling error.
#'
#' @param obs_series Numeric vector. Observed annual series used as the
#'   reference target.
#' @param sim_series Numeric matrix. Simulated annual realizations with years
#'   in rows and realizations in columns.
#' @param n_select Integer scalar. Number of realizations to return in the
#'   \code{selected} element.
#' @param seed Integer scalar or NULL. If provided, sets the random seed used
#'   for sampling within the final candidate pool.
#' @param relax_order Character vector. Relaxation priority ordering for the
#'   filter families. Must contain exactly: \code{"mean"}, \code{"sd"},
#'   \code{"tail_low"}, \code{"tail_high"}, \code{"wavelet"}.
#' @param filter_bounds Named list. Overrides for filtering thresholds and
#'   relaxation controls. Keys must be snake case and match those returned by
#'   \code{filter_warm_bounds_defaults()}.
#' @param wavelet_args Named list. Parameters passed to
#'   \code{analyze_wavelet_spectrum()} for observed and simulated series.
#'   Expected entries include \code{signif_level}, \code{noise_type},
#'   \code{period_lower_limit}, and \code{detrend}.
#' @param modwt_n_levels Integer or NULL. Number of MODWT levels used in WARM.
#'   This value is used only for diagnostics. If NULL, a value is estimated from
#'   the observed record length.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @param make_plots Logical scalar. If TRUE, compute diagnostic plots for the
#'   selected realizations and return them in \code{plots}.
#' @param parallel,n_cores Not used. All series are analyzed at once on one core,
#'   which is faster than starting worker processes.
#' @param cache_gws Logical scalar. If TRUE, cache simulated global wavelet
#'   spectra for diagnostics; this can increase memory use.
#' @param verbose Logical scalar. If TRUE, logs a short summary: the bounds
#'   that were relaxed, the pass rate of each criterion, and how many candidates
#'   pass. The single relaxation steps are in \code{diagnostics$relax_log}.
#'
#' @return Named list with the following elements:
#' \describe{
#'   \item{pool}{Numeric matrix. Candidate pool of realizations that passed the
#'   final set of filters. Subset of columns from \code{sim_series}.}
#'   \item{selected}{Numeric matrix. The \code{n_select} realizations chosen from
#'   the pool. Subset of columns from \code{sim_series}.}
#'   \item{summary}{Data frame. Pass counts and pass rates for each filter
#'   family, plus the selection mode used.}
#'   \item{diagnostics}{List. Series lengths, relaxation log, spectral
#'   diagnostics, spectral metrics, and the final bounds used. When
#'   \code{cache_gws = TRUE}, includes \code{gws_cache}.}
#'   \item{plots}{NULL or a named list of ggplot objects when
#'   \code{make_plots = TRUE}.}
#' }
#'
#' @importFrom utils modifyList
#' @importFrom stats acf median runif setNames cor var quantile
#' @export
filter_warm_pool <- function(
    obs_series = NULL,
    sim_series = NULL,
    n_select = 5,
    seed = NULL,
    relax_order = c("wavelet", "sd", "tail_low", "tail_high", "mean"),
    filter_bounds = list(),
    wavelet_args = list(
      signif_level = 0.80,
      noise_type = "red",
      period_lower_limit = 2,
      detrend = TRUE
    ),
    modwt_n_levels = NULL,
    make_plots = FALSE,
    parallel = FALSE,
    n_cores = NULL,
    cache_gws = FALSE,
    verbose = FALSE,
    plot_style = NULL
) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (is.null(obs_series) || !is.numeric(obs_series) || !is.vector(obs_series)) {
    stop("'obs_series' must be a numeric vector.", call. = FALSE)
  }
  if (is.null(sim_series) || !is.matrix(sim_series) || !is.numeric(sim_series)) {
    stop("'sim_series' must be a numeric matrix.", call. = FALSE)
  }
  if (!is.numeric(n_select) || length(n_select) != 1L || !is.finite(n_select) || n_select < 1) {
    stop("'n_select' must be a positive integer.", call. = FALSE)
  }
  n_select <- as.integer(n_select)

  .validate_plot_style(plot_style)
  make_plots <- isTRUE(make_plots)
  verbose <- isTRUE(verbose)

  cache_gws <- isTRUE(cache_gws)

  n_obs0 <- length(obs_series)
  n_sim0 <- nrow(sim_series)
  n_rlz  <- ncol(sim_series)

  if (n_rlz < n_select) {
    warning("n_select exceeds number of series; returning at most ncol(sim_series).", call. = FALSE)
    n_select <- n_rlz
  }

  # ---------------------------------------------------------------------------
  # Relaxation order
  # ---------------------------------------------------------------------------
  allowed <- c("mean", "sd", "tail_low", "tail_high", "wavelet")
  if (is.null(relax_order) || !is.character(relax_order)) {
    stop("'relax_order' must be a character vector.", call. = FALSE)
  }
  relax_order <- as.character(relax_order)

  if (anyNA(relax_order) || any(!nzchar(relax_order))) {
    stop("'relax_order' must not contain NA/empty strings.", call. = FALSE)
  }
  if (any(duplicated(relax_order))) {
    stop("'relax_order' must not contain duplicates.", call. = FALSE)
  }
  if (!all(relax_order %in% allowed) || !setequal(relax_order, allowed)) {
    stop(
      "'relax_order' must contain exactly these filters once each: ",
      paste(allowed, collapse = ", "),
      call. = FALSE
    )
  }

  RELAX_ORDER <- relax_order

  # ---------------------------------------------------------------------------
  # Bounds defaults
  # ---------------------------------------------------------------------------
  b_list <- modifyList(filter_warm_bounds_defaults(), filter_bounds)
  b <- list2env(b_list, parent = environment())
  b$relax_max_iter <- as.integer(b$relax_max_iter)

  # Validate tail parameters
  b$tail_low_p   <- as.numeric(b$tail_low_p)
  b$tail_high_p  <- as.numeric(b$tail_high_p)
  b$tail_tol_log <- as.numeric(b$tail_tol_log)
  b$tail_eps     <- as.numeric(b$tail_eps)

  if (!is.finite(b$tail_low_p) || b$tail_low_p <= 0 || b$tail_low_p >= 0.5) {
    stop("filter_bounds$tail_low_p must be in (0, 0.5).", call. = FALSE)
  }
  if (!is.finite(b$tail_high_p) || b$tail_high_p <= 0.5 || b$tail_high_p >= 1) {
    stop("filter_bounds$tail_high_p must be in (0.5, 1).", call. = FALSE)
  }
  if (!is.finite(b$tail_tol_log) || b$tail_tol_log <= 0) {
    stop("filter_bounds$tail_tol_log must be a positive finite number.", call. = FALSE)
  }
  if (!is.finite(b$tail_eps) || b$tail_eps <= 0) {
    stop("filter_bounds$tail_eps must be a positive finite number.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # RNG management
  # ---------------------------------------------------------------------------
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
    .set_seed_fixed_kind(seed)
  }

  # Both series are used whole; see the "One observed record" section above.
  obs_use <- obs_series
  sim_use <- if (is.matrix(sim_series)) sim_series else as.matrix(sim_series)

  # ---------------------------------------------------------------------------
  # Base statistics
  # ---------------------------------------------------------------------------
  obs_mean <- mean(obs_use)
  obs_sd   <- stats::sd(obs_use)

  sim_means <- colMeans(sim_use)
  sim_sds   <- sqrt(colSums((sim_use - rep(sim_means, each = nrow(sim_use)))^2) / (nrow(sim_use) - 1))

  eps0 <- 1e-10
  rel_diff_vec <- function(sim, obs) {
    if (!is.finite(obs) || abs(obs) < eps0) rep(0, length(sim)) else (sim - obs) / obs
  }
  mean_rel_diff <- rel_diff_vec(sim_means, obs_mean)
  sd_rel_diff   <- rel_diff_vec(sim_sds,   obs_sd)

  # ---------------------------------------------------------------------------
  # Tail metrics
  # ---------------------------------------------------------------------------
  tail_stats <- compute_tailmass_metrics(
    obs_use = obs_use,
    sim_series_stats = sim_use,
    tail_low_p = b$tail_low_p,
    tail_high_p = b$tail_high_p,
    tail_eps = b$tail_eps
  )

  .recompute_tailmass <- function() {
    tail_stats <<- compute_tailmass_metrics(
      obs_use = obs_use,
      sim_series_stats = sim_use,
      tail_low_p = b$tail_low_p,
      tail_high_p = b$tail_high_p,
      tail_eps = b$tail_eps
    )
  }

  # ---------------------------------------------------------------------------
  # Spectral matching metrics
  # ---------------------------------------------------------------------------

  spectral_results <- compute_spectral_metrics(
    obs_use = obs_use,
    sim_series_stats = sim_use,
    wavelet_pars = wavelet_args,
    modwt_n_levels = modwt_n_levels,
    n_sig_peaks_max = b$n_sig_peaks_max,
    peak_period_tol = b$peak_period_tol,
    peak_mag_tol_log = b$peak_mag_tol_log,
    eps = b$spectral_eps,
    cache_gws = cache_gws
  )

  wavelet_active <- spectral_results$active
  spectral_metrics <- spectral_results$metrics
  spectral_diag <- spectral_results$diagnostics

  period <- spectral_results$period
  gws_obs <- spectral_results$gws_obs
  gws_signif <- spectral_results$gws_signif
  gws_signif_display <- spectral_results$gws_signif_display

  if (isTRUE(wavelet_active) && !is.null(spectral_diag$period_max)) {
    if (isTRUE(spectral_diag$n_sig_peaks_beyond > 0L)) {
      .log(sprintf("Significant periods not tested: %d, beyond the comparable %.1f years",
                   spectral_diag$n_sig_peaks_beyond, spectral_diag$period_max),
           tag = "FILTER", verbose = verbose)
    }
  }

  # ---------------------------------------------------------------------------
  # Helpers
  # ---------------------------------------------------------------------------
  .pool_from_pass <- function(pass_list) {
    ok <- rep(TRUE, n_rlz)
    for (nm in names(pass_list)) {
      v <- pass_list[[nm]]
      if (!is.null(v)) ok <- ok & as.logical(v)
    }
    which(ok)
  }

  # Relaxing the wavelet criterion can end with switching it off, which has to
  # happen here and not in the frame of the helper.
  filter_env <- environment()
  .relax_one <- function(filter_name) {
    relax_bounds_one_filter(
      filter_name = filter_name,
      bounds_env = b,
      wavelet_active_env = filter_env,
      recompute_tailmass_fn = .recompute_tailmass
    )
  }

  .pass_vectors_current <- function() {
    pass_mean <- abs(mean_rel_diff) <= b$mean
    pass_sd   <- abs(sd_rel_diff)   <= b$sd

    pass_tail_low  <- is.finite(tail_stats$logdiff_low)  & (tail_stats$logdiff_low  <= b$tail_tol_log)
    pass_tail_high <- is.finite(tail_stats$logdiff_high) & (tail_stats$logdiff_high <= b$tail_tol_log)

    pass_wavelet <- rep(TRUE, n_rlz)
    if (isTRUE(wavelet_active)) {

      pass_cor <- is.finite(spectral_metrics$spectral_cor) &
        (spectral_metrics$spectral_cor >= b$spectral_cor_min)

      pass_peak <- rep(TRUE, n_rlz)
      n_sig <- 0L
      if (!is.null(spectral_diag$n_sig_peaks_found)) n_sig <- as.integer(spectral_diag$n_sig_peaks_found)

      if (n_sig > 0L) {
        pass_peak <- is.finite(spectral_metrics$peak_match_frac) &
          (spectral_metrics$peak_match_frac >= b$peak_match_frac_min)
      }

      pass_wavelet <- pass_cor & pass_peak
    }

    list(
      mean      = pass_mean,
      sd        = pass_sd,
      tail_low  = pass_tail_low,
      tail_high = pass_tail_high,
      wavelet   = pass_wavelet
    )
  }

  passes <- .pass_vectors_current()
  pool_idx <- .pool_from_pass(passes)

  # ---------------------------------------------------------------------------
  # Relaxation loop
  # ---------------------------------------------------------------------------
  relax_log <- character(0)
  selection_mode <- "tiered"

  iter <- 0L
  while (length(pool_idx) < n_select && iter < b$relax_max_iter) {
    iter <- iter + 1L

    active <- names(passes)[!vapply(passes, is.null, logical(1))]
    active <- intersect(RELAX_ORDER, active)
    if (length(active) == 0) break

    rates <- vapply(active, function(nm) mean(passes[[nm]]), numeric(1))
    filter_to_relax <- active[which.min(rates)]

    before_pool <- length(pool_idx)

    rel <- .relax_one(filter_to_relax)
    if (!isTRUE(rel$changed)) break

    passes <- .pass_vectors_current()
    pool_idx <- .pool_from_pass(passes)

    note <- sprintf(
      "Relaxed '%s': %s | pool %s -> %s",
      filter_to_relax,
      rel$msg,
      format(before_pool, big.mark = ","),
      format(length(pool_idx), big.mark = ",")
    )
    relax_log <- c(relax_log, sprintf("Iteration %d: %s", iter, note))
  }

  # ---------------------------------------------------------------------------
  # Fallback if needed
  # ---------------------------------------------------------------------------
  if (length(pool_idx) < n_select) {
    selection_mode <- "closest_mean_fallback"
    pool_idx <- order(abs(mean_rel_diff))[seq_len(n_select)]
  }

  # ---------------------------------------------------------------------------
  # Select from pool
  # ---------------------------------------------------------------------------
  # Prefer best peak matching first, then overall spectral shape.
  # If no significant peaks exist, fall back to spectral correlation only.
  idx_pool <- pool_idx

  peak_score <- spectral_metrics$peak_match_frac[idx_pool]
  cor_score  <- spectral_metrics$spectral_cor[idx_pool]

  has_sig_peaks <- !is.null(spectral_diag$n_sig_peaks_found) &&
    is.finite(spectral_diag$n_sig_peaks_found) &&
    as.integer(spectral_diag$n_sig_peaks_found) > 0L

  if (has_sig_peaks) {

    # Order: highest peak_match_frac, then highest spectral_cor
    ord <- order(
      -ifelse(is.finite(peak_score), peak_score, -Inf),
      -ifelse(is.finite(cor_score),  cor_score,  -Inf)
    )

  } else {

    # No significant peaks to enforce: rank by overall spectral shape only
    ord <- order(-ifelse(is.finite(cor_score), cor_score, -Inf))
  }

  idx_select <- idx_pool[ord][seq_len(n_select)]
  selection_mode <- if (selection_mode == "tiered") "ranked_wavelet_priority" else selection_mode


  # ---------------------------------------------------------------------------
  # Summary table
  # ---------------------------------------------------------------------------
  report_filters <- c("mean", "sd", "tail_low", "tail_high", "wavelet")
  n_passed <- vapply(report_filters, function(nm) {
    if (!is.null(passes[[nm]])) sum(passes[[nm]]) else NA_integer_
  }, integer(1))
  pct_passed <- vapply(report_filters, function(nm) {
    if (!is.null(passes[[nm]])) mean(passes[[nm]]) * 100 else NA_real_
  }, numeric(1))

  summary <- data.frame(
    filter = report_filters,
    n_passed = n_passed,
    pct_passed = pct_passed,
    selection_mode = selection_mode,
    stringsAsFactors = FALSE
  )

  if (verbose) {
    .log_filter_summary(
      passes = passes, n_selected = length(idx_select), start = b_list, end = as.list(b),
      n_relaxed = length(relax_log), fallback = selection_mode == "closest_mean_fallback",
      no_peak = isTRUE(spectral_diag$n_sig_peaks_found == 0L),
      wavelet_off = !isTRUE(wavelet_active)
    )
  }

  # ---------------------------------------------------------------------------
  # Plots
  # ---------------------------------------------------------------------------
  plots_out <- NULL
  if (make_plots) {

    if (length(pool_idx) < 1L) {
      warning("make_plots=TRUE but final pool is empty; plots=NULL.", call. = FALSE)
    } else {

      plots_out <- plot_filter_diagnostics(
        obs_series    = obs_use,
        sim_series    = sim_use,
        pool          = idx_select,
        rel_diff_mean = mean_rel_diff,
        rel_diff_sd   = sd_rel_diff,
        tail_metrics  = tail_stats,
        power_period  = period,
        power_obs     = gws_obs,
        # Display curve, not the inference one: see compute_spectral_metrics().
        power_signif  = if (is.null(gws_signif_display)) gws_signif else gws_signif_display,
        wavelet_pars  = wavelet_args,
        wavelet_q     = b$plot_wavelet_q,
        plot_style    = plot_style,
        tail_p        = c(b$tail_low_p, b$tail_high_p)
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  diagnostics <- list(
    n_obs = n_obs0,
    n_sim = n_sim0,
    n_periods = length(period),
    pool_idx = pool_idx,
    selected_idx = idx_select,
    relax_log = relax_log,
    spectral_diag = spectral_diag,
    spectral_metrics = spectral_metrics,
    final_bounds = as.list(b)
  )

  if (cache_gws) {
    diagnostics$gws_cache <- spectral_results$gws_cache
  }

  list(
    pool = sim_series[, pool_idx, drop = FALSE],
    selected = sim_series[, idx_select, drop = FALSE],
    summary = summary,
    diagnostics = diagnostics,
    plots = plots_out
  )
}


#' WARM filtering default bounds
#'
#' @description
#' Returns internal default bounds for \code{filter_warm_pool()}.
#'
#' The defaults are designed to be moderately selective for annual records on the
#' order of 50 to 100 years. Typical usage is to override only a small subset of
#' entries via \code{filter_bounds = list(...)} while keeping the remaining
#' defaults unchanged.
#'
#' @details
#' The returned list contains thresholds and controls used by the filtering and
#' relaxation logic.
#'
#' Distributional tolerances:
#' \describe{
#'   \item{mean}{Maximum absolute relative difference in the mean between a
#'   simulated realization and the observed series. Default 0.03.}
#'   \item{sd}{Maximum absolute relative difference in standard deviation between
#'   a simulated realization and the observed series. Default 0.03.}
#' }
#'
#' Tail mass behavior:
#' \describe{
#'   \item{tail_low_p}{Lower quantile used to define the low tail threshold in the
#'   observed series. Default 0.20.}
#'   \item{tail_high_p}{Upper quantile used to define the high tail threshold in
#'   the observed series. Default 0.80.}
#'   \item{tail_tol_log}{Maximum absolute log difference between simulated and
#'   observed tail mass metrics. Default log(1.25), i.e. the simulated tail mass
#'   must be within a factor of 1.25 of the observed. Looser than the 3 percent
#'   allowed on \code{mean} and \code{sd} because tail mass, computed over the
#'   few points beyond a quantile of a two-decade record, is a far noisier
#'   statistic; at log(1.03) this criterion admitted well under one percent of
#'   candidates and the relaxation loop ended up setting the effective bound.}
#'   \item{tail_eps}{Positive constant used for numerical stability in log
#'   transforms. Default 1e-5.}
#' }
#'
#' Spectral similarity:
#' \describe{
#'   \item{spectral_cor_min}{Minimum correlation between log transformed observed
#'   and simulated global wavelet spectra. Default 0.60.}
#'   \item{spectral_eps}{Positive constant used for numerical stability in
#'   spectral log transforms. Default 1e-10.}
#' }
#'
#' Peak matching. This criterion is deliberately length-adaptive: it constrains
#' candidates only at periods the observed record can actually support a
#' significance test at. The cone of influence leaves roughly the shortest third
#' of the period range testable, so on a 20-year annual series nothing beyond
#' about 3.5 years qualifies, no observed peak is found, and every candidate
#' passes. On a longer record peaks become testable and the criterion starts to
#' bite by itself.
#'
#' Matching the strongest peaks regardless of significance was considered and
#' rejected. It is not redundant -- measured against the spectral correlation it
#' discriminates on something largely independent (r = 0.11) -- but on the
#' packaged 20-year record the two strongest peaks sit at 5.8 and 16.5 years,
#' and requiring simulated traces to reproduce a 16.5-year cycle seen in 20
#' years of data selects for a sampling artefact.
#'
#' \describe{
#'   \item{n_sig_peaks_max}{Maximum number of significant observed spectral peaks
#'   to enforce. Default 2.}
#'   \item{peak_period_tol}{Tolerance for matching peak periods in log2 period
#'   space. Default 0.50.}
#'   \item{peak_mag_tol_log}{Tolerance for matching peak magnitudes as the
#'   absolute log ratio between simulated and observed peak power. Default
#'   log(1.5).}
#'   \item{peak_match_frac_min}{Minimum fraction of significant observed peaks
#'   that must be matched. Default 1.0 -- every peak that was found, which on a
#'   short record is none, in which case the criterion admits everything. A
#'   default of 1.0 therefore reads as strict but is only as strict as the
#'   record allows; check \code{diagnostics$spectral_diag$n_sig_peaks_found}
#'   before concluding this filter did anything.}
#' }
#'
#' Plot controls:
#' \describe{
#'   \item{plot_wavelet_q}{Two probabilities used to summarize simulated spectra
#'   in diagnostic plots. Default c(0, 1), their full range.}
#' }
#'
#' Relaxation controls:
#' \describe{
#'   \item{relax_mult}{Multiplicative factor applied when relaxing some bounds.
#'   Default 1.25.}
#'   \item{relax_mean_max}{Maximum allowed mean tolerance during relaxation.
#'   Default 0.25.}
#'   \item{relax_sd_max}{Maximum allowed sd tolerance during relaxation.
#'   Default 0.25.}
#'   \item{relax_tail_tol_log_max}{Maximum tail tolerance during relaxation.
#'   Default log(2.0).}
#'   \item{relax_tail_p_step}{Step size for relaxing tail quantiles. Default
#'   0.02.}
#'   \item{relax_tail_p_low_max}{Maximum lower tail quantile during relaxation.
#'   Default 0.40.}
#'   \item{relax_tail_p_high_min}{Minimum upper tail quantile during relaxation.
#'   Default 0.40.}
#'   \item{relax_spectral_cor_step}{Decrement applied to spectral_cor_min during
#'   wavelet relaxation. Default 0.05.}
#'   \item{relax_spectral_cor_min}{Minimum spectral_cor_min allowed during
#'   relaxation. Default 0.30.}
#'   \item{relax_peak_match_frac_step}{Decrement applied to peak_match_frac_min
#'   during wavelet relaxation. Default 0.10.}
#'   \item{relax_peak_match_frac_min}{Minimum peak_match_frac_min allowed during
#'   relaxation. Default 0.00.}
#'   \item{relax_max_iter}{Maximum number of relaxation iterations. Default 20.}
#' }
#'
#' @return Named list of default bounds using snake case keys.
#' @seealso [filter_warm_pool()]
#' @examples
#' str(filter_warm_bounds_defaults())
#' @export
filter_warm_bounds_defaults <- function() {
  list(
    # --- distributional tolerances (relative diff) ---
    mean = 0.03,
    sd   = 0.03,

    # --- tail behaviour ---
    tail_low_p   = 0.20,
    tail_high_p  = 0.80,
    # log(1.25), not log(1.03). The mean and sd bounds are 3 percent because a
    # mean and a standard deviation are stable statistics; tail mass over the
    # four-or-so points beyond a quantile of a 21-year record is not, and its
    # natural spread across candidates drawn from the fitted model is tens of
    # percent. At log(1.03) it admitted 0.4 percent of candidates, so it was
    # always the lowest pass rate, always the criterion the relaxation loop
    # picked, and the loop -- which stops the moment the pool reaches n_select
    # -- ended up doing the calibration. At generate_weather()'s own defaults
    # that left a pool of 24 out of 5000 for 20 realizations, so the tiered
    # ranking had almost nothing to choose between and the documented
    # filter-then-select design was in practice relax-until-just-enough.
    #
    # log(1.25) still rejects roughly 97 percent of candidates, so it remains a
    # real constraint; it leaves a pool of about 157 and needs no relaxation.
    # It also sits well inside relax_tail_tol_log_max = log(2.0), which the
    # relaxation ceiling already treats as acceptable.
    tail_tol_log = log(1.25),
    tail_eps     = 1e-5,

    # --- spectral matching (overall shape) ---
    spectral_cor_min = 0.60,
    spectral_eps     = 1e-10,

    # --- peak matching (significant observed peaks only) ---
    n_sig_peaks_max      = 2L,
    peak_period_tol      = 0.50,     # tolerance in log2(period) (octaves)
    peak_mag_tol_log     = log(1.5), # abs(log(sim/obs)) <= log(1.5) => within 50%
    peak_match_frac_min  = 1.0,      # require all significant peaks found to match (set <1 to relax)

    # --- plotting diagnostics ---
    plot_wavelet_q = c(0, 1),

    # --- relaxation controls ---
    relax_mult     = 1.25,
    relax_mean_max = 0.25,
    relax_sd_max   = 0.25,

    relax_tail_tol_log_max = log(2.0),
    relax_tail_p_step      = 0.02,
    relax_tail_p_low_max   = 0.40,
    relax_tail_p_high_min  = 0.40,

    # Spectral relaxation
    relax_spectral_cor_step     = 0.05,
    relax_spectral_cor_min      = 0.30,
    relax_peak_match_frac_step  = 0.10,
    relax_peak_match_frac_min   = 0.00,
    relax_max_iter = 20L
  )
}



# ==============================================================================
# Relaxation Logic
# ==============================================================================

#' Relax bounds for one filter family
#'
#' @description
#' Applies one relaxation step for a single filter family and updates the bounds
#' environment in place. This function is called by \code{filter_warm_pool()}.
#'
#' Relaxation behavior by filter family:
#' \describe{
#'   \item{mean}{Increases the mean tolerance up to \code{relax_mean_max}.}
#'   \item{sd}{Increases the sd tolerance up to \code{relax_sd_max}.}
#'   \item{tail_low}{First increases tail tolerance, then increases
#'   \code{tail_low_p} in steps, recomputing tail metrics after changes.}
#'   \item{tail_high}{First increases tail tolerance, then decreases
#'   \code{tail_high_p} in steps, recomputing tail metrics after changes.}
#'   \item{wavelet}{Relaxes spectral correlation threshold, then relaxes peak
#'   match fraction, then disables peak matching, then disables wavelet filtering.}
#' }
#'
#' @param filter_name Character scalar. Filter family to relax. Must be one of
#'   \code{"mean"}, \code{"sd"}, \code{"tail_low"}, \code{"tail_high"},
#'   \code{"wavelet"}.
#' @param bounds_env Environment. Environment containing the current bounds using
#'   snake case keys. Updated in place.
#' @param wavelet_active_env Environment. Environment containing a logical
#'   \code{wavelet_active} flag. May be updated in place.
#' @param recompute_tailmass_fn Function. Callback used to recompute tail mass
#'   metrics when tail quantile thresholds change.
#'
#' @return Named list with:
#'   \code{changed} logical scalar indicating whether a bound was changed,
#'   \code{msg} character message describing the applied change.
#' @keywords internal
#' @noRd
relax_bounds_one_filter <- function(filter_name, bounds_env, wavelet_active_env,
                                    recompute_tailmass_fn) {

  msg <- NULL
  changed <- FALSE
  b <- bounds_env

  if (filter_name == "mean") {
    old <- b$mean
    b$mean <- min(b$mean * b$relax_mult, b$relax_mean_max)
    changed <- (b$mean > old + 1e-15)
    msg <- sprintf("mean tol %.4f -> %.4f", old, b$mean)
  }

  if (filter_name == "sd") {
    old <- b$sd
    b$sd <- min(b$sd * b$relax_mult, b$relax_sd_max)
    changed <- (b$sd > old + 1e-15)
    msg <- sprintf("sd tol %.4f -> %.4f", old, b$sd)
  }

  if (filter_name == "tail_low") {
    if (b$tail_tol_log < b$relax_tail_tol_log_max - 1e-15) {
      old <- b$tail_tol_log
      b$tail_tol_log <- min(b$tail_tol_log * b$relax_mult, b$relax_tail_tol_log_max)
      changed <- TRUE
      msg <- sprintf("tail_tol_log %.4f -> %.4f", old, b$tail_tol_log)
    } else if (b$tail_low_p < b$relax_tail_p_low_max - 1e-15) {
      old <- b$tail_low_p
      b$tail_low_p <- min(b$tail_low_p + b$relax_tail_p_step, b$relax_tail_p_low_max)
      recompute_tailmass_fn()
      changed <- TRUE
      msg <- sprintf("tail_low_p %.2f -> %.2f (recompute)", old, b$tail_low_p)
    } else {
      msg <- "tail_low at limit"
    }
  }

  if (filter_name == "tail_high") {
    if (b$tail_tol_log < b$relax_tail_tol_log_max - 1e-15) {
      old <- b$tail_tol_log
      b$tail_tol_log <- min(b$tail_tol_log * b$relax_mult, b$relax_tail_tol_log_max)
      changed <- TRUE
      msg <- sprintf("tail_tol_log %.4f -> %.4f", old, b$tail_tol_log)
    } else if (b$tail_high_p > b$relax_tail_p_high_min + 1e-15) {
      old <- b$tail_high_p
      b$tail_high_p <- max(b$tail_high_p - b$relax_tail_p_step, b$relax_tail_p_high_min)
      recompute_tailmass_fn()
      changed <- TRUE
      msg <- sprintf("tail_high_p %.2f -> %.2f (recompute)", old, b$tail_high_p)
    } else {
      msg <- "tail_high at limit"
    }
  }

  if (filter_name == "wavelet") {
    wavelet_active <- get("wavelet_active", envir = wavelet_active_env)

    if (!isTRUE(wavelet_active)) {
      msg <- "wavelet already inactive"

    } else if (b$spectral_cor_min > b$relax_spectral_cor_min + 1e-15) {
      # 1) Relax spectral correlation threshold
      old <- b$spectral_cor_min
      b$spectral_cor_min <- max(
        b$spectral_cor_min - b$relax_spectral_cor_step,
        b$relax_spectral_cor_min
      )
      changed <- TRUE
      msg <- sprintf("spectral_cor_min %.2f -> %.2f", old, b$spectral_cor_min)

    } else if (isTRUE(b$peak_match_enabled) &&
               b$peak_match_frac_min > b$relax_peak_match_frac_min + 1e-15) {
      # 2) Relax peak match fraction (only while enabled)
      old <- b$peak_match_frac_min
      b$peak_match_frac_min <- max(
        b$peak_match_frac_min - b$relax_peak_match_frac_step,
        b$relax_peak_match_frac_min
      )
      changed <- TRUE
      msg <- sprintf("peak_match_frac_min %.2f -> %.2f", old, b$peak_match_frac_min)

    } else if (isTRUE(b$peak_match_enabled)) {
      # 3) Disable peak matching
      b$peak_match_enabled <- FALSE
      changed <- TRUE
      msg <- "peak_match_enabled TRUE -> FALSE"

    } else {
      # 4) Disable wavelet filter entirely
      assign("wavelet_active", FALSE, envir = wavelet_active_env)
      changed <- TRUE
      msg <- "wavelet filter disabled"
    }
  }


  list(changed = changed, msg = msg)
}


# ==============================================================================
# Logging Helpers
# ==============================================================================

#' Log the outcome of the filter
#'
#' One line on the bounds that were relaxed, if any, one on the pass rate of each
#' criterion, and one on the selection. The single relaxation steps are in
#' `diagnostics$relax_log` of [filter_warm_pool()].
#' @param passes Named list of logical vectors, one per criterion.
#' @param n_selected Number of series selected.
#' @param start,end Lists of bounds before and after relaxation.
#' @param n_relaxed Number of relaxation steps.
#' @param fallback Whether too few candidates passed.
#' @param no_peak Whether the observed spectrum has no peak to test.
#' @param wavelet_off Whether the wavelet criterion was switched off.
#' @keywords internal
#' @noRd
.log_filter_summary <- function(passes, n_selected, start, end,
                                n_relaxed, fallback, no_peak, wavelet_off = FALSE) {
  if (n_relaxed > 0L) {
    bounds <- c(mean = "mean", sd = "SD", tail_tol_log = "tail tolerance", tail_low_p = "low tail quantile",
                tail_high_p = "high tail quantile", spectral_cor_min = "wavelet correlation",
                peak_match_frac_min = "wavelet peaks matched")
    changed <- names(bounds)[vapply(names(bounds), function(b) !isTRUE(all.equal(start[[b]], end[[b]])), logical(1))]
    steps <- paste0(bounds[changed], " ", vapply(changed, function(b) {
      paste(signif(start[[b]], 2), "to", signif(end[[b]], 2))
    }, ""))
    if (wavelet_off) {
      steps <- c(steps, "wavelet off")
    } else if (isTRUE(start$peak_match_enabled) && !isTRUE(end$peak_match_enabled)) {
      steps <- c(steps, "wavelet peaks off")
    }
    .log(paste0("Criteria relaxed in ", n_relaxed, if (n_relaxed == 1L) " step: " else " steps: ",
                paste(steps, collapse = ", ")), tag = "FILTER")
  }

  if (wavelet_off) passes$wavelet <- NULL
  labels <- c(mean = "mean", sd = "SD", tail_low = "low tail", tail_high = "high tail", wavelet = "wavelet")
  rates <- vapply(passes, function(v) 100 * mean(v), numeric(1))
  .log(paste0(
    "Pass rates: ", paste0(labels[names(rates)], " ", trimws(formatC(rates, format = "fg", digits = 2)), "%", collapse = ", "),
    if (no_peak && !wavelet_off) " (correlation only)"), tag = "FILTER")

  count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  all_pass <- Reduce(`&`, passes)
  .log(paste0(
    count(sum(all_pass)), " of ", count(length(all_pass)), " series pass; ", count(n_selected), " selected",
    if (fallback) " by the closest mean, because too few pass"), tag = "FILTER")
  invisible(NULL)
}
